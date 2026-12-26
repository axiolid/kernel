//! A mesh compiler that keeps its results (#213).
//!
//! [`ReferenceMeshCompiler`] builds each node of a graph once per call and then
//! forgets it. An editor that changes one node builds a new graph and compiles all
//! of it again. [`CachedMeshCompiler`] keeps every mesh it built with the node's content
//! ([`axiolid_model::ContentTable`]) and the budgets it was built at, so only the changed node and
//! what is built from it are compiled again, in whichever graph they come.
//!
//! What it answers is what [`ReferenceMeshCompiler`] would, to the last bit: a kept
//! result is used only where the node, all below it, the budgets and the options a
//! boolean provider sees are the same, and a refusal is never kept.
//! A boolean reaches as far as the coordinates round where its result is placed (#312), so
//! one that is moved far enough for that to differ is built again.
//!
//! Every call also says what it did for which node and how long that took
//! ([`NodeWork`]), which finds the slow nodes of a large model with nothing kept too.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;
use std::time::Duration;

use axiolid_contracts::{
    DataResidency, Determinism, DevicePreference, ExecutionOptions, GeomResult, Parallelism,
    Precision,
};
use axiolid_mesh_boolean_contract::MeshBoolean;
use axiolid_mesh_compile_contract::CompileOutcome;
use axiolid_model::{ContentId, ContentTable, GeometryGraph, NodeId, NodeTable};

use crate::channels::Built;
use crate::compiler::EvalKey;
use crate::ReferenceMeshCompiler;

/// What one compilation did for one node.
///
/// A node that instances place at different sizes, or booleans at different places,
/// may be built several times in one compilation, and is listed for each.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct NodeWork {
    /// The node.
    pub node: NodeId,
    /// The time its own step took, without the nodes it is built from; zero
    /// for a kept result.
    pub time: Duration,
    /// Triangles of its mesh.
    pub triangles: usize,
    /// Whether its result was kept from an earlier compilation. The nodes it
    /// is built from are then not looked at, and not listed on its account.
    pub kept: bool,
}

/// What [`CachedMeshCompiler::compile`] answers.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct CachedCompile {
    /// For each root, what [`axiolid_mesh_compile_contract::MeshCompiler::compile_mesh_reported`]
    /// answers.
    pub outcomes: Vec<CompileOutcome>,
    /// The nodes worked on, in the order they were done.
    pub work: Vec<NodeWork>,
}

/// The options besides tolerance and chord budget that a boolean provider may heed.
type Policy = (
    Precision,
    Determinism,
    Parallelism,
    DevicePreference,
    DataResidency,
);

fn policy(options: &ExecutionOptions) -> Policy {
    (
        options.precision(),
        options.determinism(),
        options.parallelism(),
        options.device(),
        options.residency(),
    )
}

/// What a result depends on: the content, and the key's budgets by their bits.
type Under = (ContentId, [u64; 6]);

#[derive(Debug)]
struct Entry {
    built: Arc<Built>,
    /// The last run that used it.
    run: u64,
}

/// The results that outlive a compilation, and the record of the present one.
#[derive(Debug, Default)]
pub(crate) struct Kept {
    /// Of the nodes of the present graph.
    contents: NodeTable<ContentId>,
    results: HashMap<Under, Entry>,
    run: u64,
    work: Vec<NodeWork>,
    /// Time already spent on nodes still without a mesh.
    spent: HashMap<EvalKey, Duration>,
}

impl Kept {
    fn under(&self, key: &EvalKey) -> Option<Under> {
        Some((*self.contents.get(key.id)?, key.budget_bits()))
    }

    /// The result kept for a node like `key`'s.
    pub(crate) fn recall(&mut self, key: &EvalKey) -> Option<Built> {
        let entry = self.results.get_mut(&self.under(key)?)?;
        entry.run = self.run;
        self.work.push(NodeWork {
            node: key.id,
            time: Duration::ZERO,
            triangles: entry.built.mesh.indices.len() / 3,
            kept: true,
        });
        Some(Built::clone(&entry.built))
    }

    /// Count `time` for `key`, whose mesh is still to come.
    pub(crate) fn charge(&mut self, key: EvalKey, time: Duration) {
        *self.spent.entry(key).or_default() += time;
    }

    pub(crate) fn keep(&mut self, key: &EvalKey, built: &Built, time: Duration) {
        let time = time + self.spent.remove(key).unwrap_or_default();
        self.work.push(NodeWork {
            node: key.id,
            time,
            triangles: built.mesh.indices.len() / 3,
            kept: false,
        });
        if let Some(under) = self.under(key) {
            let entry = Entry {
                built: Arc::new(built.clone()),
                run: self.run,
            };
            self.results.insert(under, entry);
        }
    }
}

/// A [`ReferenceMeshCompiler`] that keeps its results from one call to the next.
///
/// It holds a mesh for every node it built, until [`Self::forget_unused`] or
/// [`Self::clear`] lets go of them: an editor that forgets after every compilation
/// holds about what one compilation holds at its end.
///
/// ```
/// # use axiolid_contracts::ExecutionOptions;
/// # use axiolid_core::{Tolerance, Vec3};
/// # use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
/// # use axiolid_mesh_compile::{CachedMeshCompiler, ReferenceMeshCompiler};
/// # use axiolid_model::{GeometryGraphBuilder, GeometryNode};
/// # use axiolid_primitive::Primitive;
/// let mut compiler = CachedMeshCompiler::new(ReferenceMeshCompiler::new(BoolmeshBoolean::new()));
/// let options = ExecutionOptions::new(Tolerance::MILLIMETRE);
/// for kept in [false, true] {
///     // A graph of its own each time, as after an edit elsewhere.
///     let mut builder = GeometryGraphBuilder::new();
///     let ball = builder.push(GeometryNode::Primitive(Primitive::Sphere { radius: 1.0 }))?;
///     let graph = builder.finish(vec![ball])?;
///     let done = compiler.compile(&graph, &[ball], &options)?;
///     assert_eq!(done.work[0].kept, kept);
/// }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug)]
pub struct CachedMeshCompiler<B> {
    compiler: ReferenceMeshCompiler<B>,
    table: ContentTable,
    kept: Kept,
    policy: Option<Policy>,
}

impl<B> CachedMeshCompiler<B> {
    /// Keep what `compiler` builds.
    #[must_use]
    pub fn new(compiler: ReferenceMeshCompiler<B>) -> Self {
        Self {
            compiler,
            table: ContentTable::new(),
            kept: Kept::default(),
            policy: None,
        }
    }

    /// The compiler whose results are kept.
    pub const fn compiler(&self) -> &ReferenceMeshCompiler<B> {
        &self.compiler
    }

    /// Forget every result.
    pub fn clear(&mut self) {
        self.table = ContentTable::new();
        self.kept.results.clear();
    }

    /// Forget the results that none of the last `runs` calls of [`Self::compile`]
    /// used or made.
    pub fn forget_unused(&mut self, runs: u64) {
        let run = self.kept.run;
        self.kept.results.retain(|_, entry| run - entry.run < runs);
        let wanted: HashSet<ContentId> = self.kept.results.keys().map(|key| key.0).collect();
        self.table.retain(&wanted);
    }

    /// How many results are kept.
    #[must_use]
    pub fn len(&self) -> usize {
        self.kept.results.len()
    }

    /// Whether none is.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.kept.results.is_empty()
    }

    /// Bytes the kept meshes' corners and triangles take, and the contents they
    /// are known by. Channels are not counted.
    #[must_use]
    pub fn bytes(&self) -> usize {
        let of = |entry: &Entry| {
            let mesh = &entry.built.mesh;
            size_of_val(mesh.positions.as_slice()) + size_of_val(mesh.indices.as_slice())
        };
        self.kept.results.values().map(of).sum::<usize>() + self.table.bytes()
    }
}

impl<B: MeshBoolean> CachedMeshCompiler<B> {
    /// Compile `roots`, taking every result kept from earlier calls.
    ///
    /// # Errors
    ///
    /// The first root's refusal, as [`ReferenceMeshCompiler`] gives it. What was built
    /// by then is kept.
    pub fn compile(
        &mut self,
        graph: &GeometryGraph,
        roots: &[NodeId],
        options: &ExecutionOptions,
    ) -> GeomResult<CachedCompile> {
        let policy = policy(options);
        if self
            .policy
            .replace(policy)
            .is_some_and(|last| last != policy)
        {
            self.clear();
        }
        let mut kept = std::mem::take(&mut self.kept);
        kept.contents = self.table.identify(graph, roots);
        kept.run += 1;
        let (outcomes, mut kept) = self.compiler.compile_kept(graph, roots, options, kept);
        let work = std::mem::take(&mut kept.work);
        kept.contents = NodeTable::new();
        kept.spent.clear();
        self.kept = kept;
        Ok(CachedCompile {
            outcomes: outcomes?,
            work,
        })
    }
}
