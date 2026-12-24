//! Reference graph-to-exact-B-rep compiler.
//!
//! Exact and mesh compilation are separate result domains. One exact batch owns
//! a `NodeId -> Body` memo table, a `Body` being an `ExactBRep` or an empty
//! result; a discrete value cannot enter that cache.
//!
//! # Empty results (#326)
//!
//! A clip or a boolean can leave nothing, and an `ExactBRep` cannot be
//! empty. The compiler therefore holds such a node as `Body::Empty`, with
//! the reason, and the booleans above it absorb it by the identities of
//! `crate::empty` (`S - 0 = S`, `0 - T = 0`, `S & 0 = 0`, `S | 0 = S`); an
//! instance of nothing is nothing. Only an empty root is refused, with
//! `GeomError::Degenerate` giving the reason: an empty `ExactBRep` would
//! change the representation for a value no consumer has asked for.
//!
//! It never falls back to mesh compilation. Primitives (#559), extrusions (either way along
//! the profile normal, #275), revolutions,
//! booleans of sharp rectangle prisms along +z, booleans of placed
//! extrusions, revolutions and booleans ([`boolean`], #228, #378), clips of those by half-spaces and
//! intersections of half-spaces ([`clip`], #234, #326), disks swept along chains of segments and arcs and profiles swept along them with a fixed reference (#122), runs of sections at
//! stations with a closed form (#247: a constant section along a line or a
//! horizontal circle, a linear taper along a line; `crate::station`), and
//! instances of any of these under a rigid transform are compiled
//! exactly; every other family is refused with `GeomError::UnsupportedInput`
//! naming it.
//!
//! An instance places its source's exact B-rep with
//! [`ExactBRep::transformed`] (#223): a rotation, a reflection and a
//! translation are exact, and a scale or shear is refused, never
//! approximated. An instance at a station (#264) is placed the same way
//! when its frame is exact (a line basis) and refused by name otherwise.
//!
//! [`ReferenceExactCompiler::compile_exact_with_report`] also says, per
//! body, whether any boolean on the way read a feature within the
//! tolerance (#236): an exact [`BooleanReport`] means the body is the exact
//! result of its operands as given; otherwise it was built from operands
//! moved by at most the report's magnitudes, within the tolerance.
//!
//! Only for a boolean's deviation report (#266, crate-internal), a
//! compilation may flatten mesh operands: an authored mesh, or a B-rep
//! of planes and warped faces without a surface, becomes the exact
//! polyhedron of the triangles the mesh compiler makes of it
//! (`polyhedral`), and the largest slab width a warped face was flattened
//! by is reported with the body. That is the perturbed operand of
//! ADR 0080, not the exact surface of a warped face, so the public
//! compiler never does it and refuses meshes by name.

use std::collections::{HashMap, HashSet};

use axiolid_brep::{ExactBRep, TransformError};
use axiolid_brep_boolean::{BooleanReport, ToleranceDecisionKind};
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_construct::pipe::{pipe_plan, PathPiece};
use axiolid_construct::revolve_exact::revolve_profile_within_rounding;
use axiolid_construct::swept_disk_chain::swept_disk_along_chain_exact;
use axiolid_construct::swept_disk_exact::{
    swept_disk_along_arc_exact, swept_disk_along_line_exact,
};
use axiolid_contracts::{
    Backend, BackendDescriptor, BackendId, ExecutionOptions, ExecutionTarget, GeomError,
    GeomResult, Operation,
};
use axiolid_core::Scalar;
use axiolid_exact_compile_contract::ExactCompiler;
use axiolid_model::{GeometryGraph, GeometryNode, NodeId, SolidOperation};

mod boolean;
mod clip;
mod fixed_reference;
pub(crate) mod polyhedral;
mod primitive;

/// Scalar reference implementation of the exact-compilation capability.
#[derive(Debug, Clone, Copy, Default)]
pub struct ReferenceExactCompiler;

impl ReferenceExactCompiler {
    /// Stable identity of this backend.
    pub const ID: BackendId = BackendId::new("scalar-exact-compile");

    /// Construct the reference exact compiler.
    pub const fn new() -> Self {
        Self
    }

    /// [`ExactCompiler::compile_exact`], with the within-tolerance
    /// decisions the body's booleans took (#236), merged over every boolean
    /// in its graph (each kind once, with its worst magnitude).
    ///
    /// An exact report ([`BooleanReport::is_exact`]) means no boolean read
    /// anything within the tolerance: the body is the exact boolean of its
    /// operands as given, and may be cited as exact. Otherwise it is the
    /// exact result of operands moved by at most [`BooleanReport::linear`]
    /// and turned by at most [`BooleanReport::angular`], and a consumer
    /// must widen distances by that much. Bodies without booleans, and the
    /// integer-exact prism path, always report exact.
    ///
    /// Either way, constructed points closer than
    /// [`BooleanReport::rounding_floor`] count as one point and are not
    /// reported, so a consumer widens distances by that floor too (#244).
    /// The merged floor is the largest floor of any boolean or clip beneath
    /// the body; an instance is rigid and keeps its source's floor, in
    /// model units, unchanged. Zero means no general boolean or clip ran.
    ///
    /// # Errors
    ///
    /// As [`ExactCompiler::compile_exact`].
    pub fn compile_exact_with_report(
        &self,
        graph: &GeometryGraph,
        root: NodeId,
        options: &ExecutionOptions,
    ) -> GeomResult<(ExactBRep, BooleanReport)> {
        self.compile_exact_located(graph, root, options)
            .map_err(|refusal| refusal.error)
    }

    /// [`Self::compile_exact_with_report`], whose refusal says at which node of the
    /// graph it arose (#211).
    ///
    /// # Errors
    ///
    /// As [`ExactCompiler::compile_exact`], with the node.
    pub fn compile_exact_located(
        &self,
        graph: &GeometryGraph,
        root: NodeId,
        options: &ExecutionOptions,
    ) -> Result<(ExactBRep, BooleanReport), crate::Refusal> {
        let mut compilation = ExactCompilation::new(graph, options);
        match compilation.compile(root) {
            Ok(body) => Ok((body, compilation.report_of(root))),
            Err(error) => Err(crate::Refusal {
                node: compilation.refused_at(root, &error),
                error,
            }),
        }
    }

    /// [`Self::compile_exact_with_report`] for a boolean's deviation
    /// report (#266): mesh operands (authored meshes, and B-reps whose
    /// faces are all planes or warped faces without a surface) are taken
    /// as the exact polyhedra of their triangle meshes, and a union or
    /// intersection is taken when an operand is such a mesh. Also returns
    /// the largest slab width any flattened operand beneath `root` was
    /// moved by (zero when none was warped); the body is `None` when the
    /// graph is empty, which an exact B-rep cannot be (#326). The public
    /// compiler keeps
    /// refusing meshes: their triangles are one reading of a warped face,
    /// not its exact surface.
    pub(crate) fn compile_flattened_with_report(
        &self,
        graph: &GeometryGraph,
        root: NodeId,
        options: &ExecutionOptions,
    ) -> GeomResult<(Option<ExactBRep>, BooleanReport, Scalar)> {
        let mut compilation = ExactCompilation::new(graph, options);
        compilation.flatten = true;
        let body = match compilation.body(root)? {
            Body::Solid(solid) => Some(*solid),
            Body::Empty(_) => None,
        };
        Ok((
            body,
            compilation.report_of(root),
            compilation.flattened_of(root),
        ))
    }

    /// [`Self::compile_exact_with_report`] for several roots in one
    /// compilation, sharing its cache, in root order.
    ///
    /// # Errors
    ///
    /// As [`ExactCompiler::compile_exact_batch_into`].
    pub fn compile_exact_batch_with_reports(
        &self,
        graph: &GeometryGraph,
        roots: &[NodeId],
        options: &ExecutionOptions,
    ) -> GeomResult<Vec<(ExactBRep, BooleanReport)>> {
        let mut compilation = ExactCompilation::new(graph, options);
        let mut out = Vec::with_capacity(roots.len());
        for &root in roots {
            let body = compilation.compile(root)?;
            out.push((body, compilation.report_of(root)));
        }
        Ok(out)
    }
}

impl Backend for ReferenceExactCompiler {
    fn descriptor(&self) -> BackendDescriptor {
        BackendDescriptor::new(Self::ID, ExecutionTarget::PortableCpu)
    }
}

impl ExactCompiler for ReferenceExactCompiler {
    fn compile_exact(
        &self,
        graph: &GeometryGraph,
        root: NodeId,
        options: &ExecutionOptions,
    ) -> GeomResult<ExactBRep> {
        ExactCompilation::new(graph, options).compile(root)
    }

    fn compile_exact_batch_into(
        &self,
        graph: &GeometryGraph,
        roots: &[NodeId],
        options: &ExecutionOptions,
        destination: &mut Vec<ExactBRep>,
    ) -> GeomResult<()> {
        destination.reserve(roots.len());
        let mut compilation = ExactCompilation::new(graph, options);
        for &root in roots {
            destination.push(compilation.compile(root)?);
        }
        Ok(())
    }
}

/// What a node compiles to: a solid, or nothing (#326). An exact B-rep
/// cannot be empty, so an empty node is held here, absorbed by the
/// identities of `crate::empty`, and refused only as a root.
#[derive(Debug, Clone)]
enum Body {
    Solid(Box<ExactBRep>),
    /// Why nothing is left.
    Empty(&'static str),
}

impl Body {
    fn new(solid: ExactBRep) -> Self {
        Self::Solid(Box::new(solid))
    }

    /// The solid, or the emptiness as a refusal.
    fn solid(self) -> GeomResult<ExactBRep> {
        match self {
            Self::Solid(solid) => Ok(*solid),
            Self::Empty(why) => Err(GeomError::Degenerate(why.to_owned())),
        }
    }

    fn is_empty(&self) -> bool {
        matches!(self, Self::Empty(_))
    }
}

struct ExactCompilation<'a> {
    graph: &'a GeometryGraph,
    options: &'a ExecutionOptions,
    cache: HashMap<NodeId, Body>,
    /// Nodes refused in this compilation, so that a node several others need
    /// is refused once ([`ExactCompilation::operands`]).
    refused: HashMap<NodeId, GeomError>,
    /// Sound boxes around what clipped subjects compile to (`clip`).
    envelopes: HashMap<NodeId, clip::Envelope>,
    active: HashSet<NodeId>,
    cache_hits: usize,
    evaluated_nodes: usize,
    /// Per compiled node with a boolean beneath it: what its booleans read
    /// within tolerance (#236), and their rounding floor (#244). Absent
    /// means exact, with no floor.
    reports: HashMap<NodeId, BooleanReport>,
    /// The report of the general boolean `compile_boolean` just ran.
    boolean_report: Option<BooleanReport>,
    /// Whether mesh operands are taken as the exact polyhedra of their
    /// triangle meshes (#266,
    /// [`ReferenceExactCompiler::compile_flattened_with_report`]).
    flatten: bool,
    /// Per compiled node with a warped mesh beneath it: the largest slab
    /// width a flattened operand was moved by (#266). Absent means none.
    flattened: HashMap<NodeId, Scalar>,
    /// Which nodes are regions (#326), decided on demand.
    regions: crate::regions::RegionMemo,
}

impl<'a> ExactCompilation<'a> {
    fn new(graph: &'a GeometryGraph, options: &'a ExecutionOptions) -> Self {
        Self {
            graph,
            options,
            cache: HashMap::new(),
            refused: HashMap::new(),
            envelopes: HashMap::new(),
            active: HashSet::new(),
            cache_hits: 0,
            evaluated_nodes: 0,
            reports: HashMap::new(),
            boolean_report: None,
            flatten: false,
            flattened: HashMap::new(),
            regions: crate::regions::RegionMemo::default(),
        }
    }

    /// The largest slab width of the meshes flattened beneath a node.
    fn flattened_of(&self, node: NodeId) -> Scalar {
        self.flattened.get(&node).copied().unwrap_or(0.0)
    }

    /// Record the largest slab width flattened beneath a node, if any.
    fn set_flattened(&mut self, node: NodeId, width: Scalar) {
        if width > 0.0 {
            self.flattened.insert(node, width);
        }
    }

    /// A mesh operand as the exact polyhedron of its triangle mesh, with
    /// the slab width its warped faces were flattened by (#266).
    fn flattened_mesh(&self, node: &GeometryNode) -> GeomResult<(ExactBRep, Scalar)> {
        match node {
            GeometryNode::PolygonMesh(mesh) => {
                // A keyhole face's Steiner points off an axis plane (#283)
                // move the mesh off the cover by at most their slab width,
                // the same kind of bound as a warp: flattened by either.
                let (triangles, warp, steiner_offset) =
                    crate::compiler::compile_authored_polygons(mesh, self.options)?;
                let width = warp.unwrap_or(0.0).max(steiner_offset.unwrap_or(0.0));
                Ok((polyhedral::from_triangles(&triangles)?, width))
            }
            GeometryNode::TriMesh(mesh) => Ok((polyhedral::from_triangles(mesh)?, 0.0)),
            GeometryNode::BRep(brep) => {
                let (triangles, closure, deviation) = crate::brep::tessellate(
                    brep,
                    self.graph,
                    self.options.tolerance(),
                    crate::compiler::chord_error(self.options),
                )?;
                if closure != axiolid_mesh_compile_contract::MeshClosure::Solid {
                    return Err(unsupported(
                        "exact boolean over a B-rep operand that bounds no solid",
                    ));
                }
                let warp = deviation.polyhedral_warp().ok_or_else(|| {
                    unsupported(
                        "exact boolean over a B-rep operand with a face that is neither a plane \
                         with straight edges nor a warped face without a surface",
                    )
                })?;
                Ok((polyhedral::from_triangles(&triangles)?, warp))
            }
            other => Err(unsupported(other.family().name())),
        }
    }

    /// What the booleans beneath a compiled node read within tolerance.
    fn report_of(&self, node: NodeId) -> BooleanReport {
        self.reports.get(&node).cloned().unwrap_or_default()
    }

    /// Record a node's report, if anything was read or a rounding floor
    /// applied (#244).
    fn set_report(&mut self, node: NodeId, report: BooleanReport) {
        if !report.is_exact() || report.rounding_floor() > 0.0 {
            self.reports.insert(node, report);
        }
    }

    fn compile(&mut self, root: NodeId) -> GeomResult<ExactBRep> {
        self.body(root)?.solid()
    }

    /// What `root` compiles to.
    ///
    /// A graph's depth is its producer's choice, so the bodies are evaluated
    /// from an explicit stack, each node after its [`Self::operands`]
    /// (#485): by the time [`Self::body_uncached`] asks for an operand it is in
    /// the cache or among the refused, and the call stack stays flat.
    fn body(&mut self, root: NodeId) -> GeomResult<Body> {
        if let Some(cached) = self.cache.get(&root) {
            self.cache_hits += 1;
            return Ok(cached.clone());
        }
        if let Some(refusal) = self.refused.get(&root) {
            return Err(refusal.clone());
        }
        if self.active.contains(&root) {
            return Err(GeomError::InvalidInput(format!(
                "exact compilation cycle reached at node {root:?}"
            )));
        }
        // Each node twice: once to put its operands above it, once to be
        // evaluated when they are done.
        let mut stack = vec![(root, false)];
        while let Some((node, ready)) = stack.pop() {
            if !ready {
                if self.settled(node) || !self.active.insert(node) {
                    continue;
                }
                stack.push((node, true));
                let operands = self.operands(node);
                stack.extend(operands.into_iter().rev().flatten().map(|id| (id, false)));
                continue;
            }
            self.evaluated_nodes += 1;
            let result = self.body_uncached(node);
            self.active.remove(&node);
            match result {
                Ok(body) => {
                    self.cache.insert(node, body);
                }
                Err(refusal) => {
                    self.refused.insert(node, refusal);
                }
            }
        }
        match (self.cache.get(&root), self.refused.get(&root)) {
            (Some(body), _) => Ok(body.clone()),
            (None, Some(refusal)) => Err(refusal.clone()),
            (None, None) => Err(GeomError::InvalidInput(format!(
                "exact compilation did not reach node {root:?}"
            ))),
        }
    }

    /// The node `error`, the refusal of `root`, arose at: a node is refused for its
    /// operand's reason, unless the reason is its own.
    fn refused_at(&self, root: NodeId, error: &GeomError) -> NodeId {
        let mut at = root;
        loop {
            let mut operands = self.operands(at).into_iter().flatten();
            match operands.find(|operand| self.refused.get(operand) == Some(error)) {
                Some(operand) => at = operand,
                None => return at,
            }
        }
    }

    fn settled(&self, node: NodeId) -> bool {
        self.cache.contains_key(&node) || self.refused.contains_key(&node)
    }

    /// The nodes whose bodies [`Self::body_uncached`] asks for. One left out
    /// would still be evaluated, by a nested call.
    fn operands(&self, node: NodeId) -> [Option<NodeId>; 2] {
        match self.graph.get(node) {
            Some(GeometryNode::Instance(instance)) => [Some(instance.source), None],
            Some(GeometryNode::InstanceAtStation(placed)) => [Some(placed.source), None],
            Some(GeometryNode::SolidOperation(SolidOperation::Boolean {
                left,
                right,
                operator,
            })) => self.boolean_operands(*left, *right, *operator),
            _ => [None, None],
        }
    }

    fn body_uncached(&mut self, root: NodeId) -> GeomResult<Body> {
        let node = self.graph.get(root).ok_or_else(|| {
            GeomError::InvalidInput(format!("node {root:?} does not belong to this graph"))
        })?;

        match node {
            GeometryNode::SolidOperation(SolidOperation::Extrusion {
                profile,
                direction,
                depth,
            }) => {
                let profile_node = self.graph.get(*profile).ok_or_else(|| {
                    GeomError::InvalidInput(format!(
                        "extrusion profile {profile:?} does not belong to this graph"
                    ))
                })?;
                let GeometryNode::Profile(profile) = profile_node else {
                    return Err(unsupported("extrusion profile reference"));
                };
                extrude_profile_exact(profile, *direction, *depth, self.options.tolerance())
                    .map(Body::new)
                    .map_err(remap_construction_error)
            }
            GeometryNode::SolidOperation(SolidOperation::Revolution {
                profile,
                axis_origin,
                axis_direction,
                angle,
            }) => {
                let profile_node = self.graph.get(*profile).ok_or_else(|| {
                    GeomError::InvalidInput(format!(
                        "revolution profile {profile:?} does not belong to this graph"
                    ))
                })?;
                let GeometryNode::Profile(profile) = profile_node else {
                    return Err(unsupported("revolution profile reference"));
                };
                let (solid, moved) = revolve_profile_within_rounding(
                    profile,
                    *axis_origin,
                    *axis_direction,
                    *angle,
                    self.options.tolerance(),
                )
                .map_err(remap_construction_error)?;
                // An axis off the plane, or a contact off the axis, by rounding
                // only: the exact revolution of an input moved by that (#465).
                let kind = ToleranceDecisionKind::RevolutionAxis;
                self.set_report(root, BooleanReport::of_reading(kind, moved, 0.0));
                Ok(Body::new(solid))
            }
            GeometryNode::Primitive(primitive) => {
                primitive::compile(primitive, self.options.tolerance()).map(Body::new)
            }
            GeometryNode::Instance(instance) => {
                let instance = *instance;
                let source = self.body(instance.source)?;
                self.set_report(root, self.report_of(instance.source));
                self.set_flattened(root, self.flattened_of(instance.source));
                // Nothing placed is still nothing.
                let Body::Solid(source) = source else {
                    return Ok(source);
                };
                source
                    .transformed(&instance.transform)
                    .map(Body::new)
                    .map_err(|error| match error {
                        TransformError::NotRigid => {
                            unsupported("exact instance under a scaled or sheared transform")
                        }
                        TransformError::Unsupported(what) => unsupported(what),
                        other => GeomError::InvalidInput(format!("instance transform: {other}")),
                    })
            }
            // An instance in a station's frame (#264): exact only where the
            // frame is (a line basis); any other frame is read at a distance
            // resolved by an estimate, which an exact body must not carry.
            GeometryNode::InstanceAtStation(placed) => {
                let source_id = placed.source;
                let placement = crate::station::placement(self.graph, root)?;
                if !placement.exact {
                    return Err(unsupported(
                        "exact instance at a station whose frame is not exact: the basis is \
                         not a line, so its distance is read by an estimate",
                    ));
                }
                let source = self.body(source_id)?;
                self.set_report(root, self.report_of(source_id));
                self.set_flattened(root, self.flattened_of(source_id));
                let Body::Solid(source) = source else {
                    return Ok(source);
                };
                source
                    .transformed(&placement.transform)
                    .map(Body::new)
                    .map_err(|error| match error {
                        TransformError::Unsupported(what) => unsupported(what),
                        other => GeomError::InvalidInput(format!("instance at a station: {other}")),
                    })
            }
            GeometryNode::SolidOperation(SolidOperation::SweptDisk {
                directrix,
                radius,
                inner_radius,
                parameter_range,
                fillet_radius,
            }) => {
                let tolerance = self.options.tolerance();
                let alone = crate::directrix::exact(
                    self.graph,
                    *directrix,
                    *parameter_range,
                    self.options,
                    unsupported,
                );
                // A single segment or arc has no corners, so a fillet radius
                // has nothing to round there.
                let solid = match alone {
                    Ok(crate::directrix::ExactDirectrix::Segment(start, end)) => {
                        swept_disk_along_line_exact(start, end, *radius, *inner_radius, tolerance)
                    }
                    Ok(crate::directrix::ExactDirectrix::Arc(circle, span)) => {
                        swept_disk_along_arc_exact(&circle, span, *radius, *inner_radius, tolerance)
                    }
                    Err(refused @ GeomError::UnsupportedInput { .. }) => {
                        // A chain of them (#122).
                        let path = crate::directrix::exact_pieces(
                            self.graph,
                            *directrix,
                            *parameter_range,
                            self.options,
                        )?;
                        let Some(path) = path.filter(|path| path.pieces.len() > 1) else {
                            return Err(refused);
                        };
                        let pieces = match *fillet_radius {
                            Some(_) => {
                                pipe_plan(
                                    &path.pieces,
                                    path.closed,
                                    *radius,
                                    *inner_radius,
                                    *fillet_radius,
                                    FILLET_CHORD * *radius,
                                )
                                .map_err(remap_construction_error)?
                                .pieces
                            }
                            None => path.pieces,
                        };
                        swept_disk_along_chain_exact(
                            &pieces,
                            path.closed,
                            *radius,
                            *inner_radius,
                            tolerance,
                        )
                        .map(|chain| {
                            // Joints a hair off are the chain's own, moved.
                            let kind = ToleranceDecisionKind::MergedPoints;
                            let reach = chain_reach(&pieces, *radius);
                            if chain.moved > JOINT_ROUNDING * reach {
                                self.set_report(
                                    root,
                                    BooleanReport::of_reading(kind, chain.moved, 0.0),
                                );
                            }
                            chain.solid
                        })
                    }
                    Err(error) => return Err(error),
                };
                solid.map(Body::new).map_err(remap_construction_error)
            }
            GeometryNode::SolidOperation(SolidOperation::FixedReferenceSweep {
                profile,
                directrix,
                reference_direction,
                parameter_range,
            }) => {
                let Some(GeometryNode::Profile(profile)) = self.graph.get(*profile) else {
                    return Err(unsupported("sweep profile reference"));
                };
                let path = crate::directrix::fixed_reference_pieces(
                    self.graph,
                    *directrix,
                    *parameter_range,
                    self.options,
                )?;
                let path = path.ok_or_else(|| {
                    unsupported("exact fixed-reference sweep along other than segments and arcs")
                })?;
                let tolerance = self.options.tolerance();
                // Rings within a chord of the profile reach as far but for it.
                let chord = self.options.chord_error().unwrap_or(tolerance.linear());
                let rings = axiolid_construct::profile::profile_rings(profile, chord, tolerance)
                    .map_err(remap_construction_error)?;
                let reach = axiolid_construct::pipe::ring_reach(&rings) + chord;
                let (solid, moved) = fixed_reference::compile(
                    profile,
                    reach,
                    &path,
                    *reference_direction,
                    tolerance,
                )?;
                if moved > 0.0 {
                    let joints = ToleranceDecisionKind::MergedPoints;
                    let reading = BooleanReport::of_reading(joints, moved, 0.0);
                    self.set_report(root, reading);
                }
                Ok(Body::new(solid))
            }
            GeometryNode::SolidOperation(SolidOperation::Boolean {
                left,
                right,
                operator,
            }) => {
                let (left, right, operator) = (*left, *right, *operator);
                let body = self.compile_boolean(left, right, operator)?;
                let own = self.boolean_report.take().unwrap_or_default();
                let report = self
                    .report_of(left)
                    .merged(&self.report_of(right))
                    .merged(&own);
                self.set_report(root, report);
                let width = self.flattened_of(left).max(self.flattened_of(right));
                self.set_flattened(root, width);
                Ok(body)
            }
            // Only for a boolean's report (#266): a mesh operand flattened
            // to the exact polyhedron of its triangles.
            GeometryNode::PolygonMesh(_) | GeometryNode::TriMesh(_) | GeometryNode::BRep(_)
                if self.flatten =>
            {
                let (body, width) = self.flattened_mesh(node)?;
                self.set_flattened(root, width);
                Ok(Body::new(body))
            }
            // A constant section along a line or a horizontal circle, and a
            // linear taper along a line, have closed forms (#247).
            GeometryNode::SolidOperation(SolidOperation::StationedSpine {
                directrix,
                sections,
                frame,
            }) => {
                let sections: Vec<_> = sections.iter().copied().map(Into::into).collect();
                crate::station::stationed_spine_exact(
                    self.graph,
                    *directrix,
                    &sections,
                    *frame,
                    self.options,
                    unsupported,
                )
                .map(Body::new)
            }
            GeometryNode::SolidOperation(SolidOperation::SectionsAtStations {
                directrix,
                sections,
                frame,
            }) => crate::station::stationed_spine_exact(
                self.graph,
                *directrix,
                sections,
                *frame,
                self.options,
                unsupported,
            )
            .map(Body::new),
            _ => Err(unsupported(node.family().name())),
        }
    }
}

/// The chord a pipe's plan is asked for, of its radius: it lays fillets where
/// they are whatever the chord.
const FILLET_CHORD: axiolid_core::Scalar = 0.01;

/// What rounding leaves of a joint between two pieces, of how far out they
/// reach: more is a gap or a turn of the directrix as given.
const JOINT_ROUNDING: axiolid_core::Scalar = 1e-14;

/// How far from the origin a chain reaches, or how large it is.
fn chain_reach(pieces: &[PathPiece], radius: axiolid_core::Scalar) -> axiolid_core::Scalar {
    let ends = pieces.iter().flat_map(|p| [p.start_point(), p.end_point()]);
    let out = ends.map(|p| p.abs().max_element());
    out.fold(radius.max(1.0), axiolid_core::Scalar::max)
}

fn remap_construction_error(error: GeomError) -> GeomError {
    match error {
        GeomError::UnsupportedInput { input, .. } => unsupported(input),
        error => error,
    }
}

/// Resolve a swept disk's directrix exactly as [`ReferenceExactCompiler`]
/// reads it for `SolidOperation::SweptDisk` (#230).
///
/// `directrix` and `parameter_range` are the swept disk's own fields. The
/// result is one straight segment or one circular arc, read with the same
/// trim, sense and range conventions as the mesh compiler's sampled path, so
/// an exact boundary built from it matches what both compilers produce.
/// Accepted: a bounded line, a two-point polyline, a circle or a sub-range of
/// one, a trim of a line or circle (across the seam included), and a
/// one-segment composite. Refused with `GeomError::UnsupportedInput` naming
/// the input: directrices with corners, other curve families and unbounded
/// lines; invalid or empty ranges are `InvalidInput` or `Degenerate`.
pub fn exact_directrix(
    graph: &GeometryGraph,
    directrix: NodeId,
    parameter_range: Option<(Scalar, Scalar)>,
    options: &ExecutionOptions,
) -> GeomResult<crate::directrix::ExactDirectrix> {
    crate::directrix::exact(graph, directrix, parameter_range, options, unsupported)
}

fn unsupported(input: &'static str) -> GeomError {
    GeomError::UnsupportedInput {
        backend: ReferenceExactCompiler::ID,
        operation: Operation::GraphCompilation,
        input,
    }
}

#[cfg(test)]
mod family_name_tests {
    use super::SOLID_FAMILY_NAMES;
    use axiolid_model::NodeFamily;

    /// The exported table is the solid operations' part of the model's own list.
    #[test]
    fn the_exported_table_holds_the_model_s_solid_operations() {
        let at = |family| NodeFamily::ALL.iter().position(|&f| f == family).unwrap();
        let (first, last) = (
            at(NodeFamily::Extrusion),
            at(NodeFamily::BoundedHalfSpaceAlongZ),
        );
        let names: Vec<&str> = NodeFamily::ALL[first..=last]
            .iter()
            .map(|f| f.name())
            .collect();
        assert_eq!(names, SOLID_FAMILY_NAMES);
        assert_eq!(NodeFamily::ALL[last + 1], NodeFamily::BRep);
    }
}

#[cfg(test)]
mod tests {
    use axiolid_core::{Tolerance, Vec3};
    use axiolid_model::GeometryGraphBuilder;
    use axiolid_profile::{Profile, RectangleProfile};

    use super::*;

    #[test]
    fn duplicate_roots_hit_the_exact_result_cache() {
        let mut builder = GeometryGraphBuilder::new();
        let profile = builder
            .push(GeometryNode::Profile(Profile::Rectangle(
                RectangleProfile {
                    x: 2.0,
                    y: 1.0,
                    thickness: None,
                    outer_radius: None,
                    inner_radius: None,
                },
            )))
            .unwrap();
        let root = builder
            .push(GeometryNode::SolidOperation(SolidOperation::Extrusion {
                profile,
                direction: Vec3::Z,
                depth: 1.0,
            }))
            .unwrap();
        let graph = builder.finish(vec![root]).unwrap();
        let options = ExecutionOptions::new(Tolerance::METRE);
        let mut compilation = ExactCompilation::new(&graph, &options);

        let first = compilation.compile(root).unwrap();
        let second = compilation.compile(root).unwrap();

        assert_eq!(first, second);
        assert_eq!(compilation.evaluated_nodes, 1);
        assert_eq!(compilation.cache_hits, 1);
        assert_eq!(compilation.cache.len(), 1);
    }
}

/// The name of every family of [`SolidOperation`], as a refusal gives it: those
/// of [`axiolid_model::NodeFamily`], in its order.
pub const SOLID_FAMILY_NAMES: &[&str] = &[
    "extrusion",
    "tapered extrusion",
    "revolution",
    "tapered revolution",
    "swept disk",
    "fixed-reference sweep",
    "surface-curve sweep",
    "sectioned spine",
    "boolean",
    "bounded half-space",
    "station-placed spine",
    "spine with sections at stations",
    "bounded half-space along z",
];
