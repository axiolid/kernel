//! What the graph holds besides the compiled root does not change its mesh.
//!
//! A wall whose front leans by a rounding residue (`7.1e-15` over 3 m) is cut
//! by two openings flush with the plane it leans off. Each cut leaves a skin
//! within rounding, which waits for the root of the chain of cuts. A placed
//! copy of the first cut's result, which the root does not use, ended the
//! chain early, and the second cut was refused as a tangent void (#581).
//! Whether a cut waits is for its reader to say, so one that is read both ways
//! is built for each.

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{BooleanOperator, Interval, Point2, Tolerance, Transform3, Vec3};
use axiolid_curve::{Curve2, Line2};
use axiolid_mesh::TriMesh;
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::ReferenceMeshCompiler;
use axiolid_mesh_compile_contract::MeshCompiler;
use axiolid_model::{
    GeometryGraph, GeometryGraphBuilder, GeometryNode, Instance, NodeId, SolidOperation,
};
use axiolid_profile::{Contour, ContourProfile, Profile, ProfileSegment};

fn prism(b: &mut GeometryGraphBuilder, points: &[(f64, f64)], depth: f64) -> NodeId {
    let at = |i: usize| Point2::new(points[i % points.len()].0, points[i % points.len()].1);
    let segments = (0..points.len())
        .map(|i| ProfileSegment {
            curve: Curve2::Line(Line2 {
                origin: at(i),
                direction: at(i + 1) - at(i),
            }),
            domain: Interval::new(0.0, 1.0),
            same_sense: true,
        })
        .collect();
    let outer = Contour::new(segments);
    let profile = GeometryNode::Profile(Profile::Contour(ContourProfile {
        outer,
        holes: vec![],
    }));
    let profile = b.push(profile).unwrap();
    let direction = Vec3::Z;
    let solid = SolidOperation::Extrusion {
        profile,
        direction,
        depth,
    };
    b.push(GeometryNode::SolidOperation(solid)).unwrap()
}

/// A wall less two flush openings, one after the other. With `placed` a further
/// node of the graph is a placed copy of the wall less the first opening.
struct Wall {
    graph: GeometryGraph,
    once: NodeId,
    twice: NodeId,
    placed: Option<NodeId>,
}

fn wall(with_placed: bool) -> Wall {
    let mut b = GeometryGraphBuilder::new();
    // The front edge leans by a rounding residue.
    let outline = [
        (-0.1016, 0.0),
        (2.9855142999999997, -7.1054274e-15),
        (2.9855142999999997, 0.0508),
        (-0.1016, 0.0508),
    ];
    let whole = prism(&mut b, &outline, 3.048);
    let cut = |b: &mut GeometryGraphBuilder, body, x: f64| {
        let mut ring = [(-0.381, 0.0), (-0.381, 2.0), (0.381, 2.0), (0.381, 0.0)];
        if x < 1.0 {
            ring.rotate_left(2);
        }
        let source = prism(b, &ring, 0.0508);
        let at = Vec3::new(x, 0.0, 0.0);
        let transform = Transform3::from_cols(Vec3::NEG_X, Vec3::Z, Vec3::Y, at);
        let right = b
            .push(GeometryNode::Instance(Instance { source, transform }))
            .unwrap();
        let cut = SolidOperation::Boolean {
            left: body,
            right,
            operator: BooleanOperator::Difference,
        };
        b.push(GeometryNode::SolidOperation(cut)).unwrap()
    };
    let once = cut(&mut b, whole, 1.4784696);
    let placed = with_placed.then(|| {
        let transform = Transform3::from_translation(Vec3::new(5.0, 0.0, 0.0));
        let instance = Instance {
            source: once,
            transform,
        };
        b.push(GeometryNode::Instance(instance)).unwrap()
    });
    let twice = cut(&mut b, once, 0.46107313);
    // The roots name every body: that a cut is one ends no chain either.
    let roots = [Some(once), placed, Some(twice)];
    let graph = b.finish(roots.into_iter().flatten().collect()).unwrap();
    Wall {
        graph,
        once,
        twice,
        placed,
    }
}

fn compiler() -> ReferenceMeshCompiler<BoolmeshBoolean> {
    ReferenceMeshCompiler::new(BoolmeshBoolean::new())
}

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::MILLIMETRE)
}

fn alone(wall: &Wall, root: NodeId) -> TriMesh {
    compiler()
        .compile_mesh(&wall.graph, root, &options())
        .unwrap()
}

#[test]
fn a_node_the_root_does_not_use_changes_nothing() {
    let (bare, more) = (wall(false), wall(true));
    assert_eq!(alone(&bare, bare.twice), alone(&more, more.twice));
    assert_eq!(alone(&bare, bare.once), alone(&more, more.once));
}

#[test]
fn a_cut_read_by_its_chain_and_by_others_is_built_for_each() {
    // In the chain the first cut's skin waits; placed, or asked for itself, it is
    // decided. In one call the roots share what was built, in any order.
    let more = wall(true);
    let placed = more.placed.unwrap();
    let all = [more.twice, placed, more.once];
    let want: Vec<TriMesh> = all.iter().map(|&root| alone(&more, root)).collect();
    // The placed copy is the decided cut, not the one that waits.
    assert_eq!(want[1].indices, want[2].indices);
    assert_eq!(want[1].positions.len(), want[2].positions.len());
    for order in [[0, 1, 2], [2, 1, 0], [1, 0, 2]] {
        let roots = order.map(|k: usize| all[k]);
        let got = compiler()
            .compile_mesh_batch(&more.graph, &roots, &options())
            .unwrap();
        for (k, mesh) in order.into_iter().zip(&got) {
            assert_eq!(mesh, &want[k], "root {k} in {order:?}");
        }
    }
}

#[cfg(feature = "cache")]
#[test]
fn a_kept_cut_serves_only_readers_of_its_kind() {
    use axiolid_mesh_compile::CachedMeshCompiler;
    for order in [[0, 1, 2], [2, 1, 0], [1, 0, 2]] {
        let mut cached = CachedMeshCompiler::new(compiler());
        for k in order {
            // A graph of its own for each.
            let wall = wall(true);
            let root = [wall.twice, wall.placed.unwrap(), wall.once][k];
            let done = cached.compile(&wall.graph, &[root], &options()).unwrap();
            assert_eq!(
                done.outcomes[0].mesh,
                alone(&wall, root),
                "{k} in {order:?}"
            );
        }
    }
}
