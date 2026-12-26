//! What the graph holds besides the compiled root does not change its mesh.
//!
//! A wall whose front leans by a rounding residue (`7.1e-15` over 3 m) is cut
//! by two openings flush with the plane it leans off. Each cut leaves a skin
//! within rounding, which waits for the root of the chain of cuts. A placed
//! copy of the first cut's result, which the root does not use, ended the
//! chain early, and the second cut was refused as a tangent void.

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{BooleanOperator, Interval, Point2, Tolerance, Transform3, Vec3};
use axiolid_curve::{Curve2, Line2};
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::ReferenceMeshCompiler;
use axiolid_mesh_compile_contract::MeshCompiler;
use axiolid_model::{GeometryGraphBuilder, GeometryNode, Instance, NodeId, SolidOperation};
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

/// Vertices of a wall less two flush openings. `placed` adds a node the root
/// does not use: a placed copy of the wall less the first opening.
fn wall(placed: bool) -> Result<usize, String> {
    let mut b = GeometryGraphBuilder::new();
    // The front edge leans by a rounding residue.
    let outline = [
        (-0.1016, 0.0),
        (2.9855142999999997, -7.1054274e-15),
        (2.9855142999999997, 0.0508),
        (-0.1016, 0.0508),
    ];
    let mut body = prism(&mut b, &outline, 3.048);
    for x in [1.4784696, 0.46107313] {
        let mut ring = [(-0.381, 0.0), (-0.381, 2.0), (0.381, 2.0), (0.381, 0.0)];
        if x < 1.0 {
            ring.rotate_left(2);
        }
        let source = prism(&mut b, &ring, 0.0508);
        let at = Vec3::new(x, 0.0, 0.0);
        let transform = Transform3::from_cols(Vec3::NEG_X, Vec3::Z, Vec3::Y, at);
        let right = b
            .push(GeometryNode::Instance(Instance { source, transform }))
            .unwrap();
        let operator = BooleanOperator::Difference;
        let cut = SolidOperation::Boolean {
            left: body,
            right,
            operator,
        };
        body = b.push(GeometryNode::SolidOperation(cut)).unwrap();
        if placed && x > 1.0 {
            let transform = Transform3::from_translation(Vec3::new(5.0, 0.0, 0.0));
            b.push(GeometryNode::Instance(Instance {
                source: body,
                transform,
            }))
            .unwrap();
        }
    }
    let graph = b.finish(vec![body]).unwrap();
    ReferenceMeshCompiler::new(BoolmeshBoolean::new())
        .compile_mesh(&graph, body, &ExecutionOptions::new(Tolerance::MILLIMETRE))
        .map(|mesh| mesh.positions.len())
        .map_err(|error| error.to_string())
}

#[test]
fn a_node_the_root_does_not_use_changes_nothing() {
    assert_eq!(wall(false), wall(true));
}
