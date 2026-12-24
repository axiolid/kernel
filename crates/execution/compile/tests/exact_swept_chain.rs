//! Swept disks along smooth chains compiled exactly (#122): bent bars as a graph states them, their
//! corners rounded, cut and taken from other bodies, and as what their meshes are measured against.

use std::f64::consts::{FRAC_PI_2, PI};

use axiolid_brep::ExactBRep;
use axiolid_brep_audit::geometric_audit;
use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{BooleanOperator, Frame3, Point3, Scalar, Tolerance, Transform3, Vec3};
use axiolid_curve::{Circle3, Curve3, Polyline3};
use axiolid_exact_compile_contract::ExactCompiler;
use axiolid_measure::exact_properties;
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::{ReferenceExactCompiler, ReferenceMeshCompiler};
use axiolid_model::{
    CurveRelation, CurveSegment, GeometryGraphBuilder, GeometryNode, Instance, NodeId,
    SolidOperation, Transition, TrimSelector, TrimmingPreference,
};
use axiolid_primitive::Primitive;

type Builder = GeometryGraphBuilder;

fn options(chord: Scalar) -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::new(chord, 1e-6).expect("a tolerance"))
}

fn exact(build: impl FnOnce(&mut Builder) -> NodeId) -> Result<ExactBRep, GeomError> {
    let mut b = Builder::new();
    let root = build(&mut b);
    let graph = b.finish(vec![root]).expect("a graph");
    ReferenceExactCompiler::new().compile_exact(
        &graph,
        root,
        &ExecutionOptions::new(Tolerance::METRE),
    )
}

fn volume(solid: &ExactBRep) -> Scalar {
    assert!(geometric_audit(solid, Tolerance::METRE).is_consistent());
    exact_properties(solid, Tolerance::METRE)
        .expect("measured")
        .signed_volume
}

fn push(b: &mut Builder, node: GeometryNode) -> NodeId {
    b.push(node).expect("a node")
}

fn polyline(b: &mut Builder, points: &[[Scalar; 3]], closed: bool) -> NodeId {
    let points = points.iter().map(|p| Point3::from_array(*p)).collect();
    push(
        b,
        GeometryNode::Curve3(Curve3::Polyline(Polyline3 { points, closed })),
    )
}

fn swept(
    b: &mut Builder,
    directrix: NodeId,
    radius: Scalar,
    bore: Option<Scalar>,
    fillet: Option<Scalar>,
) -> NodeId {
    push(
        b,
        GeometryNode::SolidOperation(SolidOperation::SweptDisk {
            directrix,
            radius,
            inner_radius: bore,
            parameter_range: None,
            fillet_radius: fillet,
        }),
    )
}

/// One metre along x, a quarter round of 0.2 to the left, and half a metre along y.
fn bent(b: &mut Builder) -> NodeId {
    let first = polyline(b, &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], false);
    let circle = push(
        b,
        GeometryNode::Curve3(Curve3::Circle(Circle3 {
            frame: Frame3 {
                origin: Point3::new(1.0, 0.2, 0.0),
                x: Vec3::X,
                y: Vec3::Y,
                z: Vec3::Z,
            },
            radius: 0.2,
        })),
    );
    let at = |angle: Scalar| TrimSelector::Parameter(angle);
    let round = push(
        b,
        GeometryNode::CurveRelation(CurveRelation::Trimmed {
            basis: circle,
            start: vec![at(3.0 * FRAC_PI_2)],
            end: vec![at(2.0 * PI)],
            sense_agreement: true,
            preference: TrimmingPreference::Parameter,
        }),
    );
    // Given the wrong way round, and used so.
    let last = polyline(b, &[[1.2, 0.7, 0.0], [1.2, 0.2, 0.0]], false);
    let segments = [(first, true), (round, true), (last, false)];
    let segments = segments.map(|(curve, same_sense)| CurveSegment {
        curve,
        same_sense,
        transition: Transition::Continuous,
    });
    push(
        b,
        GeometryNode::CurveRelation(CurveRelation::Composite {
            segments: segments.to_vec(),
        }),
    )
}

const LONG: Scalar = 1.5 + 0.1 * PI;

#[test]
fn a_bent_bar_is_exact() {
    for (radius, bore) in [(0.02, None), (0.05, Some(0.03))] {
        let bar = exact(|b| {
            let path = bent(b);
            swept(b, path, radius, bore, None)
        })
        .expect("a bar");
        let inner = bore.unwrap_or(0.0);
        let want = PI * (radius * radius - inner * inner) * LONG;
        assert!((volume(&bar) / want - 1.0).abs() < 1e-9);
    }
}

/// Corners rounded by a fillet radius, open and round a stirrup; without one they are mitred.
#[test]
fn corners_are_exact() {
    let points = [
        [0.0, 0.0, 1.0],
        [0.4, 0.0, 1.0],
        [0.4, 0.6, 1.0],
        [0.0, 0.6, 1.0],
    ];
    let radius = 0.01;
    for (closed, corners, straight) in [(false, 2.0, 1.4), (true, 4.0, 2.0)] {
        let sweep = |fillet| {
            exact(|b| {
                let path = polyline(b, &points, closed);
                swept(b, path, radius, None, fillet)
            })
        };
        let long = straight - corners * 2.0 * 0.05 + corners * 0.05 * FRAC_PI_2;
        let bar = sweep(Some(0.05)).expect("a bar");
        assert!((volume(&bar) / (PI * radius * radius * long) - 1.0).abs() < 1e-9);
        // Mitred without one.
        let bar = sweep(None).expect("a bar");
        assert!((volume(&bar) / (PI * radius * radius * straight) - 1.0).abs() < 1e-9);
    }
}

/// A block round the bend loses the bar, which goes in by one face and out by another.
#[test]
fn a_bent_bar_is_an_operand() {
    let place = Transform3::from_translation(Vec3::new(3.0, -5.0, 2.0))
        * Transform3::from_axis_angle(Vec3::new(1.0, 2.0, 3.0).normalize(), 0.9);
    // From x = 0.7 to 1.5 and y = -0.3 to 0.5.
    let within = 0.3 + 0.1 * PI + 0.3;
    for (at, off) in [(Transform3::IDENTITY, 0.0), (place, 0.0), (place, 0.013)] {
        for operator in [BooleanOperator::Difference, BooleanOperator::Intersection] {
            let solid = exact(|b| {
                let block = Primitive::Block {
                    x: 0.8,
                    y: 0.8,
                    z: 0.4,
                };
                let block = push(b, GeometryNode::Primitive(block));
                let transform = at * Transform3::from_translation(Vec3::new(1.1, 0.1, off));
                let left = push(
                    b,
                    GeometryNode::Instance(Instance {
                        source: block,
                        transform,
                    }),
                );
                let path = bent(b);
                let bar = swept(b, path, 0.03, None, None);
                let right = push(
                    b,
                    GeometryNode::Instance(Instance {
                        source: bar,
                        transform: at,
                    }),
                );
                push(
                    b,
                    GeometryNode::SolidOperation(SolidOperation::Boolean {
                        left,
                        right,
                        operator,
                    }),
                )
            })
            .unwrap_or_else(|e| panic!("{off} {operator:?}: {e}"));
            let bar = PI * 0.0009 * within;
            let want = if operator == BooleanOperator::Difference {
                0.256 - bar
            } else {
                bar
            };
            let got = volume(&solid);
            assert!(
                (got - want).abs() < 1e-9,
                "{off} {operator:?}: {got} {want}"
            );
        }
    }
}

/// An elbow with a mitre, hollow or not, cut along the plane it lies in has half its volume, and cut by a
/// block over one leg that leg's: through the ellipse, and clear of it.
#[test]
fn a_mitred_elbow_is_cut() {
    let place = Transform3::from_translation(Vec3::new(-7.0, 4.0, 1.0))
        * Transform3::from_axis_angle(Vec3::new(2.0, -1.0, 1.0).normalize(), 1.3);
    for at in [Transform3::IDENTITY, place] {
        for bore in [None, Some(0.06)] {
            let inner = bore.unwrap_or(0.0);
            let disk = PI * (0.01 - inner * inner);
            let halves = (Vec3::new(0.0, 0.0, 2.0), 1.0 * disk);
            let leg = (Vec3::new(-1.5, 0.0, 0.0), 0.5 * disk);
            for (to, want) in [halves, leg] {
                let solid = exact(|b| {
                    let points = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
                    let path = polyline(b, &points, false);
                    let elbow = swept(b, path, 0.1, bore, None);
                    let left = push(
                        b,
                        GeometryNode::Instance(Instance {
                            source: elbow,
                            transform: at,
                        }),
                    );
                    let block = Primitive::Block {
                        x: 4.0,
                        y: 4.0,
                        z: 4.0,
                    };
                    let block = push(b, GeometryNode::Primitive(block));
                    let transform = at * Transform3::from_translation(to);
                    let right = push(
                        b,
                        GeometryNode::Instance(Instance {
                            source: block,
                            transform,
                        }),
                    );
                    let operator = BooleanOperator::Intersection;
                    push(
                        b,
                        GeometryNode::SolidOperation(SolidOperation::Boolean {
                            left,
                            right,
                            operator,
                        }),
                    )
                })
                .unwrap_or_else(|e| panic!("{bore:?} {to}: {e}"));
                let got = volume(&solid);
                assert!((got - want).abs() < 1e-9, "{bore:?} {to}: {got} {want}");
            }
        }
    }
}

/// The mesh of a block less a bent bar is measured against their exact difference.
#[test]
fn its_mesh_has_a_proven_deviation() {
    let mut b = Builder::new();
    let left = push(
        &mut b,
        GeometryNode::Primitive(Primitive::Block {
            x: 3.0,
            y: 0.5,
            z: 0.4,
        }),
    );
    let path = bent(&mut b);
    let right = swept(&mut b, path, 0.05, None, None);
    let operator = BooleanOperator::Difference;
    let root = push(
        &mut b,
        GeometryNode::SolidOperation(SolidOperation::Boolean {
            left,
            right,
            operator,
        }),
    );
    let graph = b.finish(vec![root]).expect("a graph");
    let (_, report) = ReferenceMeshCompiler::new(BoolmeshBoolean::new())
        .compile_mesh_with_deviation(&graph, root, &options(5e-3))
        .expect("a mesh");
    assert!(report.meets_requested(), "{report:?}");
}
