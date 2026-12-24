//! Fixed-reference sweeps of profiles along chains of segments and arcs, compiled exactly (#122): handrails,
//! curbs, ring beams. By Pappus a piece's volume is the profile's area by the way of its centroid.

use std::f64::consts::{FRAC_PI_2, PI};

use axiolid_brep::ExactBRep;
use axiolid_brep_audit::geometric_audit;
use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{BooleanOperator, Frame3, Point2, Point3, Scalar, Tolerance, Transform3, Vec3};
use axiolid_curve::{Circle3, Curve2, Curve3, Line2, Polyline3};
use axiolid_exact_compile_contract::ExactCompiler;
use axiolid_measure::exact_properties;
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::{ReferenceExactCompiler, ReferenceMeshCompiler};
use axiolid_model::{
    CurveRelation, CurveSegment, GeometryGraphBuilder, GeometryNode, Instance, NodeId,
    SolidOperation, Transition, TrimSelector, TrimmingPreference,
};
use axiolid_primitive::Primitive;
use axiolid_profile::{
    CircleProfile, Contour, ContourProfile, Profile, ProfileSegment, RectangleProfile,
};

const TOL: Tolerance = Tolerance::METRE;

fn push(b: &mut GeometryGraphBuilder, node: GeometryNode) -> NodeId {
    b.push(node).expect("a node")
}

/// A chain in the plane `z = 0`, laid step by step from the origin along x.
#[derive(Clone, Copy)]
enum Step {
    On(Scalar),
    /// A bend's radius, and its turn, to the left over zero.
    Bend(Scalar, Scalar),
}
use Step::{Bend, On};

/// The chain as a composite curve.
fn chain(b: &mut GeometryGraphBuilder, steps: &[Step]) -> NodeId {
    let (mut at, mut heading) = (Point3::ZERO, 0.0_f64);
    let mut segments = Vec::new();
    for step in steps {
        let along = Vec3::new(heading.cos(), heading.sin(), 0.0);
        let curve = match *step {
            On(long) => {
                let from = at;
                at += along * long;
                let points = vec![from, at];
                push(
                    b,
                    GeometryNode::Curve3(Curve3::Polyline(Polyline3 {
                        points,
                        closed: false,
                    })),
                )
            }
            Bend(radius, turn) => {
                let z = Vec3::Z * turn.signum();
                let centre = at + z.cross(along) * radius;
                let x = (at - centre) / radius;
                let frame = Frame3 {
                    origin: centre,
                    x,
                    y: z.cross(x),
                    z,
                };
                let circle = push(
                    b,
                    GeometryNode::Curve3(Curve3::Circle(Circle3 { frame, radius })),
                );
                let (sin, cos) = turn.abs().sin_cos();
                at = centre + (x * cos + frame.y * sin) * radius;
                heading += turn;
                push(
                    b,
                    GeometryNode::CurveRelation(CurveRelation::Trimmed {
                        basis: circle,
                        start: vec![TrimSelector::Parameter(0.0)],
                        end: vec![TrimSelector::Parameter(turn.abs())],
                        sense_agreement: true,
                        preference: TrimmingPreference::Parameter,
                    }),
                )
            }
        };
        segments.push(CurveSegment {
            curve,
            same_sense: true,
            transition: Transition::Continuous,
        });
    }
    push(
        b,
        GeometryNode::CurveRelation(CurveRelation::Composite { segments }),
    )
}

fn sweep(
    b: &mut GeometryGraphBuilder,
    profile: &Profile,
    steps: &[Step],
    reference: Vec3,
) -> NodeId {
    let directrix = chain(b, steps);
    let profile = push(b, GeometryNode::Profile(profile.clone()));
    push(
        b,
        GeometryNode::SolidOperation(SolidOperation::FixedReferenceSweep {
            profile,
            directrix,
            reference_direction: reference,
            parameter_range: None,
        }),
    )
}

fn exact(build: impl FnOnce(&mut GeometryGraphBuilder) -> NodeId) -> Result<ExactBRep, GeomError> {
    let mut b = GeometryGraphBuilder::new();
    let root = build(&mut b);
    let graph = b.finish(vec![root]).expect("a graph");
    ReferenceExactCompiler::new().compile_exact(&graph, root, &ExecutionOptions::new(TOL))
}

fn volume(solid: &ExactBRep) -> Scalar {
    let audit = geometric_audit(solid, TOL);
    assert!(audit.is_consistent(), "{:?}", audit.defects());
    exact_properties(solid, TOL)
        .expect("measured")
        .signed_volume
}

fn rectangle(
    x: Scalar,
    y: Scalar,
    thickness: Option<Scalar>,
    outer_radius: Option<Scalar>,
) -> Profile {
    Profile::Rectangle(RectangleProfile {
        x,
        y,
        thickness,
        outer_radius,
        inner_radius: None,
    })
}

/// An angle of two legs, out of the middle, by its corners.
fn angle_corners() -> [Point2; 6] {
    [
        (0.0, 0.0),
        (0.08, 0.0),
        (0.08, 0.02),
        (0.02, 0.02),
        (0.02, 0.05),
        (0.0, 0.05),
    ]
    .map(|(x, y)| Point2::new(x, y))
}

fn angle() -> Profile {
    let p = angle_corners();
    let line = |a: Point2, b: Point2| ProfileSegment {
        curve: Curve2::Line(Line2 {
            origin: a,
            direction: b - a,
        }),
        domain: axiolid_core::Interval::UNIT,
        same_sense: true,
    };
    Profile::Contour(ContourProfile {
        outer: Contour::new((0..6).map(|k| line(p[k], p[(k + 1) % 6])).collect()),
        holes: Vec::new(),
    })
}

/// How far a point beside the chain goes, `left` of it.
fn way(steps: &[Step], left: Scalar) -> Scalar {
    let of = |step: &Step| match *step {
        On(long) => long,
        Bend(radius, turn) => (radius - left * turn.signum()) * turn.abs(),
    };
    steps.iter().map(of).sum()
}

const RAIL: [Step; 5] = [
    On(1.0),
    Bend(0.3, FRAC_PI_2),
    On(0.4),
    Bend(0.2, -2.0),
    On(0.7),
];

/// The reference square to the plane of the chain (`x` of the profile up), or in it.
#[test]
fn profiles_follow_a_chain() {
    let round = Profile::Circle(CircleProfile {
        radius: 0.05,
        thickness: None,
    });
    let tube = Profile::Circle(CircleProfile {
        radius: 0.05,
        thickness: Some(0.01),
    });
    let fillet = 0.01;
    let cases = [
        ("bar", rectangle(0.1, 0.06, None, None), 0.006, Point2::ZERO),
        (
            "rounded",
            rectangle(0.1, 0.06, None, Some(fillet)),
            0.006 - (4.0 - PI) * fillet * fillet,
            Point2::ZERO,
        ),
        (
            "box",
            rectangle(0.1, 0.06, Some(0.01), None),
            0.006 - 0.08 * 0.04,
            Point2::ZERO,
        ),
        ("round", round, PI * 0.0025, Point2::ZERO),
        ("tube", tube, PI * (0.0025 - 0.0016), Point2::ZERO),
        // 0.08 x 0.02 and 0.02 x 0.03 on it.
        (
            "angle",
            angle(),
            0.0022,
            Point2::new(
                (0.0016 * 0.04 + 0.0006 * 0.01) / 0.0022,
                (0.0016 * 0.01 + 0.0006 * 0.035) / 0.0022,
            ),
        ),
    ];
    for (what, profile, area, centroid) in &cases {
        for reference in [Vec3::Z, -Vec3::Z] {
            let solid = exact(|b| sweep(b, profile, &RAIL, reference))
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            // The profile's y is the way crossed with the reference: to the right for one up.
            let left = -centroid.y * reference.z;
            let want = area * way(&RAIL, left);
            let got = volume(&solid);
            assert!(
                (got / want - 1.0).abs() < 1e-9,
                "{what} {reference}: {got} {want}"
            );
        }
    }
    // In the plane: the same for what is as wide as high.
    let one = rectangle(0.05, 0.05, None, None);
    let slight = [On(0.5), Bend(0.4, 0.7), On(0.5), Bend(0.3, -0.4), On(0.2)];
    let solid = exact(|b| sweep(b, &one, &slight, Vec3::Y)).expect("a bar");
    assert!((volume(&solid) / (0.0025 * way(&slight, 0.0)) - 1.0).abs() < 1e-9);
}

/// A bend given from its end back to its start, as the chain runs it the other way, turns to the right.
#[test]
fn a_bend_given_backwards_is_run_forwards() {
    let profile = angle();
    let there = exact(|b| sweep(b, &profile, &RAIL, Vec3::Z)).expect("a rail");
    let back = exact(|b| {
        let directrix = chain(b, &RAIL);
        // The whole chain backwards: all its bends are run against their curves.
        let segments = vec![CurveSegment {
            curve: directrix,
            same_sense: false,
            transition: Transition::Continuous,
        }];
        let directrix = push(
            b,
            GeometryNode::CurveRelation(CurveRelation::Composite { segments }),
        );
        let profile = push(b, GeometryNode::Profile(profile.clone()));
        push(
            b,
            GeometryNode::SolidOperation(SolidOperation::FixedReferenceSweep {
                profile,
                directrix,
                reference_direction: -Vec3::Z,
                parameter_range: None,
            }),
        )
    })
    .expect("a rail");
    // Turned over as well, the profile is on the same side of the chain.
    assert!((volume(&there) / volume(&back) - 1.0).abs() < 1e-9);
}

/// A reference off square by a hair is read as square, and by how much is told.
#[test]
fn a_reference_a_hair_off_is_told() {
    // A bend alone, so that no joint tells of it.
    let steps = [Bend(0.3, 1.2)];
    for (off, told) in [(1e-16, false), (3e-8, true)] {
        let mut b = GeometryGraphBuilder::new();
        let profile = rectangle(0.1, 0.06, None, None);
        let root = sweep(&mut b, &profile, &steps, Vec3::new(0.0, off, 1.0));
        let graph = b.finish(vec![root]).expect("a graph");
        let (solid, report) = ReferenceExactCompiler::new()
            .compile_exact_with_report(&graph, root, &ExecutionOptions::new(TOL))
            .expect("a rail");
        assert!((volume(&solid) / (0.006 * way(&steps, 0.0)) - 1.0).abs() < 1e-7);
        assert_eq!(report.is_exact(), !told, "{report:?}");
        assert!(
            report.linear() < 1e-6 && (!told || report.linear() > 1e-10),
            "{report:?}"
        );
    }
}

/// Alone, a segment or an arc, and round a loop, which has no caps.
#[test]
fn single_pieces_and_loops() {
    let profile = rectangle(0.1, 0.06, None, None);
    let side = [On(1.0), Bend(0.2, FRAC_PI_2)];
    let ring: Vec<Step> = side
        .iter()
        .chain(&side)
        .chain(&side)
        .chain(&side)
        .copied()
        .collect();
    for (steps, faces) in [(vec![On(2.0)], 6), (vec![Bend(0.5, 1.0)], 6), (ring, 32)] {
        let solid = exact(|b| sweep(b, &profile, &steps, Vec3::Z)).expect("a beam");
        assert!((volume(&solid) / (0.006 * way(&steps, 0.0)) - 1.0).abs() < 1e-9);
        assert_eq!(solid.topology().faces().len(), faces);
    }
}

/// A placed rail is cut off by a block, and its mesh with a cut is measured against the exact one.
#[test]
fn a_rail_is_an_operand() {
    let place = Transform3::from_translation(Vec3::new(5.0, 1.0, -2.0))
        * Transform3::from_axis_angle(Vec3::new(1.0, 1.0, 3.0).normalize(), 0.8);
    let profile = rectangle(0.1, 0.06, None, None);
    let build = |b: &mut GeometryGraphBuilder| {
        let rail = sweep(b, &profile, &RAIL, Vec3::Z);
        let left = push(
            b,
            GeometryNode::Instance(Instance {
                source: rail,
                transform: place,
            }),
        );
        let block = push(
            b,
            GeometryNode::Primitive(Primitive::Block {
                x: 1.0,
                y: 1.0,
                z: 1.0,
            }),
        );
        // All of what lies before x = 0.6.
        let transform = place * Transform3::from_translation(Vec3::new(0.1, 0.0, 0.0));
        let right = push(
            b,
            GeometryNode::Instance(Instance {
                source: block,
                transform,
            }),
        );
        let operator = BooleanOperator::Difference;
        push(
            b,
            GeometryNode::SolidOperation(SolidOperation::Boolean {
                left,
                right,
                operator,
            }),
        )
    };
    let got = volume(&exact(build).expect("a rail"));
    let want = 0.006 * (way(&RAIL, 0.0) - 0.6);
    assert!((got / want - 1.0).abs() < 1e-9, "{got} {want}");
    let mut b = GeometryGraphBuilder::new();
    let root = build(&mut b);
    let graph = b.finish(vec![root]).expect("a graph");
    let options = ExecutionOptions::new(Tolerance::new(2e-3, 1e-6).expect("a tolerance"));
    let (_, report) = ReferenceMeshCompiler::new(BoolmeshBoolean::new())
        .compile_mesh_with_deviation(&graph, root, &options)
        .expect("a mesh");
    assert!(report.meets_requested(), "{report:?}");
}

#[test]
fn what_twists_or_turns_a_corner_is_refused() {
    let profile = rectangle(0.1, 0.06, None, None);
    let oblique = exact(|b| sweep(b, &profile, &RAIL, Vec3::new(0.0, 1.0, 3.0)));
    match oblique {
        Err(GeomError::UnsupportedInput { input, .. }) => {
            assert!(input.contains("oblique"), "{input}")
        }
        other => panic!("{other:?}"),
    }
    let tight = exact(|b| sweep(b, &profile, &[On(1.0), Bend(0.02, 1.0)], Vec3::Z));
    assert!(tight.is_err());
    let corner = exact(|b| {
        let points = [Point3::ZERO, Point3::X, Point3::new(1.0, 1.0, 0.0)].to_vec();
        let directrix = push(
            b,
            GeometryNode::Curve3(Curve3::Polyline(Polyline3 {
                points,
                closed: false,
            })),
        );
        let profile = push(b, GeometryNode::Profile(profile.clone()));
        push(
            b,
            GeometryNode::SolidOperation(SolidOperation::FixedReferenceSweep {
                profile,
                directrix,
                reference_direction: Vec3::Z,
                parameter_range: None,
            }),
        )
    });
    match corner {
        Err(GeomError::InvalidInput(text)) => assert!(text.contains("corner"), "{text}"),
        other => panic!("{other:?}"),
    }
}
