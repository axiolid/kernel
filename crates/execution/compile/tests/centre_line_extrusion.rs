//! A centre-line profile extrudes to a closed solid that faces out (#543).
//!
//! A strip of constant width has the area of its length times its width, bends and curves too, as long
//! as it does not reach itself: what the outside of a bend gains the inside loses.

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{Frame2, Interval, Point2, Tolerance, Vec2, Vec3};
use axiolid_curve::{BSplineCurve2, Circle2, Curve2, KnotSpec, Line2, Polyline2};
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::ReferenceMeshCompiler;
use axiolid_mesh_compile_contract::{MeshClosure, MeshCompiler};
use axiolid_model::{GeometryGraphBuilder, GeometryNode, SolidOperation};
use axiolid_profile::{CenterLineProfile, Contour, Profile, ProfileSegment};

fn segment(curve: Curve2, end: f64) -> ProfileSegment {
    ProfileSegment {
        curve,
        domain: Interval::new(0.0, end),
        same_sense: true,
    }
}

fn line(from: [f64; 2], to: [f64; 2]) -> ProfileSegment {
    let (origin, to) = (Point2::from(from), Point2::from(to));
    segment(
        Curve2::Line(Line2 {
            origin,
            direction: to - origin,
        }),
        1.0,
    )
}

/// The signed volume of the profile's extrusion by `direction`, which must close.
fn extruded(path: Vec<ProfileSegment>, width: f64, direction: Vec3) -> f64 {
    let mut b = GeometryGraphBuilder::new();
    let profile = Profile::CenterLine(CenterLineProfile::from_width(Contour::new(path), width));
    let profile = b.push(GeometryNode::Profile(profile)).unwrap();
    let extrusion = SolidOperation::Extrusion {
        profile,
        direction,
        depth: 1.0,
    };
    let solid = b.push(GeometryNode::SolidOperation(extrusion)).unwrap();
    let graph = b.finish(vec![solid]).unwrap();
    let options = ExecutionOptions::new(Tolerance::MILLIMETRE)
        .with_chord_error(1e-5)
        .expect("a budget");
    let out = ReferenceMeshCompiler::new(BoolmeshBoolean::new())
        .compile_mesh_reported(&graph, solid, &options)
        .expect("a centre line extrudes");
    assert_eq!(out.closure, MeshClosure::Solid);
    let at = |k: u32| out.mesh.positions[k as usize];
    let triangles = out.mesh.indices.as_chunks::<3>().0.iter();
    triangles
        .map(|&[a, b, c]| at(a).dot(at(b).cross(at(c))) / 6.0)
        .sum()
}

#[test]
fn a_straight_a_bent_and_a_curved_strip_have_length_times_width() {
    let quarter = Curve2::Circle(Circle2 {
        frame: Frame2 {
            origin: Point2::new(2.0, 1.0),
            x: Vec2::NEG_Y,
            y: Vec2::X,
        },
        radius: 1.0,
    });
    let turn = std::f64::consts::FRAC_PI_2;
    let polyline = |points: &[[f64; 2]]| {
        let points: Vec<Point2> = points.iter().copied().map(Point2::from).collect();
        let end = points.len() as f64 - 1.0;
        vec![segment(
            Curve2::Polyline(Polyline2 {
                points,
                closed: false,
            }),
            end,
        )]
    };
    let cases = [
        ("straight", vec![line([0.0, 0.0], [1.0, 0.0])], 1.0),
        (
            "a polyline of two points",
            polyline(&[[0.0, 0.0], [0.0, -2.0]]),
            2.0,
        ),
        (
            "bent to the left",
            vec![line([0.0, 0.0], [1.0, 0.0]), line([1.0, 0.0], [1.0, 1.0])],
            2.0,
        ),
        (
            "bent to the right and back",
            polyline(&[[0.0, 0.0], [1.0, 0.0], [1.0, -1.0], [2.0, -1.0]]),
            3.0,
        ),
        (
            "with an arc",
            vec![line([0.0, 0.0], [2.0, 0.0]), segment(quarter, turn)],
            2.0 + turn,
        ),
    ];
    for (name, path, length) in cases {
        for direction in [Vec3::Z, Vec3::NEG_Z] {
            let volume = extruded(path.clone(), 0.2, direction);
            assert!((volume - 0.2 * length).abs() < 1e-5, "{name}: {volume}");
        }
    }
}

#[test]
fn a_spline_strip_faces_out_too() {
    let control = [[0.0, 0.0], [1.0, 2.0], [3.0, -1.0], [4.0, 1.0]].map(Point2::from);
    let spline = BSplineCurve2 {
        degree: 3,
        control_points: control.to_vec(),
        knots: vec![0.0, 1.0],
        multiplicities: vec![4, 4],
        weights: None,
        closed: false,
        self_intersect: None,
        knot_spec: KnotSpec::Unspecified,
    };
    let at = |t: f64| {
        let s = 1.0 - t;
        let by = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
        control.iter().zip(by).map(|(p, b)| *p * b).sum::<Point2>()
    };
    let steps = 20_000;
    let length: f64 = (0..steps)
        .map(|k| {
            at(f64::from(k) / f64::from(steps)).distance(at(f64::from(k + 1) / f64::from(steps)))
        })
        .sum();
    let volume = extruded(vec![segment(Curve2::BSpline(spline), 1.0)], 0.1, Vec3::Z);
    assert!(
        (volume - 0.1 * length).abs() < 1e-4,
        "{volume} {}",
        0.1 * length
    );
}
