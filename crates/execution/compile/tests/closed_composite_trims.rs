//! Trims of a closed composite that go round through its closing joint (#433).
//!
//! The composite is a rounded square, `3 + pi / 2 + 3 + 4 + 4` long, whose segments start
//! and end at the origin. A trim whose selectors run against its sense starts at the
//! first and goes on through the origin to the second, as a trim of a circle goes on
//! through its seam. The polyline, the stations and a disk swept along it must all read
//! the same curve, whose exact points are written here.

use core::f64::consts::{FRAC_PI_2, PI};

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Frame3, Point3, Scalar, Tolerance, Vec3};
use axiolid_curve::{BSplineCurve3, Circle3, Curve3, KnotSpec, Polyline3};
use axiolid_measure::{proximity::closest_point_on_triangle, volume_properties};
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::station::resolve;
use axiolid_mesh_compile::ReferenceMeshCompiler;
use axiolid_mesh_compile_contract::{MeshCompiler, PolylineCompiler};
use axiolid_model::{
    CurveRelation, CurveSegment, CurveStation, GeometryGraph, GeometryGraphBuilder, GeometryNode,
    NodeId, SolidOperation, Station, Transition, TrimSelector, TrimmingPreference,
};

const LENGTH: Scalar = 14.0 + FRAC_PI_2;
const TUBE: Scalar = 0.05;

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::MILLIMETRE)
        .with_chord_error(1e-3)
        .unwrap()
}

fn compiler() -> ReferenceMeshCompiler<BoolmeshBoolean> {
    ReferenceMeshCompiler::new(BoolmeshBoolean::new())
}

/// The point at arc length `d`, modulo the length.
fn at(d: Scalar) -> Point3 {
    let d = d.rem_euclid(LENGTH);
    let bend = 3.0 + FRAC_PI_2;
    if d <= 3.0 {
        Point3::new(d, 0.0, 0.0)
    } else if d <= bend {
        let angle = d - 3.0 - FRAC_PI_2;
        Point3::new(3.0 + angle.cos(), 1.0 + angle.sin(), 0.0)
    } else if d <= bend + 3.0 {
        Point3::new(4.0, 1.0 + d - bend, 0.0)
    } else if d <= bend + 7.0 {
        Point3::new(4.0 - (d - bend - 3.0), 4.0, 0.0)
    } else {
        Point3::new(0.0, 4.0 - (d - bend - 7.0), 0.0)
    }
}

/// How a trim reads: its selectors and its sense.
type Trim = (Scalar, Scalar, bool);

fn trimmed(b: &mut GeometryGraphBuilder, basis: NodeId, (start, end, sense): Trim) -> NodeId {
    b.push(GeometryNode::CurveRelation(CurveRelation::Trimmed {
        basis,
        start: vec![TrimSelector::Parameter(start)],
        end: vec![TrimSelector::Parameter(end)],
        sense_agreement: sense,
        preference: TrimmingPreference::Parameter,
    }))
    .unwrap()
}

/// The rounded square, its last side a straight B-spline where `spline`, which is swept
/// as sampled and not as exact pieces; left open at the origin by `gap`.
fn square(b: &mut GeometryGraphBuilder, spline: bool, gap: Scalar) -> NodeId {
    let side = |b: &mut GeometryGraphBuilder, from: Point3, to: Point3| {
        b.push_value(Curve3::Polyline(Polyline3 {
            points: vec![from, to],
            closed: false,
        }))
        .unwrap()
    };
    let p = |x, y| Point3::new(x, y, 0.0);
    let bottom = side(b, p(0.0, 0.0), p(3.0, 0.0));
    let circle = b
        .push_value(Curve3::Circle(Circle3 {
            frame: Frame3 {
                origin: p(3.0, 1.0),
                x: Vec3::X,
                y: Vec3::Y,
                z: Vec3::Z,
            },
            radius: 1.0,
        }))
        .unwrap();
    let bend = trimmed(b, circle, (-FRAC_PI_2, 0.0, true));
    // Run backwards.
    let right = side(b, p(4.0, 4.0), p(4.0, 1.0));
    let top = side(b, p(4.0, 4.0), p(0.0, 4.0));
    let left = if spline {
        b.push_value(Curve3::BSpline(BSplineCurve3 {
            degree: 1,
            control_points: vec![p(0.0, 4.0), p(0.0, gap)],
            knots: vec![0.0, 1.0],
            multiplicities: vec![2, 2],
            weights: None,
            closed: false,
            self_intersect: None,
            knot_spec: KnotSpec::Unspecified,
        }))
        .unwrap()
    } else {
        side(b, p(0.0, 4.0), p(0.0, gap))
    };
    let segments = [
        (bottom, true),
        (bend, true),
        (right, false),
        (top, true),
        (left, true),
    ];
    b.push(GeometryNode::CurveRelation(CurveRelation::Composite {
        segments: segments
            .map(|(curve, same_sense)| CurveSegment {
                curve,
                same_sense,
                transition: Transition::Discontinuous,
            })
            .to_vec(),
    }))
    .unwrap()
}

/// The square trimmed by each of `trims` in turn, with a disk swept along it over
/// `range`, and stations at `distances`.
fn graph_of(
    spline: bool,
    trims: &[Trim],
    range: Option<(Scalar, Scalar)>,
    distances: &[Scalar],
) -> (GeometryGraph, NodeId, NodeId, Vec<NodeId>) {
    let mut b = GeometryGraphBuilder::new();
    let mut curve = square(&mut b, spline, 0.0);
    for &trim in trims {
        curve = trimmed(&mut b, curve, trim);
    }
    let disk = b
        .push(GeometryNode::SolidOperation(SolidOperation::SweptDisk {
            directrix: curve,
            radius: TUBE,
            inner_radius: None,
            parameter_range: range,
            fillet_radius: None,
        }))
        .unwrap();
    let stations: Vec<NodeId> = distances
        .iter()
        .map(|&d| {
            b.push(GeometryNode::CurveStation(CurveStation::new(
                curve,
                Station::at(d),
            )))
            .unwrap()
        })
        .collect();
    let mut roots = stations.clone();
    roots.extend([curve, disk]);
    (b.finish(roots).unwrap(), curve, disk, stations)
}

/// The disk swept along `disk`'s directrix runs over the `length` from `from` and
/// nowhere else.
fn assert_swept(graph: &GeometryGraph, disk: NodeId, from: Scalar, travelled: Scalar, what: &str) {
    let mesh = compiler().compile_mesh(graph, disk, &options()).unwrap();
    let length = travelled.abs();
    let volume = volume_properties(&mesh, Tolerance::MILLIMETRE)
        .unwrap()
        .signed_volume;
    let exact = PI * TUBE * TUBE * length;
    // A thin tube has few sides, and those of a sampled one the fewest.
    assert!(
        volume <= exact * 1.001 && volume >= exact * 0.75,
        "{what}: {volume} for {exact}"
    );
    let near = |p: Point3| {
        mesh.indices
            .chunks(3)
            .filter_map(|t| {
                let corners = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
                closest_point_on_triangle(p, corners).ok()
            })
            .map(|q| p.distance(q))
            .fold(Scalar::INFINITY, Scalar::min)
    };
    for k in 0..=40 {
        let d = from + travelled * Scalar::from(k) / 40.0;
        assert!(near(at(d)) <= TUBE + 1e-3, "{what}: nothing at {d}");
        let beyond = from
            + travelled
            + travelled.signum() * (LENGTH - length) * (0.1 + 0.8 * Scalar::from(k) / 40.0);
        if LENGTH - length > 1.0 {
            assert!(near(at(beyond)) > TUBE + 1e-3, "{what}: swept at {beyond}");
        }
    }
}

/// The trims `trims` of the square run from arc length `from` over `travelled`, against
/// the square's sense where that is negative, for every reader.
fn assert_reads(trims: &[Trim], from: Scalar, travelled: Scalar) {
    let length = travelled.abs();
    let distances: Vec<Scalar> = (0..=20).map(|k| length * Scalar::from(k) / 20.0).collect();
    let on = |d: Scalar| at(from + travelled.signum() * d);
    for spline in [false, true] {
        let what = format!("{trims:?}, spline {spline}");
        let (graph, curve, disk, stations) = graph_of(spline, trims, None, &distances);
        for (station, &d) in stations.iter().zip(&distances) {
            let read = resolve(&graph, *station).unwrap().point;
            assert!(read.distance(on(d)) <= 1e-9, "{what}: {read} at {d}");
        }
        let line = compiler()
            .compile_polyline(&graph, curve, &options())
            .unwrap();
        let ends = [line.points[0], line.points[line.points.len() - 1]];
        assert!(ends[0].distance(on(0.0)) <= 1e-9, "{what}: {ends:?}");
        assert!(ends[1].distance(on(length)) <= 1e-9, "{what}: {ends:?}");
        let run: Scalar = line.points.windows(2).map(|w| w[0].distance(w[1])).sum();
        assert!((run - length).abs() <= 2e-3, "{what}: {run} of {length}");
        assert!(line.points.windows(2).all(|w| w[0] != w[1]), "{what}");
        assert_swept(&graph, disk, from, travelled, &what);
    }
}

#[test]
fn a_trim_against_the_sense_goes_round_through_the_joint() {
    // From 2 m before the origin to 1.5 past it, and from the top round to the bend.
    assert_reads(&[(LENGTH - 2.0, 1.5, true)], -2.0, 3.5);
    assert_reads(&[(9.0, 3.5, true)], 9.0, LENGTH - 5.5);
    // Backwards: from 1.5 past the origin to 2 before it.
    assert_reads(&[(1.5, LENGTH - 2.0, false)], 1.5, -3.5);
}

#[test]
fn a_trim_along_the_sense_does_not_pass_the_joint() {
    assert_reads(&[(1.5, 9.0, true)], 1.5, 7.5);
    assert_reads(&[(9.0, 1.5, false)], 9.0, -7.5);
}

/// A trim that ends or starts at the joint has it at one end, whichever way the joint is
/// named, and one from the joint to itself is the whole curve.
#[test]
fn a_trim_to_the_joint_ends_there() {
    assert_reads(&[(9.0, 0.0, true)], 9.0, LENGTH - 9.0);
    assert_reads(&[(LENGTH, 9.0, true)], 0.0, 9.0);
    assert_reads(&[(0.0, 9.0, false)], 0.0, 9.0 - LENGTH);
    let (graph, curve, ..) = graph_of(false, &[(LENGTH, 0.0, true)], None, &[]);
    let line = compiler()
        .compile_polyline(&graph, curve, &options())
        .unwrap();
    let run: Scalar = line.points.windows(2).map(|w| w[0].distance(w[1])).sum();
    assert!((run - LENGTH).abs() <= 2e-3, "{run}");
}

/// A trim of such a trim reads the composite's arc length modulo its length, in the
/// inner trim's part of it, as a trim of a trimmed circle reads the circle's angle.
#[test]
fn a_trim_of_a_trim_round_the_joint_reads_the_arc_length_modulo_the_length() {
    let round = (LENGTH - 2.0, 2.5, true);
    assert_reads(&[round, (LENGTH - 1.0, 1.0, true)], -1.0, 2.0);
    assert_reads(&[round, (-1.0, 1.0, true)], -1.0, 2.0);
    assert_reads(&[round, (0.5, 2.0, true)], 0.5, 1.5);
    assert_reads(&[round, (LENGTH - 1.5, LENGTH - 0.5, true)], -1.5, 1.0);
    // Outside the inner one: on the far side of the square.
    let (graph, curve, disk, _) = graph_of(false, &[round, (8.0, 1.0, true)], None, &[]);
    for refused in [
        compiler().compile_polyline(&graph, curve, &options()).err(),
        compiler().compile_mesh(&graph, disk, &options()).err(),
    ] {
        assert!(
            matches!(refused, Some(GeomError::InvalidInput(_))),
            "{refused:?}"
        );
    }
}

/// A sweep range on the trim is read the same way.
#[test]
fn a_sweep_range_on_a_trim_round_the_joint_is_read_modulo_the_length() {
    for spline in [false, true] {
        for range in [
            (LENGTH - 1.0, 1.0),
            (-1.0, 1.0),
            (LENGTH - 1.0, LENGTH + 1.0),
        ] {
            let (graph, _, disk, _) =
                graph_of(spline, &[(LENGTH - 2.0, 2.5, true)], Some(range), &[]);
            assert_swept(&graph, disk, -1.0, 2.0, &format!("{range:?} {spline}"));
        }
    }
}

/// A composite that ends a centimetre from where it starts is open: selectors out of
/// order name the part between them, as before.
#[test]
fn an_open_composite_has_no_joint_to_pass() {
    let mut b = GeometryGraphBuilder::new();
    let open = square(&mut b, false, 0.01);
    let curve = trimmed(&mut b, open, (9.0, 1.5, true));
    let graph = b.finish(vec![curve]).unwrap();
    let line = compiler()
        .compile_polyline(&graph, curve, &options())
        .unwrap();
    let run: Scalar = line.points.windows(2).map(|w| w[0].distance(w[1])).sum();
    assert!((run - 7.5).abs() <= 2e-3, "{run}");
}

/// Parameters past the curve's ends are refused, not taken round.
#[test]
fn a_parameter_past_the_length_is_refused() {
    for trim in [
        (LENGTH + 0.5, 1.0, true),
        (1.0, LENGTH + 0.5, true),
        (-0.5, 1.0, true),
        (-0.5, 1.0, false),
    ] {
        let (graph, curve, disk, stations) = graph_of(false, &[trim], None, &[0.0]);
        for refused in [
            compiler().compile_polyline(&graph, curve, &options()).err(),
            compiler().compile_mesh(&graph, disk, &options()).err(),
            resolve(&graph, stations[0]).err(),
        ] {
            assert!(
                matches!(refused, Some(GeomError::InvalidInput(_))),
                "{trim:?}: {refused:?}"
            );
        }
    }
}
