//! Trims of a closed composite that go round through its closing joint (#433), and trims
//! of relations by points and arc lengths (#432).
//!
//! The composite is a rounded square, `3 + pi / 2 + 3 + 4 + 4` long, whose segments start
//! and end at the origin. A trim whose selectors run against its sense starts at the
//! first and goes on through the origin to the second, as a trim of a circle goes on
//! through its seam. The polyline, the stations and a disk swept along it must all read
//! the same curve, whose exact points are written here.

use core::f64::consts::{FRAC_PI_2, PI};

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Frame2, Frame3, Point2, Point3, Scalar, Tolerance, Transform3, Vec2, Vec3};
use axiolid_curve::{BSplineCurve3, Circle2, Circle3, Curve2, Curve3, KnotSpec, Polyline3};
use axiolid_measure::{proximity::closest_point_on_triangle, volume_properties};
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::station::resolve;
use axiolid_mesh_compile::ReferenceMeshCompiler;
use axiolid_mesh_compile_contract::{MeshCompiler, PolylineCompiler};
use axiolid_model::{
    CurveRelation, CurveSegment, CurveStation, GeometryGraph, GeometryGraphBuilder, GeometryNode,
    Instance, NodeId, SolidOperation, Station, Transition, TrimSelector, TrimmingPreference,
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

// ---- points and arc lengths (#432) -----------------------------------------------

/// A curve trimmed by `start` and `end` as stated, with a disk swept along it and a
/// station 0.25 into it.
fn by(
    basis: impl FnOnce(&mut GeometryGraphBuilder) -> NodeId,
    start: Vec<TrimSelector>,
    end: Vec<TrimSelector>,
    sense: bool,
    preference: TrimmingPreference,
) -> (GeometryGraph, NodeId, NodeId, NodeId) {
    let mut b = GeometryGraphBuilder::new();
    let basis = basis(&mut b);
    let curve = b
        .push(GeometryNode::CurveRelation(CurveRelation::Trimmed {
            basis,
            start,
            end,
            sense_agreement: sense,
            preference,
        }))
        .unwrap();
    let disk = b
        .push(GeometryNode::SolidOperation(SolidOperation::SweptDisk {
            directrix: curve,
            radius: TUBE,
            inner_radius: None,
            parameter_range: None,
            fillet_radius: None,
        }))
        .unwrap();
    let station = b
        .push(GeometryNode::CurveStation(CurveStation::new(
            curve,
            Station::at(0.25),
        )))
        .unwrap();
    let graph = b.finish(vec![curve, disk, station]).unwrap();
    (graph, curve, disk, station)
}

/// Every reader reads the trim by `start` and `end` as the one between the parameters `a`
/// and `b`, to what an inversion or a quadrature is good for.
fn same_as_parameters(
    basis: impl Fn(&mut GeometryGraphBuilder) -> NodeId,
    (start, end): (TrimSelector, TrimSelector),
    (a, b): (Scalar, Scalar),
    sense: bool,
    what: &str,
) {
    let named = by(
        &basis,
        vec![start],
        vec![end],
        sense,
        TrimmingPreference::Unspecified,
    );
    let stated = by(
        &basis,
        vec![TrimSelector::Parameter(a)],
        vec![TrimSelector::Parameter(b)],
        sense,
        TrimmingPreference::Parameter,
    );
    let line = |(graph, curve, ..): &(GeometryGraph, NodeId, NodeId, NodeId)| {
        compiler()
            .compile_polyline(graph, *curve, &options())
            .unwrap_or_else(|error| panic!("{what}: {error}"))
            .points
    };
    let mesh = |(graph, _, disk, _): &(GeometryGraph, NodeId, NodeId, NodeId)| {
        compiler()
            .compile_mesh(graph, *disk, &options())
            .unwrap_or_else(|error| panic!("{what}: {error}"))
            .positions
    };
    let at = |(graph, _, _, station): &(GeometryGraph, NodeId, NodeId, NodeId)| {
        vec![resolve(graph, *station).unwrap().point]
    };
    for (kind, got, want) in [
        ("polyline", line(&named), line(&stated)),
        ("disk", mesh(&named), mesh(&stated)),
        ("station", at(&named), at(&stated)),
    ] {
        assert_eq!(got.len(), want.len(), "{what}, {kind}");
        let off = got
            .iter()
            .zip(&want)
            .map(|(p, q)| p.distance(*q))
            .fold(0.0, Scalar::max);
        assert!(off <= 1e-8, "{what}, {kind}: {off}");
    }
}

fn point(p: Point3) -> TrimSelector {
    TrimSelector::Point3(p)
}

#[test]
fn a_point_or_an_arc_length_names_a_distance_along_a_composite() {
    let closed = |b: &mut GeometryGraphBuilder| square(b, false, 0.0);
    // On a side, on the arc, on the side run backwards, and round the joint.
    for (a, b, sense) in [
        (1.0, 2.5, true),
        (1.0, 3.7, true),
        (3.4, 6.0, true),
        (5.0, 9.0, true),
        (9.0, 3.4, false),
        (LENGTH - 2.0, 1.5, true),
        (1.5, LENGTH - 2.0, false),
    ] {
        let what = format!("{a} to {b}, {sense}");
        same_as_parameters(closed, (point(at(a)), point(at(b))), (a, b), sense, &what);
        // An arc length is measured in the trim's sense from the start.
        let along = |d: Scalar| TrimSelector::ArcLength(if sense { d } else { LENGTH - d });
        same_as_parameters(closed, (along(a), along(b)), (a, b), sense, &what);
    }
    // A joint is one point of two pieces, and the closing one is the start.
    same_as_parameters(
        closed,
        (point(at(3.0)), point(at(9.0))),
        (3.0, 9.0),
        true,
        "joint",
    );
    same_as_parameters(
        closed,
        (point(at(0.0)), point(at(4.0))),
        (0.0, 4.0),
        true,
        "start",
    );
    same_as_parameters(
        closed,
        (point(at(9.0)), point(at(0.0))),
        (9.0, 0.0),
        true,
        "end",
    );
}

/// On a side that is a B-spline, whose points are inverted and whose length is a
/// quadrature.
#[test]
fn a_point_on_a_spline_of_a_composite_names_its_distance() {
    let closed = |b: &mut GeometryGraphBuilder| square(b, true, 0.0);
    let (a, b) = (LENGTH - 3.25, LENGTH - 0.5);
    let ends = (point(at(a)), point(at(b)));
    same_as_parameters(closed, ends, (a, b), true, "spline");
    same_as_parameters(
        closed,
        (ends.0, point(at(1.0))),
        (a, 1.0),
        true,
        "spline, round",
    );
}

/// A point on a placed curve is one of the placed curve, not of its source, and a plane
/// curve's is named by a point of the plane.
#[test]
fn a_point_on_a_placed_plane_curve_is_carried_back() {
    let placed =
        Transform3::from_translation(Vec3::new(5.0, -1.0, 0.0)) * Transform3::from_rotation_z(0.7);
    let on = |t: Scalar| placed.transform_point3(Point3::new(2.0 * t.cos(), 2.0 * t.sin(), 0.0));
    let line = |start: TrimSelector, end: TrimSelector, scale: Scalar| {
        let mut b = GeometryGraphBuilder::new();
        let source = b
            .push_value(Curve2::Circle(Circle2 {
                frame: Frame2 {
                    origin: Point2::ZERO,
                    x: Vec2::X,
                    y: Vec2::Y,
                },
                radius: 2.0,
            }))
            .unwrap();
        let instance = b
            .push(GeometryNode::Instance(Instance {
                source,
                transform: placed * Transform3::from_scale(Vec3::splat(scale)),
            }))
            .unwrap();
        let curve = b
            .push(GeometryNode::CurveRelation(CurveRelation::Trimmed {
                basis: instance,
                start: vec![start],
                end: vec![end],
                sense_agreement: true,
                preference: TrimmingPreference::Unspecified,
            }))
            .unwrap();
        let graph = b.finish(vec![curve]).unwrap();
        compiler().compile_polyline(&graph, curve, &options())
    };
    let flat = |p: Point3| TrimSelector::Point2(Point2::new(p.x, p.y));
    let along = |t: Scalar| TrimSelector::ArcLength(2.0 * t);
    for (start, end) in [
        (point(on(0.5)), point(on(1.5))),
        (flat(on(0.5)), flat(on(1.5))),
        (along(0.5), along(1.5)),
    ] {
        let points = line(start, end, 1.0).unwrap().points;
        assert!(points[0].distance(on(0.5)) <= 1e-8, "{points:?}");
        assert!(
            points[points.len() - 1].distance(on(1.5)) <= 1e-8,
            "{points:?}"
        );
    }
    // Off the plane, and a length through a scale.
    let off = on(0.5) + Vec3::Z;
    let refused = [
        (point(off), point(on(1.5)), 1.0, "off the plane"),
        (along(0.5), along(1.5), 2.0, "not rigid"),
    ];
    for (start, end, scale, why) in refused {
        let error = line(start, end, scale).unwrap_err().to_string();
        assert!(error.contains(why), "{error}");
    }
}

/// A trim, a placed curve and a trim of a placed curve hand the selector to the circle
/// they have the parameter of.
#[test]
fn a_selector_on_a_trim_is_read_on_its_basis() {
    let circle = |b: &mut GeometryGraphBuilder| {
        b.push_value(Curve3::Circle(Circle3 {
            frame: Frame3 {
                origin: Point3::new(1.0, 2.0, 0.5),
                x: Vec3::X,
                y: Vec3::Y,
                z: Vec3::Z,
            },
            radius: 2.0,
        }))
        .unwrap()
    };
    let on = |t: Scalar| Point3::new(1.0 + 2.0 * t.cos(), 2.0 + 2.0 * t.sin(), 0.5);
    let half = |b: &mut GeometryGraphBuilder| {
        let circle = circle(b);
        trimmed(b, circle, (0.2, 3.0, true))
    };
    for (a, b, sense) in [(0.5, 1.5, true), (2.5, 0.7, false)] {
        let what = format!("{a} to {b}");
        same_as_parameters(half, (point(on(a)), point(on(b))), (a, b), sense, &what);
        let along = |t: Scalar| TrimSelector::ArcLength(if sense { 2.0 * t } else { -2.0 * t });
        same_as_parameters(half, (along(a), along(b)), (a, b), sense, &what);
    }
}

fn why(built: &(GeometryGraph, NodeId, NodeId, NodeId)) -> [String; 3] {
    let (graph, curve, disk, station) = built;
    [
        compiler()
            .compile_polyline(graph, *curve, &options())
            .err()
            .map(|e| e.to_string()),
        compiler()
            .compile_mesh(graph, *disk, &options())
            .err()
            .map(|e| e.to_string()),
        resolve(graph, *station).err().map(|e| e.to_string()),
    ]
    .map(|error| error.expect("refused"))
}

/// A point off the curve, or passed twice, and a length past its end name no place on it.
#[test]
fn a_selector_that_names_no_one_place_is_refused() {
    let closed = |b: &mut GeometryGraphBuilder| square(b, false, 0.0);
    let from = vec![TrimSelector::Parameter(1.0)];
    let off = by(
        closed,
        from.clone(),
        vec![point(Point3::new(2.0, 2.0, 0.0))],
        true,
        TrimmingPreference::Unspecified,
    );
    assert!(
        why(&off).iter().all(|e| e.contains("does not lie on")),
        "{:?}",
        why(&off)
    );
    let past = by(
        closed,
        from.clone(),
        vec![TrimSelector::ArcLength(LENGTH + 1.0)],
        true,
        TrimmingPreference::Parameter,
    );
    let _ = why(&past);
    // A path that crosses itself at (1, 0): at 1, and again at 7.
    let crossing = |b: &mut GeometryGraphBuilder| {
        let p = |x, y| Point3::new(x, y, 0.0);
        let sides = [
            [p(0.0, 0.0), p(3.0, 0.0)],
            [p(3.0, 0.0), p(3.0, 2.0)],
            [p(3.0, 2.0), p(1.0, 2.0)],
            [p(1.0, 2.0), p(1.0, -2.0)],
        ];
        let segments = sides
            .map(|points| CurveSegment {
                curve: b
                    .push_value(Curve3::Polyline(Polyline3 {
                        points: points.to_vec(),
                        closed: false,
                    }))
                    .unwrap(),
                same_sense: true,
                transition: Transition::Discontinuous,
            })
            .to_vec();
        b.push(GeometryNode::CurveRelation(CurveRelation::Composite {
            segments,
        }))
        .unwrap()
    };
    let twice = by(
        crossing,
        vec![point(Point3::new(1.0, 0.0, 0.0))],
        vec![TrimSelector::Parameter(8.0)],
        true,
        TrimmingPreference::Cartesian,
    );
    assert!(
        why(&twice).iter().all(|e| e.contains("more than once")),
        "{:?}",
        why(&twice)
    );
    // Elsewhere on it a point names its distance.
    same_as_parameters(
        crossing,
        (
            point(Point3::new(2.0, 0.0, 0.0)),
            point(Point3::new(1.0, 1.0, 0.0)),
        ),
        (2.0, 8.0),
        true,
        "beside the crossing",
    );
}

/// One polyline as a piece, with a corner and a crossing of its own, and an arc that starts
/// a hair past the seam of its circle: a corner is passed once, a crossing twice, and a
/// point at the arc's start is on it though the inverse names it a turn on.
#[test]
fn a_point_is_found_on_each_passage_of_a_piece() {
    let p = |x, y| Point3::new(x, y, 0.0);
    let whole = |b: &mut GeometryGraphBuilder| {
        let path = b
            .push_value(Curve3::Polyline(Polyline3 {
                points: vec![
                    p(0.0, 0.0),
                    p(3.0, 0.0),
                    p(3.0, 2.0),
                    p(1.0, 2.0),
                    p(1.0, -2.0),
                ],
                closed: false,
            }))
            .unwrap();
        let segments = vec![CurveSegment {
            curve: path,
            same_sense: true,
            transition: Transition::Discontinuous,
        }];
        b.push(GeometryNode::CurveRelation(CurveRelation::Composite {
            segments,
        }))
        .unwrap()
    };
    same_as_parameters(
        whole,
        (point(p(3.0, 0.0)), point(p(3.0, 2.0))),
        (3.0, 5.0),
        true,
        "corners",
    );
    let twice = by(
        whole,
        vec![point(p(1.0, 0.0))],
        vec![TrimSelector::Parameter(8.0)],
        true,
        TrimmingPreference::Cartesian,
    );
    assert!(
        why(&twice).iter().all(|e| e.contains("more than once")),
        "{:?}",
        why(&twice)
    );
    // The arc from 1e-9 on: a point at angle 0 is 1e-9 before its start.
    let arc = |b: &mut GeometryGraphBuilder| {
        let circle = b
            .push_value(Curve3::Circle(Circle3 {
                frame: Frame3 {
                    origin: Point3::ZERO,
                    x: Vec3::X,
                    y: Vec3::Y,
                    z: Vec3::Z,
                },
                radius: 1.0,
            }))
            .unwrap();
        let arc = trimmed(b, circle, (1e-9, 2.0, true));
        let segments = vec![CurveSegment {
            curve: arc,
            same_sense: true,
            transition: Transition::Discontinuous,
        }];
        b.push(GeometryNode::CurveRelation(CurveRelation::Composite {
            segments,
        }))
        .unwrap()
    };
    let end = point(Point3::new(1.0_f64.cos(), 1.0_f64.sin(), 0.0));
    same_as_parameters(arc, (point(p(1.0, 0.0)), end), (0.0, 1.0), true, "arc");
}

/// Which of several selectors is read: the kind preferred, the first one where none is, and
/// a parameter where the point preferred is not on the curve.
#[test]
fn the_preferred_selector_is_read_on_a_relation() {
    let closed = |b: &mut GeometryGraphBuilder| square(b, false, 0.0);
    let start = |preference, list: Vec<TrimSelector>| {
        let (graph, curve, ..) = by(
            closed,
            list,
            vec![TrimSelector::Parameter(5.0)],
            true,
            preference,
        );
        compiler()
            .compile_polyline(&graph, curve, &options())
            .unwrap()
            .points[0]
    };
    let (one, two) = (TrimSelector::Parameter(1.0), point(at(2.0)));
    let off = point(Point3::new(2.0, 2.0, 0.0));
    for (preference, list, want) in [
        (TrimmingPreference::Parameter, vec![two, one], 1.0),
        (TrimmingPreference::Cartesian, vec![one, two], 2.0),
        (TrimmingPreference::Unspecified, vec![one, two], 1.0),
        (TrimmingPreference::Unspecified, vec![two, one], 2.0),
        (TrimmingPreference::Cartesian, vec![off, one], 1.0),
    ] {
        let got = start(preference, list);
        assert!(got.distance(at(want)) <= 1e-9, "{preference:?}: {got}");
    }
}

/// An offset has its basis's parameter, along which neither its length nor its points
/// lie.
#[test]
fn a_point_or_an_arc_length_on_an_offset_is_refused_by_name() {
    let mut b = GeometryGraphBuilder::new();
    let basis = b
        .push_value(Curve2::Circle(Circle2 {
            frame: Frame2 {
                origin: Point2::ZERO,
                x: Vec2::X,
                y: Vec2::Y,
            },
            radius: 2.0,
        }))
        .unwrap();
    let offset = b
        .push(GeometryNode::CurveRelation(CurveRelation::Offset {
            basis,
            distance: 0.5,
            reference_direction: None,
        }))
        .unwrap();
    let curve = b
        .push(GeometryNode::CurveRelation(CurveRelation::Trimmed {
            basis: offset,
            start: vec![TrimSelector::ArcLength(0.0)],
            end: vec![TrimSelector::ArcLength(1.0)],
            sense_agreement: true,
            preference: TrimmingPreference::Parameter,
        }))
        .unwrap();
    let graph = b.finish(vec![curve]).unwrap();
    let error = compiler()
        .compile_polyline(&graph, curve, &options())
        .unwrap_err();
    assert!(error.to_string().contains("offset curve"), "{error}");
}
