//! Trims of a closed polyline or B-spline that go round through its seam (#524).
//!
//! A trim runs from its first selector in its sense to the second, on any closed curve. Each
//! case states where on the curve the trim starts and how far it travels, and the
//! polyline, the stations and a swept disk must all read that.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Frame3, Point2, Point3, Scalar, Tolerance, Vec3};
use axiolid_curve::{BSplineCurve, Circle3, Curve2, Curve3, KnotSpec, Polyline2, Polyline3};
use axiolid_measure::{proximity::closest_point_on_triangle, volume_properties};
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::station::{placement, resolve};
use axiolid_mesh_compile::ReferenceMeshCompiler;
use axiolid_mesh_compile_contract::{MeshCompiler, PolylineCompiler};
use axiolid_model::{
    CurveRelation, CurveSegment, CurveStation, GeometryGraph, GeometryGraphBuilder, GeometryNode,
    InstanceAtStation, MasterRepresentation, NodeId, SolidOperation, Station, SurfaceSides,
    Transition, TrimSelector, TrimmingPreference,
};
use axiolid_reference::curve::evaluate3;
use axiolid_reference::station::{PATH_POINT_AMBIGUOUS, PATH_POINT_OFF_CURVE};
use axiolid_surface::{Plane, Surface};

const TUBE: Scalar = 0.05;
/// Ends the name of a 2D curve, which no disk is swept along.
const PLANE: &str = "in the plane";

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::MILLIMETRE)
        .with_chord_error(1e-3)
        .unwrap()
}

fn compiler() -> ReferenceMeshCompiler<BoolmeshBoolean> {
    ReferenceMeshCompiler::new(BoolmeshBoolean::new())
}

fn p(x: Scalar, y: Scalar) -> Point3 {
    Point3::new(x, y, 0.0)
}

/// A rectangle `4 x 3` from the origin, anticlockwise.
const CORNERS: [(Scalar, Scalar); 4] = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)];

/// Closed by the flag, by a repeated first point, or by both.
fn rectangle(flag: bool, repeated: bool) -> Curve3 {
    let mut points = CORNERS.map(|(x, y)| p(x, y)).to_vec();
    if repeated {
        points.push(points[0]);
    }
    Curve3::Polyline(Polyline3 {
        points,
        closed: flag,
    })
}

/// A closed cubic over `[2, 6]`, smooth but for its seam at the origin; its ends `gap`
/// apart, whatever the flag says.
fn leaf(gap: Scalar) -> Curve3 {
    Curve3::BSpline(BSplineCurve {
        degree: 3,
        control_points: vec![
            p(0.0, 0.0),
            p(2.0, -1.0),
            p(5.0, 0.0),
            p(5.0, 3.0),
            p(2.0, 4.0),
            p(-1.0, 2.0),
            p(0.0, gap),
        ],
        knots: vec![2.0, 3.0, 4.0, 5.0, 6.0],
        multiplicities: vec![4, 1, 1, 1, 4],
        weights: None,
        closed: true,
        self_intersect: None,
        knot_spec: KnotSpec::Unspecified,
    })
}

fn flat(curve: &Curve3) -> Curve2 {
    let drop = |points: &[Point3]| points.iter().map(|p| Point2::new(p.x, p.y)).collect();
    match curve {
        Curve3::Polyline(line) => Curve2::Polyline(Polyline2 {
            points: drop(&line.points),
            closed: line.closed,
        }),
        Curve3::BSpline(b) => Curve2::BSpline(BSplineCurve {
            degree: b.degree,
            control_points: drop(&b.control_points),
            knots: b.knots.clone(),
            multiplicities: b.multiplicities.clone(),
            weights: None,
            closed: b.closed,
            self_intersect: None,
            knot_spec: KnotSpec::Unspecified,
        }),
        _ => unreachable!(),
    }
}

/// The points of `curve` from parameter `from` over `travel`, round through its seam.
fn run(curve: &Curve3, domain: (Scalar, Scalar), from: Scalar, travel: Scalar) -> Vec<Point3> {
    let period = domain.1 - domain.0;
    // A multiple of the segments, so that every corner is a sample.
    let steps = 40_000;
    (0..=steps)
        .map(|k| {
            let t = from + travel * Scalar::from(k) / Scalar::from(steps);
            let t = domain.0 + (t - domain.0).rem_euclid(period);
            evaluate3(curve, t).unwrap()
        })
        .collect()
}

fn length(points: &[Point3]) -> Scalar {
    points.windows(2).map(|w| w[0].distance(w[1])).sum()
}

fn trimmed(
    b: &mut GeometryGraphBuilder,
    basis: NodeId,
    start: TrimSelector,
    end: TrimSelector,
    sense: bool,
) -> NodeId {
    b.push(GeometryNode::CurveRelation(CurveRelation::Trimmed {
        basis,
        start: vec![start],
        end: vec![end],
        sense_agreement: sense,
        preference: TrimmingPreference::Unspecified,
    }))
    .unwrap()
}

fn by_parameter(b: &mut GeometryGraphBuilder, basis: NodeId, trim: Trim) -> NodeId {
    let at = TrimSelector::Parameter;
    trimmed(b, basis, at(trim.0), at(trim.1), trim.2)
}

type Trim = (Scalar, Scalar, bool);

fn disk(b: &mut GeometryGraphBuilder, curve: NodeId, range: Option<(Scalar, Scalar)>) -> NodeId {
    b.push(GeometryNode::SolidOperation(SolidOperation::SweptDisk {
        directrix: curve,
        radius: TUBE,
        inner_radius: None,
        parameter_range: range,
        fillet_radius: None,
    }))
    .unwrap()
}

/// What the readers of one curve must agree on.
fn assert_reads(build: &dyn Fn(&mut GeometryGraphBuilder) -> NodeId, want: &[Point3], what: &str) {
    assert_reads_over(build, None, want, what);
}

fn assert_reads_over(
    build: &dyn Fn(&mut GeometryGraphBuilder) -> NodeId,
    range: Option<(Scalar, Scalar)>,
    want: &[Point3],
    what: &str,
) {
    let total = length(want);
    // The wanted point at a length from the start.
    let mut along = vec![0.0];
    for w in want.windows(2) {
        along.push(along[along.len() - 1] + w[0].distance(w[1]));
    }
    let on = |d: Scalar| {
        let k = along.partition_point(|&a| a < d).min(want.len() - 1);
        want[k]
    };
    let mut b = GeometryGraphBuilder::new();
    let curve = build(&mut b);
    if range.is_none() {
        let stations: Vec<(NodeId, Scalar)> = (0..=16)
            .map(|k| {
                let d = total * Scalar::from(k) / 16.0 * (1.0 - 1e-12);
                let station = CurveStation::new(curve, Station::at(d));
                (b.push(GeometryNode::CurveStation(station)).unwrap(), d)
            })
            .collect();
        let mut roots: Vec<NodeId> = stations.iter().map(|s| s.0).collect();
        roots.push(curve);
        let graph = b.finish(roots).unwrap();
        for (station, d) in stations {
            let read = resolve(&graph, station).unwrap().point;
            assert!(read.distance(on(d)) <= 1e-3, "{what}: {read} at {d}");
        }
        let line = compiler()
            .compile_polyline(&graph, curve, &options())
            .unwrap();
        let ends = [line.points[0], line.points[line.points.len() - 1]];
        assert!(ends[0].distance(want[0]) <= 1e-9, "{what}: {ends:?}");
        assert!(
            ends[1].distance(want[want.len() - 1]) <= 1e-9,
            "{what}: {ends:?}"
        );
        let got = length(&line.points);
        assert!((got - total).abs() <= 5e-3, "{what}: {got} of {total}");
        assert!(line.points.windows(2).all(|w| w[0] != w[1]), "{what}");
        b = GeometryGraphBuilder::new();
    }
    let curve = build(&mut b);
    if what.ends_with(PLANE) {
        return;
    }
    let swept = disk(&mut b, curve, range);
    let graph = b.finish(vec![swept]).unwrap();
    assert_swept(&graph, swept, want, what);
}

/// The disk runs along `want` and is as long.
fn assert_swept(graph: &GeometryGraph, disk: NodeId, want: &[Point3], what: &str) {
    let mesh = compiler().compile_mesh(graph, disk, &options()).unwrap();
    let volume = volume_properties(&mesh, Tolerance::MILLIMETRE)
        .unwrap()
        .signed_volume;
    let exact = PI * TUBE * TUBE * length(want);
    assert!(
        volume <= exact * 1.005 && volume >= exact * 0.75,
        "{what}: {volume} for {exact}"
    );
    for point in want.iter().step_by(1000) {
        let near = mesh
            .indices
            .chunks(3)
            .filter_map(|t| {
                let corners = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
                closest_point_on_triangle(*point, corners).ok()
            })
            .map(|q| point.distance(q))
            .fold(Scalar::INFINITY, Scalar::min);
        assert!(near <= TUBE * 1.5 + 1e-3, "{what}: nothing at {point}");
    }
}

/// `trims` of `curve` one on the other run from `from` over `travel` of its parameter.
fn assert_trims(
    curve: &Curve3,
    domain: (Scalar, Scalar),
    trims: &[Trim],
    from: Scalar,
    travel: Scalar,
) {
    let want = run(curve, domain, from, travel);
    let what = format!("{trims:?} of {:?}", core::mem::discriminant(curve));
    assert_reads(
        &|b| {
            let basis = b.push_value(curve.clone()).unwrap();
            trims
                .iter()
                .fold(basis, |basis, &t| by_parameter(b, basis, t))
        },
        &want,
        &what,
    );
    assert_reads(
        &|b| {
            let basis = b.push_value(flat(curve)).unwrap();
            trims
                .iter()
                .fold(basis, |basis, &t| by_parameter(b, basis, t))
        },
        &want,
        &format!("{what}, {PLANE}"),
    );
}

const FOUR: (Scalar, Scalar) = (0.0, 4.0);
const SPLINE: (Scalar, Scalar) = (2.0, 6.0);

#[test]
fn a_trim_against_the_sense_goes_round_through_the_seam() {
    for (flag, repeated) in [(true, false), (false, true), (true, true)] {
        let curve = rectangle(flag, repeated);
        assert_trims(&curve, FOUR, &[(3.0, 1.0, true)], 3.0, 2.0);
        assert_trims(&curve, FOUR, &[(2.5, 0.5, true)], 2.5, 2.0);
        assert_trims(&curve, FOUR, &[(1.0, 3.0, false)], 1.0, -2.0);
        // Less than a segment on either side.
        assert_trims(&curve, FOUR, &[(3.5, 0.25, true)], 3.5, 0.75);
    }
    assert_trims(&leaf(0.0), SPLINE, &[(5.0, 3.5, true)], 5.0, 2.5);
    assert_trims(&leaf(0.0), SPLINE, &[(2.5, 5.25, false)], 2.5, -1.25);
}

#[test]
fn a_trim_along_the_sense_does_not_pass_the_seam() {
    for (flag, repeated) in [(true, false), (false, true)] {
        let curve = rectangle(flag, repeated);
        assert_trims(&curve, FOUR, &[(1.0, 3.0, true)], 1.0, 2.0);
        assert_trims(&curve, FOUR, &[(3.0, 0.5, false)], 3.0, -2.5);
    }
    assert_trims(&leaf(0.0), SPLINE, &[(2.5, 5.0, true)], 2.5, 2.5);
}

/// A trim that ends or starts at the seam has it at one end, by either name.
#[test]
fn a_trim_to_the_seam_ends_there() {
    let curve = rectangle(true, false);
    assert_trims(&curve, FOUR, &[(2.0, 0.0, true)], 2.0, 2.0);
    assert_trims(&curve, FOUR, &[(4.0, 2.0, true)], 0.0, 2.0);
    assert_trims(&curve, FOUR, &[(0.0, 2.0, false)], 4.0, -2.0);
    assert_trims(&leaf(0.0), SPLINE, &[(4.0, 2.0, true)], 4.0, 2.0);
    assert_trims(&leaf(0.0), SPLINE, &[(6.0, 3.0, true)], 2.0, 1.0);
}

/// A trim of a trim round the seam reads the curve's parameter modulo its period.
#[test]
fn a_trim_of_a_trim_round_the_seam_reads_modulo_the_period() {
    let curve = rectangle(true, false);
    let round = (2.5, 1.5, true);
    assert_trims(&curve, FOUR, &[round, (3.0, 1.0, true)], 3.0, 2.0);
    assert_trims(&curve, FOUR, &[round, (-1.0, 1.0, true)], 3.0, 2.0);
    let round = (5.0, 3.5, true);
    assert_trims(&leaf(0.0), SPLINE, &[round, (5.5, 3.0, true)], 5.5, 1.5);
    assert_trims(&leaf(0.0), SPLINE, &[round, (2.5, 3.0, true)], 2.5, 0.5);
}

/// Points and arc lengths name the same places, an arc length against the sense from the
/// end of the curve.
#[test]
fn points_and_arc_lengths_go_round_too() {
    let curve = rectangle(true, false);
    let point = |x, y| TrimSelector::Point3(p(x, y));
    let far = TrimSelector::ArcLength;
    for (start, end, sense, from, travel) in [
        (point(0.0, 3.0), point(4.0, 0.0), true, 3.0, 2.0),
        // The seam itself, by a point.
        (point(4.0, 3.0), point(0.0, 0.0), true, 2.0, 2.0),
        (point(0.0, 0.0), point(4.0, 3.0), false, 4.0, -2.0),
        (far(11.0), far(4.0), true, 3.0, 2.0),
        (far(3.0), far(10.0), false, 3.0, -2.0),
        (far(10.0), far(3.0), false, 1.0, -2.0),
    ] {
        let build = |b: &mut GeometryGraphBuilder| {
            let basis = b.push_value(curve.clone()).unwrap();
            trimmed(b, basis, start, end, sense)
        };
        let want = run(&curve, FOUR, from, travel);
        assert_reads(&build, &want, &format!("{start:?} {end:?} {sense}"));
    }
    // On a trim, which hands them to its basis.
    let build = |b: &mut GeometryGraphBuilder| {
        let basis = b.push_value(curve.clone()).unwrap();
        let round = by_parameter(b, basis, (1.5, 2.5, false));
        trimmed(b, round, far(3.0), far(10.0), false)
    };
    let want = run(&curve, FOUR, 3.0, 2.0);
    assert_reads(&build, &want, "arc lengths on a trim against the sense");
}

/// A point the curve passes twice, off its seam or on it, names no one place, and one off the
/// curve none.
#[test]
fn a_point_that_names_no_one_place_is_refused() {
    let line = |points: &[(Scalar, Scalar)]| {
        Curve3::Polyline(Polyline3 {
            points: points.iter().map(|&(x, y)| p(x, y)).collect(),
            closed: true,
        })
    };
    let eight = line(&[(0.0, 0.0), (2.0, 2.0), (2.0, 0.0), (0.0, 2.0)]);
    let pinched = line(&[
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 0.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
    ]);
    for (curve, at, why) in [
        (eight, p(1.0, 1.0), PATH_POINT_AMBIGUOUS),
        (pinched, p(0.0, 0.0), PATH_POINT_AMBIGUOUS),
        (rectangle(true, false), p(1.0, 1.0), PATH_POINT_OFF_CURVE),
        // The seam of a B-spline has two parameters, and is not looked for past them.
        (leaf(0.0), p(0.0, 0.0), PATH_POINT_AMBIGUOUS),
    ] {
        let mut b = GeometryGraphBuilder::new();
        let basis = b.push_value(curve).unwrap();
        let curve = trimmed(
            &mut b,
            basis,
            TrimSelector::Point3(at),
            TrimSelector::Parameter(2.5),
            true,
        );
        let graph = b.finish(vec![curve]).unwrap();
        let refused = compiler().compile_polyline(&graph, curve, &options()).err();
        assert!(
            matches!(&refused, Some(GeomError::UnsupportedInput { input, .. }) if *input == why),
            "{at}: {refused:?}"
        );
    }
}

/// A sweep range on such a trim is read modulo the period, and one on the closed polyline
/// itself cuts it open.
#[test]
fn a_sweep_range_is_read_on_the_trim() {
    let square = rectangle(true, false);
    let build = |b: &mut GeometryGraphBuilder| {
        let basis = b.push_value(square.clone()).unwrap();
        by_parameter(b, basis, (2.5, 1.5, true))
    };
    let want = run(&square, FOUR, 3.0, 2.0);
    for range in [(3.0, 1.0), (-1.0, 1.0), (3.0, 5.0)] {
        assert_reads_over(&build, Some(range), &want, &format!("{range:?}"));
    }
    let build = |b: &mut GeometryGraphBuilder| {
        let basis = b.push_value(leaf(0.0)).unwrap();
        by_parameter(b, basis, (5.0, 3.5, true))
    };
    let want = run(&leaf(0.0), SPLINE, 5.5, 1.5);
    assert_reads_over(&build, Some((5.5, 3.0)), &want, "a range on the spline");
    let build = |b: &mut GeometryGraphBuilder| b.push_value(square.clone()).unwrap();
    let want = run(&square, FOUR, 0.5, 3.0);
    assert_reads_over(&build, Some((0.5, 3.5)), &want, "a range on the loop");
}

/// Inside a composite, and on a curve that a surface curve or a placement carries, a circle
/// included, whose span the sweep used to sort.
#[test]
fn a_carried_curve_goes_round_too() {
    let square = rectangle(true, false);
    let composite = |b: &mut GeometryGraphBuilder| {
        let basis = b.push_value(square.clone()).unwrap();
        let round = by_parameter(b, basis, (3.0, 1.0, true));
        let on = b
            .push_value(Curve3::Polyline(Polyline3 {
                points: vec![p(4.0, 0.0), p(6.0, 0.0)],
                closed: false,
            }))
            .unwrap();
        let segment = |curve| CurveSegment {
            curve,
            same_sense: true,
            transition: Transition::Discontinuous,
        };
        b.push(GeometryNode::CurveRelation(CurveRelation::Composite {
            segments: vec![segment(round), segment(on)],
        }))
        .unwrap()
    };
    let mut want = run(&square, FOUR, 3.0, 2.0);
    want.extend((1..=4000).map(|k| p(4.0 + Scalar::from(k) / 2000.0, 0.0)));
    assert_reads(&composite, &want, "in a composite");

    let circle = Curve3::Circle(Circle3 {
        frame: Frame3 {
            origin: p(1.0, 2.0),
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        },
        radius: 2.0,
    });
    let eighth = 0.25 * PI;
    for (curve, domain, trim, from, travel) in [
        (square, FOUR, (3.5, 0.25, true), 3.5, 0.75),
        (leaf(0.0), SPLINE, (5.0, 3.5, true), 5.0, 2.5),
        (
            circle.clone(),
            (0.0, TAU),
            (7.0 * eighth, eighth, true),
            7.0 * eighth,
            FRAC_PI_2,
        ),
        (
            circle,
            (0.0, TAU),
            (eighth, 7.0 * eighth, false),
            eighth,
            -FRAC_PI_2,
        ),
    ] {
        let want = run(&curve, domain, from, travel);
        for on_surface in [true, false] {
            let mut b = GeometryGraphBuilder::new();
            let basis = b.push_value(curve.clone()).unwrap();
            let line = Curve3::Polyline(Polyline3 {
                points: vec![p(9.0, -5.0), p(9.0, 4.0)],
                closed: false,
            });
            let carried = if on_surface {
                let frame = Frame3 {
                    origin: Point3::ZERO,
                    x: Vec3::X,
                    y: Vec3::Y,
                    z: Vec3::Z,
                };
                let surface = b.push_value(Surface::Plane(Plane { frame })).unwrap();
                let pcurve = b.push_value(flat(&line)).unwrap();
                b.push(GeometryNode::CurveRelation(CurveRelation::SurfaceCurve {
                    curve_3d: basis,
                    sides: SurfaceSides::one(surface, pcurve),
                    master: MasterRepresentation::Curve3d,
                }))
                .unwrap()
            } else {
                let line = b.push_value(line).unwrap();
                let station = CurveStation::new(line, Station::at(0.0));
                b.push(GeometryNode::InstanceAtStation(InstanceAtStation::new(
                    basis,
                    station.into(),
                )))
                .unwrap()
            };
            let curve = by_parameter(&mut b, carried, trim);
            let swept = disk(&mut b, curve, None);
            let graph = b.finish(vec![swept]).unwrap();
            let want: Vec<Point3> = if on_surface {
                want.clone()
            } else {
                let placement = placement(&graph, carried).unwrap().transform;
                want.iter()
                    .map(|&p| placement.transform_point3(p))
                    .collect()
            };
            assert_swept(&graph, swept, &want, &format!("carried {trim:?}"));
        }
    }
}

/// A B-spline marked closed whose ends are a centimetre apart has no seam to pass: selectors
/// out of order name the part between them, as on any open curve.
#[test]
fn a_curve_only_said_to_be_closed_is_open() {
    let curve = leaf(0.01);
    assert_trims(&curve, SPLINE, &[(5.0, 3.5, true)], 3.5, 1.5);
}

/// Parameters past the curve's ends are refused, not taken round.
#[test]
fn a_parameter_past_the_end_is_refused() {
    for (curve, trim) in [
        (rectangle(true, false), (4.5, 1.0, true)),
        (rectangle(true, false), (3.0, -0.5, true)),
        (leaf(0.0), (6.5, 3.0, true)),
        (leaf(0.0), (3.0, 1.5, true)),
    ] {
        let mut b = GeometryGraphBuilder::new();
        let basis = b.push_value(curve).unwrap();
        let curve = by_parameter(&mut b, basis, trim);
        let station = b
            .push(GeometryNode::CurveStation(CurveStation::new(
                curve,
                Station::at(0.0),
            )))
            .unwrap();
        let swept = disk(&mut b, curve, None);
        let graph = b.finish(vec![curve, station, swept]).unwrap();
        for refused in [
            compiler().compile_polyline(&graph, curve, &options()).err(),
            compiler().compile_mesh(&graph, swept, &options()).err(),
            resolve(&graph, station).err(),
        ] {
            assert!(
                matches!(refused, Some(GeomError::InvalidInput(_))),
                "{trim:?}: {refused:?}"
            );
        }
    }
}

/// The report of a disk swept round the seam does not measure it against the part the trim
/// leaves out: it is unbounded by name, and one that ends at the seam is certified.
#[test]
fn a_deviation_is_measured_on_the_part_the_trim_keeps() {
    for (trim, certified) in [((5.0, 3.5, true), false), ((4.0, 2.0, true), true)] {
        let mut b = GeometryGraphBuilder::new();
        let basis = b.push_value(leaf(0.0)).unwrap();
        let curve = by_parameter(&mut b, basis, trim);
        let swept = disk(&mut b, curve, None);
        let graph = b.finish(vec![swept]).unwrap();
        let (_, report) = compiler()
            .compile_mesh_with_deviation(&graph, swept, &options())
            .unwrap();
        assert_eq!(report.meets_requested(), certified, "{trim:?}: {report:?}");
    }
}
