//! Certified frames along an arc-length chain in the plane (#394): a rail
//! alignment of a straight, a cubic transition, an arc and a law that jumps, its
//! exact points, tangents and curvatures integrated here without the library.

use axiolid_core::{Frame2, Point2, Point3, Scalar, Vec2, Vec3};
use axiolid_curve::{
    BSplineCurve2, Chain2, ChainPiece2, Circle2, CurvatureLaw, Curve2, KnotSpec, SeamSide,
};
use axiolid_evaluate::station::{
    station_section2_on, CompositeBasis, FrameLaw, FrameReading, SectionFrame, StationCurve,
    StationPiece,
};

const TOLERANCE: Scalar = 1e-9;
const READINGS: [FrameReading; 2] = [FrameReading::Section, FrameReading::Plan];

/// Straight, the cubic, the arc, and the law of three parts.
const STRAIGHT: Scalar = 20.0;
const CUBIC: Scalar = 40.0;
const ARC: Scalar = 30.0;
const RADIUS: Scalar = 200.0;
const LAW: Scalar = 45.0;
/// The arc's end, and where the law jumps after it.
const JOINS: [Scalar; 3] = [STRAIGHT, STRAIGHT + CUBIC, STRAIGHT + CUBIC + ARC];
const JUMPS: [Scalar; 2] = [JOINS[2] + 10.0, JOINS[2] + 25.0];

/// `y = STEEP x^3`, about as a transition to the arc's radius.
const STEEP: Scalar = 1.0 / (6.0 * RADIUS * CUBIC);

fn frame() -> Frame2 {
    Frame2 {
        origin: Point2::new(3.0, -1.0),
        x: Vec2::new(0.6, 0.8),
        y: Vec2::new(-0.8, 0.6),
    }
}

fn law() -> CurvatureLaw {
    CurvatureLaw::piecewise(
        vec![10.0, 25.0],
        vec![
            CurvatureLaw::Constant { curvature: 0.0 },
            CurvatureLaw::Constant { curvature: 0.01 },
            CurvatureLaw::clothoid(-0.004, 0.006, 20.0),
        ],
    )
}

fn chain() -> Curve2 {
    // The cubic over [0, 60] of x, as a Bezier curve.
    let wide = 60.0;
    let height = STEEP * wide * wide * wide;
    let cubic = Curve2::BSpline(BSplineCurve2 {
        degree: 3,
        control_points: vec![
            Point2::ZERO,
            Point2::new(wide / 3.0, 0.0),
            Point2::new(2.0 * wide / 3.0, 0.0),
            Point2::new(wide, height),
        ],
        knots: vec![0.0, 1.0],
        multiplicities: vec![4, 4],
        weights: None,
        closed: false,
        self_intersect: None,
        knot_spec: KnotSpec::Unspecified,
    });
    // From its lowest point on, turning left.
    let arc = Curve2::Circle(Circle2 {
        frame: Frame2 {
            origin: Point2::new(0.0, RADIUS),
            x: -Vec2::Y,
            y: Vec2::X,
        },
        radius: RADIUS,
    });
    let part = |curve, length| ChainPiece2::Parametric {
        curve,
        start: 0.0,
        length,
    };
    Curve2::Chain(Chain2::new(
        frame(),
        vec![
            ChainPiece2::Intrinsic {
                curvature: CurvatureLaw::Constant { curvature: 0.0 },
                length: STRAIGHT,
            },
            part(cubic, CUBIC),
            part(arc, ARC),
            ChainPiece2::Intrinsic {
                curvature: law(),
                length: LAW,
            },
        ],
    ))
}

/// The curvature at `s` from `side`, and the `x` of the cubic there.
fn curvature(s: Scalar, x: Scalar, side: SeamSide) -> Scalar {
    let past = |at: Scalar| s > at || (s == at && side == SeamSide::Outgoing);
    if past(JOINS[2]) {
        if past(JUMPS[1]) {
            -0.004 + 0.01 * (s - JUMPS[1]) / 20.0
        } else if past(JUMPS[0]) {
            0.01
        } else {
            0.0
        }
    } else if past(JOINS[1]) {
        1.0 / RADIUS
    } else if past(JOINS[0]) {
        let slope = 3.0 * STEEP * x * x;
        6.0 * STEEP * x / (1.0 + slope * slope).powf(1.5)
    } else {
        0.0
    }
}

struct Exact {
    point: Vec3,
    tangent: Vec3,
    lateral: Vec3,
    bend: Scalar,
}

/// The chain at `s`: heading and place by Runge and Kutta's rule from the start,
/// each smooth stretch by itself.
fn exact(s: Scalar, side: SeamSide) -> Exact {
    let stops = [
        0.0,
        JOINS[0],
        JOINS[1],
        JOINS[2],
        JUMPS[0],
        JUMPS[1],
        JOINS[2] + LAW,
    ];
    // x, y, heading, and x of the cubic.
    let mut state = [0.0; 4];
    for part in stops.windows(2) {
        let to = part[1].min(s);
        if to <= part[0] {
            break;
        }
        let steps = 400;
        let h = (to - part[0]) / Scalar::from(steps);
        let rate = |s: Scalar, y: [Scalar; 4]| {
            let inside = s.clamp(part[0], part[1]);
            let from = if inside >= part[1] {
                SeamSide::Incoming
            } else {
                SeamSide::Outgoing
            };
            let slope = 3.0 * STEEP * y[3] * y[3];
            let run = if part[0] == JOINS[0] {
                1.0 / slope.hypot(1.0)
            } else {
                0.0
            };
            [y[2].cos(), y[2].sin(), curvature(inside, y[3], from), run]
        };
        for k in 0..steps {
            let s = part[0] + h * Scalar::from(k);
            let add = |y: [Scalar; 4], d: [Scalar; 4], f: Scalar| {
                core::array::from_fn(|i| y[i] + d[i] * f)
            };
            let a = rate(s, state);
            let b = rate(s + 0.5 * h, add(state, a, 0.5 * h));
            let c = rate(s + 0.5 * h, add(state, b, 0.5 * h));
            let d = rate(s + h, add(state, c, h));
            state = core::array::from_fn(|i| {
                state[i] + h / 6.0 * (a[i] + 2.0 * b[i] + 2.0 * c[i] + d[i])
            });
        }
    }
    let f = frame();
    let world = |x: Scalar, y: Scalar| {
        let v = f.x * x + f.y * y;
        Vec3::new(v.x, v.y, 0.0)
    };
    let (sin, cos) = state[2].sin_cos();
    let tangent = world(cos, sin);
    Exact {
        point: world(state[0], state[1]) + Vec3::new(f.origin.x, f.origin.y, 0.0),
        tangent,
        lateral: Vec3::Z.cross(tangent),
        bend: curvature(s, state[3], side),
    }
}

fn off(read: &SectionFrame, exact: &Exact) -> [Scalar; 2] {
    let axis = (read.tangent - exact.tangent)
        .length()
        .max((read.lateral - exact.lateral).length())
        .max((read.up - Vec3::Z).length());
    [(read.point - Point3::ZERO - exact.point).length(), axis]
}

/// A span in each smooth part, from end to end or inside.
const SPANS: [(Scalar, Scalar); 7] = [
    (0.0, 20.0),
    (20.0, 60.0),
    (27.0, 41.0),
    (60.0, 90.0),
    (90.0, 100.0),
    (100.0, 115.0),
    (115.0, 135.0),
];

#[test]
fn runs_along_a_chain_are_bounded_against_its_integral() {
    let curve = chain();
    let law = FrameLaw::atomic(StationCurve::Two(&curve), None, TOLERANCE).unwrap();
    for (lo, hi) in SPANS {
        for reading in READINGS {
            let what = format!("{reading:?} [{lo}, {hi}]");
            let bounds = law.bounds(lo, hi, reading).expect(&what);
            assert_eq!(bounds.measure, 0.0, "{what}");
            assert!(
                bounds.point_error <= 4.0 * TOLERANCE && bounds.axis_error <= 1e-7,
                "{what}: {bounds:?}"
            );
            for (d, side) in [(lo, SeamSide::Outgoing), (hi, SeamSide::Incoming)] {
                let read = station_section2_on(&curve, d, side).unwrap();
                let [point, axis] = off(&read, &exact(d, side));
                assert!(point <= bounds.point_error + 1e-11, "{what}: {point}");
                assert!(axis <= bounds.axis_error + 1e-11, "{what}: {axis}");
            }
            assert!(law.has_bend(lo, hi), "{what}");
            let rates = law.rates(lo, hi, reading).expect(&what);
            let h = 1e-3;
            for i in 0..=10 {
                let d = lo + 2.0 * h + (hi - lo - 4.0 * h) * Scalar::from(i) / 10.0;
                let at = |d| exact(d, SeamSide::Outgoing);
                let (a, e, b) = (at(d - h), at(d), at(d + h));
                let bend = (b.tangent - a.tangent) / (2.0 * h);
                let turn = (b.tangent - 2.0 * e.tangent + a.tangent) / (h * h);
                for [first, second] in [bounds.tangent, bounds.lateral] {
                    assert!(bend.length() <= first + 1e-7, "{what} at {d}");
                    assert!(turn.length() <= second + 1e-6, "{what} at {d}");
                }
                assert!(bounds.point[0] >= 1.0 - 1e-12 && bounds.point[1] >= bend.length() - 1e-7);
                for (name, rate, value) in [
                    ("forward", rates.forward, 1.0),
                    ("rise", rates.rise, 0.0),
                    ("lateral", rates.lateral, e.bend),
                    ("up", rates.up, 0.0),
                    ("twist", rates.twist, 0.0),
                ] {
                    assert!(
                        rate.range[0] - 1e-12 <= value && value <= rate.range[1] + 1e-12,
                        "{what}: {name} {value} outside {rate:?} at {d}"
                    );
                }
                if i == 5 {
                    let gap = (rates.lateral.middle - e.bend).abs();
                    assert!(gap <= rates.lateral.error + 1e-12, "{what}: {gap}");
                    assert!(rates.lateral.error < 1e-6, "{what}: {rates:?}");
                }
            }
        }
    }
}

/// A run over a join or a jump of the curvature has no second derivative there; one
/// station on it has a frame, whichever side is named.
#[test]
fn joins_and_jumps_stop_a_run_and_not_a_station() {
    let curve = chain();
    let law = FrameLaw::atomic(StationCurve::Two(&curve), None, TOLERANCE).unwrap();
    for at in JOINS.into_iter().chain(JUMPS) {
        for reading in READINGS {
            assert!(law.bounds(at - 3.0, at + 3.0, reading).is_none(), "{at}");
            assert!(law.rates(at - 3.0, at + 3.0, reading).is_none(), "{at}");
            for side in [SeamSide::Incoming, SeamSide::Outgoing] {
                let error = law.error_at(at, side, reading).expect("certified");
                let read = station_section2_on(&curve, at, side).unwrap();
                let [point, axis] = off(&read, &exact(at, side));
                assert!(
                    point <= error.point + 1e-11 && axis <= error.axis + 1e-11,
                    "{at}"
                );
                assert!(
                    error.point <= 4.0 * TOLERANCE && error.axis <= 1e-7,
                    "{error:?}"
                );
            }
        }
    }
}

#[test]
fn a_reversed_piece_of_a_chain_is_bounded() {
    let curve = chain();
    let piece = StationPiece::between(StationCurve::Two(&curve), 25.0, 55.0).unwrap();
    let basis = CompositeBasis::new(vec![piece.reversed()]).unwrap();
    let law = basis.frame_law(TOLERANCE).unwrap();
    let bounds = law.bounds(5.0, 25.0, FrameReading::Section).unwrap();
    for u in [5.0, 25.0] {
        let read = basis.section_on(u, SeamSide::Outgoing).unwrap();
        let mut exact = exact(55.0 - u, SeamSide::Outgoing);
        (exact.tangent, exact.lateral) = (-exact.tangent, -exact.lateral);
        let [point, axis] = off(&read, &exact);
        assert!(point <= bounds.point_error + 1e-11 && axis <= bounds.axis_error + 1e-11);
    }
}

/// A stretched start frame carries no arc length, so nothing is certified on it.
#[test]
fn a_chain_in_a_stretched_frame_is_not_certified() {
    let Curve2::Chain(mut chain) = chain() else {
        unreachable!()
    };
    chain.start.x *= 1.1;
    let curve = Curve2::Chain(chain);
    let law = FrameLaw::atomic(StationCurve::Two(&curve), None, TOLERANCE).unwrap();
    for reading in READINGS {
        assert!(law.bounds(2.0, 9.0, reading).is_none());
        assert!(law.rates(2.0, 9.0, reading).is_none());
        assert!(law.error_at(5.0, SeamSide::Outgoing, reading).is_none());
    }
}
