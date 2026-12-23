//! Certified frame laws under vertical clothoids and over chain plans (#522).
//!
//! The reference is the profile's own definition, a plane curve `(D(s), Z(s))`
//! with `Z' / D' = tan(theta)`, `theta` the integral of its curvature: `D` and `Z`
//! by the Fresnel integrals' power series, `s` from the plan distance by Newton on
//! them. The plans' points are closed forms or the same series, and the frames are
//! built here as the section frames are defined.

use axiolid_core::{Frame2, Point2, Point3, Scalar, Vec2, Vec3};
use axiolid_curve::{
    BankConvention, Banked3, CantLaw, CantPiece, Chain2, ChainPiece2, Circle2, CurvatureLaw,
    Curve2, Curve3, Elevated3, ElevationLaw, Intrinsic2, Line2, SeamSide,
};
use axiolid_evaluate::station::{
    piece_frame_bounds, station_section3_on, CompositeBasis, FrameLaw, FrameReading, SectionFrame,
    StationCurve, StationPiece,
};

const TOLERANCE: Scalar = 1e-6;
const READINGS: [FrameReading; 2] = [FrameReading::Section, FrameReading::Plan];

/// `int_0^s (cos(a u^2), sin(a u^2)) du` by its power series.
fn fresnel(a: Scalar, s: Scalar) -> Vec2 {
    let (mut x, mut y) = (0.0, 0.0);
    let mut term = s;
    for n in 0..60 {
        if n > 0 {
            term *= a * s * s / Scalar::from(n);
        }
        let value = term / Scalar::from(2 * n + 1);
        match n % 4 {
            0 => x += value,
            1 => y += value,
            2 => x -= value,
            _ => y -= value,
        }
    }
    Vec2::new(x, y)
}

fn rotate(angle: Scalar, v: Vec2) -> Vec2 {
    let (s, c) = angle.sin_cos();
    Vec2::new(c * v.x - s * v.y, s * v.x + c * v.y)
}

/// Half the curvature rate of the vertical clothoid: curvature 0 to 1/300 in 60 m.
const A: Scalar = 0.5 / (300.0 * 60.0);

/// Height, grade and `z''` of a vertical clothoid from grade `g0` at `d`.
fn vertical(g0: Scalar, d: Scalar) -> [Scalar; 3] {
    let start = g0.atan();
    let at = |s: Scalar| rotate(start, fresnel(A, s));
    let mut s = d;
    for _ in 0..60 {
        s -= (at(s).x - d) / (start + A * s * s).cos();
    }
    let theta = start + A * s * s;
    [at(s).y, theta.tan(), 2.0 * A * s / theta.cos().powi(3)]
}

fn clothoid_profile(height: Scalar, g0: Scalar) -> ElevationLaw {
    ElevationLaw::intrinsic(height, g0, CurvatureLaw::clothoid(0.0, 1.0 / 300.0, 60.0))
}

/// The profiles: a vertical clothoid alone, one after a grade of 1 % with a kink at
/// 20 m, and a parabola after the same grade and kink.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Profile {
    Clothoid,
    Kinked,
    Parabola,
}

impl Profile {
    fn law(self) -> ElevationLaw {
        match self {
            Self::Clothoid => clothoid_profile(0.0, 0.01),
            Self::Kinked => ElevationLaw::Piecewise {
                breaks: vec![20.0],
                laws: vec![
                    ElevationLaw::constant_grade(5.0, 0.01),
                    clothoid_profile(5.2, 0.03),
                ],
            },
            Self::Parabola => ElevationLaw::Piecewise {
                breaks: vec![20.0],
                laws: vec![
                    ElevationLaw::constant_grade(5.0, 0.01),
                    ElevationLaw::parabolic(5.2, 0.03, -0.01, 80.0),
                ],
            },
        }
    }

    fn at(self, d: Scalar, side: SeamSide) -> [Scalar; 3] {
        match self {
            Self::Clothoid => vertical(0.01, d),
            Self::Kinked | Self::Parabola
                if d < 20.0 || (d == 20.0 && side == SeamSide::Incoming) =>
            {
                [5.0 + 0.01 * d, 0.01, 0.0]
            }
            Self::Kinked => {
                let [z, g, b] = vertical(0.03, d - 20.0);
                [5.2 + z, g, b]
            }
            Self::Parabola => {
                let u = d - 20.0;
                [5.2 + 0.03 * u - 0.00025 * u * u, 0.03 - 0.0005 * u, -0.0005]
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
enum Plan {
    Line,
    Circle,
    Clothoid,
    /// 30 m straight, then a clothoid to a radius of 300 m in 60 m.
    Chain,
}

fn frame() -> Frame2 {
    Frame2 {
        origin: Point2::new(3.0, -1.0),
        x: Vec2::new(0.6, 0.8),
        y: Vec2::new(-0.8, 0.6),
    }
}

impl Plan {
    fn curve(self) -> Curve2 {
        let law = CurvatureLaw::clothoid(0.0, 1.0 / 300.0, 60.0);
        match self {
            Self::Line => Curve2::Line(Line2 {
                origin: frame().origin,
                direction: 5.0 * frame().x,
            }),
            Self::Circle => Curve2::Circle(Circle2 {
                frame: frame(),
                radius: 80.0,
            }),
            Self::Clothoid => Curve2::Intrinsic(Intrinsic2::new(frame(), law, 60.0)),
            Self::Chain => Curve2::Chain(Chain2::new(
                frame(),
                vec![
                    ChainPiece2::Intrinsic {
                        curvature: CurvatureLaw::Constant { curvature: 0.0 },
                        length: 30.0,
                    },
                    ChainPiece2::Intrinsic {
                        curvature: law,
                        length: 60.0,
                    },
                ],
            )),
        }
    }

    /// The point and the unit tangent at `d`.
    fn at(self, d: Scalar) -> (Vec2, Vec2) {
        let f = frame();
        let (local, heading) = match self {
            Self::Line => (Vec2::new(d, 0.0), 0.0),
            Self::Circle => {
                let a = d / 80.0;
                let p = Vec2::new(80.0 * a.cos(), 80.0 * a.sin());
                (p, a + core::f64::consts::FRAC_PI_2)
            }
            Self::Clothoid => (fresnel(A, d), A * d * d),
            Self::Chain => {
                let s = (d - 30.0).max(0.0);
                (Vec2::new(d.min(30.0), 0.0) + fresnel(A, s), A * s * s)
            }
        };
        let world = |v: Vec2| f.x * v.x + f.y * v.y;
        let (sin, cos) = heading.sin_cos();
        (f.origin + world(local), world(Vec2::new(cos, sin)))
    }
}

const PLANS: [Plan; 4] = [Plan::Line, Plan::Circle, Plan::Clothoid, Plan::Chain];

#[derive(Clone, Copy, Debug)]
struct Case {
    plan: Plan,
    profile: Profile,
    bank: Option<BankConvention>,
}

const GAUGE: Scalar = 1.5;

/// The cant, the pivot and its rate at `d`: at 20 m the cant jumps and the pivot
/// turns.
fn banking(d: Scalar, side: SeamSide) -> [Scalar; 3] {
    if d < 20.0 || (d == 20.0 && side == SeamSide::Incoming) {
        [0.005 * d, 0.002 * d, 0.002]
    } else {
        let u = d - 20.0;
        [0.2 + 0.0075 * u, 0.04 + 0.0005 * u, 0.0005]
    }
}

struct Exact {
    point: Vec3,
    derivative: Vec3,
    tangent: Vec3,
    lateral: Vec3,
    up: Vec3,
}

impl Case {
    fn curve(self) -> Curve3 {
        let base = Elevated3::new(self.plan.curve(), self.profile.law());
        match self.bank {
            None => Curve3::Elevated(base),
            Some(convention) => Curve3::Banked(Banked3::new(
                base,
                CantLaw::new(vec![
                    CantPiece::linear(20.0, 0.0, 0.1),
                    CantPiece::linear(40.0, 0.2, 0.5),
                ]),
                CantLaw::new(vec![
                    CantPiece::linear(20.0, 0.0, 0.04),
                    CantPiece::linear(40.0, 0.04, 0.06),
                ]),
                GAUGE,
                convention,
            )),
        }
    }

    fn at(self, d: Scalar, side: SeamSide) -> Exact {
        let (p, t) = self.plan.at(d);
        let [z, g, _] = self.profile.at(d, side);
        let [cant, pivot, turning] = banking(d, side);
        let (raised, rate) = match self.bank {
            Some(_) => (z + pivot, g + turning),
            None => (z, g),
        };
        let derivative = Vec3::new(t.x, t.y, rate);
        let tangent = derivative.normalize();
        let normal = Vec3::new(-t.y, t.x, 0.0);
        let up = tangent.cross(normal);
        let sine = cant / GAUGE;
        let roll = match self.bank {
            None => 0.0,
            Some(BankConvention::VerticalRise) => (sine * rate.hypot(1.0)).asin(),
            Some(_) => sine.asin(),
        };
        let (sin, cos) = roll.sin_cos();
        Exact {
            point: Vec3::new(p.x, p.y, raised),
            derivative,
            tangent,
            lateral: cos * normal + sin * up,
            up: cos * up - sin * normal,
        }
    }
}

/// A part of an exact frame.
type Axis = fn(&Exact) -> Vec3;

fn read_as(e: Exact, reading: FrameReading) -> Exact {
    if reading == FrameReading::Section {
        return e;
    }
    let t = Vec3::new(e.tangent.x, e.tangent.y, 0.0).normalize();
    Exact {
        tangent: t,
        lateral: Vec3::new(-t.y, t.x, 0.0),
        up: Vec3::Z,
        ..e
    }
}

/// The largest distances of the read point and axes from the exact ones.
fn off(read: &SectionFrame, exact: &Exact) -> [Scalar; 2] {
    let axis = (read.tangent - exact.tangent)
        .length()
        .max((read.lateral - exact.lateral).length())
        .max((read.up - exact.up).length());
    [(read.point - Point3::ZERO - exact.point).length(), axis]
}

fn section(curve: &Curve3, d: Scalar, side: SeamSide, reading: FrameReading) -> SectionFrame {
    let frame = station_section3_on(curve, d, side).unwrap();
    match reading {
        FrameReading::Section => frame,
        _ => frame.plan().unwrap(),
    }
}

fn cases() -> Vec<Case> {
    let mut out = Vec::new();
    for plan in PLANS {
        for profile in [Profile::Clothoid, Profile::Kinked, Profile::Parabola] {
            // A closed-form profile over these plans needs no table.
            if profile == Profile::Parabola && !matches!(plan, Plan::Chain) {
                continue;
            }
            for bank in [
                None,
                Some(BankConvention::TangentRotation),
                Some(BankConvention::VerticalRise),
            ] {
                out.push(Case {
                    plan,
                    profile,
                    bank,
                });
            }
        }
    }
    assert_eq!(out.len(), 27);
    out
}

/// Spans within the pieces of every plan and profile (20 and 30).
const SPANS: [(Scalar, Scalar); 5] = [
    (0.0, 20.0),
    (2.0, 9.0),
    (20.0, 30.0),
    (31.0, 45.0),
    (50.0, 60.0),
];

/// The bounds, the rates and the read frames' errors over every span against the
/// reference and its differences.
#[test]
fn runs_under_a_vertical_clothoid_are_bounded_against_its_series() {
    for case in cases() {
        let curve = case.curve();
        let law = FrameLaw::atomic(StationCurve::Three(&curve), None, TOLERANCE).unwrap();
        for (lo, hi) in SPANS {
            for reading in READINGS {
                let what = format!("{case:?} {reading:?} [{lo}, {hi}]");
                let bounds = law.bounds(lo, hi, reading).expect(&what);
                assert_eq!(bounds.measure, 0.0, "{what}");
                assert!(
                    bounds.point_error <= 2.0 * TOLERANCE && bounds.axis_error <= 1e-7,
                    "{what}: {bounds:?}"
                );
                for (d, side) in [(lo, SeamSide::Outgoing), (hi, SeamSide::Incoming)] {
                    let exact = read_as(case.at(d, side), reading);
                    let [point, axis] = off(&section(&curve, d, side, reading), &exact);
                    assert!(point <= bounds.point_error, "{what}: {point}");
                    assert!(axis <= bounds.axis_error, "{what}: {axis}");
                }
                let rates = law.rates(lo, hi, reading).expect(&what);
                assert!(law.has_bend(lo, hi));
                let h = 1e-3;
                for i in 0..=20 {
                    // Clear of the ends, where a side would have to be named.
                    let d = lo + 2.0 * h + (hi - lo - 4.0 * h) * Scalar::from(i) / 20.0;
                    let at = |d| read_as(case.at(d, SeamSide::Outgoing), reading);
                    let (a, e, b) = (at(d - h), at(d), at(d + h));
                    let first = |f: Axis| (f(&b) - f(&a)) / (2.0 * h);
                    let second = |f: Axis| (f(&b) - 2.0 * f(&e) + f(&a)) / (h * h);
                    let axes: [(Axis, [Scalar; 2]); 4] = [
                        (|e| e.point, bounds.point),
                        (|e| e.tangent, bounds.tangent),
                        (|e| e.lateral, bounds.lateral),
                        (|e| e.up, bounds.up),
                    ];
                    for (f, [b1, b2]) in axes {
                        assert!(first(f).length() <= b1 + 1e-7, "{what} at {d}");
                        assert!(second(f).length() <= b2 + 1e-6, "{what} at {d}");
                    }
                    let (dt, dl) = (first(|e| e.tangent), first(|e| e.lateral));
                    for (name, rate, value) in [
                        ("forward", rates.forward, e.derivative.dot(e.tangent)),
                        ("rise", rates.rise, e.derivative.dot(e.up)),
                        ("lateral", rates.lateral, e.lateral.dot(dt)),
                        ("up", rates.up, e.up.dot(dt)),
                        ("twist", rates.twist, e.up.dot(dl)),
                    ] {
                        assert!(
                            rate.range[0] - 1e-7 <= value && value <= rate.range[1] + 1e-7,
                            "{what}: {name} {value} outside {rate:?} at {d}"
                        );
                        if i == 10 {
                            assert!(
                                (rate.middle - value).abs() <= rate.error + 1e-7,
                                "{what}: {name}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// One station: on a kink of the profile the side named is read, and the error
/// covers the exact frame of that side, on a seam of the plan and anywhere else.
#[test]
fn stations_under_a_vertical_clothoid_are_charged_on_either_side() {
    for case in cases() {
        let curve = case.curve();
        let law = FrameLaw::atomic(StationCurve::Three(&curve), None, TOLERANCE).unwrap();
        for d in [0.0, 7.3, 20.0, 30.0, 41.7, 60.0] {
            for side in [SeamSide::Incoming, SeamSide::Outgoing] {
                for reading in READINGS {
                    let error = law.error_at(d, side, reading).expect("certified");
                    let exact = read_as(case.at(d, side), reading);
                    let [point, axis] = off(&section(&curve, d, side, reading), &exact);
                    assert!(
                        point <= error.point && axis <= error.axis,
                        "{case:?} {reading:?} {side:?} at {d}: {point} {axis} {error:?}"
                    );
                    assert!(
                        error.point <= 2.0 * TOLERANCE && error.axis <= 1e-7,
                        "{case:?} at {d}: {error:?}"
                    );
                }
            }
        }
    }
}

/// The closed-form bounds alone state no error of a read frame, so they certify none
/// of these curves: only [`FrameLaw`] compares what it reads.
#[test]
fn the_closed_form_bounds_refuse_a_curve_read_through_a_table() {
    for case in cases() {
        let curve = case.curve();
        let piece = StationPiece::between(StationCurve::Three(&curve), 2.0, 9.0).unwrap();
        for reading in READINGS {
            assert!(
                piece_frame_bounds(&piece, 0.0, 7.0, reading).is_none(),
                "{case:?}"
            );
        }
    }
}

/// A piece of a composite, travelled backwards after another, reads the same law.
#[test]
fn a_reversed_piece_of_a_composite_is_bounded() {
    let case = Case {
        plan: Plan::Line,
        profile: Profile::Clothoid,
        bank: None,
    };
    let curve = case.curve();
    let piece = StationPiece::between(StationCurve::Three(&curve), 10.0, 50.0).unwrap();
    let basis = CompositeBasis::new(vec![piece.reversed()]).unwrap();
    let law = basis.frame_law(TOLERANCE).unwrap();
    let bounds = law.bounds(5.0, 30.0, FrameReading::Section).unwrap();
    for u in [5.0, 30.0] {
        let read = basis.section_on(u, SeamSide::Outgoing).unwrap();
        let mut exact = case.at(50.0 - u, SeamSide::Outgoing);
        (exact.tangent, exact.lateral) = (-exact.tangent, -exact.lateral);
        let [point, axis] = off(&read, &exact);
        assert!(point <= bounds.point_error && axis <= bounds.axis_error);
    }
}

/// A profile that turns vertical 163 m on is bounded up to near there and not past
/// it, and what is asked first changes nothing.
#[test]
fn a_profile_is_bounded_as_far_as_it_is_a_height() {
    let case = Case {
        plan: Plan::Line,
        profile: Profile::Clothoid,
        bank: None,
    };
    let curve = case.curve();
    let fresh = || FrameLaw::atomic(StationCurve::Three(&curve), None, TOLERANCE).unwrap();
    // Where the heading reaches a right angle.
    let s = ((core::f64::consts::FRAC_PI_2 - 0.01_f64.atan()) / A).sqrt();
    let end = rotate(0.01_f64.atan(), fresnel(A, s)).x;
    let law = fresh();
    for d in [0.9, 0.99, 0.9995, 0.02, 0.95, 0.0, 0.5].map(|share| share * end) {
        let error = law
            .error_at(d, SeamSide::Outgoing, FrameReading::Section)
            .unwrap_or_else(|| panic!("{d} of {end}"));
        let exact = case.at(d, SeamSide::Outgoing);
        let read = section(&curve, d, SeamSide::Outgoing, FrameReading::Section);
        let [point, axis] = off(&read, &exact);
        assert!(point <= error.point && axis <= error.axis, "{d}: {error:?}");
        assert_eq!(
            Some(error),
            fresh().error_at(d, SeamSide::Outgoing, FrameReading::Section)
        );
    }
    for d in [1.01 * end, 2.0 * end] {
        assert!(law
            .error_at(d, SeamSide::Outgoing, FrameReading::Section)
            .is_none());
        assert!(law.bounds(1.0, d, FrameReading::Section).is_none());
    }
}

/// Where the profile's curvature jumps a run has no second derivative and stays
/// unbounded across it; beside it, and for one station on it, it is certified.
#[test]
fn a_seam_of_the_curvature_law_stops_a_run_and_not_a_station() {
    // Straight for 20 m, then a radius of 300 m, from a level start.
    let curvature = CurvatureLaw::piecewise(
        vec![20.0],
        vec![
            CurvatureLaw::Constant { curvature: 0.0 },
            CurvatureLaw::Constant {
                curvature: 1.0 / 300.0,
            },
        ],
    );
    let curve = Curve3::Elevated(Elevated3::new(
        Plan::Line.curve(),
        ElevationLaw::intrinsic(2.0, 0.0, curvature),
    ));
    let exact = |d: Scalar| {
        let (p, t) = Plan::Line.at(d);
        let sine = (d - 20.0).max(0.0) / 300.0;
        let cosine = (1.0 - sine * sine).sqrt();
        let derivative = Vec3::new(t.x, t.y, sine / cosine);
        let normal = Vec3::new(-t.y, t.x, 0.0);
        Exact {
            point: Vec3::new(p.x, p.y, 2.0 + 300.0 * (1.0 - cosine)),
            derivative,
            tangent: derivative.normalize(),
            lateral: normal,
            up: derivative.normalize().cross(normal),
        }
    };
    let law = FrameLaw::atomic(StationCurve::Three(&curve), None, TOLERANCE).unwrap();
    let reading = FrameReading::Section;
    assert!(law.bounds(15.0, 25.0, reading).is_none());
    assert!(law.rates(15.0, 25.0, reading).is_none());
    for (lo, hi) in [(3.0, 18.0), (22.0, 55.0)] {
        let bounds = law.bounds(lo, hi, reading).unwrap();
        for (d, side) in [(lo, SeamSide::Outgoing), (hi, SeamSide::Incoming)] {
            let [point, axis] = off(&section(&curve, d, side, reading), &exact(d));
            assert!(point <= bounds.point_error && axis <= bounds.axis_error);
        }
        let rates = law.rates(lo, hi, reading).unwrap();
        let mid = 0.5 * (lo + hi);
        // `U.T' = k / cos` in plan distance.
        let bend = if mid < 20.0 {
            0.0
        } else {
            exact(mid).derivative.length() / 300.0
        };
        assert!((rates.up.middle - bend).abs() <= rates.up.error + 1e-15);
        assert!(rates.up.error <= 1e-8, "{:?}", rates.up);
    }
    for d in [19.99, 20.0, 20.01] {
        let error = law.error_at(d, SeamSide::Outgoing, reading).unwrap();
        let read = section(&curve, d, SeamSide::Outgoing, reading);
        let [point, axis] = off(&read, &exact(d));
        assert!(point <= error.point && axis <= error.axis, "{error:?}");
    }
}
