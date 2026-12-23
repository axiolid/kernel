//! The stated evaluation rounding (#460) against the same formulas in double-double
//! arithmetic, about 31 digits: every family far from the origin, at large
//! parameters, small and large, with rational weights.
//!
//! The reference is written from each family's definition, not from the evaluators.

use axiolid_core::{Frame3, Point2, Point3, Scalar, Vec3};
use axiolid_curve::{
    BSplineCurve3, BSplineSurface, Circle3, Curve3, Ellipse3, KnotSpec, Line3, Polyline3,
};
use axiolid_evaluate::evaluate3;
use axiolid_evaluate::rounding::{
    curve3_point_error, curve3_point_scale, surface_point_error, surface_point_scale,
    PointScaleError, POINT_EPSILONS,
};
use axiolid_evaluate::surface::evaluate;
use axiolid_surface::{Cone, Cylinder, EllipticalCylinder, Plane, Sphere, Surface, Torus};

/// An unevaluated sum `hi + lo`, `|lo|` at most half a unit in `hi`'s last place.
#[derive(Debug, Clone, Copy)]
struct Dd(Scalar, Scalar);

fn dd(x: Scalar) -> Dd {
    Dd(x, 0.0)
}

fn two_sum(a: Scalar, b: Scalar) -> Dd {
    let s = a + b;
    let v = s - a;
    Dd(s, (a - (s - v)) + (b - v))
}

impl core::ops::Add for Dd {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        let (s, t) = (two_sum(self.0, o.0), two_sum(self.1, o.1));
        let c = two_sum(s.0, s.1 + t.0);
        two_sum(c.0, c.1 + t.1)
    }
}

impl core::ops::Neg for Dd {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0, -self.1)
    }
}

impl core::ops::Sub for Dd {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        self + -o
    }
}

impl core::ops::Mul for Dd {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let p = self.0 * o.0;
        let e = self.0.mul_add(o.0, -p);
        two_sum(p, e + (self.0 * o.1 + self.1 * o.0))
    }
}

impl core::ops::Div for Dd {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let q = self.0 / o.0;
        let r = self - o * dd(q);
        let q2 = r.0 / o.0;
        let r = r - o * dd(q2);
        two_sum(q, q2) + dd(r.0 / o.0)
    }
}

/// Sine and cosine: reduced by quarter turns, halved, summed and doubled again.
fn sin_cos(x: Dd) -> (Dd, Dd) {
    // Pi over two to 32 digits; the turns here are few.
    let quarter = Dd(core::f64::consts::FRAC_PI_2, 6.123_233_995_736_766e-17);
    let turns = (x.0 / quarter.0).round();
    let r = (x - quarter * dd(turns)) * dd(1.0 / 64.0);
    let (mut s, mut c, mut term) = (dd(0.0), dd(0.0), dd(1.0));
    // sin r and 1 - cos r, which halving keeps from cancelling.
    for k in 1..24 {
        term = term * r / dd(f64::from(k));
        match k % 4 {
            1 => s = s + term,
            2 => c = c + term,
            3 => s = s - term,
            _ => c = c - term,
        }
    }
    for _ in 0..6 {
        // sin 2r = 2 sin r (1 - v), v' = 2 v (2 - v), v = 1 - cos r.
        let v = c;
        c = dd(2.0) * v * (dd(2.0) - v);
        s = dd(2.0) * s * (dd(1.0) - v);
    }
    let (s, c) = (s, dd(1.0) - c);
    match turns.rem_euclid(4.0) as u8 {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}

type P = [Dd; 3];

fn point(p: Vec3) -> P {
    [dd(p.x), dd(p.y), dd(p.z)]
}

fn placed(f: &Frame3, [x, y, z]: P) -> P {
    core::array::from_fn(|k| dd(f.origin[k]) + dd(f.x[k]) * x + dd(f.y[k]) * y + dd(f.z[k]) * z)
}

/// A B-spline's value over the last axis's control rows, by the recurrence of its
/// basis functions (Cox-de Boor), in homogeneous coordinates.
fn spline(rows: &[[Dd; 4]], degree: usize, knots: &[Scalar], t: Scalar) -> [Dd; 4] {
    let last = rows.len() - 1;
    let span = (degree..=last)
        .rev()
        .find(|&i| knots[i] <= t && knots[i] < knots[i + 1])
        .expect("a span");
    let mut basis = vec![dd(0.0); degree + 1];
    basis[0] = dd(1.0);
    for p in 1..=degree {
        let previous = basis.clone();
        for (k, slot) in basis.iter_mut().enumerate().take(p + 1) {
            let i = span + k - p;
            let mut value = dd(0.0);
            if k > 0 {
                let width = dd(knots[i + p]) - dd(knots[i]);
                value = value + (dd(t) - dd(knots[i])) / width * previous[k - 1];
            }
            if k < p {
                let width = dd(knots[i + p + 1]) - dd(knots[i + 1]);
                value = value + (dd(knots[i + p + 1]) - dd(t)) / width * previous[k];
            }
            *slot = value;
        }
    }
    let mut out = [dd(0.0); 4];
    for (k, b) in basis.iter().enumerate() {
        for (axis, value) in out.iter_mut().enumerate() {
            *value = *value + *b * rows[span + k - degree][axis];
        }
    }
    out
}

fn homogeneous(p: Vec3, w: Scalar) -> [Dd; 4] {
    let [x, y, z] = point(p);
    [x * dd(w), y * dd(w), z * dd(w), dd(w)]
}

fn full(knots: &[Scalar], multiplicities: &[u32]) -> Vec<Scalar> {
    knots
        .iter()
        .zip(multiplicities)
        .flat_map(|(&k, &m)| std::iter::repeat_n(k, m as usize))
        .collect()
}

fn exact_surface(surface: &Surface, u: Scalar, v: Scalar) -> P {
    let ((su, cu), (sv, cv)) = (sin_cos(dd(u)), sin_cos(dd(v)));
    match surface {
        Surface::Plane(p) => placed(&p.frame, [dd(u), dd(v), dd(0.0)]),
        Surface::Cylinder(c) => placed(&c.frame, [dd(c.radius) * cu, dd(c.radius) * su, dd(v)]),
        Surface::EllipticalCylinder(c) => placed(
            &c.frame,
            [dd(c.semi_axis_x) * cu, dd(c.semi_axis_y) * su, dd(v)],
        ),
        Surface::Cone(c) => {
            let (s, co) = sin_cos(dd(c.semi_angle));
            let r = dd(c.radius) + dd(v) * s / co;
            placed(&c.frame, [r * cu, r * su, dd(v)])
        }
        Surface::Sphere(s) => {
            let r = dd(s.radius);
            placed(&s.frame, [r * cv * cu, r * cv * su, r * sv])
        }
        Surface::Torus(t) => {
            let r = dd(t.major_radius) + dd(t.minor_radius) * cv;
            placed(&t.frame, [r * cu, r * su, dd(t.minor_radius) * sv])
        }
        Surface::BSpline(b) => {
            let (ku, kv) = (
                full(&b.u_knots, &b.u_multiplicities),
                full(&b.v_knots, &b.v_multiplicities),
            );
            let rows: Vec<[Dd; 4]> = b
                .control_points
                .iter()
                .enumerate()
                .map(|(i, row)| {
                    let row: Vec<[Dd; 4]> = row
                        .iter()
                        .enumerate()
                        .map(|(j, p)| homogeneous(*p, b.weights.as_ref().map_or(1.0, |w| w[i][j])))
                        .collect();
                    spline(&row, usize::from(b.v_degree), &kv, v)
                })
                .collect();
            let [x, y, z, w] = spline(&rows, usize::from(b.u_degree), &ku, u);
            [x / w, y / w, z / w]
        }
        _ => unreachable!(),
    }
}

fn exact_curve(curve: &Curve3, t: Scalar) -> P {
    let (s, c) = sin_cos(dd(t));
    match curve {
        Curve3::Line(l) => core::array::from_fn(|k| dd(l.origin[k]) + dd(l.direction[k]) * dd(t)),
        Curve3::Circle(e) => placed(&e.frame, [dd(e.radius) * c, dd(e.radius) * s, dd(0.0)]),
        Curve3::Ellipse(e) => placed(
            &e.frame,
            [dd(e.semi_axis_x) * c, dd(e.semi_axis_y) * s, dd(0.0)],
        ),
        Curve3::Polyline(p) => {
            let i = (t.floor() as usize).min(p.points.len() - 2);
            let along = dd(t) - dd(i as Scalar);
            let (a, b) = (point(p.points[i]), point(p.points[i + 1]));
            core::array::from_fn(|k| a[k] + (b[k] - a[k]) * along)
        }
        Curve3::BSpline(b) => {
            let rows: Vec<[Dd; 4]> = b
                .control_points
                .iter()
                .enumerate()
                .map(|(i, p)| homogeneous(*p, b.weights.as_ref().map_or(1.0, |w| w[i])))
                .collect();
            let knots = full(&b.knots, &b.multiplicities);
            let [x, y, z, w] = spline(&rows, usize::from(b.degree), &knots, t);
            [x / w, y / w, z / w]
        }
        _ => unreachable!(),
    }
}

fn apart(computed: Point3, exact: P) -> Scalar {
    let d: [Scalar; 3] = core::array::from_fn(|k| (dd(computed[k]) - exact[k]).0);
    Vec3::from_array(d).length()
}

struct Random(u64);

impl Random {
    fn unit(&mut self) -> Scalar {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as Scalar / (1_u64 << 53) as Scalar
    }
    fn within(&mut self, lo: Scalar, hi: Scalar) -> Scalar {
        lo + (hi - lo) * self.unit()
    }
    fn vector(&mut self) -> Vec3 {
        Vec3::new(self.unit(), self.unit(), self.unit()) * 2.0 - Vec3::ONE
    }
    /// At the origin, on a plot, at a site.
    fn place(&mut self) -> Vec3 {
        let far = [1.0, 300.0, 5.6e6][(self.unit() * 3.0) as usize];
        self.vector() * far
    }
    fn frame(&mut self) -> Frame3 {
        let z = self.vector().normalize();
        let x = z.any_orthonormal_vector();
        Frame3 {
            origin: self.place(),
            x,
            y: z.cross(x),
            z,
        }
    }
    fn net(&mut self, n: usize) -> Vec<Point3> {
        let (o, size) = (self.place(), self.within(0.1, 20.0));
        (0..n).map(|_| o + self.vector() * size).collect()
    }
    fn weights(&mut self, n: usize) -> Vec<Scalar> {
        let spread = [1.0, 10.0, 1e4][(self.unit() * 3.0) as usize];
        (0..n).map(|_| self.within(1.0, spread)).collect()
    }
}

/// The reference itself: against identities no `f64` evaluation meets.
#[test]
fn the_reference_holds_thirty_digits() {
    let mut random = Random(7);
    for _ in 0..200 {
        let x = random.within(-30.0, 30.0);
        let (s, c) = sin_cos(dd(x));
        let one = s * s + c * c - dd(1.0);
        assert!(one.0.abs() < 1e-29, "{x}: {one:?}");
        assert!((s.0 - x.sin()).abs() <= 2e-16 && (c.0 - x.cos()).abs() <= 2e-16);
        // The angles add up.
        let ((s1, c1), (s2, c2)) = (sin_cos(dd(x) + dd(0.75)), sin_cos(dd(0.75)));
        assert!((s1 - (s * c2 + c * s2)).0.abs() < 1e-29);
        assert!((c1 - (c * c2 - s * s2)).0.abs() < 1e-29);
    }
    let third = dd(1.0) / dd(3.0);
    assert!((third * dd(3.0) - dd(1.0)).0.abs() < 1e-31);
}

/// Every surface family: each computed point is within the stated error of the exact
/// one, and the error met comes to a share of it that says the bound is no idle one.
#[test]
fn surface_points_are_within_their_stated_error() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    for family in 0..7 {
        let mut nearest: Scalar = 0.0;
        for _ in 0..3000 {
            let frame = random.frame();
            let r = 10.0_f64.powf(random.within(-2.0, 3.0));
            let (mut u, mut v) = (random.within(-9.0, 9.0), random.within(-50.0, 50.0));
            let surface = match family {
                0 => Surface::Plane(Plane { frame }),
                1 => Surface::Cylinder(Cylinder { frame, radius: r }),
                2 => Surface::EllipticalCylinder(EllipticalCylinder {
                    frame,
                    semi_axis_x: r,
                    semi_axis_y: r * random.within(0.1, 3.0),
                }),
                3 => {
                    v = v.abs();
                    Surface::Cone(Cone {
                        frame,
                        radius: r,
                        semi_angle: random.within(0.0, 1.4),
                    })
                }
                4 => Surface::Sphere(Sphere { frame, radius: r }),
                5 => Surface::Torus(Torus {
                    frame,
                    major_radius: r,
                    minor_radius: r * random.within(0.05, 0.9),
                }),
                _ => {
                    (u, v) = (random.within(0.0, 2.0), random.within(-1.0, 1.0));
                    let weights = random.weights(5 * 3);
                    let net = random.net(5 * 3);
                    Surface::BSpline(BSplineSurface {
                        u_degree: 3,
                        v_degree: 2,
                        control_points: net.chunks(3).map(<[_]>::to_vec).collect(),
                        u_knots: vec![0.0, 0.7, 2.0],
                        u_multiplicities: vec![4, 1, 4],
                        v_knots: vec![-1.0, 1.0],
                        v_multiplicities: vec![3, 3],
                        weights: Some(weights.chunks(3).map(<[_]>::to_vec).collect()),
                        u_closed: false,
                        v_closed: false,
                        self_intersect: None,
                        knot_spec: KnotSpec::Unspecified,
                    })
                }
            };
            let computed = evaluate(&surface, u, v).unwrap();
            let error = surface_point_error(&surface, u, v).unwrap();
            let met = apart(computed, exact_surface(&surface, u, v));
            assert!(
                met <= error,
                "{surface:?} at {u} {v}: {met:e} over {error:e}"
            );
            nearest = nearest.max(met / error);
        }
        eprintln!("family {family}: {nearest:.3} of the bound met");
        assert!(nearest > 0.01, "family {family}: {nearest}");
    }
}

/// Every curve family the same.
#[test]
fn curve_points_are_within_their_stated_error() {
    let mut random = Random(0x2545_f491_4f6c_dd1d);
    for family in 0..5 {
        let mut nearest: Scalar = 0.0;
        for _ in 0..3000 {
            let frame = random.frame();
            let r = 10.0_f64.powf(random.within(-2.0, 3.0));
            let mut t = random.within(-20.0, 20.0);
            let curve = match family {
                0 => Curve3::Line(Line3 {
                    origin: random.place(),
                    direction: random.vector() * r,
                }),
                1 => Curve3::Circle(Circle3 { frame, radius: r }),
                2 => Curve3::Ellipse(Ellipse3 {
                    frame,
                    semi_axis_x: r,
                    semi_axis_y: r * random.within(0.1, 3.0),
                }),
                3 => {
                    t = random.within(0.0, 5.0);
                    Curve3::Polyline(Polyline3 {
                        points: random.net(6),
                        closed: false,
                    })
                }
                _ => {
                    t = random.within(0.0, 2.0);
                    Curve3::BSpline(BSplineCurve3 {
                        degree: 3,
                        control_points: random.net(6),
                        knots: vec![0.0, 0.3, 1.1, 2.0],
                        multiplicities: vec![4, 1, 1, 4],
                        weights: Some(random.weights(6)),
                        closed: false,
                        self_intersect: None,
                        knot_spec: KnotSpec::Unspecified,
                    })
                }
            };
            let computed = evaluate3(&curve, t).unwrap();
            let error = curve3_point_error(&curve, t).unwrap();
            let met = apart(computed, exact_curve(&curve, t));
            assert!(met <= error, "{curve:?} at {t}: {met:e} over {error:e}");
            nearest = nearest.max(met / error);
        }
        eprintln!("family {family}: {nearest:.3} of the bound met");
        assert!(nearest > 0.01, "family {family}: {nearest}");
    }
}

/// What has no bound says why, and a scale never grows for a part of a box.
#[test]
fn a_missing_bound_is_named() {
    let net = |weights: [Scalar; 2]| {
        Curve3::BSpline(BSplineCurve3 {
            degree: 1,
            control_points: vec![Point3::ZERO, Point3::new(3.0, 4.0, 0.0)],
            knots: vec![0.0, 1.0],
            multiplicities: vec![2, 2],
            weights: Some(weights.to_vec()),
            closed: false,
            self_intersect: None,
            knot_spec: KnotSpec::Unspecified,
        })
    };
    assert_eq!(curve3_point_scale(&net([1.0, 1.0]), 0.0, 1.0), Ok(10.0));
    assert_eq!(curve3_point_scale(&net([4.0, 1.0]), 0.0, 1.0), Ok(40.0));
    assert_eq!(
        curve3_point_error(&net([1.0, 1.0]), 0.5),
        Some(POINT_EPSILONS * f64::EPSILON * 10.0)
    );
    for (weights, why) in [
        ([1.0, 0.0], PointScaleError::NonPositiveWeight),
        ([1.0, Scalar::NAN], PointScaleError::NonPositiveWeight),
        ([1.0, 1e15], PointScaleError::WeightRatio),
    ] {
        assert_eq!(curve3_point_scale(&net(weights), 0.0, 1.0), Err(why));
        assert_eq!(curve3_point_error(&net(weights), 0.5), None);
    }
    let line = Curve3::Line(Line3 {
        origin: Point3::splat(1e200),
        direction: Vec3::X,
    });
    assert_eq!(
        curve3_point_scale(&line, 0.0, 1.0),
        Err(PointScaleError::NotFinite)
    );
    let mut random = Random(3);
    let ball = Surface::Sphere(Sphere {
        frame: random.frame(),
        radius: 2.0,
    });
    assert_eq!(surface_point_error(&ball, Scalar::NAN, 0.0), None);
    let (lo, hi) = (Point2::new(-1.0, -1.2), Point2::new(3.0, 1.4));
    let whole = surface_point_scale(&ball, lo, hi).unwrap();
    for _ in 0..100 {
        let mut at = || lo + (hi - lo) * Point2::new(random.unit(), random.unit());
        let (a, b) = (at(), at());
        assert!(surface_point_scale(&ball, a.min(b), a.max(b)).unwrap() <= whole);
    }
}
