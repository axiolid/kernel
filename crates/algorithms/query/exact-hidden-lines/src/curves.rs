//! Curves on tori and cones that no curve type of the kernel holds with a
//! chord bound over all of them: contours and plane sections.

use axiolid_core::{Frame3, Point3, Scalar};
use core::f64::consts::{PI, TAU};

/// Bounds of a function of the parameter and of its first two derivatives
/// over a stretch. Rounding is left to the caller's margin.
#[derive(Debug, Clone, Copy)]
struct Bounds {
    value: [Scalar; 2],
    first: [Scalar; 2],
    second: [Scalar; 2],
}

type Range = [Scalar; 2];

fn plus(a: Range, b: Range) -> Range {
    [a[0] + b[0], a[1] + b[1]]
}

fn times(a: Range, b: Range) -> Range {
    let all = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]];
    if all.iter().any(|v| v.is_nan()) {
        return [Scalar::NEG_INFINITY, Scalar::INFINITY];
    }
    [
        all.into_iter().fold(Scalar::INFINITY, Scalar::min),
        all.into_iter().fold(Scalar::NEG_INFINITY, Scalar::max),
    ]
}

fn squared(a: Range) -> Range {
    let [lo, hi] = [a[0].abs().min(a[1].abs()), a[0].abs().max(a[1].abs())];
    [
        if a[0] <= 0.0 && a[1] >= 0.0 {
            0.0
        } else {
            lo * lo
        },
        hi * hi,
    ]
}

fn largest(a: Range) -> Scalar {
    a[0].abs().max(a[1].abs())
}

/// The range of the cosine over `[a, b]`.
fn cosine(a: Scalar, b: Scalar) -> Range {
    if b - a >= TAU {
        return [-1.0, 1.0];
    }
    let (p, q) = (a.cos(), b.cos());
    let holds = |angle: Scalar| (angle - a).rem_euclid(TAU) <= b - a;
    [
        if holds(PI) { -1.0 } else { p.min(q) },
        if holds(0.0) { 1.0 } else { p.max(q) },
    ]
}

impl Bounds {
    const fn constant(v: Scalar) -> Self {
        Self {
            value: [v, v],
            first: [0.0, 0.0],
            second: [0.0, 0.0],
        }
    }

    /// Cosine and sine of the parameter over `[a, b]`.
    fn circle(a: Scalar, b: Scalar) -> (Self, Self) {
        let cos = cosine(a, b);
        let sin = cosine(a - 0.5 * PI, b - 0.5 * PI);
        let minus = |r: Range| [-r[1], -r[0]];
        (
            Self {
                value: cos,
                first: minus(sin),
                second: minus(cos),
            },
            Self {
                value: sin,
                first: cos,
                second: minus(sin),
            },
        )
    }

    fn scale(self, by: Scalar) -> Self {
        let by = [by, by];
        Self {
            value: times(self.value, by),
            first: times(self.first, by),
            second: times(self.second, by),
        }
    }

    fn plus(self, other: Self) -> Self {
        Self {
            value: plus(self.value, other.value),
            first: plus(self.first, other.first),
            second: plus(self.second, other.second),
        }
    }

    fn times(self, other: Self) -> Self {
        let both = times(self.first, other.first);
        Self {
            value: times(self.value, other.value),
            first: plus(
                times(self.first, other.value),
                times(self.value, other.first),
            ),
            second: plus(
                plus(
                    times(self.second, other.value),
                    times(self.value, other.second),
                ),
                plus(both, both),
            ),
        }
    }

    fn square(self) -> Self {
        Self {
            value: squared(self.value),
            first: times(times(self.value, self.first), [2.0, 2.0]),
            second: times(
                plus(squared(self.first), times(self.value, self.second)),
                [2.0, 2.0],
            ),
        }
    }

    /// One over a function that is positive.
    fn inverse(self) -> Self {
        let value = [1.0 / self.value[1], 1.0 / self.value[0].max(0.0)];
        let square = squared(value);
        let first = times(times(self.first, square), [-1.0, -1.0]);
        let cube = times(square, value);
        let second = plus(
            times(times(squared(self.first), cube), [2.0, 2.0]),
            times(times(self.second, square), [-1.0, -1.0]),
        );
        Self {
            value,
            first,
            second,
        }
    }

    /// The root of a function that is nowhere negative and whose second
    /// derivative is nowhere larger than `bend`, over all parameters.
    ///
    /// Such a function `f` has `f'^2 <= 2 bend f`: a parabola of that bend
    /// through a point with a larger slope would go below zero. So the root's
    /// slope is at most `sqrt(bend / 2)`, also where the root is zero.
    fn root(self, bend: Scalar) -> Self {
        let value = [self.value[0].max(0.0).sqrt(), self.value[1].max(0.0).sqrt()];
        let most = (0.5 * bend).sqrt();
        let inverse = [1.0 / value[1], 1.0 / value[0]];
        let first = times(times(self.first, inverse), [0.5, 0.5]);
        let first = first.map(|f| f.clamp(-most, most));
        let second = plus(
            times(times(self.second, inverse), [0.5, 0.5]),
            times(times(squared(first), inverse), [-1.0, -1.0]),
        );
        Self {
            value,
            first,
            second,
        }
    }
}

/// How far a curve over a stretch of length `h` strays from its chord, from
/// the bounds of its coordinates: by its bend, or where it has none by its
/// speed.
fn stray(h: Scalar, axes: [Bounds; 3]) -> Option<Scalar> {
    let size = |of: fn(&Bounds) -> Range| {
        let [x, y, z] = [&axes[0], &axes[1], &axes[2]].map(|b| largest(of(b)));
        x.hypot(y).hypot(z)
    };
    let by_bend = 0.125 * h * h * size(|b| b.second);
    let by_speed = 0.5 * h * size(|b| b.first);
    // `min` passes over a bend that is not a number.
    let bound = by_speed.min(by_bend);
    bound.is_finite().then_some(bound * (1.0 + 1e-9))
}

/// How a [`TorusCurve`] runs round the axis.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Course {
    /// All the way; the tube's angle takes the root of the sign.
    Round { sign: Scalar },
    /// All the way, where the root is `A` itself, of the sign.
    Crossing { sign: Scalar },
    /// Out to an angle, where the two roots meet, and back on the other.
    /// `half` is the sine of half that angle and `least` its cosine.
    Back { half: Scalar, least: Scalar },
    /// Between two such angles on one side.
    Beside {
        middle: Scalar,
        reach: Scalar,
        side: Scalar,
    },
}

/// A closed curve on a torus: a part of its contour in a view, or of its
/// section by a plane, exact up to rounding.
///
/// Round the axis by the angle `u` and round the tube by `v`, both curves
/// solve `A cos v + B sin v = C`, where `B` is a number and `A` and `C` are
/// linear in the cosine of `u` from some direction on. With the root `Q` of
/// `A^2 + B^2 - C^2`,
///
/// ```text
/// cos v = (A C - B Q) / (A^2 + B^2),   sin v = (B C + A Q) / (A^2 + B^2).
/// ```
///
/// Where the curve does not go all the way round the axis it turns back where
/// `Q` is zero. The parameter runs over one turn and is chosen so that `Q`
/// goes through zero smoothly there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TorusCurve {
    frame: Frame3,
    major: Scalar,
    minor: Scalar,
    /// Direction in the torus's plane `u` is counted from, as an angle.
    phase: Scalar,
    a: [Scalar; 2],
    b: Scalar,
    c: [Scalar; 2],
    /// `Q^2` as a polynomial in the cosine, constant first.
    square: [Scalar; 3],
    course: Course,
}

impl TorusCurve {
    /// The curves where `A cos v + B sin v = C`, with `A = a[0] + a[1] k`,
    /// `C = c[0] + c[1] k` and `k` the cosine of `u - phase`. `B` is `b`.
    pub(crate) fn all(
        frame: Frame3,
        (major, minor): (Scalar, Scalar),
        phase: Scalar,
        a: [Scalar; 2],
        b: Scalar,
        c: [Scalar; 2],
    ) -> Vec<Self> {
        let square = [
            a[0] * a[0] + b * b - c[0] * c[0],
            2.0 * (a[0] * a[1] - c[0] * c[1]),
            a[1] * a[1] - c[1] * c[1],
        ];
        let with = |course| Self {
            frame,
            major,
            minor,
            phase,
            a,
            b,
            c,
            square,
            course,
        };
        let size = b * b + a[0] * a[0] + a[1] * a[1] + c[0] * c[0] + c[1] * c[1];
        if c[1] == 0.0 && (b * b - c[0] * c[0]).abs() <= 1e-14 * size {
            // `Q^2` is `A^2`: two curves that cross where `A` is zero.
            return [1.0, -1.0]
                .map(|sign| with(Course::Crossing { sign }))
                .to_vec();
        }
        let mut out = Vec::new();
        for (lo, hi) in where_positive(square) {
            match (lo <= -1.0, hi >= 1.0) {
                (true, true) => {
                    out.extend([1.0, -1.0].map(|sign| with(Course::Round { sign })));
                }
                (false, true) => {
                    let half = (0.5 * (1.0 - lo)).sqrt();
                    out.push(with(Course::Back { half, least: lo }));
                }
                (true, false) => {
                    // The same about the opposite direction.
                    let turned = Self {
                        phase: phase + PI,
                        a: [a[0], -a[1]],
                        c: [c[0], -c[1]],
                        square: [square[0], -square[1], square[2]],
                        ..with(Course::Back {
                            half: (0.5 * (1.0 + hi)).sqrt(),
                            least: -hi,
                        })
                    };
                    out.push(turned);
                }
                (false, false) => {
                    let (middle, reach) = (0.5 * (lo + hi), 0.5 * (hi - lo));
                    out.extend([1.0, -1.0].map(|side| {
                        with(Course::Beside {
                            middle,
                            reach,
                            side,
                        })
                    }));
                }
            }
        }
        out
    }

    /// The torus's frame.
    #[must_use]
    pub fn frame(&self) -> Frame3 {
        self.frame
    }

    /// The torus's radii: of the circle its tube runs round, and of the tube.
    #[must_use]
    pub fn radii(&self) -> (Scalar, Scalar) {
        (self.major, self.minor)
    }

    /// Cosine and sine of the angle from the phase, and `Q`.
    fn course(&self, t: Scalar) -> [Scalar; 3] {
        let (sin, cos) = t.sin_cos();
        let [c0, c1, c2] = self.square;
        match self.course {
            Course::Round { sign } => {
                let q = c0 + cos * (c1 + cos * c2);
                [cos, sin, sign * q.max(0.0).sqrt()]
            }
            Course::Crossing { sign } => [cos, sin, sign * (self.a[0] + self.a[1] * cos)],
            Course::Back { half, least } => {
                let s = half * sin;
                let k = 1.0 - 2.0 * s * s;
                let rest = (c2 * (k + least) + c1).max(0.0).sqrt();
                let q = rest * core::f64::consts::SQRT_2 * half * cos;
                [k, 2.0 * s * (1.0 - s * s).max(0.0).sqrt(), q]
            }
            Course::Beside {
                middle,
                reach,
                side,
            } => {
                let k = middle + reach * cos;
                let q = (-c2).max(0.0).sqrt() * reach * sin;
                [k, side * (1.0 - k * k).max(0.0).sqrt(), q]
            }
        }
    }

    /// The point at a parameter; the curve closes after a whole turn.
    #[must_use]
    pub fn point(&self, t: Scalar) -> Point3 {
        let [k, s, q] = self.course(t);
        let (a, c) = (self.a[0] + self.a[1] * k, self.c[0] + self.c[1] * k);
        let h = a * a + self.b * self.b;
        let (cos, sin) = ((a * c - self.b * q) / h, (self.b * c + a * q) / h);
        let (turn_sin, turn_cos) = self.phase.sin_cos();
        let out = self.major + self.minor * cos;
        self.frame.origin
            + self.frame.x * (out * (k * turn_cos - s * turn_sin))
            + self.frame.y * (out * (k * turn_sin + s * turn_cos))
            + self.frame.z * (self.minor * sin)
    }

    /// The parameter of a point of the curve.
    pub(crate) fn parameter(&self, p: Point3) -> Scalar {
        let l = p - self.frame.origin;
        let (x, y, z) = (
            l.dot(self.frame.x),
            l.dot(self.frame.y),
            l.dot(self.frame.z),
        );
        let u = y.atan2(x) - self.phase;
        let v = z.atan2(x.hypot(y) - self.major);
        let k = u.cos();
        let q = (self.a[0] + self.a[1] * k) * v.sin() - self.b * v.cos();
        let [_, c1, c2] = self.square;
        match self.course {
            Course::Round { .. } | Course::Crossing { .. } => u,
            Course::Back { half, least } => {
                let rest = (c2 * (k + least) + c1).max(0.0).sqrt();
                // The sine of half the angle, which is within half a turn.
                let s = (0.5 * u.sin().atan2(k)).sin();
                let across = rest * core::f64::consts::SQRT_2;
                if across > 0.0 {
                    s.atan2(q / across)
                } else {
                    (s / half).clamp(-1.0, 1.0).asin()
                }
            }
            Course::Beside { middle, .. } => (q / (-c2).max(0.0).sqrt()).atan2(k - middle),
        }
    }

    /// How far the curve strays from its chord over `[a, b]`, at most.
    pub(crate) fn chord_bound(&self, from: Scalar, to: Scalar) -> Option<Scalar> {
        let (cos, sin) = Bounds::circle(from, to);
        let [c0, c1, c2] = self.square;
        let one = Bounds::constant(1.0);
        let linear = |of: [Scalar; 2], k: Bounds| Bounds::constant(of[0]).plus(k.scale(of[1]));
        let [k, s, q] = match self.course {
            Course::Round { sign } => {
                let q = cos.square().scale(c2).plus(linear([c0, c1], cos));
                [cos, sin, q.root(2.0 * c2.abs() + c1.abs()).scale(sign)]
            }
            Course::Crossing { sign } => [cos, sin, linear(self.a, cos).scale(sign)],
            Course::Back { half, least } => {
                let m = sin.scale(half);
                let k = one.plus(m.square().scale(-2.0));
                let rest = linear([c2 * least + c1, c2], k).root(4.0 * half * half * c2.abs());
                let level = one.plus(m.square().scale(-1.0)).root(2.0 * half * half);
                [
                    k,
                    m.times(level).scale(2.0),
                    rest.times(cos).scale(core::f64::consts::SQRT_2 * half),
                ]
            }
            Course::Beside {
                middle,
                reach,
                side,
            } => {
                let k = linear([middle, reach], cos);
                let s = one.plus(k.square().scale(-1.0));
                [
                    k,
                    s.root(2.0 * reach * (reach + 1.0)).scale(side),
                    sin.scale((-c2).max(0.0).sqrt() * reach),
                ]
            }
        };
        let (a, c) = (linear(self.a, k), linear(self.c, k));
        let h = a.square().plus(Bounds::constant(self.b * self.b)).inverse();
        let cos_v = a.times(c).plus(q.scale(-self.b)).times(h);
        let sin_v = c.scale(self.b).plus(a.times(q)).times(h);
        let out = Bounds::constant(self.major).plus(cos_v.scale(self.minor));
        let axes = [out.times(k), out.times(s), sin_v.scale(self.minor)];
        let bound = stray((to - from).abs(), axes)?;
        Some(bound + 4.0 * Scalar::EPSILON * (self.major + self.minor))
    }
}

/// Where in `[-1, 1]` a quadratic (constant first) is positive.
fn where_positive([c0, c1, c2]: [Scalar; 3]) -> Vec<(Scalar, Scalar)> {
    let least = 1e-14;
    let value = |k: Scalar| c0 + k * (c1 + k * c2);
    let gap = c1 * c1 - 4.0 * c0 * c2;
    let mut stops = vec![-1.0];
    if gap > 0.0 {
        let q = -0.5 * (c1 + c1.signum() * gap.sqrt());
        let mut roots = [q / c2, c0 / q];
        roots.sort_by(Scalar::total_cmp);
        // One within rounding of an end is that end.
        let inside = |r: &Scalar| r.abs() < 1.0 - least;
        stops.extend(roots.into_iter().filter(inside));
    }
    stops.push(1.0);
    let parts = stops.windows(2).map(|w| (w[0], w[1]));
    parts
        .filter(|(lo, hi)| hi - lo > least && value(0.5 * (lo + hi)) > 0.0)
        .collect()
}

/// A hyperbola or parabola on a cone, by the angle round its axis: the
/// distance from the axis is `size / (level + lean cos(t - phase))`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConeSection {
    frame: Frame3,
    /// The cone's distance from the axis at its origin, and how fast it grows.
    radius: Scalar,
    slope: Scalar,
    phase: Scalar,
    size: Scalar,
    level: Scalar,
    lean: Scalar,
}

impl ConeSection {
    pub(crate) fn new(
        frame: Frame3,
        (radius, slope): (Scalar, Scalar),
        phase: Scalar,
        [size, level, lean]: [Scalar; 3],
    ) -> Self {
        Self {
            frame,
            radius,
            slope,
            phase,
            size,
            level,
            lean,
        }
    }

    /// The point at the angle `t` round the axis.
    #[must_use]
    pub fn point(&self, t: Scalar) -> Point3 {
        let (sin, cos) = t.sin_cos();
        let out = self.size / (self.level + self.lean * (t - self.phase).cos());
        self.frame.origin
            + self.frame.x * (out * cos)
            + self.frame.y * (out * sin)
            + self.frame.z * ((out - self.radius) / self.slope)
    }

    /// The angle round the axis of a point of the curve.
    pub(crate) fn parameter(&self, p: Point3) -> Scalar {
        let l = p - self.frame.origin;
        let side = (self.radius + self.slope * l.dot(self.frame.z)).signum();
        (side * l.dot(self.frame.y)).atan2(side * l.dot(self.frame.x))
    }

    pub(crate) fn chord_bound(&self, from: Scalar, to: Scalar) -> Option<Scalar> {
        let (cos, sin) = Bounds::circle(from - self.phase, to - self.phase);
        let under = Bounds::constant(self.level).plus(cos.scale(self.lean));
        let side = if under.value[0] > 0.0 {
            1.0
        } else if under.value[1] < 0.0 {
            -1.0
        } else {
            return None;
        };
        let out = under.scale(side).inverse().scale(side * self.size);
        let axes = [out.times(cos), out.times(sin), out.scale(1.0 / self.slope)];
        let bound = stray((to - from).abs(), axes)?;
        Some(bound + 4.0 * Scalar::EPSILON * largest(out.value) * (1.0 + 1.0 / self.slope.abs()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use axiolid_core::Vec3;

    const FRAME: Frame3 = Frame3 {
        origin: Point3::new(1.0, 2.0, 3.0),
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    };

    fn holds(
        what: &str,
        at: &dyn Fn(Scalar) -> Point3,
        bound: &dyn Fn(Scalar, Scalar) -> Option<Scalar>,
        (from, to): (Scalar, Scalar),
    ) {
        let mut known = 0;
        for k in 0..160 {
            let a = from + (to - from) * k as Scalar / 160.0;
            for h in [0.3, 0.01, 0.0005, 1e-7] {
                let b = (a + h).min(to);
                let Some(bound) = bound(a, b) else {
                    continue;
                };
                known += 1;
                let (p, q) = (at(a), at(b));
                for i in 1..20 {
                    let x = at(a + (b - a) * i as Scalar / 20.0);
                    let d = q - p;
                    let f = ((x - p).dot(d) / d.length_squared().max(1e-300)).clamp(0.0, 1.0);
                    let off = (x - p - d * f).length();
                    assert!(off <= bound + 4e-15, "{what} {a} {h}: {off} > {bound}");
                }
            }
        }
        assert!(known > 400, "{what}: {known} bounds");
    }

    /// Each kind of course, by plane sections `x n.x + z n.z = h` and by the
    /// contour from an eye.
    fn curves() -> Vec<(&'static str, usize, TorusCurve)> {
        let radii = (3.0, 1.0);
        let section = |tilt: Scalar, h: Scalar| {
            let (flat, up) = tilt.sin_cos();
            TorusCurve::all(FRAME, radii, 0.4, [0.0, flat], up, [h, -3.0 * flat])
        };
        let contour = |out: Scalar, up: Scalar| {
            TorusCurve::all(FRAME, radii, 0.4, [-3.0, out], up, [1.0, 0.0])
        };
        let all = [
            ("round", 2, section(0.2, 0.1)),
            ("a bean", 1, section(0.9, 1.5)),
            ("an oval each side", 2, section(1.4, 0.05)),
            ("the figure eight", 1, section(0.5 * PI, 2.0)),
            ("the other way", 1, section(0.9, -1.5)),
            ("far above", 2, contour(1.0, 8.0)),
            ("a near eye", 2, contour(5.0, 0.4)),
            ("level with the top", 2, contour(6.0, 1.0)),
        ];
        all.into_iter()
            .flat_map(|(name, count, curves)| {
                assert_eq!(curves.len(), count, "{name}: {curves:?}");
                curves.into_iter().map(move |c| (name, count, c))
            })
            .collect()
    }

    #[test]
    fn the_curves_solve_their_equation_and_close() {
        for (name, _, c) in curves() {
            for i in 0..400 {
                let t = i as Scalar * TAU / 400.0;
                let l = c.point(t) - FRAME.origin;
                let u = l.y.atan2(l.x) - c.phase;
                let out = l.x.hypot(l.y) - 3.0;
                assert!(
                    (out.hypot(l.z) - 1.0).abs() < 1e-7,
                    "{name} {t}: off the torus"
                );
                let (a, right) = (c.a[0] + c.a[1] * u.cos(), c.c[0] + c.c[1] * u.cos());
                let off = a * out + c.b * l.z - right;
                assert!(off.abs() < 1e-7, "{name} {t}: {off}");
                let back = c.point(c.parameter(c.point(t)));
                assert!(
                    (back - c.point(t)).length() < 1e-6,
                    "{name} {t}: {}",
                    c.parameter(c.point(t))
                );
            }
            let gap = (c.point(0.0) - c.point(TAU)).length();
            assert!(gap < 1e-12, "{name}: open by {gap}");
        }
    }

    #[test]
    fn the_chord_bound_of_a_torus_curve_holds() {
        for (name, _, c) in curves() {
            holds(
                name,
                &|t| c.point(t),
                &|a, b| c.chord_bound(a, b),
                (0.0, TAU),
            );
            // It shrinks everywhere, also where the curve crosses itself.
            for i in 0..1000 {
                let a = i as Scalar * TAU / 1000.0;
                let bound = c
                    .chord_bound(a, a + 1e-9)
                    .unwrap_or_else(|| panic!("{name} {a}: no bound"));
                assert!(bound < 1e-6, "{name} {a}: {bound}");
            }
        }
    }

    #[test]
    fn the_chord_bound_of_a_cone_section_holds() {
        // The plane x = 0.5 on the cone of radius 1 - z / 2.
        let c = ConeSection::new(FRAME, (1.0, -0.5), 0.0, [0.5, 0.0, 1.0]);
        for t in [-1.4, -0.3, 0.0, 1.2] {
            let l = c.point(t) - FRAME.origin;
            assert!((l.x - 0.5).abs() < 1e-14, "{l}");
            assert!((l.x.hypot(l.y) - (1.0 - 0.5 * l.z)).abs() < 1e-13, "{l}");
            assert!((c.parameter(c.point(t)) - t).abs() < 1e-14);
        }
        holds(
            "hyperbola",
            &|t| c.point(t),
            &|a, b| c.chord_bound(a, b),
            (-1.5, 1.5),
        );
        assert_eq!(c.chord_bound(1.0, 2.0), None);
    }
}
