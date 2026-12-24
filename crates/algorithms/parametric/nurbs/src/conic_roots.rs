//! Where a plane meets a plane section of a cone or a cylinder, in closed form (#521).
//!
//! The curve is a stretch of the zero set of a plane on a ruled carrier, traced in the
//! carrier's parameters. A second plane meets it on the line of the two planes, and that
//! line meets the carrier's quadric in a quadratic. So there are at most two roots, and
//! the Rolle chain along the curve ([`crate::root_chain`]) has nothing to search for.
//! Near a cone's apex it searched for seconds, and refused: the curve turns within a
//! nanometre there and its box enclosures do not settle.
//!
//! # The equations
//!
//! With `rho = r + s v` a plane's equation on a cone is `rho (a cos u + b sin u) + c v +
//! d`, and on a cylinder (`s = 0`) `a cos u + b sin u + c v + d`. Take
//! `q = (rho cos u, rho sin u, v - v0)` on a cone, `v0 = -r / s` its apex, and `q =
//! (cos u, sin u, v)` on a cylinder. A plane is `n . q = e`, and the carrier `x^2 + y^2 =
//! k z^2 + g`, with `(k, g) = (s^2, 0)` or `(0, 1)`. Taking the apex as the origin keeps
//! what is small there small: the two roots of planes a nanometre past it are told apart.
//!
//! # What is certain
//!
//! The two equations are taken as given, as the chain takes them, give or take a few units
//! in the last place of their largest coefficient, and every number from there on is an
//! interval. No root is reported, or left out, unless:
//!
//! - the planes certainly cross, or are parallel to rounding and the second certainly
//!   passes no point of the stretch, whose height is bounded;
//! - the discriminant has a sign: a line that touches the carrier is left to the chain,
//!   which knows multiplicities;
//! - each root is certainly on the stretch or certainly off it. It satisfies the curve's
//!   equation, and in a cell of the curve the equation has one zero in the solved
//!   parameter at each value of the free one. So it is on the stretch where the free
//!   parameter is the cell's and the solved one is that zero. A root at an end of the
//!   curve to within its own rounding is reported at that end, as the chain reports it.
//!
//! Anything else gives `None`, and the caller searches as before.

use axiolid_core::{Point2, Scalar};
use axiolid_curve::{Axis, Basis, Field2, ImplicitCurve2, RuledCarrier};
use core::f64::consts::TAU;

use crate::interval::I;

/// How far a plane's coefficients on a carrier are widened, in units in the last place of
/// the largest.
const COEFFICIENT_EPSILONS: Scalar = 64.0;
/// How far from the curve, over its own scale, a root is certainly off it.
const APART: Scalar = 1e-7;
/// The largest error of a root's place, over its own scale, that still places it.
const PLACED: Scalar = 1e-3;

/// A plane `n . q = e` in the carrier's own coordinates (see the module documentation).
struct Plane {
    n: [I; 3],
    e: I,
}

impl Plane {
    /// The plane whose equation on `carrier` is `field`, if it is one.
    fn of(carrier: &RuledCarrier, field: &Field2) -> Option<Self> {
        let Field2::Series(f) = field else {
            return None;
        };
        if (f.u, f.v) != (Basis::Fourier, Basis::Power) || f.coefficients.len() != 3 {
            return None;
        }
        let [d, a, b] = [0, 1, 2].map(|i| match *f.coefficients[i].as_slice() {
            [constant] => Some([constant, 0.0]),
            [constant, linear] => Some([constant, linear]),
            _ => None,
        });
        let (d, a, b) = (d?, a?, b?);
        let size = [d, a, b]
            .iter()
            .flatten()
            .fold(0.0, |m: Scalar, x| m.max(x.abs()));
        let pad = COEFFICIENT_EPSILONS * Scalar::EPSILON * size;
        let wide = |x: Scalar| I::around(x, pad);
        let (r, s) = (carrier.x_radius, carrier.slope);
        if s == 0.0 {
            // On a cylinder a harmonic does not change with `v`.
            return (a[1].abs() <= pad && b[1].abs() <= pad).then(|| Self {
                n: [wide(a[0]), wide(b[0]), wide(d[1])],
                e: wide(-d[0]),
            });
        }
        // On a cone the two parts of a harmonic are one normal's, times `r` and `s`.
        let whole = |x: [Scalar; 2]| -> Option<I> {
            let from_slope = wide(x[1]).div(I::point(s))?;
            let expected = from_slope.scale(r);
            expected.meets(wide(x[0])).then_some(from_slope)
        };
        let apex = I::point(-r).div(I::point(s))?;
        Some(Self {
            n: [whole(a)?, whole(b)?, wide(d[1])],
            e: wide(d[0]).add(wide(d[1]).mul(apex)).scale(-1.0),
        })
    }
}

fn dot(a: [I; 3], b: [I; 3]) -> I {
    a[0].mul(b[0]).add(a[1].mul(b[1])).add(a[2].mul(b[2]))
}

fn cross(a: [I; 3], b: [I; 3]) -> [I; 3] {
    let term = |i: usize, j: usize| a[i].mul(b[j]).sub(a[j].mul(b[i]));
    [term(1, 2), term(2, 0), term(0, 1)]
}

fn square(x: I) -> I {
    let (a, b) = (x.lo * x.lo, x.hi * x.hi);
    let least = if x.excludes_zero() { a.min(b) } else { 0.0 };
    I::new(least, a.max(b))
}

/// The square root of an interval above zero.
fn root(x: I) -> I {
    I::new(x.lo.max(0.0).sqrt(), x.hi.sqrt())
}

fn magnitude(x: I) -> Scalar {
    x.lo.abs().max(x.hi.abs())
}

/// The roots of the plane `other` along `own`, a stretch of a plane section of
/// `carrier`, as parameters of `own` in order, each of multiplicity one; `None` where they
/// are not certain in closed form.
pub(crate) fn along_plane_section(
    carrier: &RuledCarrier,
    own: &ImplicitCurve2,
    other: &Field2,
) -> Option<Vec<Scalar>> {
    let s = carrier.slope;
    if carrier.x_radius != carrier.y_radius && s != 0.0 {
        return None;
    }
    if own.cells.iter().any(|cell| cell.bridge.is_some()) {
        return None;
    }
    let (first, second) = (Plane::of(carrier, &own.field)?, Plane::of(carrier, other)?);
    let (k, g) = if s == 0.0 { (0.0, 1.0) } else { (s * s, 0.0) };
    // How far from the origin a point of the stretch is at most.
    let apex = if s == 0.0 { 0.0 } else { -carrier.x_radius / s };
    let height = own
        .cells
        .iter()
        .flat_map(|cell| match cell.axis {
            Axis::U => [cell.low, cell.high],
            Axis::V => [cell.from, cell.to],
        })
        .fold(0.0, |m: Scalar, v| m.max((v - apex).abs()));
    // The line `q0 + w t` of the two planes.
    let t = cross(first.n, second.n);
    let tt = dot(t, t);
    if !tt.excludes_zero() {
        let far = g + 2.0 * height * (1.0 + k).sqrt();
        return apart(&first, &second, far)?.then(Vec::new);
    }
    let (p, q) = (cross(second.n, t), cross(t, first.n));
    let mut q0 = [I::point(0.0); 3];
    for i in 0..3 {
        q0[i] = first.e.mul(p[i]).add(second.e.mul(q[i])).div(tt)?;
    }
    // `a w^2 + 2 b w + c = 0` on the carrier.
    let form = |x: [I; 3], y: [I; 3]| {
        x[0].mul(y[0])
            .add(x[1].mul(y[1]))
            .sub(x[2].mul(y[2]).scale(k))
    };
    let (a, b) = (form(t, t), form(q0, t));
    let c = square(q0[0])
        .add(square(q0[1]))
        .sub(square(q0[2]).scale(k))
        .sub(I::point(g));
    let discriminant = square(b).sub(a.mul(c));
    if !(discriminant.is_finite() && a.is_finite() && discriminant.excludes_zero()) {
        return None;
    }
    if discriminant.hi < 0.0 {
        return Some(Vec::new());
    }
    let r = root(discriminant);
    // The larger of `-b -+ r` first: the other root is `c` over it.
    let sum = if b.mid() >= 0.0 {
        b.add(r).scale(-1.0)
    } else {
        r.sub(b)
    };
    let near = c.div(sum)?;
    let mut found = Vec::new();
    if let Some(at) = place(carrier, own, line(q0, t, near))? {
        found.push(at);
    }
    match sum.div(a) {
        Some(far) => {
            if let Some(at) = place(carrier, own, line(q0, t, far))? {
                found.push(at);
            }
        }
        // The line is parallel to a ruling, to rounding: its other root is past every
        // point of the stretch, or not known.
        None => {
            let least = (sum.lo.abs().min(sum.hi.abs()) / magnitude(a)) * root(tt).lo;
            let base = q0.iter().map(|x| magnitude(*x)).sum::<Scalar>() + g;
            let other = (least - base) / (1.0 + k).sqrt();
            if other.is_nan() || other <= 2.0 * height {
                return None;
            }
        }
    }
    found.sort_by(Scalar::total_cmp);
    Some(found)
}

/// Whether two planes parallel to rounding have no common point within `far` of the
/// origin: on the first, `n1 . q = e1`, the second's value is `l e1 - e2 + (n2 - l n1) . q`
/// for `l = n1 . n2 / |n1|^2`.
fn apart(first: &Plane, second: &Plane, far: Scalar) -> Option<bool> {
    let ratio = dot(first.n, second.n).div(dot(first.n, first.n))?;
    let tilt: Scalar = (0..3)
        .map(|i| magnitude(second.n[i].sub(ratio.mul(first.n[i]))))
        .sum();
    let gap = ratio.mul(first.e).sub(second.e);
    Some(gap.excludes_zero() && gap.lo.abs().min(gap.hi.abs()) > 2.0 * tilt * far)
}

fn line(q0: [I; 3], t: [I; 3], w: I) -> [I; 3] {
    [0, 1, 2].map(|i| q0[i].add(t[i].mul(w)))
}

/// Where the point `q` of the curve's zero set lies on the stretch `own`: its parameter,
/// or that it is off it; `None` where neither is certain.
#[allow(clippy::option_option)]
fn place(carrier: &RuledCarrier, own: &ImplicitCurve2, q: [I; 3]) -> Option<Option<Scalar>> {
    let s = carrier.slope;
    let (v, rho) = if s == 0.0 {
        (q[2], I::point(1.0))
    } else {
        let apex = I::point(-carrier.x_radius).div(I::point(s))?;
        (q[2].add(apex), q[2].scale(s))
    };
    let (cos, sin) = (q[0].div(rho)?, q[1].div(rho)?);
    if !(cos.is_finite() && sin.is_finite() && v.is_finite()) {
        return None;
    }
    let width = (cos.hi - cos.lo) + (sin.hi - sin.lo);
    if width > PLACED {
        return None;
    }
    let angle = sin.mid().atan2(cos.mid());
    // The stretch's own turns, between its ends, for each angle has one height or a whole
    // ruling. One longer than a turn could pass a root twice.
    let (start, end) = (own.point(0.0)?.x, own.point(own.end())?.x);
    let (first, last) = (start.min(end), start.max(end));
    if last - first > TAU + PLACED {
        return None;
    }
    // The chord is no longer than the widths, and an arc this short twice its chord.
    let u_error = 2.0 * width + 8.0 * Scalar::EPSILON * (1.0 + first.abs().max(last.abs()));
    let v_error = 0.5 * (v.hi - v.lo) + 4.0 * Scalar::EPSILON * v.mid().abs();
    let turn = ((first - angle) / TAU).floor();
    for turn in [turn, turn + 1.0, turn + 2.0] {
        let at = Point2::new(angle + turn * TAU, v.mid());
        for (index, cell) in own.cells.iter().enumerate() {
            let (free, solved, free_error, solved_error) = match cell.axis {
                Axis::U => (at.x, at.y, u_error, v_error),
                Axis::V => (at.y, at.x, v_error, u_error),
            };
            let (lo, hi) = (cell.from.min(cell.to), cell.from.max(cell.to));
            if free < lo - free_error || free > hi + free_error {
                continue;
            }
            let inside = free.clamp(lo, hi);
            let on = own.solve_cell(cell, inside)?;
            let gradient = own.field.jet(at).gradient;
            let (along, across) = match cell.axis {
                Axis::U => (gradient.x, gradient.y),
                Axis::V => (gradient.y, gradient.x),
            };
            // How far the zero is off for a free value off by its error, and its own
            // rounding.
            let slope = (along / across).abs();
            let scale = 1.0 + solved.abs();
            let slack = solved_error + 2.0 * slope * free_error + 64.0 * Scalar::EPSILON * scale;
            if slack.is_nan() || slack > PLACED * scale {
                return None;
            }
            let miss = (on - solved).abs();
            if miss <= 4.0 * slack {
                let span = cell.to - cell.from;
                let into = if span == 0.0 {
                    0.0
                } else {
                    (inside - cell.from) / span
                };
                return Some(Some(index as Scalar + into));
            }
            if miss <= APART * scale + 16.0 * slack {
                return None;
            }
        }
    }
    Some(None)
}

#[cfg(test)]
mod tests;
