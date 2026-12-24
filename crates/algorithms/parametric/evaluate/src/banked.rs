//! Evaluation of banked curves: point, tangent and the rolled section frame.
//!
//! A [`Banked3`] is evaluated by PLAN distance `d`, the parameter of its
//! centreline. The point is `base(d) + e(d) z`, `e` the pivot law. The
//! tangent is that point's own: its derivative in `d` is
//! `(p, g + e')`, `p` the unit plan tangent, `g` the profile grade and `e'`
//! the pivot's rate, so a pivot that moves (rotation about the low rail
//! through a transition) tilts the tangent by exactly what it adds to the
//! grade. With a constant pivot it is the centreline's tangent.
//!
//! A held-rail pivot piece (`CantForm::AboutRail`, #279) is derived from
//! the cant law: `e = e0 + s D / 2`, `s = +-1`. Over a height piece of the
//! cant its derivatives are `s D^(k) / 2`; over an angle piece, with
//! `D = b sin(psi)`,
//! `e' = s (b / 2) cos(psi) psi'`,
//! `e'' = s (b / 2) (cos(psi) psi'' - sin(psi) psi'^2)` and
//! `e''' = s (b / 2) (cos(psi) psi''' - 3 sin(psi) psi' psi'' - cos(psi) psi'^3)`,
//! so with `P_k = sup |psi^(k)|` the certified bounds are
//! `(b / 2) P_1`, `(b / 2) (P_2 + P_1^2)` and
//! `(b / 2) (P_3 + 3 P_1 P_2 + P_1^3)`. The Viennese bend's `P_k` are
//! exact over the span asked for: each derivative of its shape is taken at
//! the span's ends and at its critical points inside (`viennese_sup`);
//! over a whole piece they are `140 / 64`, `16.8 / sqrt(5)` and `52.5`
//! times `|dpsi| / L^k`. Where the pivot is derived, the cant law's seams
//! are the pivot's too (`derived_cant_seams`).
//!
//! The section is rolled about that tangent `t`. With `n` the horizontal
//! left normal and `u = t x n`, the roll `rho` gives the lateral axis
//! `l = cos(rho) n + sin(rho) u` (towards the left rail head) and the
//! section up `v = -sin(rho) n + cos(rho) u`; `rho` comes from
//! [`BankConvention`](axiolid_curve::BankConvention): `asin(D / b)` for a
//! rotation about the tangent, `asin(D / (b cos theta))` for an exact
//! vertical rise `D`. The rail heads are at `point +- (b / 2) l`. Every
//! refusal of the curve crate's [`BankError`] reaches the caller by name.
//!
//! Position is as exact as the centreline's; the frame adds closed-form
//! trigonometry only.

use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Frame3, Point2, Point3, Scalar, Vec3};
use axiolid_curve::{BankError, Banked3, CantForm, CantLaw, CantPiece, CantValue};

use crate::arc_length::{elevated_point, elevated_tangent};

fn refused(error: BankError) -> GeomError {
    GeomError::InvalidInput(format!("banked curve: {error}"))
}

fn invalid(detail: &str) -> GeomError {
    GeomError::InvalidInput(detail.to_owned())
}

/// The section of a banked curve at one station.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BankedSection {
    /// The rotation point: the centreline point raised by the pivot.
    pub point: Point3,
    /// Unit tangent of the banked curve.
    pub tangent: Vec3,
    /// Unit lateral axis, square to the tangent, towards the left rail head.
    pub lateral: Vec3,
    /// Unit section up, `tangent x lateral`.
    pub up: Vec3,
    /// Cant `D`: the left rail head above the right, as the law states it.
    pub cant: Scalar,
    /// Nominal bank angle `psi = asin(D / b)`, radians.
    pub bank_angle: Scalar,
    /// The roll about the tangent the convention gives, radians: `psi`
    /// itself for a rotation about the tangent.
    pub roll: Scalar,
    /// Elevation of the rotation point above the profile.
    pub pivot: Scalar,
    /// Grade of the banked curve, `dz/dd`: the profile's plus the pivot's
    /// rate.
    pub grade: Scalar,
    /// Rail-head distance `b`.
    pub rail_head_distance: Scalar,
}

impl BankedSection {
    /// The section as a frame, in the curve-evaluation contract's layout:
    /// `x` the tangent, `y` the section up, `z = x x y` (to the right).
    #[must_use]
    pub fn frame(&self) -> Frame3 {
        Frame3 {
            origin: self.point,
            x: self.tangent,
            y: self.up,
            z: -self.lateral,
        }
    }

    /// Left and right rail heads, `b / 2` either side of the rotation point
    /// along the lateral axis.
    #[must_use]
    pub fn rail_heads(&self) -> (Point3, Point3) {
        let half = 0.5 * self.rail_head_distance * self.lateral;
        (self.point + half, self.point - half)
    }
}

/// Unit plan tangent, horizontal, at plan distance `d`.
fn plan_direction(curve: &Banked3, d: Scalar) -> GeomResult<Vec3> {
    let tangent = elevated_tangent(&curve.base, d)?;
    let horizontal = Vec3::new(tangent.x, tangent.y, 0.0);
    let length = horizontal.length();
    if !length.is_finite() || length <= 0.0 {
        return Err(invalid("banked curve: centreline has no plan direction"));
    }
    Ok(horizontal / length)
}

/// The cant law covers `d`, or the station has no section.
fn covered(curve: &Banked3, d: Scalar) -> GeomResult<()> {
    if curve.cant.has_rail_pieces() {
        return Err(refused(BankError::RailInCant));
    }
    curve.cant.value_at(d).map(|_| ()).ok_or_else(|| {
        refused(BankError::OutsideLaw {
            law: "cant",
            distance: d,
        })
    })
}

/// Position on a banked curve at plan distance `d`: `base(d) + e(d) z`.
///
/// # Errors
///
/// The centreline's refusals, and the pivot and cant laws' by name
/// outside their span.
pub fn banked_point(curve: &Banked3, d: Scalar) -> GeomResult<Point3> {
    banked_raised(curve, d, || elevated_point(&curve.base, d))
}

/// [`banked_point`] with the plan's point read by `plan`.
pub(crate) fn banked_point_with(
    curve: &Banked3,
    d: Scalar,
    plan: impl Fn(Scalar) -> GeomResult<Point2>,
) -> GeomResult<Point3> {
    banked_raised(curve, d, || {
        crate::arc_length::elevated_point_with(&curve.base, d, plan)
    })
}

fn banked_raised(
    curve: &Banked3,
    d: Scalar,
    base: impl FnOnce() -> GeomResult<Point3>,
) -> GeomResult<Point3> {
    if !d.is_finite() {
        return Err(invalid("plan distance must be finite"));
    }
    covered(curve, d)?;
    let (pivot, _) = curve.pivot_at(d).map_err(refused)?;
    Ok(base()? + pivot * Vec3::Z)
}

/// Derivative of [`banked_point`] in plan distance: `(p, g + e')`. Not
/// unit: its length is `sqrt(1 + (g + e')^2)`.
///
/// # Errors
///
/// As [`banked_point`].
pub fn banked_derivative(curve: &Banked3, d: Scalar) -> GeomResult<Vec3> {
    if !d.is_finite() {
        return Err(invalid("plan distance must be finite"));
    }
    covered(curve, d)?;
    let (_, pivot_rate) = curve.pivot_at(d).map_err(refused)?;
    let plan = plan_direction(curve, d)?;
    // Every elevation law, including an intrinsic profile (#238).
    let grade = crate::elevation::elevation_grade(&curve.base.elevation, d)?;
    let derivative = Vec3::new(plan.x, plan.y, grade + pivot_rate);
    if !derivative.is_finite() {
        return Err(invalid("banked curve: grade is not finite"));
    }
    Ok(derivative)
}

/// Unit tangent of a banked curve at plan distance `d`.
///
/// # Errors
///
/// As [`banked_point`].
pub fn banked_tangent(curve: &Banked3, d: Scalar) -> GeomResult<Vec3> {
    Ok(banked_derivative(curve, d)?.normalize())
}

/// Second derivative of [`banked_point`] in plan distance (#252):
/// the centreline's `(p'', z'')` plus the pivot's `e''` vertically.
///
/// # Errors
///
/// As [`banked_point`].
pub fn banked_second_derivative(curve: &Banked3, d: Scalar) -> GeomResult<Vec3> {
    if !d.is_finite() {
        return Err(invalid("plan distance must be finite"));
    }
    covered(curve, d)?;
    // Every refusal of the laws by name first, then the jet.
    curve.pivot_at(d).map_err(refused)?;
    let [_, _, bend] = pivot_jet(curve, d, false).ok_or_else(|| {
        refused(BankError::OutsideLaw {
            law: "pivot",
            distance: d,
        })
    })?;
    let base = crate::elevated::elevated_second_derivative(&curve.base, d)?;
    Ok(base + bend * Vec3::Z)
}

/// The height piece of a law at `d` and the distance into it: the piece
/// starting there, or with `before` the one ending there.
fn piece_at(law: &CantLaw, d: Scalar, before: bool) -> Option<(&CantPiece, Scalar)> {
    if !d.is_finite() || d < 0.0 || !law.is_well_formed() {
        return None;
    }
    let mut start = 0.0;
    let last = law.pieces.len() - 1;
    for (index, piece) in law.pieces.iter().enumerate() {
        let end = start + piece.length;
        let inside = if before { d <= end } else { d < end };
        if inside || (index == last && d <= end) {
            return Some((piece, d - start));
        }
        start = end;
    }
    None
}

/// `(e, e', e'')` of a banked curve's pivot at `d`, in plan distance,
/// read from the piece starting there or with `before` the one ending
/// there; `None` off the law, for an angle piece, or where a held-rail
/// piece's cant has no value.
pub(crate) fn pivot_jet(curve: &Banked3, d: Scalar, before: bool) -> Option<[Scalar; 3]> {
    let (piece, s) = piece_at(&curve.pivot, d, before)?;
    if let CantForm::AboutRail { rail, elevation } = piece.form {
        let half = 0.5 * rail.pivot_sign();
        let [cant, rate, bend] = cant_jet(curve, d, before)?;
        let out = [elevation + half * cant, half * rate, half * bend];
        return out.iter().all(|v| v.is_finite()).then_some(out);
    }
    height_jet(piece, s)
}

/// `(D, D', D'')` of a banked curve's cant at `d`, in plan distance: a
/// height piece's own, an angle piece's through `D = b sin(psi)`. `None`
/// off the law, for a held-rail piece, or where `|D| > b` or
/// `|psi| > pi / 2`.
fn cant_jet(curve: &Banked3, d: Scalar, before: bool) -> Option<[Scalar; 3]> {
    let b = curve.rail_head_distance;
    if !(b.is_finite() && b > 0.0) {
        return None;
    }
    let (piece, s) = piece_at(&curve.cant, d, before)?;
    let out = if let CantForm::VienneseBend { start, change } = piece.form {
        let length = piece.length;
        let xi = s / length;
        let xi2 = xi * xi;
        let one_minus = 1.0 - xi;
        let shape = xi2 * xi2 * (35.0 + xi * (-84.0 + xi * (70.0 - 20.0 * xi)));
        let slope = 140.0 * xi2 * xi * one_minus * one_minus * one_minus;
        let bend = 420.0 * xi2 * one_minus * one_minus * (1.0 - 2.0 * xi);
        let psi = start + change * shape;
        if !psi.is_finite() || psi.abs() > core::f64::consts::FRAC_PI_2 {
            return None;
        }
        let rate = change * slope / length;
        let accel = change * bend / (length * length);
        let (sin, cos) = psi.sin_cos();
        [
            b * sin,
            b * cos * rate,
            b * (cos * accel - sin * rate * rate),
        ]
    } else {
        let jet = height_jet(piece, s)?;
        if jet[0].abs() > b {
            return None;
        }
        jet
    };
    out.iter().all(|v| v.is_finite()).then_some(out)
}

/// `(phi', error)` of a banked curve's roll at plan distance `d`, read from
/// the piece starting there, for the path's jet `(v, w)` there (`v.z` the
/// grade `G`, `w.z` its rate `G'`): `phi = asin(g)` with `g = D / b` under
/// the tangent rotation and `g = D hypot(G, 1) / b` under the vertical rise,
/// so `phi' = g' / sqrt(1 - g^2)`. The error is the rounding of that
/// evaluation, and what a grade and its rate known only to within `ev` and
/// `ew` make of it (#522). `None` off the law, for a held-rail piece, and where `|g|`
/// reaches one.
pub(crate) fn roll_rate(
    curve: &Banked3,
    d: Scalar,
    (v, w): (Vec3, Vec3),
    (ev, ew): (Scalar, Scalar),
) -> Option<(Scalar, Scalar)> {
    let b = curve.rail_head_distance;
    let [cant, rate, _] = cant_jet(curve, d, false)?;
    // The slope `g'`, and the sum of the magnitudes of its terms, which its
    // rounding (a cancellation between them) is relative to.
    let (g, slope, terms) = match curve.convention {
        axiolid_curve::BankConvention::TangentRotation => (cant / b, rate / b, rate.abs() / b),
        axiolid_curve::BankConvention::VerticalRise => {
            let scale = v.z.hypot(1.0);
            let scale_rate = v.z * w.z / scale;
            (
                cant * scale / b,
                (rate * scale + cant * scale_rate) / b,
                ((rate * scale).abs() + (cant * scale_rate).abs()) / b,
            )
        }
        _ => return None,
    };
    if g.is_nan() || g.abs() >= 1.0 {
        return None;
    }
    let c = (1.0 - g * g).sqrt();
    let rounding = 64.0 * Scalar::EPSILON * (terms / c) * (2.0 + 1.0 / (c * c));
    // The mean value theorem over the box the grade and its rate lie in: `g`
    // moves by at most `|D| / b` per unit of the grade, and `g'` by at most
    // `(|D'| + |D| |G'|) / b` of it and `|D| / b` of its rate.
    let read = match curve.convention {
        axiolid_curve::BankConvention::VerticalRise if ev > 0.0 || ew > 0.0 => {
            let (dg, turn) = (cant.abs() / b, w.z.abs() + ew);
            let ds = rate.abs() / b + dg * turn;
            let widest = g.abs() + dg * ev;
            let steepest = slope.abs() + ds * ev + dg * ew;
            let floor = 1.0 - widest * widest;
            if floor.is_nan() || floor <= 0.0 {
                return None;
            }
            let root = floor.sqrt();
            (ds * ev + dg * ew) / root + steepest * widest * dg * ev / (floor * root)
        }
        _ => 0.0,
    };
    let out = (slope / c, rounding + read);
    (out.0.is_finite() && out.1.is_finite()).then_some(out)
}

/// `(v, v', v'')` of a height piece `s` into it, in plan distance; `None`
/// for an angle or held-rail piece.
fn height_jet(piece: &CantPiece, s: Scalar) -> Option<[Scalar; 3]> {
    let length = piece.length;
    let xi = s / length;
    let (value, slope, bend) = match &piece.form {
        CantForm::Polynomial { coefficients } => {
            let horner =
                |k: usize| -> Scalar {
                    coefficients.iter().enumerate().skip(k).rev().fold(
                        0.0,
                        |accumulated, (i, c)| {
                            let falling: Scalar = (0..k).map(|j| (i - j) as Scalar).product();
                            accumulated * xi + c * falling
                        },
                    )
                };
            (horner(0), horner(1), horner(2))
        }
        CantForm::Cosine { start, change } => {
            let pi = core::f64::consts::PI;
            let (sin, cos) = (pi * xi).sin_cos();
            (
                start + change * 0.5 * (1.0 - cos),
                change * 0.5 * pi * sin,
                change * 0.5 * pi * pi * cos,
            )
        }
        CantForm::Sine { start, change } => {
            let tau = core::f64::consts::TAU;
            let (sin, cos) = (tau * xi).sin_cos();
            (
                start + change * (xi - sin / tau),
                change * (1.0 - cos),
                change * tau * sin,
            )
        }
        _ => return None,
    };
    let out = [value, slope / length, bend / (length * length)];
    out.iter().all(|v| v.is_finite()).then_some(out)
}

/// Certified `(sup |e'|, sup |e''|, sup |e'''|)` of a banked curve's pivot
/// over `[lo, hi]` inside ONE piece (#252), and for a held-rail piece
/// inside one piece of the cant law too (#279: half the cant's bounds, see
/// the [module documentation](self)); `None` across a seam, off the law,
/// or for an angle piece.
pub(crate) fn pivot_bounds(curve: &Banked3, lo: Scalar, hi: Scalar) -> Option<[Scalar; 3]> {
    let (lo, hi) = (lo.min(hi), lo.max(hi));
    let (piece, s_lo) = within_one_piece(&curve.pivot, lo, hi)?;
    if let CantForm::AboutRail { .. } = piece.form {
        return cant_bounds(curve, lo, hi).map(|bounds| bounds.map(|v| 0.5 * v));
    }
    height_bounds(piece, s_lo, s_lo + (hi - lo))
}

/// The piece of `law` holding all of `[lo, hi]`, and `lo`'s distance into
/// it.
fn within_one_piece(law: &CantLaw, lo: Scalar, hi: Scalar) -> Option<(&CantPiece, Scalar)> {
    let (piece, s_lo) = piece_at(law, lo, false)?;
    (s_lo + (hi - lo) <= piece.length * (1.0 + 1e-12)).then_some((piece, s_lo))
}

/// Certified `(sup |D'|, sup |D''|, sup |D'''|)` of a banked curve's cant
/// over `[lo, hi]` inside one of its pieces: a height piece's own, an
/// angle piece's through `D = b sin(psi)` (module documentation).
fn cant_bounds(curve: &Banked3, lo: Scalar, hi: Scalar) -> Option<[Scalar; 3]> {
    let b = curve.rail_head_distance;
    if !(b.is_finite() && b > 0.0) {
        return None;
    }
    let (piece, s_lo) = within_one_piece(&curve.cant, lo, hi)?;
    let out = if let CantForm::VienneseBend { change, .. } = piece.form {
        let length = piece.length;
        let c = change.abs();
        let span = (s_lo / length, (s_lo + (hi - lo)) / length);
        let p1 = c * viennese_sup(1, span) / length;
        let p2 = c * viennese_sup(2, span) / (length * length);
        let p3 = c * viennese_sup(3, span) / (length * length * length);
        [
            b * p1,
            b * (p2 + p1 * p1),
            b * (p3 + 3.0 * p1 * p2 + p1 * p1 * p1),
        ]
        .map(|v| v * (1.0 + crate::bound::ROUNDING))
    } else {
        height_bounds(piece, s_lo, s_lo + (hi - lo))?
    };
    out.iter().all(|v| v.is_finite()).then_some(out)
}

/// Certified `(sup |phi'|, sup |phi''|)` of a banked curve's roll over
/// `[lo, hi]` inside one piece of its cant law (#247).
///
/// The roll is `asin(g)`: `g = D / b` about the tangent, `g = D w / b`
/// with `w = sqrt(1 + G^2) = 1 / cos(theta)` for a vertical rise, `G` the
/// grade of the point path. With `G_j` the point path's certified
/// suprema (`|G| <= sup |c'|`, `|G'| <= sup |c''|`, `|G''| <= sup |c'''|`),
/// `|w'| <= |G'|` and `|w''| <= |G''| + |G'|^2`; `D`'s are the cant's
/// (`cant_bounds`), `sup |D| <= |D(lo)| + (hi - lo) sup |D'|`. Then
/// `phi' = g' / c` and `phi'' = g'' / c + g g'^2 / c^3`, `c = sqrt(1 -
/// g^2) >= sqrt(1 - sup |g|^2)`. `None` across a seam of the cant law, off
/// it, for a held-rail piece, or where `sup |g|` reaches one.
pub(crate) fn roll_bounds(curve: &Banked3, lo: Scalar, hi: Scalar) -> Option<[Scalar; 2]> {
    let (lo, hi) = (lo.min(hi), lo.max(hi));
    let b = curve.rail_head_distance;
    if !(b.is_finite() && b > 0.0) || curve.cant.has_rail_pieces() {
        return None;
    }
    let [d1, d2, _] = cant_bounds(curve, lo, hi)?;
    let d0 = curve.cant_at(lo).ok()?.abs() + (hi - lo) * d1;
    let (g0, g1, g2) = match curve.convention {
        axiolid_curve::BankConvention::TangentRotation => (d0 / b, d1 / b, d2 / b),
        axiolid_curve::BankConvention::VerticalRise => {
            let point = crate::elevated::banked_derivative_bounds(curve, lo, hi)?;
            let w = point.first.hypot(1.0);
            let w1 = point.second;
            let w2 = point.third + point.second * point.second;
            (
                d0 * w / b,
                (d1 * w + d0 * w1) / b,
                (d2 * w + 2.0 * d1 * w1 + d0 * w2) / b,
            )
        }
        _ => return None,
    };
    if g0.is_nan() || g0 >= 1.0 {
        return None;
    }
    let c = (1.0 - g0 * g0).sqrt();
    let out =
        [g1 / c, g2 / c + g0 * g1 * g1 / (c * c * c)].map(|v| v * (1.0 + crate::bound::ROUNDING));
    out.iter().all(|v| v.is_finite()).then_some(out)
}

/// `sup |f^(k)|` over `xi` in `[lo, hi]` (clamped to `[0, 1]`) of the
/// Viennese bend's shape `f = xi^4 (35 - 84 xi + 70 xi^2 - 20 xi^3)`, for
/// `k` in `1..=3`:
/// `f' = 140 w^3`, `f'' = 420 w^2 (1 - 2 xi)`, `f''' = 840 w (1 - 5 w)`
/// with `w = xi (1 - xi)`. Each is smooth, so its supremum over the span
/// is at an end or at a critical point inside: `1/2` for `f'`,
/// `1/2 +- 1 / sqrt(20)` for `f''`, `1/2` and `1/2 +- sqrt(0.15)` for
/// `f'''`. Over the whole piece that is `140 / 64`, `16.8 / sqrt(5)` and
/// `52.5`. The values are inflated by [`crate::bound::ROUNDING`] relative
/// and `1e-15` absolute for the rounding of their own evaluation.
fn viennese_sup(k: usize, (lo, hi): (Scalar, Scalar)) -> Scalar {
    let (lo, hi) = (lo.clamp(0.0, 1.0), hi.clamp(0.0, 1.0));
    let derivative = |xi: Scalar| -> Scalar {
        let w = xi * (1.0 - xi);
        match k {
            1 => 140.0 * w * w * w,
            2 => 420.0 * w * w * (1.0 - 2.0 * xi),
            _ => 840.0 * w * (1.0 - 5.0 * w),
        }
    };
    let critical: &[Scalar] = match k {
        1 => &[0.5],
        2 => &[0.5 - 0.223_606_797_749_979, 0.5 + 0.223_606_797_749_979],
        _ => &[
            0.5 - 0.387_298_334_620_741_7,
            0.5,
            0.5 + 0.387_298_334_620_741_7,
        ],
    };
    let sup = critical
        .iter()
        .copied()
        .filter(|&xi| xi > lo && xi < hi)
        .chain([lo, hi])
        .map(|xi| derivative(xi).abs())
        .fold(0.0, Scalar::max);
    sup * (1.0 + crate::bound::ROUNDING) + 1e-15
}

/// Certified `(sup |v'|, sup |v''|, sup |v'''|)` of a height piece over
/// `[s_lo, s_hi]` into it; `None` for an angle or held-rail piece.
///
/// In the piece's `xi = s / L`, the `k`-th derivative in plan distance is
/// the form's `k`-th in `xi` over `L^k`: a polynomial's by
/// `sum i!/(i-k)! |c_i| m^(i-k)` with `m` the larger `|xi|`, the
/// half-cosine's `|dD| / 2 pi^k`, the sine transition's `2 |dD|`,
/// `2 pi |dD|`, `4 pi^2 |dD|`.
fn height_bounds(piece: &CantPiece, s_lo: Scalar, s_hi: Scalar) -> Option<[Scalar; 3]> {
    let length = piece.length;
    let in_xi = match &piece.form {
        CantForm::Polynomial { coefficients } => {
            let m = (s_lo / length).abs().max((s_hi / length).abs());
            let term = |k: usize| -> Scalar {
                coefficients
                    .iter()
                    .enumerate()
                    .skip(k)
                    .map(|(i, c)| {
                        let falling: Scalar = (0..k).map(|j| (i - j) as Scalar).product();
                        falling * c.abs() * m.powi((i - k) as i32)
                    })
                    .sum()
            };
            [term(1), term(2), term(3)]
        }
        CantForm::Cosine { change, .. } => {
            let pi = core::f64::consts::PI;
            let half = 0.5 * change.abs();
            [half * pi, half * pi * pi, half * pi * pi * pi]
        }
        CantForm::Sine { change, .. } => {
            let tau = core::f64::consts::TAU;
            let c = change.abs();
            [2.0 * c, tau * c, tau * tau * c]
        }
        _ => return None,
    };
    let out = [
        in_xi[0] / length,
        in_xi[1] / (length * length),
        in_xi[2] / (length * length * length),
    ]
    .map(|v| v * (1.0 + crate::bound::ROUNDING));
    out.iter().all(|v| v.is_finite()).then_some(out)
}

/// The cant law's seams inside or bounding a held-rail piece of the
/// pivot law, ascending: where the pivot derived from the cant may lose
/// smoothness (#279). Empty when the pivot has no held-rail piece.
pub(crate) fn derived_cant_seams(curve: &Banked3) -> Vec<Scalar> {
    let mut spans = Vec::new();
    let mut start = 0.0;
    for piece in &curve.pivot.pieces {
        let end = start + piece.length;
        if matches!(piece.form, CantForm::AboutRail { .. }) {
            spans.push((start, end));
        }
        start = end;
    }
    if spans.is_empty() {
        return Vec::new();
    }
    curve
        .cant
        .seams()
        .into_iter()
        .filter(|&seam| spans.iter().any(|&(a, b)| seam >= a && seam <= b))
        .collect()
}

/// The section at plan distance `d`: rotation point, rolled frame, cant,
/// bank angle and roll.
///
/// # Errors
///
/// As [`banked_point`], and by name: a cant beyond the rail-head distance,
/// beyond the vertical span `b cos(theta)` under a vertical-rise
/// convention, an angle piece beyond a quarter turn, an angle piece in the
/// pivot law, a bad rail-head distance.
pub fn banked_section(curve: &Banked3, d: Scalar) -> GeomResult<BankedSection> {
    let point = banked_point(curve, d)?;
    let derivative = banked_derivative(curve, d)?;
    let (pivot, _) = curve.pivot_at(d).map_err(refused)?;
    let axes = rolled_axes(curve, d, derivative)?;
    Ok(BankedSection {
        point,
        tangent: axes.tangent,
        lateral: axes.lateral,
        up: axes.up,
        cant: axes.cant,
        bank_angle: axes.bank_angle,
        roll: axes.roll,
        pivot,
        grade: derivative.z,
        rail_head_distance: curve.rail_head_distance,
    })
}

/// The rolled section axes of a banked curve at plan distance `d`, from its
/// derivative `(p, G)` there.
pub(crate) struct RolledAxes {
    pub(crate) tangent: Vec3,
    pub(crate) lateral: Vec3,
    pub(crate) up: Vec3,
    pub(crate) roll: Scalar,
    pub(crate) cant: Scalar,
    pub(crate) bank_angle: Scalar,
}

/// The tangent, rolled lateral and up axes, roll, cant and bank angle at
/// `d` for the point path's `derivative` `(p, G)`: what [`banked_section`]
/// frames, factored out so a reader that knows the derivative in closed
/// form (#396) frames it the same way.
///
/// # Errors
///
/// The cant law's and the convention's refusals by name.
pub(crate) fn rolled_axes(curve: &Banked3, d: Scalar, derivative: Vec3) -> GeomResult<RolledAxes> {
    let b = curve.rail_head_distance;
    let tangent = derivative.normalize();
    // `cos(theta)` from the derivative `(p, G)`: `1 / sqrt(1 + G^2)`.
    let grade = derivative.z;
    let grade_cosine = 1.0 / grade.hypot(1.0);
    let cant = curve.cant_at(d).map_err(refused)?;
    let bank_angle = curve.bank_angle_at(d).map_err(refused)?;
    let roll = match curve.cant.value_at(d) {
        Some(CantValue::Angle(psi)) => curve.convention.roll_from_angle(psi, b, grade_cosine),
        _ => curve.convention.roll(cant, b, grade_cosine),
    }
    .map_err(refused)?;
    let plan = Vec3::new(derivative.x, derivative.y, 0.0);
    let normal = Vec3::Z.cross(plan).normalize();
    let square_up = tangent.cross(normal);
    let (sin, cos) = roll.sin_cos();
    let lateral = cos * normal + sin * square_up;
    let up = -sin * normal + cos * square_up;
    Ok(RolledAxes {
        tangent,
        lateral,
        up,
        roll,
        cant,
        bank_angle,
    })
}

#[cfg(test)]
mod tests {
    use axiolid_core::{Frame2, Point2, Vec2};
    use axiolid_curve::{BankConvention, Circle2, Curve2, Elevated3, ElevationLaw, RailSide};

    use super::*;

    fn canted(convention: BankConvention, cant: Vec<CantPiece>) -> Banked3 {
        let plan = Curve2::Circle(Circle2 {
            frame: Frame2 {
                origin: Point2::ZERO,
                x: Vec2::X,
                y: Vec2::Y,
            },
            radius: 100.0,
        });
        Banked3::new(
            Elevated3::new(
                plan,
                ElevationLaw::Polynomial {
                    coefficients: vec![0.0, 0.1, 0.002],
                },
            ),
            CantLaw::new(cant),
            // A pivot that moves tilts the tangent: the grade is not the
            // profile's alone.
            CantLaw::new(vec![CantPiece::linear(60.0, 0.0, 0.05)]),
            1.5,
            convention,
        )
    }

    /// `phi'` against a central difference of the section's roll, for a
    /// height piece and an angle piece, under both conventions.
    #[test]
    fn the_roll_rate_matches_a_difference_of_the_roll() {
        let h = 1e-5;
        for convention in [
            BankConvention::TangentRotation,
            BankConvention::VerticalRise,
        ] {
            for cant in [
                vec![CantPiece::linear(60.0, 0.0, 0.2)],
                vec![CantPiece::viennese_bend(60.0, 0.0, 0.2)],
            ] {
                let curve = canted(convention, cant);
                for d in [5.0, 20.0, 41.0] {
                    let jet = (
                        banked_derivative(&curve, d).unwrap(),
                        banked_second_derivative(&curve, d).unwrap(),
                    );
                    let (rate, error) = roll_rate(&curve, d, jet, (0.0, 0.0)).unwrap();
                    let reference = (banked_section(&curve, d + h).unwrap().roll
                        - banked_section(&curve, d - h).unwrap().roll)
                        / (2.0 * h);
                    assert!(
                        (rate - reference).abs() <= error + 1e-8,
                        "{convention:?} at {d}: {rate} against {reference}"
                    );
                    assert!(rate.abs() > 1e-4 && error < 1e-12);
                }
            }
        }
    }

    /// A grade and its rate known to within an error (#522): the rate read at the
    /// middle is within its error of the one at every corner and inner point of the
    /// box. The tangent
    /// rotation's roll does not know the grade.
    #[test]
    fn the_roll_rate_covers_a_grade_known_to_within_an_error() {
        let ramp = || vec![CantPiece::linear(20.0, 0.1, 0.9)];
        // The second is rolled far enough that the arc sine's slope matters.
        let gentle = canted(BankConvention::VerticalRise, ramp());
        let steep = canted(
            BankConvention::VerticalRise,
            vec![CantPiece::linear(20.0, 1.0, 1.36)],
        );
        for (curve, ev, ew) in [
            (&gentle, 1e-2, 0.0),
            (&gentle, 0.0, 1e-2),
            (&gentle, 3e-2, 2e-2),
            (&steep, 1e-2, 0.0),
            (&steep, 1e-2, 2e-2),
        ] {
            for grade in [-0.4, 0.0, 0.4] {
                let jet = |g: Scalar, w: Scalar| (Vec3::new(1.0, 0.0, g), Vec3::new(0.0, 0.0, w));
                let (rate, error) = roll_rate(curve, 10.0, jet(grade, 0.05), (ev, ew)).unwrap();
                let mut worst: Scalar = 0.0;
                for i in -4..=4 {
                    for j in -4..=4 {
                        let (dg, dw) = (ev * Scalar::from(i) / 4.0, ew * Scalar::from(j) / 4.0);
                        let at = jet(grade + dg, 0.05 + dw);
                        let (there, _) = roll_rate(curve, 10.0, at, (0.0, 0.0)).unwrap();
                        worst = worst.max((there - rate).abs());
                    }
                }
                assert!(worst <= error, "{grade} {ev} {ew}: {worst} over {error}");
                assert!(error <= 5e-2, "{error}");
            }
        }
        let level = canted(BankConvention::TangentRotation, ramp());
        let jet = (Vec3::X, Vec3::ZERO);
        assert_eq!(
            roll_rate(&level, 10.0, jet, (0.1, 0.1)),
            roll_rate(&level, 10.0, jet, (0.0, 0.0))
        );
    }

    #[test]
    fn a_held_rail_cant_has_no_roll_rate() {
        let mut curve = canted(
            BankConvention::TangentRotation,
            vec![CantPiece::linear(60.0, 0.0, 0.2)],
        );
        let jet = (Vec3::X, Vec3::Y);
        assert!(roll_rate(&curve, 10.0, jet, (0.0, 0.0)).is_some());
        curve.cant = CantLaw::new(vec![CantPiece::about_rail(60.0, RailSide::Right, 0.0)]);
        assert!(roll_rate(&curve, 10.0, jet, (0.0, 0.0)).is_none());
    }
}
