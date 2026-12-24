//! Arc-length evaluation of intrinsic (natural-equation) curves and of the
//! planar-plus-elevation composition.
//!
//! # Why quadrature, and why that is not an approximation of the VALUE
//!
//! An intrinsic curve stores curvature as a function of arc length. Its
//! heading is the integral of that law and is exact in closed form, but its
//! POSITION is the integral of `(cos th, sin th)` and has no elementary
//! antiderivative -- for the clothoid it is the Fresnel integral. The stored
//! value stays exact; only reading a point out of it needs numerical work.
//! That is the same bargain as evaluating `sin`: the curve is not approximated,
//! its evaluation is computed to tolerance.
//!
//! Gauss-Legendre is used because the integrand is smooth. An 8-point rule
//! integrates a degree-15 polynomial exactly, and against the Fresnel closed
//! form it reproduces a 120 m clothoid to R=300 with zero error at machine
//! precision on a single panel, versus roughly 1e-3 relative for a comparable
//! trapezoid budget. Panels are subdivided by total turning so a tight spiral
//! gets more of them.
//!
//! A panel must never straddle a seam of a piecewise law: Gauss-Legendre
//! assumes a smooth integrand, and a joined curve was wrong by 3.0e-3 until
//! panels were split at seams. Any new integrator splits at
//! `CurvatureLaw::seams_within` too. Pin a change to this quadrature against
//! an independent closed form (Fresnel for the clothoid, the elementary arc
//! for constant curvature), never against another run of the quadrature
//! (ADR 0060).

use axiolid_contracts::{BackendId, GeomError, GeomResult, Operation};
use axiolid_core::{Frame2, Point2, Point3, Scalar, Vec2, Vec3};
use axiolid_curve::{CurvatureLaw, Curve2, Elevated3, Intrinsic2};

/// Nodes and weights of the 8-point Gauss-Legendre rule on `[-1, 1]`.
///
/// Exact for polynomials up to degree 15. Written out rather than computed:
/// they are constants, and a Newton solve at startup would be slower and no
/// more accurate.
const GAUSS_NODES: [Scalar; 8] = [
    -0.960_289_856_497_536_2,
    -0.796_666_477_413_626_7,
    -0.525_532_409_916_328_9,
    -0.183_434_642_495_649_8,
    0.183_434_642_495_649_8,
    0.525_532_409_916_328_9,
    0.796_666_477_413_626_7,
    0.960_289_856_497_536_2,
];

/// Weights matching [`GAUSS_NODES`].
const GAUSS_WEIGHTS: [Scalar; 8] = [
    0.101_228_536_290_376_3,
    0.222_381_034_453_374_5,
    0.313_706_645_877_887_3,
    0.362_683_783_378_361_9,
    0.362_683_783_378_361_9,
    0.313_706_645_877_887_3,
    0.222_381_034_453_374_5,
    0.101_228_536_290_376_3,
];

/// Panels per radian of total turning, above a floor of one panel.
///
/// A straight or gently curving run needs one panel; a spiral that turns
/// through a radian gets four. Bounded so a pathological law cannot ask for an
/// unbounded amount of work.
const PANELS_PER_RADIAN: Scalar = 4.0;

/// Panels per radian of a harmonic term's phase: half a period each.
///
/// The rule's error on `sin` over half a period is about `5e-15` of its
/// amplitude; over a whole one it is `6e-10`, and over many it is the
/// amplitude itself.
const PANELS_PER_PHASE: Scalar = core::f64::consts::FRAC_1_PI;

/// Upper bound on panels, so a malformed law refuses rather than hangs.
const MAX_PANELS: usize = 65_536;

fn unsupported() -> GeomError {
    GeomError::Unsupported {
        backend: BackendId::new("axiolid-evaluate"),
        operation: Operation::CurveEvaluation,
    }
}

fn invalid(detail: &str) -> GeomError {
    GeomError::InvalidInput(detail.to_owned())
}

/// How many panels to spend integrating `[0, s]`.
///
/// Budgeted from the TOTAL VARIATION of heading, not from `total_turning`.
/// The signed integral is zero over a whole number of periods of a zero-mean
/// oscillation, so budgeting from it would spend one panel on a curve that
/// swings through many radians. Measured on `k(s) = 2 sin(10 s)` over
/// `[0, pi]`: signed turning is 0, which bought one panel and left the
/// endpoint 2.1e-1 wrong; the variation bound buys 26 panels and lands it
/// to 4.9e-15.
///
/// The variation does not say how FAST the heading swings: a law of small
/// amplitude and high frequency turns through little and wiggles often. On
/// `k(s) = 0.01 sin(50 s)` over `[0, 96.5]` the variation bought four panels of
/// two hundred periods each, and the point was 1.4e-2 off. So the phase every
/// harmonic runs through on `[lo, hi]` is resolved as well (#480).
fn panel_count(curve: &Intrinsic2, lo: Scalar, hi: Scalar) -> GeomResult<usize> {
    let variation = curve
        .turning_variation_bound(hi)
        .ok_or_else(|| invalid("curvature law does not integrate over the requested span"))?;
    let phase = harmonic_phase(&curve.curvature, lo, hi);
    let wanted = (variation * PANELS_PER_RADIAN + phase * PANELS_PER_PHASE)
        .ceil()
        .max(1.0);
    if !wanted.is_finite() || wanted > MAX_PANELS as Scalar {
        return Err(invalid("curvature law needs an unbounded number of panels"));
    }
    Ok(wanted as usize)
}

/// The phase the harmonic terms of a law run through on `[lo, hi]`, summed.
pub(crate) fn harmonic_phase(law: &CurvatureLaw, lo: Scalar, hi: Scalar) -> Scalar {
    let span = hi - lo;
    let swept = |amplitude: Scalar, frequency: Scalar| {
        if amplitude == 0.0 {
            0.0
        } else {
            frequency.abs() * span
        }
    };
    match law {
        CurvatureLaw::Constant { .. } | CurvatureLaw::Polynomial { .. } => 0.0,
        CurvatureLaw::Sinusoid {
            amplitude,
            angular_frequency,
            ..
        } => swept(*amplitude, *angular_frequency),
        CurvatureLaw::Composite { harmonics, .. } => harmonics
            .iter()
            .map(|h| swept(h.amplitude, h.angular_frequency))
            .sum(),
        CurvatureLaw::Piecewise { breaks, laws } => laws
            .iter()
            .enumerate()
            .map(|(index, piece)| {
                let start = index.checked_sub(1).map_or(0.0, |before| {
                    breaks.get(before).copied().unwrap_or(Scalar::INFINITY)
                });
                let end = breaks.get(index).copied().unwrap_or(Scalar::INFINITY);
                let (from, to) = (lo.max(start), hi.min(end));
                if from < to {
                    harmonic_phase(piece, from - start, to - start)
                } else {
                    0.0
                }
            })
            .sum(),
        // A law this crate cannot resolve is refused by the panel limit.
        _ => Scalar::INFINITY,
    }
}

/// Position on an intrinsic curve at arc length `s` from its start.
///
/// The heading is exact; the position is Gauss-Legendre quadrature of the unit
/// tangent, which is where the non-elementary integral is discharged.
pub fn intrinsic_point(curve: &Intrinsic2, s: Scalar) -> GeomResult<Point2> {
    if !s.is_finite() {
        return Err(invalid("arc length must be finite"));
    }
    let mut at = Vec2::ZERO;
    if s > 0.0 {
        if curve.heading_at(s).is_none() {
            return Err(invalid(
                "curvature law does not integrate over the requested span",
            ));
        }
        travel(&curve.curvature, s, 0.0, &mut at)?;
    }
    // The integral is taken in the start frame, whose x axis is the start
    // tangent, then placed into world coordinates by that frame.
    Ok(place2(&curve.start, at))
}

/// Go `span` along a law that integrates over it, from a heading, and give the heading there.
///
/// Panels must break at curvature seams: Gauss-Legendre assumes a smooth
/// integrand across a panel, and a piecewise law is only piecewise-smooth. Each
/// piece is a law of its own from its seam on, so it gets the panels its own
/// turning asks for and the heading is carried over: the work grows with the
/// pieces, and not with their cube.
fn travel(law: &CurvatureLaw, span: Scalar, heading: Scalar, at: &mut Vec2) -> GeomResult<Scalar> {
    if let CurvatureLaw::Piecewise { breaks, laws } = law {
        if !laws.is_empty() {
            let mut heading = heading;
            let mut start = 0.0;
            for (index, piece) in laws.iter().enumerate() {
                let end = breaks.get(index).copied().unwrap_or(span).min(span);
                if end > start {
                    heading = travel(piece, end - start, heading, at)?;
                    start = end;
                }
            }
            return Ok(heading);
        }
    }
    let own = Frame2 {
        origin: Point2::ZERO,
        x: Vec2::X,
        y: Vec2::Y,
    };
    let leaf = Intrinsic2::new(own, law.clone(), span);
    let turned = |s: Scalar| {
        leaf.heading_at(s)
            .ok_or_else(|| invalid("curvature law does not integrate to the sample"))
    };
    let panels = panel_count(&leaf, 0.0, span)?;
    let step = span / panels as Scalar;
    for panel in 0..panels {
        let half = step / 2.0;
        let mid = step * panel as Scalar + half;
        for (node, weight) in GAUSS_NODES.iter().zip(GAUSS_WEIGHTS.iter()) {
            let along = heading + turned(mid + half * node)?;
            at.x += weight * half * along.cos();
            at.y += weight * half * along.sin();
        }
    }
    Ok(heading + turned(span)?)
}

/// Unit tangent of an intrinsic curve at arc length `s`.
///
/// Exact: this is the closed-form heading, no quadrature involved.
pub fn intrinsic_tangent(curve: &Intrinsic2, s: Scalar) -> GeomResult<Vec2> {
    if !s.is_finite() {
        return Err(invalid("arc length must be finite"));
    }
    let heading = curve
        .heading_at(s)
        .ok_or_else(|| invalid("curvature law does not integrate to the requested arc length"))?;
    let local = Vec2::new(heading.cos(), heading.sin());
    Ok(rotate2(&curve.start, local))
}

/// Place a local offset into world coordinates through a 2D frame.
fn place2(frame: &Frame2, local: Vec2) -> Point2 {
    Point2::new(
        frame.origin.x + frame.x.x * local.x + frame.y.x * local.y,
        frame.origin.y + frame.x.y * local.x + frame.y.y * local.y,
    )
}

/// Rotate a local direction into world coordinates through a 2D frame.
fn rotate2(frame: &Frame2, local: Vec2) -> Vec2 {
    Vec2::new(
        frame.x.x * local.x + frame.y.x * local.y,
        frame.x.y * local.x + frame.y.y * local.y,
    )
}

/// Position on the plan at plan distance `d`.
///
/// Only families whose parameter IS arc length can carry an elevation law,
/// because the law is written against distance along the plan. A line, an
/// intrinsic curve and an arc-length chain qualify; a B-spline's parameter is not arc length, so
/// pairing one would silently mean something else and is refused.
pub(crate) fn plan_point(plan: &Curve2, d: Scalar) -> GeomResult<Point2> {
    match plan {
        Curve2::Line(line) => {
            let direction = unit2(line.direction)?;
            Ok(Point2::new(
                line.origin.x + direction.x * d,
                line.origin.y + direction.y * d,
            ))
        }
        Curve2::Circle(circle) => {
            // Arc length d subtends d / r, so the angle is exact.
            if circle.radius <= 0.0 || !circle.radius.is_finite() {
                return Err(invalid("circle radius must be positive and finite"));
            }
            let angle = d / circle.radius;
            Ok(place2(
                &circle.frame,
                Vec2::new(circle.radius * angle.cos(), circle.radius * angle.sin()),
            ))
        }
        Curve2::Intrinsic(intrinsic) => intrinsic_point(intrinsic, d),
        Curve2::Chain(chain) => crate::chain::chain_point(chain, d),
        _ => Err(unsupported()),
    }
}

/// Unit tangent of the plan at plan distance `d`.
fn plan_tangent(plan: &Curve2, d: Scalar) -> GeomResult<Vec2> {
    match plan {
        Curve2::Line(line) => unit2(line.direction),
        Curve2::Circle(circle) => {
            if circle.radius <= 0.0 || !circle.radius.is_finite() {
                return Err(invalid("circle radius must be positive and finite"));
            }
            let angle = d / circle.radius;
            Ok(rotate2(&circle.frame, Vec2::new(-angle.sin(), angle.cos())))
        }
        Curve2::Intrinsic(intrinsic) => intrinsic_tangent(intrinsic, d),
        Curve2::Chain(chain) => unit2(crate::chain::chain_tangent(chain, d)?),
        _ => Err(unsupported()),
    }
}

/// Derivative of [`plan_point`] in plan distance: the plan tangent as
/// placed, unit on an orthonormal frame (#252).
pub(crate) fn plan_derivative(plan: &Curve2, d: Scalar) -> GeomResult<Vec2> {
    match plan {
        Curve2::Chain(chain) => crate::chain::chain_tangent(chain, d),
        other => plan_tangent(other, d),
    }
}

/// Second derivative of [`plan_point`] in plan distance: the plan's
/// curvature vector `k n` as placed (#252).
pub(crate) fn plan_second_derivative(plan: &Curve2, d: Scalar) -> GeomResult<Vec2> {
    if !d.is_finite() {
        return Err(invalid("plan distance must be finite"));
    }
    match plan {
        Curve2::Line(line) => {
            unit2(line.direction)?;
            Ok(Vec2::ZERO)
        }
        Curve2::Circle(circle) => {
            if circle.radius <= 0.0 || !circle.radius.is_finite() {
                return Err(invalid("circle radius must be positive and finite"));
            }
            let angle = d / circle.radius;
            Ok(rotate2(
                &circle.frame,
                Vec2::new(-angle.cos(), -angle.sin()) / circle.radius,
            ))
        }
        Curve2::Intrinsic(intrinsic) => {
            let heading = intrinsic
                .heading_at(d)
                .ok_or_else(|| invalid("curvature law does not integrate to that distance"))?;
            let kappa = crate::frenet::law_value(&intrinsic.curvature, d)
                .ok_or_else(|| invalid("curvature law is not defined at that distance"))?;
            Ok(rotate2(
                &intrinsic.start,
                Vec2::new(-heading.sin(), heading.cos()) * kappa,
            ))
        }
        Curve2::Chain(chain) => crate::chain::chain_second_derivative(chain, d),
        _ => Err(unsupported()),
    }
}

fn unit2(v: Vec2) -> GeomResult<Vec2> {
    let length = (v.x * v.x + v.y * v.y).sqrt();
    if !length.is_finite() || length == 0.0 {
        return Err(invalid("direction must be finite and non-zero"));
    }
    Ok(Vec2::new(v.x / length, v.y / length))
}

/// Position on an elevated curve at plan distance `d`.
///
/// The plan supplies `x`/`y`, the elevation law supplies `z`. Both halves are
/// read at the SAME plan distance, which is the convention `ElevationLaw`
/// documents.
pub fn elevated_point(curve: &Elevated3, d: Scalar) -> GeomResult<Point3> {
    elevated_point_with(curve, d, |d| plan_point(&curve.plan, d))
}

/// [`elevated_point`] with the plan's point read by `plan`.
pub(crate) fn elevated_point_with(
    curve: &Elevated3,
    d: Scalar,
    plan: impl Fn(Scalar) -> GeomResult<Point2>,
) -> GeomResult<Point3> {
    if !d.is_finite() {
        return Err(invalid("plan distance must be finite"));
    }
    let planar = plan(d)?;
    // Every law, including the intrinsic profile with no closed form (#238).
    let height = crate::elevation::elevation_height(&curve.elevation, d)?;
    Ok(Point3::new(planar.x, planar.y, height))
}

/// Unit tangent of an elevated curve at plan distance `d`.
///
/// The plan tangent is horizontal and the grade lifts it, so the 3D tangent is
/// `(t.x, t.y, g)` normalised -- the `sqrt(1 + g^2)` factor by which 3D arc
/// length runs ahead of plan distance.
pub fn elevated_tangent(curve: &Elevated3, d: Scalar) -> GeomResult<Vec3> {
    if !d.is_finite() {
        return Err(invalid("plan distance must be finite"));
    }
    let planar = plan_tangent(&curve.plan, d)?;
    let grade = crate::elevation::elevation_grade(&curve.elevation, d)?;
    let scale = (1.0 + grade * grade).sqrt();
    if !scale.is_finite() || scale == 0.0 {
        return Err(invalid("grade does not give a finite tangent"));
    }
    Ok(Vec3::new(planar.x / scale, planar.y / scale, grade / scale))
}
