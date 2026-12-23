//! Knot removal and degree operations (#33).
//!
//! # Which of these are exact, and which are not
//!
//! Degree ELEVATION is exact: every degree-p B-spline is also a degree-(p+1)
//! B-spline, and the elevated control net represents the same curve. Nothing
//! is approximated, so it always succeeds on valid input.
//!
//! Knot REMOVAL and degree REDUCTION are not. A knot is removable only if the
//! curve is smooth enough there to be represented without it; a degree is
//! reducible only if the curve was already representable at the lower degree.
//! Neither is generally true, so both must either meet a stated tolerance or
//! REFUSE.
//!
//! That is the whole design constraint here. An implementation that always
//! returns something has silently approximated, and the caller cannot tell a
//! clean removal from a lossy one. These return a bound on the deviation they
//! introduced so the caller can check it against their own budget. It is not
//! sampled: the result refined back onto the original's knots, which is exact,
//! has a control net to compare with the original's, and by the convex-hull
//! property of the B-spline basis the nets bound the curves everywhere.
//!
//! All of them work in homogeneous coordinates, so a rational curve is handled
//! like a polynomial one. It is refused where a weight would not stay positive.

use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::Scalar;
use axiolid_curve::{BSplineCurve, BSplineCurve2, BSplineCurve3};
use axiolid_evaluate::curve::{bspline_jet2, bspline_jet3};

use crate::homogeneous::{
    bezier_knots, check_interior_knot, check_tolerance, join, lift, lower, raise, reduce_columns,
    remove_once, HomogeneousCurve, Place,
};

/// Outcome of a lossy operation: the curve, and the error it introduced.
#[derive(Debug, Clone, PartialEq)]
pub struct BoundedResult<C> {
    /// The transformed curve.
    pub curve: C,
    /// Upper bound on the deviation from the original, in model units.
    ///
    /// Zero means the operation was exact. A caller comparing this against
    /// its own budget is the intended use; the operation does not decide
    /// whether the error is acceptable.
    pub deviation_upper_bound: Scalar,
}

/// Raise a planar curve's degree by one without changing its image.
///
/// Exact: a degree-p curve is also a degree-(p+1) curve. Rational curves
/// elevate in homogeneous coordinates, so weights are carried through rather
/// than discarded. The result is clamped, and in Bezier form.
pub fn elevate_degree2(curve: &BSplineCurve2) -> GeomResult<BSplineCurve2> {
    bspline_jet2(curve, 0.0)?;
    elevate(curve, &crate::transform::bezier_segments2(curve)?)
}

/// Raise a spatial curve's degree by one without changing its image.
pub fn elevate_degree3(curve: &BSplineCurve3) -> GeomResult<BSplineCurve3> {
    bspline_jet3(curve, 0.0)?;
    elevate(curve, &crate::transform::bezier_segments3(curve)?)
}

/// Raise each Bezier segment and join them into one clamped curve.
///
/// Each segment elevates exactly; joining them keeps Bezier form, so every
/// internal knot carries multiplicity `q` for elevated degree `q`. The curve
/// is identical to the input. The representation is deliberately not
/// knot-minimal: collapsing the redundant internal knots is a lossy step
/// (`remove_knot`), and folding it in here would hide an approximation inside
/// an operation documented as exact.
fn elevate<P: Place>(
    curve: &BSplineCurve<P>,
    segments: &[BSplineCurve<P>],
) -> GeomResult<BSplineCurve<P>> {
    let degree = curve.degree.checked_add(1).ok_or_else(|| {
        GeomError::InvalidInput("degree elevation would overflow the degree".to_owned())
    })?;
    let net = join(segments.iter().map(|s| raise(&lift(s).control_points)));
    let (knots, multiplicities) = bezier_knots(segments, degree)?;
    // A polynomial input stays polynomial rather than acquiring a vector of
    // ones, which would change the representation without changing the curve.
    lower(
        &BSplineCurve {
            degree,
            control_points: net,
            knots,
            multiplicities,
            weights: None,
            knot_spec: curve.knot_spec,
            closed: curve.closed,
            self_intersect: curve.self_intersect,
        },
        curve.weights.is_some(),
    )
}

/// Remove one interior knot from a planar curve, or refuse.
///
/// Removal is lossy in general: a knot can only be dropped if the curve is
/// already smooth enough there to be represented without it. This computes the
/// candidate, bounds how far it can have moved, and refuses when that
/// exceeds `tolerance`.
///
/// Bounding rather than trusting the recurrence is deliberate. The removal
/// equations are an inverse of knot insertion and are only valid when the knot
/// is genuinely removable; applying them to a knot that carries real shape
/// produces a curve that looks plausible and is wrong. Comparing the result
/// with the original turns that into a refusal instead.
///
/// The bound holds at every parameter, not only at sampled ones, so it can lie
/// above the largest deviation, by a few times for a knot that carries shape.
///
/// # Errors
///
/// `InvalidInput` for an invalid curve, a tolerance that is negative or not
/// finite, and a `parameter` that is not a knot strictly inside the domain;
/// `Degenerate` where the bound is above `tolerance` or a weight would not
/// stay positive.
pub fn remove_knot2(
    curve: &BSplineCurve2,
    parameter: Scalar,
    tolerance: Scalar,
) -> GeomResult<BoundedResult<BSplineCurve2>> {
    bspline_jet2(curve, parameter)?;
    remove(curve, parameter, tolerance)
}

/// Remove one interior knot from a spatial curve, or refuse; as [`remove_knot2`].
///
/// # Errors
///
/// As [`remove_knot2`].
pub fn remove_knot3(
    curve: &BSplineCurve3,
    parameter: Scalar,
    tolerance: Scalar,
) -> GeomResult<BoundedResult<BSplineCurve3>> {
    bspline_jet3(curve, parameter)?;
    remove(curve, parameter, tolerance)
}

fn remove<P: Place>(
    curve: &BSplineCurve<P>,
    parameter: Scalar,
    tolerance: Scalar,
) -> GeomResult<BoundedResult<BSplineCurve<P>>> {
    check_tolerance(tolerance)?;
    check_interior_knot(curve, parameter)?;
    let rational = curve.weights.is_some();
    let Some((columns, deviation)) = remove_once(&[lift(curve)], parameter, rational) else {
        return Err(GeomError::Degenerate(
            "knot is not removable: the points or weights without it are not a curve's".to_owned(),
        ));
    };
    if deviation > tolerance {
        return Err(GeomError::Degenerate(format!(
            "knot is not removable within tolerance: deviation {deviation:.3e} exceeds {tolerance:.3e}"
        )));
    }
    Ok(BoundedResult {
        curve: lower(&columns[0], rational)?,
        deviation_upper_bound: deviation,
    })
}

/// Lower a planar curve's degree by one, or refuse.
///
/// Lossy in general: only a curve that was already representable at the lower
/// degree reduces cleanly. An elevated curve is the clean case, and reduction
/// recovers what it started from.
///
/// Same discipline as knot removal: compute, bound, and refuse when the
/// deviation exceeds `tolerance`, rather than trusting the reduction formula
/// on a curve that genuinely needs its degree. The result is clamped, and in
/// Bezier form.
///
/// # Errors
///
/// `InvalidInput` for an invalid curve, a degree below two and a tolerance
/// that is negative or not finite; `Degenerate` where the bound is above
/// `tolerance` or a weight would not stay positive.
pub fn reduce_degree2(
    curve: &BSplineCurve2,
    tolerance: Scalar,
) -> GeomResult<BoundedResult<BSplineCurve2>> {
    bspline_jet2(curve, 0.0)?;
    reduce(
        curve,
        &crate::transform::bezier_segments2(curve)?,
        tolerance,
    )
}

/// Lower a spatial curve's degree by one, or refuse; as [`reduce_degree2`].
///
/// # Errors
///
/// As [`reduce_degree2`].
pub fn reduce_degree3(
    curve: &BSplineCurve3,
    tolerance: Scalar,
) -> GeomResult<BoundedResult<BSplineCurve3>> {
    bspline_jet3(curve, 0.0)?;
    reduce(
        curve,
        &crate::transform::bezier_segments3(curve)?,
        tolerance,
    )
}

fn reduce<P: Place>(
    curve: &BSplineCurve<P>,
    segments: &[BSplineCurve<P>],
    tolerance: Scalar,
) -> GeomResult<BoundedResult<BSplineCurve<P>>> {
    check_tolerance(tolerance)?;
    if curve.degree < 2 {
        return Err(GeomError::InvalidInput(
            "degree 1 cannot be reduced further and stay a curve".to_owned(),
        ));
    }
    let rational = curve.weights.is_some();
    let lifted: Vec<HomogeneousCurve> = segments.iter().map(lift).collect();
    let (nets, deviation) = reduce_columns(&[lifted], rational)?;
    if deviation > tolerance {
        return Err(GeomError::Degenerate(format!(
            "degree is not reducible within tolerance: deviation {deviation:.3e} exceeds {tolerance:.3e}"
        )));
    }
    let degree = curve.degree - 1;
    let (knots, multiplicities) = bezier_knots(segments, degree)?;
    let reduced = nets.into_iter().next().unwrap_or_default();
    Ok(BoundedResult {
        curve: lower(
            &BSplineCurve {
                degree,
                control_points: reduced,
                knots,
                multiplicities,
                weights: None,
                knot_spec: curve.knot_spec,
                closed: curve.closed,
                self_intersect: curve.self_intersect,
            },
            rational,
        )?,
        deviation_upper_bound: deviation,
    })
}
