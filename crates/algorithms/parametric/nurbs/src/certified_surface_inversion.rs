//! Globally certified closest-point inversion for B-spline surfaces (#7).
//!
//! # Why inversion is not projection
//!
//! `project_surface_certified` answers "how far is this point from the
//! surface". Inversion answers "which parameters name this point", and that
//! is a strictly stronger claim: it requires the answer to be UNIQUE.
//!
//! A projection certificate retains EVERY box that could hold a global
//! minimizer. On a sphere-like patch a pole point is equidistant from a whole
//! parameter circle, so many boxes survive and no single (u, v) names the
//! point. Returning one of them would be an arbitrary choice dressed up as a
//! certified answer. This module therefore refuses unless the whole surviving
//! cover lies within the parameter tolerance: ambiguity is reported, never
//! resolved by picking a representative.
//!
//! Inversion also asserts the point lies ON the surface. That is a separate
//! obligation from uniqueness, checked against the certified distance LOWER
//! bound so a miss cannot be absorbed by a loose representative evaluation.
//! A point is refused off-surface as soon as that separation is proven,
//! without refining to the parameter resolution (#320).

use axiolid_contracts::GeomResult;
use axiolid_core::{Point3, Scalar};
use axiolid_surface::BSplineSurface;

use crate::certified_projection::{
    CertifiedSurfaceProjection3, CertifiedSurfaceProjectionOptions, ParameterInterval,
    SurfaceParameterBox, SurfaceProjectionCertificate3, SurfaceProjectionUnresolvedReason,
};
use crate::certified_surface_projection::{
    search_periodic_surface_certified, search_surface_certified, SurfaceSearch,
};
use crate::periodic_surface::PeriodicBSplineSurface;

/// Why a sound inversion query did not yield unique parameters.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub enum SurfaceInversionRefusal {
    /// The point is off the surface by more than the linear tolerance.
    ///
    /// Reported with the certified LOWER bound, so this is a proof of
    /// separation rather than one representative evaluation missing.
    OffSurface {
        /// Certified lower bound on the distance to the whole surface.
        distance_lower_bound: Scalar,
    },
    /// Parameters farther apart than the parameter tolerance may attain the
    /// same minimum distance.
    ///
    /// A pole, a seam, or a self-touching patch. The retained cover is
    /// returned so callers can inspect the ambiguity instead of guessing.
    Ambiguous {
        /// Every closed box that may contain a global minimizer.
        candidates: Vec<SurfaceParameterBox>,
    },
    /// The search stayed sound but could not resolve to the requested
    /// accuracy within the configured budget.
    Unresolved {
        /// Exact reason the underlying projection stopped.
        reason: SurfaceProjectionUnresolvedReason,
    },
}

/// Unique native parameters proven to name a point on the surface.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceInversionCertificate3 {
    /// Native U parameter of the unique closest point.
    pub u: Scalar,
    /// Native V parameter of the unique closest point.
    pub v: Scalar,
    /// The box, within the parameter tolerance, proven to contain every
    /// global minimizer.
    pub enclosure: SurfaceParameterBox,
    /// Certified upper bound on how far the point is from the surface.
    ///
    /// Retained rather than discarded: an on-surface claim is only as good
    /// as the residual it was accepted with.
    pub residual_upper_bound: Scalar,
    /// Full underlying global projection certificate.
    pub projection: SurfaceProjectionCertificate3,
}

/// Globally invert a point against a clamped B-spline surface.
///
/// Returns `Ok(Ok(..))` only when the point is proven on the surface AND the
/// minimizer cover proves the parameters are unique.
///
/// A structurally sound refusal is `Ok(Err(..))`, not `Err`: an ambiguous or
/// off-surface point is a real answer about the geometry. `Err` is reserved
/// for invalid input and exhausted budgets.
pub fn invert_surface_certified(
    surface: &BSplineSurface,
    point: Point3,
    options: CertifiedSurfaceProjectionOptions,
) -> GeomResult<Result<SurfaceInversionCertificate3, SurfaceInversionRefusal>> {
    decide(
        search_surface_certified(
            surface,
            point,
            options,
            options.distance_tolerance().linear(),
        )?,
        options,
    )
}

/// Globally invert a point against one canonical period of a cyclic surface.
///
/// The seam is searched as part of the quotient domain, so a point exactly ON
/// the seam yields one enclosure rather than two rival endpoint boxes.
pub fn invert_periodic_surface_certified(
    surface: &PeriodicBSplineSurface,
    point: Point3,
    options: CertifiedSurfaceProjectionOptions,
) -> GeomResult<Result<SurfaceInversionCertificate3, SurfaceInversionRefusal>> {
    decide(
        search_periodic_surface_certified(
            surface,
            point,
            options,
            options.distance_tolerance().linear(),
        )?,
        options,
    )
}

/// Turn a certified surface search into an inversion verdict.
///
/// Order matters. The on-surface check comes BEFORE uniqueness: a plainly
/// off-surface point must be named as such, not mislabelled ambiguous
/// because the search stopped at its distance gap with a wide cover.
fn decide(
    search: SurfaceSearch,
    options: CertifiedSurfaceProjectionOptions,
) -> GeomResult<Result<SurfaceInversionCertificate3, SurfaceInversionRefusal>> {
    let outcome = match search {
        SurfaceSearch::Finished(outcome) => outcome,
        SurfaceSearch::Separated {
            distance_lower_bound,
        } => {
            return Ok(Err(SurfaceInversionRefusal::OffSurface {
                distance_lower_bound,
            }))
        }
    };
    let certificate = match outcome {
        CertifiedSurfaceProjection3::Complete(certificate) => certificate,
        // An unresolved projection has sound bounds but has NOT proven the
        // cover is final. Uniqueness cannot be concluded from it. A cover
        // wider than the tolerance when the search can go no further is what
        // a pole leaves: it is named as ambiguous, not excused as slow.
        CertifiedSurfaceProjection3::Unresolved {
            certificate,
            reason,
        } => {
            if unique_enclosure(&certificate.possible_minimizer_boxes, options).is_none() {
                return Ok(Err(SurfaceInversionRefusal::Ambiguous {
                    candidates: certificate.possible_minimizer_boxes,
                }));
            }
            return Ok(Err(SurfaceInversionRefusal::Unresolved { reason }));
        }
    };

    // On-surface FIRST. The search legitimately stops once the distance
    // gap is met, which for a far-away point leaves a wide parameter box;
    // judging uniqueness first would then mislabel a plainly off-surface
    // point as 'ambiguous' and hide the real reason.
    //
    // The verdict uses the certified LOWER bound: the representative
    // distance is one lucky evaluation and could accept a point the
    // surface provably never reaches.
    let linear = options.distance_tolerance().linear();
    if certificate.distance_lower_bound > linear {
        return Ok(Err(SurfaceInversionRefusal::OffSurface {
            distance_lower_bound: certificate.distance_lower_bound,
        }));
    }

    // Counting boxes, or the pieces they form, would be wrong: subdivision
    // splits a genuine minimizer across cells, and a pole yields a single
    // connected strip spanning the whole domain. Their extent decides.
    let Some(enclosure) = unique_enclosure(&certificate.possible_minimizer_boxes, options) else {
        return Ok(Err(SurfaceInversionRefusal::Ambiguous {
            candidates: certificate.possible_minimizer_boxes,
        }));
    };

    Ok(Ok(SurfaceInversionCertificate3 {
        u: certificate.u,
        v: certificate.v,
        enclosure,
        residual_upper_bound: certificate.distance_upper_bound,
        projection: certificate,
    }))
}

/// The region owning every global minimizer, where it is no wider than the
/// parameter tolerance can tell apart.
///
/// Returns `None` when the cover is wider than that: two separated regions
/// (rival minimizers), or one wide one (a pole, whose whole family ties).
///
/// A retained box MAY hold a minimizer; that it is retained does not prove
/// that it does, only that its lower bound could not exclude it. Boxes of
/// one search are bounded unevenly, so a few coarse ones can outlast the
/// finer ones between them, a hair from the true minimizer. A gap in the
/// cover is therefore no proof of rivals, and it takes the hull of all of
/// it to decide: every minimizer lies in there, and where the hull is
/// within the tolerance no caller could tell two of them apart. Where it is
/// not, no gap is needed to refuse.
fn unique_enclosure(
    boxes: &[SurfaceParameterBox],
    options: CertifiedSurfaceProjectionOptions,
) -> Option<SurfaceParameterBox> {
    let enclosure = boxes
        .iter()
        .copied()
        .reduce(|left, right| SurfaceParameterBox {
            u: hull(left.u, right.u),
            v: hull(left.v, right.v),
        })?;
    // Each retained cell is already within the parameter tolerance, and a
    // point can lie on at most ONE cell boundary per axis, so a genuinely
    // unique minimizer spans at most two cells per axis. A pole spans the
    // whole family and is far wider, so this bound separates the two.
    let span = 2.0 * options.parameter_tolerance();
    if width(enclosure.u) > span || width(enclosure.v) > span {
        return None;
    }
    Some(enclosure)
}

fn hull(left: ParameterInterval, right: ParameterInterval) -> ParameterInterval {
    ParameterInterval {
        start: left.start.min(right.start),
        end: left.end.max(right.end),
    }
}

fn width(interval: ParameterInterval) -> Scalar {
    (interval.end - interval.start).max(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use axiolid_core::Tolerance;

    fn at(u: (Scalar, Scalar), v: (Scalar, Scalar)) -> SurfaceParameterBox {
        let interval = |(start, end)| ParameterInterval { start, end };
        SurfaceParameterBox {
            u: interval(u),
            v: interval(v),
        }
    }

    /// A gap in the cover is no proof of rivals: coarse boxes outlast the finer ones
    /// between them. This one is a point a millimetre from the end of a patch.
    #[test]
    fn a_cover_within_the_parameter_tolerance_names_one_point() {
        let options = CertifiedSurfaceProjectionOptions::new(
            Tolerance::new(1e-9, 1e-9).expect("a tolerance"),
            1e-4,
            100_000,
            64,
        )
        .expect("options");
        let cover = [
            at((0.069992, 0.069996), (0.794441, 0.794449)),
            at((0.0699992, 0.0699997), (0.7944455, 0.7944460)),
            at((0.0700016, 0.0700036), (0.794445, 0.794449)),
        ];
        let hull = at((0.069992, 0.0700036), (0.794441, 0.794449));
        assert_eq!(unique_enclosure(&cover, options), Some(hull));
        // Wider apart than the tolerance, along either parameter, they are rivals,
        let far = at((0.0703, 0.0703001), (0.794441, 0.794449));
        assert_eq!(unique_enclosure(&[cover[0], far], options), None);
        let far = at((0.069992, 0.069996), (0.7947, 0.7947001));
        assert_eq!(unique_enclosure(&[cover[0], far], options), None);
        // and so is one connected strip as wide as that.
        let strip = at((0.0, 1.0), (0.794441, 0.794449));
        assert_eq!(unique_enclosure(&[strip], options), None);
        assert_eq!(unique_enclosure(&[], options), None);
    }
}
