//! Certified positions of elevated and banked curves over an intrinsic
//! plan (#393) or a chain plan (#438), or under an intrinsic profile (#481).
//!
//! An [`Elevated3`](axiolid_curve::Elevated3) is `(p(d), z(d))`: the plan
//! `p` read by its own arc length and a closed-form height `z`. A
//! [`Banked3`](axiolid_curve::Banked3) raises that point by the closed-form
//! pivot `e(d)`. Only `p` is an integral, so the point's error is the plan's:
//! [`ElevatedPositionTable`] reads `p` from an
//! [`IntrinsicPositionTable`] (or, over a chain plan, a
//! [`ChainPositionTable`]) and adds the height (and the pivot) in closed
//! form. The closed-form height and pivot are not charged their own
//! rounding, as for every closed-form point in the tube certificate of
//! `axiolid-mesh-compile`. A profile with an intrinsic (vertical clothoid) piece
//! has no closed-form height: it is read from a `HeightTable` (`heights`,
//! #481), whose error is added to the plan's as the other leg of a right
//! triangle, over a line or circle plan too.
//!
//! The evaluator's own point (`crate::arc_length::intrinsic_point`) is an
//! estimate with no certified error, off by 1.4 cm at 96.5 m on a fast
//! harmonic: [`chord_bound3`](super::chord_bound3) and the swept-disk
//! certificate read this table instead of trusting it.
//!
//! # Evaluated ends (#393)
//!
//! [`chord_bound3`](super::chord_bound3) bounds the distance from the arc to
//! the chord of the *evaluated* ends. For an elevated or banked curve over
//! an intrinsic plan the exact-chord bound of `crate::elevated` (`h^2 / 8
//! sup |k|` composed with the profile's) is not that: the evaluated plan
//! point is off the exact one, and the chord of two moved ends moves by
//! at most the larger of the two moves. `evaluated_chord_bound3` adds that
//! larger gap, each the evaluator's point against a table point plus the
//! table point's own error, to the exact-chord bound. Over a chain plan
//! (#438) the ends are read as a chain's chord bound reads them
//! ([`crate::chain::chain_chord_bound`]): the lower one as the piece that
//! starts there, the upper one as the piece that ends there.
//!
//! # Jets over a chain plan (#438)
//!
//! A swept tube reads the tangent and the second derivative of its centre
//! line too. Over an intrinsic plan those are closed forms of the heading,
//! exact but for rounding; over a chain plan a parametric piece's are read at
//! the evaluator's parameter. [`ElevatedPositionTable::jet3_on`] reads them
//! from the chain table instead (the plan's `p'` and `p''`, the profile's
//! `z'` and `z''` in closed form), and [`ElevatedPositionTable::jet_errors`]
//! bounds how far each is from the exact one.

use axiolid_contracts::GeomResult;
use axiolid_core::{Point3, Scalar, Vec3};
use axiolid_curve::{Curve2, Curve3, Elevated3};

use super::heights::{has_intrinsic_piece, HeightTable};
use super::interval::Iv;
use super::{
    frame_stretch2, inflate, ordered, over_measured_plan, ChainPositionTable,
    CurveDerivativeBounds, IntrinsicPositionTable, SeamSide,
};
use crate::chain::PlacedChain;

/// The certified positions of the plan of an [`ElevatedPositionTable`].
#[derive(Debug, Clone)]
enum PlanPositions {
    /// A line or a circle: closed form, as its evaluated points are.
    Closed,
    Intrinsic(IntrinsicPositionTable),
    Chain(ChainPositionTable),
}

/// Certified positions of an elevated or banked curve over an intrinsic or
/// a chain plan, in plan distance, read in any order: the plan from an
/// [`IntrinsicPositionTable`] or a [`ChainPositionTable`], the height and
/// the pivot in closed form.
#[derive(Debug, Clone)]
pub struct ElevatedPositionTable {
    plan: PlanPositions,
    /// The heights of a profile with an intrinsic piece (#481).
    heights: Option<HeightTable>,
    curve: Curve3,
    end: Scalar,
    /// The plan's whole length.
    length: Scalar,
}

impl ElevatedPositionTable {
    /// The table of `curve` over `[0, end]`, its plan points within about
    /// `error` ([`IntrinsicPositionTable::new2`],
    /// [`ChainPositionTable::new`]). `Some` only for an elevated or banked
    /// curve that needs one: its plan is an intrinsic curve or a chain a
    /// [`ChainPositionTable`] covers, or its profile has an intrinsic piece,
    /// certified below vertical over `[0, end]`, above any of these or a line
    /// or a circle; and for a banked curve whose cant and pivot laws
    /// are well formed with no held-rail piece in the cant; `None`
    /// otherwise, for an error or an end that is not finite and positive,
    /// or an end past the plan's length.
    #[must_use]
    pub fn new(curve: &Curve3, error: Scalar, end: Scalar) -> Option<Self> {
        let base: &Elevated3 = match curve {
            Curve3::Elevated(e) => e,
            Curve3::Banked(b) => {
                if !(b.cant.is_well_formed() && b.pivot.is_well_formed())
                    || b.cant.has_rail_pieces()
                {
                    return None;
                }
                &b.base
            }
            _ => return None,
        };
        if !crate::elevated::certifies_elevated(base) {
            return None;
        }
        let heights = if has_intrinsic_piece(&base.elevation) {
            if !(error.is_finite() && error > 0.0 && end.is_finite() && end > 0.0) {
                return None;
            }
            Some(HeightTable::new(&base.elevation, error, end)?)
        } else {
            None
        };
        let (plan, length) = match base.plan.as_ref() {
            Curve2::Line(_) | Curve2::Circle(_) if heights.is_some() => {
                (PlanPositions::Closed, Scalar::INFINITY)
            }
            Curve2::Intrinsic(plan) => (
                PlanPositions::Intrinsic(IntrinsicPositionTable::new2(plan, error, end)?),
                plan.length,
            ),
            Curve2::Chain(chain) => (
                PlanPositions::Chain(ChainPositionTable::new(chain, error, end)?),
                chain.length()?,
            ),
            _ => return None,
        };
        Some(Self {
            plan,
            heights,
            curve: curve.clone(),
            end,
            length,
        })
    }

    /// The point at plan distance `d` and a certified bound on its
    /// distance from the exact point: the plan table's error at `d` and the
    /// height table's, a closed-form height (and pivot) exact. `None` outside `[0, end]`
    /// or where the profile or the pivot has no value.
    #[must_use]
    pub fn point3(&self, d: Scalar) -> Option<(Point3, Scalar)> {
        self.point3_on(d, SeamSide::Outgoing)
    }

    /// [`Self::point3`] on `side` of a join of a chain plan (the side makes
    /// no difference over an intrinsic plan, or off a join).
    #[must_use]
    pub fn point3_on(&self, d: Scalar, side: SeamSide) -> Option<(Point3, Scalar)> {
        if !(d.is_finite() && (0.0..=self.end).contains(&d)) {
            return None;
        }
        let (plan, error) = match &self.plan {
            PlanPositions::Closed => (
                crate::arc_length::plan_point(&self.base()?.plan, d).ok()?,
                0.0,
            ),
            PlanPositions::Intrinsic(table) => table.point2(d)?,
            PlanPositions::Chain(table) => table.point2_on(d, side)?,
        };
        let (z, _, _) = self.vertical(d, side)?;
        let out = Point3::new(plan.x, plan.y, z);
        out.is_finite().then_some((out, self.with_height(error)))
    }

    /// The elevated curve itself, or the one under a banked curve.
    fn base(&self) -> Option<&Elevated3> {
        match &self.curve {
            Curve3::Elevated(e) => Some(e),
            Curve3::Banked(b) => Some(&b.base),
            _ => None,
        }
    }

    /// A plan point's error with its height's, the legs of a right triangle.
    fn with_height(&self, plan: Scalar) -> Scalar {
        match &self.heights {
            Some(heights) => inflate(plan.hypot(heights.errors()[0])),
            None => plan,
        }
    }

    /// The height, grade and second derivative of the profile (and the
    /// pivot) at `d`: in closed form, as the evaluator reads them, or from the
    /// height table of an intrinsic profile; on the incoming `side` of a seam
    /// of either, those of the piece that ends there.
    fn vertical(&self, d: Scalar, side: SeamSide) -> Option<(Scalar, Scalar, Scalar)> {
        let (law, pivot) = match &self.curve {
            Curve3::Elevated(e) => (&e.elevation, None),
            Curve3::Banked(b) => (&b.base.elevation, Some(b)),
            _ => return None,
        };
        let [height, grade, bend] = match &self.heights {
            Some(heights) => heights.read(d, side)?,
            None => {
                let (law, d) = match side {
                    SeamSide::Incoming => crate::elevation::leaf_before(law, d)?,
                    _ => (law, d),
                };
                [
                    crate::elevation::elevation_height(law, d).ok()?,
                    crate::elevation::elevation_grade(law, d).ok()?,
                    crate::elevation::elevation_second(law, d).ok()?,
                ]
            }
        };
        let (e, rate, extra) = match pivot {
            Some(b) if side == SeamSide::Incoming => {
                let [e, rate, extra] = crate::banked::pivot_jet(b, d, true)?;
                (e, rate, extra)
            }
            Some(b) => {
                let (e, rate) = b.pivot_at(d).ok()?;
                (e, rate, crate::banked::pivot_jet(b, d, false)?[2])
            }
            None => (0.0, 0.0, 0.0),
        };
        let out = (height + e, grade + rate, bend + extra);
        (out.0.is_finite() && out.1.is_finite() && out.2.is_finite()).then_some(out)
    }

    /// The point, the derivative and the second derivative at plan distance
    /// `d` on `side` of a join or a seam, `(c, c', c'')`: over a chain plan the plan
    /// parts (`p'`, `p''`) from the chain table and the profile's and the
    /// pivot's in closed form; over any other plan the curve's own
    /// closed-form derivatives, bit for bit; the vertical parts of an
    /// intrinsic profile from its height table. [`Self::jet_errors`] bounds
    /// their distances from the exact ones.
    #[must_use]
    pub fn jet3_on(&self, d: Scalar, side: SeamSide) -> Option<(Point3, Vec3, Vec3)> {
        let (point, _) = self.point3_on(d, side)?;
        let (first, second) = match &self.plan {
            PlanPositions::Closed | PlanPositions::Intrinsic(_) if self.heights.is_some() => {
                // The bank raises the point only, so the plan parts are the
                // plan's.
                let plan = &self.base()?.plan;
                let (_, grade, bend) = self.vertical(d, side)?;
                let tangent = crate::arc_length::plan_derivative(plan, d).ok()?;
                let curvature = crate::arc_length::plan_second_derivative(plan, d).ok()?;
                (
                    Vec3::new(tangent.x, tangent.y, grade),
                    Vec3::new(curvature.x, curvature.y, bend),
                )
            }
            PlanPositions::Closed | PlanPositions::Intrinsic(_) => (
                crate::curve::derivative3(&self.curve, d).ok()?,
                crate::curve::second_derivative3(&self.curve, d).ok()?,
            ),
            PlanPositions::Chain(table) => {
                let (_, grade, bend) = self.vertical(d, side)?;
                let (tangent, _) = table.tangent2_on(d, side)?;
                let (curvature, _) = table.curvature2_on(d, side)?;
                (
                    Vec3::new(tangent.x, tangent.y, grade),
                    Vec3::new(curvature.x, curvature.y, bend),
                )
            }
        };
        (first.is_finite() && second.is_finite()).then_some((point, first, second))
    }

    /// [`curve_derivative_bounds3`](super::curve_derivative_bounds3) of the
    /// curve over `[a, b]` within the table. Under an intrinsic profile, whose
    /// bounds rest on an inversion each time they are asked for, the table's own
    /// samples stand in for it: a little wider, and as certified.
    #[must_use]
    pub fn derivative_bounds(&self, a: Scalar, b: Scalar) -> Option<CurveDerivativeBounds> {
        let Some(heights) = &self.heights else {
            return super::curve_derivative_bounds3(&self.curve, a, b);
        };
        let profile = |lo, hi| heights.bounds(lo, hi);
        match &self.curve {
            Curve3::Elevated(e) => crate::elevated::elevated_bounds_with(e, a, b, profile),
            Curve3::Banked(b3) => crate::elevated::banked_bounds_with(b3, a, b, profile),
            _ => None,
        }
    }

    /// Certified bounds, uniform over the table, on how far a point, a
    /// derivative and a second derivative it returns are from the exact
    /// ones: `[e0, e1, e2]`. The plan's `max_error`, `max_tangent_error` and
    /// `max_curvature_error` over a chain plan; `[max_error, 0, 0]` over an
    /// intrinsic plan, whose derivatives are exact closed forms of the heading;
    /// and nothing over a line or a circle. A closed-form profile adds none, an
    /// intrinsic one its height table's errors, the last of them infinite where
    /// its curvature law has a seam.
    #[must_use]
    pub fn jet_errors(&self) -> [Scalar; 3] {
        let plan = match &self.plan {
            PlanPositions::Closed => [0.0; 3],
            PlanPositions::Intrinsic(table) => [table.max_error(), 0.0, 0.0],
            PlanPositions::Chain(table) => [
                table.max_error(),
                table.max_tangent_error(),
                table.max_curvature_error(),
            ],
        };
        match &self.heights {
            Some(heights) => {
                let height = heights.errors();
                [0, 1, 2].map(|k| inflate(plan[k].hypot(height[k])))
            }
            None => plan,
        }
    }

    /// The end of the table, in plan distance.
    pub(crate) fn end(&self) -> Scalar {
        self.end
    }

    /// The largest coordinate the points are placed about, whose rounding a
    /// closed-form part of them carries.
    pub(crate) fn origin(&self) -> Scalar {
        self.base()
            .and_then(placement)
            .map_or(Scalar::INFINITY, |(origin, _, _)| origin)
    }

    /// How far the derivative [`Self::jet3_on`] returns at `d` may lie from the
    /// exact one, the rounding of a closed-form plan heading included.
    pub(crate) fn first_error(&self, d: Scalar) -> Scalar {
        let heading = match (&self.plan, self.base().map(|base| base.plan.as_ref())) {
            (PlanPositions::Intrinsic(table), _) => table.heading_rounding(),
            (PlanPositions::Closed, Some(Curve2::Circle(circle))) => {
                4.0 * Scalar::EPSILON * (1.0 + (d / circle.radius).abs())
            }
            _ => 4.0 * Scalar::EPSILON,
        };
        inflate(self.jet_errors()[1] + heading)
    }

    /// The same of its second derivative, from the profile about `d` alone;
    /// `None` near a seam of an intrinsic profile's curvature law.
    pub(crate) fn second_error(&self, d: Scalar) -> Option<Scalar> {
        let plan = match &self.plan {
            PlanPositions::Chain(table) => table.max_curvature_error(),
            _ => 0.0,
        };
        let bend = match &self.heights {
            Some(heights) => heights.bend_error(d)?,
            None => 0.0,
        };
        Some(inflate(plan.hypot(bend)))
    }

    /// A certified bound on the error of every point the table returns.
    #[must_use]
    pub fn max_error(&self) -> Scalar {
        self.jet_errors()[0]
    }
}

/// Certified chord bound of an elevated or banked curve over plan
/// distances `[a, b]`, for the *evaluated* ends (see the module
/// documentation). `None` where the exact-chord bound is `None`, or where
/// the table, the evaluator or the pivot refuses an end.
pub(super) fn evaluated_chord_bound3(curve: &Curve3, a: Scalar, b: Scalar) -> Option<Scalar> {
    let (law, base) = exact_chord_bound3(curve, a, b)?;
    if !over_measured_plan(curve) {
        return Some(law);
    }
    let (lo, hi) = ordered(a, b);
    let (origin, stretch, length) = placement(base)?;
    let floor = 64.0 * Scalar::EPSILON * (1.0 + origin + stretch * hi);
    let table = ElevatedPositionTable::new(curve, (law / 8.0).max(floor), hi.min(length))?;
    let plan = match base.plan.as_ref() {
        Curve2::Chain(chain) => Some(PlacedChain::new(chain, hi).ok()?),
        _ => None,
    };
    ends_charged(curve, law, &table, plan.as_ref(), (lo, hi))
}

/// The largest coordinate a base curve's points are placed about, how much its
/// plan's frame stretches, and the plan's length; `None` for a plan that carries
/// no elevation.
pub(super) fn placement(base: &Elevated3) -> Option<(Scalar, Scalar, Scalar)> {
    let height = match &base.elevation {
        law if has_intrinsic_piece(law) => {
            crate::elevation::elevation_height(law, 0.0).map_or(0.0, Scalar::abs)
        }
        _ => 0.0,
    };
    let (origin, stretch, length) = match base.plan.as_ref() {
        Curve2::Line(line) => (line.origin.abs().max_element(), 1.0, Scalar::INFINITY),
        Curve2::Circle(circle) => (
            circle.frame.origin.abs().max_element() + circle.radius.abs(),
            frame_stretch2(&circle.frame),
            Scalar::INFINITY,
        ),
        Curve2::Intrinsic(plan) => (
            plan.start.origin.abs().max_element(),
            frame_stretch2(&plan.start),
            plan.length,
        ),
        Curve2::Chain(chain) => (
            chain.start.origin.abs().max_element(),
            frame_stretch2(&chain.start),
            chain.length()?,
        ),
        _ => return None,
    };
    Some((origin.max(height), stretch, length))
}

/// The chord bound of the curve as defined (its exact ends), and its base.
fn exact_chord_bound3(curve: &Curve3, a: Scalar, b: Scalar) -> Option<(Scalar, &Elevated3)> {
    match curve {
        Curve3::Elevated(e) => Some((crate::elevated::elevated_chord_bound(e, a, b)?, e)),
        Curve3::Banked(banked) => Some((
            crate::elevated::banked_chord_bound(banked, a, b)?,
            &banked.base,
        )),
        _ => None,
    }
}

/// [`evaluated_chord_bound3`] read from a table and a plan's placements
/// built once for many spans (#487): the bound charges the table's own
/// error.
pub(super) fn chord_bound3_from(
    curve: &Curve3,
    table: &ElevatedPositionTable,
    plan: Option<&PlacedChain<'_>>,
    a: Scalar,
    b: Scalar,
) -> Option<Scalar> {
    let (law, _) = exact_chord_bound3(curve, a, b)?;
    ends_charged(curve, law, table, plan, ordered(a, b))
}

/// The evaluator's point of `curve` at `d`, its chain plan read through
/// `plan`'s placements where given; the same bits either way.
pub(super) fn point3_through(
    curve: &Curve3,
    plan: Option<&PlacedChain<'_>>,
    d: Scalar,
) -> GeomResult<Point3> {
    match (curve, plan) {
        (Curve3::Elevated(e), Some(plan)) => {
            crate::arc_length::elevated_point_with(e, d, |d| plan.point(d))
        }
        (Curve3::Banked(b), Some(plan)) => {
            crate::banked::banked_point_with(b, d, |d| plan.point(d))
        }
        _ => crate::curve::evaluate3(curve, d),
    }
}

/// `law`, plus the larger distance of the evaluated ends from the exact ones.
fn ends_charged(
    curve: &Curve3,
    law: Scalar,
    table: &ElevatedPositionTable,
    plan: Option<&PlacedChain<'_>>,
    (lo, hi): (Scalar, Scalar),
) -> Option<Scalar> {
    let gap = |s: Scalar, side: SeamSide| {
        let (exact, error) = table.point3_on(s.min(table.length), side)?;
        let read = point3_through(curve, plan, s).ok()?;
        let d = [read.x - exact.x, read.y - exact.y, read.z - exact.z]
            .map(|c| Iv::point(c).sq())
            .into_iter()
            .fold(Iv::point(0.0), Iv::add)
            .sqrt();
        Some(Iv::point(d.hi).add(Iv::point(error)).hi)
    };
    let g = gap(lo, SeamSide::Outgoing)?.max(gap(hi, SeamSide::Incoming)?);
    let out = inflate(Iv::point(law).add(Iv::point(g)).hi);
    out.is_finite().then_some(out)
}
