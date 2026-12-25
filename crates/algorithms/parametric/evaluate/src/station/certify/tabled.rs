//! Frames read along an elevated or banked curve whose exact point is read
//! from an [`ElevatedPositionTable`]: under an intrinsic (vertical clothoid)
//! profile, or over an arc-length chain (#522, ADR 0082 amendment), and along a
//! chain in the plane (#394).
//!
//! There not only the point is an integral ([`super::intrinsic`]): under an
//! intrinsic profile the height, the grade and the second derivative are read
//! at a root, and over a chain plan the tangent and the curvature stand at a
//! parameter inverted from the arc length. The table certifies each of them,
//! `[e0, e1, e2]` off the exact jet at most, and the frame law compared with
//! is again the exact one:
//!
//! - the point is the table's, its error at that distance charged;
//! - the tangent is the table's derivative made unit. One off by `e1` turns
//!   it by at most `2 e1 / |c'|`, and the lateral and up axes by that over the
//!   horizontal part the tangent keeps ([`leaning_axes`]);
//! - a banked curve's roll depends on the grade under the vertical-rise
//!   convention: with `sin(phi) = g`, `|dg| <= |g| e1`, so `phi` is off by at
//!   most `|g| e1 / sqrt(1 - (|g| (1 + e1))^2)`.
//!
//! The derivatives' suprema over a span are the table's own
//! ([`ElevatedPositionTable::derivative_bounds`]); a span across a seam of an
//! intrinsic profile's curvature law has none, since the third derivative may
//! jump there. The measure is exact: plan distance is the parameter.
//!
//! # How far a table reaches
//!
//! An intrinsic profile is a height only up to where it turns vertical, and
//! a line plan has no end, so a table over "the whole curve" may not exist.
//! One is built for what is asked: to the next of a fixed ladder of ends, a
//! finer ladder where the profile turns vertical before that, and the distance
//! itself last. The ends depend on the distance asked for alone, so a frame's
//! error does not depend on what was read before it.

use std::borrow::Cow;
use std::cell::RefCell;
use std::sync::Arc;

use axiolid_contracts::GeomResult;
use axiolid_core::{Scalar, Vec3};
use axiolid_curve::{Banked3, Curve2, Curve3, Elevated3, ElevationLaw, SeamSide};

use super::intrinsic::{leaning_axes, orthonormal};
use super::reading::{framed, AXIS_ROUNDING};
use super::POINT_ROUNDING;
use crate::bound::{self, has_intrinsic_piece, CurveDerivativeBounds, ElevatedPositionTable};
use crate::station::composite::{StationCurve, StationPiece};
use crate::station::SectionFrame;

/// Steps per doubling of the ladders a table's end is taken from.
const LADDERS: [Scalar; 2] = [4.0, 64.0];

/// The shortest table built, for a station at the start.
const SHORTEST: Scalar = 1e-3;

/// The base of `curve`, and the banked curve over it, where its frames are
/// read through a [`TabledReader`]: an elevated or banked curve over a chain,
/// or under an intrinsic profile over a line, a circle or an intrinsic curve,
/// its plan's frame orthonormal, and a cant with no held-rail piece.
fn base_of(curve: &Curve3) -> Option<(&Elevated3, Option<&Banked3>)> {
    let (base, banked) = match curve {
        Curve3::Elevated(elevated) => (elevated, None),
        Curve3::Banked(banked) => {
            let laws = banked.cant.is_well_formed()
                && banked.pivot.is_well_formed()
                && !banked.cant.has_rail_pieces();
            (laws.then_some(&banked.base)?, Some(banked))
        }
        _ => return None,
    };
    let profile = has_intrinsic_piece(&base.elevation);
    let plan = match base.plan.as_ref() {
        Curve2::Line(_) => profile,
        Curve2::Circle(circle) => profile && orthonormal(&circle.frame),
        Curve2::Intrinsic(intrinsic) => profile && orthonormal(&intrinsic.start),
        Curve2::Chain(chain) => orthonormal(&chain.start),
        _ => false,
    };
    (plan && crate::elevated::certifies_elevated(base)).then_some((base, banked))
}

/// The space curve a table is built over: the curve itself, or a chain in the
/// plane as the elevated curve of no height over it, which has its points, its
/// frames and its measure (#394).
fn lifted(curve: StationCurve<'_>) -> Option<Cow<'_, Curve3>> {
    match curve {
        StationCurve::Three(curve) => Some(Cow::Borrowed(curve)),
        StationCurve::Two(plan @ Curve2::Chain(_)) => {
            let level = ElevationLaw::constant_grade(0.0, 0.0);
            let level = Elevated3::new(plan.clone(), level);
            Some(Cow::Owned(Curve3::Elevated(level)))
        }
        StationCurve::Two(_) | StationCurve::Offset(_) => None,
    }
}

/// Whether the frames of `curve` are read through a [`TabledReader`].
pub(crate) fn reads_tabled(curve: StationCurve<'_>) -> bool {
    lifted(curve).is_some_and(|curve| base_of(&curve).is_some())
}

/// The table's jet at a distance, with the certified error of its first and
/// second derivative.
pub(crate) struct TabledJet {
    pub(crate) first: Vec3,
    pub(crate) second: Vec3,
    pub(crate) first_error: Scalar,
    pub(crate) second_error: Scalar,
}

/// A curve's frames bounded against the exact frame law through certified
/// tables of its position, height and derivatives.
pub(crate) struct TabledReader<'c> {
    curve: Cow<'c, Curve3>,
    /// Whether the profile may turn vertical before the curve ends.
    profile: bool,
    /// The curve's plan length, infinite over a line.
    span: Scalar,
    tolerance: Scalar,
    /// The tables built, by the end asked for; `None` for one refused.
    tables: RefCell<Vec<(Scalar, Option<Arc<ElevatedPositionTable>>)>>,
}

/// The first end at least `end` on the ladder of `steps` per doubling.
fn rung(end: Scalar, steps: Scalar) -> Scalar {
    let k = (end.log2() * steps).round();
    [k - 1.0, k]
        .map(|k| (k / steps).exp2())
        .into_iter()
        .find(|&at| at >= end)
        .unwrap_or_else(|| ((k + 1.0) / steps).exp2())
}

impl<'c> TabledReader<'c> {
    /// The reader of `curve`, its positions certified to `tolerance`; `None`
    /// for a curve [`reads_tabled`] does not name.
    pub(crate) fn new(curve: StationCurve<'c>, tolerance: Scalar) -> Option<Self> {
        let curve = lifted(curve)?;
        let (base, _) = base_of(&curve)?;
        let profile = has_intrinsic_piece(&base.elevation);
        let span = crate::elevated::elevated_span(base)?;
        Some(Self {
            curve,
            profile,
            span,
            tolerance,
            tables: RefCell::new(Vec::new()),
        })
    }

    /// The banked curve, if it is one.
    pub(crate) fn banked(&self) -> Option<&Banked3> {
        match self.curve.as_ref() {
            Curve3::Banked(banked) => Some(banked),
            _ => None,
        }
    }

    fn built(&self, end: Scalar) -> Option<Arc<ElevatedPositionTable>> {
        ElevatedPositionTable::new(&self.curve, self.tolerance, end).map(Arc::new)
    }

    /// The table to `end`, built when first asked for.
    fn kept(&self, end: Scalar) -> Option<Arc<ElevatedPositionTable>> {
        if let Some((_, table)) = self.tables.borrow().iter().find(|(at, _)| *at == end) {
            return table.clone();
        }
        let table = self.built(end);
        self.tables.borrow_mut().push((end, table.clone()));
        table
    }

    /// A table reaching `end` (see the [module documentation](self)); `None`
    /// where none is certified that far.
    fn table(&self, end: Scalar) -> Option<Arc<ElevatedPositionTable>> {
        if !end.is_finite() {
            return None;
        }
        if !self.profile && self.span.is_finite() {
            return self.kept(self.span);
        }
        let end = end.max(SHORTEST).min(self.span);
        LADDERS
            .iter()
            .find_map(|&steps| self.kept(rung(end, steps).min(self.span)))
            .or_else(|| self.built(end))
    }

    /// Certified suprema of the curve's derivatives in plan distance over
    /// `[lo, hi]`, its derivative at the middle and that one's error.
    pub(crate) fn derivatives(
        &self,
        lo: Scalar,
        hi: Scalar,
    ) -> Option<(CurveDerivativeBounds, Vec3, Scalar)> {
        let table = self.table(hi)?;
        let (lo, hi) = (lo.clamp(0.0, table.end()), hi.clamp(0.0, table.end()));
        let mid = 0.5 * (lo + hi);
        let bounds = table.derivative_bounds(lo, hi)?;
        let (_, middle, _) = table.jet3_on(mid, bound::SeamSide::Outgoing)?;
        Some((bounds, middle, table.first_error(mid)))
    }

    /// The curve's derivative at the plan distance `m`, and its error.
    pub(crate) fn derivative(&self, m: Scalar) -> Option<(Vec3, Scalar)> {
        let table = self.table(m)?;
        let m = m.clamp(0.0, table.end());
        let (_, first, _) = table.jet3_on(m, bound::SeamSide::Outgoing)?;
        Some((first, table.first_error(m)))
    }

    /// The curve's jet at the plan distance `m`, with its errors; `None` where
    /// the second derivative has none, near a seam of an intrinsic profile's
    /// curvature law.
    pub(crate) fn jet(&self, m: Scalar) -> Option<TabledJet> {
        let table = self.table(m)?;
        let m = m.clamp(0.0, table.end());
        let (_, first, second) = table.jet3_on(m, bound::SeamSide::Outgoing)?;
        Some(TabledJet {
            first,
            second,
            first_error: table.first_error(m),
            second_error: table.second_error(m)?,
        })
    }

    /// The charge of the read `frame` at the curve's measure `m` from `side`:
    /// how far its point and its worst axis may lie from the exact ones.
    fn compare(
        &self,
        table: &ElevatedPositionTable,
        frame: &SectionFrame,
        m: Scalar,
        side: SeamSide,
    ) -> GeomResult<Option<[Scalar; 2]>> {
        let slack = 1e-9 * table.end().max(1.0);
        if !m.is_finite() || m < -slack || m > table.end() + slack {
            return Ok(None);
        }
        let m = m.clamp(0.0, table.end());
        let on = match side {
            SeamSide::Incoming => bound::SeamSide::Incoming,
            _ => bound::SeamSide::Outgoing,
        };
        let (Some((point, error)), Some((_, first, _))) =
            (table.point3_on(m, on), table.jet3_on(m, on))
        else {
            return Ok(None);
        };
        let size = first.length();
        let e1 = table.first_error(m);
        if !(size > 2.0 * e1 && size.is_finite()) {
            return Ok(None);
        }
        let (exact, roll) = match self.banked() {
            None => (framed(point, first / size)?, None),
            Some(banked) => {
                let truncated;
                let read = if side == SeamSide::Incoming {
                    truncated = crate::station::seam::banked_ending_at(banked, m);
                    &truncated
                } else {
                    banked
                };
                let axes = crate::banked::rolled_axes(read, m, first)?;
                let sine = axes.roll.sin().abs();
                let floor = 1.0 - (sine * (1.0 + e1)).powi(2);
                if floor.is_nan() || floor <= 0.0 {
                    return Ok(None);
                }
                let frame = SectionFrame {
                    point,
                    tangent: axes.tangent,
                    lateral: axes.lateral,
                    up: axes.up,
                };
                (frame, Some((axes.roll, sine * e1 / floor.sqrt())))
            }
        };
        let scale = point.abs().max_element().max(table.origin()).max(1.0);
        let r_t = 2.0 * e1 / size + AXIS_ROUNDING;
        let Some((r_l, r_u)) = leaning_axes(exact.tangent, r_t, roll) else {
            return Ok(None);
        };
        let axis = ((frame.tangent - exact.tangent).length() + r_t)
            .max((frame.lateral - exact.lateral).length() + r_l)
            .max((frame.up - exact.up).length() + r_u)
            + AXIS_ROUNDING;
        let point = (frame.point - point).length() + error + POINT_ROUNDING * scale;
        Ok(Some([point, axis]))
    }

    /// How far the frames `piece` reads at `from` (from the outgoing side)
    /// and at `to` (the incoming) lie from the exact frames: the larger of
    /// both ends' point and axis errors; `None` where they are not known.
    ///
    /// # Errors
    ///
    /// The evaluators' refusals.
    pub(crate) fn errors(
        &self,
        piece: &StationPiece<'c>,
        from: Scalar,
        to: Scalar,
    ) -> GeomResult<Option<[Scalar; 2]>> {
        let mut out: [Scalar; 2] = [0.0; 2];
        for (u, side) in [(from, SeamSide::Outgoing), (to, SeamSide::Incoming)] {
            let (m, frame) = piece.raw_section(u, side, None)?;
            let (_, side) = piece.read_at(u, side);
            let Some(table) = self.table(m) else {
                return Ok(None);
            };
            let Some(charge) = self.compare(&table, &frame, m, side)? else {
                return Ok(None);
            };
            out = [out[0].max(charge[0]), out[1].max(charge[1])];
        }
        Ok(out.iter().all(|v| v.is_finite()).then_some(out))
    }
}

#[cfg(test)]
mod tests;
