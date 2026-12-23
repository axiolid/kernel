//! Many points and chord bounds of one curve (#487).
//!
//! A curve read by an integral carries what lies before the point read: a
//! chain places each piece at the end of the one before it, and the bound of
//! a chord between evaluated ends needs the exact curve's position, which a
//! table integrates from the start. [`chord_bound2`] and
//! [`chord_bound3`] build that table on every call, so flattening a
//! long alignment paid for its whole length at each of its spans. A reader
//! builds the table and the placements once, over the interval it will be
//! asked about, and each read costs its own piece.
//!
//! The points are the evaluator's, bit for bit. The bounds are certified the
//! same way and charge the shared table's own error, which is fixed by the
//! tolerance the reader is made for rather than by each span's bound: they
//! are not the bits `chord_bound2` gives. A span the shared table does not
//! answer is asked of the one-off function, so a reader refuses nothing that
//! function certifies.

use axiolid_contracts::GeomResult;
use axiolid_core::{Interval, Point2, Point3, Scalar};
use axiolid_curve::{Curve2, Curve3};

use super::{
    breaks_inside, chain_positions, chord_bound2, chord_bound3, continuity_breaks2,
    continuity_breaks3, elevated_positions, frame_stretch2, intrinsic, over_measured_plan,
    ChainPositionTable, ElevatedPositionTable, IntrinsicPositionTable,
};
use crate::chain::PlacedChain;
use crate::curve::{evaluate2, evaluate3};

/// The part of the tolerance the shared table's points may be off by. The
/// table's rule is of fourth order, so a finer one costs little.
const TABLE_SHARE: Scalar = 1.0 / 256.0;

/// The table error for `tolerance`, no finer than the placement's rounding.
fn table_error(plan: &Curve2, end: Scalar, tolerance: Scalar) -> Option<Scalar> {
    let frame = match plan {
        Curve2::Intrinsic(plan) => &plan.start,
        Curve2::Chain(chain) => &chain.start,
        _ => return None,
    };
    let origin = frame.origin.abs().max_element();
    Some(shared_error(origin, frame_stretch2(frame), end, tolerance))
}

/// [`table_error`] of a curve placed about `origin` by a frame of `stretch`.
fn shared_error(origin: Scalar, stretch: Scalar, end: Scalar, tolerance: Scalar) -> Scalar {
    let floor = 64.0 * Scalar::EPSILON * (1.0 + origin + stretch * end);
    (tolerance * TABLE_SHARE).max(floor)
}

/// The upper end of `domain`, within the plan's own length.
fn table_end(plan: &Curve2, domain: Interval) -> Option<Scalar> {
    let length = match plan {
        Curve2::Intrinsic(plan) => plan.length,
        Curve2::Chain(chain) => chain.length()?,
        _ => return None,
    };
    Some(domain.start.max(domain.end).min(length))
}

/// The placements of a chain plan up to `end`; `None` for another plan, or
/// one that does not evaluate there (each read then says why).
fn placed(plan: &Curve2, end: Option<Scalar>) -> Option<PlacedChain<'_>> {
    match plan {
        Curve2::Chain(chain) => PlacedChain::new(chain, end?).ok(),
        _ => None,
    }
}

#[derive(Debug, Clone)]
enum Table2 {
    Intrinsic(IntrinsicPositionTable),
    Chain(ChainPositionTable),
}

/// Points and certified chord bounds of a 2D curve over one interval; see
/// the module documentation.
#[derive(Debug, Clone)]
pub struct ChordReader2<'a> {
    curve: &'a Curve2,
    breaks: Vec<Scalar>,
    placed: Option<PlacedChain<'a>>,
    table: Option<Table2>,
}

impl<'a> ChordReader2<'a> {
    /// A reader of `curve` over `domain`, for chords to be held to about
    /// `tolerance`. It never refuses: what the curve does not have, the reads
    /// say.
    #[must_use]
    pub fn new(curve: &'a Curve2, domain: Interval, tolerance: Scalar) -> Self {
        let end = table_end(curve, domain);
        let table = end.and_then(|end| {
            let error = table_error(curve, end, tolerance)?;
            match curve {
                Curve2::Intrinsic(plan) => {
                    IntrinsicPositionTable::new2(plan, error, end).map(Table2::Intrinsic)
                }
                Curve2::Chain(chain) => {
                    ChainPositionTable::new(chain, error, end).map(Table2::Chain)
                }
                _ => None,
            }
        });
        Self {
            curve,
            breaks: continuity_breaks2(curve, 1),
            placed: placed(curve, end),
            table,
        }
    }

    /// The point at `t`, as [`evaluate2`] gives it.
    ///
    /// # Errors
    ///
    /// Those of [`evaluate2`].
    pub fn point(&self, t: Scalar) -> GeomResult<Point2> {
        match &self.placed {
            Some(placed) => placed.point(t),
            None => evaluate2(self.curve, t),
        }
    }

    /// A certified bound on the distance from the curve over `[a, b]` to the
    /// chord of its evaluated ends; `None` where [`chord_bound2`] is.
    #[must_use]
    pub fn chord_bound(&self, a: Scalar, b: Scalar) -> Option<Scalar> {
        self.shared_bound(a, b)
            .or_else(|| chord_bound2(self.curve, a, b))
    }

    fn shared_bound(&self, a: Scalar, b: Scalar) -> Option<Scalar> {
        if a == b || breaks_inside(&self.breaks, a, b) {
            return None;
        }
        match (self.curve, self.table.as_ref()?) {
            (Curve2::Intrinsic(plan), Table2::Intrinsic(table)) => {
                intrinsic::chord_bound2_from(plan, table, a, b)
            }
            (Curve2::Chain(chain), Table2::Chain(table)) => {
                chain_positions::chain_chord_bound_from(chain, table, self.placed.as_ref()?, a, b)
            }
            _ => None,
        }
    }
}

/// [`ChordReader2`] in 3D: an elevated or banked curve over an intrinsic or a
/// chain plan, or under an intrinsic profile, shares its tables, every other family is read as
/// [`evaluate3`] and [`chord_bound3`] read it.
#[derive(Debug, Clone)]
pub struct ChordReader3<'a> {
    curve: &'a Curve3,
    breaks: Vec<Scalar>,
    placed: Option<PlacedChain<'a>>,
    table: Option<ElevatedPositionTable>,
}

impl<'a> ChordReader3<'a> {
    /// A reader of `curve` over `domain`, for chords to be held to about
    /// `tolerance`. It never refuses: what the curve does not have, the reads
    /// say.
    #[must_use]
    pub fn new(curve: &'a Curve3, domain: Interval, tolerance: Scalar) -> Self {
        let base = match curve {
            Curve3::Elevated(e) => Some(e),
            Curve3::Banked(b) => Some(&b.base),
            _ => None,
        }
        .filter(|_| over_measured_plan(curve));
        let end = base.and_then(|base| {
            let (_, _, length) = elevated_positions::placement(base)?;
            Some(domain.start.max(domain.end).min(length))
        });
        Self {
            curve,
            breaks: continuity_breaks3(curve, 1),
            placed: base.and_then(|base| placed(&base.plan, end)),
            table: base.zip(end).and_then(|(base, end)| {
                let (origin, stretch, _) = elevated_positions::placement(base)?;
                let error = shared_error(origin, stretch, end, tolerance);
                ElevatedPositionTable::new(curve, error, end)
            }),
        }
    }

    /// The point at `t`, as [`evaluate3`] gives it.
    ///
    /// # Errors
    ///
    /// Those of [`evaluate3`].
    pub fn point(&self, t: Scalar) -> GeomResult<Point3> {
        match &self.placed {
            Some(placed) => elevated_positions::point3_through(self.curve, Some(placed), t),
            None => evaluate3(self.curve, t),
        }
    }

    /// A certified bound on the distance from the curve over `[a, b]` to the
    /// chord of its evaluated ends; `None` where [`chord_bound3`] is.
    #[must_use]
    pub fn chord_bound(&self, a: Scalar, b: Scalar) -> Option<Scalar> {
        self.shared_bound(a, b)
            .or_else(|| chord_bound3(self.curve, a, b))
    }

    fn shared_bound(&self, a: Scalar, b: Scalar) -> Option<Scalar> {
        if a == b || breaks_inside(&self.breaks, a, b) {
            return None;
        }
        let table = self.table.as_ref()?;
        elevated_positions::chord_bound3_from(self.curve, table, self.placed.as_ref(), a, b)
    }
}
