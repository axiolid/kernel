//! Certified heights of a profile given by its own curvature (#481).
//!
//! An [`ElevationLaw::Intrinsic`] piece is a plane curve `(D(s), Z(s))` in plan
//! distance and height, read at plan distance `d` where `D(s) = d`. Its height
//! is an integral and a root, so the evaluator's
//! (`crate::elevation`) carries no certified error. A [`HeightTable`] does:
//!
//! - An [`IntrinsicPositionTable`] of the profile curve gives `(x, y)` within
//!   `e` of `(D(s), Z(s))` at any arc length `s`. The profile is certified below
//!   vertical up to past the end (`crate::elevation::intrinsic_span`), so `z(d)`
//!   is a function there, with `|z'| <= z1`, `|z''| <= z2`, `|z'''| <= z3`.
//! - `s` starts between two stored samples and is stepped by Newton on the
//!   table until `|x - d| <= r`, `r` a few parts in `1e12` of the end; a read
//!   that does not get there is refused. With `g = tan t(s)` in closed form,
//!   the height is `y + g (d - x)`. The exact point `(X, Z)` is within `e` of
//!   `(x, y)`, so `|X - d| <= r + e`, and by Taylor from `X`
//!
//!   `|z(d) - y - g (d - x)| <= e + z1 e + z2 (r + e)^2 / 2`.
//! - The grade is `g`, off by the change of `z'` over `r + e` and by the
//!   heading's rounding `h` through `tan`: `z2 (r + e) + (1 + z1^2) h`. The
//!   second derivative `k / cos^3 t` likewise by `z3 (r + e) + 3 z1 z2 h`; where
//!   the curvature law has a seam `z3` is unknown and so is that error, while
//!   points and grades stay bounded.
//!
//! Each bound adds the rounding of its own few operations. They are uniform
//! over a piece, and the table's over its pieces. Closed-form pieces are read
//! as everywhere, without a charge.

use axiolid_core::{Scalar, Vec2};
use axiolid_curve::{ElevationLaw, Intrinsic2};

use super::{inflate, IntrinsicPositionTable, SeamSide};
use crate::elevation::{self, IntrinsicSpan, INVERSION_TOLERANCE};

/// Newton steps on the table before a read is refused. Between two samples a
/// few settle it; the rest is room for a profile that is nearly vertical.
const STEPS: usize = 32;

/// Samples of the arc length kept along a piece, to start a read from.
const SAMPLES: usize = 128;

/// Units in the last place charged for the few operations of a read.
const ROUNDING: Scalar = 32.0 * Scalar::EPSILON;

/// Whether any piece of `law` is an intrinsic (vertical clothoid) profile.
pub(crate) fn has_intrinsic_piece(law: &ElevationLaw) -> bool {
    match law {
        ElevationLaw::Intrinsic { .. } => true,
        ElevationLaw::Piecewise { laws, .. } => laws.iter().any(has_intrinsic_piece),
        _ => false,
    }
}

/// Height, grade and second derivative.
pub(super) type Vertical = [Scalar; 3];

/// The certified heights of a law with an intrinsic piece over `[0, end]`.
#[derive(Debug, Clone)]
pub(super) struct HeightTable {
    pieces: Vec<Piece>,
    /// Uniform bounds on the errors of [`Vertical`]; infinite where unknown.
    errors: Vertical,
}

/// A leaf of the law over plan distances from `start` to `end`.
#[derive(Debug, Clone)]
struct Piece {
    start: Scalar,
    end: Scalar,
    law: ElevationLaw,
    /// For an intrinsic leaf.
    read: Option<Read>,
}

#[derive(Debug, Clone)]
struct Read {
    span: IntrinsicSpan,
    table: IntrinsicPositionTable,
    /// The residual `|x - d|` a read settles within.
    residual: Scalar,
    /// The arc lengths at [`SAMPLES`] equal steps of plan distance over
    /// `[0, end]`, and the end.
    arcs: Vec<Scalar>,
    end: Scalar,
}

impl HeightTable {
    /// The table over plan distances `[0, end]`, its heights within about
    /// `error`, or `None` where a piece cannot be certified: it turns vertical
    /// before the end, or its curvature law has no bound.
    pub(super) fn new(law: &ElevationLaw, error: Scalar, end: Scalar) -> Option<Self> {
        let mut leaves = Vec::new();
        flatten(law, 0.0, end, &mut leaves)?;
        let mut errors = [0.0_f64; 3];
        let mut pieces = Vec::with_capacity(leaves.len());
        for (start, stop, leaf) in leaves {
            let read = match leaf {
                ElevationLaw::Intrinsic { .. } => {
                    let (read, worst) = Read::new(leaf, error, stop - start)?;
                    for (total, own) in errors.iter_mut().zip(worst) {
                        *total = total.max(own);
                    }
                    Some(read)
                }
                _ => None,
            };
            pieces.push(Piece {
                start,
                end: stop,
                law: leaf.clone(),
                read,
            });
        }
        (!pieces.is_empty()).then_some(Self { pieces, errors })
    }

    /// Bounds on the errors of [`Self::read`], uniform over the table.
    pub(super) fn errors(&self) -> Vertical {
        self.errors
    }

    /// The suprema of the height's first three derivatives over plan distances
    /// `[lo, hi]`, within one piece; `None` across a seam.
    pub(super) fn bounds(&self, lo: Scalar, hi: Scalar) -> Option<[Scalar; 3]> {
        let mid = 0.5 * (lo + hi);
        let at = self.pieces.partition_point(|p| p.start <= mid);
        let piece = self.pieces.get(at.checked_sub(1)?)?;
        if lo < piece.start || hi > piece.end {
            return None;
        }
        let (lo, hi) = (lo - piece.start, hi - piece.start);
        match &piece.read {
            Some(read) => read.bounds(lo, hi),
            None => elevation::profile_bounds(&piece.law, lo, hi),
        }
    }

    /// The piece a read at `d` is taken from: at a seam the one that starts
    /// there, as the evaluator reads it, or on the incoming side the one that
    /// ends there.
    fn piece(&self, d: Scalar, side: SeamSide) -> Option<&Piece> {
        let at = match side {
            SeamSide::Incoming => self.pieces.partition_point(|p| p.start < d).max(1),
            _ => self.pieces.partition_point(|p| p.start <= d),
        };
        let piece = self.pieces.get(at.checked_sub(1)?)?;
        (piece.start <= d && d <= piece.end).then_some(piece)
    }

    /// A bound on the error of the second derivative [`Self::read`] returns at
    /// `d`, from the third derivative about it alone: finite away from a seam of
    /// the curvature law, where the table's own is not. `None` near one.
    pub(super) fn bend_error(&self, d: Scalar) -> Option<Scalar> {
        if self.errors[2].is_finite() {
            return Some(self.errors[2]);
        }
        let piece = self.piece(d, SeamSide::Outgoing)?;
        match &piece.read {
            Some(read) => read.bend_error(d - piece.start),
            None => Some(0.0),
        }
    }

    /// The height, the grade and the second derivative at plan distance `d`, on
    /// `side` of a seam.
    pub(super) fn read(&self, d: Scalar, side: SeamSide) -> Option<Vertical> {
        let piece = self.piece(d, side)?;
        let local = d - piece.start;
        let out = match &piece.read {
            Some(read) => read.at(local)?,
            None => [
                elevation::elevation_height(&piece.law, local).ok()?,
                elevation::elevation_grade(&piece.law, local).ok()?,
                elevation::elevation_second(&piece.law, local).ok()?,
            ],
        };
        out.iter().all(|x| x.is_finite()).then_some(out)
    }
}

/// The leaves of `law` over `[from, to]` in absolute plan distances; `None` for
/// a malformed law.
fn flatten<'l>(
    law: &'l ElevationLaw,
    from: Scalar,
    to: Scalar,
    out: &mut Vec<(Scalar, Scalar, &'l ElevationLaw)>,
) -> Option<()> {
    let ElevationLaw::Piecewise { breaks, laws } = law else {
        out.push((from, to, law));
        return Some(());
    };
    if !law.is_well_formed() || laws.len() != breaks.len() + 1 {
        return None;
    }
    for (index, piece) in laws.iter().enumerate() {
        let start = from + index.checked_sub(1).map_or(0.0, |before| breaks[before]);
        let stop = breaks.get(index).map_or(to, |b| (from + b).min(to));
        if start > to || (start == to && index > 0) {
            // The end is read as the piece that starts there, if one does.
            if start == to {
                flatten(piece, start, to, out)?;
            }
            break;
        }
        flatten(piece, start, stop, out)?;
    }
    Some(())
}

/// How far a second derivative read `off` away under a heading off by `h` may
/// lie from the exact one, from the suprema of the first three derivatives.
fn bend_charge([z1, z2, z3]: Vertical, off: Scalar, h: Scalar) -> Scalar {
    z3 * off + 3.0 * z1 * z2 * h + ROUNDING * z2
}

impl Read {
    /// The reader of an intrinsic leaf over `[0, end]` of its own plan
    /// distance, and its uniform errors.
    fn new(law: &ElevationLaw, error: Scalar, end: Scalar) -> Option<(Self, Vertical)> {
        // The table's own reading of the end may lie an error past the exact
        // one, and is stepped to.
        let span = elevation::intrinsic_span(law, end, 4.0 * error)?;
        let residual = 4.0 * INVERSION_TOLERANCE * end.max(1.0);
        let [z1, z2, _] = span.derivatives;
        let share = error / (2.0 * (1.0 + z1));
        let table = IntrinsicPositionTable::new2(&span.curve, share, span.curve.length)?;
        let e = table.max_error();
        let h = table.heading_rounding();
        let off = residual + e;
        let height = span.curve.start.origin.y.abs() + z1 * end;
        let errors = [
            e + z1 * e + 0.5 * z2 * off * off + ROUNDING * height,
            z2 * off + (1.0 + z1 * z1) * h + ROUNDING * z1,
            bend_charge(span.derivatives, off, h),
        ]
        .map(inflate);
        if !(errors[0].is_finite() && errors[1].is_finite()) {
            return None;
        }
        let mut read = Self {
            span,
            table,
            residual,
            arcs: Vec::new(),
            end,
        };
        // Each sample is stepped to from the one before it.
        let mut arcs = vec![0.0];
        if end > 0.0 {
            for i in 1..=SAMPLES {
                let d = end * (i as Scalar / SAMPLES as Scalar);
                arcs.push(read.settle(arcs[i - 1], d)?.1);
            }
        }
        read.arcs = arcs;
        // An unknown third derivative leaves the bend's error unknown.
        let errors = errors.map(|x| if x.is_nan() { Scalar::INFINITY } else { x });
        Some((read, errors))
    }

    fn at(&self, d: Scalar) -> Option<Vertical> {
        let start = if self.arcs.len() < 2 {
            0.0
        } else {
            let along = d / self.end * SAMPLES as Scalar;
            let k = (along.max(0.0) as usize).min(SAMPLES - 1);
            let (lo, hi) = (self.arcs[k], self.arcs[k + 1]);
            lo + (hi - lo) * (along - k as Scalar).clamp(0.0, 1.0)
        };
        Some(self.settle(start, d)?.0)
    }

    /// [`HeightTable::bounds`] of the piece, over the arc lengths between the
    /// samples about `[lo, hi]`: a sample's is off the exact one by at most its
    /// residual and the table's error over the least `cos t`.
    fn bounds(&self, lo: Scalar, hi: Scalar) -> Option<[Scalar; 3]> {
        let steps = SAMPLES as Scalar;
        let index = |d: Scalar| d / self.end * steps;
        let before = (index(lo) - 1e-9).floor().clamp(0.0, steps) as usize;
        let after = (index(hi) + 1e-9).ceil().clamp(0.0, steps) as usize;
        let slack = (self.residual + self.table.max_error())
            * self.span.derivatives[0].hypot(1.0)
            * (1.0 + 1e-9);
        self.span.bounds(
            self.arcs.get(before)? - slack,
            self.arcs.get(after)? + slack,
        )
    }

    /// [`HeightTable::bend_error`] of the piece.
    fn bend_error(&self, d: Scalar) -> Option<Scalar> {
        let off = self.residual + self.table.max_error();
        let [z1, z2, z3] = self.bounds(d - off, d + off)?;
        let out = inflate(bend_charge(
            [z1, z2, z3],
            off,
            self.table.heading_rounding(),
        ));
        out.is_finite().then_some(out)
    }

    /// The reading at plan distance `d` and its arc length, by Newton from `s`.
    fn settle(&self, mut s: Scalar, d: Scalar) -> Option<(Vertical, Scalar)> {
        let curve: &Intrinsic2 = &self.span.curve;
        let start: Vec2 = curve.start.x;
        for _ in 0..STEPS {
            let s_in = s.clamp(0.0, curve.length);
            let (at, _) = self.table.point2(s_in)?;
            let turn = curve.heading_at(s_in)?;
            // The start direction is `(cos, sin)` of the start grade's angle:
            // adding angles there keeps the table's own reading of it.
            let (sin, cos) = turn.sin_cos();
            let direction = Vec2::new(start.x * cos - start.y * sin, start.y * cos + start.x * sin);
            if direction.x.is_nan() || direction.x <= 0.0 {
                return None;
            }
            let grade = direction.y / direction.x;
            let residual = at.x - d;
            if residual.abs() <= self.residual {
                let secant = 1.0 / direction.x;
                let bend = crate::frenet::law_value(&curve.curvature, s_in)?;
                let read = [
                    at.y - grade * residual,
                    grade,
                    bend * secant * secant * secant,
                ];
                return Some((read, s_in));
            }
            s = s_in - residual / direction.x;
        }
        None
    }
}

#[cfg(test)]
mod tests;
