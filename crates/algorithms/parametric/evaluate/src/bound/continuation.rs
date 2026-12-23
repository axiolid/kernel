//! Chord bounds from piecewise certified derivative bounds (#414).
//!
//! A lifted pcurve, or one side of a pair section, is the solution `p(t)`
//! of an implicit equation. Over a piece of the span the implicit function
//! theorem, with a certified separation of the surface's parameters over a
//! box holding the piece (`lifted`, `pair`), bounds `sup |p'|` and `sup
//! |p''|`; the pieces' bounds are combined here, as `graph` does for its
//! graphs.
//!
//! For `p` with `|p'| <= L` the chord of its ends on `[a, b]`, `h = b - a`,
//! is within `L h / 2` of it: `p(t)` is within `L (t - a)` of `p(a)` and
//! `L (b - t)` of `p(b)`, and the chord's point is their convex mix, giving
//! `2 L h s (1 - s) <= L h / 2` at `t = a + s h`. With `|p''| <= B` it is
//! within `B h^2 / 8`; the smaller of the two stands, and where `B` is
//! unknown the first alone.
//!
//! The chord joins the *evaluated* ends, not the exact ones: each end is
//! off by a certified distance, and the bound carries the larger of the
//! two (the chord of the exact ends and that of the evaluated ends differ
//! by at most that, everywhere).
//!
//! # Pieces (#442)
//!
//! A bend bound adds what nearly cancels: for a curve that hugs its surface `c''`
//! and the surface's own curvature along `p'` are one vector and its opposite, and
//! `B` is many times the pcurve's bend. So the span is split into equal pieces,
//! each certified from its own box. Over the piece from `x_i` to `x_{i+1}`, both
//! evaluated, the curve is within the piece's own bound `b_i` of their segment, and
//! the distance to the chord of the span is convex along it. So the curve is
//! within
//!
//! `max_i d(x_i, chord) + max_i b_i`
//!
//! of the chord. The first is a property of points on the curve, and the second falls
//! with the square of the number of pieces: whatever `B` overstates is divided by
//! it. The largest of the pieces' `B` bounds the whole span too, as above, and is
//! the better one where it is no overstatement. The pieces are doubled until the
//! second term is a small part of the first, or to [`MAX_PIECES`], and the least
//! bound of the splits that all certify stands.

use axiolid_core::{Scalar, Vec3};

use super::interval::Iv;

/// The finest split of a span into equal pieces that is tried.
const MAX_PIECES: usize = 64;

/// The pieces' own bound is small enough at this part of the ends' distance: more
/// pieces would lower the whole by no more.
const SMALL: Scalar = 0.05;

/// A certified piece of a curve, in its own units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct PieceBound {
    /// `sup |p'|` over the piece.
    pub slope: Scalar,
    /// `sup |p''|`, where the curve's own second derivative is bounded.
    pub bend: Option<Scalar>,
    /// How far the evaluated start is from the exact one.
    pub start: Scalar,
    /// How far the evaluated end is from the exact one.
    pub end: Scalar,
    /// The evaluated start and end; a pcurve's in the plane `z = 0`.
    pub ends: [Vec3; 2],
}

/// The bound on the distance of the curve over `[lo, hi]` from the chord of
/// its evaluated ends, from the pieces `piece` certifies, or `None` if no
/// split certifies.
pub(super) fn split_chord(
    lo: Scalar,
    hi: Scalar,
    mut piece: impl FnMut(Scalar, Scalar) -> Option<PieceBound>,
) -> Option<Scalar> {
    if !(lo.is_finite() && hi.is_finite() && lo < hi) {
        return None;
    }
    let mut best: Option<Scalar> = None;
    let mut pieces = 1;
    while pieces <= MAX_PIECES {
        if let Some([between, within, whole]) = split(lo, hi, pieces, &mut piece) {
            let bound = Iv::point(between).add(Iv::point(within)).hi.min(whole);
            if bound.is_finite() && best.is_none_or(|b| bound < b) {
                best = Some(bound);
            }
            if within <= SMALL * between {
                break;
            }
        }
        pieces *= 2;
    }
    best
}

/// The largest distance of the ends of `pieces` equal pieces from the chord of the
/// span, the largest bound of a piece on its own chord, and the bound of the whole
/// span on its chord from the pieces' largest derivatives.
fn split(
    lo: Scalar,
    hi: Scalar,
    pieces: usize,
    piece: &mut impl FnMut(Scalar, Scalar) -> Option<PieceBound>,
) -> Option<[Scalar; 3]> {
    let at = |i: usize| {
        if i == pieces {
            hi
        } else {
            lo + (hi - lo) * (i as Scalar / pieces as Scalar)
        }
    };
    let mut ends = Vec::with_capacity(pieces + 1);
    let mut within: Scalar = 0.0;
    let mut slope: Scalar = 0.0;
    let mut bend: Option<Scalar> = Some(0.0);
    let mut errors = [0.0; 2];
    for i in 0..pieces {
        let (a, b) = (at(i), at(i + 1));
        if a >= b {
            return None;
        }
        let p = piece(a, b)?;
        within = within.max(chord_bound(b, a, (p.slope, p.bend), [p.start, p.end]));
        slope = slope.max(p.slope);
        bend = bend.zip(p.bend).map(|(x, y)| x.max(y));
        if i == 0 {
            ends.push(p.ends[0]);
            errors[0] = p.start;
        }
        errors[1] = p.end;
        ends.push(p.ends[1]);
    }
    let chord = [ends[0], ends[pieces]];
    let between = ends[1..pieces]
        .iter()
        .map(|&x| off_segment(x, chord))
        .fold(0.0, Scalar::max);
    let whole = chord_bound(hi, lo, (slope, bend), errors);
    (between.is_finite() && within.is_finite()).then_some([between, within, whole])
}

/// The distance from a curve over `[a, b]` to the chord of its evaluated ends, from
/// its largest derivatives and how far the ends are from the exact ones.
fn chord_bound(
    b: Scalar,
    a: Scalar,
    (slope, bend): (Scalar, Option<Scalar>),
    [start, end]: [Scalar; 2],
) -> Scalar {
    let h = Iv::point(b).add(Iv::point(-a));
    let first = h.mul(Iv::point(slope)).scale(0.5).hi;
    let second = bend.map(|bend| h.sq().scale(0.125).mul(Iv::point(bend)).hi);
    let within = second.map_or(first, |s| s.min(first));
    Iv::point(within).add(Iv::point(start.max(end))).hi
}

/// An upper bound on the distance of `x` from the segment `[p, q]`: the enclosed
/// distance from a point of it, the nearest but for rounding.
fn off_segment(x: Vec3, [p, q]: [Vec3; 2]) -> Scalar {
    let along = q - p;
    let square = along.length_squared();
    let s = if square > 0.0 {
        ((x - p).dot(along) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (0..3)
        .map(|k| {
            let on = Iv::point(p[k]).add(Iv::point(s).mul(Iv::point(q[k]).add(Iv::point(-p[k]))));
            Iv::point(x[k]).add(on.neg()).sq()
        })
        .fold(Iv::point(0.0), Iv::add)
        .sqrt()
        .hi
}

#[cfg(test)]
mod tests;
