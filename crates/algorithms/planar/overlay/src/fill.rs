//! Notches filled for the fast disc morphology, with a stated excess
//! (#330).
//!
//! [`crate::minkowski`] builds a disc morphology from the sum `S + P` of a
//! set `S` (the region for a dilation, its complement for an erosion) with
//! a convex polygon `P`. Along a wall of many short teeth, after #323's
//! chord covers, what is left of each edge hull is a sliver at a tooth's
//! tip, and with the teeth closer than the slivers are wide each one
//! overlaps dozens of others: about 905,000 pieces of the subdivision for
//! 10,002 corners, and time and memory grew with the square of the
//! corners. The exact union of the slivers has cusps that are crossing
//! points, not vertex sums, so the exact route cannot do with fewer terms.
//! [`crate::MorphologyMode::Fast`] instead sums a set `S'` that holds `S`,
//! its notches between the teeth's tips filled by chords, and states how
//! much larger that makes the sum.
//!
//! # The notch and its excess
//!
//! A chord `a b` between two vertices of one ring of `S` is proved, with
//! #323's exact proof ([`crate::cover::proved`]) taken for the other side,
//! to lie in the closure of the complement of `S`: the vertices it spans
//! lie on the side of `S` or on it, it leaves both ends outside `S`'s
//! sector, and no other boundary crosses or touches it. It closes a
//! notch `N`, the polygon of the chord and the boundary it spans, and
//! `S' = S union N`. The ring keeps the chord as one edge instead of the
//! boundary it spans. A chord is used only when, in addition:
//!
//! - no other ring lies inside `N` (one vertex per ring near it is tested
//!   exactly: a ring meeting neither the chord nor the spanned boundary is
//!   wholly inside or wholly outside), so the rings of `S'` are nested as
//!   those of `S` are;
//! - every spanned vertex lies within `t` of the chord's line, `t` a lower
//!   bound on the radius of a disc about the origin holding `P`, or the
//!   notch, or each of its pieces between the spanned vertices exactly on
//!   the chord, lies within `t` or in its slab (below; needles, #428);
//! - its excess `e`, below, is within the caller's budget.
//!
//! Two chords used never meet but at a vertex both end at. A chord of
//! another ring, or of another run of the same ring, ends outside `N` (a
//! ring other than the chord's lies wholly outside it, and the rest of the
//! chord's own ring leaves `a` outside `N`'s corner there, by the sector
//! test), and so would cross `N`'s boundary twice: the spanned boundary,
//! which its own proof refuses, or the chord, which a segment crosses at
//! most once. A vertex of either on the other its proof refuses too. So the
//! rings of `S'` stay simple, apart and nested as those of `S` are.
//!
//! Then `S' + B(t) <= S + B(t + e)` for the disc `B(t)` of radius `t`,
//! where for spanned vertices `u` at distance `d_u` from the line and at
//! `s_u` along it, `a` and `b` among them at distance 0,
//!
//! ```text
//! e = min( H,  min over subsets U:  max d_u (u in U) + g(U)^2 / (8 t) )
//! ```
//!
//! `H` the greatest `d_u` and `g(U)` the greatest gap between consecutive
//! `s_u` of `U` (with `a` and `b`). Proof: let `|x - n| <= t` with `n` in
//! `N`. If `x` lies in `N`, the perpendicular from `x` away from the chord
//! meets the spanned boundary, a part of `S`, within `H <= t`. Otherwise
//! the segment from `x` to `n` enters `N` through the spanned boundary
//! (a point of `S` within `t`) or through the chord at `q`, `|x - q| <= t`.
//! Let `f` be the foot of `x` on the line, `h <= t` its height. If `f`
//! lies beyond `b`, `|x - b| <= |x - q|`, and so beyond `a`. Otherwise
//! `f` lies between two
//! consecutive members of `U` and within `g / 2` along the line of one,
//! `u`, which lies on the far side of the line from `x`:
//! `|x - u|^2 <= (t + d_u)^2 + g^2 / 4`, so
//! `|x - u| <= t + d_u + g^2 / (8 t)`. And always `|x - s| <= t + H` for
//! the point `s` of `S` nearest `n`.
//!
//! # The slab bound
//!
//! A narrow notch has a second bound, one that does not depend on its
//! depth, for a disc of radius `t` cannot reach far into a needle. Let
//! every spanned vertex project onto the chord `a b`, of length `g`: then `N`, the polygon of
//! those vertices, lies in the slab between the perpendiculars to the line
//! at `a` and `b`, a convex set. Then
//!
//! ```text
//! e_W = sqrt(t^2 + g^2 / 4) - t = (g^2 / 4) / (sqrt(t^2 + g^2 / 4) + t)
//! ```
//!
//! is an excess whatever the depth (a notch within `t` has the other
//! bounds too, so for it this one competes with them). Proof: let
//! `|x - n| <= t` with `n` in `N`, and `L` the line through `n` parallel to the chord. The part of
//! `L` in `N` through `n` is a segment `p q` of length at most `g`, the
//! width of the slab. Its ends lie on the boundary of `N`; unless `L` is
//! the chord's own line (where they are `a` and `b`, in `S`) they cannot
//! lie on the chord, so they lie on the spanned boundary, a part of `S`.
//! Let `f` be the foot of `x` on `L` and `h <= t` the distance from `x` to
//! `L`. If `f` lies between `p` and `q`, the nearer end, say `p`, is at
//! most `g / 2` from `f` along `L`: `|x - p|^2 <= h^2 + g^2 / 4 <=
//! t^2 + g^2 / 4`. Otherwise `f` lies beyond one end, say `q`, and as `n`
//! lies between `p` and `q`, `|f - q| <= |f - n|`, so `|x - q|^2 = h^2 +
//! |f - q|^2 <= h^2 + |f - n|^2 = |x - n|^2 <= t^2`. Either way `x` lies
//! within `sqrt(t^2 + g^2 / 4)` of `S`, so `S' + B(t) <= S + B(t + e_W)`.
//! The slab is tested in `f64` with the same slack as the other bounds
//! (each vertex projects at least `slack` inside the chord's ends), and
//! `g` is the chord's length plus the slack. `e_W` joins the minimum above;
//! for a notch deeper than `t` the minimum is that of `e_W` and `H`, the
//! only bounds it has. An overhanging vertex, beyond a chord's end, with a
//! deep piece, or a deep notch with no vertex exactly on its chord to cut
//! at, is refused; an overhang in a shallow piece is bounded by that
//! piece's own bounds. A needle deeper than `t` is reached by
//! the proposals below, and bounded as a notch of pieces.
//!
//! Along a toothed wall the tips lie on the chord, so `e` is about the
//! square of the tips' spacing over `8 t`: 2 micrometres for teeth 1.8 mm
//! apart and a disc of 0.4 m (`t` 0.2 m), where `H`, the depth of the
//! teeth, is 0.5 mm. The values are computed in `f64` and widened by a
//! slack of 64 ulps of the largest coordinate, so `e` is an upper bound.
//!
//! A proposal that fails a condition is split in two, each part tried in
//! turn and proved again, so a refused chord gives way to shorter ones,
//! down to single edges, which the set keeps as they are. One too deep or
//! over the budget is split at its spanned vertex farthest from its line
//! (Douglas-Peucker); one not proved, or holding a ring, at its nearest,
//! which a chord along a wall's tips passes through. Of equally far
//! vertices the one nearest the middle is taken, so a long wall splits
//! into halves and costs about `n log n`.
//!
//! A chord that is not proved is tried without its start edge, without its
//! end edge, then without both, before it is split (#345). Along a wall
//! of teeth the chord wanted runs between two tips, but the split of a
//! proposal over a room's corner (too deep for the budget, split at the
//! corner) leaves a chord from the corner, a valley of the wall, along it.
//! That chord is not proved, for the tips between lie on the wrong side of
//! it, and neither is either half the nearest-vertex split makes: it halves
//! a chord between valleys at a valley again and again, so every tooth
//! between the corner and the far end stayed, about an eighth of a floor's
//! teeth, and the sum of that many teeth cost what #330's did. The parity
//! of the teeth decides whether the far end is a tip or a valley, hence
//! the three trims. The first one used replaces the chord: it is proved,
//! within the disc and the budget, with no ring in its notch, as any
//! chord is, so the excess and the side are those of the other chords.
//!
//! The proposals are [`cover::proposals`] with a [`cover::Reach`]: chords
//! whose spanned vertices lie within `t` of the line (#340; #330 proposed
//! within `t / 16`, and so filled no needle deeper than that), and past
//! `t` those over needles no wider than `needle_width(t, budget) = 2
//! sqrt(2 t budget + budget^2)`, the widest mouth whose slab bound is
//! within the budget, or joined across a vertex exactly on the chord.
//!
//! # Needles deeper than the disc (#428)
//!
//! A notch deeper than `t` is bounded by `e_W` of its whole chord, which
//! for a wall of needles 2e-4 apart and 0.25 deep is 2.5e-4 over 100 of
//! them and metres over a real wall, where one needle's is 2.5e-8. So the
//! bound of such a notch is cut into pieces: the least of the whole bound
//! and the greatest bound of its pieces, each between consecutive spanned
//! vertices exactly on the chord (a notch with a piece that has no bound
//! has only the whole bound). Proof: the pieces `N_i` cover `N` (the
//! boundary sums to the chord modulo two), each piece's spanned boundary
//! is part of `S` and lies on the far side of the same line, so the
//! bounds above hold for it, and `S' + B(t) = union (S union N_i) + B(t)
//! <= S + B(t + max e_i)`. A shallow notch is not cut: cutting is sound
//! and a little tighter, but it would change every shallow result by
//! about `g^4 / t^3`.
//!
//! # Valleys a little off their chord (#483)
//!
//! A wall turned by 30 degrees, or written to a micrometre, has its valleys on a
//! line only up to that, and the chord along them, proved to lie outside the set,
//! has them at distances `d_v >= 0` on the set's side. Let `V` be spanned vertices
//! within `D <= t` of the chord, each of them such that what the notch spans
//! before it projects before it and what it spans after it after; `g` the greatest
//! gap between consecutive ones, `a` and `b` among them. Then
//!
//! ```text
//! e_V = max( sqrt(t^2 + g^2 / 4) - t,  D + g^2 / (8 t) )
//! ```
//!
//! is an excess whatever the depth, when every spanned vertex projects onto the
//! chord. Proof: let `|x - n| <= t` with `n` in `N`, `n` at the distance `y` from the
//! chord. If `y > D`, take the line `L` through `n` parallel to the chord and the
//! part of `L` in `N` through `n`. It does not pass the perpendicular at any `v` of
//! `V`: the boundary meets that perpendicular at `v` only, nearer the chord than
//! `n`, and so past `v` the perpendicular lies outside `N`. So the part is at most
//! `g` long, and as `y > 0` its ends lie on the spanned boundary: the slab bound's
//! proof holds with `g`. If `y <= D`, let `h` be the distance of `x` from the
//! chord's line, on either side; `h <= t + D`, and `h <= t` across the line from
//! the notch, so `x` and any `v` of `V` are at most `t + D` apart across it. If
//! `x` projects between two consecutive ones, the nearer is within `g / 2` along it
//! and `|x - v|^2 <= (t + D)^2 + g^2 / 4`. If it projects beyond an end, say `b`,
//! then `n` does not, and `|x - b|^2 <= |x - n|^2 + h^2 - (h - y)^2 <= t^2 + 2 t D +
//! D^2`. Either way it is within `t + D + g^2 / (8 t)` of a point of `S`.
//!
//! `D` is halved from `join`, half the budget, and the least bound kept. The
//! proposals join over a valley within `join` of the chord. The needle between two
//! valleys is turned from the wall as much as the line through the two is, so one
//! proposed by its own mouth may lean past it a little (`cover::LEAN`); the bound
//! reads it along the wall's chord, where it does not lean.
//!
//! A deep chord over the budget is split at its on-line vertex nearest the
//! middle, between needles, not at the farthest vertex, which peels one
//! tip at a time: a wall of needles with one shallow tooth gives 7 chords
//! and 12 corners, against 101 and 108.
//!
//! # The result's side
//!
//! [`crate::minkowski`] sums `S'` with a polygon `P` inside `B(t')`,
//! `t' >= t`, so `S + P <= S' + P <= S + B(t' + e)`; `t` is half the
//! radius less the margin, and the budget is capped at `t`. A
//! circumscribed polygon (an inner erosion, an outer dilation) holds the
//! disc as before, so its side holds, and `e` is added to its deviation.
//! An inscribed one (an inner dilation, an outer erosion) is drawn in by
//! `e`, to `t' = r - margin - e >= t`, so that `S' + P` still lies within
//! the disc `B(r - margin)` that holds the exact route's polygon, and its
//! deviation `r - t' cos(pi / 64)` grows by about `e`. For an erosion the
//! summed set is the complement, so its notches are filled where the
//! region's teeth stand: the region loses them, and its own rings are
//! taken filled too, so the subdivision shares them with the sum's copy.
//! `scripts/probe_fast_morphology_mutants.py` lists the faults the tests
//! must catch.

use axiolid_core::Point2;
use axiolid_guarantees::Sign;

use crate::cover::{self, Chord, Index};
use crate::exact_arc::{orient_doubles as orient, Bounds};

/// The rings of `S'` and the greatest excess of a chord used.
#[derive(Debug, Clone)]
pub(crate) struct Filled {
    /// One ring per ring of `S`, in order: as given, or with notches
    /// filled.
    pub(crate) rings: Vec<Vec<Point2>>,
    /// The greatest excess `e` of a chord used; zero when none is.
    pub(crate) excess: f64,
    /// The number of chords used, for the tests.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) chords: usize,
}

/// Whether `q` lies inside the simple polygon `polygon`, by the parity of
/// crossings decided with exact orientations. `q` is not on its boundary.
fn inside(polygon: &[Point2], q: Point2) -> bool {
    let n = polygon.len();
    let mut odd = false;
    for i in 0..n {
        let (p, r) = (polygon[i], polygon[(i + 1) % n]);
        if (p.y > q.y) != (r.y > q.y) {
            let o = orient(p, r, q);
            if (r.y > p.y && o == Sign::Positive) || (r.y < p.y && o == Sign::Negative) {
                odd = !odd;
            }
        }
    }
    odd
}

/// The points of a chord's notch: its start, the vertices it spans, and
/// its end.
fn notch(points: &[Point2], chord: Chord) -> Vec<Point2> {
    let n = points.len();
    (0..=chord.span)
        .map(|k| points[(chord.from + k) % n])
        .collect()
}

/// Whether no ring other than `ring` lies inside the notch `polygon`.
fn encloses_none(ring: usize, polygon: &[Point2], index: &Index<'_>) -> bool {
    let query = Bounds::around(polygon, 0.0);
    let (mut found, mut scratch) = (Vec::new(), Vec::new());
    index
        .tree
        .query_into(|q| q.overlaps(&query), &mut found, &mut scratch);
    let mut tested: Vec<usize> = Vec::new();
    found.into_iter().all(|item| {
        let (r, e) = index.edges[item];
        if r == ring || tested.contains(&r) {
            return true;
        }
        tested.push(r);
        !inside(polygon, index.rings[r][e])
    })
}

/// The bound of the notch `polygon` from its own spanned vertices (module
/// docs), or `None` when one lies farther than `t` from the chord's line
/// and one projects beyond the chord's ends; and whether one lies farther
/// than `t`.
fn notch_bound(polygon: &[Point2], t: f64) -> (Option<f64>, bool) {
    let (a, b) = (polygon[0], polygon[polygon.len() - 1]);
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let len = dx.hypot(dy);
    if !(len > 0.0 && len.is_finite() && t > 0.0) {
        return (None, false);
    }
    let scale = polygon
        .iter()
        .fold(0.0_f64, |m, p| m.max(p.x.abs()).max(p.y.abs()));
    let slack = 64.0 * f64::EPSILON * (scale + len);
    // Along the line and off it, every spanned vertex; the ends at 0.
    let mut at: Vec<(f64, f64)> = polygon[1..polygon.len() - 1]
        .iter()
        .map(|v| {
            let (ux, uy) = (v.x - a.x, v.y - a.y);
            ((ux * dx + uy * dy) / len, (ux * dy - uy * dx).abs() / len)
        })
        .collect();
    let deepest = at.iter().fold(0.0_f64, |m, &(_, d)| m.max(d)) + slack;
    // The slab: every spanned vertex projects strictly inside the chord.
    let slab = at.iter().all(|&(s, _)| s >= slack && s <= len - slack);
    if deepest.is_nan() {
        return (None, false);
    }
    if deepest > t && !slab {
        return (None, true);
    }
    // The slab bound, which holds however deep the notch is.
    let g = len + slack;
    let wide = slab.then(|| {
        let h = 0.25 * g * g;
        h / ((t * t + h).sqrt() + t) * (1.0 + 1e-12)
    });
    if deepest > t {
        // The depth `H` bounds it too (module docs), the slab bound being
        // the smaller only for a narrow notch.
        return (wide.map(|w| w.min(deepest)).filter(|e| e.is_finite()), true);
    }
    at.push((0.0, 0.0));
    at.push((len, 0.0));
    at.sort_by(|p, q| p.0.total_cmp(&q.0));
    // The supports: vertices within `limit` of the line, for halving
    // limits; the best bound over them, or the notch's depth.
    let mut best = deepest;
    let mut limit = deepest;
    for _ in 0..48 {
        let (mut last, mut gap, mut top) = (None::<f64>, 0.0_f64, 0.0_f64);
        for &(s, d) in &at {
            if d <= limit {
                if let Some(l) = last {
                    gap = gap.max(s - l);
                }
                last = Some(s);
                top = top.max(d);
            }
        }
        let g = gap + 2.0 * slack;
        best = best.min(top + slack + g * g / (8.0 * t));
        if limit == 0.0 {
            break;
        }
        limit = if limit < slack { 0.0 } else { 0.5 * limit };
    }
    let mut bound = best * (1.0 + 1e-12);
    if let Some(w) = wide {
        bound = bound.min(w);
    }
    (bound.is_finite().then_some(bound), false)
}

/// The bound of a notch deeper than `t` cut at the spanned vertices within
/// `join` of its chord (module docs, #483), or `None` when one projects beyond
/// the chord's ends.
///
/// A cut is a vertex that nothing the notch spans before it or after it reaches
/// past, along the chord.
fn joined_bound(polygon: &[Point2], t: f64, join: f64) -> Option<f64> {
    let last = polygon.len() - 1;
    let (a, b) = (polygon[0], polygon[last]);
    let length = (b.x - a.x).hypot(b.y - a.y);
    let scale = polygon
        .iter()
        .fold(0.0_f64, |m, p| m.max(p.x.abs()).max(p.y.abs()));
    let slack = 64.0 * f64::EPSILON * (scale + length);
    let along = |p: &Point2| ((p.x - a.x) * (b.x - a.x) + (p.y - a.y) * (b.y - a.y)) / length;
    let at: Vec<f64> = polygon.iter().map(along).collect();
    if !at[1..last]
        .iter()
        .all(|&s| s >= slack && s <= length - slack)
    {
        return None;
    }
    // The nearest anything after each vertex comes back to.
    let mut back = vec![f64::INFINITY; last + 1];
    for i in (0..last).rev() {
        back[i] = back[i + 1].min(at[i + 1]);
    }
    let mut ahead = f64::NEG_INFINITY;
    let mut cuts: Vec<(f64, f64)> = Vec::new();
    for i in 1..last {
        ahead = ahead.max(at[i - 1]);
        let off = cover::off_line(polygon[i], a, b);
        if off <= join && at[i] > ahead + slack && at[i] < back[i] - slack {
            cuts.push((at[i], off));
        }
    }
    let (mut best, mut limit) = (f64::INFINITY, join.min(t));
    for _ in 0..48 {
        let (mut from, mut gap, mut off) = (0.0_f64, 0.0_f64, 0.0_f64);
        for &(s, d) in cuts.iter().filter(|&&(_, d)| d <= limit) {
            (gap, off, from) = (gap.max(s - from), off.max(d), s);
        }
        let g = gap.max(length - from) + 2.0 * slack;
        let h = 0.25 * g * g;
        let slab = h / ((t * t + h).sqrt() + t);
        best = best.min(slab.max(off + slack + g * g / (8.0 * t)));
        if limit == 0.0 {
            break;
        }
        limit = if limit < slack { 0.0 } else { 0.5 * limit };
    }
    let bound = best * (1.0 + 1e-12);
    bound.is_finite().then_some(bound)
}

/// The excess of the notch `polygon` (its chord from the first point to
/// the last) for discs of radius `t` or more, or `None` (module docs); and
/// whether it is deeper than `t`. A notch deeper than `t` is also bounded
/// by its pieces between the spanned vertices exactly on its chord, the
/// greatest of their bounds (#428), and by those between the vertices within
/// `join` of it (#483).
fn excess(polygon: &[Point2], t: f64, join: f64) -> (Option<f64>, bool) {
    let (whole, deep) = notch_bound(polygon, t);
    if !deep {
        return (whole, false);
    }
    let last = polygon.len() - 1;
    let (a, b) = (polygon[0], polygon[last]);
    let (mut pieces, mut from) = (Some(0.0_f64), 0);
    for to in (1..last)
        .filter(|&i| cover::on_segment(a, b, polygon[i]))
        .chain([last])
    {
        if to - from >= 2 {
            pieces = pieces
                .zip(notch_bound(&polygon[from..=to], t).0)
                .map(|(m, e)| m.max(e));
        }
        from = to;
    }
    let bounds = [whole, pieces, joined_bound(polygon, t, join)];
    (bounds.into_iter().flatten().reduce(f64::min), true)
}

/// The widest mouth whose slab bound is within `budget` for discs of
/// radius `t`: `sqrt(t^2 + g^2 / 4) - t <= budget` exactly when
/// `g <= 2 sqrt(2 t budget + budget^2)` (#428).
fn needle_width(t: f64, budget: f64) -> f64 {
    2.0 * (2.0 * t * budget + budget * budget).sqrt()
}

/// Where to split a chord deeper than the disc and over the budget
/// (#428): at the spanned vertex on it, or within `join` of it, nearest its
/// middle, so that the needles either side stay whole; `None` without one.
fn cut_step(points: &[Point2], chord: Chord, join: f64) -> Option<usize> {
    let polygon = notch(points, chord);
    let (a, b) = (polygon[0], polygon[chord.span]);
    (1..chord.span)
        .filter(|&i| {
            let p = polygon[i];
            let near = cover::off_line(p, a, b) <= join && cover::projects_inside(a, p, b);
            near || cover::on_segment(a, b, p)
        })
        .min_by_key(|&i| ((2 * i).abs_diff(chord.span), i))
}

/// How a chord fares (`fill`): used with its excess, or refused.
enum Verdict {
    /// Proved, within the disc and the budget, and no ring in its notch.
    Used(f64),
    /// Not proved to lie outside the set.
    Unproved,
    /// Too deep for the disc, or over the budget; `cut` when the notch is
    /// deeper than the disc (#428).
    TooBig { cut: bool },
    /// Another ring lies in its notch.
    Holds,
}

/// Where to split a refused `chord`, as a step from its start: at the
/// spanned vertex farthest from its line when it was too deep or over the
/// budget (`deepest`), else (no proof, or a ring in its notch) at the
/// nearest, which a chord along a wall's tips or valleys passes through;
/// of equally far ones, the one nearest the middle, so that the parts are
/// about even.
fn split_step(points: &[Point2], chord: Chord, deepest: bool) -> usize {
    let polygon = notch(points, chord);
    let (a, b) = (polygon[0], polygon[polygon.len() - 1]);
    let off = |v: Point2| ((v.x - a.x) * (b.y - a.y) - (v.y - a.y) * (b.x - a.x)).abs();
    let from_middle = |i: usize| (2 * i).abs_diff(chord.span);
    (1..chord.span)
        .max_by(|&i, &j| {
            let (u, v) = (off(polygon[i]), off(polygon[j]));
            let far = if deepest {
                u.total_cmp(&v)
            } else {
                v.total_cmp(&u)
            };
            far.then(from_middle(j).cmp(&from_middle(i)))
                .then(j.cmp(&i))
        })
        .unwrap_or(chord.span / 2)
}

/// `S'` for the set bounded by `rings`, the set lying on side `sides[r]`
/// of ring `r`'s travel, for discs of radius `t` or more: each chord's
/// excess within `budget` (module docs). `linear` is the tolerance: a ring
/// filled to a zero area under it keeps its notches.
pub(crate) fn fill(
    rings: &[Vec<Point2>],
    sides: &[Sign],
    t: f64,
    budget: f64,
    linear: f64,
) -> Filled {
    let unchanged = || Filled {
        rings: rings.to_vec(),
        excess: 0.0,
        chords: 0,
    };
    if !(t > 0.0 && t.is_finite() && budget >= 0.0 && budget.is_finite()) {
        return unchanged();
    }
    // Half the budget for how far a wall's valleys lie off its chord, the rest
    // for the needles between them (module docs).
    let join = 0.5 * budget;
    let index = Index::new(rings);
    let mut out = rings.to_vec();
    let (mut most, mut count) = (0.0_f64, 0);
    for (r, ring) in rings.iter().enumerate() {
        if sides[r] == Sign::Zero {
            continue;
        }
        let boundary = cover::merged(ring);
        let points = &boundary.points;
        let n = points.len();
        // The chord lies outside the set: in the set on the other side.
        let outside = sides[r].flip();
        // The chord's verdict (module docs): used with its excess, or why not.
        let judge = |chord: Chord| {
            if !cover::proved(r, &boundary, chord, outside, &index) {
                return Verdict::Unproved;
            }
            let polygon = notch(points, chord);
            let (bound, deep) = excess(&polygon, t, join);
            match bound {
                Some(e) if e <= budget => {
                    if encloses_none(r, &polygon, &index) {
                        Verdict::Used(e)
                    } else {
                        Verdict::Holds
                    }
                }
                _ => Verdict::TooBig { cut: deep },
            }
        };
        // The chords used and their excess.
        let mut used: Vec<(Chord, f64)> = Vec::new();
        let reach = cover::Reach {
            depth: t,
            needle: needle_width(t, budget),
            join,
        };
        let mut pending = cover::proposals(&boundary, outside, reach);
        pending.reverse();
        while let Some(chord) = pending.pop() {
            if chord.span < 2 {
                continue;
            }
            let verdict = judge(chord);
            if let Verdict::Used(e) = verdict {
                used.push((chord, e));
                continue;
            }
            // A chord not proved may have a valley of the wall for an end,
            // where a tip is wanted (module docs): it is tried without an
            // end edge, or both, in turn.
            if matches!(verdict, Verdict::Unproved) {
                let trimmed = [(1, 0), (0, 1), (1, 1)].into_iter().find_map(|(a, b)| {
                    let span = chord.span.checked_sub(a + b).filter(|&s| s >= 2)?;
                    let c = Chord {
                        from: (chord.from + a) % n,
                        span,
                    };
                    match judge(c) {
                        Verdict::Used(e) => Some((c, e)),
                        _ => None,
                    }
                });
                if let Some(used_chord) = trimmed {
                    used.push(used_chord);
                    continue;
                }
            }
            // Split, the first part tried first.
            let deepest = matches!(verdict, Verdict::TooBig { .. });
            let cut = match verdict {
                Verdict::TooBig { cut: true } => cut_step(points, chord, join),
                _ => None,
            };
            let k = cut.unwrap_or_else(|| split_step(points, chord, deepest));
            pending.push(Chord {
                from: (chord.from + k) % n,
                span: chord.span - k,
            });
            pending.push(Chord {
                from: chord.from,
                span: k,
            });
        }
        if used.is_empty() {
            continue;
        }
        let mut spanned = vec![false; n];
        for (chord, _) in &used {
            for k in 1..chord.span {
                spanned[(chord.from + k) % n] = true;
            }
        }
        let filled: Vec<Point2> = (0..n).filter(|&i| !spanned[i]).map(|i| points[i]).collect();
        if filled.len() < 3 || crate::zero_area(&filled, linear) {
            continue;
        }
        out[r] = filled;
        count += used.len();
        most = used.iter().fold(most, |m, &(_, e)| m.max(e));
    }
    Filled {
        rings: out,
        excess: most,
        chords: count,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn points(p: &[(f64, f64)]) -> Vec<Point2> {
        p.iter().map(|&(x, y)| Point2::new(x, y)).collect()
    }

    /// A room's bottom wall with `teeth` teeth of `depth` into the room,
    /// from `(0, 0)` to `(4, 0)`, then two corners back: counter-clockwise.
    fn room(teeth: usize, depth: f64) -> Vec<Point2> {
        let mut ring: Vec<Point2> = (0..=2 * teeth)
            .map(|k| {
                let x = 4.0 * k as f64 / (2 * teeth) as f64;
                Point2::new(x, if k % 2 == 1 { depth } else { 0.0 })
            })
            .collect();
        ring.extend(points(&[(4.0, 3.0), (0.0, 3.0)]));
        ring
    }

    #[test]
    fn the_notches_between_the_tips_are_filled_with_a_small_excess() {
        // 200 teeth 0.01 deep, 0.02 apart: e = 0.02^2 / (8 * 0.5) = 1e-4,
        // a hundredth of the depth.
        let rings = vec![room(200, 0.01)];
        let close = |e: f64| (1e-4..1e-4 * (1.0 + 1e-6)).contains(&e);
        // The room itself (a dilation): the valleys are its outermost
        // corners, and one chord along them fills the notches.
        let room_side = fill(&rings, &[Sign::Positive], 0.5, 1e-3, 1e-9);
        assert_eq!(room_side.chords, 1);
        assert!(close(room_side.excess), "{}", room_side.excess);
        assert_eq!(
            room_side.rings[0],
            points(&[(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)])
        );
        // Its complement (an erosion): the chord runs along the tips.
        let complement = fill(&rings, &[Sign::Negative], 0.5, 1e-3, 1e-9);
        assert_eq!(complement.chords, 1);
        assert!(close(complement.excess), "{}", complement.excess);
        assert_eq!(
            complement.rings[0],
            points(&[
                (0.0, 0.0),
                (0.01, 0.01),
                (3.99, 0.01),
                (4.0, 0.0),
                (4.0, 3.0),
                (0.0, 3.0)
            ])
        );
        // A budget below the excess: no chord, the ring as it was.
        for side in [Sign::Positive, Sign::Negative] {
            let none = fill(&rings, &[side], 0.5, 5e-5, 1e-9);
            assert_eq!((none.chords, none.excess), (0, 0.0));
            assert_eq!(none.rings, rings);
        }
        // A smaller disc sees farther into the notches.
        let small = fill(&rings, &[Sign::Positive], 0.25, 1e-3, 1e-9);
        assert!((2e-4..2.001e-4).contains(&small.excess), "{}", small.excess);
        // A zero-area ring or no side: nothing filled.
        assert_eq!(fill(&rings, &[Sign::Zero], 0.5, 1e-3, 1e-9).chords, 0);
    }

    #[test]
    fn the_excess_is_the_gap_between_supports_or_the_depth() {
        // Three supports on the line 0.1 apart, valleys 0.05 deep between.
        let notch = points(&[
            (0.0, 0.0),
            (0.05, 0.05),
            (0.1, 0.0),
            (0.15, 0.05),
            (0.2, 0.0),
        ]);
        let e = excess(&notch, 1.0, 0.0).0.unwrap();
        let want = 0.1f64.powi(2) / 8.0;
        assert!((want..want * (1.0 + 1e-9)).contains(&e), "{e}");
        // Deeper than the disc: cut at its supports into two notches 0.1
        // wide, each within its slab, whose bound is less than the depth.
        let e = excess(&notch, 0.04, 0.0).0.unwrap();
        let want = (0.04f64.powi(2) + 0.05f64.powi(2)).sqrt() - 0.04;
        assert!((want..want * (1.0 + 1e-9)).contains(&e), "{e} {want}");
        // Deeper than the disc with no support between: the depth, `H`,
        // the smaller of it and the slab bound here (0.068).
        let wide = points(&[(0.0, 0.0), (0.1, 0.05), (0.2, 0.0)]);
        let e = excess(&wide, 0.04, 0.0).0.unwrap();
        assert!((0.05..0.05 * (1.0 + 1e-9)).contains(&e), "{e}");
        // With no support between, the depth bounds it.
        let deep = points(&[(0.0, 0.0), (0.1, 0.001), (0.2, 0.0)]);
        let e = excess(&deep, 1.0, 0.0).0.unwrap();
        assert!((0.001..0.001 * (1.0 + 1e-9)).contains(&e), "{e}");
    }

    #[test]
    fn a_ring_inside_the_notch_is_found() {
        let wall = room(1, 0.5);
        let island = points(&[(1.9, 0.1), (2.1, 0.1), (2.0, 0.2)]);
        let outside = points(&[(1.9, 1.1), (2.1, 1.1), (2.0, 1.2)]);
        let index_rings = vec![wall.clone(), island.clone()];
        let index = Index::new(&index_rings);
        let polygon = points(&[(0.0, 0.0), (2.0, 0.5), (4.0, 0.0)]);
        assert!(!encloses_none(0, &polygon, &index));
        let index_rings = vec![wall, outside];
        let index = Index::new(&index_rings);
        assert!(encloses_none(0, &polygon, &index));
    }

    #[test]
    fn a_refused_chord_gives_way_to_shorter_ones() {
        // An island of the set inside the first tooth of the room's wall:
        // the chord along all the valleys would hold it. Split at the
        // valley in the middle, again and again towards the island, it
        // gives way to a few chords along the valleys, and the first tooth
        // keeps its notch.
        let island = points(&[(0.009, 0.002), (0.011, 0.002), (0.01, 0.004)]);
        let rings = vec![room(200, 0.01), island.clone()];
        let filled = fill(&rings, &[Sign::Positive; 2], 0.5, 1e-3, 1e-9);
        assert!((2..=10).contains(&filled.chords), "{}", filled.chords);
        let ring = &filled.rings[0];
        assert_eq!(ring[..3], points(&[(0.0, 0.0), (0.01, 0.01), (0.02, 0.0)]));
        // Every other corner of the wall lies on its line.
        assert!(ring.len() < 20 && ring[3..ring.len() - 2].iter().all(|p| p.y == 0.0));
        assert_eq!(
            ring[ring.len() - 3..],
            points(&[(4.0, 0.0), (4.0, 3.0), (0.0, 3.0)])
        );
        assert_eq!(filled.rings[1], island);
    }

    #[test]
    fn a_chord_another_ring_crosses_is_not_used() {
        // An island of the set straddling the line through the valleys
        // under the tooth at 0.21: no chord may run along that line past
        // it, and that tooth keeps its notch.
        let island = points(&[(0.21, -0.001), (0.211, 0.0), (0.21, 0.001), (0.209, 0.0)]);
        let rings = vec![room(200, 0.01), island.clone()];
        let filled = fill(&rings, &[Sign::Positive; 2], 0.5, 1e-3, 1e-9);
        assert!(filled.chords >= 2, "{}", filled.chords);
        assert!(filled.rings[0].contains(&Point2::new(0.21, 0.01)));
        assert!(filled.rings[0].len() < 20, "{}", filled.rings[0].len());
        assert_eq!(filled.rings[1], island);
    }

    /// A room whose bottom wall has `teeth` needles of `depth`, their tips
    /// `spacing` apart: counter-clockwise, `teeth * spacing` wide.
    fn needle_room(teeth: usize, depth: f64, spacing: f64) -> Vec<Point2> {
        let width = teeth as f64 * spacing;
        let mut ring: Vec<Point2> = (0..=2 * teeth)
            .map(|k| {
                let x = width * k as f64 / (2 * teeth) as f64;
                Point2::new(x, if k % 2 == 1 { depth } else { 0.0 })
            })
            .collect();
        ring.extend([Point2::new(width, 3.0), Point2::new(0.0, 3.0)]);
        ring
    }

    #[test]
    fn a_needle_wall_within_the_disc_is_filled_with_the_gap_excess() {
        // Teeth 0.05 deep (within `t`), tips 2e-4 apart, a disc of 0.2: the
        // chord along the valleys is filled, its excess the tips' gap
        // bound, `g^2 / (8 t)` = 2.5e-8.
        let rings = vec![needle_room(1000, 0.05, 2e-4)];
        let f = fill(&rings, &[Sign::Positive], 0.2, 1e-3, 1e-9);
        assert_eq!(f.chords, 1);
        assert!(f.excess < 3e-8, "{}", f.excess);
        assert_eq!(f.rings[0].len(), 4);
    }

    /// #345's floor: a square of 3 m with `corners` corners, 0.5 mm teeth
    /// on the bottom and top.
    pub(super) fn floor(corners: usize) -> Vec<Point2> {
        let n = (corners / 2 - 1) as u32;
        let at = |k: u32| 3.0 * f64::from(k) / f64::from(n);
        let tooth = |k: u32| if k % 2 == 1 { 5e-4 } else { 0.0 };
        let mut p: Vec<Point2> = (0..=n).map(|k| Point2::new(at(k), tooth(k))).collect();
        p.extend((0..=n).map(|k| Point2::new(3.0 - at(k), 3.0 - tooth(k))));
        p
    }

    #[test]
    fn a_floors_corner_chord_leaves_no_wall_of_teeth() {
        // #345: the floor's erosion fills the complement's notches. The
        // proposal over the room's corner (deeper than the budget) is split
        // at the corner, and the chord left, from the corner's valley to a
        // tip or a valley of the wall, is trimmed to the tips; whichever
        // the parity of the teeth, the wall is one chord, not one per tooth.
        for corners in [2_000, 2_002, 2_004, 20_000, 20_002] {
            for t in [0.7, 0.745, 0.8] {
                let rings = vec![floor(corners)];
                let f = fill(&rings, &[Sign::Negative], t, 1e-3, 1e-9);
                let what = format!("{corners} corners, t {t}");
                assert!(f.chords <= 8, "{what}: {} chords", f.chords);
                assert!(f.rings[0].len() <= 16, "{what}: {}", f.rings[0].len());
                assert!(f.excess > 0.0 && f.excess <= 1e-3, "{what}: {}", f.excess);
            }
        }
    }

    #[test]
    fn a_needle_wall_deeper_than_the_disc_is_filled() {
        // #428: needles 0.25 and 0.5 deep, deeper than a disc of 0.2, their
        // tips 2e-4 apart. One chord along the valleys is proposed past the
        // disc, its notch cut at the valleys into needles, each bounded by
        // its slab: the excess is one needle's, not the wall's (2.5e-4).
        let t = 0.2_f64;
        let e_w = 1e-8 / ((t * t + 1e-8).sqrt() + t);
        let close = |e: f64| (e_w..e_w * (1.0 + 1e-9)).contains(&e);
        for depth in [0.25, 0.5] {
            let rings = vec![needle_room(100, depth, 2e-4)];
            let ring = &rings[0];
            let f = fill(&rings, &[Sign::Positive], t, 1e-3, 1e-9);
            assert_eq!(f.chords, 1, "{depth}");
            assert!(close(f.excess), "{depth}: {}", f.excess);
            assert_eq!(f.rings[0], vec![ring[0], ring[200], ring[201], ring[202]]);
            // The complement: one chord along the tips (a budget below
            // the room corners' chords).
            let f = fill(&rings, &[Sign::Negative], t, 1e-7, 1e-9);
            assert_eq!(f.chords, 1, "{depth}");
            assert!(close(f.excess), "{depth}: {}", f.excess);
            assert_eq!(
                f.rings[0],
                vec![ring[0], ring[1], ring[199], ring[200], ring[201], ring[202]]
            );
            // A budget below one needle's bound: nothing filled.
            let none = fill(&rings, &[Sign::Positive], t, 0.99 * e_w, 1e-9);
            assert_eq!((none.chords, none.excess), (0, 0.0));
            assert_eq!(none.rings, rings);
        }
    }

    /// A room whose bottom wall carries needles `(mouth, depth, lean)` in
    /// turn, each tip `lean` past the middle of its mouth.
    fn needles(wall: &[(f64, f64, f64)]) -> Vec<Point2> {
        let mut ring = vec![Point2::new(0.0, 0.0)];
        let mut x = 0.0;
        for &(mouth, depth, lean) in wall {
            ring.push(Point2::new(x + 0.5 * mouth + lean, depth));
            x += mouth;
            ring.push(Point2::new(x, 0.0));
        }
        ring.extend([Point2::new(x, 3.0), Point2::new(0.0, 3.0)]);
        ring
    }

    #[test]
    fn a_notch_deeper_than_the_disc_is_bounded_by_its_widest_piece() {
        let t = 0.2_f64;
        let slab = |g: f64| 0.25 * g * g / ((t * t + 0.25 * g * g).sqrt() + t);
        let near = |e: f64, want: f64| (want..want * (1.0 + 1e-9)).contains(&e);
        // 100 needles 2e-4 wide: one needle's slab bound.
        for depth in [0.25, 0.5] {
            let ring = needle_room(100, depth, 2e-4);
            let e = excess(&ring[..=200], t, 0.0).0.unwrap();
            assert!(near(e, slab(2e-4)), "{depth}: {e}");
        }
        // Mouths of 2e-4 and 0.12 in turn, 0.5 deep: the wider's.
        let wall = needles(&[
            (2e-4, 0.5, 0.0),
            (0.12, 0.5, 0.0),
            (2e-4, 0.5, 0.0),
            (0.12, 0.5, 0.0),
            (2e-4, 0.5, 0.0),
        ]);
        let e = excess(&wall[..=10], t, 0.0).0.unwrap();
        assert!(near(e, slab(0.12)), "{e}");
        // A piece leaning past its own mouth has no bound: neither has
        // the notch.
        let leaning = points(&[
            (0.0, 0.0),
            (1e-4, 0.5),
            (2e-4, 0.0),
            (5e-4, 0.5),
            (4e-4, 0.0),
        ]);
        assert_eq!(excess(&leaning, t, 0.0), (None, true));
    }

    #[test]
    fn an_overhang_in_a_shallow_piece_is_bounded_by_its_pieces() {
        // The first vertex overhangs the chord's start, but only in the
        // shallow piece up to the vertex on the chord; the second piece is
        // a needle in its slab. The whole notch has no bound, the pieces
        // do: the widest, the needle's.
        let t = 0.2_f64;
        let wall = points(&[
            (0.0, 0.0),
            (-1e-5, 0.01),
            (1e-4, 0.0),
            (2e-4, 0.5),
            (3e-4, 0.0),
        ]);
        assert_eq!(notch_bound(&wall, t), (None, true));
        let (e, deep) = excess(&wall, t, 0.0);
        assert!(deep);
        let want = 1e-8 / ((t * t + 1e-8).sqrt() + t);
        let e = e.unwrap();
        assert!((want..want * (1.0 + 1e-9)).contains(&e), "{e} {want}");
    }

    #[test]
    fn a_wall_of_leaning_teeth_within_the_disc_is_filled() {
        // Teeth 0.05 deep, within `t`, whose tips lean past their mouths:
        // not needles, so reached by the depth alone. A few chords along
        // the valleys, each with the gap bound, `g^2 / (8 t)` = 2.5e-8.
        let rings = vec![needles(&[(2e-4, 0.05, 1.5e-4); 100])];
        let f = fill(&rings, &[Sign::Positive], 0.2, 1e-3, 1e-9);
        assert!(
            f.chords >= 1 && f.rings[0].len() <= 12,
            "{} chords, {} corners",
            f.chords,
            f.rings[0].len()
        );
        assert!(
            (2.5e-8..2.5e-8 * (1.0 + 1e-6)).contains(&f.excess),
            "{}",
            f.excess
        );
    }

    #[test]
    fn a_needle_wall_over_the_budget_is_split_between_its_needles() {
        // Two walls of needles 0.25 deep with a shallow tooth 0.2 wide and
        // 0.01 deep between: the chord along all the valleys is over the
        // budget for the tooth alone (its gap bound, 0.01). It is split at
        // a valley, and each wall of needles is filled; the tooth stays.
        let mut wall = vec![(2e-4, 0.25, 0.0); 100];
        wall.push((0.2, 0.01, 0.0));
        wall.extend(vec![(2e-4, 0.25, 0.0); 100]);
        let rings = vec![needles(&wall)];
        let f = fill(&rings, &[Sign::Positive], 0.2, 1e-3, 1e-9);
        assert!(f.chords <= 8, "{} chords", f.chords);
        assert!(f.rings[0].len() <= 12, "{} corners", f.rings[0].len());
        assert!(f.rings[0].contains(&rings[0][201]));
        assert!(f.excess < 3e-8, "{}", f.excess);
    }

    /// `ring` turned about the origin.
    fn turned(ring: &[Point2], degrees: f64) -> Vec<Point2> {
        let (s, c) = degrees.to_radians().sin_cos();
        let turn = |p: &Point2| Point2::new(p.x * c - p.y * s, p.x * s + p.y * c);
        ring.iter().map(turn).collect()
    }

    #[test]
    fn a_needle_wall_with_valleys_a_little_off_a_line_is_filled() {
        // #483: the wall of 2,500 needles 0.25 deep, turned so that its valleys
        // are on a line only up to rounding, and with them written to a tenth of
        // a micrometre: a few chords, not hundreds of corners.
        let t = 0.2_f64;
        let slab = 1e-8 / ((t * t + 1e-8).sqrt() + t);
        for degrees in [30.0, 45.0, 113.0, 200.0] {
            let exact = turned(&needle_room(2_500, 0.25, 2e-4), degrees);
            let written: Vec<Point2> = exact
                .iter()
                .map(|p| Point2::new((p.x * 1e7).round() / 1e7, (p.y * 1e7).round() / 1e7))
                .collect();
            for (ring, off) in [(exact, 1e-13), (written, 2e-7)] {
                for side in [Sign::Positive, Sign::Negative] {
                    let f = fill(std::slice::from_ref(&ring), &[side], t, 1e-3, 1e-9);
                    let left = f.rings[0].len();
                    assert!(left <= 40, "{degrees}, {side:?}, {off}: {left} corners");
                    // One needle's bound and how far the valleys are off.
                    let most = if side == Sign::Positive {
                        slab * 1.02 + 2.0 * off
                    } else {
                        1e-3
                    };
                    assert!(f.excess <= most, "{degrees}, {side:?}: {}", f.excess);
                }
            }
        }
    }

    #[test]
    fn valleys_off_the_chord_are_joined_within_the_budget_only() {
        // Three needles 0.5 deep and 0.05 wide, their two inner valleys 1e-4 off
        // the chord.
        let t = 0.2_f64;
        let wall = points(&[
            (0.0, 0.0),
            (0.025, 0.5),
            (0.05, 1e-4),
            (0.075, 0.5),
            (0.1, 1e-4),
            (0.125, 0.5),
            (0.15, 0.0),
        ]);
        let whole = notch_bound(&wall, t).0.unwrap();
        let near = |e: Option<f64>, want: f64| (want..want * (1.0 + 1e-6)).contains(&e.unwrap());
        // The valleys' distance and the gap between them.
        let joined = joined_bound(&wall, t, 1e-4);
        assert!(near(joined, 1e-4 + 0.05 * 0.05 / (8.0 * t)), "{joined:?}");
        // The least of the bounds there are, a tenth of the whole notch's.
        assert_eq!(excess(&wall, t, 1e-4), (joined, true));
        assert!(joined.unwrap() < 0.15 * whole);
        // No valley near enough: the notch is one piece.
        assert!(joined_bound(&wall, t, 9e-5).unwrap() >= whole);
        assert_eq!(excess(&wall, t, 9e-5), (Some(whole), true));
        // The third needle leans back over the second valley, which is none to cut
        // at then: the gap is two mouths.
        let mut leaning = wall.clone();
        leaning[5].x = 0.09;
        let e = joined_bound(&leaning, t, 1e-4);
        assert!(near(e, 1e-4 + 0.1 * 0.1 / (8.0 * t)), "{e:?}");
        // One leaning past the chord's end leaves no bound.
        leaning[5].x = 0.16;
        assert_eq!(joined_bound(&leaning, t, 1e-4), None);
    }

    /// The bound of a joined notch against the discs it is about: a point within `t`
    /// of the notch, on its open side or in it, is within `t + e` of its boundary.
    #[test]
    fn the_joined_bound_holds_at_sampled_discs() {
        let mut state = 7u64;
        let mut unit = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as f64 / (1u64 << 31) as f64
        };
        let t = 0.2_f64;
        let (mut tight, mut tested) = (0.0_f64, 0);
        for _ in 0..300 {
            // Needles deeper than the disc, mouths up to 0.2, valleys up to 0.03 off.
            let count = 2 + (4.0 * unit()) as usize;
            let mut wall = vec![Point2::ZERO];
            let mut x = 0.0;
            for k in 0..count {
                let mouth = 0.01 + 0.19 * unit();
                wall.push(Point2::new(
                    x + mouth * (0.2 + 0.6 * unit()),
                    0.25 + 0.3 * unit(),
                ));
                x += mouth;
                let off = if k + 1 == count { 0.0 } else { 0.03 * unit() };
                wall.push(Point2::new(x, off));
            }
            let Some(e) = joined_bound(&wall, t, 0.03) else {
                continue;
            };
            let to_wall = |p: Point2| {
                let near = |w: &[Point2]| {
                    let d = w[1] - w[0];
                    let s = ((p - w[0]).dot(d) / d.dot(d)).clamp(0.0, 1.0);
                    (p - w[0] - d * s).length()
                };
                wall.windows(2).map(near).fold(f64::INFINITY, f64::min)
            };
            for _ in 0..4_000 {
                let n = Point2::new(x * unit(), 0.06 * unit());
                if n.y > 0.0 && !inside(&wall, n) {
                    continue;
                }
                let (r, a) = (t * unit().sqrt(), std::f64::consts::TAU * unit());
                let p = n + Point2::new(r * a.cos(), r * a.sin());
                if p.y > 0.0 && !inside(&wall, p) {
                    continue;
                }
                let d = to_wall(p);
                assert!(d <= t + e, "{p} is {d} from {wall:?}, over {e}");
                tight = tight.max((d - t) / e);
                tested += 1;
            }
        }
        assert!(tested > 100_000 && tight > 0.4, "{tested} tested, {tight}");
    }

    #[test]
    fn the_slab_bound_holds_for_a_needle_deeper_than_the_disc() {
        // One valley 0.05 deep, g = 2e-4, t = 0.2 (inside the disc): the
        // slab bound, (g^2 / 4) / (sqrt(t^2 + g^2 / 4) + t).
        let t = 0.2_f64;
        let needle = points(&[(0.0, 0.0), (1e-4, 0.05), (2e-4, 0.0)]);
        let want = 1e-8 / ((t * t + 1e-8).sqrt() + t);
        let e = excess(&needle, t, 0.0).0.unwrap();
        assert!((want..want * (1.0 + 1e-9)).contains(&e), "{e} {want}");
        // Deeper than the disc, inside the slab: bounded by the slab, not
        // refused (`H` = 0.5 is the larger).
        let deep = points(&[(0.0, 0.0), (1e-4, 0.5), (2e-4, 0.0)]);
        let e = excess(&deep, t, 0.0).0.unwrap();
        assert!((want..want * (1.0 + 1e-9)).contains(&e), "{e} {want}");
        // An overhang past the chord's end, deeper than the disc: refused.
        let overhang = points(&[(0.0, 0.0), (-1e-4, 0.5), (2e-4, 0.0)]);
        assert!(excess(&overhang, t, 0.0).0.is_none());
    }
}

#[cfg(test)]
mod diagnosis {
    //! #345: how the fast fill fares on a floor with sub-budget teeth, and
    //! what it leaves. Run with
    //! `cargo test -p axiolid-overlay --release --lib -- --ignored --nocapture diagnosis`.
    use super::tests::floor;
    use super::*;

    #[test]
    #[ignore = "diagnosis for #345, prints"]
    fn the_floor_with_sub_budget_teeth() {
        for corners in [2_000, 50_000, 100_000, 200_000] {
            for (what, side) in [("erosion", Sign::Negative), ("dilation", Sign::Positive)] {
                for r in [1.4_f64, 1.49, 1.6] {
                    // `t` is half the radius; the budget 1 mm.
                    let rings = vec![floor(corners)];
                    let f = fill(&rings, &[side], 0.5 * r, 1e-3, 1e-9);
                    println!(
                        "{corners} corners, r {r}, {what}: {} chords, ring {} corners, excess {:.1e}",
                        f.chords,
                        f.rings[0].len(),
                        f.excess
                    );
                }
            }
        }
    }
}
