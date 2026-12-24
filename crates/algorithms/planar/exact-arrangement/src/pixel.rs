//! Snap rounding of segments that may cross, to pixels of a size given (#135).
//!
//! The plane is cut into square pixels of side `p` about the multiples of `p`, each holding its
//! left and bottom side. A pixel is *hot* where a segment ends or two cross in it, and a segment
//! becomes the polyline through the centres of the hot pixels it meets, in the order it meets them
//! (Hobby 1999; Guibas and Marimont 1998). Then, exactly:
//!
//! - no polyline strays farther than half a pixel in either coordinate from its segment;
//! - two polylines meet only in vertices of both, or run together from vertex to vertex;
//! - none crosses to the other side of a centre it passed on one side of.
//!
//! A centre may still lie in a pixel another polyline passes near its middle, so rounding a result
//! again can bend it further (Halperin and Packer 2002 round until nothing does).
//!
//! What crosses and which pixels a segment meets is decided on exact points, so a polyline depends
//! on the segments and the size alone. The centres are whole multiples of `p`, given as whole
//! numbers: `p` times one is rounded, unless `p` is a power of two.
//!
//! [`snap_round`](crate::snap_round) rounds to the `f64` numbers themselves, as fine as they are,
//! and takes segments that meet at their ends only.

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult, Sign};
use axiolid_core::Point2;
use axiolid_exact::{Arith, Dyadic};

use crate::arrangement::{arrange, sort_exact, PairBudget, Segment};
use crate::points::{inconsistent, ExactPoints, PointId};
use crate::ratio::round_ratio;
use crate::snap::{compare_params, exact, meets, Cell, Param};

/// Whole numbers up to this many pixels from the origin are exact.
const FARTHEST: f64 = 4_503_599_627_370_496.0;

/// Segments as polylines over pixels.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PixelSnapped {
    /// Per segment the centres its polyline runs through, as multiples of the pixel's side, from
    /// its first end to its second: one centre where it lies in one pixel.
    pub polylines: Vec<Vec<[i64; 2]>>,
    /// The hot pixels, ascending.
    pub hot: Vec<[i64; 2]>,
}

/// Round `segments` to pixels of side `pixel`.
///
/// Every pair of segments and of a segment and a hot pixel that is examined counts against `budget`,
/// and crossings and pixels against the memory `options` allow.
///
/// ```
/// use axiolid_contracts::ExecutionOptions;
/// use axiolid_core::{Point2, Tolerance};
/// use axiolid_exact_arrangement::{snap_to_pixels, PairBudget};
///
/// // Two that cross at (2, 0.8): in the pixel of (2, 1), which both now run through.
/// let cross = [
///     [Point2::new(0.0, 0.0), Point2::new(5.0, 2.0)],
///     [Point2::new(2.0, 3.0), Point2::new(2.0, -1.0)],
/// ];
/// let options = ExecutionOptions::new(Tolerance::METRE);
/// let mut budget = PairBudget::new(100, "pairs");
/// let found = snap_to_pixels(&cross, 1.0, &mut budget, &options)?;
/// assert_eq!(found.polylines[0], [[0, 0], [2, 1], [5, 2]]);
/// assert_eq!(found.polylines[1], [[2, 3], [2, 1], [2, -1]]);
/// # Ok::<(), axiolid_contracts::GeomError>(())
/// ```
///
/// # Errors
///
/// Refuses a size that is not finite and positive, an end that is not finite or more than `2^52`
/// pixels from the origin, and what does not fit the budgets.
pub fn snap_to_pixels(
    segments: &[[Point2; 2]],
    pixel: f64,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> GeomResult<PixelSnapped> {
    if !(pixel.is_finite() && pixel >= f64::MIN_POSITIVE) {
        return Err(GeomError::InvalidInput(
            "a pixel's side must be finite and positive".into(),
        ));
    }
    for end in segments.iter().flatten() {
        let far = end.abs().max_element() / pixel;
        if !end.is_finite() || far >= FARTHEST {
            return Err(GeomError::InvalidInput(
                "a segment ends beyond the pixels that can be counted".into(),
            ));
        }
    }
    let side = exact(pixel)?;
    let mut points = ExactPoints::new();
    let mut ends: Vec<[PointId; 2]> = Vec::with_capacity(segments.len());
    for [a, b] in segments {
        ends.push([points.push_flat(*a)?, points.push_flat(*b)?]);
    }
    // Where they end and cross. One without a length is only its ends.
    let long: Vec<Segment> = ends
        .iter()
        .zip(segments)
        .filter(|(_, [a, b])| a != b)
        .map(|(&ends, _)| Segment { ends })
        .collect();
    let crossed = arrange(&mut points, &long, budget, 0, options)?;
    let mut hot = Vec::new();
    for id in crossed
        .vertices
        .iter()
        .map(|v| v.point)
        .chain(ends.iter().flatten().copied())
    {
        hot.push(pixel_of(points.exact(id), &side)?);
    }
    hot.sort_unstable();
    hot.dedup();
    let cells: Vec<Cell> = hot
        .iter()
        .map(|&at| cell(at, &side, pixel))
        .collect::<GeomResult<_>>()?;

    let mut polylines = Vec::with_capacity(segments.len());
    for &[from, to] in &ends {
        options.check_cancelled()?;
        let (a, b) = (points.bounds(from), points.bounds(to));
        let reach = [
            a[0].min(b[0]),
            a[1].min(b[1]),
            a[2].max(b[2]),
            a[3].max(b[3]),
        ];
        let first = cells.partition_point(|c| c.reach[2] < reach[0]);
        let mut found: Vec<(usize, Param)> = Vec::new();
        for (index, candidate) in cells.iter().enumerate().skip(first) {
            if candidate.reach[0] > reach[2] {
                break;
            }
            if candidate.reach[3] < reach[1] || candidate.reach[1] > reach[3] {
                continue;
            }
            budget.count()?;
            if let Some(param) = meets(points.exact(from), points.exact(to), candidate)? {
                found.push((index, param));
            }
        }
        let mut order: Vec<usize> = (0..found.len()).collect();
        // Pixels are apart, so no two are met at one parameter.
        sort_exact(&mut order, |l, r| compare_params(&found[l].1, &found[r].1))?;
        polylines.push(order.iter().map(|&k| hot[found[k].0]).collect());
    }
    Ok(PixelSnapped { polylines, hot })
}

/// The pixel a point lies in, as the multiples of `side` at its centre.
fn pixel_of(point: &[Dyadic; 3], side: &Dyadic) -> GeomResult<[i64; 2]> {
    let half = exact(0.5)?;
    let mut at = [0; 2];
    let width = point[2].mul(side);
    for (axis, at) in at.iter_mut().enumerate() {
        let near = round_ratio(&point[axis], &width).ok_or_else(inconsistent)?;
        // One of the three about the rounded quotient holds it.
        let about = near.round();
        let mut held = None;
        for k in [about - 1.0, about, about + 1.0] {
            // At or past the pixel's near side, `(k - 1/2) side`, and the last such.
            let side_at = exact(k)?.sub(&half).mul(&width);
            let past = point[axis].sub(&side_at).sign().ok_or_else(inconsistent)?;
            if past != Sign::Negative {
                held = Some(k);
            }
        }
        *at = held.ok_or_else(inconsistent)? as i64;
    }
    Ok(at)
}

fn cell(at: [i64; 2], side: &Dyadic, pixel: f64) -> GeomResult<Cell> {
    let half = exact(0.5)?;
    let bound = |k: i64, up: bool| -> GeomResult<Dyadic> {
        let k = exact(k as f64)?;
        let k = if up { k.add(&half) } else { k.sub(&half) };
        Ok(k.mul(side))
    };
    let center = Point2::new(at[0] as f64 * pixel, at[1] as f64 * pixel);
    // Wider than the pixel by more than the centre was rounded.
    let wide = pixel + center.abs().max_element() * 4.0 * f64::EPSILON;
    Ok(Cell {
        center,
        lo: [bound(at[0], false)?, bound(at[1], false)?],
        hi: [bound(at[0], true)?, bound(at[1], true)?],
        closed: [[true, false]; 2],
        half_width: 0.5 * pixel,
        reach: [
            center.x - wide,
            center.y - wide,
            center.x + wide,
            center.y + wide,
        ],
    })
}
