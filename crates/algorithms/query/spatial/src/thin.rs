//! Thinning a point set over a grid (#495).
//!
//! A scan has far more points where the scanner stood than where it looked. A
//! grid evens that out: space is cut into cells of one size and each cell keeps
//! one of its points, the one nearest its centre. The points kept are input
//! points, never averages, so whatever they were measured at is still true of
//! them.
//!
//! The grid stands at whole multiples of its spacing from the origin, not at the
//! points' own corner: the same place is thinned alike in overlapping tiles, and
//! a point added far away changes nothing here. Two points kept in neighbouring
//! cells may lie closer to each other than the spacing; the spacing bounds how
//! many are kept, not how near they are.
//!
//! Every comparison is of values computed the same way from the same input and
//! ties go to the lower index, so the result is deterministic and does not
//! depend on the platform.

use std::collections::HashMap;

use axiolid_core::{Point3, Scalar};

/// What the cells of a grid divide.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ThinGrid {
    /// Squares of the XY plane, each a column through all heights: for ground
    /// that has one height at a place.
    Plan,
    /// Cubes.
    Space,
}

/// Why a point set was not thinned.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ThinError {
    /// There are no points.
    NoPoints,
    /// The spacing is not finite and positive.
    InvalidSpacing,
    /// Fewer points may be kept than the coarsest grid has cells: the points lie
    /// on several sides of the origin, where every grid has a line, or none may
    /// be kept at all.
    CountTooSmall {
        /// The cells of the coarsest grid, the least count that can be met.
        cells: usize,
    },
    /// A point is not finite.
    NonFinitePoint {
        /// Its index.
        index: usize,
    },
    /// The spacing is so fine for a point's coordinates that a cell is no more
    /// than their rounding: beyond `2^52` cells from the origin.
    SpacingTooFine {
        /// The point's index.
        index: usize,
    },
}

impl core::fmt::Display for ThinError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoPoints => f.write_str("there are no points to thin"),
            Self::InvalidSpacing => f.write_str("grid spacing must be finite and positive"),
            Self::CountTooSmall { cells } => {
                write!(f, "no grid keeps fewer than {cells} of these points")
            }
            Self::NonFinitePoint { index } => write!(f, "point {index} is not finite"),
            Self::SpacingTooFine { index } => write!(
                f,
                "the grid spacing is within the rounding of point {index}'s coordinates"
            ),
        }
    }
}

impl core::error::Error for ThinError {}

/// The points a grid kept.
#[derive(Debug, Clone, PartialEq)]
pub struct Thinned {
    kept: Vec<usize>,
    spacing: Scalar,
}

impl Thinned {
    /// The indices of the points kept, ascending.
    #[must_use]
    pub fn kept(&self) -> &[usize] {
        &self.kept
    }

    /// The spacing the points were kept at: the one asked for, or a wider one
    /// that the count allowed took ([`thin_points`]).
    #[must_use]
    pub const fn spacing(&self) -> Scalar {
        self.spacing
    }
}

/// One point for each cell of a grid of `spacing` that has any, at most
/// `max_count` of them (see the [module documentation](self)).
///
/// Where more cells than `max_count` are occupied the grid is widened until they
/// fit, by the least factor of the form `2^(k/8)`, so by less than a tenth more
/// than it had to be; [`Thinned::spacing`] says what it came to.
///
/// # Errors
///
/// [`ThinError`] for no points, a point that is not finite, a spacing that is
/// not finite and positive or finer than a point's coordinates resolve, or a
/// count no grid meets.
pub fn thin_points(
    points: &[Point3],
    grid: ThinGrid,
    spacing: Scalar,
    max_count: usize,
) -> Result<Thinned, ThinError> {
    if !(spacing.is_finite() && spacing > 0.0) {
        return Err(ThinError::InvalidSpacing);
    }
    if points.is_empty() {
        return Err(ThinError::NoPoints);
    }
    if let Some(index) = points.iter().position(|p| !p.is_finite()) {
        return Err(ThinError::NonFinitePoint { index });
    }
    // Past this every point is in a cell at the origin, and no wider grid merges
    // those.
    let reach = points
        .iter()
        .fold(0.0, |m: Scalar, p| m.max(p.abs().max_element()));
    let widened = |k: u32| spacing * 2.0_f64.powf(Scalar::from(k) / 8.0);
    let at = |k: u32| occupied(points, grid, widened(k));
    // The spacing asked for is judged as it is; a wider one is never finer.
    let first = at(0)?;
    if first.len() <= max_count {
        return Ok(chosen(first, spacing));
    }
    // Double until the cells fit, then the least step that does: a wider grid of
    // another size may hold a cell more here and there, so the steps between are
    // tried from the finer end.
    let mut over = 0;
    let mut under = 8;
    loop {
        let cells = at(under)?.len();
        if cells <= max_count {
            break;
        }
        if widened(under) > reach {
            return Err(ThinError::CountTooSmall { cells });
        }
        over = under;
        under += 8;
    }
    for k in over + 1..under {
        let cells = at(k)?;
        if cells.len() <= max_count {
            return Ok(chosen(cells, widened(k)));
        }
    }
    Ok(chosen(at(under)?, widened(under)))
}

type Cells = HashMap<[i64; 3], (Scalar, usize)>;

fn chosen(cells: Cells, spacing: Scalar) -> Thinned {
    let mut kept: Vec<usize> = cells.into_values().map(|(_, index)| index).collect();
    kept.sort_unstable();
    Thinned { kept, spacing }
}

/// The point nearest its centre in each occupied cell, with its squared distance
/// from it in cells.
fn occupied(points: &[Point3], grid: ThinGrid, spacing: Scalar) -> Result<Cells, ThinError> {
    const RESOLVED: Scalar = (1_u64 << 52) as Scalar;
    let mut cells = Cells::new();
    for (index, p) in points.iter().enumerate() {
        let mut key = [0_i64; 3];
        let mut off = 0.0;
        let axes = match grid {
            ThinGrid::Plan => 2,
            ThinGrid::Space => 3,
        };
        for (k, x) in [p.x, p.y, p.z].into_iter().take(axes).enumerate() {
            let along = x / spacing;
            if along.is_nan() || along.abs() >= RESOLVED {
                return Err(ThinError::SpacingTooFine { index });
            }
            let cell = along.floor();
            key[k] = cell as i64;
            let from_centre = along - cell - 0.5;
            off += from_centre * from_centre;
        }
        cells
            .entry(key)
            .and_modify(|best| {
                if off < best.0 {
                    *best = (off, index);
                }
            })
            .or_insert((off, index));
    }
    Ok(cells)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: Scalar, y: Scalar, z: Scalar) -> Point3 {
        Point3::new(x, y, z)
    }

    fn scan(n: usize) -> Vec<Point3> {
        let mut s = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as Scalar / (1_u64 << 53) as Scalar
        };
        // Denser towards the origin, as about a scanner.
        (0..n)
            .map(|_| {
                let (r, t) = (30.0 * next().powi(2), 6.3 * next());
                p(r * t.cos(), r * t.sin(), 3.0 * next())
            })
            .collect()
    }

    #[test]
    fn each_cell_keeps_the_point_nearest_its_centre() {
        let points = [
            p(0.1, 0.1, 0.0),
            p(0.45, 0.55, 9.0),
            p(0.6, 0.6, 0.0),
            p(-0.5, 0.5, 0.0),
            p(-0.5, 0.5, 1.0),
            p(1.0, 0.0, 0.0),
        ];
        let plan = thin_points(&points, ThinGrid::Plan, 1.0, 100).unwrap();
        // The cell [-1, 0) has two as near: the first. A cell holds its lower
        // sides.
        assert_eq!(plan.kept(), [1, 3, 5]);
        assert_eq!(plan.spacing(), 1.0);
        let space = thin_points(&points, ThinGrid::Space, 1.0, 100).unwrap();
        assert_eq!(space.kept(), [1, 2, 3, 4, 5]);
    }

    #[test]
    fn every_point_shares_a_cell_with_one_kept_and_no_two_do() {
        let points = scan(20_000);
        for grid in [ThinGrid::Plan, ThinGrid::Space] {
            let thin = thin_points(&points, grid, 0.5, usize::MAX).unwrap();
            let key = |q: Point3| {
                let z = if grid == ThinGrid::Space { q.z } else { 0.0 };
                [q.x, q.y, z].map(|x| (x / 0.5).floor() as i64)
            };
            let mut kept: Vec<_> = thin.kept().iter().map(|&i| key(points[i])).collect();
            let count = kept.len();
            kept.sort_unstable();
            kept.dedup();
            assert_eq!(kept.len(), count);
            assert!(points.iter().all(|&q| kept.binary_search(&key(q)).is_ok()));
            assert!(count < points.len());
        }
    }

    /// A tile of a scan is thinned as the whole is there, wherever its own
    /// corner lies.
    #[test]
    fn a_tile_is_thinned_as_the_whole() {
        let points = scan(20_000);
        let within = |q: &Point3| (2.0..9.0).contains(&q.x) && (-4.0..5.0).contains(&q.y);
        let whole = thin_points(&points, ThinGrid::Plan, 0.5, usize::MAX).unwrap();
        let there: Vec<Point3> = whole
            .kept()
            .iter()
            .map(|&i| points[i])
            .filter(within)
            .collect();
        let tile: Vec<Point3> = points.iter().copied().filter(within).collect();
        let own = thin_points(&tile, ThinGrid::Plan, 0.5, usize::MAX).unwrap();
        let own: Vec<Point3> = own.kept().iter().map(|&i| tile[i]).collect();
        assert_eq!(own, there);
    }

    #[test]
    fn a_count_widens_the_grid_no_more_than_it_must() {
        let points = scan(20_000);
        let free = thin_points(&points, ThinGrid::Plan, 0.2, usize::MAX).unwrap();
        for max in [free.kept().len(), 5_000, 1_000, 37, 4] {
            let thin = thin_points(&points, ThinGrid::Plan, 0.2, max).unwrap();
            assert!(!thin.kept().is_empty() && thin.kept().len() <= max);
            if max == free.kept().len() {
                assert_eq!(thin, free);
                continue;
            }
            // One step finer does not fit.
            let finer = thin.spacing() / 2.0_f64.powf(1.0 / 8.0);
            let finer = thin_points(&points, ThinGrid::Plan, finer, usize::MAX).unwrap();
            assert!(finer.kept().len() > max, "{max}: {}", finer.kept().len());
            // What it says is what it did.
            let again = thin_points(&points, ThinGrid::Plan, thin.spacing(), max).unwrap();
            assert_eq!(again, thin);
            let all = thin_points(&points, ThinGrid::Plan, thin.spacing(), usize::MAX).unwrap();
            assert_eq!(all, thin);
        }
    }

    #[test]
    fn degenerate_input_is_refused_by_name() {
        let points = [p(0.0, 0.0, 0.0), p(5.6e6, 0.0, Scalar::NAN)];
        let thin =
            |points: &[Point3], spacing, max| thin_points(points, ThinGrid::Plan, spacing, max);
        assert_eq!(thin(&[], 1.0, 1), Err(ThinError::NoPoints));
        assert_eq!(
            thin(&points, 1.0, 9),
            Err(ThinError::NonFinitePoint { index: 1 })
        );
        for spacing in [0.0, -1.0, Scalar::NAN, Scalar::INFINITY] {
            assert_eq!(
                thin(&points[..1], spacing, 9),
                Err(ThinError::InvalidSpacing)
            );
        }
        assert_eq!(
            thin(&points[..1], 1.0, 0),
            Err(ThinError::CountTooSmall { cells: 1 })
        );
        // On both sides of the origin a grid always has two cells.
        let astride = [p(-1.0, 3.0, 0.0), p(1.0, 3.0, 0.0)];
        assert_eq!(
            thin(&astride, 1.0, 1),
            Err(ThinError::CountTooSmall { cells: 2 })
        );
        let far = [p(0.0, 0.0, 0.0), p(5.6e6, 0.0, 0.0)];
        assert_eq!(
            thin(&far, 1e-10, 9),
            Err(ThinError::SpacingTooFine { index: 1 })
        );
        assert!(thin(&far, 1e-8, 9).is_ok());
    }
}
