//! What a scanned point set says of the surface it lies on (#133): normals, which way they face,
//! points that belong to nothing, and noise.
//!
//! Each question is asked of a point's `neighbours` nearest points, itself among them. Few follow
//! the surface closely and are led astray by noise; many the other way round. Eight to thirty are
//! usual. The answers are estimates, and say what they rest on.
//!
//! - [`estimate_normals`]: across the plane nearest the neighbours (Hoppe et al. 1992), with how far
//!   from flat they are. A point whose neighbours lie on a line has none.
//! - [`orient_normals`]: from point to neighbour, over the pairs whose normals differ least first
//!   (Hoppe's spanning tree), so that a turn is passed on where the surface is flat and not across
//!   an edge. Each connected part is turned as a whole, its highest point facing up.
//! - [`outliers`]: points farther from their neighbours, on the mean, than the set's points are by
//!   a number of standard deviations.
//! - [`smooth_points`]: each point onto the plane nearest its neighbours.

use axiolid_core::{Point3, Scalar, Vec3};

use crate::points::{PointHit, PointIndex};
use crate::principal::{of_finite, PrincipalAxes};

/// Why a scan was not read.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ScanError {
    /// Fewer neighbours asked for than the question needs.
    TooFewNeighbours {
        /// How many it needs.
        needed: usize,
    },
    /// There are fewer points than neighbours asked for.
    TooFewPoints {
        /// How many there are.
        points: usize,
    },
    /// A point is not finite.
    NonFinitePoint {
        /// Its index.
        index: usize,
    },
    /// There are not as many normals as points.
    NormalCount {
        /// How many there are.
        normals: usize,
    },
    /// The number of deviations is not finite or is negative.
    InvalidDeviations,
}

impl core::fmt::Display for ScanError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::TooFewNeighbours { needed } => {
                write!(f, "at least {needed} neighbours are needed")
            }
            Self::TooFewPoints { points } => {
                write!(f, "{points} points have fewer neighbours than asked for")
            }
            Self::NonFinitePoint { index } => write!(f, "point {index} is not finite"),
            Self::NormalCount { normals } => {
                write!(f, "{normals} normals are not one for each point")
            }
            Self::InvalidDeviations => {
                f.write_str("the number of deviations must be finite and not negative")
            }
        }
    }
}

impl core::error::Error for ScanError {}

/// The points' neighbours, asked for one after the other.
struct Neighbours<'a> {
    points: &'a [Point3],
    index: PointIndex,
    count: usize,
    found: Vec<PointHit>,
}

impl<'a> Neighbours<'a> {
    fn new(points: &'a [Point3], count: usize, needed: usize) -> Result<Self, ScanError> {
        if count < needed {
            return Err(ScanError::TooFewNeighbours { needed });
        }
        if points.len() < count {
            return Err(ScanError::TooFewPoints {
                points: points.len(),
            });
        }
        if let Some(index) = points.iter().position(|p| !p.is_finite()) {
            return Err(ScanError::NonFinitePoint { index });
        }
        Ok(Self {
            points,
            index: PointIndex::build(points),
            count,
            found: Vec::with_capacity(count),
        })
    }

    fn of(&mut self, k: usize) -> &[PointHit] {
        self.index
            .nearest_into(self.points[k], self.count, &mut self.found)
            .expect("the point is finite");
        &self.found
    }

    fn axes(&mut self, k: usize) -> PrincipalAxes {
        let points = self.points;
        let found = self.of(k);
        of_finite(found.iter().map(|hit| points[hit.index]), found.len())
    }
}

/// A point's normal, as its neighbours have it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScanNormal {
    /// Of unit length, to either side of the surface.
    pub direction: Vec3,
    /// The share of the neighbours' spread that lies along the normal: zero on a plane, a third
    /// where they lie as thickly as widely and the normal says nothing.
    pub variation: Scalar,
}

/// A normal for each point, across the plane nearest its `neighbours` nearest points; `None` where
/// they lie on a line or in one place.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_spatial::estimate_normals;
///
/// // A level grid.
/// let points: Vec<Point3> = (0..25)
///     .map(|k| Point3::new(f64::from(k % 5), f64::from(k / 5), 2.0))
///     .collect();
/// for normal in estimate_normals(&points, 6)? {
///     let normal = normal.expect("a grid is no line");
///     assert!((normal.direction.z.abs() - 1.0).abs() < 1e-15 && normal.variation == 0.0);
/// }
/// # Ok::<(), axiolid_spatial::ScanError>(())
/// ```
///
/// # Errors
///
/// [`ScanError`] for fewer than three neighbours, fewer points than that, and one that is not finite.
pub fn estimate_normals(
    points: &[Point3],
    neighbours: usize,
) -> Result<Vec<Option<ScanNormal>>, ScanError> {
    let mut near = Neighbours::new(points, neighbours, 3)?;
    let normals = (0..points.len()).map(|k| {
        let found = near.axes(k);
        let [a, b, c] = found.variances;
        (b > 1e-10 * a).then(|| ScanNormal {
            direction: found.axes[2],
            variation: c / (a + b + c),
        })
    });
    Ok(normals.collect())
}

/// Turn the normals of a scan so that neighbours face alike, and say how many parts it has that no
/// neighbour joins. The normals keep their directions but for the sign; a point without one passes
/// nothing on.
///
/// Of each part the highest point faces up, which is out of a closed surface.
///
/// # Errors
///
/// [`ScanError`] for a number of normals other than of points, fewer than two neighbours, fewer points
/// than that, and a point that is not finite.
pub fn orient_normals(
    points: &[Point3],
    normals: &mut [Option<ScanNormal>],
    neighbours: usize,
) -> Result<usize, ScanError> {
    if normals.len() != points.len() {
        return Err(ScanError::NormalCount {
            normals: normals.len(),
        });
    }
    let mut near = Neighbours::new(points, neighbours, 2)?;
    // Pairs of neighbours by how far their normals are from alike.
    let mut pairs: Vec<(Scalar, usize, usize)> = Vec::new();
    for k in 0..points.len() {
        let Some(own) = normals[k] else { continue };
        for hit in near.of(k) {
            let Some(other) = normals[hit.index] else {
                continue;
            };
            if hit.index != k {
                let apart = 1.0 - own.direction.dot(other.direction).abs();
                pairs.push((apart, k.min(hit.index), k.max(hit.index)));
            }
        }
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    // Joined parts, each point with whether it is turned against its parent.
    let mut parent: Vec<(usize, bool)> = (0..points.len()).map(|k| (k, false)).collect();
    fn root(parent: &mut [(usize, bool)], k: usize) -> (usize, bool) {
        let (mut at, mut turned) = (k, false);
        while parent[at].0 != at {
            turned ^= parent[at].1;
            at = parent[at].0;
        }
        // Point the way straight there.
        let (mut from, mut left) = (k, turned);
        while parent[from].0 != from {
            let (next, by) = parent[from];
            parent[from] = (at, left);
            left ^= by;
            from = next;
        }
        (at, turned)
    }
    for (_, a, b) in pairs {
        let ((x, turned_a), (y, turned_b)) = (root(&mut parent, a), root(&mut parent, b));
        if x != y {
            let along = |k: usize| normals[k].map_or(Vec3::ZERO, |n| n.direction);
            let opposite = along(a).dot(along(b)) < 0.0;
            parent[y.max(x)] = (x.min(y), turned_a ^ turned_b ^ opposite);
        }
    }
    // Per part its highest point, the first of equals.
    let mut top: Vec<Option<usize>> = vec![None; points.len()];
    let found: Vec<(usize, bool)> = (0..points.len()).map(|k| root(&mut parent, k)).collect();
    for k in (0..points.len()).filter(|&k| normals[k].is_some()) {
        let best = &mut top[found[k].0];
        if best.is_none_or(|b| points[k].z > points[b].z) {
            *best = Some(k);
        }
    }
    let up: Vec<bool> = top
        .iter()
        .map(|top| {
            top.is_some_and(|k| {
                let z = normals[k].map_or(0.0, |n| n.direction.z);
                (z < 0.0) != found[k].1
            })
        })
        .collect();
    for (k, normal) in normals.iter_mut().enumerate() {
        if let Some(normal) = normal {
            if found[k].1 != up[found[k].0] {
                normal.direction = -normal.direction;
            }
        }
    }
    Ok(top.iter().flatten().count())
}

/// The points, ascending, whose mean distance to their `neighbours` nearest points is more than
/// `deviations` standard deviations above the mean of all points' (Rusu et al. 2008).
///
/// Far outliers raise the deviation they are held against, so a second pass over what is left may find
/// more.
///
/// # Errors
///
/// [`ScanError`] for fewer than two neighbours, fewer points than that, a point that is not finite, and
/// deviations that are not finite or negative.
pub fn outliers(
    points: &[Point3],
    neighbours: usize,
    deviations: Scalar,
) -> Result<Vec<usize>, ScanError> {
    if !(deviations.is_finite() && deviations >= 0.0) {
        return Err(ScanError::InvalidDeviations);
    }
    let mut near = Neighbours::new(points, neighbours, 2)?;
    // The first neighbour is the point itself, or one in its place.
    let others = (neighbours - 1) as Scalar;
    let far: Vec<Scalar> = (0..points.len())
        .map(|k| near.of(k).iter().map(|hit| hit.distance / others).sum())
        .collect();
    let share = 1.0 / points.len() as Scalar;
    let mean: Scalar = far.iter().map(|d| d * share).sum();
    let spread: Scalar = far.iter().map(|d| (d - mean).powi(2) * share).sum();
    let limit = mean + deviations * spread.sqrt();
    Ok((0..points.len()).filter(|&k| far[k] > limit).collect())
}

/// Each point moved onto the plane nearest its `neighbours` nearest points, along that plane's
/// normal, and the farthest any was moved. One whose neighbours have no plane stays.
///
/// Noise across the surface shrinks to about its size over the root of the neighbours, and a surface
/// of curvature `k` sinks by about `k r^2 / 4` for neighbours within `r`.
///
/// # Errors
///
/// As [`estimate_normals`].
pub fn smooth_points(
    points: &[Point3],
    neighbours: usize,
) -> Result<(Vec<Point3>, Scalar), ScanError> {
    let mut near = Neighbours::new(points, neighbours, 3)?;
    let mut farthest = 0.0_f64;
    let moved = (0..points.len()).map(|k| {
        let found = near.axes(k);
        let [a, b, _] = found.variances;
        if b <= 1e-10 * a {
            return points[k];
        }
        let off = (points[k] - found.centre).dot(found.axes[2]);
        farthest = farthest.max(off.abs());
        points[k] - found.axes[2] * off
    });
    let moved = moved.collect();
    Ok((moved, farthest))
}
