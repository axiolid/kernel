//! The regular triangulation of points with weights.

use std::collections::HashMap;
use std::fmt;

use axiolid_core::Point3;

use crate::delaunay::{check_point, key, Delaunay3, Delaunay3Error, Tetrahedra};

/// Why weighted points were refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Regular3Error {
    /// The points were refused.
    Points(Delaunay3Error),
    /// There are more points than weights, or fewer.
    WeightCount {
        /// The weights given.
        weights: usize,
    },
    /// A weight is NaN or infinite.
    NonFiniteWeight {
        /// Its point.
        index: usize,
    },
}

impl fmt::Display for Regular3Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Points(error) => error.fmt(f),
            Self::WeightCount { weights } => write!(f, "{weights} weights are not one per point"),
            Self::NonFiniteWeight { index } => {
                write!(f, "the weight of point {index} is not finite")
            }
        }
    }
}

impl std::error::Error for Regular3Error {}

impl From<Delaunay3Error> for Regular3Error {
    fn from(error: Delaunay3Error) -> Self {
        Self::Points(error)
    }
}

/// The regular triangulation of points with weights in space.
///
/// A point `p` of weight `w` stands for a ball of squared radius `w`, and a tetrahedron has one
/// sphere square to its four. No other point's ball cuts that sphere deeper than square: with equal
/// weights that is the Delaunay triangulation. It is the dual of the power diagram, which gives each
/// point the places whose `|x - p|^2 - w` is least for it. A point whose share of space is empty is
/// *hidden*, and no corner of a tetrahedron.
///
/// Every decision is exact, and ties go by the same symbolic perturbation as [`Delaunay3`]'s, so the
/// result depends on the points and weights alone and not on their order.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_tetrahedralize::Regular3;
///
/// let points = [
///     [0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0],
///     [1.0, 1.0, 1.0],
/// ]
/// .map(Point3::from);
/// let light = Regular3::from_points(&points, &[0.0, 0.0, 0.0, 0.0, -20.0])?;
/// assert_eq!(light.hidden(), [4]);
/// assert_eq!(light.tetrahedra().tetrahedra.len(), 1);
/// let heavy = Regular3::from_points(&points, &[0.0; 5])?;
/// assert_eq!(heavy.tetrahedra().tetrahedra.len(), 4);
/// # Ok::<(), axiolid_tetrahedralize::Regular3Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct Regular3 {
    all: Delaunay3,
    weights: Vec<f64>,
    hidden: Vec<usize>,
}

impl Regular3 {
    /// The regular triangulation of `points`, one weight each. Of points at one place the heaviest
    /// counts, the first of equals, and the others are hidden.
    ///
    /// # Errors
    ///
    /// [`Regular3Error`] for points [`Delaunay3::from_points`] refuses, a number of weights other
    /// than of points, and a weight that is not finite.
    pub fn from_points(points: &[Point3], weights: &[f64]) -> Result<Self, Regular3Error> {
        if points.len() != weights.len() {
            return Err(Regular3Error::WeightCount {
                weights: weights.len(),
            });
        }
        if let Some(index) = weights.iter().position(|w| !w.is_finite()) {
            return Err(Regular3Error::NonFiniteWeight { index });
        }
        if points.len() >= u32::MAX as usize {
            return Err(Delaunay3Error::OutOfRange {
                index: u32::MAX as usize,
            }
            .into());
        }
        let mut checked = Vec::with_capacity(points.len());
        let mut heaviest: HashMap<[u64; 3], u32> = HashMap::with_capacity(points.len());
        for (index, &p) in points.iter().enumerate() {
            let p = check_point(p, index)?;
            checked.push(p);
            let best = heaviest.entry(key(p)).or_insert(index as u32);
            if weights[index] > weights[*best as usize] {
                *best = index as u32;
            }
        }
        let mut order: Vec<u32> = heaviest.into_values().collect();
        order.sort_unstable();
        let all = Delaunay3::weighted(checked, weights.to_vec(), &order)?;
        let mut used = vec![false; points.len()];
        for &k in all.tetrahedra().tetrahedra.iter().flatten() {
            used[k] = true;
        }
        Ok(Self {
            all,
            weights: weights.to_vec(),
            hidden: (0..points.len()).filter(|&k| !used[k]).collect(),
        })
    }

    /// The points, by index.
    #[must_use]
    pub fn points(&self) -> &[Point3] {
        self.all.points()
    }

    /// Their weights.
    #[must_use]
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// The points that are no corner of a tetrahedron, ascending.
    #[must_use]
    pub fn hidden(&self) -> &[usize] {
        &self.hidden
    }

    /// The tetrahedra and their neighbours, as [`Delaunay3::tetrahedra`].
    #[must_use]
    pub fn tetrahedra(&self) -> Tetrahedra {
        self.all.tetrahedra()
    }

    /// The convex hull's faces, as [`Delaunay3::hull_triangles`]: a point in a face can be hidden.
    #[must_use]
    pub fn hull_triangles(&self) -> Vec<[usize; 3]> {
        self.all.hull_triangles()
    }
}
