// SPDX-License-Identifier: MPL-2.0

//! Natural-neighbour interpolation of values at scattered points (#143).
//!
//! # What it is
//!
//! Put a point into the Voronoi diagram of some sites and its cell is taken from its
//! neighbours'. The share it takes from each is that site's *Sibson coordinate* at the point.
//! The shares are positive, sum to one, and reproduce the point,
//! `sum(l_i * site_i) == point`, so values at the sites blend to a surface that passes through
//! them and is exact for any linear function, with no parameter to choose. It is smooth but for
//! the sites, where it has a peak or a pit; [`NaturalNeighbours::interpolate_smooth`] is Sibson's
//! second interpolant, which takes a gradient at each site too and is smooth there as well.
//!
//! # What is exact
//!
//! Which sites are neighbours is decided by the certified predicates: they are the corners of
//! the Delaunay triangles whose circle holds the point. A point on a site has that site alone,
//! and one on an edge of the hull its two ends, which is what the shares tend to there. Between,
//! the shares are areas computed in `f64` about the point, to some units in the last place
//! however near an edge or a site it is. They are held against the property that names them, and
//! a point they do not reproduce to `1e-9` of its neighbourhood's size, as where coordinates near
//! the ends of `f64`'s range overflow, is refused ([`NaturalNeighbourError::IllConditioned`]).

use axiolid_core::{Point2, Scalar, Vec2};
use axiolid_guarantees::Sign;
use axiolid_predicates::orient2d;

use crate::build::triangulate;
use crate::hint::CellHints;
use crate::mesh::{MergedPoint, Triangulation, TriangulationError, NO_HALFEDGE};
use crate::{decided, in_circumcircle, turns_left};

/// How far the shares may miss the point they are of, over the distance to its farthest
/// neighbour.
const REPRODUCED: Scalar = 1e-9;

/// The sine under which two sites seen from the point are on one line with it: a cell's corner
/// between them is so many of their distances away, whose square is still in range.
const FLAT: Scalar = 1e-150;

/// Why a point has no natural-neighbour coordinates, or no value.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub enum NaturalNeighbourError {
    /// The point has a coordinate that is not finite.
    NonFinitePoint,
    /// The point is outside the sites' convex hull, where no finite cell is taken from them.
    Outside,
    /// The shares do not reproduce the point: an area is out of `f64`'s range.
    IllConditioned {
        /// How far off they put it, over the distance to its farthest neighbour.
        error: Scalar,
    },
    /// There is not one value, or gradient, for each site.
    ValueCount {
        /// How many sites there are.
        expected: usize,
        /// How many were given.
        found: usize,
    },
}

impl core::fmt::Display for NaturalNeighbourError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NonFinitePoint => f.write_str("the point is not finite"),
            Self::Outside => f.write_str("the point is outside the sites' convex hull"),
            Self::IllConditioned { error } => write!(
                f,
                "the shares put the point off by {error:e} of the distance to its neighbours"
            ),
            Self::ValueCount { expected, found } => {
                write!(f, "{found} values for {expected} sites")
            }
        }
    }
}

impl core::error::Error for NaturalNeighbourError {}

/// Sites prepared for natural-neighbour interpolation.
///
/// ```
/// use axiolid_core::Point2;
/// use axiolid_triangulate::NaturalNeighbours;
///
/// let sites = [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)].map(|(x, y)| Point2::new(x, y));
/// let heights = [10.0, 14.0, 16.0, 12.0];
/// let field = NaturalNeighbours::new(&sites)?;
/// // Halfway each site gives as much.
/// assert_eq!(field.interpolate(&heights, Point2::new(2.0, 2.0)), Ok(13.0));
/// // `10 + x + y / 2`, wherever it is asked.
/// let there = field.interpolate(&heights, Point2::new(1.0, 3.0)).expect("inside");
/// assert!((there - 12.5).abs() < 1e-12);
/// # Ok::<(), axiolid_triangulate::TriangulationError>(())
/// ```
#[derive(Debug, Clone)]
pub struct NaturalNeighbours {
    tri: Triangulation,
    hints: CellHints,
    /// A triangle at each site; none at one merged into another.
    corner: Vec<u32>,
}

impl NaturalNeighbours {
    /// Prepare `sites`, the points values are given at.
    ///
    /// # Errors
    ///
    /// As [`triangulate`](fn@crate::triangulate): fewer than three sites, all on one line, or one
    /// that is not finite.
    pub fn new(sites: &[Point2]) -> Result<Self, TriangulationError> {
        let tri = triangulate(sites, &[])?;
        let (min, max) = sites
            .iter()
            .fold((sites[0], sites[0]), |(a, b), &p| (a.min(p), b.max(p)));
        let mut hints = CellHints::new(min, max, sites.len());
        let mut corner = vec![NO_HALFEDGE; sites.len()];
        for (e, &v) in tri.triangles.iter().enumerate() {
            if corner[v as usize] == NO_HALFEDGE {
                corner[v as usize] = (e / 3) as u32;
                hints.set(sites[v as usize], v);
            }
        }
        Ok(Self { tri, hints, corner })
    }

    /// The sites merged into an exactly coincident one, as
    /// [`Triangulation::merged_points`] reports them. Only the value of the one kept counts.
    #[must_use]
    pub fn merged_points(&self) -> &[MergedPoint] {
        self.tri.merged_points()
    }

    /// The natural neighbours of a point and their Sibson coordinates, ascending by site. They
    /// are positive and sum to one.
    ///
    /// # Errors
    ///
    /// [`NaturalNeighbourError::NonFinitePoint`], [`NaturalNeighbourError::Outside`] and
    /// [`NaturalNeighbourError::IllConditioned`].
    pub fn coordinates(&self, at: Point2) -> Result<Vec<(u32, Scalar)>, NaturalNeighbourError> {
        if !(at.x.is_finite() && at.y.is_finite()) {
            return Err(NaturalNeighbourError::NonFinitePoint);
        }
        let triangle = self.locate(at).ok_or(NaturalNeighbourError::Outside)?;
        if let Some(&site) = self.corners(triangle).iter().find(|&&v| self.site(v) == at) {
            return Ok(vec![(site, 1.0)]);
        }
        let hole = self.hole(triangle, at);
        // About the point, so that a site's coordinates do not round the areas away.
        let near = |v: u32| self.site(v) - at;
        // Only an edge of the hull can have the point on it and be on the hole's rim: exactly,
        // or as far as its distance can be told from zero.
        for &e in &hole.rim {
            let [u, v] = self.edge(e);
            let (a, b) = (self.site(u), self.site(v));
            let (to_u, to_v) = (near(u), near(v));
            let flat = FLAT * to_u.length() * to_v.length();
            let lost = flat.is_finite() && to_u.perp_dot(to_v).abs() <= flat;
            if lost || decided(orient2d(a, b, at)) == Sign::Zero {
                let along = b - a;
                let t = (at - a).dot(along) / along.dot(along);
                let mut shares = vec![(u, 1.0 - t), (v, t)];
                shares.sort_by_key(|share| share.0);
                return Ok(shares);
            }
        }
        let mut shares: Vec<(u32, Scalar)> = Vec::with_capacity(hole.rim.len());
        for &e in &hole.rim {
            // What the new cell takes from the site the edge ends at: between the new cell's
            // corners on either side of it, and the old corners of the triangles in the hole.
            let [before, site] = self.edge(e);
            let mut corners = vec![centre(Vec2::ZERO, near(before), near(site))];
            let mut out = next(e);
            loop {
                let [a, b, c] = self.corners(out / 3).map(near);
                corners.push(centre(a, b, c));
                let twin = self.tri.halfedges[out];
                if twin == NO_HALFEDGE || !hole.triangles.contains(&(twin as usize / 3)) {
                    break;
                }
                out = next(twin as usize);
            }
            corners.push(centre(Vec2::ZERO, near(site), near(self.edge(out)[1])));
            // About an old corner: a new one runs off as the point nears the hull, and the two
            // sides from it cancel.
            let about = corners[1];
            let round = corners.iter().zip(corners.iter().cycle().skip(1));
            let area: Scalar = round.map(|(&a, &b)| (a - about).perp_dot(b - about)).sum();
            // The way round is the same for every site, so the sign goes with the total.
            shares.push((site, area));
        }
        let total: Scalar = shares.iter().map(|share| share.1).sum();
        for share in &mut shares {
            share.1 /= total;
        }
        let reach = shares
            .iter()
            .map(|&(v, _)| near(v).length())
            .fold(0.0, Scalar::max);
        // One that is nothing to rounding may come out below it.
        shares.retain(|share| share.1 > 0.0 || share.1.is_nan());
        let missed: Vec2 = shares.iter().map(|&(v, share)| near(v) * share).sum();
        let error = missed.length() / reach;
        if error.is_nan() || error > REPRODUCED {
            return Err(NaturalNeighbourError::IllConditioned { error });
        }
        shares.sort_by_key(|share| share.0);
        Ok(shares)
    }

    /// The value at a point of a field given by one value per site: Sibson's first interpolant,
    /// exact for a linear field and at the sites.
    ///
    /// # Errors
    ///
    /// [`NaturalNeighbourError::ValueCount`], and as [`NaturalNeighbours::coordinates`].
    pub fn interpolate(
        &self,
        values: &[Scalar],
        at: Point2,
    ) -> Result<Scalar, NaturalNeighbourError> {
        self.check_count(values.len())?;
        let shares = self.coordinates(at)?;
        Ok(shares.iter().map(|&(v, l)| l * values[v as usize]).sum())
    }

    /// The gradient at each site of a field given by one value per site, fitted to its natural
    /// neighbours' values weighted by their share in its cell over the square of their distance.
    ///
    /// It is exact for a linear field, and inside the hull for a spherical one,
    /// `a + g . p + c |p|^2`. A site on the hull, whose cell has no end, weights its Delaunay
    /// neighbours by the inverse square of their distance alone. A merged site has the kept
    /// one's.
    ///
    /// # Errors
    ///
    /// [`NaturalNeighbourError::ValueCount`], and [`NaturalNeighbourError::IllConditioned`]
    /// where a site's cell has no usable shares.
    pub fn gradients(&self, values: &[Scalar]) -> Result<Vec<Vec2>, NaturalNeighbourError> {
        self.check_count(values.len())?;
        let mut gradients = vec![Vec2::ZERO; values.len()];
        for v in 0..self.corner.len() as u32 {
            if self.corner[v as usize] != NO_HALFEDGE {
                gradients[v as usize] = self.fit(v, values)?;
            }
        }
        for merged in self.merged_points() {
            gradients[merged.input as usize] = gradients[merged.kept as usize];
        }
        Ok(gradients)
    }

    /// The value at a point of a field given by one value and one gradient per site, such as
    /// [`NaturalNeighbours::gradients`]: Sibson's second interpolant. Its slope at a site is the
    /// gradient given there, and it is exact for a spherical field with its own gradients.
    ///
    /// # Errors
    ///
    /// As [`NaturalNeighbours::interpolate`].
    pub fn interpolate_smooth(
        &self,
        values: &[Scalar],
        gradients: &[Vec2],
        at: Point2,
    ) -> Result<Scalar, NaturalNeighbourError> {
        self.check_count(values.len())?;
        self.check_count(gradients.len())?;
        let shares = self.coordinates(at)?;
        if let [(v, _)] = shares[..] {
            return Ok(values[v as usize]);
        }
        // The planes through the sites, weighted by share over distance, blended with the first
        // interpolant so that a spherical field's two errors cancel.
        let (mut flat, mut planes) = (0.0, 0.0);
        let (mut near, mut far, mut square) = (0.0, 0.0, 0.0);
        for &(v, share) in &shares {
            let off = at - self.site(v);
            let distance = off.length();
            let value = values[v as usize];
            flat += share * value;
            planes += share / distance * (value + gradients[v as usize].dot(off));
            near += share / distance;
            far += share * distance;
            square += share * distance * distance;
        }
        let alpha = far / near;
        Ok((alpha * flat + square * planes / near) / (alpha + square))
    }

    fn check_count(&self, found: usize) -> Result<(), NaturalNeighbourError> {
        let expected = self.corner.len();
        if found == expected {
            Ok(())
        } else {
            Err(NaturalNeighbourError::ValueCount { expected, found })
        }
    }

    /// The gradient at site `v`; see [`NaturalNeighbours::gradients`].
    fn fit(&self, v: u32, values: &[Scalar]) -> Result<Vec2, NaturalNeighbourError> {
        let (around, closed) = self.around(v);
        let shares: Vec<(u32, Scalar)> = if closed {
            // Without the site its hole is filled by triangles of its neighbours alone, so
            // they are all it takes its cell from.
            let sites: Vec<Point2> = around.iter().map(|&w| self.site(w)).collect();
            let shares = Self::new(&sites)
                .map_err(|_| NaturalNeighbourError::IllConditioned { error: 1.0 })?
                .coordinates(self.site(v))?;
            shares
                .into_iter()
                .map(|(k, share)| (around[k as usize], share))
                .collect()
        } else {
            around.iter().map(|&w| (w, 1.0)).collect()
        };
        let (mut xx, mut xy, mut yy) = (0.0, 0.0, 0.0);
        let mut right = Vec2::ZERO;
        for (w, share) in shares {
            let d = self.site(w) - self.site(v);
            let weight = share / d.dot(d);
            xx += weight * d.x * d.x;
            xy += weight * d.x * d.y;
            yy += weight * d.y * d.y;
            right += d * (weight * (values[w as usize] - values[v as usize]));
        }
        // Two neighbours at least are off one line through the site: it is a triangle's corner.
        let det = xx * yy - xy * xy;
        Ok(Vec2::new(yy * right.x - xy * right.y, xx * right.y - xy * right.x) / det)
    }

    /// The Delaunay neighbours of a site, and whether they go all round it.
    fn around(&self, v: u32) -> (Vec<u32>, bool) {
        let first = 3 * self.corner[v as usize] as usize;
        let start = (first..first + 3)
            .find(|&e| self.tri.triangles[e] == v)
            .expect("the site's own triangle");
        let mut out = Vec::new();
        // Counter-clockwise from `start`, and where that meets the hull, clockwise from it.
        let mut e = start;
        loop {
            out.push(self.edge(e)[1]);
            let back = next(next(e));
            let twin = self.tri.halfedges[back];
            if twin == NO_HALFEDGE {
                out.push(self.edge(back)[0]);
                break;
            }
            e = twin as usize;
            if e == start {
                return (out, true);
            }
        }
        let mut e = start;
        while self.tri.halfedges[e] != NO_HALFEDGE {
            e = next(self.tri.halfedges[e] as usize);
            out.push(self.edge(e)[1]);
        }
        (out, false)
    }

    /// The triangles whose circle holds the point, and the edges they do not share, in order
    /// round them, counter-clockwise.
    fn hole(&self, first: usize, at: Point2) -> Hole {
        let mut triangles = std::collections::BTreeSet::from([first]);
        let mut open = vec![first];
        while let Some(t) = open.pop() {
            for twin in &self.tri.halfedges[3 * t..3 * t + 3] {
                let beside = *twin as usize / 3;
                if *twin == NO_HALFEDGE || triangles.contains(&beside) {
                    continue;
                }
                let [a, b, c] = self.corners(beside).map(|v| self.site(v));
                if in_circumcircle(a, b, c, at) {
                    triangles.insert(beside);
                    open.push(beside);
                }
            }
        }
        let rim = triangles
            .iter()
            .flat_map(|&t| 3 * t..3 * t + 3)
            .filter(|&e| {
                let twin = self.tri.halfedges[e];
                twin == NO_HALFEDGE || !triangles.contains(&(twin as usize / 3))
            })
            .collect();
        Hole { triangles, rim }
    }

    /// The triangle the point is in or on, or `None` outside the hull.
    fn locate(&self, at: Point2) -> Option<usize> {
        let start = self
            .hints
            .get(at)
            .map_or(NO_HALFEDGE, |v| self.corner[v as usize]);
        let mut t = if start == NO_HALFEDGE {
            0
        } else {
            start as usize
        };
        // Across any edge the point is beyond: in a Delaunay triangulation the walk never
        // comes back, and an edge of the convex hull has nothing beyond it but the outside.
        'walk: loop {
            for e in 3 * t..3 * t + 3 {
                let [u, v] = self.edge(e);
                if turns_left(self.site(v), self.site(u), at) {
                    let twin = self.tri.halfedges[e];
                    if twin == NO_HALFEDGE {
                        return None;
                    }
                    t = twin as usize / 3;
                    continue 'walk;
                }
            }
            return Some(t);
        }
    }

    fn site(&self, v: u32) -> Point2 {
        self.tri.points[v as usize]
    }

    fn corners(&self, t: usize) -> [u32; 3] {
        [0, 1, 2].map(|k| self.tri.triangles[3 * t + k])
    }

    /// The ends of a halfedge.
    fn edge(&self, e: usize) -> [u32; 2] {
        [self.tri.triangles[e], self.tri.triangles[next(e)]]
    }
}

/// Where a point goes into the triangulation.
struct Hole {
    triangles: std::collections::BTreeSet<usize>,
    rim: Vec<usize>,
}

/// The halfedge after `e` in its triangle.
const fn next(e: usize) -> usize {
    e - e % 3 + (e + 1) % 3
}

/// The centre of the circle through three points.
fn centre(a: Vec2, b: Vec2, c: Vec2) -> Vec2 {
    let (u, v) = (b - a, c - a);
    let (uu, vv) = (u.dot(u), v.dot(v));
    a + Vec2::new(v.y * uu - u.y * vv, u.x * vv - v.x * uu) / (2.0 * u.perp_dot(v))
}
