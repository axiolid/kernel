// SPDX-License-Identifier: MPL-2.0

//! The outline of a planar point set: its alpha shape (#495).
//!
//! # What it is
//!
//! The alpha shape of points for a radius `r` is the union of the triangles of
//! their Delaunay triangulation whose circumscribed circle has radius at most
//! `r`: what is left of the hull when a disc of radius `r` that holds no point
//! carves it away. Points, and edges, that belong to no such triangle bound no
//! area and are left out (the *regularised* shape); [`AlphaShape::isolated`]
//! names the points.
//!
//! # Decided exactly
//!
//! With `l1, l2, l3` the squared sides of a triangle and `c` twice its area,
//! `R^2 = l1 l2 l3 / (4 c^2)`, so `R <= r` is the sign of `4 r^2 c^2 - l1 l2 l3`.
//! That is read in `f64` with a bound on its rounding and, where the bound
//! cannot exclude zero, from exact expansions of the given coordinates. Four
//! points on one circle have triangulations to choose from, but every triangle
//! of theirs has the same circle, so the shape is the point set's own and not
//! the triangulation's. Every corner of the outline is an input point: nothing
//! is rounded.
//!
//! # The outline
//!
//! Triangles that share an edge are one region. Its boundary runs with the
//! inside on its left, as one outer ring (counter-clockwise) and any number of
//! holes (clockwise). A region that meets itself at a point is split there, so
//! every ring visits each of its points once; rings may touch at points, and
//! regions too, as `axiolid-overlay`'s do.

use axiolid_core::{Point2, Scalar};
use axiolid_guarantees::Sign;
use axiolid_predicates::arithmetic::{
    expansion_product, expansion_sign, expansion_sum, negate_expansion,
};
use axiolid_predicates::two_diff;

use crate::build::triangulate;
use crate::mesh::{MergedPoint, Triangulation, TriangulationError, NO_HALFEDGE};

/// Why a point set has no outline.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub enum AlphaShapeError {
    /// The radius is not finite and positive.
    InvalidRadius,
    /// The points have no triangulation: too few, all on one line, or not
    /// finite.
    Triangulation(TriangulationError),
    /// No triangle is as small as the radius asks: the points are further apart
    /// than it.
    NoRegion,
    /// A triangle's circle cannot be compared with the radius in `f64`
    /// expansions: its sides are too far from the radius in magnitude (beyond
    /// about `1e60` times).
    OutOfRange {
        /// The triangle's corners.
        corners: [u32; 3],
    },
}

impl core::fmt::Display for AlphaShapeError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::InvalidRadius => f.write_str("alpha radius must be finite and positive"),
            Self::Triangulation(error) => write!(f, "alpha shape: {error}"),
            Self::NoRegion => {
                f.write_str("no triangle of the points fits the alpha radius: it yields no region")
            }
            Self::OutOfRange { corners } => write!(
                f,
                "the triangle {corners:?} is out of range of the alpha radius"
            ),
        }
    }
}

impl core::error::Error for AlphaShapeError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Triangulation(error) => Some(error),
            _ => None,
        }
    }
}

impl From<TriangulationError> for AlphaShapeError {
    fn from(error: TriangulationError) -> Self {
        Self::Triangulation(error)
    }
}

/// One region of an [`AlphaShape`], its rings as input indices.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlphaRegion {
    /// The outer ring, counter-clockwise, from its smallest index.
    pub outer: Vec<u32>,
    /// The holes, clockwise, each from its smallest index, ascending by it.
    pub holes: Vec<Vec<u32>>,
}

/// The outline of a point set; see [`alpha_shape`].
#[derive(Debug, Clone, PartialEq)]
pub struct AlphaShape {
    regions: Vec<AlphaRegion>,
    triangles: Vec<u32>,
    isolated: Vec<u32>,
    merged: Vec<MergedPoint>,
}

impl AlphaShape {
    /// The regions, ascending by the smallest index of their outer rings.
    #[must_use]
    pub fn regions(&self) -> &[AlphaRegion] {
        &self.regions
    }

    /// The triangles of the shape, three counter-clockwise input indices each.
    #[must_use]
    pub fn triangles(&self) -> &[u32] {
        &self.triangles
    }

    /// The points no triangle of the shape uses, ascending.
    #[must_use]
    pub fn isolated(&self) -> &[u32] {
        &self.isolated
    }

    /// The input points merged into an exactly coincident one, as
    /// [`Triangulation::merged_points`] reports them. Rings name the kept ones.
    #[must_use]
    pub fn merged_points(&self) -> &[MergedPoint] {
        &self.merged
    }

    /// Every ring, each region's outer one before its holes.
    pub(crate) fn rings_mut(&mut self) -> impl Iterator<Item = &mut Vec<u32>> {
        self.regions
            .iter_mut()
            .flat_map(|r| core::iter::once(&mut r.outer).chain(r.holes.iter_mut()))
    }
}

/// The alpha shape of `points` for the radius `radius`: the regions covered by
/// the Delaunay triangles whose circumscribed circle is no larger, as rings of
/// input indices.
///
/// It is what is left of the hull when a disc of that radius that holds no point
/// carves it away, points and edges on their own left out. Triangles that share
/// an edge are one region. Whether a circle fits is decided exactly, and the
/// corners are input points, so nothing is rounded (ADR 0114).
///
/// # Errors
///
/// [`AlphaShapeError::InvalidRadius`]; [`AlphaShapeError::Triangulation`] for
/// fewer than three points, points on one line or a coordinate that is not
/// finite; [`AlphaShapeError::NoRegion`] where every triangle's circle is larger;
/// and [`AlphaShapeError::OutOfRange`].
pub fn alpha_shape(points: &[Point2], radius: Scalar) -> Result<AlphaShape, AlphaShapeError> {
    if !(radius.is_finite() && radius > 0.0) {
        return Err(AlphaShapeError::InvalidRadius);
    }
    let tri = triangulate(points, &[])?;
    let count = tri.triangle_count();
    let mut kept = Vec::with_capacity(count);
    for corners in tri.triangles().as_chunks::<3>().0 {
        let [a, b, c] = corners.map(|i| tri.points()[i as usize]);
        let fits = circle_within(a, b, c, radius)
            .ok_or(AlphaShapeError::OutOfRange { corners: *corners })?;
        kept.push(fits);
    }
    if !kept.contains(&true) {
        return Err(AlphaShapeError::NoRegion);
    }
    let regions = outline(&tri, &kept);
    let mut used = vec![false; points.len()];
    let mut triangles = Vec::new();
    for (corners, _) in tri
        .triangles()
        .as_chunks::<3>()
        .0
        .iter()
        .zip(&kept)
        .filter(|(_, &kept)| kept)
    {
        triangles.extend_from_slice(corners);
        for &i in corners {
            used[i as usize] = true;
        }
    }
    for merged in tri.merged_points() {
        used[merged.input as usize] = used[merged.kept as usize];
    }
    let isolated = (0..points.len() as u32)
        .filter(|&i| !used[i as usize])
        .collect();
    Ok(AlphaShape {
        regions,
        triangles,
        isolated,
        merged: tri.merged_points().to_vec(),
    })
}

/// Whether the circle through a triangle's corners has radius at most `r`,
/// exactly; `None` where the products leave the range expansions hold in.
fn circle_within(a: Point2, b: Point2, c: Point2, r: Scalar) -> Option<bool> {
    // Differences in units of the radius, a power of two: exact, and the
    // products of a triangle that may fit stay near one.
    let unit = 2.0_f64.powi((r.log2().floor() as i32).clamp(-1000, 1000));
    let r = r / unit;
    let scaled = |p: Scalar, q: Scalar| {
        let (hi, lo) = two_diff(p, q);
        (hi / unit, lo / unit)
    };
    let sides = [(a, b), (b, c), (c, a)].map(|(p, q)| [scaled(q.x, p.x), scaled(q.y, p.y)]);
    // A chord of a circle of radius `r` is no longer than `2 r`: far apart
    // corners are settled before any product.
    if sides.iter().flatten().any(|d| d.0.abs() > 2.5 * r) {
        return Some(false);
    }
    let square = |[x, y]: [(Scalar, Scalar); 2]| x.0 * x.0 + y.0 * y.0;
    let [l1, l2, l3] = sides.map(square);
    let cross = sides[0][0].0 * sides[1][1].0 - sides[0][1].0 * sides[1][0].0;
    let (left, right) = (4.0 * r * r * cross * cross, l1 * l2 * l3);
    // Every factor is off by a few units in the last place of its own terms;
    // the cross product's are products of two sides.
    let spread = (l1 * l2).sqrt();
    let error = 64.0
        * Scalar::EPSILON
        * (4.0 * r * r * (cross.abs() + spread * Scalar::EPSILON) * spread + right);
    if (left - right).abs() > error {
        return Some(left > right);
    }
    exactly(&sides, r)
}

/// [`circle_within`] from exact expansions of the scaled differences.
fn exactly(sides: &[[(Scalar, Scalar); 2]; 3], r: Scalar) -> Option<bool> {
    // Below this a product of six could fall under the smallest normal numbers
    // and lose its tail.
    let held = |x: Scalar| x == 0.0 || x.abs() > 1e-30;
    if !sides
        .iter()
        .flatten()
        .all(|&(hi, lo)| held(hi) && (lo == 0.0 || lo.abs() > 1e-46))
    {
        return None;
    }
    let term = |(hi, lo): (Scalar, Scalar)| {
        if lo == 0.0 {
            vec![hi]
        } else {
            vec![lo, hi]
        }
    };
    let sides = sides.map(|[x, y]| [term(x), term(y)]);
    let square = |[x, y]: &[Vec<Scalar>; 2]| {
        expansion_sum(&expansion_product(x, x), &expansion_product(y, y))
    };
    let lengths = expansion_product(
        &expansion_product(&square(&sides[0]), &square(&sides[1])),
        &square(&sides[2]),
    );
    let cross = expansion_sum(
        &expansion_product(&sides[0][0], &sides[1][1]),
        &negate_expansion(&expansion_product(&sides[0][1], &sides[1][0])),
    );
    let twice = expansion_product(&cross, &[2.0 * r]);
    let difference = expansion_sum(
        &expansion_product(&twice, &twice),
        &negate_expansion(&lengths),
    );
    Some(expansion_sign(&difference) != Sign::Negative)
}

/// The boundary of the kept triangles, region by region.
fn outline(tri: &Triangulation, kept: &[bool]) -> Vec<AlphaRegion> {
    let next = |e: usize| if e % 3 == 2 { e - 2 } else { e + 1 };
    let twin = |e: usize| match tri.halfedges[e] {
        NO_HALFEDGE => None,
        twin => Some(twin as usize).filter(|&t| kept[t / 3]),
    };
    let regions = regions(kept, &twin);
    let mut rings: Vec<(usize, Vec<Vec<u32>>)> = Vec::new();
    let mut seen = vec![false; tri.triangles.len()];
    for start in 0..tri.triangles.len() {
        if seen[start] || !kept[start / 3] || twin(start).is_some() {
            continue;
        }
        // Along the boundary with the inside on the left: at the end of an
        // edge, round the fan of kept triangles to its other boundary edge.
        let mut walk = Vec::new();
        let mut edge = start;
        loop {
            seen[edge] = true;
            walk.push(tri.triangles[edge]);
            let mut out = next(edge);
            while let Some(across) = twin(out) {
                out = next(across);
            }
            edge = out;
            if edge == start {
                break;
            }
        }
        let region = regions[start / 3];
        match rings.iter_mut().find(|(r, _)| *r == region) {
            Some((_, own)) => own.extend(simple(walk)),
            None => rings.push((region, simple(walk))),
        }
    }
    let mut out: Vec<AlphaRegion> = rings
        .into_iter()
        .map(|(_, rings)| {
            let mut region = AlphaRegion {
                outer: Vec::new(),
                holes: Vec::new(),
            };
            for mut ring in rings {
                let first = (0..ring.len()).min_by_key(|&i| ring[i]).unwrap_or(0);
                ring.rotate_left(first);
                if counter_clockwise(&ring, &tri.points) {
                    region.outer = ring;
                } else {
                    region.holes.push(ring);
                }
            }
            region.holes.sort();
            region
        })
        .collect();
    out.sort_by(|a, b| a.outer.cmp(&b.outer));
    out
}

/// The region of each kept triangle: the ones joined through shared edges.
fn regions(kept: &[bool], twin: &impl Fn(usize) -> Option<usize>) -> Vec<usize> {
    let mut region = vec![usize::MAX; kept.len()];
    let mut stack = Vec::new();
    for first in 0..kept.len() {
        if !kept[first] || region[first] != usize::MAX {
            continue;
        }
        region[first] = first;
        stack.push(first);
        while let Some(t) = stack.pop() {
            for across in (3 * t..3 * t + 3).filter_map(twin) {
                if region[across / 3] == usize::MAX {
                    region[across / 3] = first;
                    stack.push(across / 3);
                }
            }
        }
    }
    region
}

/// A closed walk cut where it returns to a point into rings that visit each of
/// theirs once. The walk bounds one side of a planar region, so its returns
/// nest and the cut rings do not cross.
fn simple(walk: Vec<u32>) -> Vec<Vec<u32>> {
    let mut rings = Vec::new();
    let mut path: Vec<u32> = Vec::with_capacity(walk.len());
    let mut at = std::collections::HashMap::with_capacity(walk.len());
    for point in walk {
        if let Some(&index) = at.get(&point) {
            let ring = path.split_off(index);
            for p in &ring {
                at.remove(p);
            }
            rings.push(ring);
        }
        at.insert(point, path.len());
        path.push(point);
    }
    rings.push(path);
    rings
}

/// Whether a simple ring runs counter-clockwise: the turn at its lowest, then
/// leftmost, point, which is a corner of its hull.
fn counter_clockwise(ring: &[u32], points: &[Point2]) -> bool {
    let at = |i: usize| points[ring[i % ring.len()] as usize];
    let lowest = (0..ring.len())
        .min_by(|&i, &j| {
            let (p, q) = (at(i), at(j));
            p.y.total_cmp(&q.y).then(p.x.total_cmp(&q.x))
        })
        .unwrap_or(0);
    // Its neighbours may be collinear with it only where the ring goes straight
    // on, which it cannot do at a strict corner of its hull.
    crate::turns_left(at(lowest + ring.len() - 1), at(lowest), at(lowest + 1))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: Scalar, y: Scalar) -> Point2 {
        Point2::new(x, y)
    }

    /// A right triangle's circle is on its hypotenuse: the comparison at
    /// exactly that radius, and one unit in the last place either side of it.
    #[test]
    fn a_circle_of_exactly_the_radius_fits() {
        // Legs 3 and 4, at coordinates no difference rounds.
        for (o, s) in [(0.0, 1.0), (600_000.0, 0.25), (-7.0, 1e-9), (0.0, 1e12)] {
            let (a, b, c) = (p(o, o), p(o + 3.0 * s, o), p(o, o + 4.0 * s));
            // The sides as given, after rounding.
            let hypotenuse = ((c.x - b.x).powi(2) + (c.y - b.y).powi(2)).sqrt();
            let r = 0.5 * hypotenuse;
            assert_eq!(circle_within(a, b, c, r.next_up()), Some(true), "{o} {s}");
            assert_eq!(circle_within(a, b, c, r * (1.0 - 1e-12)), Some(false));
        }
        assert_eq!(
            circle_within(p(0.0, 0.0), p(3.0, 0.0), p(0.0, 4.0), 2.5),
            Some(true)
        );
        assert_eq!(
            circle_within(p(0.0, 0.0), p(3.0, 0.0), p(0.0, 4.0), 2.5_f64.next_down()),
            Some(false)
        );
    }

    /// The comparison against big integers, for triangles whose differences no
    /// `f64` holds and radii a few units in the last place about their circle's.
    #[test]
    fn the_circle_is_compared_as_big_integers_compare_it() {
        use num_bigint::BigInt;
        // Every number here is a multiple of 2^-200.
        let whole = |x: Scalar| {
            let bits = x.to_bits();
            let (exponent, mantissa) = ((bits >> 52 & 0x7ff) as i32, bits & ((1 << 52) - 1));
            if x == 0.0 {
                return BigInt::from(0);
            }
            let shift = exponent - 1075 + 200;
            assert!(exponent > 0 && shift >= 0);
            let value = BigInt::from(mantissa | 1 << 52) << shift;
            if x < 0.0 {
                -value
            } else {
                value
            }
        };
        let fits = |[a, b, c]: [Point2; 3], r: Scalar| {
            let at = [a, b, c].map(|q| [whole(q.x), whole(q.y)]);
            let square = |i: usize, j: usize| {
                let [x, y] = [0, 1].map(|k| &at[i][k] - &at[j][k]);
                &x * &x + &y * &y
            };
            let cross = (&at[1][0] - &at[0][0]) * (&at[2][1] - &at[0][1])
                - (&at[1][1] - &at[0][1]) * (&at[2][0] - &at[0][0]);
            let reach = whole(r) * cross;
            // Six lengths against four, a square of the unit apart.
            BigInt::from(4) * &reach * &reach >= square(0, 1) * square(1, 2) * square(2, 0)
        };
        let mut s = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        let (mut within, mut close) = (0, 0);
        for _ in 0..4000 {
            // Coordinates of very different size: a difference then has a tail.
            let mut coordinate = || {
                let value = (next() >> 11) as Scalar / (1_u64 << 53) as Scalar;
                let sign = if next() & 1 == 0 { 1.0 } else { -1.0 };
                sign * (value + 2.0_f64.powi(-60)) * 2.0_f64.powi(-((next() % 30) as i32))
            };
            let [a, b, c] = core::array::from_fn(|_| p(coordinate(), coordinate()));
            let area = (b - a).perp_dot(c - a).abs();
            if area == 0.0 {
                continue;
            }
            let r = a.distance(b) * b.distance(c) * c.distance(a) / (2.0 * area);
            let mut radius = r;
            for _ in 0..6 {
                radius = radius.next_down();
            }
            for _ in 0..13 {
                let want = fits([a, b, c], radius);
                assert_eq!(
                    circle_within(a, b, c, radius),
                    Some(want),
                    "{a} {b} {c} {radius}"
                );
                within += usize::from(want);
                close += 1;
                radius = radius.next_up();
            }
        }
        assert!(
            within * 4 > close && within * 4 < close * 3,
            "{within} of {close}"
        );
    }

    #[test]
    fn a_walk_is_cut_where_it_returns() {
        assert_eq!(simple(vec![1, 2, 3]), vec![vec![1, 2, 3]]);
        assert_eq!(
            simple(vec![1, 2, 3, 4, 3, 5, 1, 6]),
            vec![vec![3, 4], vec![1, 2, 3, 5], vec![1, 6]]
        );
    }
}
