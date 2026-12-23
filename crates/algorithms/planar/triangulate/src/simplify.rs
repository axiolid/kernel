// SPDX-License-Identifier: MPL-2.0

//! Rings with fewer points, within a tolerance and without a change of
//! topology (#495).
//!
//! A point `b` between `a` and `c` on a ring is dropped when
//!
//! - every point the ring once had between `a` and `c` lies within the tolerance
//!   of the segment `a c`. A segment's neighbourhood is convex, so the whole
//!   stretch it replaces lies in it; and the stretch runs from `a` to `c`, so it
//!   passes over every point of the segment and the segment lies as near to it.
//!   The new ring is within the tolerance of the given one, both ways;
//! - no other point of any ring lies in the closed triangle `a b c` (decided
//!   exactly). Sweeping `b` onto `a c` then meets nothing, so no ring crosses
//!   another or itself, and inside stays inside. Rings that touch at a point
//!   keep that point.
//!
//! The points go in order of how far they move their ring, ties by how many
//! points the new segment stands for and then by position. No ring falls below
//! three points. A polyline is a ring that is not closed: its ends stay.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use axiolid_core::{Point2, Scalar};
use axiolid_guarantees::Sign;
use axiolid_predicates::orient2d;

use crate::alpha::AlphaShape;
use crate::decided;

/// Why rings could not be simplified.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SimplifyError {
    /// The tolerance is not finite or is negative.
    InvalidTolerance,
    /// A ring names a point that was not given.
    PointOutOfRange {
        /// The index named.
        index: u32,
    },
    /// A point is not finite.
    NonFinitePoint {
        /// Its index.
        index: u32,
    },
}

impl core::fmt::Display for SimplifyError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::InvalidTolerance => {
                f.write_str("simplification tolerance must be finite and not negative")
            }
            Self::PointOutOfRange { index } => {
                write!(f, "ring names point {index}, which was not given")
            }
            Self::NonFinitePoint { index } => write!(f, "point {index} is not finite"),
        }
    }
}

impl core::error::Error for SimplifyError {}

impl AlphaShape {
    /// The shape with its rings simplified within `tolerance` by
    /// [`simplify_rings`], which `points` are the points it was made of. Its
    /// triangles stay the exact shape's.
    ///
    /// # Errors
    ///
    /// Those of [`simplify_rings`].
    pub fn simplified(&self, points: &[Point2], tolerance: Scalar) -> Result<Self, SimplifyError> {
        let mut out = self.clone();
        let mut rings: Vec<Vec<u32>> = out.rings_mut().map(std::mem::take).collect();
        simplify_rings(points, &mut rings, tolerance)?;
        for (slot, ring) in out.rings_mut().zip(rings) {
            *slot = ring;
        }
        Ok(out)
    }
}

/// Drop points of `rings`, closed polygons given as indices into `points`, so
/// that every ring stays within `tolerance` of itself as given, in both
/// directions, and no two rings come to cross (see
/// ADR 0114). Rings must be simple and may touch at points
/// they share. The first point of a ring stays first unless it is dropped.
///
/// # Errors
///
/// [`SimplifyError`] for a tolerance that is not finite or is negative, an index
/// out of range or a point that is not finite; `rings` is then unchanged.
pub fn simplify_rings(
    points: &[Point2],
    rings: &mut [Vec<u32>],
    tolerance: Scalar,
) -> Result<(), SimplifyError> {
    let mut chains: Vec<Chain> = rings.iter().map(|r| Chain::ring(r.clone())).collect();
    simplify_chains(points, &mut chains, tolerance, 0)?;
    for (ring, chain) in rings.iter_mut().zip(chains) {
        *ring = chain.points;
    }
    Ok(())
}

/// A polygon or a polyline, as indices into a list of points.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Chain {
    /// Its points in order, a ring's first not repeated at its end.
    pub points: Vec<u32>,
    /// Whether the last point is joined to the first.
    pub closed: bool,
}

impl Chain {
    /// A polyline.
    #[must_use]
    pub const fn line(points: Vec<u32>) -> Self {
        Self {
            points,
            closed: false,
        }
    }

    /// A polygon.
    #[must_use]
    pub const fn ring(points: Vec<u32>) -> Self {
        Self {
            points,
            closed: true,
        }
    }

    /// How many points it keeps at least, and stays what it is.
    const fn least(&self) -> usize {
        if self.closed {
            3
        } else {
            2
        }
    }
}

/// [`simplify_rings`] for polylines among the rings, whose ends stay, down to `fewest` points over
/// all chains: the points that move their chain least go first, so a chain cut short by the count is
/// the nearest this way finds of so many points. Returns how many are left, which is more where the
/// tolerance or a neighbour in the way allows no fewer.
///
/// No chain crosses another or itself where it did not: a map's borders stay borders, and a point two
/// chains share stays in both.
///
/// ```
/// use axiolid_core::Point2;
/// use axiolid_triangulate::{simplify_chains, Chain};
///
/// let points: Vec<Point2> = [(0.0, 0.0), (1.0, 0.1), (2.0, 0.0), (3.0, 1.0), (4.0, 0.0)]
///     .map(Point2::from)
///     .to_vec();
/// let mut coast = [Chain::line(vec![0, 1, 2, 3, 4])];
/// assert_eq!(simplify_chains(&points, &mut coast, 0.2, 0), Ok(4));
/// assert_eq!(coast[0].points, [0, 2, 3, 4]);
/// // However far it takes, three are left.
/// assert_eq!(simplify_chains(&points, &mut coast, f64::MAX, 3), Ok(3));
/// ```
///
/// # Errors
///
/// As [`simplify_rings`].
pub fn simplify_chains(
    points: &[Point2],
    chains: &mut [Chain],
    tolerance: Scalar,
    fewest: usize,
) -> Result<usize, SimplifyError> {
    if !(tolerance.is_finite() && tolerance >= 0.0) {
        return Err(SimplifyError::InvalidTolerance);
    }
    for &index in chains.iter().flat_map(|chain| &chain.points) {
        let point = points
            .get(index as usize)
            .ok_or(SimplifyError::PointOutOfRange { index })?;
        if !point.is_finite() {
            return Err(SimplifyError::NonFinitePoint { index });
        }
    }
    let mut nodes = Nodes::new(points, chains);
    let mut queue = BinaryHeap::new();
    for node in 0..nodes.at.len() {
        nodes.queue(node, tolerance, &mut queue);
    }
    let mut count = nodes.at.len();
    while count > fewest {
        let Some(Reverse((_, _, node, stamp))) = queue.pop() else {
            break;
        };
        if nodes.stamp[node] != stamp || !nodes.free(node) {
            continue;
        }
        let (before, after) = nodes.drop(node);
        count -= 1;
        nodes.queue(before, tolerance, &mut queue);
        nodes.queue(after, tolerance, &mut queue);
    }
    for (chain, range) in chains.iter_mut().zip(nodes.ranges.clone()) {
        chain.points = range
            .filter(|&n| nodes.alive[n])
            .map(|n| nodes.index[n])
            .collect();
    }
    Ok(count)
}

/// A distance as a totally ordered key.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Key(Scalar);

impl Eq for Key {}

impl PartialOrd for Key {
    fn partial_cmp(&self, other: &Self) -> Option<core::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Key {
    fn cmp(&self, other: &Self) -> core::cmp::Ordering {
        self.0.total_cmp(&other.0)
    }
}

/// How far dropping a node moves its ring, how many points the segment that
/// replaces it then stands for, the node, and its stamp. Shorter stretches go
/// first where the distance ties, so a straight wall is halved over and over and
/// not eaten from one end, which would read its points once per point.
type Queue = BinaryHeap<Reverse<(Key, usize, usize, u32)>>;

/// The rings as linked lists of nodes, and a grid over the ones left.
struct Nodes {
    at: Vec<Point2>,
    index: Vec<u32>,
    before: Vec<usize>,
    after: Vec<usize>,
    alive: Vec<bool>,
    /// Counts the changes beside a node: a queued entry of an older count is
    /// stale.
    stamp: Vec<u32>,
    /// How many points each node's ring has left.
    ring: Vec<usize>,
    left: Vec<usize>,
    /// The fewest each ring may have left.
    least: Vec<usize>,
    /// Whether a node is an end of a line, which stays.
    end: Vec<bool>,
    /// Each ring's nodes, in its given order.
    ranges: Vec<core::ops::Range<usize>>,
    grid: Grid,
}

impl Nodes {
    fn new(points: &[Point2], rings: &[Chain]) -> Self {
        let total = rings.iter().map(|chain| chain.points.len()).sum();
        let mut nodes = Self {
            at: Vec::with_capacity(total),
            index: Vec::with_capacity(total),
            before: Vec::with_capacity(total),
            after: Vec::with_capacity(total),
            alive: vec![true; total],
            stamp: vec![0; total],
            ring: Vec::with_capacity(total),
            left: rings.iter().map(|chain| chain.points.len()).collect(),
            least: rings.iter().map(Chain::least).collect(),
            end: Vec::with_capacity(total),
            ranges: Vec::with_capacity(rings.len()),
            grid: Grid::default(),
        };
        for (which, chain) in rings.iter().enumerate() {
            let ring = &chain.points;
            let first = nodes.at.len();
            for (k, &index) in ring.iter().enumerate() {
                nodes.at.push(points[index as usize]);
                nodes.index.push(index);
                nodes.before.push(first + (k + ring.len() - 1) % ring.len());
                nodes.after.push(first + (k + 1) % ring.len());
                nodes.ring.push(which);
                nodes
                    .end
                    .push(!chain.closed && (k == 0 || k + 1 == ring.len()));
            }
            nodes.ranges.push(first..nodes.at.len());
        }
        nodes.grid = Grid::new(&nodes.at);
        nodes
    }

    /// Whether the ring of `node` can do with a point less.
    fn spare(&self, node: usize) -> bool {
        let ring = self.ring[node];
        self.left[ring] > self.least[ring]
    }

    /// Queue `node` with how far dropping it moves its ring, if within the
    /// tolerance.
    fn queue(&mut self, node: usize, tolerance: Scalar, queue: &mut Queue) {
        self.stamp[node] += 1;
        let (a, c) = (self.before[node], self.after[node]);
        if self.end[node] || a == c || !self.spare(node) {
            return;
        }
        let (from, to) = (self.at[a], self.at[c]);
        // Every point the ring had between the two, the dropped ones too. The
        // distance is rounded: held a few units in the last place inside, and
        // where the tolerance is no more than that the points must lie on the
        // segment exactly.
        let scale = from.abs().max(to.abs()).max_element();
        let limit = (tolerance - 16.0 * Scalar::EPSILON * scale).max(0.0);
        let range = self.ranges[self.ring[node]].clone();
        let (mut worst, mut span): (Scalar, usize) = (0.0, 0);
        let mut k = a;
        loop {
            k = if k + 1 == range.end {
                range.start
            } else {
                k + 1
            };
            if k == c {
                break;
            }
            span += 1;
            if limit > 0.0 {
                worst = worst.max(to_segment(self.at[k], from, to));
                if worst > limit {
                    return;
                }
            } else if !straight(from, to, self.at[k]) {
                return;
            }
        }
        queue.push(Reverse((Key(worst), span, node, self.stamp[node])));
    }

    /// Whether no other point left lies in the closed triangle that dropping
    /// `node` sweeps.
    fn free(&self, node: usize) -> bool {
        if !self.spare(node) {
            return false;
        }
        let (a, c) = (self.before[node], self.after[node]);
        let (p, q, r) = (self.at[a], self.at[node], self.at[c]);
        let turn = decided(orient2d(p, q, r));
        let (lo, hi) = (p.min(q).min(r), p.max(q).max(r));
        !self.grid.any(lo, hi, |k| {
            if !self.alive[k] || k == node || k == a || k == c {
                return false;
            }
            let x = self.at[k];
            if x.cmplt(lo).any() || x.cmpgt(hi).any() {
                return false;
            }
            // Another ring through an end that stays: its edges there either
            // stay outside, or end inside and are found by that end, since they
            // cannot leave over the two edges that are there now. One that stands on
            // the point to go is inside, and holds it.
            if x == p || x == r {
                return false;
            }
            inside((p, q, r), turn, x)
        })
    }

    /// Unlink `node`; its neighbours.
    fn drop(&mut self, node: usize) -> (usize, usize) {
        let (a, c) = (self.before[node], self.after[node]);
        self.after[a] = c;
        self.before[c] = a;
        self.alive[node] = false;
        self.left[self.ring[node]] -= 1;
        (a, c)
    }
}

/// Whether `p` lies exactly on the segment from `a` to `b`.
fn straight(a: Point2, b: Point2, p: Point2) -> bool {
    p.cmpge(a.min(b)).all() && p.cmple(a.max(b)).all() && decided(orient2d(a, b, p)) == Sign::Zero
}

/// Whether `x` lies in the closed triangle whose corners turn as `turn`; a flat
/// one is its longest side.
fn inside((p, q, r): (Point2, Point2, Point2), turn: Sign, x: Point2) -> bool {
    let sides = [(p, q), (q, r), (r, p)].map(|(a, b)| decided(orient2d(a, b, x)));
    if turn == Sign::Zero {
        // The caller has checked the box.
        return sides.iter().all(|s| *s == Sign::Zero);
    }
    sides.iter().all(|s| *s == turn || *s == Sign::Zero)
}

fn to_segment(p: Point2, a: Point2, b: Point2) -> Scalar {
    let ab = b - a;
    let length = ab.length_squared();
    if length == 0.0 {
        return p.distance(a);
    }
    let t = ((p - a).dot(ab) / length).clamp(0.0, 1.0);
    p.distance(a + ab * t)
}

/// A uniform grid over points, about one to a cell.
#[derive(Debug, Default)]
struct Grid {
    origin: Point2,
    cell: Scalar,
    size: [usize; 2],
    starts: Vec<u32>,
    nodes: Vec<u32>,
}

impl Grid {
    fn new(points: &[Point2]) -> Self {
        let Some(&first) = points.first() else {
            return Self::default();
        };
        let (lo, hi) = points
            .iter()
            .fold((first, first), |(lo, hi), p| (lo.min(*p), hi.max(*p)));
        let span = (hi - lo).max_element().max(Scalar::MIN_POSITIVE);
        let across = (points.len() as Scalar).sqrt().ceil().clamp(1.0, 4096.0);
        let cell = span / across;
        let size = [(hi.x - lo.x) / cell, (hi.y - lo.y) / cell]
            .map(|n| (n.floor() as usize + 1).min(4097));
        let mut grid = Self {
            origin: lo,
            cell,
            size,
            starts: vec![0; size[0] * size[1] + 1],
            nodes: vec![0; points.len()],
        };
        let cells: Vec<usize> = points
            .iter()
            .map(|&p| {
                let [x, y] = grid.cell_of(p);
                y * size[0] + x
            })
            .collect();
        for &c in &cells {
            grid.starts[c + 1] += 1;
        }
        for c in 0..size[0] * size[1] {
            grid.starts[c + 1] += grid.starts[c];
        }
        let mut fill = grid.starts.clone();
        for (node, &c) in cells.iter().enumerate() {
            grid.nodes[fill[c] as usize] = node as u32;
            fill[c] += 1;
        }
        grid
    }

    fn cell_of(&self, p: Point2) -> [usize; 2] {
        let at = |x: Scalar, from: Scalar, size: usize| {
            (((x - from) / self.cell).max(0.0) as usize).min(size - 1)
        };
        [
            at(p.x, self.origin.x, self.size[0]),
            at(p.y, self.origin.y, self.size[1]),
        ]
    }

    /// Whether `found` holds for a node whose cell meets the box.
    fn any(&self, lo: Point2, hi: Point2, mut found: impl FnMut(usize) -> bool) -> bool {
        let ([x0, y0], [x1, y1]) = (self.cell_of(lo), self.cell_of(hi));
        for y in y0..=y1 {
            for x in x0..=x1 {
                let c = y * self.size[0] + x;
                let own = self.starts[c] as usize..self.starts[c + 1] as usize;
                if self.nodes[own].iter().any(|&n| found(n as usize)) {
                    return true;
                }
            }
        }
        false
    }
}
