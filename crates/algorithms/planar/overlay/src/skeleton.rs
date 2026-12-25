//! The straight skeleton of a polygon, the roof over it, and offsets with sharp corners (#134, #572).
//!
//! The polygon's edges move inwards, all as fast, and stay straight; their corners move along the lines
//! that halve the angles (Aichholzer, Aurenhammer, Alberts and Gärtner, "A novel type of skeleton for
//! polygons", 1995). Something happens when an edge has shrunk to nothing, or a hollow corner meets an
//! edge. What the corners draw until all is gone is the skeleton. With time for height, each edge sweeps
//! a flat face at 45 degrees: a hipped roof.
//!
//! Edges may move at unlike speeds, as under roofs of several pitches, or stand still, as under a gable
//! (Biedl, Held, Huber, Kaaser and Palfrader, "Weighted straight skeletons in the plane", 2015). None moves
//! outwards, so the outline only ever loses ground: where parts of it meet in a point they part there, each
//! wedge of what is inside with a corner of its own, and no choice is left. The one case that has none, two
//! neighbours on one line with unlike speeds, is refused.
//!
//! Buildings are full of things that happen at once. So nothing is told of one event by itself: at the
//! time of the next, the outline is taken as it lies there, corners in one place are made one, edges are
//! divided where a corner touches them, edges that lie on each other from both sides are a ridge, and the
//! rest is put together anew.

use std::fmt;

use axiolid_core::{Point2, Scalar, Vec2};

/// What the corners of a shrinking polygon draw.
#[derive(Debug, Clone, PartialEq)]
pub struct Skeleton {
    /// Where corners start, meet and end: the polygon's own first, ring by ring, with a height of zero.
    /// The height is the distance from the edges on either side, or for a
    /// [`weighted_straight_skeleton`] the time: that distance over the edge's speed.
    pub nodes: Vec<(Point2, Scalar)>,
    /// The lines between them.
    pub arcs: Vec<SkeletonArc>,
    /// For each edge of the polygon, ring by ring and by its first corner, the nodes round what it
    /// sweeps, counter-clockwise. Together they cover the polygon once. An edge that stands still sweeps
    /// nothing: its nodes all lie on its line, and with their heights they are the outline of the upright
    /// gable over it, counter-clockwise seen from outside.
    pub faces: Vec<Vec<usize>>,
}

/// A line of a skeleton between two faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SkeletonArc {
    /// Its nodes, the lower first; of a ridge either.
    pub nodes: [usize; 2],
    /// The edges whose faces meet there.
    pub edges: [usize; 2],
}

/// Why there is no skeleton.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SkeletonError {
    /// A ring has fewer than three corners, two in one place in a row, or no area; or a number is not
    /// finite.
    InvalidRing {
        /// The ring, the outer one zero.
        ring: usize,
    },
    /// Two edges cross or touch.
    Crossing {
        /// The edges, counted over all rings.
        edges: [usize; 2],
    },
    /// A hole lies outside the outer ring or in another hole.
    Misplaced {
        /// The hole's ring, the first hole one.
        ring: usize,
    },
    /// Corners and edges came so near each other that rounding would tell what happens.
    Undecided,
    /// A speed is missing, not finite, or less than zero; or there is one more than edges.
    InvalidSpeed {
        /// The edge, counted over all rings.
        edge: usize,
    },
    /// All edges stand still.
    Still,
    /// Two edges of unlike speed on one line are or come next to each other: how the corner between them
    /// moves is anyone's choice.
    Unlike {
        /// The edges, counted over all rings.
        edges: [usize; 2],
    },
    /// What is left lies between edges that stand still, so nothing covers it.
    Open {
        /// One of the edges round it.
        edge: usize,
    },
    /// An edge sweeps parts that do not hang together, or one with a hole.
    Divided {
        /// The edge.
        edge: usize,
    },
}

impl fmt::Display for SkeletonError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidRing { ring } => write!(f, "ring {ring} is no polygon"),
            Self::Crossing { edges: [a, b] } => write!(f, "edges {a} and {b} cross or touch"),
            Self::Misplaced { ring } => write!(f, "hole {ring} is not in the polygon"),
            Self::InvalidSpeed { edge } => write!(f, "edge {edge} has no speed of zero or more"),
            Self::Still => f.write_str("no edge moves"),
            Self::Unlike { edges: [a, b] } => {
                write!(f, "edges {a} and {b} of unlike speed meet on one line")
            }
            Self::Open { edge } => write!(f, "the part at edge {edge} is closed by no moving edge"),
            Self::Divided { edge } => write!(f, "what edge {edge} sweeps is not one simple part"),
            Self::Undecided => f.write_str("what happens next cannot be told but for rounding"),
        }
    }
}

impl std::error::Error for SkeletonError {}

/// The straight skeleton inside a polygon: an outer ring and any holes, each either way round.
///
/// ```
/// use axiolid_core::Point2;
/// use axiolid_overlay::straight_skeleton;
///
/// let house = [(0.0, 0.0), (10.0, 0.0), (10.0, 6.0), (0.0, 6.0)].map(|(x, y)| Point2::new(x, y));
/// let roof = straight_skeleton(&house, &[])?;
/// // The ridge: four units long, three up.
/// let ridge = &roof.nodes[4..];
/// assert_eq!(ridge.len(), 2);
/// assert!(ridge.iter().all(|(_, height)| (height - 3.0).abs() < 1e-12));
/// assert!((ridge[0].0.distance(ridge[1].0) - 4.0).abs() < 1e-12);
/// # Ok::<(), axiolid_overlay::SkeletonError>(())
/// ```
///
/// # Errors
///
/// [`SkeletonError`]: rings that are no polygons, edges that cross or touch, and what rounding would
/// have to decide.
///
/// The work grows faster than the square of the corners: a thousand take seconds.
pub fn straight_skeleton(
    outer: &[Point2],
    holes: &[Vec<Point2>],
) -> Result<Skeleton, SkeletonError> {
    let mut front = Front::new(outer, holes, None, false)?;
    front.run(Scalar::INFINITY)?;
    front.skeleton()
}

/// The straight skeleton inside a polygon whose edges move at speeds of their own: a roof with a pitch or a
/// gable for each edge (#572).
///
/// `speeds` tells for each edge, ring by ring and by its first corner, how far it moves inwards in a unit of
/// time, which is the height of a node. A roof that rises by `m` in one has the speed `1 / m`, and a gable
/// zero. All alike and one, it is [`straight_skeleton`].
///
/// ```
/// use axiolid_core::Point2;
/// use axiolid_overlay::weighted_straight_skeleton;
///
/// let house = [(0.0, 0.0), (10.0, 0.0), (10.0, 8.0), (0.0, 8.0)].map(|(x, y)| Point2::new(x, y));
/// // Three up in four along, between gables on the short sides.
/// let (roof, gable) = (4.0 / 3.0, 0.0);
/// let house = weighted_straight_skeleton(&house, &[], &[roof, gable, roof, gable])?;
/// let ridge = &house.nodes[4..];
/// assert!(ridge.iter().all(|(_, height)| (height - 3.0).abs() < 1e-12));
/// assert!((ridge[0].0.distance(ridge[1].0) - 10.0).abs() < 1e-12);
/// # Ok::<(), axiolid_overlay::SkeletonError>(())
/// ```
///
/// Where an edge that stands still and a moving one meet in a hollow corner, the moving one goes on along the
/// other's line: the upright wall over the gable goes on into the house.
///
/// # Errors
///
/// As [`straight_skeleton`], and for speeds that are none, edges of unlike speed next to each other on one
/// line, now or later, parts no moving edge closes, and edges that sweep more than one part.
pub fn weighted_straight_skeleton(
    outer: &[Point2],
    holes: &[Vec<Point2>],
    speeds: &[Scalar],
) -> Result<Skeleton, SkeletonError> {
    let count = outer.len() + holes.iter().map(Vec::len).sum::<usize>();
    let bad = speeds.iter().position(|s| !(s.is_finite() && *s >= 0.0));
    if let Some(edge) = bad.or((speeds.len() != count).then_some(speeds.len().min(count))) {
        return Err(SkeletonError::InvalidSpeed { edge });
    }
    let fastest = speeds.iter().copied().fold(0.0, Scalar::max);
    if fastest == 0.0 {
        return Err(SkeletonError::Still);
    }
    // At one for the fastest, distances and times are of a size.
    let even: Vec<Scalar> = speeds.iter().map(|s| s / fastest).collect();
    let mut front = Front::new(outer, holes, Some(&even), false)?;
    front.run(Scalar::INFINITY)?;
    let mut skeleton = front.skeleton()?;
    skeleton.nodes.iter_mut().for_each(|n| n.1 /= fastest);
    Ok(skeleton)
}

/// The polygon with its edges moved inwards by a distance, or outwards for less than nothing, corners
/// left sharp: the rings of what is left, outer ones counter-clockwise and holes clockwise.
///
/// Moved inwards it may fall into pieces or go; moved outwards holes may close. Outwards a sharp corner
/// goes out far.
///
/// # Errors
///
/// As [`straight_skeleton`].
pub fn mitred_offset(
    outer: &[Point2],
    holes: &[Vec<Point2>],
    inwards: Scalar,
) -> Result<Vec<Vec<Point2>>, SkeletonError> {
    if !inwards.is_finite() {
        return Err(SkeletonError::InvalidRing { ring: 0 });
    }
    let out = inwards < 0.0;
    let mut front = Front::new(outer, holes, None, out)?;
    front.run(inwards.abs())?;
    let mut rings: Vec<Vec<Point2>> = front
        .loops
        .iter()
        .map(|l| l.iter().map(|&v| front.at(v)).collect())
        .collect();
    if out {
        // Seen from outside the rings run the other way.
        rings.iter_mut().for_each(|r| r.reverse());
    }
    Ok(rings)
}

/// An edge of the polygon: `inward . p = off + speed * time` is where it is.
#[derive(Debug, Clone, Copy)]
struct Line {
    inward: Vec2,
    off: Scalar,
    speed: Scalar,
}

/// A corner on its way.
#[derive(Debug, Clone, Copy)]
struct Corner {
    node: usize,
    since: Scalar,
    from: Point2,
    speed: Vec2,
    /// The edges that end and start there.
    edges: [usize; 2],
}

struct Front {
    lines: Vec<Line>,
    corners: Vec<Corner>,
    /// The outline by its corners, what is inside to the left.
    loops: Vec<Vec<usize>>,
    time: Scalar,
    nodes: Vec<(Point2, Scalar)>,
    arcs: Vec<SkeletonArc>,
    /// Per edge the lines round its face, each the way round it.
    around: Vec<Vec<[usize; 2]>>,
    /// Places nearer than this are one.
    near: Scalar,
}

/// A piece of the outline between two places, of an edge.
#[derive(Debug, Clone, Copy)]
struct Piece {
    ends: [usize; 2],
    edge: usize,
}

fn area(ring: &[Point2]) -> Scalar {
    let start = ring[0];
    let sum =
        (0..ring.len()).map(|k| (ring[k] - start).perp_dot(ring[(k + 1) % ring.len()] - start));
    0.5 * sum.sum::<Scalar>()
}

impl Front {
    fn new(
        outer: &[Point2],
        holes: &[Vec<Point2>],
        speeds: Option<&[Scalar]>,
        out: bool,
    ) -> Result<Self, SkeletonError> {
        let mut front = Self {
            lines: Vec::new(),
            corners: Vec::new(),
            loops: Vec::new(),
            time: 0.0,
            nodes: Vec::new(),
            arcs: Vec::new(),
            around: Vec::new(),
            near: 0.0,
        };
        let mut far: Scalar = 0.0;
        for (ring, points) in std::iter::once(outer)
            .chain(holes.iter().map(Vec::as_slice))
            .enumerate()
        {
            let bad = SkeletonError::InvalidRing { ring };
            let count = points.len();
            if count < 3 || !points.iter().all(|p| p.is_finite()) {
                return Err(bad);
            }
            let size = points
                .iter()
                .map(|p| p.distance(points[0]))
                .fold(0.0, Scalar::max);
            far = far.max(size);
            let turned = area(points);
            if turned.abs() <= 1e-14 * size * size {
                return Err(bad);
            }
            // What is inside lies to the left of the outer ring counter-clockwise and of holes clockwise;
            // what is outside the other way.
            let wanted = (ring == 0) != out;
            let first = front.nodes.len();
            front.nodes.extend(points.iter().map(|p| (*p, 0.0)));
            // Edge `k` goes from corner `k` to the next, however the ring is given.
            let forward = (turned > 0.0) == wanted;
            for k in 0..count {
                let (a, b) = (points[k], points[(k + 1) % count]);
                let along = b - a;
                if along.length() <= 1e-14 * size {
                    return Err(bad);
                }
                let left = along.perp().normalize();
                let inward = if forward { left } else { -left };
                let speed = speeds.map_or(1.0, |s| s[front.lines.len()]);
                front.lines.push(Line {
                    inward,
                    off: inward.dot(a.midpoint(b)),
                    speed,
                });
                front.around.push(vec![if forward {
                    [first + k, first + (k + 1) % count]
                } else {
                    [first + (k + 1) % count, first + k]
                }]);
            }
            let mut around = Vec::with_capacity(count);
            for k in 0..count {
                let (before, after) = (first + (k + count - 1) % count, first + k);
                let edges = if forward {
                    [before, after]
                } else {
                    [after, before]
                };
                around.push(front.corner(first + k, edges)?);
            }
            if !forward {
                around.reverse();
            }
            front.loops.push(around);
        }
        front.near = 1e-9 * far;
        front.apart()?;
        // No edges cross, so one corner tells for all of a hole.
        for (k, hole) in holes.iter().enumerate() {
            let within = |ring: &[Point2]| holds(ring, hole[0]);
            let other = holes.iter().enumerate().any(|(j, h)| j != k && within(h));
            if !within(outer) || other {
                return Err(SkeletonError::Misplaced { ring: k + 1 });
            }
        }
        Ok(front)
    }

    /// That no two edges cross or touch, but neighbours in their corner.
    fn apart(&self) -> Result<(), SkeletonError> {
        let edges: Vec<[usize; 2]> = self.around.iter().map(|a| a[0]).collect();
        let at = |n: usize| self.nodes[n].0;
        for (i, &[a, b]) in edges.iter().enumerate() {
            for (j, &[c, d]) in edges.iter().enumerate().skip(i + 1) {
                let shared = [a, b].iter().filter(|v| [c, d].contains(v)).count();
                let (p, q, r, s) = (at(a), at(b), at(c), at(d));
                let touch = if shared == 1 {
                    // Neighbours may not run back over each other.
                    let corner = if a == c || a == d { a } else { b };
                    let (one, two) = (
                        if a == corner { q } else { p },
                        if c == corner { s } else { r },
                    );
                    let (u, v) = (one - at(corner), two - at(corner));
                    u.perp_dot(v).abs() <= 1e-12 * u.length() * v.length() && u.dot(v) > 0.0
                } else {
                    distance(p, q, r, s) <= self.near
                };
                if touch {
                    return Err(SkeletonError::Crossing { edges: [i, j] });
                }
            }
        }
        Ok(())
    }

    /// A corner that starts at a node now, between two edges.
    fn corner(&mut self, node: usize, edges: [usize; 2]) -> Result<usize, SkeletonError> {
        let [one, two] = edges.map(|e| self.lines[e]);
        let turn = one.inward.perp_dot(two.inward);
        // Both edges come on by their own: `inward . speed` is that.
        let speed = if turn.abs() > 1e-12 {
            (two.inward * one.speed - one.inward * two.speed).perp() * (-1.0 / turn)
        } else if (one.speed - two.speed).abs() <= 1e-12 {
            one.inward * one.speed
        } else {
            return Err(SkeletonError::Unlike { edges });
        };
        self.corners.push(Corner {
            node,
            since: self.time,
            from: self.nodes[node].0,
            speed,
            edges,
        });
        Ok(self.corners.len() - 1)
    }

    fn at(&self, corner: usize) -> Point2 {
        let c = &self.corners[corner];
        c.from + c.speed * (self.time - c.since)
    }

    /// Whether what is inside turns more than half round a corner.
    fn hollow(&self, corner: usize) -> bool {
        let [one, two] = self.corners[corner].edges.map(|e| self.lines[e].inward);
        one.perp_dot(two) < -1e-12
    }

    /// Move on until all is gone, or to a time.
    fn run(&mut self, until: Scalar) -> Result<(), SkeletonError> {
        // Every event takes an edge or divides the outline: there are not many more than corners.
        let most = 20 * (self.lines.len() + 10);
        for _ in 0..most {
            if self.loops.is_empty() {
                return Ok(());
            }
            let next = self.next_event();
            if next > until {
                self.time = until;
                return Ok(());
            }
            if !next.is_finite() {
                return Err(self.left_open().unwrap_or(SkeletonError::Undecided));
            }
            self.time = next;
            self.settle()?;
        }
        Err(SkeletonError::Undecided)
    }

    /// What is left between edges that all stand still.
    fn left_open(&self) -> Option<SkeletonError> {
        let edge = |&c: &usize| self.corners[c].edges[1];
        let still = |ring: &&Vec<usize>| ring.iter().all(|c| self.lines[edge(c)].speed == 0.0);
        let ring = self.loops.iter().find(still)?;
        Some(SkeletonError::Open {
            edge: edge(ring.first()?),
        })
    }

    /// When an edge next shrinks to nothing or a hollow corner meets an edge.
    fn next_event(&self) -> Scalar {
        let mut next = Scalar::INFINITY;
        let mut sides = Vec::new();
        for ring in &self.loops {
            for (k, &a) in ring.iter().enumerate() {
                let b = ring[(k + 1) % ring.len()];
                sides.push((a, b, self.corners[a].edges[1]));
            }
        }
        for &(a, b, edge) in &sides {
            let along = -self.lines[edge].inward.perp();
            let long = (self.at(b) - self.at(a)).dot(along);
            let shrinks = (self.corners[a].speed - self.corners[b].speed).dot(along);
            if shrinks > 1e-14 {
                next = next.min(self.time + (long / shrinks).max(0.0));
            }
        }
        for &v in self.loops.iter().flatten().filter(|&&v| self.hollow(v)) {
            let (p, speed) = (self.at(v), self.corners[v].speed);
            for &(a, b, edge) in sides.iter().filter(|s| s.0 != v && s.1 != v) {
                let line = self.lines[edge];
                let gap = line.inward.dot(p) - line.off - line.speed * self.time;
                let closes = line.speed - line.inward.dot(speed);
                // From behind it is no meeting: the edge is met on the side it moves to.
                if closes <= 1e-14 || gap < -self.near {
                    continue;
                }
                let wait = (gap / closes).max(0.0);
                if self.time + wait >= next {
                    continue;
                }
                let along = -line.inward.perp();
                let there = |c: usize| (self.at(c) + self.corners[c].speed * wait).dot(along);
                let at = (p + speed * wait).dot(along);
                if at >= there(a) - self.near && at <= there(b) + self.near {
                    next = self.time + wait;
                }
            }
        }
        next
    }

    /// Put the outline together anew as it lies now.
    fn settle(&mut self) -> Result<(), SkeletonError> {
        // Places: corners within reach of each other are in one.
        let all: Vec<usize> = self.loops.iter().flatten().copied().collect();
        let at: Vec<Point2> = all.iter().map(|&c| self.at(c)).collect();
        let mut place: Vec<usize> = (0..all.len()).collect();
        // Between corners of edges that all but run along each other a place is known less well.
        let near = 4.0 * self.near;
        for i in 0..all.len() {
            for j in 0..i {
                if at[i].distance(at[j]) <= near && place[i] != place[j] {
                    let (keep, drop) = (place[i].min(place[j]), place[i].max(place[j]));
                    place
                        .iter_mut()
                        .filter(|p| **p == drop)
                        .for_each(|p| *p = keep);
                }
            }
        }
        // The outline's pieces, divided where a corner lies on them.
        let mut pieces = Vec::new();
        let mut touched = vec![false; all.len()];
        let mut first = 0;
        for ring in &self.loops {
            let count = ring.len();
            for k in 0..count {
                let (a, b) = (first + k, first + (k + 1) % count);
                let edge = self.corners[all[a]].edges[1];
                let (from, to) = (place[a], place[b]);
                let along = at[to] - at[from];
                let long = along.length();
                let mut on = vec![(0.0, from), (long, to)];
                if from != to {
                    let way = along / long;
                    for c in (0..all.len()).filter(|&c| place[c] == c && c != from && c != to) {
                        let off = at[c] - at[from];
                        let x = off.dot(way);
                        if x > 0.0 && x < long && off.perp_dot(way).abs() <= near {
                            on.push((x, c));
                            touched[c] = true;
                        }
                    }
                }
                on.sort_by(|a, b| a.0.total_cmp(&b.0));
                pieces.extend(on.windows(2).map(|w| Piece {
                    ends: [w[0].1, w[1].1],
                    edge,
                }));
            }
            first += count;
        }
        // Places where something happens become nodes: more than one corner, or one on an edge.
        let mut members = vec![0; all.len()];
        place.iter().for_each(|&p| members[p] += 1);
        let mut node = vec![usize::MAX; all.len()];
        for p in (0..all.len()).filter(|&p| place[p] == p && (members[p] > 1 || touched[p])) {
            node[p] = self.nodes.len();
            self.nodes.push((at[p], self.time));
        }
        if node.iter().all(|&n| n == usize::MAX) {
            return Err(SkeletonError::Undecided);
        }
        for (k, &c) in all.iter().enumerate() {
            let to = node[place[k]];
            if to != usize::MAX {
                let Corner { node, edges, .. } = self.corners[c];
                self.arc([node, to], edges);
            }
        }
        // Edges shrunk to nothing go, and two on each other from either side leave a ridge.
        pieces.retain(|p| p.ends[0] != p.ends[1]);
        let mut left: Vec<Piece> = Vec::with_capacity(pieces.len());
        for piece in pieces {
            let [a, b] = piece.ends;
            if let Some(k) = left.iter().position(|q| q.ends == [b, a]) {
                let other = left.swap_remove(k);
                for p in [a, b]
                    .into_iter()
                    .filter(|&p| node[p] == usize::MAX)
                    .collect::<Vec<_>>()
                {
                    node[p] = self.nodes.len();
                    self.nodes.push((at[p], self.time));
                    for (_, &c) in all.iter().enumerate().filter(|(k, _)| place[*k] == p) {
                        let Corner {
                            node: from, edges, ..
                        } = self.corners[c];
                        self.arc([from, node[p]], edges);
                    }
                }
                self.ridge([node[a], node[b]], [piece.edge, other.edge]);
            } else {
                left.push(piece);
            }
        }
        // Corners that nothing happened to go on; at nodes others start.
        let mut old = vec![usize::MAX; all.len()];
        all.iter()
            .enumerate()
            .filter(|(k, _)| members[place[*k]] == 1)
            .for_each(|(k, &c)| old[k] = c);
        let rings = rings(&left, |p| at[p]).ok_or(SkeletonError::Undecided)?;
        self.loops.clear();
        for ring in rings {
            let count = ring.len();
            let mut corners = Vec::with_capacity(count);
            for k in 0..count {
                let (before, after) = (left[ring[(k + count - 1) % count]], left[ring[k]]);
                let p = after.ends[0];
                if node[p] == usize::MAX {
                    corners.push(old[p]);
                } else if before.edge != after.edge {
                    corners.push(self.corner(node[p], [before.edge, after.edge])?);
                }
            }
            if corners.len() < 2 {
                return Err(SkeletonError::Undecided);
            }
            self.loops.push(corners);
        }
        Ok(())
    }

    /// Note what a corner drew.
    fn arc(&mut self, nodes: [usize; 2], edges: [usize; 2]) {
        if nodes[0] == nodes[1] {
            return;
        }
        self.arcs.push(SkeletonArc { nodes, edges });
        // Up where the edge before ends, and down where the next starts.
        self.around[edges[0]].push(nodes);
        self.around[edges[1]].push([nodes[1], nodes[0]]);
    }

    /// Note where two edges met all along.
    fn ridge(&mut self, nodes: [usize; 2], edges: [usize; 2]) {
        self.arcs.push(SkeletonArc { nodes, edges });
        self.around[edges[0]].push([nodes[1], nodes[0]]);
        self.around[edges[1]].push(nodes);
    }

    fn skeleton(self) -> Result<Skeleton, SkeletonError> {
        let mut faces = Vec::with_capacity(self.around.len());
        for (edge, around) in self.around.iter().enumerate() {
            let pieces: Vec<Piece> = around.iter().map(|&ends| Piece { ends, edge: 0 }).collect();
            // At a gable's nodes, all in a line, one piece ends and one starts, so there is no angle to tell.
            let mut all = rings(&pieces, |n| self.nodes[n].0).ok_or(SkeletonError::Undecided)?;
            // One ring, from the edge itself on.
            let (Some(mut ring), None) = (all.pop(), all.pop()) else {
                return Err(SkeletonError::Divided { edge });
            };
            let start = ring
                .iter()
                .position(|&k| k == 0)
                .ok_or(SkeletonError::Undecided)?;
            ring.rotate_left(start);
            faces.push(ring.into_iter().map(|k| pieces[k].ends[0]).collect());
        }
        Ok(Skeleton {
            nodes: self.nodes,
            arcs: self.arcs,
            faces,
        })
    }
}

/// Pieces put together to rings, by their numbers. Where rings touch in a place each goes on so that
/// what lies between, to the left, is one.
fn rings(pieces: &[Piece], at: impl Fn(usize) -> Point2) -> Option<Vec<Vec<usize>>> {
    let mut used = vec![false; pieces.len()];
    let mut out = Vec::new();
    for first in 0..pieces.len() {
        if used[first] {
            continue;
        }
        let mut ring = Vec::new();
        let mut now = first;
        loop {
            used[now] = true;
            ring.push(now);
            let [from, here] = pieces[now].ends;
            let back = at(from) - at(here);
            // The first on turning to the right from where it came.
            let turn = |k: usize| {
                let way = at(pieces[k].ends[1]) - at(here);
                let angle = -back.angle_to(way);
                if angle <= 1e-12 {
                    angle + core::f64::consts::TAU
                } else {
                    angle
                }
            };
            let next = (0..pieces.len())
                .filter(|&k| pieces[k].ends[0] == here && (!used[k] || k == first));
            let next = next.min_by(|&a, &b| turn(a).total_cmp(&turn(b)))?;
            if next == first {
                break;
            }
            now = next;
        }
        out.push(ring);
    }
    Some(out)
}

/// Whether a point that is on no edge lies in a ring.
fn holds(ring: &[Point2], p: Point2) -> bool {
    let mut inside = false;
    for (k, a) in ring.iter().enumerate() {
        let b = ring[(k + 1) % ring.len()];
        if (a.y > p.y) != (b.y > p.y) {
            let right = (b - *a).perp_dot(p - *a) > 0.0;
            inside ^= right == (b.y > a.y);
        }
    }
    inside
}

/// How far two segments are apart, nothing where they cross.
fn distance(p: Point2, q: Point2, r: Point2, s: Point2) -> Scalar {
    let side = |a: Point2, b: Point2, c: Point2| (b - a).perp_dot(c - a);
    if side(p, q, r) * side(p, q, s) < 0.0 && side(r, s, p) * side(r, s, q) < 0.0 {
        return 0.0;
    }
    let to = |x: Point2, a: Point2, b: Point2| {
        let along = b - a;
        let t = ((x - a).dot(along) / along.length_squared()).clamp(0.0, 1.0);
        x.distance(a + along * t)
    };
    to(p, r, s)
        .min(to(q, r, s))
        .min(to(r, p, q))
        .min(to(s, p, q))
}
