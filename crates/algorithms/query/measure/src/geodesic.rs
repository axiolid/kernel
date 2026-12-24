//! Shortest ways over a triangle mesh (#130).
//!
//! A shortest way crosses triangles in straight lines and stays straight when they are unfolded about the
//! edges it crosses. It bends only at vertices round which the surface has more than a full turn, and at
//! its boundary. So what a source reaches over an edge is a *window*: an interval of the edge and the
//! place of the source, unfolded into the plane. Windows are carried from triangle to triangle, nearest
//! first, and dropped where a vertex nearby shows a shorter way: Xin and Wang, "Improving Chen and Han's
//! algorithm on the discrete geodesic problem" (2009). Distances are those of the mesh as it is, but for
//! rounding, and no approximation of a smooth surface's.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};
use std::fmt;

use axiolid_core::{Point2, Point3, Scalar};
use axiolid_mesh::TriMesh;

/// The most windows a search keeps, unless told otherwise: some gigabytes of them.
pub const MAX_WINDOWS: usize = 20_000_000;

/// Why no shortest ways were found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum GeodesicError {
    /// No vertex to start from, or one that is not in the mesh.
    NoSource,
    /// A position of a triangle is not finite.
    NonFinite,
    /// A triangle has a corner that is not in the mesh, or no area.
    DegenerateTriangle {
        /// Its place in the index buffer.
        triangle: usize,
    },
    /// An edge has more than two triangles, or two that run along it the same way.
    NotManifold {
        /// One of its triangles.
        triangle: usize,
    },
    /// The windows allowed were used up.
    TooManyWindows,
}

impl fmt::Display for GeodesicError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoSource => {
                f.write_str("a shortest way needs a vertex of the mesh to start from")
            }
            Self::NonFinite => f.write_str("the mesh's positions must be finite"),
            Self::DegenerateTriangle { triangle } => write!(f, "triangle {triangle} has no area"),
            Self::NotManifold { triangle } => {
                write!(f, "an edge of triangle {triangle} is not between two alike")
            }
            Self::TooManyWindows => f.write_str("the search needs more windows than allowed"),
        }
    }
}

impl std::error::Error for GeodesicError {}

/// The shortest ways from some vertices of a mesh to all of it; see [`geodesics`].
#[derive(Debug, Clone)]
pub struct Geodesics {
    distances: Vec<Scalar>,
    from: Vec<From>,
    windows: Vec<Window>,
    net: Net,
    positions: Vec<Point3>,
}

/// The shortest ways over a mesh from the nearest of some vertices.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_measure::geodesics;
/// use axiolid_mesh::TriMesh;
///
/// // Two walls of a box with a common edge: the way over them is straight when they are laid flat.
/// let corners = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 0.0, 1.0), (0.0, 0.0, 1.0), (1.0, 1.0, 0.0), (1.0, 1.0, 1.0)];
/// let corners = corners.map(|(x, y, z)| Point3::new(x, y, z)).to_vec();
/// let walls = TriMesh::new(corners, vec![0, 1, 2, 0, 2, 3, 1, 4, 5, 1, 5, 2]);
/// let ways = geodesics(&walls, &[0])?;
/// assert!((ways.distance(5) - 5.0_f64.sqrt()).abs() < 1e-12);
/// let way = ways.path(5);
/// assert!(way[1].distance(Point3::new(1.0, 0.0, 0.5)) < 1e-12);
/// # Ok::<(), axiolid_measure::GeodesicError>(())
/// ```
///
/// # Errors
///
/// [`GeodesicError`]: no source, positions that are not finite, triangles without an area, edges of more
/// than two triangles, and more than [`MAX_WINDOWS`].
pub fn geodesics(mesh: &TriMesh, sources: &[u32]) -> Result<Geodesics, GeodesicError> {
    geodesics_within(mesh, sources, Scalar::INFINITY, MAX_WINDOWS)
}

/// [`geodesics`] no farther than a distance, with no more than so many windows. Vertices beyond it are
/// infinitely far.
///
/// # Errors
///
/// As [`geodesics`].
pub fn geodesics_within(
    mesh: &TriMesh,
    sources: &[u32],
    reach: Scalar,
    max_windows: usize,
) -> Result<Geodesics, GeodesicError> {
    let net = Net::new(mesh)?;
    if sources.is_empty() || sources.iter().any(|&s| s as usize >= mesh.positions.len()) {
        return Err(GeodesicError::NoSource);
    }
    let mut search = Search {
        ways: Geodesics {
            distances: vec![Scalar::INFINITY; mesh.positions.len()],
            from: vec![From::Nowhere; mesh.positions.len()],
            windows: Vec::new(),
            net,
            positions: mesh.positions.clone(),
        },
        best: HashMap::new(),
        waiting: BinaryHeap::new(),
        max_windows,
    };
    for &source in sources {
        search.reach(source as usize, 0.0, From::Source);
    }
    while let Some(Next { near, what }) = search.waiting.pop() {
        if near > reach {
            break;
        }
        match what {
            What::Vertex(v) if near <= search.ways.distances[v] => search.leave(v)?,
            What::Vertex(_) => {}
            What::Window(w) => search.carry(w)?,
        }
    }
    let far = search.ways.distances.iter_mut().zip(&mut search.ways.from);
    for (distance, from) in far.filter(|(d, _)| **d > reach) {
        (*distance, *from) = (Scalar::INFINITY, From::Nowhere);
    }
    Ok(search.ways)
}

impl Geodesics {
    /// How far a vertex is from the nearest source, infinitely where no way leads.
    ///
    /// # Panics
    ///
    /// For a vertex that is not in the mesh.
    #[must_use]
    pub fn distance(&self, vertex: u32) -> Scalar {
        self.distances[vertex as usize]
    }

    /// The distance of every vertex.
    #[must_use]
    pub fn distances(&self) -> &[Scalar] {
        &self.distances
    }

    /// The way from the nearest source to a vertex: where it starts, crosses edges or bends, and ends.
    /// Empty where none leads.
    ///
    /// # Panics
    ///
    /// For a vertex that is not in the mesh.
    #[must_use]
    pub fn path(&self, vertex: u32) -> Vec<Point3> {
        let mut out = Vec::new();
        let mut at = vertex as usize;
        loop {
            match self.from[at] {
                From::Nowhere => return Vec::new(),
                From::Source => {
                    out.push(self.positions[at]);
                    break;
                }
                From::Along(before) => {
                    out.push(self.positions[at]);
                    at = before;
                }
                From::Over(window) => {
                    out.push(self.positions[at]);
                    at = self.unwound(window, &mut out);
                }
            }
        }
        out.reverse();
        out
    }

    /// Follow a vertex's window back to the vertex it comes from, adding where the way crosses edges.
    fn unwound(&self, window: usize, out: &mut Vec<Point3>) -> usize {
        let mut w = &self.windows[window];
        // The point the way goes to, in the plane of the window's triangle.
        let mut to = self.net.apex(w.side);
        loop {
            // Where the line to the source passes the edge.
            let part = to.y / (to.y - w.source.y);
            let x = (to.x + (w.source.x - to.x) * part).clamp(w.span.0, w.span.1);
            let [a, b] = self.net.ends(w.side).map(|v| self.positions[v]);
            let share = x / self.net.long[w.side];
            out.push(a + (b - a) * share);
            match w.before {
                Before::Vertex(v) => return v,
                Before::Window(before) => {
                    // The same place in the triangle the way was in before.
                    let there = self.net.twin[w.side].unwrap_or(w.side);
                    let back = self.net.long[there] - x;
                    w = &self.windows[before];
                    to = self.net.place(w.side, there, back);
                }
            }
        }
    }
}

/// How a vertex is reached.
#[derive(Debug, Clone, Copy, PartialEq)]
enum From {
    Nowhere,
    Source,
    /// Along the edge from a vertex.
    Along(usize),
    /// Over the edge of a window.
    Over(usize),
}

/// Where a window's source is reached through.
#[derive(Debug, Clone, Copy)]
enum Before {
    Vertex(usize),
    Window(usize),
}

/// What of a side of a triangle is seen in a straight line from a source on the other side of it.
#[derive(Debug, Clone, Copy)]
struct Window {
    /// The side the way enters its triangle by. In the plane of the triangle it runs from the origin
    /// along `x`, and the triangle lies above.
    side: usize,
    span: (Scalar, Scalar),
    /// The source's place there, below.
    source: Point2,
    /// How far that is from the nearest true source.
    start: Scalar,
    before: Before,
}

impl Window {
    fn at(&self, x: Scalar) -> Scalar {
        self.start + self.source.distance(Point2::new(x, 0.0))
    }

    fn nearest(&self) -> Scalar {
        self.at(self.source.x.clamp(self.span.0, self.span.1))
    }
}

/// The triangles by their sides: side `3 t + k` goes from corner `k` of triangle `t` to the next.
#[derive(Debug, Clone)]
struct Net {
    corners: Vec<usize>,
    long: Vec<Scalar>,
    /// The other side of the edge, if there is one.
    twin: Vec<Option<usize>>,
    /// Per vertex the sides that start at it.
    out: Vec<Vec<usize>>,
    /// Vertices ways may bend at.
    bends: Vec<bool>,
}

fn next(side: usize) -> usize {
    side - side % 3 + (side + 1) % 3
}

impl Net {
    fn new(mesh: &TriMesh) -> Result<Self, GeodesicError> {
        let count = mesh.positions.len();
        let corners: Vec<usize> = mesh.indices.iter().map(|&i| i as usize).collect();
        let mut long = Vec::with_capacity(corners.len());
        let mut out = vec![Vec::new(); count];
        let mut sides = HashMap::with_capacity(corners.len());
        let mut turn = vec![0.0; count];
        for (triangle, three) in corners.chunks(3).enumerate() {
            let bad = GeodesicError::DegenerateTriangle { triangle };
            if three.len() < 3 || three.iter().any(|&v| v >= count) {
                return Err(bad);
            }
            let at = [0, 1, 2].map(|k| mesh.positions[three[k]]);
            if at.iter().any(|p| !p.is_finite()) {
                return Err(GeodesicError::NonFinite);
            }
            let area = (at[1] - at[0]).cross(at[2] - at[0]).length();
            let most = (0..3)
                .map(|k| at[k].distance_squared(at[(k + 1) % 3]))
                .fold(0.0, Scalar::max);
            if area <= 1e-14 * most {
                return Err(bad);
            }
            for k in 0..3 {
                let (a, b, c) = (at[k], at[(k + 1) % 3], at[(k + 2) % 3]);
                long.push(a.distance(b));
                out[three[k]].push(3 * triangle + k);
                turn[three[k]] += (b - a).angle_between(c - a);
                if sides
                    .insert((three[k], three[(k + 1) % 3]), 3 * triangle + k)
                    .is_some()
                {
                    return Err(GeodesicError::NotManifold { triangle });
                }
            }
        }
        let twin: Vec<Option<usize>> = (0..corners.len())
            .map(|s| sides.get(&(corners[next(s)], corners[s])).copied())
            .collect();
        let mut bends: Vec<bool> = turn
            .iter()
            .map(|t| *t > core::f64::consts::TAU + 1e-10)
            .collect();
        for s in (0..twin.len()).filter(|&s| twin[s].is_none()) {
            bends[corners[s]] = true;
            bends[corners[next(s)]] = true;
        }
        // A vertex where fans of triangles touch, and only there: a way may go through it.
        for v in 0..count {
            let Some(&first) = out[v].first() else {
                continue;
            };
            let (mut side, mut fan) = (first, 0);
            while fan < out[v].len() {
                fan += 1;
                match twin[next(next(side))] {
                    Some(on) if on != first => side = on,
                    _ => break,
                }
            }
            bends[v] |= fan < out[v].len();
        }
        Ok(Self {
            corners,
            long,
            twin,
            out,
            bends,
        })
    }

    fn ends(&self, side: usize) -> [usize; 2] {
        [self.corners[side], self.corners[next(side)]]
    }

    /// The corner across a side, in the triangle's plane laid along it.
    fn apex(&self, side: usize) -> Point2 {
        let (a, b, c) = (
            self.long[side],
            self.long[next(side)],
            self.long[next(next(side))],
        );
        let x = (a * a + c * c - b * b) / (2.0 * a);
        Point2::new(x, (c * c - x * x).max(0.0).sqrt())
    }

    /// A place so far along another side of a triangle, in its plane laid along `base`.
    fn place(&self, base: usize, side: usize, along: Scalar) -> Point2 {
        let apex = self.apex(base);
        let share = along / self.long[side];
        if side == next(base) {
            Point2::new(self.long[base], 0.0).lerp(apex, share)
        } else {
            apex.lerp(Point2::ZERO, share)
        }
    }
}

/// What is looked at next, the nearest first.
struct Next {
    near: Scalar,
    what: What,
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum What {
    Vertex(usize),
    Window(usize),
}

impl PartialEq for Next {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Next {}
impl PartialOrd for Next {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Next {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .near
            .total_cmp(&self.near)
            .then_with(|| other.what.cmp(&self.what))
    }
}

struct Search {
    ways: Geodesics,
    /// Per side, of the windows over it that saw the corner across the nearest: how far that was, and
    /// where on the side the way there passed.
    best: HashMap<usize, (Scalar, Scalar)>,
    waiting: BinaryHeap<Next>,
    max_windows: usize,
}

impl Search {
    /// Note a way to a vertex if it is shorter than the one known.
    fn reach(&mut self, v: usize, far: Scalar, from: From) {
        if far >= self.ways.distances[v] {
            return;
        }
        self.ways.distances[v] = far;
        self.ways.from[v] = from;
        if from == From::Source || self.ways.net.bends[v] {
            self.waiting.push(Next {
                near: far,
                what: What::Vertex(v),
            });
        }
    }

    /// Go on from a vertex: along its edges, and over the sides across from it.
    fn leave(&mut self, v: usize) -> Result<(), GeodesicError> {
        let start = self.ways.distances[v];
        for k in 0..self.ways.net.out[v].len() {
            let side = self.ways.net.out[v][k];
            let net = &self.ways.net;
            let (one, two) = (net.ends(side)[1], net.ends(next(side))[1]);
            let (to_one, to_two) = (net.long[side], net.long[next(next(side))]);
            let across = next(side);
            let twin = net.twin[across];
            let long = net.long[across];
            let apex = net.apex(across);
            self.reach(one, start + to_one, From::Along(v));
            self.reach(two, start + to_two, From::Along(v));
            if let Some(twin) = twin {
                // Seen from the other triangle the side runs the other way, and the vertex is below.
                let source = Point2::new(long - apex.x, -apex.y);
                self.add(Window {
                    side: twin,
                    span: (0.0, long),
                    source,
                    start,
                    before: Before::Vertex(v),
                })?;
            }
        }
        Ok(())
    }

    fn add(&mut self, window: Window) -> Result<(), GeodesicError> {
        if self.beaten(&window) {
            return Ok(());
        }
        if self.ways.windows.len() >= self.max_windows {
            return Err(GeodesicError::TooManyWindows);
        }
        self.ways.windows.push(window);
        self.waiting.push(Next {
            near: window.nearest(),
            what: What::Window(self.ways.windows.len() - 1),
        });
        Ok(())
    }

    /// Whether every way through a window is longer than one by a corner of its triangle.
    fn beaten(&self, w: &Window) -> bool {
        let net = &self.ways.net;
        let long = net.long[w.side];
        let far = |v: usize| self.ways.distances[v];
        let [a, b] = net.ends(w.side);
        // By what rounding may tell wrong.
        let sure = |one: Scalar, other: Scalar| one + 1e-12 * (one + long) < other;
        let (low, high) = (w.at(w.span.0), w.at(w.span.1));
        sure(far(a) + w.span.1, high) || sure(far(b) + long - w.span.0, low)
    }

    /// Carry a window over its triangle to the other two sides.
    fn carry(&mut self, index: usize) -> Result<(), GeodesicError> {
        let w = self.ways.windows[index];
        if self.beaten(&w) {
            return Ok(());
        }
        let net = &self.ways.net;
        let long = net.long[w.side];
        let apex = net.apex(w.side);
        let s = w.source;
        // Which side of a line from the source a point is: above nothing to its left.
        let left = |through: Scalar, p: Point2| (Point2::new(through, 0.0) - s).perp_dot(p - s);
        let slack = 1e-12 * long * (s.distance(apex) + long);
        let (from_low, from_high) = (left(w.span.0, apex), left(w.span.1, apex));
        let sees = from_low <= slack && from_high >= -slack;
        let corner = net.ends(next(w.side))[1];
        let (mut to_left, mut to_right) = (from_high < slack || sees, from_low > -slack || sees);
        // The apex to the left of all is passed on its right: only the side from it on is met.
        if !sees {
            to_left = from_high < 0.0;
            to_right = from_low > 0.0;
        }
        if sees {
            let far = w.start + s.distance(apex);
            let passes = s.x + (apex.x - s.x) * (-s.y) / (apex.y - s.y);
            match self.best.get(&w.side) {
                // Another window sees the corner nearer: this one is of use on its own side alone.
                // Two that see it along one line are as near but for rounding, and both of use.
                Some(&(other, there)) if other + 1e-12 * (other + long) < far => {
                    (to_left, to_right) = (passes <= there, passes >= there);
                }
                Some(&(other, _)) if other <= far => {}
                _ => {
                    self.best.insert(w.side, (far, passes));
                }
            }
            self.reach(corner, far, From::Over(index));
        }
        // From the origin to the corner, and from there to the end: as sides of the triangle these are the
        // last, which runs back from the corner, and the one between.
        let last = next(next(w.side));
        if to_left {
            self.pass(index, last, [apex, Point2::ZERO], 0.0)?;
        }
        if to_right {
            let side = next(w.side);
            let beyond = self.ways.net.long[side];
            self.pass(index, side, [Point2::new(long, 0.0), apex], beyond)?;
        }
        Ok(())
    }

    /// The part of a window that reaches a side, which runs from one point to another in its plane, the
    /// corner across at `corner` along it. A line that misses the side does so beyond that corner.
    fn pass(
        &mut self,
        index: usize,
        side: usize,
        [from, to]: [Point2; 2],
        corner: Scalar,
    ) -> Result<(), GeodesicError> {
        let w = self.ways.windows[index];
        let Some(twin) = self.ways.net.twin[side] else {
            return Ok(());
        };
        let long = self.ways.net.long[side];
        let way = (to - from) / long;
        // Where a line from the source through the side it came by meets this one.
        let meets = |through: Scalar| {
            let ray = Point2::new(through, 0.0) - w.source;
            let across = way.perp_dot(ray);
            let off = w.source - from;
            // How far along the ray, and along the side.
            let (reach, along) = (way.perp_dot(-off) / across, off.perp_dot(ray) / across);
            if reach > 0.0 && along.is_finite() {
                along.clamp(0.0, long)
            } else {
                corner
            }
        };
        let (a, b) = (meets(w.span.1), meets(w.span.0));
        let (a, b) = (a.min(b), a.max(b));
        if b - a <= 1e-13 * long {
            return Ok(());
        }
        // Seen from the triangle beyond the side runs the other way.
        let off = w.source - from;
        let source = Point2::new(long - off.dot(way), -way.perp_dot(off).abs());
        self.add(Window {
            side: twin,
            span: (long - b, long - a),
            source,
            start: w.start,
            before: Before::Window(index),
        })
    }
}
