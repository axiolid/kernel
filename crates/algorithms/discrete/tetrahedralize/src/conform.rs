//! A Delaunay tetrahedralization that has a given surface among its faces (#126).
//!
//! The surface is a set of triangles that meet in whole edges and corners. Triangles joined in one
//! plane are a *patch*, and an edge where the surface bends, ends or branches is a *crease*. Then,
//! until every triangle is a face:
//!
//! - each patch is kept Delaunay in its own plane, by turning edges over; where four corners lie on
//!   one circle, as a rectangle's do, the diagonal is taken that the tetrahedra have;
//! - a crease that is no edge of a tetrahedron is cut in the middle;
//! - with the creases there, a triangle that is no face gets the middle of its circle for a corner,
//!   or the crease before it is cut (Shewchuk 1998).
//!
//! Where faces meet at a small angle nobody has proved that this ends, so the points are bounded. It
//! ended for each of 12,000 solids cut from boxes and tetrahedra. Cutting creases on shells of radius a
//! power of two about the input's corners, as is done in the plane (Ruppert 1995), saved a twentieth of
//! the points and failed on four of them, so creases are cut in the middle.
//!
//! The result is Delaunay throughout, not only as seen past the surface: more points than a
//! constrained triangulation has, and none of its special cases. A cut point is rounded, so the
//! surface may bend there by a unit in the last place; every decision after that is about the
//! rounded point.

use std::collections::{BTreeSet, HashMap, HashSet};
use std::fmt;

use axiolid_core::{Point3, Vec3};
use axiolid_guarantees::Sign;
use axiolid_predicates::in_diametral_sphere;

use crate::delaunay::{Delaunay3, Delaunay3Error, Insertion, Tetrahedra};
use crate::sos::{collinear, orientation};

/// Why a surface was not made part of a triangulation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ConformError {
    /// The points were refused.
    Points(Delaunay3Error),
    /// A triangle names a point that was not given.
    MissingCorner {
        /// The triangle.
        triangle: usize,
    },
    /// The corners of a triangle lie in a line.
    FlatTriangle {
        /// The triangle.
        triangle: usize,
    },
    /// The points allowed were used up with this triangle, or a part of it, still missing. Triangles
    /// that cross, or that a point lies on, are never all there; those that meet at very small angles
    /// need many points.
    Unrecovered {
        /// The triangle.
        triangle: usize,
        /// The points in use.
        points: usize,
    },
}

impl fmt::Display for ConformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Points(error) => error.fmt(f),
            Self::MissingCorner { triangle } => {
                write!(f, "triangle {triangle} names a point that was not given")
            }
            Self::FlatTriangle { triangle } => {
                write!(f, "the corners of triangle {triangle} lie in a line")
            }
            Self::Unrecovered { triangle, points } => write!(
                f,
                "triangle {triangle} is not a face yet with {points} points in use"
            ),
        }
    }
}

impl std::error::Error for ConformError {}

impl From<Delaunay3Error> for ConformError {
    fn from(error: Delaunay3Error) -> Self {
        Self::Points(error)
    }
}

/// A Delaunay tetrahedralization with a surface among its faces.
#[derive(Debug, Clone, PartialEq)]
pub struct Conforming {
    /// The points: those given, by their indices, and then those added.
    pub points: Vec<Point3>,
    /// How many points were given.
    pub given: usize,
    /// The tetrahedra. Of points given twice they use the first.
    pub tetrahedra: Tetrahedra,
    /// The surface, each triangle a face of a tetrahedron and turning as the input's do.
    pub faces: Vec<[usize; 3]>,
    /// Per face the flat part of the input it belongs to: triangles joined over edges in one plane,
    /// by the first of them.
    pub patches: Vec<usize>,
    /// Per tetrahedron how often the surface winds round it: 1 inside a solid whose triangles turn
    /// counter-clockwise from outside, 0 outside. `None` for a surface with a boundary, or whose
    /// triangles do not turn alike.
    pub winding: Option<Vec<i32>>,
}

pub(crate) type Edge = [u32; 2];

pub(crate) fn edge(a: u32, b: u32) -> Edge {
    [a.min(b), a.max(b)]
}

pub(crate) fn sides([a, b, c]: [u32; 3]) -> [Edge; 3] {
    [edge(a, b), edge(b, c), edge(c, a)]
}

pub(crate) fn sorted(mut t: [u32; 3]) -> [u32; 3] {
    t.sort_unstable();
    t
}

/// A point this near to an edge, by its length, is put on it.
const BESIDE: f64 = 0.02;

/// Square to a triangle, with twice its area for its length.
fn normal(t: [u32; 3], points: &[Point3]) -> Vec3 {
    let [a, b, c] = t.map(|v| points[v as usize]);
    (b - a).cross(c - a)
}

/// Where the way to a point in a patch ends.
enum Stop {
    /// In a triangle.
    Inside(u32),
    /// On an edge inside the patch.
    On(Edge),
    /// At the patch's outline, on it or before it.
    Crease(Edge),
}

/// The surface while it is cut.
pub(crate) struct Surface {
    pub(crate) triangles: Vec<[u32; 3]>,
    /// Per triangle its patch.
    pub(crate) patches: Vec<usize>,
    /// Per patch, by its number, the normal of its largest triangle: that of a thin one is no guide.
    normals: Vec<Vec3>,
    /// The triangles at each edge, ascending.
    pub(crate) at: HashMap<Edge, BTreeSet<u32>>,
    /// How far rounding moves a corner off the plane it is meant to be in.
    noise: f64,
}

impl Surface {
    fn new(triangles: Vec<[u32; 3]>, points: &[Point3]) -> Self {
        let mut all = Self {
            patches: (0..triangles.len()).collect(),
            normals: triangles.iter().map(|&t| normal(t, points)).collect(),
            triangles,
            at: HashMap::new(),
            noise: 8.0
                * f64::EPSILON
                * points
                    .iter()
                    .map(|p| p.abs().max_element())
                    .fold(0.0, f64::max),
        };
        for k in 0..all.triangles.len() {
            all.link(k as u32);
        }
        // Patches: over each edge two triangles share, in one plane and unfolded.
        for start in 0..all.triangles.len() {
            if all.patches[start] != start {
                continue;
            }
            let mut pending = vec![start as u32];
            while let Some(k) = pending.pop() {
                for side in sides(all.triangles[k as usize]) {
                    let Some(other) = all.beside(k, side) else {
                        continue;
                    };
                    if all.patches[other as usize] == other as usize
                        && other as usize > start
                        && all.level(k, other, points)
                    {
                        all.patches[other as usize] = start;
                        let own = all.normals[other as usize];
                        if own.length_squared() > all.normals[start].length_squared() {
                            all.normals[start] = own;
                        }
                        pending.push(other);
                    }
                }
            }
        }
        all
    }

    fn link(&mut self, k: u32) {
        for side in sides(self.triangles[k as usize]) {
            self.at.entry(side).or_default().insert(k);
        }
    }

    fn unlink(&mut self, k: u32) {
        for side in sides(self.triangles[k as usize]) {
            if let Some(at) = self.at.get_mut(&side) {
                at.remove(&k);
                if at.is_empty() {
                    self.at.remove(&side);
                }
            }
        }
    }

    /// The one other triangle at an edge of `k`.
    fn beside(&self, k: u32, side: Edge) -> Option<u32> {
        let at = &self.at[&side];
        (at.len() == 2).then(|| at.iter().copied().find(|&t| t != k))?
    }

    fn apex(&self, k: u32, side: Edge) -> u32 {
        let t = self.triangles[k as usize];
        t.into_iter().find(|v| !side.contains(v)).unwrap_or(t[0])
    }

    fn normal_of(&self, k: u32) -> Vec3 {
        self.normals[self.patches[k as usize]]
    }

    /// Whether two triangles that share an edge run on in one plane, turning alike.
    fn level(&self, k: u32, other: u32, points: &[Point3]) -> bool {
        let [s, t] = [k, other].map(|k| self.triangles[k as usize]);
        let at = |v: u32| points[v as usize];
        let [a, b, c] = s.map(at);
        let [d, e, f] = t.map(at);
        // Alike and in one plane, the normals differ by a positive factor.
        let normal = (b - a).cross(c - a);
        let flat = |v: u32| {
            (at(v) - a).dot(normal).abs() <= self.noise * normal.length()
                || orientation(a, b, c, at(v)) == Sign::Zero
        };
        normal.dot((e - d).cross(f - d)) > 0.0 && t.iter().all(|&v| flat(v))
    }

    /// Put `middle` between the ends of an edge, in every triangle there; the other edges of those.
    fn cut(&mut self, side: Edge, middle: u32) -> Vec<Edge> {
        let mut around = Vec::new();
        let at = self.at.get(&side).cloned().unwrap_or_default();
        for k in at {
            let t = self.triangles[k as usize];
            around.extend(sides(t).into_iter().filter(|s| *s != side));
            self.unlink(k);
            let [first, second] = side.map(|end| t.map(|v| if v == end { middle } else { v }));
            self.triangles[k as usize] = first;
            self.link(k);
            self.triangles.push(second);
            self.patches.push(self.patches[k as usize]);
            self.link(self.triangles.len() as u32 - 1);
        }
        around
    }

    /// Put `middle`, a point inside triangle `k`, between its corners.
    fn split(&mut self, k: u32, middle: u32) {
        let [a, b, c] = self.triangles[k as usize];
        self.unlink(k);
        self.triangles[k as usize] = [a, b, middle];
        self.link(k);
        for t in [[b, c, middle], [c, a, middle]] {
            self.triangles.push(t);
            self.patches.push(self.patches[k as usize]);
            self.link(self.triangles.len() as u32 - 1);
        }
    }

    /// Whether the surface bends at an edge, ends there or branches: any but one inside a patch.
    pub(crate) fn crease(&self, side: Edge) -> bool {
        let mut at = self.at[&side].iter().map(|&k| self.patches[k as usize]);
        match (at.next(), at.next(), at.next()) {
            (Some(p), Some(q), None) => p != q,
            _ => true,
        }
    }

    /// Turn edges over, from these on, until in each patch no corner lies in the circle about a
    /// triangle beside it.
    fn settle(&mut self, mut pending: Vec<Edge>, points: &[Point3]) {
        // Each turn makes the lifted surface lower, but only so far as signs are of level points.
        let mut left = 64 + 16 * self.triangles.len();
        while let Some(side) = pending.pop() {
            if left == 0 || !self.at.contains_key(&side) || self.crease(side) {
                continue;
            }
            let mut two = self.at[&side].iter().copied();
            let (Some(k), Some(other)) = (two.next(), two.next()) else {
                continue;
            };
            let [a, b, c] = self.triangles[k as usize].map(|v| points[v as usize]);
            let d = points[self.apex(other, side) as usize];
            if in_diametral_sphere(a, b, c, d).sign() == Some(Sign::Positive)
                && self.turn_over(side, points, |_| true)
            {
                left -= 1;
                pending.extend(sides(self.triangles[k as usize]));
                pending.extend(sides(self.triangles[other as usize]));
            }
        }
    }

    /// Straight from the middle of triangle `k` to `to`, a point in the plane of its patch: one that
    /// lies round a corner of the patch is no point of its triangle's circle that counts.
    fn walk(&self, mut k: u32, to: Point3, points: &[Point3]) -> Stop {
        let at = |v: u32| points[v as usize];
        let [a, b, c] = self.triangles[k as usize].map(at);
        let start = (a + b + c) / 3.0;
        let normal = self.normal_of(k);
        let mut from = None;
        for _ in 0..self.triangles.len() {
            let t = self.triangles[k as usize];
            let mut on = None;
            // The side the way leaves over first.
            let mut out: Option<(f64, Edge)> = None;
            for i in 0..3 {
                let side = edge(t[i], t[(i + 1) % 3]);
                let (u, v) = (at(t[i]), at(t[(i + 1) % 3]));
                let inward = normal.cross(v - u).normalize_or_zero();
                let (begins, ends) = ((start - u).dot(inward), (to - u).dot(inward));
                // Beside a side it would leave a triangle with next to no height.
                if ends.abs() <= BESIDE * u.distance(v) {
                    on = Some(side);
                } else if ends < 0.0 && Some(side) != from {
                    let when = begins / (begins - ends);
                    if out.is_none_or(|(first, _)| when < first) {
                        out = Some((when, side));
                    }
                }
            }
            match (out, on) {
                (Some((_, side)), _) => match self.beside(k, side) {
                    Some(next) if !self.crease(side) => (k, from) = (next, Some(side)),
                    _ => return Stop::Crease(side),
                },
                (None, Some(side)) if self.crease(side) => return Stop::Crease(side),
                (None, Some(side)) => return Stop::On(side),
                (None, None) => return Stop::Inside(k),
            }
        }
        Stop::Inside(k)
    }

    /// Replace the edge between two triangles of one plane by the other diagonal, if that is `wanted`.
    fn turn_over(&mut self, side: Edge, points: &[Point3], wanted: impl Fn(Edge) -> bool) -> bool {
        let Some(at) = self.at.get(&side).filter(|at| at.len() == 2) else {
            return false;
        };
        let mut two = at.iter().copied();
        let (Some(k), Some(other)) = (two.next(), two.next()) else {
            return false;
        };
        let (c, d) = (self.apex(k, side), self.apex(other, side));
        if c == d || !wanted(edge(c, d)) || self.at.contains_key(&edge(c, d)) || self.crease(side) {
            return false;
        }
        // Each triangle keeps one end of the edge and takes the other's apex for the other end.
        let [a, b] = side;
        let first = self.triangles[k as usize].map(|v| if v == b { d } else { v });
        let second = self.triangles[other as usize].map(|v| if v == a { c } else { v });
        // Unless the four corners are convex, one of them turns the other way or has no inside.
        let up = self.normal_of(k);
        if [first, second]
            .iter()
            .any(|&t| normal(t, points).dot(up) <= 0.0)
        {
            return false;
        }
        self.unlink(k);
        self.unlink(other);
        self.triangles[k as usize] = first;
        self.triangles[other as usize] = second;
        self.link(k);
        self.link(other);
        true
    }
}

/// The Delaunay triangulation of `points` and as many more as it takes for each of `triangles`,
/// corners by index, to be a face or a union of faces in its plane.
///
/// The triangles may bound solids, cavities and sheets, and more than two may share an edge. They
/// must meet in whole edges and corners only; `axiolid-mesh-arrangement` makes any triangles do so.
/// Points no triangle uses are points of the triangulation too.
///
/// `most` bounds the points, those given and those added.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_tetrahedralize::conforming_delaunay;
///
/// // A square pyramid with a dent for its base: five corners, and not convex.
/// let points = [
///     [0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 4.0, 0.0], [0.0, 4.0, 0.0],
///     [2.0, 2.0, 3.0], [2.0, 2.0, 1.0],
/// ]
/// .map(Point3::from);
/// let mut triangles = Vec::new();
/// for k in 0..4 {
///     triangles.push([k, (k + 1) % 4, 4]);
///     triangles.push([(k + 1) % 4, k, 5]);
/// }
/// let all = conforming_delaunay(&points, &triangles, 1000)?;
/// let winding = all.winding.expect("a closed surface");
/// let volume = |t: &[usize; 4]| {
///     let [a, b, c, d] = t.map(|k| all.points[k]);
///     (b - a).cross(c - a).dot(d - a) / 6.0
/// };
/// let inside = all.tetrahedra.tetrahedra.iter().zip(&winding).filter(|(_, w)| **w == 1);
/// let total: f64 = inside.map(|(t, _)| volume(t)).sum();
/// assert!((total - 32.0 / 3.0).abs() < 1e-12);
/// # Ok::<(), axiolid_tetrahedralize::ConformError>(())
/// ```
///
/// # Errors
///
/// [`ConformError`]: points [`Delaunay3::from_points`] refuses, a triangle without a corner or an
/// inside, and a triangle still missing with `most` points in use.
pub fn conforming_delaunay(
    points: &[Point3],
    triangles: &[[usize; 3]],
    most: usize,
) -> Result<Conforming, ConformError> {
    let mut both = Conformer::new(points, triangles)?;
    let all = both.recover(most)?;
    Ok(finish(both, points.len(), all))
}

/// A triangulation and the surface that is to be among its faces.
pub(crate) struct Conformer {
    pub(crate) delaunay: Delaunay3,
    pub(crate) surface: Surface,
}

impl Conformer {
    pub(crate) fn new(points: &[Point3], triangles: &[[usize; 3]]) -> Result<Self, ConformError> {
        let delaunay = Delaunay3::from_points(points)?;
        let mut corners = Vec::with_capacity(triangles.len());
        for (triangle, t) in triangles.iter().enumerate() {
            if t.iter().any(|&k| k >= points.len()) {
                return Err(ConformError::MissingCorner { triangle });
            }
            let [a, b, c] = t.map(|k| delaunay.points()[k]);
            if collinear(a, b, c) {
                return Err(ConformError::FlatTriangle { triangle });
            }
            corners.push(t.map(|k| delaunay.vertex_of(k) as u32));
        }
        let mut surface = Surface::new(corners, delaunay.points());
        let every = surface.at.keys().copied().collect::<BTreeSet<Edge>>();
        surface.settle(every.into_iter().collect(), delaunay.points());
        Ok(Conformer { delaunay, surface })
    }

    /// Add points until the triangulation has every triangle of the surface; its tetrahedra.
    pub(crate) fn recover(&mut self, most: usize) -> Result<Tetrahedra, ConformError> {
        loop {
            let all = self.delaunay.tetrahedra();
            let mut edges: HashSet<Edge> = HashSet::new();
            let mut faces: HashSet<[u32; 3]> = HashSet::new();
            for t in &all.tetrahedra {
                let [a, b, c, d] = t.map(|k| k as u32);
                edges.extend([
                    edge(a, b),
                    edge(a, c),
                    edge(a, d),
                    edge(b, c),
                    edge(b, d),
                    edge(c, d),
                ]);
                faces.extend([[a, b, c], [a, b, d], [a, c, d], [b, c, d]].map(sorted));
            }
            // On a circle through four corners either diagonal will do.
            for k in 0..self.surface.triangles.len() {
                for side in sides(self.surface.triangles[k]) {
                    if !edges.contains(&side) && !self.surface.crease(side) {
                        self.surface
                            .turn_over(side, self.delaunay.points(), |other| {
                                edges.contains(&other)
                            });
                    }
                }
            }
            let mut cuts: Vec<(Edge, usize)> = Vec::new();
            let mut asked: HashSet<Edge> = HashSet::new();
            for k in 0..self.surface.triangles.len() {
                for side in sides(self.surface.triangles[k]) {
                    if !edges.contains(&side) && self.surface.crease(side) && asked.insert(side) {
                        cuts.push((side, self.surface.patches[k]));
                    }
                }
            }
            let mut lost: Vec<[u32; 3]> = Vec::new();
            if cuts.is_empty() {
                let gone = |t: &&[u32; 3]| !faces.contains(&sorted(**t));
                lost = self
                    .surface
                    .triangles
                    .iter()
                    .filter(gone)
                    .copied()
                    .collect();
                if lost.is_empty() {
                    return Ok(all);
                }
            }
            self.add(lost, cuts, asked, most)?;
        }
    }

    /// Put a point in each of the triangles `lost`, at the middle of its circle or on an edge, and one
    /// in the middle of each of `cuts`, edges given with a patch each. `asked` has the edges already
    /// among those; an edge in the way of a triangle's middle joins them.
    pub(crate) fn add(
        &mut self,
        lost: Vec<[u32; 3]>,
        mut cuts: Vec<(Edge, usize)>,
        mut asked: HashSet<Edge>,
        most: usize,
    ) -> Result<(), ConformError> {
        let Self { delaunay, surface } = self;
        let refused = |triangle: usize, delaunay: &Delaunay3| ConformError::Unrecovered {
            triangle,
            points: delaunay.points().len(),
        };
        for t in lost {
            // Only one that is still there: a point before it may have taken its place.
            let Some(at) = surface.at.get(&edge(t[0], t[1])) else {
                continue;
            };
            let Some(k) = at
                .iter()
                .copied()
                .find(|&k| sorted(surface.triangles[k as usize]) == sorted(t))
            else {
                continue;
            };
            let patch = surface.patches[k as usize];
            if delaunay.points().len() >= most {
                return Err(refused(patch, delaunay));
            }
            let middle = centre(t.map(|v| delaunay.points()[v as usize]));
            let stop = if middle.is_finite() {
                surface.walk(k, middle, delaunay.points())
            } else {
                // A triangle with no height to speak of has no circle, but a longest side.
                let side = longest(t, delaunay.points());
                if surface.crease(side) {
                    Stop::Crease(side)
                } else {
                    Stop::On(side)
                }
            };
            if let Stop::Crease(side) = stop {
                if asked.insert(side) {
                    cuts.push((side, patch));
                }
                continue;
            }
            let middle = match stop {
                Stop::On([a, b]) => {
                    let [a, b] = [a, b].map(|v| delaunay.points()[v as usize]);
                    let along = if middle.is_finite() {
                        (middle - a).dot(b - a) / a.distance_squared(b)
                    } else {
                        0.5
                    };
                    a + (b - a) * along.clamp(0.1, 0.9)
                }
                _ => middle,
            };
            let Insertion::Vertex(new) = delaunay.insert(middle)? else {
                return Err(refused(patch, delaunay));
            };
            let around = match stop {
                Stop::Inside(holder) => {
                    let around = sides(surface.triangles[holder as usize]).to_vec();
                    surface.split(holder, new as u32);
                    around
                }
                Stop::On(side) | Stop::Crease(side) => surface.cut(side, new as u32),
            };
            surface.settle(around, delaunay.points());
        }
        for (side, triangle) in cuts {
            if !surface.at.contains_key(&side) {
                continue;
            }
            if delaunay.points().len() >= most {
                return Err(refused(triangle, delaunay));
            }
            let [a, b] = side.map(|v| delaunay.points()[v as usize]);
            let middle = a.midpoint(b);
            if side
                .iter()
                .any(|&end| delaunay.points()[end as usize] == middle)
            {
                return Err(refused(triangle, delaunay));
            }
            let (Insertion::Vertex(new) | Insertion::Duplicate(new)) = delaunay.insert(middle)?;
            let around = surface.cut(side, new as u32);
            surface.settle(around, delaunay.points());
        }
        Ok(())
    }
}

/// The longest edge of a triangle; of equals the one whose ends come first.
fn longest(t: [u32; 3], points: &[Point3]) -> Edge {
    let length = |[a, b]: Edge| points[a as usize].distance_squared(points[b as usize]);
    let mut all = sides(t);
    all.sort_unstable_by(|&p, &q| length(q).total_cmp(&length(p)).then(p.cmp(&q)));
    all[0]
}

/// The centre of the circle through the corners of a triangle; not finite where they are nearly in a
/// line.
pub(crate) fn centre([a, b, c]: [Point3; 3]) -> Point3 {
    let (u, v) = (b - a, c - a);
    let normal = u.cross(v);
    a + (normal.cross(u) * v.length_squared() + v.cross(normal) * u.length_squared())
        / (2.0 * normal.length_squared())
}

fn finish(Conformer { delaunay, surface }: Conformer, given: usize, all: Tetrahedra) -> Conforming {
    let points = delaunay.points().to_vec();
    let winding = winding(&points, &all, &surface);
    Conforming {
        points,
        given,
        tetrahedra: all,
        faces: surface
            .triangles
            .iter()
            .map(|t| t.map(|v| v as usize))
            .collect(),
        patches: surface.patches,
        winding,
    }
}

/// How often the surface winds round each tetrahedron, from outside inwards over the faces.
pub(crate) fn winding(points: &[Point3], all: &Tetrahedra, surface: &Surface) -> Option<Vec<i32>> {
    let mut at: HashMap<[u32; 3], Vec<[u32; 3]>> = HashMap::new();
    for &t in &surface.triangles {
        at.entry(sorted(t)).or_default().push(t);
    }
    // What winding is gained by leaving tetrahedron `k` over the face across its corner `i`.
    let gain = |k: usize, i: usize| -> i32 {
        let t = all.tetrahedra[k];
        let mut face = [0; 3];
        for (slot, j) in (0..4).filter(|&j| j != i).enumerate() {
            face[slot] = t[j] as u32;
        }
        let from = points[t[i]];
        let over = at.get(&sorted(face)).map_or(&[][..], Vec::as_slice);
        over.iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| points[v as usize]);
                // In front of the triangle is outside: over it goes in.
                if orientation(a, b, c, from) == Sign::Positive {
                    1
                } else {
                    -1
                }
            })
            .sum()
    };
    let mut found: Vec<Option<i32>> = vec![None; all.tetrahedra.len()];
    let mut pending = Vec::new();
    for (k, beside) in all.neighbors.iter().enumerate() {
        for (i, next) in beside.iter().enumerate() {
            if next.is_none() {
                let here = -gain(k, i);
                match found[k] {
                    None => {
                        found[k] = Some(here);
                        pending.push(k);
                    }
                    Some(before) if before != here => return None,
                    Some(_) => {}
                }
            }
        }
    }
    while let Some(k) = pending.pop() {
        let here = found[k]?;
        for i in 0..4 {
            let Some(next) = all.neighbors[k][i] else {
                continue;
            };
            let there = here + gain(k, i);
            match found[next] {
                None => {
                    found[next] = Some(there);
                    pending.push(next);
                }
                Some(before) if before != there => return None,
                Some(_) => {}
            }
        }
    }
    found.into_iter().collect()
}
