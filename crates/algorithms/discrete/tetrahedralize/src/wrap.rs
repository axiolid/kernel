//! A closed surface round any triangles (#128), after Portaneri, Rouxel-Labbé, Hemmer,
//! Cohen-Steiner and Alliez, "Alpha Wrapping with an Offset" (2022).
//!
//! The Delaunay triangulation of a box round the input is carved from outside: a tetrahedron is taken
//! away through a face a ball of radius `alpha` passes. Where the way into it meets the input's
//! offset, a point is added there instead, and where it holds a piece of the input, the point of the
//! offset nearest the middle of its sphere. What is left when no way in is wide enough is the inside.
//!
//! No tetrahedron that touches a triangle of the input is ever taken, which is decided exactly, so the
//! surface encloses the input whatever the rounded numbers that place its points.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::fmt;

use axiolid_core::{Aabb, Point3, Vec3};
use axiolid_exact::{certify, Arith, SignExpr};
use axiolid_guarantees::Sign;
use axiolid_spatial::{Bvh, SpatialItem};

use crate::delaunay::{Delaunay3, Delaunay3Error, Insertion, INFINITE};

/// Why triangles were not wrapped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum WrapError {
    /// `alpha` or the offset is not finite and positive.
    InvalidSize,
    /// There are no triangles.
    Empty,
    /// A triangle names a point that was not given.
    MissingCorner {
        /// The triangle.
        triangle: usize,
    },
    /// A point was refused.
    Points(Delaunay3Error),
    /// The points allowed were used up. A larger `alpha` or offset needs fewer.
    TooManyPoints {
        /// The points allowed.
        most: usize,
    },
    /// The surface touches itself where nothing is left to fill in, so it is no manifold.
    Pinched,
}

impl fmt::Display for WrapError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidSize => f.write_str("alpha and the offset must be finite and positive"),
            Self::Empty => f.write_str("there are no triangles to wrap"),
            Self::MissingCorner { triangle } => {
                write!(f, "triangle {triangle} names a point that was not given")
            }
            Self::Points(error) => error.fmt(f),
            Self::TooManyPoints { most } => write!(f, "the wrap needs more than {most} points"),
            Self::Pinched => f.write_str("the wrap touches itself and cannot be mended"),
        }
    }
}

impl std::error::Error for WrapError {}

impl From<Delaunay3Error> for WrapError {
    fn from(error: Delaunay3Error) -> Self {
        Self::Points(error)
    }
}

/// A closed surface round an input; see [`alpha_wrap`].
#[derive(Debug, Clone, PartialEq)]
pub struct AlphaWrap {
    /// Its corners.
    pub points: Vec<Point3>,
    /// Its triangles, counter-clockwise from outside.
    pub triangles: Vec<[usize; 3]>,
}

/// The sign of `((b - a) x (d - c)) . (p - q)`.
struct Along([Point3; 4], Point3, Point3);

impl SignExpr for Along {
    fn sign_in<T: Arith>(&self) -> Option<Sign> {
        let less =
            |p: Point3, q: Point3| [0, 1, 2].map(|k| T::from_f64(p[k]).sub(&T::from_f64(q[k])));
        let [a, b, c, d] = self.0;
        let (u, v, w) = (less(b, a), less(d, c), less(self.1, self.2));
        let minor = |i: usize, j: usize| u[i].mul(&v[j]).sub(&u[j].mul(&v[i]));
        let sum = minor(1, 2).mul(&w[0]).add(&minor(2, 0).mul(&w[1]));
        sum.add(&minor(0, 1).mul(&w[2])).sign()
    }
}

/// Whether a closed tetrahedron and a closed triangle share a point, exactly: two convex bodies do
/// not when they lie apart along the normal of a face of one or square to an edge of each.
fn touch(t: [Point3; 4], s: [Point3; 3]) -> bool {
    let apart = |axis: [Point3; 4]| {
        let mut way = None;
        for p in t {
            for q in s {
                match certify(&Along(axis, p, q)) {
                    Ok(sign @ (Sign::Positive | Sign::Negative))
                        if way.is_none_or(|w| w == sign) =>
                    {
                        way = Some(sign);
                    }
                    _ => return false,
                }
            }
        }
        true
    };
    let [a, b, c, d] = t;
    let faces = [
        [a, b, a, c],
        [a, b, a, d],
        [a, c, a, d],
        [b, c, b, d],
        [s[0], s[1], s[0], s[2]],
    ];
    if faces.into_iter().any(apart) {
        return false;
    }
    let edges = [[a, b], [a, c], [a, d], [b, c], [b, d], [c, d]];
    let sides = [[s[0], s[1]], [s[1], s[2]], [s[2], s[0]]];
    !edges
        .into_iter()
        .any(|[p, q]| sides.into_iter().any(|[r, o]| apart([p, q, r, o])))
}

/// The nearest point of a triangle, which may be flat.
fn nearest(p: Point3, [a, b, c]: [Point3; 3]) -> Point3 {
    let normal = (b - a).cross(c - a);
    let inside = |u: Point3, v: Point3| (v - u).cross(p - u).dot(normal) >= 0.0;
    if normal.length_squared() > 0.0 && inside(a, b) && inside(b, c) && inside(c, a) {
        return p - normal * ((p - a).dot(normal) / normal.length_squared());
    }
    let along = |u: Point3, v: Point3| {
        let (w, long) = (v - u, u.distance_squared(v));
        let t = if long > 0.0 {
            ((p - u).dot(w) / long).clamp(0.0, 1.0)
        } else {
            0.0
        };
        u + w * t
    };
    let all = [along(a, b), along(b, c), along(c, a)];
    all.into_iter()
        .min_by(|q, r| p.distance_squared(*q).total_cmp(&p.distance_squared(*r)))
        .unwrap_or(a)
}

/// The input, found by place.
struct Input {
    triangles: Vec<[Point3; 3]>,
    tree: Bvh<u32>,
    offset: f64,
    found: Vec<usize>,
}

impl Input {
    fn nearest(&mut self, p: Point3) -> Point3 {
        let at = Aabb { min: p, max: p };
        // One that is likely near, and then all that may be nearer.
        let first = self
            .tree
            .nearest_to(&at, |_| true)
            .map_or(0, |near| near.key);
        let mut best = nearest(p, self.triangles[first as usize]);
        let reach = Vec3::splat(p.distance(best).next_up());
        let around = Aabb {
            min: p - reach,
            max: p + reach,
        };
        self.tree.query_aabb(&around, &mut self.found);
        for &k in &self.found {
            let q = nearest(p, self.triangles[k]);
            if p.distance_squared(q) < p.distance_squared(best) {
                best = q;
            }
        }
        best
    }

    fn touches(&mut self, t: [Point3; 4]) -> bool {
        let min = t[0].min(t[1]).min(t[2]).min(t[3]);
        let max = t[0].max(t[1]).max(t[2]).max(t[3]);
        self.tree.query_aabb(&Aabb { min, max }, &mut self.found);
        self.found.iter().any(|&k| {
            let s = self.triangles[k];
            let (lo, hi) = (s[0].min(s[1]).min(s[2]), s[0].max(s[1]).max(s[2]));
            lo.cmple(max).all() && hi.cmpge(min).all() && touch(t, s)
        })
    }

    /// Where the way from `from` to `to` first meets the offset, from either side.
    fn meets(&mut self, from: Point3, to: Point3) -> Option<Point3> {
        let long = from.distance(to);
        // Two cells on one sphere have one centre, and no way between.
        let way = (to - from).normalize_or_zero();
        // As near to the offset as this is on it, always outside.
        let near = 1e-3 * self.offset;
        let mut gone = 0.0;
        let mut within = None;
        while gone <= long {
            let p = from + way * gone;
            let off = p.distance(self.nearest(p)) - self.offset;
            let started = *within.get_or_insert(off < 0.0);
            if started && off >= 0.0 || !started && off <= near {
                return Some(p);
            }
            gone += off.abs().max(near);
        }
        None
    }

    /// A point of the offset near `p`.
    fn on_offset(&mut self, p: Point3) -> Option<Point3> {
        let q = self.nearest(p);
        let way = (p - q).try_normalize()?;
        let mut at = q + way * self.offset;
        // Beside another part of the input that is no way out yet.
        for _ in 0..64 {
            let off = at.distance(self.nearest(at)) - self.offset;
            if off >= -1e-9 * self.offset {
                return Some(at);
            }
            at += way * (-off).max(1e-3 * self.offset);
        }
        None
    }
}

/// A face between outside and inside, by the outer cell and its corner across.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Gate {
    radius: f64,
    cell: u32,
    slot: usize,
    corners: [u32; 4],
}

impl Eq for Gate {}

impl Ord for Gate {
    fn cmp(&self, other: &Self) -> Ordering {
        let key = |g: &Self| (g.corners, g.slot);
        self.radius
            .total_cmp(&other.radius)
            .then_with(|| key(self).cmp(&key(other)))
    }
}

impl PartialOrd for Gate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// The centre of the sphere through four points, `None` where they are nearly in one plane.
pub(crate) fn centre([a, b, c, d]: [Point3; 4]) -> Option<Point3> {
    let (u, v, w) = (b - a, c - a, d - a);
    let volume = 2.0 * u.dot(v.cross(w));
    let sum = v.cross(w) * u.length_squared()
        + w.cross(u) * v.length_squared()
        + u.cross(v) * w.length_squared();
    Some(a + sum / volume).filter(|p| p.is_finite())
}

/// The centre of the circle through three points.
pub(crate) fn middle([a, b, c]: [Point3; 3]) -> Point3 {
    let (u, v) = (b - a, c - a);
    let normal = u.cross(v);
    let sum = normal.cross(u) * v.length_squared() + v.cross(normal) * u.length_squared();
    let at = a + sum / (2.0 * normal.length_squared());
    if at.is_finite() {
        at
    } else {
        (a + b + c) / 3.0
    }
}

struct Carving {
    all: Delaunay3,
    outside: Vec<bool>,
    gates: BinaryHeap<Gate>,
    alpha: f64,
    /// Farther than anything is from anything.
    far: f64,
}

impl Carving {
    fn corners(&self, cell: u32) -> [u32; 4] {
        self.all.cell(cell).0
    }

    fn at(&self, corners: [u32; 4]) -> [Point3; 4] {
        corners.map(|v| self.all.points()[v as usize])
    }

    fn face(&self, cell: u32, slot: usize) -> [Point3; 3] {
        let corners = self.corners(cell);
        let mut face = [Point3::ZERO; 3];
        for (k, i) in (0..4).filter(|&i| i != slot).enumerate() {
            face[k] = self.all.points()[corners[i] as usize];
        }
        face
    }

    /// Put the face across `slot` of an outer cell in the queue if a ball passes it into the inside.
    fn ask(&mut self, cell: u32, slot: usize) {
        let next = self.all.cell(cell).1[slot];
        if !self.outside[cell as usize] || self.outside[next as usize] {
            return;
        }
        let face = self.face(cell, slot);
        let middle = middle(face);
        let circle = middle.distance(face[0]);
        // The least ball through the corners with no point in it: about the circle's middle, unless a
        // corner on either side lies in that; then the smaller of the two spheres.
        let mut radius = circle;
        let mut spheres = f64::INFINITY;
        for side in [cell, next] {
            let corners = self.corners(side);
            if corners.contains(&INFINITE) {
                continue;
            }
            let t = self.at(corners);
            if let Some(centre) = centre(t) {
                spheres = spheres.min(centre.distance(t[0]));
            }
            if t.iter()
                .any(|p| !face.contains(p) && p.distance(middle) < circle)
            {
                radius = f64::INFINITY;
            }
        }
        let radius = if radius.is_finite() {
            radius
        } else {
            spheres.max(circle)
        };
        if radius > self.alpha {
            let corners = self.corners(cell);
            self.gates.push(Gate {
                radius,
                cell,
                slot,
                corners,
            });
        }
    }

    fn ask_all(&mut self, cell: u32) {
        for slot in 0..4 {
            let next = self.all.cell(cell).1[slot];
            self.ask(cell, slot);
            let back = self.all.cell(next).1.iter().position(|&c| c == cell);
            if let Some(back) = back {
                self.ask(next, back);
            }
        }
    }

    /// Add a point; what is new is inside, but beyond the hull. `false` where there is one already.
    fn insert(&mut self, p: Point3) -> Result<bool, Delaunay3Error> {
        if matches!(self.all.insert(p)?, Insertion::Duplicate(_)) {
            return Ok(false);
        }
        let made = self.all.last_made().to_vec();
        for &cell in &made {
            let k = cell as usize;
            if k >= self.outside.len() {
                self.outside.resize(k + 1, false);
            }
            self.outside[k] = self.corners(cell).contains(&INFINITE);
        }
        for cell in made {
            self.ask_all(cell);
        }
        Ok(true)
    }

    fn carve(&mut self, input: &mut Input, most: usize) -> Result<(), WrapError> {
        while let Some(gate) = self.gates.pop() {
            let cell = gate.cell;
            if !self.all.is_alive(cell)
                || self.corners(cell) != gate.corners
                || !self.outside[cell as usize]
            {
                continue;
            }
            let next = self.all.cell(cell).1[gate.slot];
            if self.outside[next as usize] {
                continue;
            }
            let inner = self.at(self.corners(next));
            let face = self.face(cell, gate.slot);
            let to =
                centre(inner).unwrap_or_else(|| (inner[0] + inner[1] + inner[2] + inner[3]) / 4.0);
            let from = if gate.corners.contains(&INFINITE) {
                // From far beyond the face, away from the inner cell.
                let normal = (face[1] - face[0])
                    .cross(face[2] - face[0])
                    .normalize_or_zero();
                let across = inner
                    .into_iter()
                    .find(|p| !face.contains(p))
                    .unwrap_or(inner[0]);
                let out = if (across - face[0]).dot(normal) > 0.0 {
                    -normal
                } else {
                    normal
                };
                middle(face) + out * self.far
            } else {
                let outer = self.at(gate.corners);
                centre(outer).unwrap_or_else(|| middle(face))
            };
            let met = input.meets(from, to);
            if met.is_some() || input.touches(inner) {
                if self.all.points().len() >= most {
                    return Err(WrapError::TooManyPoints { most });
                }
                // The point wanted may be there already; then one near the cell or the face will do.
                // Without any the face stays shut.
                let heart = (inner[0] + inner[1] + inner[2] + inner[3]) / 4.0;
                for near in [to, heart, middle(face)] {
                    let p = met.filter(|_| near == to).or_else(|| input.on_offset(near));
                    if let Some(p) = p {
                        if self.insert(p)? {
                            break;
                        }
                    }
                }
            } else {
                self.outside[next as usize] = true;
                self.ask_all(next);
            }
        }
        Ok(())
    }

    /// The faces between inside and outside, counter-clockwise from outside.
    fn boundary(&self) -> Vec<[u32; 3]> {
        let mut out = Vec::new();
        for cell in 0..self.outside.len() as u32 {
            if !self.all.is_alive(cell) || self.outside[cell as usize] {
                continue;
            }
            let ([a, b, c, d], beside) = self.all.cell(cell);
            let faces = [[b, c, d], [a, d, c], [a, b, d], [a, c, b]];
            for (face, next) in faces.into_iter().zip(beside) {
                if self.outside[next as usize] {
                    out.push(face);
                }
            }
        }
        out
    }

    /// Fill cells back in until the surface is a manifold: each edge of two of its triangles, and the
    /// triangles at each corner one fan.
    fn mend(&mut self) -> Result<(), WrapError> {
        loop {
            let faces = self.boundary();
            let mut edges: HashMap<[u32; 2], u32> = HashMap::new();
            let mut fans: HashMap<u32, Vec<[u32; 2]>> = HashMap::new();
            for &[a, b, c] in &faces {
                for [p, q, r] in [[a, b, c], [b, c, a], [c, a, b]] {
                    *edges.entry([p.min(q), p.max(q)]).or_default() += 1;
                    fans.entry(p).or_default().push([q, r]);
                }
            }
            let bad_edges: Vec<[u32; 2]> = edges
                .into_iter()
                .filter(|(_, n)| *n != 2)
                .map(|(e, _)| e)
                .collect();
            let mut bad: Vec<u32> = fans
                .iter()
                .filter(|(_, fan)| !whole(fan))
                .map(|(v, _)| *v)
                .collect();
            // At a corner of a bad edge the edge is mended, and nothing more.
            bad.retain(|v| !bad_edges.iter().any(|e| e.contains(v)));
            if bad.is_empty() && bad_edges.is_empty() {
                return Ok(());
            }
            // The smallest cell at each: the large ones reach out to the frame.
            let mut least: HashMap<[u32; 2], (f64, u32)> = HashMap::new();
            let bad: HashSet<[u32; 2]> = bad.into_iter().map(|v| [v, v]).chain(bad_edges).collect();
            for cell in 0..self.outside.len() as u32 {
                if !self.all.is_alive(cell) || !self.outside[cell as usize] {
                    continue;
                }
                let corners = self.corners(cell);
                if corners.contains(&INFINITE) {
                    continue;
                }
                let t = self.at(corners);
                let mut size = 0.0_f64;
                for i in 0..4 {
                    for j in 0..i {
                        size = size.max(t[i].distance_squared(t[j]));
                    }
                }
                for i in 0..4 {
                    for j in 0..=i {
                        let place = [corners[i].min(corners[j]), corners[i].max(corners[j])];
                        if bad.contains(&place) {
                            let best = least.entry(place).or_insert((size, cell));
                            if size < best.0 {
                                *best = (size, cell);
                            }
                        }
                    }
                }
            }
            if least.is_empty() {
                return Err(WrapError::Pinched);
            }
            for (_, cell) in least.into_values() {
                self.outside[cell as usize] = false;
            }
        }
    }
}

/// Whether the sides across a corner, one per triangle there, run round it once.
pub(crate) fn whole(fan: &[[u32; 2]]) -> bool {
    let next: HashMap<u32, u32> = fan.iter().map(|&[q, r]| (q, r)).collect();
    let mut at = fan[0][0];
    for step in 1..=fan.len() {
        let Some(&to) = next.get(&at) else {
            return false;
        };
        at = to;
        if at == fan[0][0] {
            return step == fan.len();
        }
    }
    false
}

/// A closed surface round `triangles`, corners by index into `points`: a two-manifold that does not
/// cross itself and has all of the input inside.
///
/// The input can be anything: open, crossing itself, turned either way, with gaps, doubles and
/// triangles without area. A ball of radius `alpha` rolled round it goes in where it fits, so holes and
/// gaps narrower than about `2 alpha` are closed over and the inside of a solid is filled. The corners of
/// the surface lie at the distance `offset` from the input, or up to a thousandth more, save where the
/// box round it was never carved. A smaller `alpha` follows the input more closely with more triangles,
/// about as the square; an offset well under `alpha` hugs it.
///
/// `most` bounds the points.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_tetrahedralize::alpha_wrap;
///
/// // One triangle: nothing closed, and no inside.
/// let points = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]].map(Point3::from);
/// let skin = alpha_wrap(&points, &[[0, 1, 2]], 0.2, 0.05, 10_000)?;
/// let volume: f64 = skin
///     .triangles
///     .iter()
///     .map(|t| {
///         let [a, b, c] = t.map(|k| skin.points[k]);
///         a.dot(b.cross(c)) / 6.0
///     })
///     .sum();
/// // Its area is a half, and the skin lies 0.05 off on either side.
/// assert!(volume > 0.04 && volume < 0.08);
/// # Ok::<(), axiolid_tetrahedralize::WrapError>(())
/// ```
///
/// # Errors
///
/// [`WrapError`]: sizes that are not positive, no triangles, a triangle without a corner, a corner
/// [`Delaunay3::from_points`] would refuse, more points needed than `most`, and a surface that touches
/// itself where nothing can be filled in.
pub fn alpha_wrap(
    points: &[Point3],
    triangles: &[[usize; 3]],
    alpha: f64,
    offset: f64,
    most: usize,
) -> Result<AlphaWrap, WrapError> {
    if ![alpha, offset].iter().all(|v| v.is_finite() && *v > 0.0) {
        return Err(WrapError::InvalidSize);
    }
    let mut corners = Vec::with_capacity(triangles.len());
    let mut bounds: Option<Aabb> = None;
    for (triangle, t) in triangles.iter().enumerate() {
        if t.iter().any(|&k| k >= points.len()) {
            return Err(WrapError::MissingCorner { triangle });
        }
        for &k in t {
            let p = crate::delaunay::check_point(points[k], k)?;
            bounds.get_or_insert(Aabb { min: p, max: p }).extend(p);
        }
        corners.push(t.map(|k| points[k]));
    }
    let bounds = bounds.ok_or(WrapError::Empty)?;
    let items = corners.iter().enumerate().map(|(k, t)| SpatialItem {
        key: k as u32,
        bounds: Aabb {
            min: t[0].min(t[1]).min(t[2]),
            max: t[0].max(t[1]).max(t[2]),
        },
    });
    let mut input = Input {
        tree: Bvh::build(items),
        triangles: corners,
        offset,
        found: Vec::new(),
    };

    let size = bounds.min.distance(bounds.max) + alpha + offset;
    let (lo, hi) = (
        bounds.min - Vec3::splat(0.5 * size),
        bounds.max + Vec3::splat(0.5 * size),
    );
    let frame: Vec<Point3> = (0..8)
        .map(|k| {
            let pick = |axis: usize| {
                if k >> axis & 1 == 1 {
                    hi[axis]
                } else {
                    lo[axis]
                }
            };
            Point3::new(pick(0), pick(1), pick(2))
        })
        .collect();
    let all = Delaunay3::from_points(&frame)?;
    let count = all.cell_slots();
    let mut carving = Carving {
        outside: (0..count)
            .map(|c| all.is_alive(c) && all.cell(c).0.contains(&INFINITE))
            .collect(),
        all,
        gates: BinaryHeap::new(),
        alpha,
        far: 4.0 * size,
    };
    for cell in 0..count {
        if carving.all.is_alive(cell) && carving.outside[cell as usize] {
            carving.ask_all(cell);
        }
    }
    carving.carve(&mut input, most)?;
    carving.mend()?;

    let mut name = HashMap::new();
    let mut out = AlphaWrap {
        points: Vec::new(),
        triangles: Vec::new(),
    };
    for face in carving.boundary() {
        out.triangles.push(face.map(|v| {
            *name.entry(v).or_insert_with(|| {
                out.points.push(carving.all.points()[v as usize]);
                out.points.len() - 1
            })
        }));
    }
    Ok(out)
}
