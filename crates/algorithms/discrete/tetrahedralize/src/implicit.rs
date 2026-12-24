//! A smooth surface given by a function, as triangles of bounded size, angle and deviation (#153),
//! after Boissonnat and Oudot, "Provably good sampling and meshing of surfaces" (2005).
//!
//! The middles of the spheres of a Delaunay triangulation of points on the surface are each inside or
//! outside, by the function's sign. The faces between a cell inside and one outside are the mesh, and
//! it is closed whatever the function. Where the way from one middle to the other passes the surface is
//! the face's *place*: a ball about it through the face's corners holds no other point. A face that is
//! too large, too sharp or too far from its place gets that place for a new point, until none is.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};
use std::fmt;

use axiolid_core::{Aabb, Point3, Vec3};
use axiolid_exact::{Arith, Dyadic};

use crate::delaunay::{Delaunay3, Delaunay3Error, Insertion, INFINITE};
use crate::wrap::{centre, middle, whole};

/// How large, even and near a surface's triangles are to be; see [`surface_mesh`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceSize {
    /// The largest radius of the ball about a triangle's place on the surface through its corners. It
    /// is also how finely the box is searched for parts of the surface, so none that a ball of this
    /// radius fits into is missed.
    pub radius: f64,
    /// How far the middle of a triangle's circle may lie from the surface. Infinite asks nothing.
    pub deviation: f64,
    /// The least angle of a triangle, in radians; at most a twelfth of a turn, for which the adding of
    /// points is proven to end on a smooth surface.
    pub angle: f64,
    /// The most points.
    pub most: usize,
}

/// Why a function's surface was not meshed.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SurfaceError {
    /// A size is not positive or an angle is out of range.
    InvalidSize,
    /// The box is empty or not finite, or so large for the radius that it cannot be searched.
    InvalidBounds,
    /// The function gave no finite number at a place.
    NonFinite {
        /// The place.
        at: Point3,
    },
    /// The function is below zero on the outline of the box, so its surface leaves the box.
    LeavesBounds {
        /// A place there where it is.
        at: Point3,
    },
    /// The function changes sign nowhere the box was searched.
    NoSurface,
    /// A triangle is over a bound where the coordinates tell no smaller one apart.
    TooFine {
        /// The place.
        at: Point3,
    },
    /// The points allowed were used up. An edge or corner of the surface takes many.
    TooManyPoints {
        /// The points allowed.
        most: usize,
    },
}

impl fmt::Display for SurfaceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidSize => f.write_str(
                "the sizes of triangles must be positive and the angle at most a twelfth of a turn",
            ),
            Self::InvalidBounds => f.write_str(
                "the box must be finite, not empty and no larger than some hundreds of radii",
            ),
            Self::NonFinite { at } => write!(f, "the function has no finite value at {at}"),
            Self::LeavesBounds { at } => write!(f, "the surface leaves the box at {at}"),
            Self::NoSurface => f.write_str("the function has no surface in the box"),
            Self::TooFine { at } => {
                write!(f, "the coordinates are too coarse for the bounds at {at}")
            }
            Self::TooManyPoints { most } => write!(f, "the surface needs more than {most} points"),
        }
    }
}

impl std::error::Error for SurfaceError {}

impl From<Delaunay3Error> for SurfaceError {
    fn from(_: Delaunay3Error) -> Self {
        // The points lie in a box that was checked.
        Self::InvalidBounds
    }
}

/// A closed surface; see [`surface_mesh`].
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceMesh {
    /// Its corners, all on the function's surface.
    pub points: Vec<Point3>,
    /// Its triangles, counter-clockwise from where the function is above zero.
    pub triangles: Vec<[usize; 3]>,
}

/// A function, asked for finite values only.
struct Field<'a, F> {
    value: &'a F,
    bounds: Aabb,
    /// As near to a root as the coordinates tell apart.
    near: f64,
}

impl<F: Fn(Point3) -> f64> Field<'_, F> {
    fn inside(&self, p: Point3) -> Result<bool, SurfaceError> {
        // Outside the box is outside.
        if !(p.cmpge(self.bounds.min).all() && p.cmple(self.bounds.max).all()) {
            return Ok(false);
        }
        let value = (self.value)(p);
        if value.is_finite() {
            Ok(value < 0.0)
        } else {
            Err(SurfaceError::NonFinite { at: p })
        }
    }

    /// Where the way from a place inside to one outside passes the surface.
    fn between(&self, mut inside: Point3, mut outside: Point3) -> Result<Point3, SurfaceError> {
        while inside.distance(outside) > self.near {
            let half = inside.midpoint(outside);
            if half == inside || half == outside {
                break;
            }
            if self.inside(half)? {
                inside = half;
            } else {
                outside = half;
            }
        }
        Ok(outside)
    }
}

/// A face that is over a bound, by the cell inside and its corner across.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Bad {
    over: f64,
    corners: [u32; 4],
    cell: u32,
    slot: usize,
    place: Point3,
}

impl Eq for Bad {}

impl Ord for Bad {
    fn cmp(&self, other: &Self) -> Ordering {
        let key = |b: &Self| (b.corners, b.slot);
        self.over
            .total_cmp(&other.over)
            .then_with(|| key(self).cmp(&key(other)))
    }
}

impl PartialOrd for Bad {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// The centre of the sphere through four points that are in no plane, near enough whatever their shape.
///
/// Of a nearly flat cell the rounded centre is off to any side, and a face beside it would get a place
/// where the surface does not pass between its cells. Such cells are common: points spread evenly over
/// a ball have corners on circles.
fn accurate_centre(t: [Point3; 4]) -> Point3 {
    let [a, b, c, d] = t;
    let (u, v, w) = (b - a, c - a, d - a);
    let long = u
        .length_squared()
        .max(v.length_squared())
        .max(w.length_squared());
    if u.dot(v.cross(w)).abs() > 1e-4 * long * long.sqrt() {
        if let Some(at) = centre(t) {
            return at;
        }
    }
    let less = |p: Point3| [0, 1, 2].map(|k| Dyadic::from_f64(p[k]).sub(&Dyadic::from_f64(a[k])));
    let (u, v, w) = (less(b), less(c), less(d));
    let cross = |p: &[Dyadic; 3], q: &[Dyadic; 3]| {
        let minor = |i: usize, j: usize| p[i].mul(&q[j]).sub(&p[j].mul(&q[i]));
        [minor(1, 2), minor(2, 0), minor(0, 1)]
    };
    let dot = |p: &[Dyadic; 3], q: &[Dyadic; 3]| {
        p[0].mul(&q[0]).add(&p[1].mul(&q[1])).add(&p[2].mul(&q[2]))
    };
    let across = [cross(&v, &w), cross(&w, &u), cross(&u, &v)];
    let squares = [dot(&u, &u), dot(&v, &v), dot(&w, &w)];
    let doubled = dot(&u, &across[0]).mul(&Dyadic::from_f64(2.0));
    let (below, low) = doubled.approx_parts();
    let to = [0, 1, 2].map(|axis| {
        let part = |k: usize| squares[k].mul(&across[k][axis]);
        let (above, high) = part(0).add(&part(1)).add(&part(2)).approx_parts();
        // Farther than any box is as good as there.
        above / below * 2_f64.powi((high - low).clamp(-1000, 900) as i32)
    });
    a + Vec3::from(to)
}

struct Growing<'a, F> {
    all: Delaunay3,
    field: Field<'a, F>,
    size: SurfaceSize,
    /// Per cell the middle of its sphere, and whether that is inside.
    middles: Vec<(Point3, bool)>,
    bad: BinaryHeap<Bad>,
}

impl<F: Fn(Point3) -> f64> Growing<'_, F> {
    fn at(&self, corners: [u32; 4]) -> [Point3; 4] {
        corners.map(|v| self.all.points()[v as usize])
    }

    /// Find on which side a new cell is.
    fn label(&mut self, cell: u32) -> Result<(), SurfaceError> {
        let corners = self.all.cell(cell).0;
        let found = if corners.contains(&INFINITE) {
            (Point3::ZERO, false)
        } else {
            let t = self.at(corners);
            let at = accurate_centre(t);
            (at, self.field.inside(at)?)
        };
        let k = cell as usize;
        if k >= self.middles.len() {
            self.middles.resize(k + 1, (Point3::ZERO, false));
        }
        self.middles[k] = found;
        Ok(())
    }

    /// The place of the face across `slot` of a cell inside, if the cell there is outside.
    fn place(&self, cell: u32, slot: usize) -> Result<Option<([Point3; 3], Point3)>, SurfaceError> {
        let (corners, beside) = self.all.cell(cell);
        let next = beside[slot];
        if !self.middles[cell as usize].1 || self.middles[next as usize].1 {
            return Ok(None);
        }
        let mut face = [Point3::ZERO; 3];
        for (k, i) in (0..4).filter(|&i| i != slot).enumerate() {
            face[k] = self.all.points()[corners[i] as usize];
        }
        let from = self.middles[cell as usize].0;
        let to = if self.all.cell(next).0.contains(&INFINITE) {
            // Out of the hull and the box.
            let normal = (face[1] - face[0])
                .cross(face[2] - face[0])
                .normalize_or_zero();
            let across = self.all.points()[corners[slot] as usize];
            let out = if (across - face[0]).dot(normal) > 0.0 {
                -normal
            } else {
                normal
            };
            from + out * (2.0 * self.field.bounds.diagonal().length())
        } else {
            self.middles[next as usize].0
        };
        Ok(Some((face, self.field.between(from, to)?)))
    }

    /// Put a face in the queue if it is over a bound.
    fn ask(&mut self, cell: u32, slot: usize) -> Result<(), SurfaceError> {
        let Some((face, place)) = self.place(cell, slot)? else {
            return Ok(());
        };
        let radius = place.distance(face[0]);
        let [a, b, c] = face;
        let sides = [(b - a).length(), (c - b).length(), (a - c).length()];
        let doubled = (b - a).cross(c - a).length();
        // By the sine rule the shortest side is twice the circle's radius times the least sine.
        let circle = sides[0] * sides[1] * sides[2] / (2.0 * doubled);
        let sine = sides.into_iter().fold(f64::INFINITY, f64::min) / (2.0 * circle);
        let over = (radius / self.size.radius)
            .max(self.size.angle.sin() / sine)
            .max(middle(face).distance(place) / self.size.deviation);
        if over > 1.0 || over.is_nan() {
            let corners = self.all.cell(cell).0;
            let over = if over.is_nan() { f64::INFINITY } else { over };
            self.bad.push(Bad {
                over,
                corners,
                cell,
                slot,
                place,
            });
        }
        Ok(())
    }

    /// Add a point and look at the faces it made; `false` where there is one already.
    fn insert(&mut self, p: Point3) -> Result<bool, SurfaceError> {
        if matches!(self.all.insert(p)?, Insertion::Duplicate(_)) {
            return Ok(false);
        }
        let made = self.all.last_made().to_vec();
        for &cell in &made {
            self.label(cell)?;
        }
        for cell in made {
            for slot in 0..4 {
                self.ask(cell, slot)?;
                let next = self.all.cell(cell).1[slot];
                if let Some(back) = self.all.cell(next).1.iter().position(|&c| c == cell) {
                    self.ask(next, back)?;
                }
            }
        }
        Ok(true)
    }

    fn grow(&mut self) -> Result<(), SurfaceError> {
        while let Some(bad) = self.bad.pop() {
            if !self.all.is_alive(bad.cell) || self.all.cell(bad.cell).0 != bad.corners {
                continue;
            }
            // The cell beside it may be another by now, and the face none or elsewhere.
            if !matches!(self.place(bad.cell, bad.slot)?, Some((_, place)) if place == bad.place) {
                continue;
            }
            self.check()?;
            if !self.insert(bad.place)? {
                return Err(SurfaceError::TooFine { at: bad.place });
            }
        }
        Ok(())
    }

    fn check(&self) -> Result<(), SurfaceError> {
        let most = self.size.most;
        if self.all.points().len() >= most {
            return Err(SurfaceError::TooManyPoints { most });
        }
        Ok(())
    }

    /// The faces between inside and outside, counter-clockwise from outside, each with its place.
    fn faces(&self) -> Result<Vec<([u32; 3], Point3)>, SurfaceError> {
        let mut out = Vec::new();
        for cell in 0..self.all.cell_slots() {
            if !self.all.is_alive(cell) || !self.middles[cell as usize].1 {
                continue;
            }
            let [a, b, c, d] = self.all.cell(cell).0;
            for (slot, face) in [[b, c, d], [a, d, c], [a, b, d], [a, c, b]]
                .into_iter()
                .enumerate()
            {
                if let Some((_, place)) = self.place(cell, slot)? {
                    out.push((face, place));
                }
            }
        }
        Ok(out)
    }

    /// Where the faces are no manifold, at an edge of more than two or a corner of more than one fan,
    /// the place of the largest face there; finer, the surface comes apart.
    fn pinches(&self, faces: &[([u32; 3], Point3)]) -> Vec<Point3> {
        let mut edges: HashMap<[u32; 2], Vec<usize>> = HashMap::new();
        let mut fans: HashMap<u32, (Vec<[u32; 2]>, Vec<usize>)> = HashMap::new();
        for (k, &([a, b, c], _)) in faces.iter().enumerate() {
            for [p, q, r] in [[a, b, c], [b, c, a], [c, a, b]] {
                edges.entry([p.min(q), p.max(q)]).or_default().push(k);
                let (fan, at) = fans.entry(p).or_default();
                fan.push([q, r]);
                at.push(k);
            }
        }
        let radius = |k: &usize| {
            faces[*k]
                .1
                .distance_squared(self.all.points()[faces[*k].0[0] as usize])
        };
        let largest = |at: &Vec<usize>| {
            at.iter()
                .copied()
                .max_by(|i, j| radius(i).total_cmp(&radius(j)).then(j.cmp(i)))
        };
        let bad_edges = edges
            .values()
            .filter(|at| at.len() != 2)
            .filter_map(largest);
        let bad_fans = fans
            .values()
            .filter(|(fan, _)| !whole(fan))
            .filter_map(|(_, at)| largest(at));
        let mut all: Vec<usize> = bad_edges.chain(bad_fans).collect();
        all.sort_unstable();
        all.dedup();
        all.into_iter().map(|k| faces[k].1).collect()
    }
}

/// Points of the surface all over the box, none nearer to another than half a radius.
fn seeds<F: Fn(Point3) -> f64>(
    field: &Field<'_, F>,
    radius: f64,
) -> Result<Vec<Point3>, SurfaceError> {
    let (lo, long) = (field.bounds.min, field.bounds.diagonal());
    let count = (long / radius).ceil().max(Vec3::ONE);
    // As many places as a few million.
    let places = count.x * count.y * count.z;
    if places.is_nan() || places > 1.6e7 {
        return Err(SurfaceError::InvalidBounds);
    }
    let n = [count.x as usize, count.y as usize, count.z as usize];
    let at = |i: usize, j: usize, k: usize| {
        lo + long
            * Vec3::new(
                i as f64 / n[0] as f64,
                j as f64 / n[1] as f64,
                k as f64 / n[2] as f64,
            )
    };
    let index = |i: usize, j: usize, k: usize| (k * (n[1] + 1) + j) * (n[0] + 1) + i;
    let mut inside = vec![false; (n[0] + 1) * (n[1] + 1) * (n[2] + 1)];
    for k in 0..=n[2] {
        for j in 0..=n[1] {
            for i in 0..=n[0] {
                let p = at(i, j, k);
                let there = field.inside(p)?;
                let rim = i == 0 || j == 0 || k == 0 || i == n[0] || j == n[1] || k == n[2];
                if there && rim {
                    return Err(SurfaceError::LeavesBounds { at: p });
                }
                inside[index(i, j, k)] = there;
            }
        }
    }
    let mut taken: HashMap<[i64; 3], Vec<Point3>> = HashMap::new();
    let mut out = Vec::new();
    for k in 0..=n[2] {
        for j in 0..=n[1] {
            for i in 0..=n[0] {
                for (a, b, c) in [(i + 1, j, k), (i, j + 1, k), (i, j, k + 1)] {
                    if a > n[0]
                        || b > n[1]
                        || c > n[2]
                        || inside[index(i, j, k)] == inside[index(a, b, c)]
                    {
                        continue;
                    }
                    let (p, q) = (at(i, j, k), at(a, b, c));
                    let (p, q) = if inside[index(i, j, k)] {
                        (p, q)
                    } else {
                        (q, p)
                    };
                    let found = field.between(p, q)?;
                    let cell = ((found - lo) / (0.5 * radius))
                        .floor()
                        .to_array()
                        .map(|v| v as i64);
                    let near = (-1..=1).any(|x| {
                        (-1..=1).any(|y| {
                            (-1..=1).any(|z| {
                                let there = taken.get(&[cell[0] + x, cell[1] + y, cell[2] + z]);
                                there.is_some_and(|all| {
                                    all.iter().any(|p| p.distance(found) < 0.5 * radius)
                                })
                            })
                        })
                    });
                    if !near {
                        taken.entry(cell).or_default().push(found);
                        out.push(found);
                    }
                }
            }
        }
    }
    if out.is_empty() {
        return Err(SurfaceError::NoSurface);
    }
    Ok(out)
}

/// The surface where a function is zero as a closed mesh, with its triangles as large, even and near
/// as `size` asks: a two-manifold that does not cross itself.
///
/// `value` is below zero inside, as for [level sets](https://docs.rs/axiolid-levelset); a signed
/// distance does, and any continuous function. The surface must lie within `bounds`. Its corners lie on
/// the surface to the last places of their coordinates.
///
/// The surface is to be smooth. An edge or corner of it is not kept but cut off, within the deviation
/// asked for, and takes many more points the smaller that is.
///
/// ```
/// use axiolid_core::{Aabb, Point3};
/// use axiolid_tetrahedralize::{surface_mesh, SurfaceSize};
///
/// let ball = |p: Point3| p.length() - 1.0;
/// let within = Aabb { min: Point3::splat(-1.5), max: Point3::splat(1.5) };
/// let size = SurfaceSize { radius: 0.3, deviation: 0.02, angle: 0.5, most: 10_000 };
/// let mesh = surface_mesh(ball, within, size)?;
/// assert!(mesh.points.iter().all(|p| (p.length() - 1.0).abs() < 1e-12));
/// assert_eq!(mesh.points.len() * 2, mesh.triangles.len() + 4);
/// # Ok::<(), axiolid_tetrahedralize::SurfaceError>(())
/// ```
///
/// # Errors
///
/// [`SurfaceError`]: sizes, an angle or a box that do not serve, a value that is not finite, a surface
/// that leaves the box or is not there, bounds finer than the coordinates, and more points needed than
/// `size.most`.
pub fn surface_mesh<F: Fn(Point3) -> f64>(
    value: F,
    bounds: Aabb,
    size: SurfaceSize,
) -> Result<SurfaceMesh, SurfaceError> {
    let SurfaceSize {
        radius,
        deviation,
        angle,
        ..
    } = size;
    if !(radius > 0.0
        && radius.is_finite()
        && deviation > 0.0
        && (0.0..=std::f64::consts::FRAC_PI_6).contains(&angle))
    {
        return Err(SurfaceError::InvalidSize);
    }
    if !bounds.is_finite() || !bounds.min.cmplt(bounds.max).all() {
        return Err(SurfaceError::InvalidBounds);
    }
    let reach = bounds.min.abs().max(bounds.max.abs()).max_element();
    let near = 4.0 * f64::EPSILON * reach;
    let field = Field {
        value: &value,
        bounds,
        near,
    };
    let seeds = seeds(&field, radius)?;
    let mut growing = Growing {
        all: Delaunay3::new(),
        field,
        size,
        middles: Vec::new(),
        bad: BinaryHeap::new(),
    };
    // The corners of a box far round: the points on the surface then never lie in a plane, and no
    // face of the mesh is one of the hull's.
    let far = bounds.diagonal() * 4.0;
    for k in 0..8 {
        let pick = |axis: usize| {
            if k >> axis & 1 == 1 {
                bounds.max[axis] + far[axis]
            } else {
                bounds.min[axis] - far[axis]
            }
        };
        growing.all.insert(Point3::new(pick(0), pick(1), pick(2)))?;
    }
    for cell in 0..growing.all.cell_slots() {
        if growing.all.is_alive(cell) {
            growing.label(cell)?;
        } else {
            growing.middles.resize(
                growing.middles.len().max(cell as usize + 1),
                (Point3::ZERO, false),
            );
        }
    }
    for seed in seeds {
        growing.check()?;
        growing.insert(seed)?;
    }
    let faces = loop {
        growing.grow()?;
        let faces = growing.faces()?;
        let pinches = growing.pinches(&faces);
        let Some(&at) = pinches.first() else {
            break faces;
        };
        let mut added = false;
        for place in pinches {
            growing.check()?;
            added |= growing.insert(place)?;
        }
        if !added {
            return Err(SurfaceError::TooFine { at });
        }
    };
    let mut name = HashMap::new();
    let mut out = SurfaceMesh {
        points: Vec::new(),
        triangles: Vec::new(),
    };
    for (face, _) in faces {
        out.triangles.push(face.map(|v| {
            *name.entry(v).or_insert_with(|| {
                out.points.push(growing.all.points()[v as usize]);
                out.points.len() - 1
            })
        }));
    }
    Ok(out)
}
