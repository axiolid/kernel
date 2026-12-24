//! The inside of a closed surface as tetrahedra of bounded size and shape (#127).
//!
//! From the triangulation that has the surface among its faces, points are added at the middles of
//! the spheres of tetrahedra that are too large, too large for their shortest edge, or too flat
//! (Shewchuk 1998).
//! Such a point is as far from every other as its sphere's radius, so edges do not get short. One that
//! would come to lie in the least ball about a face or a crease of the surface, or past it, is not
//! added: the face or crease is cut instead.

use std::collections::{HashMap, HashSet};
use std::fmt;

use axiolid_core::{Aabb, Point3, Vec3};
use axiolid_spatial::{Bvh, SpatialItem};

use crate::conform::{centre, sorted, winding, ConformError, Conformer, Edge};
use crate::delaunay::{Insertion, Tetrahedra};

/// How large and how even tetrahedra are to be; see [`tetrahedral_mesh`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TetrahedraSize {
    /// The largest radius a tetrahedron's sphere may have. Infinite for as large as the shape allows.
    pub radius: f64,
    /// The largest radius as a multiple of the tetrahedron's shortest edge. A regular one has 0.61;
    /// 2 is reached wherever the surface has no angle under a right one, and less often is too.
    pub ratio: f64,
    /// The least angle, in radians, between two faces of a tetrahedron; zero asks nothing. The ratio
    /// alone lets flat tetrahedra of even edges through; those without any height are never let be. A quarter, some 15 degrees, was reached for
    /// every shape tried without sharp edges, and a third with about twice the points; nothing proves
    /// it, so `most` bounds the attempt.
    pub angle: f64,
    /// No point is added for a tetrahedron, face or crease with a sphere of a smaller radius than this.
    /// It ends the cutting at sharp edges and corners, where no size is small enough for the ratio.
    pub least: f64,
    /// The most points, those given and those added.
    pub most: usize,
}

/// Why a surface was not filled.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum MeshError {
    /// A size is not positive, or not finite where it must be.
    InvalidSize,
    /// The surface was not recovered.
    Surface(ConformError),
    /// The surface has a boundary, or its triangles do not turn alike, so it has no inside.
    NotClosed,
    /// The points allowed were used up.
    TooManyPoints {
        /// The points allowed.
        most: usize,
    },
}

impl fmt::Display for MeshError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidSize => f.write_str("the sizes of tetrahedra must be positive"),
            Self::Surface(error) => error.fmt(f),
            Self::NotClosed => f.write_str("the surface is not closed, so it has no inside"),
            Self::TooManyPoints { most } => write!(f, "the mesh needs more than {most} points"),
        }
    }
}

impl std::error::Error for MeshError {}

impl From<ConformError> for MeshError {
    fn from(error: ConformError) -> Self {
        Self::Surface(error)
    }
}

/// The inside of a surface as tetrahedra; see [`tetrahedral_mesh`].
#[derive(Debug, Clone, PartialEq)]
pub struct TetrahedralMesh {
    /// The points: those given, by their indices, and then those added.
    pub points: Vec<Point3>,
    /// The tetrahedra the surface winds round, of positive orientation, and their neighbours among
    /// them.
    pub tetrahedra: Tetrahedra,
    /// The surface as faces of the tetrahedra, turning as the input's triangles do.
    pub faces: Vec<[usize; 3]>,
    /// Per face the flat part of the input it belongs to, by its first triangle.
    pub patches: Vec<usize>,
    /// The tetrahedra over a bound, ascending: those left because of [`TetrahedraSize::least`].
    pub over: Vec<usize>,
}

/// The sphere through four points, its middle and radius, and their shortest distance.
fn sphere([a, b, c, d]: [Point3; 4]) -> (Point3, f64, f64) {
    let (u, v, w) = (b - a, c - a, d - a);
    let sum = v.cross(w) * u.length_squared()
        + w.cross(u) * v.length_squared()
        + u.cross(v) * w.length_squared();
    let to = sum / (2.0 * u.dot(v.cross(w)));
    let edges = [u, v, w, c - b, d - b, d - c];
    let short = edges
        .iter()
        .map(|e| e.length())
        .fold(f64::INFINITY, f64::min);
    (a + to, to.length(), short)
}

/// The least angle between two faces of a tetrahedron.
fn least_angle(p: [Point3; 4]) -> f64 {
    let normal = |a: usize, b: usize, c: usize| (p[b] - p[a]).cross(p[c] - p[a]);
    // All outward.
    let faces = [
        normal(1, 2, 3),
        normal(0, 3, 2),
        normal(0, 1, 3),
        normal(0, 2, 1),
    ];
    let mut least = f64::INFINITY;
    for i in 0..4 {
        for j in 0..i {
            let (u, v) = (faces[i], faces[j]);
            least = least.min(u.cross(v).length().atan2(-u.dot(v)));
        }
    }
    least
}

/// Two faces at less than this angle are one, but for rounding.
const FLAT: f64 = 1e-9;

/// Balls, found by the points in them.
struct Balls {
    all: Vec<(Point3, f64)>,
    tree: Bvh<u32>,
}

impl Balls {
    fn new(all: Vec<(Point3, f64)>) -> Self {
        let items = all.iter().enumerate().map(|(k, (p, r))| SpatialItem {
            key: k as u32,
            bounds: Aabb {
                min: *p - Vec3::splat(*r),
                max: *p + Vec3::splat(*r),
            },
        });
        Self {
            tree: Bvh::build(items),
            all,
        }
    }

    /// The balls that hold `p` inside, ascending.
    fn holding(&self, p: Point3) -> Vec<usize> {
        let mut found = Vec::new();
        self.tree.query_aabb(&Aabb { min: p, max: p }, &mut found);
        let inside = |k: &usize| self.all[*k].0.distance(p) < self.all[*k].1 * (1.0 - 1e-9);
        let mut out: Vec<usize> = found.iter().copied().filter(inside).collect();
        out.sort_unstable();
        out
    }
}

/// The face of the surface that the way from inside tetrahedron `k` to `to` crosses first, if any.
fn barrier(
    points: &[Point3],
    all: &Tetrahedra,
    faces: &HashSet<[u32; 3]>,
    mut k: usize,
    to: Point3,
) -> Option<[u32; 3]> {
    let start = all.tetrahedra[k].iter().map(|&v| points[v]).sum::<Point3>() / 4.0;
    let mut from = usize::MAX;
    for _ in 0..all.tetrahedra.len() {
        let t = all.tetrahedra[k];
        let mut out: Option<(f64, usize)> = None;
        for (i, &apex) in t.iter().enumerate() {
            if all.neighbors[k][i] == Some(from) {
                continue;
            }
            let [a, b, c] = across(t, i).map(|v| points[v as usize]);
            let normal = (b - a).cross(c - a);
            let normal = if (points[apex] - a).dot(normal) > 0.0 {
                normal
            } else {
                -normal
            };
            let (begins, ends) = ((start - a).dot(normal), (to - a).dot(normal));
            if ends < 0.0 {
                let when = begins / (begins - ends);
                if out.is_none_or(|(first, _)| when < first) {
                    out = Some((when, i));
                }
            }
        }
        let (_, i) = out?;
        let face = across(t, i);
        if faces.contains(&sorted(face)) {
            return Some(face);
        }
        from = k;
        k = all.neighbors[k][i]?;
    }
    None
}

/// The corners of a tetrahedron but one.
fn across(t: [usize; 4], i: usize) -> [u32; 3] {
    let mut face = [0; 3];
    for (slot, j) in (0..4).filter(|&j| j != i).enumerate() {
        face[slot] = t[j] as u32;
    }
    face
}

/// The inside of a closed surface as tetrahedra no larger and no less even than `size` asks.
///
/// The surface is taken as [`conforming_delaunay`](crate::conforming_delaunay) takes it: triangles that
/// meet in whole edges and corners, turning counter-clockwise from outside, round solids, cavities and
/// nested solids; what it winds round at least once is filled. Its corners stay and its faces are only
/// cut.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_tetrahedralize::{tetrahedral_mesh, TetrahedraSize};
///
/// let at = |k: usize| Point3::new((k & 1) as f64, (k >> 1 & 1) as f64, (k >> 2) as f64);
/// let cube: Vec<Point3> = (0..8).map(at).collect();
/// let faces = [
///     [0, 2, 1], [1, 2, 3], [4, 5, 6], [5, 7, 6], [0, 1, 4], [1, 5, 4],
///     [2, 6, 3], [3, 6, 7], [0, 4, 2], [2, 4, 6], [1, 3, 5], [3, 7, 5],
/// ];
/// let size = TetrahedraSize { radius: 0.3, ratio: 2.0, angle: 0.2, least: 1e-3, most: 10_000 };
/// let mesh = tetrahedral_mesh(&cube, &faces, size)?;
/// assert!(mesh.over.is_empty());
/// assert!(mesh.tetrahedra.tetrahedra.len() > 50);
/// # Ok::<(), axiolid_tetrahedralize::MeshError>(())
/// ```
///
/// # Errors
///
/// [`MeshError`]: sizes that are not positive and an angle no tetrahedron can have, a surface that is refused or not recovered or not
/// closed, and more points needed than `size.most`.
pub fn tetrahedral_mesh(
    points: &[Point3],
    triangles: &[[usize; 3]],
    size: TetrahedraSize,
) -> Result<TetrahedralMesh, MeshError> {
    let TetrahedraSize {
        radius,
        ratio,
        angle,
        least,
        most,
    } = size;
    let sizes = [radius, ratio, least].iter().all(|v| *v > 0.0);
    if !sizes || !least.is_finite() || !(0.0..1.2).contains(&angle) {
        return Err(MeshError::InvalidSize);
    }
    let mut both = Conformer::new(points, triangles)?;
    let mut refining = false;
    loop {
        let all = both.recover(most).map_err(|error| match error {
            ConformError::Unrecovered { points, .. } if refining && points >= most => {
                MeshError::TooManyPoints { most }
            }
            other => other.into(),
        })?;
        refining = true;
        let at = both.delaunay.points();
        let winding = winding(at, &all, &both.surface).ok_or(MeshError::NotClosed)?;
        let mut over: Vec<(f64, usize, Point3, f64)> = Vec::new();
        for (k, t) in all
            .tetrahedra
            .iter()
            .enumerate()
            .filter(|&(k, _)| winding[k] > 0)
        {
            let p = t.map(|v| at[v]);
            let (mut middle, mut r, short) = sphere(p);
            let least_angle = least_angle(p);
            let uneven = if least_angle > FLAT && r.is_finite() {
                (r / short / ratio).max(r / radius).max(angle / least_angle)
            } else {
                // Its corners lie on a circle, and which sphere goes through them is chance. The
                // circle's middle is in all of those, so no point is there yet.
                middle = centre([p[0], p[1], p[2]]);
                r = middle.distance(p[0]);
                f64::INFINITY
            };
            if uneven > 1.0 {
                over.push((uneven, k, middle, r));
            }
        }
        over.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));

        let surface = &both.surface;
        let faces: HashSet<[u32; 3]> = surface.triangles.iter().map(|t| sorted(*t)).collect();
        let creases: Vec<Edge> = {
            let mut all: Vec<Edge> = surface
                .at
                .keys()
                .copied()
                .filter(|&e| surface.crease(e))
                .collect();
            all.sort_unstable();
            all
        };
        let ends = |e: &Edge| e.map(|v| at[v as usize]);
        let at_crease = Balls::new(
            creases
                .iter()
                .map(|e| {
                    let [a, b] = ends(e);
                    (a.midpoint(b), 0.5 * a.distance(b))
                })
                .collect(),
        );
        let circle = |t: [u32; 3]| {
            let corners = t.map(|v| at[v as usize]);
            let middle = centre(corners);
            (middle, middle.distance(corners[0]))
        };
        let circles = surface.triangles.iter().map(|&t| {
            let (middle, r) = circle(t);
            // Nothing is asked of a triangle with no circle.
            if r.is_finite() {
                (middle, r)
            } else {
                (at[t[0] as usize], 0.0)
            }
        });
        let at_face = Balls::new(circles.collect());

        let mut lost: Vec<[u32; 3]> = Vec::new();
        let mut cuts: Vec<(Edge, usize)> = Vec::new();
        let mut asked: HashSet<Edge> = HashSet::new();
        let mut asked_faces: HashSet<[u32; 3]> = HashSet::new();
        let mut added: Vec<Point3> = Vec::new();
        // Cut the creases whose balls hold a point, if there are any.
        let mut cut_near = |p: Point3| {
            let held = at_crease.holding(p);
            for e in held.iter().map(|&e| creases[e]) {
                let [a, b] = ends(&e);
                if 0.5 * a.distance(b) >= least && asked.insert(e) {
                    let at = surface.at[&e].iter().next();
                    cuts.push((e, at.map_or(0, |&t| surface.patches[t as usize])));
                }
            }
            !held.is_empty()
        };
        for &(_, k, middle, r) in &over {
            // A point added before may have ended this one.
            if r < least || !middle.is_finite() || added.iter().any(|p| p.distance(middle) < r) {
                continue;
            }
            if cut_near(middle) {
                continue;
            }
            let mut held: Vec<[u32; 3]> = at_face
                .holding(middle)
                .into_iter()
                .map(|t| surface.triangles[t])
                .collect();
            if held.is_empty() {
                held.extend(barrier(at, &all, &faces, k, middle));
            }
            if held.is_empty() {
                added.push(middle);
                continue;
            }
            for t in held {
                // A face's middle keeps off the creases as a tetrahedron's keeps off the faces, or the
                // two sides of an edge cut each other finer and finer along it.
                let (middle, r) = circle(t);
                if r >= least && !cut_near(middle) && asked_faces.insert(sorted(t)) {
                    lost.push(t);
                }
            }
        }
        let mut stuck = lost.is_empty() && cuts.is_empty();
        for p in added {
            if both.delaunay.points().len() >= most {
                return Err(MeshError::TooManyPoints { most });
            }
            let new = both.delaunay.insert(p).map_err(ConformError::from)?;
            stuck &= !matches!(new, Insertion::Vertex(_));
        }
        if stuck {
            let over = over.into_iter().map(|(_, k, ..)| k).collect();
            return Ok(inside(both, &all, &winding, over));
        }
        both.add(lost, cuts, asked, most)
            .map_err(|error| match error {
                ConformError::Unrecovered { points, .. } if points >= most => {
                    MeshError::TooManyPoints { most }
                }
                other => other.into(),
            })?;
    }
}

/// Keep what is inside.
fn inside(both: Conformer, all: &Tetrahedra, winding: &[i32], over: Vec<usize>) -> TetrahedralMesh {
    let kept: Vec<usize> = (0..winding.len()).filter(|&k| winding[k] > 0).collect();
    let name: HashMap<usize, usize> = kept
        .iter()
        .enumerate()
        .map(|(new, &old)| (old, new))
        .collect();
    let mut over: Vec<usize> = over.into_iter().map(|k| name[&k]).collect();
    over.sort_unstable();
    TetrahedralMesh {
        points: both.delaunay.points().to_vec(),
        tetrahedra: Tetrahedra {
            tetrahedra: kept.iter().map(|&k| all.tetrahedra[k]).collect(),
            neighbors: kept
                .iter()
                .map(|&k| all.neighbors[k].map(|n| n.and_then(|n| name.get(&n).copied())))
                .collect(),
        },
        faces: both
            .surface
            .triangles
            .iter()
            .map(|t| t.map(|v| v as usize))
            .collect(),
        patches: both.surface.patches,
        over,
    }
}
