//! Edge collapse ordered and placed by quadric error, with a certified deviation (#207, #208).
//!
//! # What it does
//!
//! Every vertex carries the sum of the squared distances to the planes of the triangles it came
//! from, a quadric (Garland and Heckbert, "Surface simplification using quadric error metrics",
//! 1997), each by its triangle's area. The edge whose collapse costs least goes first, and the
//! vertex it leaves is put where its quadric is least. So a flat wall divided a hundred times
//! comes down to its corners at no cost, and a curved one keeps its triangles where it bends.
//!
//! A quadric is an ordering, not a bound: it knows planes, not where triangles end. What is
//! promised, that no point of either surface lies farther than
//! [`SimplifyOptions::max_deviation`] from the other, is shown on the result, in either of two
//! ways:
//!
//! - by its steps. The triangles round a collapsed edge before and after have one outline, or
//!   along a boundary one but for a sliver. Seen along a direction that all of them face, both
//!   cover what the outline winds round, so a point of either has one of the other over or under
//!   it, no farther than all their heights lie apart. Each triangle carries the most its points
//!   can have moved so. On flat ground that is rounding, however much goes.
//! - by [`hausdorff_distance`] where the steps add up to too much, as they do on a curved
//!   surface, whose bounds do not add up but overlap.
//!
//! A result that neither shows to be near enough is done again with half the reach, and in the
//! end not at all.
//!
//! # What is kept
//!
//! - A two-manifold stays one, of the same topology: only collapses that satisfy the link
//!   condition are made, and none that turns a triangle over.
//! - An open boundary is a line: a vertex on it only slides along it, to within the deviation,
//!   and with [`SimplifyOptions::pin_boundary`] not at all, so that a patch still fits its
//!   neighbour.
//! - With [`SimplifyOptions::feature_angle`], so is an edge whose triangles meet at a larger
//!   angle. A corner, where such lines end, meet or turn by more than it, stays where it is.
//!
//! Normals and attribute channels are not carried.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use axiolid_core::{Point3, Scalar, Vec3};
use axiolid_measure::{hausdorff_distance, HausdorffError};
use axiolid_mesh::{
    EdgeId, ElementMap, FaceId, HalfedgeBuildError, HalfedgeId, HalfedgeMesh, TriMesh, VertexId,
};
use thiserror::Error;

/// How often a result past the deviation is done again with half the reach.
const ATTEMPTS: usize = 8;
/// The accuracy a result is measured to, as a share of the deviation asked for.
const ACCURACY: Scalar = 0.02;
/// How much more a line's own planes weigh than a triangle's of its size.
const LINE_WEIGHT: Scalar = 10.0;
/// The least cosine between a triangle's normals before and after a collapse.
const TURN: Scalar = 0.2;
/// The least shape, `1` for an equilateral triangle and `0` for a sliver, a collapse may make
/// where there was none as bad.
const SHAPE: Scalar = 0.01;

/// What to keep; see the [module documentation](self).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct SimplifyOptions {
    /// The farthest any point of either surface may lie from the other.
    pub max_deviation: Scalar,
    /// Stop at this many triangles; as few as the deviation allows where there is none.
    pub triangle_budget: Option<usize>,
    /// Leave every vertex on an open boundary where it is.
    pub pin_boundary: bool,
    /// Keep edges whose triangles' normals differ by more than this angle, in radians.
    pub feature_angle: Option<Scalar>,
}

impl SimplifyOptions {
    /// As few triangles as `max_deviation` allows.
    #[must_use]
    pub const fn new(max_deviation: Scalar) -> Self {
        Self {
            max_deviation,
            triangle_budget: None,
            pin_boundary: false,
            feature_angle: None,
        }
    }

    /// Stop at `triangles`.
    #[must_use]
    pub const fn with_triangle_budget(self, triangles: usize) -> Self {
        Self {
            triangle_budget: Some(triangles),
            ..self
        }
    }

    /// Leave the open boundary as it is.
    #[must_use]
    pub const fn with_pinned_boundary(self) -> Self {
        Self {
            pin_boundary: true,
            ..self
        }
    }

    /// Keep edges sharper than `angle` radians.
    #[must_use]
    pub const fn with_feature_angle(self, angle: Scalar) -> Self {
        Self {
            feature_angle: Some(angle),
            ..self
        }
    }
}

/// What a simplification did.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct SimplifyReport {
    /// Triangles before.
    pub input_triangles: usize,
    /// Triangles after.
    pub output_triangles: usize,
    /// Edges collapsed.
    pub collapses: usize,
    /// No point of either surface lies farther than this from the other: certified, and at most
    /// the deviation asked for.
    pub deviation: Scalar,
}

/// Why a mesh was not simplified.
#[derive(Debug, Clone, PartialEq, Error)]
#[non_exhaustive]
pub enum SimplifyError {
    /// The deviation is not a positive finite length.
    #[error("deviation {0} is not a positive finite length")]
    InvalidDeviation(Scalar),
    /// The feature angle is not between nothing and a half turn.
    #[error("feature angle {0} is not between 0 and pi")]
    InvalidFeatureAngle(Scalar),
    /// The mesh is not an oriented two-manifold, with or without boundary.
    #[error("the mesh is no oriented two-manifold: {0}")]
    NotManifold(#[from] HalfedgeBuildError),
    /// The result could not be measured against the mesh.
    #[error("the deviation could not be measured: {0}")]
    Unmeasured(#[from] HausdorffError),
}

/// Simplify an oriented two-manifold mesh within `options`. Deterministic.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_decimate::{simplify, SimplifyOptions};
/// use axiolid_mesh::TriMesh;
///
/// // A square of 2 x 2 cells, all flat: its middle, and its sides' middles, go.
/// let at = |k: u32| Point3::new(f64::from(k % 3), f64::from(k / 3), 0.0);
/// let cell = |c: u32| [c, c + 1, c + 4, c, c + 4, c + 3];
/// let square = TriMesh::new((0..9).map(at).collect(), [0, 1, 3, 4].into_iter().flat_map(cell).collect());
/// let (out, report) = simplify(&square, &SimplifyOptions::new(1e-6))?;
/// assert_eq!((report.input_triangles, out.triangle_count()), (8, 2));
/// assert!(report.deviation < 1e-12);
/// # Ok::<(), axiolid_decimate::SimplifyError>(())
/// ```
///
/// # Errors
///
/// [`SimplifyError`]: options that are none, and a mesh that is no oriented two-manifold.
pub fn simplify(
    mesh: &TriMesh,
    options: &SimplifyOptions,
) -> Result<(TriMesh, SimplifyReport), SimplifyError> {
    let bound = options.max_deviation;
    if !(bound.is_finite() && bound > 0.0) {
        return Err(SimplifyError::InvalidDeviation(bound));
    }
    if let Some(angle) = options.feature_angle {
        if !(0.0..=core::f64::consts::PI).contains(&angle) {
            return Err(SimplifyError::InvalidFeatureAngle(angle));
        }
    }
    let whole = HalfedgeMesh::from_tri_mesh(mesh)?;
    let input_triangles = whole.face_count();
    let mut reach = bound;
    for _ in 0..ATTEMPTS {
        let mut work = Collapser::new(whole.clone(), options);
        let collapses = work.run(reach, options.triangle_budget.unwrap_or(0));
        if collapses == 0 {
            break;
        }
        let stepped = work
            .mesh
            .faces()
            .map(|f| work.moved[f])
            .fold(0.0, Scalar::max);
        work.mesh.compact();
        // Every face is a triangle: a collapse makes no other.
        let Ok(out) = work.mesh.to_tri_mesh() else {
            break;
        };
        let deviation = if stepped <= bound {
            stepped
        } else {
            hausdorff_distance(mesh, &out, ACCURACY * bound)?
                .distance
                .upper
        };
        if deviation <= bound {
            let report = SimplifyReport {
                input_triangles,
                output_triangles: out.triangle_count(),
                collapses,
                deviation,
            };
            return Ok((out, report));
        }
        reach *= 0.5;
    }
    let report = SimplifyReport {
        input_triangles,
        output_triangles: input_triangles,
        collapses: 0,
        deviation: 0.0,
    };
    Ok((mesh.clone(), report))
}

/// The weighted sum of squared distances to planes, and the weights' sum.
#[derive(Debug, Clone, Copy, Default)]
struct Quadric {
    /// `sum w n n^T`: xx, xy, xz, yy, yz, zz.
    a: [Scalar; 6],
    b: Vec3,
    c: Scalar,
    weight: Scalar,
}

impl Quadric {
    fn plane(normal: Vec3, through: Vec3, weight: Scalar) -> Self {
        let d = -normal.dot(through);
        let n = normal * weight;
        Self {
            a: [
                n.x * normal.x,
                n.x * normal.y,
                n.x * normal.z,
                n.y * normal.y,
                n.y * normal.z,
                n.z * normal.z,
            ],
            b: n * d,
            c: weight * d * d,
            weight,
        }
    }

    fn add(&mut self, other: &Self) {
        for (a, b) in self.a.iter_mut().zip(other.a) {
            *a += b;
        }
        self.b += other.b;
        self.c += other.c;
        self.weight += other.weight;
    }

    fn times(&self, p: Vec3) -> Vec3 {
        let [xx, xy, xz, yy, yz, zz] = self.a;
        Vec3::new(
            xx * p.x + xy * p.y + xz * p.z,
            xy * p.x + yy * p.y + yz * p.z,
            xz * p.x + yz * p.y + zz * p.z,
        )
    }

    fn at(&self, p: Vec3) -> Scalar {
        (p.dot(self.times(p)) + 2.0 * self.b.dot(p) + self.c).max(0.0)
    }

    /// Where it is least, unless that is a line or a plane.
    fn least(&self) -> Option<Vec3> {
        let [xx, xy, xz, yy, yz, zz] = self.a;
        let (r0, r1, r2) = (
            Vec3::new(xx, xy, xz),
            Vec3::new(xy, yy, yz),
            Vec3::new(xz, yz, zz),
        );
        let det = r0.dot(r1.cross(r2));
        let mean = (xx + yy + zz) / 3.0;
        (det > 1e-6 * mean * mean * mean).then(|| {
            // Symmetric, so its rows are its columns.
            -(r1.cross(r2) * self.b.x + r2.cross(r0) * self.b.y + r0.cross(r1) * self.b.z) / det
        })
    }
}

/// How freely a vertex moves.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Hold {
    Free,
    /// On a line, a boundary or a feature: along it.
    Line,
    Fixed,
}

/// A collapse to try: least cost first, then the shortest edge, then by number.
#[derive(Debug, Clone, Copy)]
struct Candidate {
    cost: Scalar,
    length: Scalar,
    halfedge: HalfedgeId,
    /// The ends and their ages when it was found: it is stale once either has changed, and an
    /// edge may have come to join others.
    ends: [(VertexId, u32); 2],
    at: Vec3,
}

impl PartialEq for Candidate {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Candidate {}

impl PartialOrd for Candidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Candidate {
    fn cmp(&self, other: &Self) -> Ordering {
        // The heap gives the greatest first.
        let key = |c: &Self| (c.halfedge, c.ends);
        other
            .cost
            .total_cmp(&self.cost)
            .then(other.length.total_cmp(&self.length))
            .then(key(other).cmp(&key(self)))
    }
}

struct Collapser {
    mesh: HalfedgeMesh,
    /// The middle of the mesh, which quadrics are read about.
    middle: Point3,
    /// The rounding of a cost, over its quadric's weight.
    nothing: Scalar,
    quadrics: Vec<Quadric>,
    lines: ElementMap<EdgeId, bool>,
    /// The farthest a point of each face can have moved, by the heights of its collapses.
    moved: ElementMap<FaceId, Scalar>,
    ages: Vec<u32>,
    pin_boundary: bool,
    /// The cosine of the most a line may turn at a vertex that slides along it.
    straight: Scalar,
}

impl Collapser {
    fn new(mesh: HalfedgeMesh, options: &SimplifyOptions) -> Self {
        let (low, high) = mesh.positions().iter().fold(
            (Point3::INFINITY, Point3::NEG_INFINITY),
            |(low, high), &p| (low.min(p), high.max(p)),
        );
        let middle = low.midpoint(high);
        let size = (high - low).length();
        let mut this = Self {
            middle,
            nothing: 16.0 * Scalar::EPSILON * size * size,
            quadrics: vec![Quadric::default(); mesh.positions().len()],
            lines: ElementMap::new(false),
            moved: ElementMap::new(0.0),
            ages: vec![0; mesh.positions().len()],
            pin_boundary: options.pin_boundary,
            straight: options
                .feature_angle
                .unwrap_or(core::f64::consts::FRAC_PI_6)
                .cos(),
            mesh,
        };
        let sharp = options.feature_angle.map_or(-2.0, Scalar::cos);
        for f in this.mesh.faces() {
            let corners: Vec<VertexId> = this.mesh.face_vertices(f).collect();
            let normal = this.normal(this.mesh.face_halfedge(f));
            let area = 0.5 * normal.length();
            if area > 0.0 {
                let plane = Quadric::plane(normal / (2.0 * area), this.near(corners[0]), area);
                for v in corners {
                    this.quadrics[v.index()].add(&plane);
                }
            }
        }
        let edges: Vec<EdgeId> = this.mesh.edges().collect();
        for e in edges {
            let sides = [0, 1].map(|side| this.mesh.edge_halfedge(e, side));
            let bare = sides.iter().any(|&h| this.mesh.is_boundary_halfedge(h));
            let normals = sides.map(|h| {
                let face = this.mesh.face(h);
                face.map_or(Vec3::ZERO, |_| this.normal(h).normalize_or_zero())
            });
            if !bare && normals[0].dot(normals[1]) >= sharp {
                continue;
            }
            this.lines[e] = true;
            // Planes through the line, square to its triangles, hold a vertex to it.
            let [a, b] = this.mesh.edge_vertices(e).map(|v| this.near(v));
            for normal in normals.into_iter().filter(|n| *n != Vec3::ZERO) {
                let across = (b - a).cross(normal).normalize_or_zero();
                let weight = LINE_WEIGHT * (b - a).length_squared();
                let plane = Quadric::plane(across, a, weight);
                for v in this.mesh.edge_vertices(e) {
                    this.quadrics[v.index()].add(&plane);
                }
            }
        }
        this
    }

    /// Collapse until `budget` triangles are left or none costs less than `reach` allows.
    fn run(&mut self, reach: Scalar, budget: usize) -> usize {
        let edges: Vec<EdgeId> = self.mesh.edges().collect();
        let mut heap: BinaryHeap<Candidate> = edges
            .into_iter()
            .filter_map(|e| self.candidate(self.mesh.edge_halfedge(e, 0), reach))
            .collect();
        let mut collapses = 0;
        while self.mesh.face_count() > budget {
            let Some(next) = heap.pop() else { break };
            let h = next.halfedge;
            if !self.mesh.contains_halfedge(h) || next.ends != self.aged_ends(h) {
                continue;
            }
            let Some(kept) = self.collapse(h, next.at) else {
                continue;
            };
            collapses += 1;
            let around: Vec<HalfedgeId> = self.mesh.outgoing_halfedges(kept).collect();
            heap.extend(around.into_iter().filter_map(|h| self.candidate(h, reach)));
        }
        collapses
    }

    /// What collapsing an edge would cost, `None` where it may not be or where it reaches too
    /// far.
    fn candidate(&self, h: HalfedgeId, reach: Scalar) -> Option<Candidate> {
        let [u, v] = self.ends(h);
        let (a, b) = (self.near(u), self.near(v));
        let mut both = self.quadrics[u.index()];
        both.add(&self.quadrics[v.index()]);
        let line = self.lines[self.mesh.edge(h)];
        let at = match (self.hold(u), self.hold(v)) {
            (Hold::Fixed, Hold::Fixed) => return None,
            // Off a line only onto it, and along a line only by it.
            (Hold::Fixed | Hold::Line, Hold::Free) => a,
            (Hold::Free, Hold::Fixed | Hold::Line) => b,
            (Hold::Fixed, Hold::Line) if line => a,
            (Hold::Line, Hold::Fixed) if line => b,
            (Hold::Line, Hold::Line) if line => self.best(&both, a, b, None),
            (Hold::Free, Hold::Free) => self.best(&both, a, b, both.least()),
            _ => return None,
        };
        let cost = both.at(at);
        // The mean distance to the planes of the triangles gone into it.
        if cost > reach * reach * both.weight {
            return None;
        }
        Some(Candidate {
            cost: if cost <= self.nothing * both.weight {
                0.0
            } else {
                cost
            },
            length: a.distance(b),
            halfedge: h,
            ends: self.aged_ends(h),
            at,
        })
    }

    /// The cheapest place for the edge `a b`'s vertex: an end where that is as good as any.
    fn best(&self, quadric: &Quadric, a: Vec3, b: Vec3, least: Option<Vec3>) -> Vec3 {
        let d = b - a;
        let bend = d.dot(quadric.times(d));
        let slope = d.dot(quadric.times(a) + quadric.b);
        let along = if bend > 0.0 {
            (-slope / bend).clamp(0.0, 1.0)
        } else {
            0.5
        };
        let near = |p: &Vec3| p.distance(a.midpoint(b)) <= 2.0 * d.length();
        let others = [Some(b), Some(a + d * along), least.filter(near)];
        others.into_iter().flatten().fold(a, |best, p| {
            if quadric.at(p) + self.nothing * quadric.weight < quadric.at(best) {
                p
            } else {
                best
            }
        })
    }

    /// Collapse the edge to a vertex at `at`, or leave it where that would harm the mesh.
    fn collapse(&mut self, h: HalfedgeId, at: Vec3) -> Option<VertexId> {
        let [u, v] = self.ends(h);
        let at = if at == self.near(u) {
            self.mesh.position(u)
        } else if at == self.near(v) {
            self.mesh.position(v)
        } else {
            self.middle + at
        };
        if !self.keeps_its_side(u, v, at) || !self.keeps_its_side(v, u, at) {
            return None;
        }
        // The two sides beside the edge on either hand become one, a line where either was.
        let o = self.mesh.opposite(h);
        let mut merged = [None; 2];
        for (slot, side) in merged.iter_mut().zip([h, o]) {
            if self.mesh.face(side).is_some() {
                let (next, prev) = (self.mesh.next(side), self.mesh.prev(side));
                let line = self.lines[self.mesh.edge(next)] || self.lines[self.mesh.edge(prev)];
                *slot = Some((self.mesh.target(next), line));
            }
        }
        let off = self.step(h, at);
        let kept = self.mesh.collapse_edge(h).ok()?;
        for (apex, line) in merged.into_iter().flatten() {
            if let Some(side) = self.mesh.find_halfedge(kept, apex) {
                let edge = self.mesh.edge(side);
                self.lines[edge] = line;
            }
        }
        self.mesh.set_position(kept, at);
        let faces: Vec<FaceId> = self.mesh.vertex_faces(kept).collect();
        for f in faces {
            self.moved[f] = off;
        }
        let other = self.quadrics[u.index()];
        self.quadrics[kept.index()].add(&other);
        self.ages[kept.index()] += 1;
        Some(kept)
    }

    /// How far a point of the triangles round the edge `h` can have moved at most once it is
    /// collapsed to `at`, with what their points had before; infinite where that is not shown.
    fn step(&self, h: HalfedgeId, at: Point3) -> Scalar {
        let [u, v] = self.ends(h);
        let mut faces: Vec<FaceId> = [u, v]
            .iter()
            .flat_map(|&v| self.mesh.vertex_faces(v))
            .collect();
        faces.sort_unstable();
        faces.dedup();
        let old: Vec<[Vec3; 3]> = faces
            .iter()
            .map(|&f| {
                let mut corners = [Vec3::ZERO; 3];
                for (slot, v) in corners.iter_mut().zip(self.mesh.face_vertices(f)) {
                    *slot = self.mesh.position(v) - at;
                }
                corners
            })
            .collect();
        let normal = |[a, b, c]: [Vec3; 3]| (b - a).cross(c - a);
        let up = old
            .iter()
            .copied()
            .map(normal)
            .sum::<Vec3>()
            .normalize_or_zero();
        let ends = [u, v].map(|v| self.mesh.position(v) - at);
        let new = old
            .iter()
            .map(|corners| corners.map(|p| if ends.contains(&p) { Vec3::ZERO } else { p }))
            // The two on the edge are gone: they had both its ends.
            .filter(|c| c.iter().filter(|p| **p == Vec3::ZERO).count() < 2);
        if !old
            .iter()
            .copied()
            .chain(new)
            .all(|c| normal(c).dot(up) > 0.0)
        {
            return Scalar::INFINITY;
        }
        let (low, high) = old
            .iter()
            .flatten()
            .map(|p| p.dot(up))
            .fold((0.0, 0.0), |(low, high): (Scalar, Scalar), z| {
                (low.min(z), high.max(z))
            });
        let size = old
            .iter()
            .flatten()
            .map(|p| p.length())
            .fold(0.0, Scalar::max);
        let before = faces.iter().map(|&f| self.moved[f]).fold(0.0, Scalar::max);
        before + (high - low) + self.rim_step(h, at) + 32.0 * Scalar::EPSILON * size
    }

    /// How wide the sliver is that a collapse takes from the boundary or adds to it, none where
    /// it leaves the boundary as it is.
    fn rim_step(&self, h: HalfedgeId, at: Point3) -> Scalar {
        let sides = [h, self.mesh.opposite(h)];
        let along = sides
            .into_iter()
            .find(|&h| self.mesh.is_boundary_halfedge(h));
        // The boundary halfedges from the vertex before the first that moves to the one after the
        // last: `a u v b` along the edge, and `a w b` through one end of an edge off it.
        let (first, last) = if let Some(rim) = along {
            (self.mesh.prev(rim), self.mesh.next(rim))
        } else {
            let on_rim = |&v: &VertexId| self.mesh.is_boundary_vertex(v);
            let Some(w) = self.ends(h).into_iter().find(on_rim) else {
                return 0.0;
            };
            // A vertex on the boundary stores its boundary halfedge.
            match self.mesh.vertex_halfedge(w) {
                Some(out) if self.mesh.position(w) != at => (self.mesh.prev(out), out),
                _ => return 0.0,
            }
        };
        let place = |v: VertexId| self.mesh.position(v);
        let (mut a, mut b) = (
            place(self.mesh.source(first)),
            place(self.mesh.target(last)),
        );
        let (u, v) = (
            place(self.mesh.target(first)),
            place(self.mesh.source(last)),
        );
        // It will run `a at b`: what lies between is in the hull of them all, and if that lies
        // along the new line from end to end, no farther from it than it is wide. Where `at` is
        // one of two, the line changes on its other side only.
        if at == u {
            a = u;
        } else if at == v {
            b = v;
        }
        let (length, along) = (a.distance(b), (b - a).normalize_or_zero());
        let mut wide: Scalar = 0.0;
        for p in [u, v, at] {
            let reach = (p - a).dot(along);
            if !(-1e-12 * length..=length * (1.0 + 1e-12)).contains(&reach) {
                return Scalar::INFINITY;
            }
            wide = wide.max(((p - a) - along * reach).length());
        }
        2.0 * wide
    }

    /// Whether the triangles round `v` that are left without the edge to `other` still face the
    /// way they did with `v` at `at`, and none becomes a sliver.
    fn keeps_its_side(&self, v: VertexId, other: VertexId, at: Point3) -> bool {
        self.mesh.outgoing_halfedges(v).all(|h| {
            let (b, c) = (self.mesh.target(h), self.mesh.source(self.mesh.prev(h)));
            if self.mesh.face(h).is_none() || b == other || c == other {
                return true;
            }
            let [from, b, c] = [v, b, c].map(|v| self.mesh.position(v));
            let normal = |a: Point3| (b - a).cross(c - a);
            let shape = |a: Point3| {
                let sides = a.distance_squared(b) + b.distance_squared(c) + c.distance_squared(a);
                2.0 * 3.0_f64.sqrt() * normal(a).length() / sides
            };
            let (before, after) = (normal(from), normal(at));
            before.dot(after) > TURN * before.length() * after.length()
                && shape(at) >= SHAPE.min(shape(from))
        })
    }

    fn hold(&self, v: VertexId) -> Hold {
        if self.pin_boundary && self.mesh.is_boundary_vertex(v) {
            return Hold::Fixed;
        }
        let here = self.mesh.position(v);
        let along: Vec<Vec3> = self
            .mesh
            .outgoing_halfedges(v)
            .filter(|&h| self.lines[self.mesh.edge(h)])
            .map(|h| (self.mesh.position(self.mesh.target(h)) - here).normalize_or_zero())
            .collect();
        match along[..] {
            [] => Hold::Free,
            [a, b] if -a.dot(b) >= self.straight => Hold::Line,
            _ => Hold::Fixed,
        }
    }

    fn ends(&self, h: HalfedgeId) -> [VertexId; 2] {
        [self.mesh.source(h), self.mesh.target(h)]
    }

    fn aged_ends(&self, h: HalfedgeId) -> [(VertexId, u32); 2] {
        self.ends(h).map(|v| (v, self.ages[v.index()]))
    }

    fn near(&self, v: VertexId) -> Vec3 {
        self.mesh.position(v) - self.middle
    }

    /// Twice the area along the normal of the triangle beside `h`.
    fn normal(&self, h: HalfedgeId) -> Vec3 {
        let [a, b] = self.ends(h).map(|v| self.near(v));
        let c = self.near(self.mesh.target(self.mesh.next(h)));
        (b - a).cross(c - a)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use axiolid_measure::one_sided_hausdorff;

    /// What a step says no point moves farther than, it does not: on patches from flat to
    /// crumpled, with a straight rim and a ragged one, for every edge and wherever its vertex
    /// goes, the triangles round it before and after lie no farther apart.
    #[test]
    fn a_step_is_no_less_than_the_distance_it_bounds() {
        let mut state = 0x0207_u64;
        let mut random = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as Scalar / (1_u64 << 53) as Scalar - 0.5
        };
        let (mut shown, mut open, mut along_rim) = (0, 0, 0);
        for round in 0..12 {
            let height = [0.0, 0.02, 0.3, 1.5][round % 4];
            let ragged = [0.0, 0.3, 0.8][round % 3];
            let positions: Vec<Point3> = (0..16)
                .map(|k| {
                    let at = Vec3::new(f64::from(k % 4), f64::from(k / 4), 0.0);
                    at + Vec3::new(ragged * random(), ragged * random(), height * random())
                })
                .collect();
            let cell = |c: u32| [c, c + 1, c + 5, c, c + 5, c + 4];
            let cells = (0..9).map(|k| k % 3 + 4 * (k / 3));
            let mesh = TriMesh::new(positions, cells.flat_map(cell).collect());
            let whole = HalfedgeMesh::from_tri_mesh(&mesh).unwrap();
            let work = Collapser::new(whole, &SimplifyOptions::new(1.0));
            for h in work.mesh.halfedges() {
                let [u, v] = work.ends(h).map(|v| work.mesh.position(v));
                let away = Vec3::new(random(), random(), height * random()) * 0.4;
                let rim = work.mesh.is_boundary_edge(work.mesh.edge(h));
                for at in [u, v, u.midpoint(v), u.midpoint(v) + away] {
                    let step = work.step(h, at);
                    if step.is_infinite() {
                        open += 1;
                        continue;
                    }
                    let mut after = work.mesh.clone();
                    let Ok(kept) = after.collapse_edge(h) else {
                        continue;
                    };
                    after.set_position(kept, at);
                    // Only the triangles round it: the rest would hide what these leave bare.
                    let star = |mesh: &HalfedgeMesh, about: &[VertexId]| {
                        let corners: Vec<Point3> = about
                            .iter()
                            .flat_map(|&v| mesh.vertex_faces(v))
                            .flat_map(|f| mesh.face_vertices(f))
                            .map(|v| mesh.position(v))
                            .collect();
                        let indices = (0..corners.len() as u32).collect();
                        TriMesh::new(corners, indices)
                    };
                    let (old, new) = (star(&work.mesh, &work.ends(h)), star(&after, &[kept]));
                    for (from, to) in [(&old, &new), (&new, &old)] {
                        let off = one_sided_hausdorff(from, to, 1e-3).unwrap();
                        assert!(off.lower <= step, "round {round}: {off:?}, step {step}");
                    }
                    shown += 1;
                    along_rim += usize::from(rim);
                }
            }
        }
        assert!(
            shown > 2000 && open > 60 && along_rim > 500,
            "{shown} {open} {along_rim}"
        );
    }
}
