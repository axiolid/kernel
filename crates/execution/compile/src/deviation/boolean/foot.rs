//! The mesh's distance to a curved exact result (#348), by orthogonal feet.
//!
//! [`super::reverse`] certifies the mesh against a witness mesh laid on the
//! exact faces. On a curved face that witness has a sag of its own, on top of
//! the mesh's, and the mesh's own sag already sits just under the budget: the
//! difference between the two is far too small to search in. Here no witness
//! is made. Each piece of a mesh triangle is bounded against an exact face by
//! the closed-form distance to its surface, for the families that have one:
//! planes, cylinders, elliptical cylinders, cones, spheres and tori with
//! orthonormal frames. A result with a B-spline face keeps the one-sided bound.
//!
//! # A triangle against a surface of revolution
//!
//! In the surface's frame let `rho` be a point's distance from the axis and
//! `z` its height: the surface is a curve in the half-plane `(rho, z)`, a line
//! for a cylinder and a cone, a circle for a sphere and a torus, and the
//! distance to the surface is the distance to that curve.
//!
//! Over a triangle with corners `x_i`, `rho` is convex and `z` is affine. So
//! `rho` lies below the affine interpolant of the corners' `rho_i`, and above
//! the affine `x . e` for any unit vector `e` across the axis. Take `e`
//! towards the triangle's nearest point to the axis: then `x . e` is at least
//! that distance over the whole triangle. Every `(rho, z)` of the triangle is
//! hence in the convex hull `H` of the six points `(rho_i, z_i)` and `(x_i . e,
//! z_i)`, and:
//!
//! - the signed distance to a line is affine on the half-plane, so its extremes
//!   over `H` are at the six points;
//! - the distance to a circle about `c` is `| |q - c| - r |`; `|q - c|` is
//!   largest at one of the six points, and at least `min_i g . (q_i - c)` for any
//!   unit `g` (again the direction of `H`'s nearest point).
//!
//! For a cylinder both ends are exact, so its sagitta is read off a triangle
//! without a search. For the others the hull is off by a term quadratic in the
//! triangle's size, so halving a triangle converges quadratically.
//!
//! # A triangle against an elliptical cylinder (#514)
//!
//! Along the axis nothing changes, so this is a triangle `T` in the plane against
//! an ellipse `E(u) = (a cos u, b sin u)`, the rim of a convex set `C`.
//!
//! *Its distance.* The signed distance `d` to a convex set, negative inside, is a
//! convex function, so over `T` it is largest at a corner. For the least, let `n`
//! be any unit vector and `h(n) = |(a n_x, b n_y)|` the support of `C`: a point `q`
//! in `C` is at least as near the tangent across `n` as it is deep, `-d(q) <= h(n) -
//! n . q`, affine in `q` and so again largest at a corner. With `n` across a chord
//! that is the chord's sagitta: no search is needed for it, as for a cylinder. The
//! least over a few `n` is taken.
//!
//! *The feet.* `(q - E(u)) . E'(u)` is affine in `q` for a fixed `u`. Where it is
//! positive at all three corners for `u0` and negative for `u1`, every point of `T`
//! has a `u` between them at which it vanishes: a foot `E(u)` its offset is normal
//! at. The corners' own feet, a little apart, are tried for `u0` and `u1`, and the
//! signs decide.
//!
//! *Its foot is the nearest.* Let `R` bound how far `T` is from `E(u)` for every
//! `u` in the range. A ball of radius `rho = min(a, b)^2 / max(a, b)`, the least
//! radius of curvature, rolls round inside `C` (Blaschke), so a foot at most `rho`
//! off along the inner normal is the nearest point, and one along the outer normal
//! always is. If `R <= rho` the offset at the foot is therefore `|d|`, bounded
//! above; otherwise it is bounded by `R`.
//!
//! # The foot
//!
//! The nearest point of the surface to `x` is its foot: the parameters at
//! which the surface's normal through `x` meets it. Its `u` is the angle about
//! the axis, whose range over the triangle is that of the corners once the axis
//! misses it, and its `v` the height along the line or the angle about the
//! circle's centre, whose range is that of the six points (affine, or the
//! angles of a convex set seen from a point outside it).
//!
//! If the feet of a piece are all in the face's domain, the piece is within
//! `S`, the largest distance above, of the face. If a foot `p` is outside it,
//! let `p'` be a parameter in the domain, `O` a bound on `|D(p' - p)|` with `D`
//! the diagonal of the partials' bounds `(|X_u|, |X_v|)`, and `g(t) = X(p + t (p'
//! - p))`. The partials of these families are orthogonal, so `|g'| <= O`. Then
//! `f(t) = |x - g(t)|^2` has `f(0) <= S^2`, `f'(0) = 0` (the offset `x - g(0)` is
//! normal to the surface) and `f'' <= 2 O^2 + 2 (S + O) |g''|`, so
//!
//! `|x - X(p')|^2 <= S^2 + O^2 (1 + (S + O) kappa)`,
//!
//! `kappa` the second partials' bounds over the products of the first's. The
//! overhang enters squared: past a rim by a thousandth of a millimetre a
//! millimetre's sagitta grows by half a nanometre.
//!
//! # The nearest parameter in the domain
//!
//! The domain is known as a polygon `P` every point of which lies within `2
//! slack` of the domain ([`super::reverse`], "Why `error` holds", step 1). Take
//! a box `B` around the feet and the half-planes, on `P`'s side, of every
//! segment that meets `B`. None of those lines crosses the interior of the
//! convex `K`, `B` cut by all the half-planes, so no part of `P`'s boundary does,
//! and `K` lies wholly inside or wholly outside `P`: one even-odd test says
//! which, whatever sides were chosen. If it is inside, `p'` is the point of `K`
//! nearest to `p`, whose distance is convex and so largest at a corner of the
//! feet's range. Segments no longer than the slack are left out (their lines
//! have no direction to speak of): what they would cut off lies within another
//! `slack` of `P`.
//!
//! A piece without such a `K`, one that spans a reentrant trim or meets too many
//! segments, falls back to its distance from one exact point of the face,
//! which bounds it to first order. The search halves the piece whose bound is
//! the worst until that is within what the budget leaves, or within a tenth of
//! the largest distance sampled once a sample exceeds it. The samples only
//! decide when to stop; each value returned is an upper bound, also at the cell
//! cap.
//!
//! A piece may be tried against any subset of the faces: the least bound of
//! those tried still bounds the distance to the whole result.

use core::f64::consts::{PI, TAU};
use std::collections::BinaryHeap;

use axiolid_core::{Frame3, Point2, Point3, Scalar, Vec2, Vec3};
use axiolid_mesh::TriMesh;
use axiolid_surface::Surface;

use super::{clip_half, followed_normals, widened, ExactFace};
use crate::certify::{point_triangle_distance, Over};

/// Cell evaluations the search may spend.
const MAX_CELLS: usize = 1 << 17;
/// Segments a piece's box may meet before it is halved instead.
const MAX_NEAR: usize = 32;
/// Faces tried by their nearest exact point where no foot bound settles.
const FALLBACK_FACES: usize = 4;
/// Steps along one parameter of the grid a face's box is read from.
const BOX_GRID: usize = 16;
/// Cells of a domain's segment index along one parameter.
const GRID: usize = 32;

const NOT_FINITE: &str = "boolean: mesh to exact: the mesh has a triangle that is not finite";
const UNBOUNDED: &str =
    "boolean: mesh to exact: the mesh could not be bounded against the exact result";

/// The curve a surface's section by a half-plane through its axis is.
#[derive(Debug, Clone, Copy)]
enum Shape {
    Plane,
    /// `n . q = d` with unit `n`; `v` is `(q - foot0) . t / v_scale`.
    Line {
        n: Vec2,
        d: Scalar,
        /// `v` as an affine function of `(rho, z)`: `v = a . q + b`.
        a: Vec2,
        b: Scalar,
    },
    Circle {
        centre: Vec2,
        radius: Scalar,
    },
    /// No curve in the half-plane: the section across the axis, by its semi-axes.
    Ellipse(Ellipse),
}

/// An ellipse about the origin with its axes along the coordinates'.
#[derive(Debug, Clone, Copy)]
struct Ellipse {
    axes: Vec2,
}

impl Ellipse {
    fn new(x: Scalar, y: Scalar) -> Option<Self> {
        let axes = Vec2::new(x, y);
        (axes.is_finite() && axes.min_element() > 0.0).then_some(Self { axes })
    }

    fn at(&self, u: Scalar) -> Vec2 {
        let (s, c) = u.sin_cos();
        self.axes * Vec2::new(c, s)
    }

    fn along(&self, u: Scalar) -> Vec2 {
        let (s, c) = u.sin_cos();
        self.axes * Vec2::new(-s, c)
    }

    /// The parameter of the point nearest `q`, to rounding: by the root of
    /// `(r y0 / (s + r))^2 + (y1 / (s + 1))^2 = 1` in the first quadrant (Eberly,
    /// "Distance from a point to an ellipse"). The left side is convex and falls,
    /// and Newton's steps start where it is above, so they only go up.
    fn nearest(&self, q: Vec2) -> Scalar {
        let wide = self.axes.x >= self.axes.y;
        let turn = |p: Vec2| if wide { p } else { Vec2::new(p.y, p.x) };
        let (e, y) = (turn(self.axes), turn(q.abs()));
        let z = y / e;
        let r = (e.x / e.y) * (e.x / e.y);
        let unit = if z.y > 0.0 {
            let mut s = z.y - 1.0;
            for _ in 0..64 {
                let (p, t) = (r * z.x / (s + r), z.y / (s + 1.0));
                let over = p * p + t * t - 1.0;
                let slope = 2.0 * (p * p / (s + r) + t * t / (s + 1.0));
                let next = s + over / slope;
                if next.is_nan() || next <= s {
                    break;
                }
                s = next;
            }
            Vec2::new(r * z.x / (s + r), z.y / (s + 1.0))
        } else {
            // On the long axis: past the evolute's cusp the end, else a point off
            // it, one of two.
            let x = if r > 1.0 { r * z.x / (r - 1.0) } else { 1.0 };
            let x = x.min(1.0);
            Vec2::new(x, (1.0 - x * x).sqrt())
        };
        let unit = turn(unit);
        unit.y.copysign(q.y).atan2(unit.x.copysign(q.x))
    }

    /// How far any point of the triangle is from its foot at most, and a range of
    /// parameters that holds one foot of each (the module's "A triangle against
    /// an elliptical cylinder"). `None` where the corners' feet do not bracket
    /// one. The corners are off by `rounding` at most.
    fn feet(&self, q: &[Vec2; 3], rounding: Scalar) -> Option<(Scalar, (Scalar, Scalar))> {
        let (most, least) = (self.axes.max_element(), self.axes.min_element());
        let feet = q.map(|q| self.nearest(q));
        let near = feet.map(|u| u - ((u - feet[0]) / TAU).round() * TAU);
        let (lo, hi) = near
            .iter()
            .fold((near[0], near[0]), |(lo, hi), &u| (lo.min(u), hi.max(u)));
        // Whether every corner is on `side` of the normal at `u`.
        let clear = |u: Scalar, side: Scalar| {
            let (e, t) = (self.at(u), self.along(u));
            q.iter()
                .all(|q| side * (*q - e).dot(t) > (rounding + 8.0 * Scalar::EPSILON * most) * most)
        };
        let mut room = 1e-9 + 4.0 * (rounding + Scalar::EPSILON * most) * most / (least * least);
        let mut tries = 0;
        while !(clear(lo - room, 1.0) && clear(hi + room, -1.0)) {
            room = 8.0 * room + 0.125 * (hi - lo);
            tries += 1;
            if tries > 4 || hi - lo + 2.0 * room > PI {
                return None;
            }
        }
        let range = (lo - room, hi + room);
        // Over the range the ellipse is no farther from its middle there than half
        // the range at the largest speed on it: the middle's, and what the second
        // derivative, at most the longer axis, adds.
        let (middle, half) = (0.5 * (lo + hi), 0.5 * (range.1 - range.0));
        let speed = (self.along(middle).length() + half * most).min(most);
        let reach = q
            .iter()
            .map(|q| (*q - self.at(middle)).length())
            .fold(0.0, Scalar::max)
            + half * speed;
        if reach > least * least / most {
            return Some((reach, range));
        }
        let outside = q
            .iter()
            .zip(feet)
            .filter(|(q, _)| (**q / self.axes).length_squared() > 1.0)
            .map(|(q, u)| (*q - self.at(u)).length())
            .fold(0.0, Scalar::max);
        // How deep the corners are below the tangent across `n`.
        let below = |n: Vec2| {
            let support = (n * self.axes).length();
            q.iter().map(|q| support - n.dot(*q)).fold(0.0, Scalar::max)
        };
        // Across the ellipse at each corner's foot, which is right for the deepest
        // corner, and across each side, which is right for a chord.
        let inside = feet
            .map(|u| self.along(u))
            .into_iter()
            .chain([q[1] - q[0], q[2] - q[1], q[0] - q[2]])
            .map(|d| Vec2::new(d.y, -d.x))
            .filter_map(Vec2::try_normalize)
            .map(|n| below(if n.dot(q[0]) < 0.0 { -n } else { n }))
            .fold(reach, Scalar::min);
        Some((outside.max(inside) + 8.0 * Scalar::EPSILON * most, range))
    }
}

/// A surface with a closed-form foot: its frame, and its section there.
#[derive(Debug, Clone, Copy)]
pub(super) struct Section {
    frame: Frame3,
    shape: Shape,
}

impl Section {
    /// `None` for a surface family or a frame without a closed-form foot.
    pub(super) fn new(surface: &Surface) -> Option<Self> {
        let line = |radius: Scalar, angle: Scalar| {
            let (s, c) = angle.sin_cos();
            // The generator is `(radius + v tan, v)`: the foot's height is
            // `((rho - radius) tan + z) cos^2`.
            Shape::Line {
                n: Vec2::new(c, -s),
                d: radius * c,
                a: Vec2::new(s * c, c * c),
                b: -radius * s * c,
            }
        };
        let (frame, shape) = match surface {
            Surface::Plane(p) => (p.frame, Shape::Plane),
            Surface::Cylinder(c) => (c.frame, line(c.radius, 0.0)),
            Surface::EllipticalCylinder(c) => (
                c.frame,
                Shape::Ellipse(Ellipse::new(c.semi_axis_x, c.semi_axis_y)?),
            ),
            Surface::Cone(c) if c.semi_angle.abs() < 0.5 * PI => {
                (c.frame, line(c.radius, c.semi_angle))
            }
            Surface::Sphere(s) => (
                s.frame,
                Shape::Circle {
                    centre: Vec2::ZERO,
                    radius: s.radius,
                },
            ),
            Surface::Torus(t) => (
                t.frame,
                Shape::Circle {
                    centre: Vec2::new(t.major_radius, 0.0),
                    radius: t.minor_radius,
                },
            ),
            _ => return None,
        };
        orthonormal(&frame).then_some(Self { frame, shape })
    }

    /// `p` in the frame's coordinates.
    fn local(&self, p: Point3) -> Vec3 {
        let d = p - self.frame.origin;
        Vec3::new(
            d.dot(self.frame.x),
            d.dot(self.frame.y),
            d.dot(self.frame.z),
        )
    }

    /// How far a local coordinate of `p` may be off.
    fn rounding(&self, p: Point3) -> Scalar {
        32.0 * Scalar::EPSILON * (p.abs().max_element() + self.frame.origin.abs().max_element())
    }

    /// How `triangle` lies over the surface ([`Over`]); `None` where its feet may
    /// turn over or are not one each, and on a plane, which needs none.
    ///
    /// The feet keep the triangle's sense while its normal has a part along the
    /// surface's at each of them. The surface's normal at the feet turns from that at
    /// one corner by no more than the angle about the axis they span, and by the
    /// curvature over their distance elsewhere.
    pub(super) fn over(&self, triangle: &[Point3; 3]) -> Option<Over> {
        let x = triangle.map(|p| self.local(p));
        let rounding = triangle
            .iter()
            .map(|&p| self.rounding(p))
            .fold(0.0, Scalar::max);
        let flat = x.map(|p| Vec2::new(p.x, p.y));
        // Off the axis, where all but a sphere fold.
        let axis = separation(&flat);
        let apart = |least: Scalar, distance: Scalar| {
            let least = least - distance;
            (least > 0.0).then(|| 1.0 / least)
        };
        let longest = [(0, 1), (1, 2), (2, 0)]
            .map(|(i, j)| (x[i] - x[j]).length())
            .into_iter()
            .fold(0.0, Scalar::max);
        let (distance, bend, turn, normal) = match self.shape {
            Shape::Plane => return None,
            Shape::Ellipse(ellipse) => {
                let (distance, (from, to)) = ellipse.feet(&flat, rounding)?;
                let (most, least) = (ellipse.axes.max_element(), ellipse.axes.min_element());
                let bend = most / (least * least);
                // Round the ellipse at its steepest.
                let turn = bend * most * (to - from).abs();
                let foot = ellipse.along(from);
                (distance, bend, turn, Vec3::new(foot.y, -foot.x, 0.0))
            }
            Shape::Line { n, d, .. } => {
                let (e, least) = axis?;
                let distance = half_plane_hull(&x, axis)
                    .iter()
                    .map(|q| (n.dot(*q) - d).abs())
                    .fold(0.0, Scalar::max);
                let (from, to) = angles(&flat, e);
                let around = flat[0].normalize();
                let normal = Vec3::new(n.x * around.x, n.x * around.y, n.y);
                (
                    distance,
                    apart(least, distance)?,
                    n.x.abs() * (to - from),
                    normal,
                )
            }
            Shape::Circle { centre, radius } => {
                let about: Vec<Vec2> = half_plane_hull(&x, axis)
                    .iter()
                    .map(|q| *q - centre)
                    .collect();
                let most = about.iter().map(|q| q.length()).fold(0.0, Scalar::max);
                let ring = centre != Vec2::ZERO;
                // A sphere's nearest point need not be looked for in the half-plane.
                let least = if ring {
                    axis?;
                    separation(&about)?.1
                } else {
                    point_triangle_distance(Point3::ZERO, x)
                };
                let distance = (most - radius).max(radius - least);
                let bend = if ring {
                    (1.0 / radius).max(apart(centre.x - radius, 0.0)?)
                } else {
                    1.0 / radius
                };
                let out = flat[0].normalize_or_zero() * centre.x;
                let normal = x[0] - Vec3::new(out.x, out.y, 0.0);
                let stretched = 1.0 - bend * distance;
                (distance, bend, bend * longest / stretched, normal)
            }
        };
        let distance = distance + rounding;
        let across = (x[1] - x[0]).cross(x[2] - x[0]);
        let height = across.length() / longest;
        // Well inside the surface's bend, where a foot is one.
        if bend * distance > 0.25 || height <= 1e3 * rounding || !bend.is_finite() {
            return None;
        }
        let lean = across.normalize().dot(normal.try_normalize()?);
        (lean.abs() > turn + 8.0 * rounding / height).then_some(Over {
            distance,
            forward: lean > 0.0,
            bend,
        })
    }
}

/// Points whose convex hull in the half-plane `(rho, z)` holds those of a triangle
/// with the local corners `x`; `axis` is its [`separation`] from the axis.
fn half_plane_hull(x: &[Vec3; 3], axis: Option<(Vec2, Scalar)>) -> Vec<Vec2> {
    x.iter()
        .flat_map(|p| {
            let flat = Vec2::new(p.x, p.y);
            let below = axis.map_or(0.0, |(e, _)| e.dot(flat));
            [Vec2::new(flat.length(), p.z), Vec2::new(below, p.z)]
        })
        .collect()
}

/// An exact face with what its feet are found by.
struct Foot<'f, 'a> {
    face: &'f ExactFace<'a>,
    section: Section,
    /// Each segment's unit normal on the polygon's side.
    inward: Vec<Vec2>,
    grid: SegmentGrid,
    /// The partials' bounds over the whole domain.
    scale: Vec2,
    /// A box that holds the face.
    lo: Point3,
    hi: Point3,
}

/// A triangle's feet on one surface.
struct Feet {
    /// The largest distance of the triangle from the surface.
    distance: Scalar,
    /// How far a corner's coordinates in the surface's frame may be off.
    rounding: Scalar,
    /// Sets of parameters whose convex hulls hold every foot.
    hulls: Vec<Vec<Point2>>,
}

/// A domain's segments by the cells of a grid over its box.
struct SegmentGrid {
    lo: Point2,
    size: Vec2,
    cells: Vec<Vec<u32>>,
    /// The segments whose heights reach into each row, once each.
    rows: Vec<Vec<u32>>,
}

impl SegmentGrid {
    fn new(segments: &[[Point2; 2]], lo: Point2, hi: Point2) -> Self {
        let size = (hi - lo).max(Vec2::splat(Scalar::MIN_POSITIVE)) / GRID as Scalar;
        let mut grid = Self {
            lo,
            size,
            cells: vec![Vec::new(); GRID * GRID],
            rows: vec![Vec::new(); GRID],
        };
        for (k, &[a, b]) in segments.iter().enumerate() {
            let (i0, j0) = grid.cell(a.min(b));
            let (i1, j1) = grid.cell(a.max(b));
            for j in j0..=j1 {
                grid.rows[j].push(k as u32);
                for i in i0..=i1 {
                    grid.cells[j * GRID + i].push(k as u32);
                }
            }
        }
        grid
    }

    /// The cell holding `p`, clamped to the grid.
    fn cell(&self, p: Point2) -> (usize, usize) {
        let at = |value: Scalar| (value.max(0.0) as usize).min(GRID - 1);
        let r = (p - self.lo) / self.size;
        (at(r.x), at(r.y))
    }

    /// [`super::Domain::inside`], read from the row holding `p`: only segments
    /// that pass its height count there.
    fn inside(&self, segments: &[[Point2; 2]], p: Point2) -> bool {
        self.rows[self.cell(p).1].iter().fold(false, |inside, &k| {
            let [a, b] = segments[k as usize];
            let crossed =
                (a.y > p.y) != (b.y > p.y) && a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) > p.x;
            inside != crossed
        })
    }

    /// A segment near `p`: the nearest, with coordinates scaled by `scale`, of
    /// those in the smallest block of cells around `p` that has any.
    fn beside(&self, segments: &[[Point2; 2]], p: Point2, scale: Vec2) -> Option<Point2> {
        let (i, j) = self.cell(p);
        let mut reach = 1;
        while reach <= GRID {
            let mut best: Option<(Scalar, Vec2)> = None;
            for j in j.saturating_sub(reach)..=(j + reach).min(GRID - 1) {
                for i in i.saturating_sub(reach)..=(i + reach).min(GRID - 1) {
                    for &k in &self.cells[j * GRID + i] {
                        let [a, b] = segments[k as usize];
                        let q = nearest_on_segment(p * scale, a * scale, b * scale);
                        let d = (q - p * scale).length_squared();
                        if best.is_none_or(|(least, _)| d < least) {
                            best = Some((d, q));
                        }
                    }
                }
            }
            if let Some((_, q)) = best {
                return Some(q / scale);
            }
            reach *= 2;
        }
        None
    }

    /// The segments that meet the box `[lo, hi]`; `None` for more than
    /// [`MAX_NEAR`].
    fn near(&self, segments: &[[Point2; 2]], lo: Point2, hi: Point2) -> Option<Vec<usize>> {
        let (i0, j0) = self.cell(lo);
        let (i1, j1) = self.cell(hi);
        let mut found = Vec::new();
        for j in j0..=j1 {
            for i in i0..=i1 {
                for &k in &self.cells[j * GRID + i] {
                    let [a, b] = segments[k as usize];
                    let (slo, shi) = (a.min(b), a.max(b));
                    if slo.x > hi.x || slo.y > hi.y || shi.x < lo.x || shi.y < lo.y {
                        continue;
                    }
                    let k = k as usize;
                    if !found.contains(&k) && super::segment_box_distance(a, b, lo, hi) <= 0.0 {
                        if found.len() == MAX_NEAR {
                            return None;
                        }
                        found.push(k);
                    }
                }
            }
        }
        Some(found)
    }
}

/// Whether the axes are orthonormal to rounding.
fn orthonormal(frame: &Frame3) -> bool {
    let near = |value: Scalar, to: Scalar| (value - to).abs() <= 1e-12;
    let Frame3 { x, y, z, .. } = *frame;
    near(x.length_squared(), 1.0)
        && near(y.length_squared(), 1.0)
        && near(z.length_squared(), 1.0)
        && near(x.dot(y), 0.0)
        && near(y.dot(z), 0.0)
        && near(z.dot(x), 0.0)
}

/// The point of segment `ab` nearest to `p`.
fn nearest_on_segment(p: Vec2, a: Vec2, b: Vec2) -> Vec2 {
    let ab = b - a;
    let length = ab.length_squared();
    if length > 0.0 {
        a + ab * ((p - a).dot(ab) / length).clamp(0.0, 1.0)
    } else {
        a
    }
}

/// The nearest point to the origin of the convex hull of `points`, among the
/// segments between them: the hull's own nearest point unless it holds the
/// origin, which [`separation`] tells.
fn nearest_to_origin(points: &[Vec2]) -> Vec2 {
    let mut best = points[0];
    for (i, &a) in points.iter().enumerate() {
        for &b in &points[i + 1..] {
            let p = nearest_on_segment(Vec2::ZERO, a, b);
            if p.length_squared() < best.length_squared() {
                best = p;
            }
        }
    }
    best
}

/// A unit vector `e` and `min_i e . p_i`, at most every hull point's distance
/// from the origin; `None` when the origin is not strictly separated from the
/// hull.
fn separation(points: &[Vec2]) -> Option<(Vec2, Scalar)> {
    let nearest = nearest_to_origin(points);
    let length = nearest.length();
    if !(length.is_finite() && length > 0.0) {
        return None;
    }
    let e = nearest / length;
    let least = points
        .iter()
        .map(|p| e.dot(*p))
        .fold(Scalar::INFINITY, Scalar::min);
    (least > 0.0).then_some((e, least))
}

/// The range of the angles of `points` about the origin, `e` a direction all
/// lie within a right angle of.
fn angles(points: &[Vec2], e: Vec2) -> (Scalar, Scalar) {
    let base = e.y.atan2(e.x);
    let (lo, hi) = points
        .iter()
        .map(|p| e.perp_dot(*p).atan2(e.dot(*p)))
        .fold((Scalar::INFINITY, Scalar::NEG_INFINITY), |(lo, hi), a| {
            (lo.min(a), hi.max(a))
        });
    (base + lo, base + hi)
}

/// The intervals of a domain `[lo, hi]` of period `TAU` that name the angles
/// `[a, b]` (`None`: every angle), `None` when a part of a turn is asked for all
/// of them. Any representative is a foot; the split only keeps a range across
/// a full turn's seam within the domain on both sides.
fn wrapped(
    range: Option<(Scalar, Scalar)>,
    lo: Scalar,
    hi: Scalar,
) -> Option<Vec<(Scalar, Scalar)>> {
    let full = hi - lo >= TAU - 1e-9;
    let Some((a, b)) = range.filter(|(a, b)| b - a < TAU) else {
        return full.then(|| vec![(hi - TAU, hi)]);
    };
    if full {
        let shift = ((a - (hi - TAU)) / TAU).floor() * TAU;
        let (a, b) = (a - shift, b - shift);
        return Some(if b <= hi {
            vec![(a, b)]
        } else {
            vec![(a, hi), (hi - TAU, b - TAU)]
        });
    }
    let shift = ((0.5 * (a + b) - 0.5 * (lo + hi)) / TAU).round() * TAU;
    Some(vec![(a - shift, b - shift)])
}

/// The distance from `p` to the convex polygon `k`, zero inside, with both
/// coordinates scaled by `scale`.
fn to_convex(p: Point2, k: &[Point2], scale: Vec2) -> Scalar {
    let p = p * scale;
    let mut best = Scalar::INFINITY;
    let (mut left, mut right) = (false, false);
    for (i, &a) in k.iter().enumerate() {
        let (a, b) = (a * scale, k[(i + 1) % k.len()] * scale);
        let side = (b - a).perp_dot(p - a);
        left |= side > 0.0;
        right |= side < 0.0;
        best = best.min((p - nearest_on_segment(p, a, b)).length());
    }
    if left && right {
        best
    } else {
        0.0
    }
}

impl<'f, 'a> Foot<'f, 'a> {
    /// `None` for a surface family or a frame without a closed-form foot.
    fn new(face: &'f ExactFace<'a>) -> Option<Self> {
        let section = Section::new(face.surface)?;
        let domain = &face.domain;
        let bounds = face
            .oracle
            .bounds((domain.lo.x, domain.hi.x), (domain.lo.y, domain.hi.y))?;
        let segments = &domain.segments;
        let inward = followed_normals(segments, domain.slack);
        // The surface over the domain's box lies within the interpolation error
        // of a grid of it, so the grid's box grown by that holds the face.
        let (mut lo, mut hi) = (
            Point3::splat(Scalar::INFINITY),
            Point3::splat(Scalar::NEG_INFINITY),
        );
        let step = (domain.hi - domain.lo) / BOX_GRID as Scalar;
        for i in 0..=BOX_GRID {
            for j in 0..=BOX_GRID {
                let at = domain.lo + step * Vec2::new(i as Scalar, j as Scalar);
                let at = at.min(domain.hi);
                let q = axiolid_reference::surface::evaluate(face.surface, at.x, at.y).ok()?;
                lo = lo.min(q);
                hi = hi.max(q);
            }
        }
        let sag = 0.125
            * (bounds.duu * step.x * step.x
                + 2.0 * bounds.duv * step.x * step.y
                + bounds.dvv * step.y * step.y);
        let (lo, hi) = (lo - Point3::splat(sag), hi + Point3::splat(sag));
        Some(Self {
            face,
            section,
            inward,
            grid: SegmentGrid::new(segments, domain.lo, domain.hi),
            scale: Vec2::new(bounds.du, bounds.dv),
            lo,
            hi,
        })
    }

    /// The feet of `triangle`, `None` where they have no one range of
    /// parameters.
    fn feet(&self, triangle: &[Point3; 3]) -> Option<Feet> {
        let x = triangle.map(|p| self.section.local(p));
        let rounding = triangle
            .iter()
            .map(|&p| self.section.rounding(p))
            .fold(0.0, Scalar::max);
        if matches!(self.section.shape, Shape::Plane) {
            let distance = x.iter().map(|p| p.z.abs()).fold(0.0, Scalar::max);
            return Some(Feet {
                distance: distance + rounding,
                rounding,
                hulls: vec![x.iter().map(|p| Point2::new(p.x, p.y)).collect()],
            });
        }
        let flat = x.map(|p| Vec2::new(p.x, p.y));
        let domain = &self.face.domain;
        let (lo, hi) = (
            domain.lo + Point2::splat(domain.slack),
            domain.hi - Point2::splat(domain.slack),
        );
        if let Shape::Ellipse(ellipse) = self.section.shape {
            let (distance, range) = ellipse.feet(&flat, rounding)?;
            let (v0, v1) = x
                .iter()
                .fold((x[0].z, x[0].z), |(v0, v1), p| (v0.min(p.z), v1.max(p.z)));
            return Some(Feet {
                distance: distance + rounding,
                rounding,
                hulls: wrapped(Some(range), lo.x, hi.x)?
                    .into_iter()
                    .map(|(u0, u1)| {
                        [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
                            .map(Point2::from)
                            .to_vec()
                    })
                    .collect(),
            });
        }
        let axis = separation(&flat);
        // The half-plane hull of the triangle.
        let hull = half_plane_hull(&x, axis);
        let (distance, v) = match self.section.shape {
            Shape::Plane | Shape::Ellipse(_) => return None,
            Shape::Line { n, d, a, b } => {
                let distance = hull
                    .iter()
                    .map(|q| (n.dot(*q) - d).abs())
                    .fold(0.0, Scalar::max);
                let (v0, v1) = hull
                    .iter()
                    .map(|q| a.dot(*q) + b)
                    .fold((Scalar::INFINITY, Scalar::NEG_INFINITY), |(lo, hi), v| {
                        (lo.min(v), hi.max(v))
                    });
                (distance, vec![(v0, v1)])
            }
            Shape::Circle { centre, radius } => {
                let about: Vec<Vec2> = hull.iter().map(|q| *q - centre).collect();
                let most = about.iter().map(|q| q.length()).fold(0.0, Scalar::max);
                let seen = separation(&about);
                let least = seen.map_or(0.0, |(_, least)| least);
                let range = seen.map(|(e, _)| angles(&about, e));
                let v = if centre == Vec2::ZERO {
                    // A latitude, in no need of wrapping.
                    vec![range?]
                } else {
                    wrapped(range, lo.y, hi.y)?
                };
                ((most - radius).max(radius - least), v)
            }
        };
        let u = wrapped(axis.map(|(e, _)| angles(&flat, e)), lo.x, hi.x)?;
        let hulls = u
            .iter()
            .flat_map(|&(u0, u1)| {
                v.iter().map(move |&(v0, v1)| {
                    vec![
                        Point2::new(u0, v0),
                        Point2::new(u1, v0),
                        Point2::new(u1, v1),
                        Point2::new(u0, v1),
                    ]
                })
            })
            .collect();
        Some(Feet {
            distance: distance + rounding,
            rounding,
            hulls,
        })
    }

    /// A bound on how far a point whose foot lies in the hull of `feet`, at
    /// most `distance` from it, is from the face; `None` where no convex part
    /// of the domain is found beside them.
    fn overhang(
        &self,
        feet: &[Point2],
        (distance, rounding): (Scalar, Scalar),
        reach: Scalar,
    ) -> Option<Scalar> {
        let domain = &self.face.domain;
        let slack = 3.0 * domain.slack + domain.rounding;
        let (lo, hi) = feet.iter().fold(
            (
                Point2::splat(Scalar::INFINITY),
                Point2::splat(Scalar::NEG_INFINITY),
            ),
            |(lo, hi), p| (lo.min(*p), hi.max(*p)),
        );
        let margin = (hi - lo) * 0.25
            + Vec2::splat(reach) / self.scale.max(Vec2::splat(Scalar::MIN_POSITIVE))
            + Vec2::splat(domain.slack);
        let (lo, hi) = (
            (lo - margin).max(domain.lo.min(lo)),
            (hi + margin).min(domain.hi.max(hi)),
        );
        if !(lo.is_finite() && hi.is_finite()) {
            return None;
        }
        // The way from a foot to the domain's nearest point: within the box
        // around the feet and the polygon's part, or the slack beyond it, and
        // within the domain's own box where the feet are (a cone has no
        // bounds past its apex).
        let from = (lo - Point2::splat(slack)).max(domain.lo).min(lo);
        let to = (hi + Point2::splat(slack)).min(domain.hi).max(hi);
        let bounds = self.face.oracle.bounds((from.x, to.x), (from.y, to.y))?;
        let scale = Vec2::new(bounds.du, bounds.dv);
        if !(bounds.smooth && scale.min_element() > 0.0 && scale.is_finite()) {
            return None;
        }
        let mut inside = vec![lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)];
        for k in self.grid.near(&domain.segments, lo, hi)? {
            if self.inward[k] != Vec2::ZERO {
                inside = clip_half(&inside, domain.segments[k][0], self.inward[k], 0.0);
            }
        }
        let count = inside.len() as Scalar;
        let middle = inside.iter().fold(Point2::ZERO, |sum, p| sum + *p) / count;
        let area: Scalar = (0..inside.len())
            .map(|k| (inside[k] - middle).perp_dot(inside[(k + 1) % inside.len()] - middle))
            .sum();
        // A part thinner than the parameters' rounding has no inside to test.
        if inside.len() < 3
            || area.abs() <= 8.0 * domain.rounding * (hi - lo).length()
            || !self.grid.inside(&domain.segments, middle)
        {
            return None;
        }
        let past = feet
            .iter()
            .map(|&p| to_convex(p, &inside, scale))
            .fold(0.0, Scalar::max)
            + slack * scale.length()
            + 2.0 * rounding;
        let kappa = bounds.duu / (scale.x * scale.x)
            + 2.0 * bounds.duv / (scale.x * scale.y)
            + bounds.dvv / (scale.y * scale.y);
        let square = distance * distance + past * past * (1.0 + (distance + past) * kappa);
        let out = square.sqrt() * (1.0 + 1e-12);
        out.is_finite().then_some(out)
    }

    /// A bound on the distance of every point of `triangle` from the face.
    fn bound(&self, triangle: &[Point3; 3], reach: Scalar) -> Option<Scalar> {
        let feet = self.feet(triangle)?;
        feet.hulls.iter().try_fold(0.0, |worst: Scalar, hull| {
            Some(worst.max(self.overhang(hull, (feet.distance, feet.rounding), reach)?))
        })
    }

    /// The distance of `triangle`'s farthest corner from one point of the face,
    /// the one nearest its middle's foot.
    fn to_a_point(&self, triangle: &[Point3; 3]) -> Option<Scalar> {
        let middle = (triangle[0] + triangle[1] + triangle[2]) / 3.0;
        let domain = &self.face.domain;
        let foot = self
            .feet(&[middle; 3])
            .and_then(|feet| feet.hulls.first().map(|hull| hull[0]))
            .unwrap_or((domain.lo + domain.hi) * 0.5);
        let on = if self.grid.inside(&domain.segments, foot) {
            foot
        } else {
            let scale = self.scale.max(Vec2::splat(Scalar::MIN_POSITIVE));
            self.grid.beside(&domain.segments, foot, scale)?
        };
        let on = on.clamp(domain.lo, domain.hi);
        let point = axiolid_reference::surface::evaluate(self.face.surface, on.x, on.y).ok()?;
        let far = triangle
            .iter()
            .map(|p| p.distance(point) + self.section.rounding(*p))
            .fold(0.0, Scalar::max);
        let slack = 2.0 * domain.slack + domain.rounding;
        Some(far + slack * (self.scale.x + self.scale.y))
    }

    /// At most `p`'s distance from the face, to rounding: its distance from
    /// the surface and from the face's box. It orders the faces and says which
    /// cannot help; a face left out only loosens the bound.
    fn at_least(&self, p: Point3) -> Scalar {
        let outside = (self.lo - p).max(p - self.hi).max(Point3::ZERO).length();
        self.feet(&[p; 3])
            .map_or(outside, |feet| feet.distance.max(outside))
    }
}

/// A piece of a mesh triangle and the bound on its distance to the result.
struct Piece {
    corners: [Point3; 3],
    bound: Scalar,
    /// The face that bounds it.
    face: usize,
}

impl PartialEq for Piece {
    fn eq(&self, other: &Self) -> bool {
        self.bound.total_cmp(&other.bound).is_eq()
    }
}
impl Eq for Piece {}
impl PartialOrd for Piece {
    fn partial_cmp(&self, other: &Self) -> Option<core::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Piece {
    fn cmp(&self, other: &Self) -> core::cmp::Ordering {
        self.bound.total_cmp(&other.bound)
    }
}

/// The least bound of `corners` against `faces`, `first` tried before the
/// others, and the face that gives it. It stops at the first bound within
/// `enough`.
fn against(
    faces: &[Foot<'_, '_>],
    corners: &[Point3; 3],
    first: Option<usize>,
    enough: Scalar,
) -> Option<(Scalar, usize)> {
    let mut best = Best(None);
    if let Some(k) = first {
        if best.take(k, faces[k].bound(corners, enough), enough) {
            return best.0;
        }
    }
    let middle = (corners[0] + corners[1] + corners[2]) / 3.0;
    let mut order: Vec<(Scalar, usize)> = faces
        .iter()
        .enumerate()
        .map(|(k, face)| (face.at_least(middle), k))
        .collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    for &(least, k) in &order {
        // The middle alone is farther from this face, and from every later one,
        // than another face bounds the whole piece by.
        if best.0.is_some_and(|(bound, _)| bound < least) {
            break;
        }
        if Some(k) != first && best.take(k, faces[k].bound(corners, enough), enough) {
            return best.0;
        }
    }
    for &(least, k) in order.iter().take(FALLBACK_FACES) {
        if best.0.is_some_and(|(bound, _)| bound < least) {
            break;
        }
        if best.take(k, faces[k].to_a_point(corners), enough) {
            break;
        }
    }
    best.0
}

/// The least bound found so far and its face.
struct Best(Option<(Scalar, usize)>);

impl Best {
    /// Take face `k`'s bound if it is the least; whether the least is within
    /// `enough`.
    fn take(&mut self, k: usize, bound: Option<Scalar>, enough: Scalar) -> bool {
        if let Some(bound) = bound.filter(|b| b.is_finite()) {
            if self.0.is_none_or(|(least, _)| bound < least) {
                self.0 = Some((bound, k));
            }
        }
        self.0.is_some_and(|(least, _)| least <= enough)
    }
}

/// A certified bound on the distance from every point of `mesh` to the surface
/// of `faces`, or why there is none; `None` when a face's family has no
/// closed-form foot. The search settles once the bound is within what
/// `budget` leaves after `added`, what the caller widens it by.
pub(super) fn mesh_to_exact(
    faces: &[ExactFace<'_>],
    mesh: &TriMesh,
    budget: Scalar,
    added: Scalar,
) -> Option<Result<Scalar, &'static str>> {
    mesh_to_exact_capped(faces, mesh, budget, added, MAX_CELLS)
}

/// [`mesh_to_exact`] with a search of at most `max_cells` cell evaluations.
fn mesh_to_exact_capped(
    faces: &[ExactFace<'_>],
    mesh: &TriMesh,
    budget: Scalar,
    added: Scalar,
    max_cells: usize,
) -> Option<Result<Scalar, &'static str>> {
    let feet: Vec<Foot<'_, '_>> = faces.iter().map(Foot::new).collect::<Option<_>>()?;
    // The sum below is rounded once.
    let settle = if added < budget {
        (budget - added) * (1.0 - 1e-12)
    } else {
        budget
    };
    let mut settled: Scalar = 0.0;
    let mut open: BinaryHeap<Piece> = BinaryHeap::new();
    let mut spent = 0_usize;
    for t in mesh.indices.as_chunks::<3>().0 {
        let at = |k: usize| mesh.positions.get(t[k] as usize).copied();
        let (Some(a), Some(b), Some(c)) = (at(0), at(1), at(2)) else {
            return Some(Err(NOT_FINITE));
        };
        let corners = [a, b, c];
        if !corners.iter().all(|p| p.is_finite()) {
            return Some(Err(NOT_FINITE));
        }
        let Some((bound, face)) = against(&feet, &corners, None, settle) else {
            return Some(Err(UNBOUNDED));
        };
        spent += 1;
        if bound <= settle {
            settled = settled.max(bound);
        } else {
            open.push(Piece {
                corners,
                bound,
                face,
            });
        }
    }
    let mut sampled: Scalar = 0.0;
    while let Some(worst) = open.pop() {
        if spent >= max_cells || (sampled > settle && worst.bound <= 1.1 * sampled) {
            settled = settled.max(worst.bound);
            break;
        }
        // The longest side halved.
        let [a, b, c] = worst.corners;
        let sides = [
            (a.distance_squared(b), [a, b, c]),
            (b.distance_squared(c), [b, c, a]),
            (c.distance_squared(a), [c, a, b]),
        ];
        let [p, q, r] = sides
            .into_iter()
            .max_by(|x, y| x.0.total_cmp(&y.0))
            .map_or(worst.corners, |side| side.1);
        let m = (p + q) * 0.5;
        // A sample within the budget says nothing: it may stop there.
        if let Some((at, _)) = against(&feet, &[m; 3], Some(worst.face), settle) {
            sampled = sampled.max(at);
        }
        for corners in [[p, m, r], [m, q, r]] {
            // A part of a piece is no farther than the piece.
            let (bound, face) = against(&feet, &corners, Some(worst.face), settle)
                .filter(|(bound, _)| *bound < worst.bound)
                .unwrap_or((worst.bound, worst.face));
            spent += 1;
            if bound <= settle {
                settled = settled.max(bound);
            } else {
                open.push(Piece {
                    corners,
                    bound,
                    face,
                });
            }
        }
    }
    let margin = Scalar::EPSILON
        * mesh
            .positions
            .iter()
            .map(|p| p.abs().max_element())
            .fold(0.0, Scalar::max);
    // Halving a piece rounds its corners: a few ulps of the coordinates over
    // the whole descent, since each midpoint is rounded once.
    Some(Ok(widened(
        settled,
        if spent > mesh.indices.len() / 3 {
            64.0 * margin
        } else {
            0.0
        },
    )))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deviation::boolean::exact_faces;
    use crate::ReferenceExactCompiler;
    use axiolid_brep::ExactBRep;
    use axiolid_contracts::ExecutionOptions;
    use axiolid_core::{BooleanOperator, Frame2, Interval, Tolerance, Transform3};
    use axiolid_curve::{Circle2, Curve2, Line2};
    use axiolid_exact_compile_contract::ExactCompiler;
    use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
    use axiolid_mesh_compile_contract::MeshCompiler;
    use axiolid_model::{
        GeometryGraph, GeometryGraphBuilder, GeometryNode, Instance, NodeId, SolidOperation,
    };
    use axiolid_profile::{
        CircleProfile, Contour, ContourProfile, Profile, ProfileSegment, RectangleProfile,
    };

    fn node(g: &mut GeometryGraphBuilder, node: GeometryNode) -> NodeId {
        g.push(node).unwrap()
    }

    fn placed(g: &mut GeometryGraphBuilder, source: NodeId, transform: Transform3) -> NodeId {
        node(g, GeometryNode::Instance(Instance { source, transform }))
    }

    fn block(g: &mut GeometryGraphBuilder, (x, y): (Scalar, Scalar), depth: Scalar) -> NodeId {
        let profile = node(
            g,
            GeometryNode::Profile(Profile::Rectangle(RectangleProfile {
                x,
                y,
                thickness: None,
                outer_radius: None,
                inner_radius: None,
            })),
        );
        node(
            g,
            GeometryNode::SolidOperation(SolidOperation::Extrusion {
                profile,
                direction: Vec3::Z,
                depth,
            }),
        )
    }

    fn circle(g: &mut GeometryGraphBuilder, radius: Scalar) -> NodeId {
        node(
            g,
            GeometryNode::Profile(Profile::Circle(CircleProfile {
                radius,
                thickness: None,
            })),
        )
    }

    fn segment(curve: Curve2, domain: Interval) -> ProfileSegment {
        ProfileSegment {
            curve,
            domain,
            same_sense: true,
        }
    }

    fn straight(from: Point2, to: Point2) -> ProfileSegment {
        segment(
            Curve2::Line(Line2 {
                origin: from,
                direction: to - from,
            }),
            Interval::new(0.0, 1.0),
        )
    }

    /// A half section turned fully about `y`.
    fn turned(g: &mut GeometryGraphBuilder, outer: Contour) -> NodeId {
        let holes = Vec::new();
        let profile = Profile::Contour(ContourProfile { outer, holes });
        let profile = node(g, GeometryNode::Profile(profile));
        node(
            g,
            GeometryNode::SolidOperation(SolidOperation::Revolution {
                profile,
                axis_origin: Point3::ZERO,
                axis_direction: Vec3::Y,
                angle: TAU,
            }),
        )
    }

    /// Exact booleans whose faces hold every family with a foot: a turned
    /// wall with a round window, one with a round window cut obliquely, a box less
    /// a ball, less a cone and less a quarter of a ring, all placed off the axes.
    fn results() -> Vec<(&'static str, ExactBRep)> {
        let exact = |(name, graph, root): (_, GeometryGraph, NodeId)| {
            let exact = ReferenceExactCompiler::new()
                .compile_exact(&graph, root, &options())
                .unwrap_or_else(|e| panic!("{name}: {e}"));
            (name, exact)
        };
        graphs().into_iter().map(exact).collect()
    }

    fn options() -> ExecutionOptions {
        ExecutionOptions::new(Tolerance::new(1e-6, 1e-9).unwrap())
            .with_chord_error(1e-3)
            .unwrap()
    }

    /// The graphs of [`results`].
    fn graphs() -> Vec<(&'static str, GeometryGraph, NodeId)> {
        let place = Transform3::from_translation(Vec3::new(4.0, -7.0, 2.0))
            * Transform3::from_rotation_z(0.7)
            * Transform3::from_rotation_x(0.3);
        let names = ["cylinder", "ellipse", "sphere", "cone", "torus"];
        names
            .into_iter()
            .map(|name| {
                let mut g = GeometryGraphBuilder::new();
                let body = if name == "torus" {
                    block(&mut g, (0.4, 0.5), 6.0)
                } else {
                    block(&mut g, (2.0, 1.0), 1.5)
                };
                let tool = match name {
                    "cylinder" | "ellipse" => {
                        let profile = circle(&mut g, 0.4);
                        let direction = if name == "ellipse" {
                            Vec3::new(0.48, 0.0, 0.8).normalize()
                        } else {
                            Vec3::Z
                        };
                        let tool = node(
                            &mut g,
                            GeometryNode::SolidOperation(SolidOperation::Extrusion {
                                profile,
                                direction,
                                depth: 3.0,
                            }),
                        );
                        placed(
                            &mut g,
                            tool,
                            Transform3::from_translation(Vec3::new(0.1, 1.5, 0.7))
                                * Transform3::from_rotation_x(core::f64::consts::FRAC_PI_2),
                        )
                    }
                    "sphere" => {
                        let half = Contour::new(vec![
                            segment(
                                Curve2::Circle(Circle2 {
                                    frame: Frame2 {
                                        origin: Point2::ZERO,
                                        x: Vec2::X,
                                        y: Vec2::Y,
                                    },
                                    radius: 0.5,
                                }),
                                Interval::new(-0.5 * PI, 0.5 * PI),
                            ),
                            straight(Point2::new(0.0, 0.5), Point2::new(0.0, -0.5)),
                        ]);
                        let tool = turned(&mut g, half);
                        placed(
                            &mut g,
                            tool,
                            Transform3::from_translation(Vec3::new(0.3, 0.3, 1.3)),
                        )
                    }
                    "cone" => {
                        let corners = [(0.0, 0.0), (0.4, 0.0), (0.0, 1.2)].map(Point2::from);
                        let half = Contour::new(
                            (0..3)
                                .map(|k| straight(corners[k], corners[(k + 1) % 3]))
                                .collect(),
                        );
                        let tool = turned(&mut g, half);
                        placed(
                            &mut g,
                            tool,
                            Transform3::from_translation(Vec3::new(0.1, -0.7, 0.8)),
                        )
                    }
                    _ => {
                        let profile = circle(&mut g, 0.1);
                        node(
                            &mut g,
                            GeometryNode::SolidOperation(SolidOperation::Revolution {
                                profile,
                                axis_origin: Point3::new(-1.0, 0.0, 0.0),
                                axis_direction: Vec3::NEG_Y,
                                angle: core::f64::consts::FRAC_PI_2,
                            }),
                        )
                    }
                };
                let (body, tool) = (placed(&mut g, body, place), placed(&mut g, tool, place));
                let root = node(
                    &mut g,
                    GeometryNode::SolidOperation(SolidOperation::Boolean {
                        left: body,
                        right: tool,
                        operator: BooleanOperator::Difference,
                    }),
                );
                (name, g.finish(vec![root]).unwrap(), root)
            })
            .collect()
    }

    /// Numbers in `0..1`, the same every run.
    fn noise(mut state: u64) -> impl FnMut() -> Scalar {
        move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as Scalar / (1_u64 << 53) as Scalar
        }
    }

    /// A triangle said to lie over a surface does: its points are no further from
    /// it than said, and their feet move with them, never against, so that no
    /// triangle of feet is turned round.
    #[test]
    fn triangles_over_a_surface_keep_their_sense() {
        let mut random = noise(0x9e37_79b9_7f4a_7c15);
        for (name, exact) in results() {
            let faces = super::super::exact_faces(&exact, 1e-3, 0.0).unwrap();
            let curved: Vec<_> = faces.iter().filter(|f| !f.domain.affine).collect();
            assert!(!curved.is_empty(), "{name}");
            let (mut over, mut not, mut tight) = (0, 0, 0);
            for face in curved {
                let section = Section::new(face.surface).unwrap();
                let (lo, hi) = (face.domain.lo, face.domain.hi);
                let at = |p: Point2| {
                    axiolid_reference::surface::evaluate(face.surface, p.x, p.y).unwrap()
                };
                let normal =
                    |p: Point2| axiolid_reference::surface::normal(face.surface, p.x, p.y).unwrap();
                for _ in 0..4000 {
                    // Corners about the surface, near each other, some of them off it.
                    let size = 10f64.powf(-3.0 * random());
                    let middle = lo + (hi - lo) * Vec2::new(random(), random());
                    let mut corner = || {
                        let by = Vec2::new(random() - 0.5, random() - 0.5) * size;
                        let p = (middle + (hi - lo) * by).clamp(lo, hi);
                        at(p) + normal(p) * (random() - 0.5) * size * 0.1
                    };
                    let t = [corner(), corner(), corner()];
                    let Some(known) = section.over(&t) else {
                        not += 1;
                        continue;
                    };
                    over += 1;
                    let wound = (t[1] - t[0]).cross(t[2] - t[0]);
                    let mut most: Scalar = 0.0;
                    for _ in 0..12 {
                        let (mut u, mut v) = (random(), random());
                        if u + v > 1.0 {
                            (u, v) = (1.0 - u, 1.0 - v);
                        }
                        let x = t[0] + (t[1] - t[0]) * u + (t[2] - t[0]) * v;
                        // Its foot: the partials of these surfaces are orthogonal.
                        let mut foot = middle;
                        for _ in 0..60 {
                            let (du, dv) =
                                axiolid_reference::surface::partials(face.surface, foot.x, foot.y)
                                    .unwrap();
                            let off = x - at(foot);
                            foot += Vec2::new(
                                off.dot(du) / du.length_squared(),
                                off.dot(dv) / dv.length_squared(),
                            );
                        }
                        most = most.max(at(foot).distance(x));
                        let sense = normal(foot).dot(wound) > 0.0;
                        assert_eq!(sense, known.forward, "{name}: {t:?} at {x}");
                    }
                    assert!(most <= known.distance, "{name}: {most} {known:?}");
                    tight += usize::from(known.distance < 1.5 * most + 1e-6);
                }
            }
            assert!(over > 500 && not > 200, "{name}: {over} {not}");
            assert!(tight * 2 > over, "{name}: {tight} of {over}");
        }
    }

    /// Whatever is wrong with a mesh, no point of the exact faces is further from it
    /// than the bound: with triangles taken out or turned round, a corner moved, or
    /// torn along an edge. The mesh as made settles within the budget.
    #[test]
    fn a_bound_holds_over_a_damaged_mesh() {
        let budget = 1e-3;
        let mut random = noise(0x2545_f491_4f6c_dd1d);
        for (name, graph, root) in graphs() {
            let mesh = crate::ReferenceMeshCompiler::new(BoolmeshBoolean::new())
                .compile_mesh_reported(&graph, root, &options())
                .unwrap()
                .mesh;
            let exact = ReferenceExactCompiler::new()
                .compile_exact(&graph, root, &options())
                .unwrap();
            let faces = super::super::exact_faces(&exact, budget, 0.0).unwrap();
            let mut points: Vec<Point3> = Vec::new();
            for face in faces.iter().filter(|f| !f.domain.affine) {
                let (lo, hi) = (face.domain.lo, face.domain.hi);
                for i in 0..70 {
                    for j in 0..70 {
                        let step = Vec2::new(i.into(), j.into()) + Vec2::splat(0.5);
                        let p = lo + (hi - lo) * step / 70.0;
                        if face.domain.inside(p) {
                            points.push(
                                axiolid_reference::surface::evaluate(face.surface, p.x, p.y)
                                    .unwrap(),
                            );
                        }
                    }
                }
            }
            // A triangle over a curved face: near one of the points.
            let near = |mesh: &TriMesh, at: Point3| {
                let distance = |t: usize| {
                    let t = [0, 1, 2].map(|k| mesh.positions[mesh.indices[3 * t + k] as usize]);
                    point_triangle_distance(at, t)
                };
                (0..mesh.indices.len() / 3)
                    .min_by(|&a, &b| distance(a).total_cmp(&distance(b)))
                    .unwrap()
            };
            let mut worse = 0;
            for case in 0..25 {
                let mut hurt = mesh.clone();
                let at = points[(random() * points.len() as Scalar) as usize];
                let t = near(&hurt, at);
                match case % 5 {
                    // As made; then a hole, a small and a larger one.
                    0 => {}
                    1 => drop(hurt.indices.drain(3 * t..3 * t + 3)),
                    2 => {
                        for _ in 0..6 {
                            let t = near(&hurt, at);
                            hurt.indices.drain(3 * t..3 * t + 3);
                        }
                    }
                    // A corner pushed off the surface.
                    3 => {
                        let i = hurt.indices[3 * t] as usize;
                        let by = Vec3::new(random(), random(), random()) - Vec3::splat(0.5);
                        hurt.positions[i] += by * 0.02 * random();
                    }
                    // Turned round, and torn from its neighbours.
                    _ => {
                        hurt.indices.swap(3 * t, 3 * t + 1);
                        for k in 0..3 {
                            let p = hurt.positions[hurt.indices[3 * t + k] as usize];
                            hurt.indices[3 * t + k] = hurt.positions.len() as u32;
                            hurt.positions.push(p + Vec3::splat(0.004 * random()));
                        }
                    }
                }
                let bound = super::super::measure_faces(&faces, &hurt, budget, budget, 0.0);
                let bound = bound.unwrap_or_else(|e| panic!("{name} {case}: {e}"));
                let index = crate::certify::TriangleIndex::new(&hurt).unwrap();
                let most = points
                    .iter()
                    .map(|&p| index.nearest(p))
                    .fold(0.0, Scalar::max);
                assert!(most <= bound, "{name} {case}: {most} above {bound}");
                if case % 5 == 0 {
                    assert!(bound <= budget, "{name}: {bound}");
                }
                worse += usize::from(most > budget);
            }
            assert!(worse >= 5, "{name}: {worse}");
        }
    }

    /// The distance from `x` to a face, by brute force: the nearest of a grid
    /// of its domain and of its trims, each then refined.
    struct Brute<'f, 'a> {
        face: &'f ExactFace<'a>,
        grid: Vec<(Point2, Point3)>,
        trims: Vec<(usize, Scalar, Point3)>,
        step: Vec2,
    }

    impl<'f, 'a> Brute<'f, 'a> {
        fn new(face: &'f ExactFace<'a>) -> Self {
            const N: usize = 60;
            let d = &face.domain;
            let step = (d.hi - d.lo) / N as Scalar;
            let at = |p: Point2| {
                axiolid_reference::surface::evaluate(face.surface, p.x, p.y).expect("a point")
            };
            let mut grid = Vec::new();
            for i in 0..=N {
                for j in 0..=N {
                    let p = (d.lo + step * Vec2::new(i as Scalar, j as Scalar)).min(d.hi);
                    if d.inside(p) {
                        grid.push((p, at(p)));
                    }
                }
            }
            let mut trims = Vec::new();
            for (k, &[a, b]) in d.segments.iter().enumerate() {
                let n = (((b - a) / step).abs().max_element() * 2.0).ceil().max(1.0);
                for i in 0..=n as usize {
                    let t = i as Scalar / n;
                    trims.push((k, t, at((a + (b - a) * t).clamp(d.lo, d.hi))));
                }
            }
            Self {
                face,
                grid,
                trims,
                step,
            }
        }

        fn distance(&self, x: Point3) -> Scalar {
            let d = &self.face.domain;
            let at = |p: Point2| {
                axiolid_reference::surface::evaluate(self.face.surface, p.x, p.y)
                    .expect("a point")
                    .distance(x)
            };
            let mut near: Vec<(Scalar, Point2)> =
                self.grid.iter().map(|&(p, q)| (q.distance(x), p)).collect();
            near.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut best = Scalar::INFINITY;
            for &(mut least, mut p) in near.iter().take(4) {
                let mut step = self.step;
                while step.max_element() > 1e-9 {
                    let moved = [
                        (1, 0),
                        (-1, 0),
                        (0, 1),
                        (0, -1),
                        (1, 1),
                        (1, -1),
                        (-1, 1),
                        (-1, -1),
                    ]
                    .into_iter()
                    .map(|(i, j)| p + step * Vec2::new(i.into(), j.into()))
                    .filter(|&q| d.inside(q))
                    .map(|q| (at(q), q))
                    .min_by(|a, b| a.0.total_cmp(&b.0));
                    match moved {
                        Some((closer, q)) if closer < least => (least, p) = (closer, q),
                        _ => step *= 0.5,
                    }
                }
                best = best.min(least);
            }
            // The nearest samples of the trims, their segments searched.
            let mut near: Vec<(Scalar, usize, Scalar)> = self
                .trims
                .iter()
                .map(|&(k, t, q)| (q.distance(x), k, t))
                .collect();
            near.sort_by(|a, b| a.0.total_cmp(&b.0));
            for &(least, k, t) in near.iter().take(8) {
                let [a, b] = d.segments[k];
                let on = |t: Scalar| at((a + (b - a) * t.clamp(0.0, 1.0)).clamp(d.lo, d.hi));
                let width = (self.step.max_element() / (b - a).length().max(1e-12)).min(1.0);
                let (mut lo, mut hi) = (t - width, t + width);
                for _ in 0..80 {
                    let (m, n) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                    if on(m) < on(n) {
                        hi = n;
                    } else {
                        lo = m;
                    }
                }
                best = best.min(least).min(on(lo));
            }
            best
        }
    }

    /// A small deterministic generator (SplitMix64) in `[0, 1)`.
    struct Random(u64);
    impl Random {
        fn next(&mut self) -> Scalar {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) >> 11) as Scalar / (1_u64 << 53) as Scalar
        }
        fn vector(&mut self) -> Vec3 {
            Vec3::new(self.next(), self.next(), self.next()) * 2.0 - Vec3::ONE
        }
    }

    /// Every triangle's bound covers the brute-force distance of its points to
    /// the face, on every family, near trims, seams, poles and an apex; and a
    /// triangle shrunk to a point is bounded by its distance.
    #[test]
    fn a_bound_covers_the_brute_force_distance_and_is_tight_at_a_point() {
        let mut random = Random(348);
        let mut families = std::collections::BTreeMap::new();
        for (name, exact) in results() {
            let faces = exact_faces(&exact, 1e-4, 0.0).unwrap();
            for face in &faces {
                let family = core::mem::discriminant(face.surface);
                let count: &mut (usize, usize) = families.entry(format!("{family:?}")).or_default();
                let foot = Foot::new(face).unwrap_or_else(|| panic!("{name}: no foot"));
                let brute = Brute::new(face);
                for round in 0..60 {
                    let size = [0.3, 0.03, 0.003, 1e-7][round % 4];
                    // Half of them start at a trim.
                    let from = if round % 3 == 0 {
                        brute.trims[(random.next() * brute.trims.len() as Scalar) as usize].2
                    } else {
                        brute.grid[(random.next() * brute.grid.len() as Scalar) as usize].1
                    };
                    let lift = [0.0, 1e-3, 0.1][(random.next() * 3.0) as usize];
                    let from = from + random.vector() * lift;
                    let corners = [0, 1, 2].map(|_| from + random.vector() * size);
                    let bound = foot.bound(&corners, 1e-3);
                    let point = foot.to_a_point(&corners).expect("a point of the face");
                    let mut worst: Scalar = 0.0;
                    for (a, b) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (0.5, 0.5), (0.3, 0.3)] {
                        let x = corners[0] * (1.0 - a - b) + corners[1] * a + corners[2] * b;
                        let distance = brute.distance(x);
                        worst = worst.max(distance);
                        assert!(point >= distance - 1e-9, "{name}: {point:e} {distance:e}");
                        if let Some(bound) = bound {
                            assert!(
                                bound >= distance - 1e-9,
                                "{name} {:?}: {bound:e} below {distance:e} at {x:?}",
                                face.surface
                            );
                        }
                        assert!(foot.at_least(x) <= distance + 1e-9, "{name}");
                    }
                    count.0 += usize::from(bound.is_some());
                    // Past a trim the overhang is second order in the distance,
                    // the largest curvature here 10.
                    if size < 1e-6 {
                        let least = bound.map_or(point, |b| b.min(point));
                        assert!(
                            least <= worst * (1.0 + 10.0 * worst) + 2e-5,
                            "{name} {:?}: {least:e} against {worst:e}",
                            face.surface
                        );
                        count.1 += 1;
                    }
                }
            }
        }
        // A plane, a cylinder round or not, a cone, a sphere and a torus, each
        // bounded by its feet more often than not.
        assert_eq!(families.len(), 6, "{families:?}");
        assert!(
            families.values().all(|&(n, m)| n > 25 && m > 10),
            "{families:?}"
        );
    }

    /// The distance from `q` to an ellipse, and the parameter it is found at, by
    /// brute force.
    fn to_ellipse(ellipse: &Ellipse, q: Vec2) -> (Scalar, Scalar) {
        const N: usize = 720;
        let at = |u: Scalar| ellipse.at(u).distance(q);
        let first = (0..N)
            .map(|k| TAU * k as Scalar / N as Scalar)
            .min_by(|a, b| at(*a).total_cmp(&at(*b)))
            .expect("samples");
        let (mut lo, mut hi) = (first - TAU / N as Scalar, first + TAU / N as Scalar);
        for _ in 0..100 {
            let (m, n) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if at(m) < at(n) {
                hi = n;
            } else {
                lo = m;
            }
        }
        (at(lo), lo)
    }

    /// Against ellipses round, long and flat, triangles near and far, inside and
    /// out: the bound covers every point of them, the range has a foot of each,
    /// and small triangles near the ellipse are bounded closely.
    #[test]
    fn a_triangle_against_an_ellipse() {
        let mut random = Random(514);
        let (mut bounded, mut close) = (0, 0);
        for (x, y) in [(1.0, 1.0), (0.5, 0.4), (0.4, 0.5), (3.0, 0.3), (0.2, 2.5)] {
            let ellipse = Ellipse::new(x, y).unwrap();
            // On the axes, where the nearest point leaves the end of the long one at
            // the evolute's cusp.
            for k in 0..=40 {
                let t = Scalar::from(k) / 20.0;
                for q in [Vec2::new(t * x, 0.0), Vec2::new(0.0, t * y)] {
                    let (nearest, _) = to_ellipse(&ellipse, q);
                    let found = ellipse.at(ellipse.nearest(q)).distance(q);
                    assert!(found <= nearest + 1e-9, "{x} {y} {q}: {found} {nearest}");
                }
            }
            for round in 0..1500 {
                let size = [1.0, 0.1, 0.01, 0.0][round % 4] * x.min(y);
                let from = ellipse.at(TAU * random.next())
                    + random.vector().truncate() * [0.0, 0.01, 0.3, 2.0][round / 4 % 4];
                let q = [0, 1, 2].map(|_| from + random.vector().truncate() * size);
                for q in q {
                    let (nearest, _) = to_ellipse(&ellipse, q);
                    let found = ellipse.at(ellipse.nearest(q)).distance(q);
                    assert!(found <= nearest + 1e-9, "{x} {y} {q}: {found} {nearest}");
                }
                let Some((bound, (u0, u1))) = ellipse.feet(&q, 1e-15) else {
                    continue;
                };
                bounded += 1;
                let mut worst: Scalar = 0.0;
                for i in 0..=8 {
                    for j in 0..=8 - i {
                        let (s, t) = (Scalar::from(i) / 8.0, Scalar::from(j) / 8.0);
                        let p = q[0] * (1.0 - s - t) + q[1] * s + q[2] * t;
                        let (distance, _) = to_ellipse(&ellipse, p);
                        worst = worst.max(distance);
                        assert!(
                            bound >= distance - 1e-9,
                            "{x} {y} {q:?}: {bound} {distance}"
                        );
                        // The offset is along the normal somewhere in the range.
                        let side = |u: Scalar| (p - ellipse.at(u)).dot(ellipse.along(u));
                        assert!(side(u0) >= -1e-12 && side(u1) <= 1e-12, "{x} {y} {q:?}");
                        // And the bound covers the offset there, which the overhang
                        // past a trim is added to.
                        let (mut lo, mut hi) = (u0, u1);
                        for _ in 0..60 {
                            let middle = 0.5 * (lo + hi);
                            if side(middle) > 0.0 {
                                lo = middle;
                            } else {
                                hi = middle;
                            }
                        }
                        let offset = ellipse.at(lo).distance(p);
                        assert!(bound >= offset - 1e-9, "{x} {y} {q:?}: {bound} {offset}");
                    }
                }
                if size <= 0.01 * x.min(y) && worst < 0.1 * x.min(y) * x.min(y) / x.max(y) {
                    assert!(
                        bound <= 1.02 * worst + 1e-9,
                        "{x} {y} {q:?}: {bound} {worst}"
                    );
                    close += 1;
                }
            }
        }
        assert!(bounded > 4000 && close > 800, "{bounded} {close}");
        // A chord of it is its sagitta away, without a search.
        let ellipse = Ellipse::new(0.5, 0.4).unwrap();
        for u in [0.3, 1.4, 2.9, 5.0] {
            let (p, q) = (ellipse.at(u), ellipse.at(u + 0.1));
            let (bound, _) = ellipse.feet(&[p, q, p], 1e-15).unwrap();
            let sagitta = (0..=1000)
                .map(|k| to_ellipse(&ellipse, p.lerp(q, Scalar::from(k) / 1000.0)).0)
                .fold(0.0, Scalar::max);
            assert!(
                (sagitta..1.001 * sagitta).contains(&bound),
                "{bound:e} {sagitta:e}"
            );
        }
        assert!(Ellipse::new(0.0, 1.0).is_none() && Ellipse::new(1.0, -1.0).is_none());
    }

    /// The faces of a cylinder of radius 0.4 about `z`, between `z = 0` and an
    /// oblique cut `z = 1 + 0.75 slant y`, `slant` one or minus one.
    fn oblique_column(slant: Scalar) -> ExactBRep {
        let mut g = GeometryGraphBuilder::new();
        let profile = circle(&mut g, 0.4);
        let column = node(
            &mut g,
            GeometryNode::SolidOperation(SolidOperation::Extrusion {
                profile,
                direction: Vec3::Z,
                depth: 3.0,
            }),
        );
        let half = node(
            &mut g,
            GeometryNode::HalfSpace(axiolid_primitive::HalfSpace {
                boundary: axiolid_core::Plane3 {
                    origin: Point3::Z,
                    normal: Vec3::new(0.0, -0.6 * slant, 0.8),
                },
                agreement: true,
            }),
        );
        let root = node(
            &mut g,
            GeometryNode::SolidOperation(SolidOperation::Boolean {
                left: column,
                right: half,
                operator: BooleanOperator::Difference,
            }),
        );
        let graph = g.finish(vec![root]).unwrap();
        let options = ExecutionOptions::new(Tolerance::new(1e-6, 1e-9).unwrap())
            .with_chord_error(1e-3)
            .unwrap();
        ReferenceExactCompiler::new()
            .compile_exact(&graph, root, &options)
            .unwrap()
    }

    fn wall<'f, 'a>(faces: &'f [ExactFace<'a>]) -> &'f ExactFace<'a> {
        faces
            .iter()
            .find(|face| matches!(face.surface, Surface::Cylinder(_)))
            .expect("the column's wall")
    }

    #[test]
    fn a_triangle_round_the_axis_is_a_radius_from_the_wall() {
        let exact = oblique_column(1.0);
        let faces = exact_faces(&exact, 1e-4, 0.0).unwrap();
        let foot = Foot::new(wall(&faces)).unwrap();
        let triangle = [(0.2, 0.0), (-0.1, 0.2), (-0.1, -0.2)].map(|(x, y)| Point3::new(x, y, 0.3));
        let feet = foot.feet(&triangle).unwrap();
        assert!(
            (0.4..0.4 + 1e-9).contains(&feet.distance),
            "{}",
            feet.distance
        );
        assert!(foot.bound(&triangle, 1e-3).unwrap() >= 0.4);
    }

    /// The wall's seam lies somewhere on it and its top slants: pieces across
    /// every ruling at the top, the seam's among them, are covered on both
    /// sides of it.
    #[test]
    fn a_range_across_the_seam_is_bounded_on_both_sides() {
        for slant in [1.0, -1.0] {
            let exact = oblique_column(slant);
            let faces = exact_faces(&exact, 1e-1, 0.0).unwrap();
            let foot = Foot::new(wall(&faces)).unwrap();
            let brute = Brute::new(wall(&faces));
            // The cut is steepest at the seam.
            let mut split = 0;
            for k in 0..48 {
                let at = TAU * k as Scalar / 48.0;
                let on = |t: Scalar, z: Scalar| Point3::new(0.4 * t.cos(), 0.4 * t.sin(), z);
                let top = 1.0 + 0.3 * slant * at.sin();
                for (left, right) in [(0.1, 0.02), (0.02, 0.1)] {
                    let triangle = [
                        on(at - left, top + 0.01),
                        on(at + right, top + 0.01),
                        on(at, top - 0.01),
                    ];
                    let across = foot.feet(&triangle).unwrap().hulls.len() > 1;
                    let Some(bound) = foot.bound(&triangle, 1e-3) else {
                        continue;
                    };
                    split += usize::from(across);
                    for p in triangle {
                        let distance = brute.distance(p);
                        assert!(bound >= distance - 1e-9, "{at}: {bound:e} {distance:e}");
                    }
                }
            }
            assert!(split > 0, "no piece crossed the seam");
        }
    }

    #[test]
    fn a_mesh_that_settles_at_once_reports_its_worst_piece() {
        let exact = oblique_column(1.0);
        let faces = exact_faces(&exact, 1e-4, 0.0).unwrap();
        let on = |t: Scalar, z: Scalar| Point3::new(0.4 * t.cos(), 0.4 * t.sin(), z);
        let mesh = TriMesh::new(
            vec![on(-0.05, 0.2), on(0.05, 0.2), on(0.0, 0.3)],
            vec![0, 1, 2],
        );
        let sagitta = 0.4 * (1.0 - 0.05_f64.cos());
        let bound = mesh_to_exact(&faces, &mesh, 1e-3, 0.0).unwrap().unwrap();
        assert!(
            (sagitta..1.01 * sagitta).contains(&bound),
            "{bound:e} {sagitta:e}"
        );
    }
}
