//! Flat regions of a mesh: edge-connected triangles in one plane (#235).
//!
//! The per-triangle bound of the parent module needs one triangle to cover
//! a whole piece, so along every edge between two coplanar triangles (a fan
//! across a wall face, the diagonal of a cylinder facet) the search splits
//! down to the size of the bound it wants. A flat region removes those
//! edges.
//!
//! A region `R` is grown from a seed triangle across manifold edges (shared
//! by exactly two triangles, traversed in opposite directions) to
//! neighbours whose corners lie within a tiny distance of the seed's plane
//! `H` and whose normals agree with it. `thickness` is the largest distance
//! of any corner from `H`, so every point of `R` lies within it of `H`.
//!
//! # The bound
//!
//! Project onto `H`. Every region triangle projects with positive area
//! (its normal agrees with `H`'s), and every region edge whose two
//! triangles are both in `R` has them on opposite sides. So every point of
//! the projection `U` of `R` off the projected boundary edges `B` (edges
//! with one triangle in `R`) has a neighbourhood in `U`: inside a
//! triangle, on an interior edge (two triangles, opposite sides), or at a
//! vertex all of whose edges are interior (its triangles close a fan of
//! positive turn around it). For a convex piece `P` that misses `B`,
//! `P ∩ U` is then closed and open in `P`, so `P` lies in `U` as soon as one
//! of its points does.
//!
//! For `x` in such a piece, its projection `x'` is the projection of some
//! `y` in `R`, and `|y - x'| <= thickness`, so `d(x, R) <= d(x, H) +
//! thickness`. `d(., H)` is convex, so over the piece it is at most its
//! corners' largest. The test is conservative under rounding: a piece
//! counts as missing `B` only when it is further than a margin from every
//! boundary edge, and its centre as inside `U` only by a barycentric test
//! whose slack is far below that margin.
//!
//! # A piece that ends on the region's boundary (#468)
//!
//! A mesh of an exact face ends where the face does, so the pieces along
//! its edges meet `B` and were split down to the rounding at every vertex
//! there. Shrink the projected piece by a `rim` of a few roundings instead,
//! each side moved inwards: the shrunk piece `P'` is convex, and where it misses `B`
//! and its centre is in `U` all of it is, by the argument above. The
//! distance to a convex set is convex, so every point of `P` is within the
//! largest distance `e` of a corner of `P` from `P'`, and
//! `d(x, R) <= d(x, H) + e + thickness`. `e` is the rim over the sine of half the sharpest corner,
//! so a sliver gains little and may be split as before. `P'` need only miss `B` by
//! the rounding of the projections, while its centre must lie further from `B`
//! than the barycentric slack.

use std::collections::HashMap;

use axiolid_core::{Point2, Point3, Scalar, Vec3};

/// A flat region and its projection.
pub(super) struct Region {
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
    normal: Vec3,
    /// Every point of the region is within this of its plane.
    thickness: Scalar,
    /// Projected edges with one region triangle.
    boundary: Vec<[Point2; 2]>,
    /// A piece closer than this to a boundary edge is not trusted inside.
    margin: Scalar,
    /// The rounding of the projections and distances, at the mesh's scale.
    rounding: Scalar,
}

/// What a piece that meets a region's boundary is shrunk by, in roundings of the
/// region, the first that covers it: a side of the piece and the boundary edge it
/// runs along are one edge read twice, a few ulps of the scale apart. The narrow rim
/// (20 ulps) keeps a sharp corner's reach, up to thirty times it, within what an affine
/// search settles at; the wide one (128) covers sides further apart.
const RIMS: [Scalar; 2] = [0.3125, 2.0];
/// How far a shrunk piece must miss the boundary, in roundings of the region: 12 ulps
/// of the scale, over the rounding of the projected corners (two each) and of the
/// distance between them.
const GUARD: Scalar = 0.1875;

/// The flat regions of a set of triangles, and each triangle's place in
/// them.
pub(super) struct Flat {
    regions: Vec<Region>,
    /// Region of each triangle, `u32::MAX` for none.
    region_of: Vec<u32>,
    /// Each region triangle projected onto its region's plane.
    projected: Vec<[Point2; 3]>,
}

/// Corners further than this fraction of the mesh's extent from a seed's
/// plane do not join its region.
const COPLANAR: Scalar = 1e-9;
/// Relative slack of the barycentric inside test.
const INSIDE_SLACK: Scalar = 1e-12;

impl Flat {
    /// Grow regions over `triangles`, whose corner indices are `ids`.
    #[cfg(test)]
    pub(super) fn new(triangles: &[[Point3; 3]], ids: &[[u32; 3]]) -> Self {
        Self::with_flatness(triangles, ids, 0.0)
    }

    /// [`Self::new`], also joining corners up to `flatness` from a seed's
    /// plane (#252). The bound `d(x, R) <= d(x, H) + thickness` holds for
    /// any thickness, which is measured, so a looser join only adds what
    /// it lets in: the two triangles of a slightly twisted tube quad then
    /// cover a piece together instead of forcing the search down to the
    /// width of their diagonal.
    pub(super) fn with_flatness(
        triangles: &[[Point3; 3]],
        ids: &[[u32; 3]],
        flatness: Scalar,
    ) -> Self {
        let count = triangles.len();
        let (lo, hi) = triangles.iter().flatten().fold(
            (
                Vec3::splat(Scalar::INFINITY),
                Vec3::splat(Scalar::NEG_INFINITY),
            ),
            |(lo, hi), p| (lo.min(*p), hi.max(*p)),
        );
        let scale = (hi - lo)
            .length()
            .max(lo.abs().max_element())
            .max(hi.abs().max_element());
        let mut flat = Self {
            regions: Vec::new(),
            region_of: vec![u32::MAX; count],
            projected: vec![[Point2::ZERO; 3]; count],
        };
        if !(scale.is_finite() && scale > 0.0) {
            return flat;
        }
        let near = (COPLANAR * scale).max(if flatness.is_finite() { flatness } else { 0.0 });
        // Directed edge -> triangles using it; an undirected edge is
        // manifold when used once each way and by no one else.
        let mut directed: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
        for (t, id) in ids.iter().enumerate() {
            for k in 0..3 {
                directed
                    .entry((id[k], id[(k + 1) % 3]))
                    .or_default()
                    .push(t);
            }
        }
        let across = |t: usize, k: usize| -> Option<usize> {
            let (a, b) = (ids[t][k], ids[t][(k + 1) % 3]);
            let forward = directed.get(&(a, b))?;
            let backward = directed.get(&(b, a))?;
            (forward.len() == 1 && backward.len() == 1).then(|| backward[0])
        };
        let normals: Vec<Option<Vec3>> = triangles
            .iter()
            .map(|[a, b, c]| {
                let n = (*b - *a).cross(*c - *a);
                let len = n.length();
                (len > 1e-14 * scale * scale && len.is_finite()).then(|| n / len)
            })
            .collect();
        for seed in 0..count {
            if flat.region_of[seed] != u32::MAX {
                continue;
            }
            let Some(normal) = normals[seed] else {
                continue;
            };
            let origin = triangles[seed][0];
            let id = flat.regions.len() as u32;
            let mut members = vec![seed];
            flat.region_of[seed] = id;
            let mut next = 0;
            while next < members.len() {
                let t = members[next];
                next += 1;
                for k in 0..3 {
                    let Some(u) = across(t, k) else { continue };
                    if flat.region_of[u] != u32::MAX {
                        continue;
                    }
                    let Some(nu) = normals[u] else { continue };
                    let level = triangles[u]
                        .iter()
                        .all(|p| (*p - origin).dot(normal).abs() <= near);
                    if nu.dot(normal) > 0.5 && level {
                        flat.region_of[u] = id;
                        members.push(u);
                    }
                }
            }
            if members.len() < 2 {
                // A lone triangle gains nothing over the per-triangle bound.
                flat.region_of[seed] = u32::MAX;
                continue;
            }
            let e1 = perpendicular(normal);
            let e2 = normal.cross(e1);
            let project = |p: Point3| {
                let d = p - origin;
                Point2::new(d.dot(e1), d.dot(e2))
            };
            let mut thickness: Scalar = 0.0;
            let mut boundary = Vec::new();
            for &t in &members {
                for p in triangles[t] {
                    thickness = thickness.max((p - origin).dot(normal).abs());
                }
                flat.projected[t] = triangles[t].map(project);
                for k in 0..3 {
                    let interior = across(t, k).is_some_and(|u| flat.region_of[u] == id);
                    if !interior {
                        boundary.push([flat.projected[t][k], flat.projected[t][(k + 1) % 3]]);
                    }
                }
            }
            // Rounding of the projections and distances, at the mesh's
            // scale.
            let rounding = 64.0 * Scalar::EPSILON * scale;
            flat.regions.push(Region {
                origin,
                e1,
                e2,
                normal,
                thickness: thickness + rounding,
                boundary,
                margin: 1e3 * rounding,
                rounding,
            });
        }
        flat
    }

    /// The best region bound over the convex piece with corners `corners`
    /// (in order around it), from the regions of the `candidates`
    /// triangles, if any beats `best`.
    pub(super) fn bound(&self, corners: &[Point3], candidates: &[usize], best: Scalar) -> Scalar {
        let mut best = best;
        let mut seen: Vec<u32> = Vec::new();
        for &t in candidates {
            let r = self.region_of[t];
            if r == u32::MAX || seen.contains(&r) {
                continue;
            }
            seen.push(r);
            let region = &self.regions[r as usize];
            let off = |c: &Point3| (*c - region.origin).dot(region.normal).abs();
            // Most regions near a curved face are off it at the first corner.
            if corners.iter().any(|c| off(c) + region.thickness >= best) {
                continue;
            }
            let bound = corners.iter().map(off).fold(0.0, Scalar::max) + region.thickness;
            if corners.is_empty() {
                continue;
            }
            let quad: Vec<Point2> = corners
                .iter()
                .map(|&c| {
                    let d = c - region.origin;
                    Point2::new(d.dot(region.e1), d.dot(region.e2))
                })
                .collect();
            let centred = |piece: &[Point2]| {
                let centre = middle(piece);
                candidates
                    .iter()
                    .any(|&u| self.region_of[u] == r && in_triangle(centre, &self.projected[u]))
            };
            if !touches(&quad, &region.boundary, region.margin) {
                if centred(&quad) {
                    best = bound;
                }
                continue;
            }
            // Up to the boundary: the piece less a rim of it.
            for rim in RIMS {
                let Some((shrunk, reach)) = shrunk(&quad, rim * region.rounding) else {
                    continue;
                };
                let bound = bound + reach;
                if bound < best
                    && !touches(&shrunk, &region.boundary, GUARD * region.rounding)
                    && !touches(&[middle(&shrunk)], &region.boundary, region.margin)
                    && centred(&shrunk)
                {
                    best = bound;
                    break;
                }
            }
        }
        best
    }
}

/// The mean of a polygon's corners, inside it where it is convex.
fn middle(piece: &[Point2]) -> Point2 {
    piece.iter().fold(Point2::ZERO, |sum, &p| sum + p) / piece.len() as Scalar
}

/// The convex polygon `piece` with every side moved inwards by `rim`, and the
/// largest distance of a corner of `piece` from it; `None` where nothing is left.
fn shrunk(piece: &[Point2], rim: Scalar) -> Option<(Vec<Point2>, Scalar)> {
    let n = piece.len();
    let area: Scalar = (0..n)
        .map(|k| (piece[k] - piece[0]).perp_dot(piece[(k + 1) % n] - piece[0]))
        .sum();
    let turn = area.signum();
    let mut out = piece.to_vec();
    for k in 0..n {
        let (a, b) = (piece[k], piece[(k + 1) % n]);
        let length = a.distance(b);
        if length <= rim {
            // Within the rim of its neighbours' corner, which their sides cut.
            continue;
        }
        let level = |p: Point2| turn * (b - a).perp_dot(p - a) / length - rim;
        let mut kept = Vec::with_capacity(out.len() + 1);
        for (i, &p) in out.iter().enumerate() {
            let q = out[(i + 1) % out.len()];
            let (u, v) = (level(p), level(q));
            if u >= 0.0 {
                kept.push(p);
            }
            if (u > 0.0 && v < 0.0) || (u < 0.0 && v > 0.0) {
                kept.push(p + (q - p) * (u / (u - v)));
            }
        }
        out = kept;
    }
    if out.len() < 3 {
        return None;
    }
    let reach = piece
        .iter()
        .map(|&p| {
            if in_convex(p, &out) {
                return 0.0;
            }
            (0..out.len())
                .map(|k| point_segment(p, out[k], out[(k + 1) % out.len()]))
                .fold(Scalar::INFINITY, Scalar::min)
        })
        .fold(0.0, Scalar::max);
    reach.is_finite().then_some((out, reach))
}

/// A unit vector perpendicular to unit `n`.
fn perpendicular(n: Vec3) -> Vec3 {
    let axis = if n.x.abs() <= n.y.abs() && n.x.abs() <= n.z.abs() {
        Vec3::X
    } else if n.y.abs() <= n.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    (axis - n * n.dot(axis)).normalize()
}

fn in_triangle(p: Point2, [a, b, c]: &[Point2; 3]) -> bool {
    let area = (*b - *a).perp_dot(*c - *a);
    if area.is_nan() || area <= 0.0 {
        return false;
    }
    let slack = -INSIDE_SLACK * area;
    (*b - *a).perp_dot(p - *a) >= slack
        && (*c - *b).perp_dot(p - *b) >= slack
        && (*a - *c).perp_dot(p - *c) >= slack
}

/// Whether any boundary edge comes within `margin` of the convex polygon
/// `quad`.
fn touches(quad: &[Point2], boundary: &[[Point2; 2]], margin: Scalar) -> bool {
    let lo = quad
        .iter()
        .fold(Point2::splat(Scalar::INFINITY), |m, &p| m.min(p))
        - Point2::splat(margin);
    let hi = quad
        .iter()
        .fold(Point2::splat(Scalar::NEG_INFINITY), |m, &p| m.max(p))
        + Point2::splat(margin);
    boundary.iter().any(|&[a, b]| {
        let (slo, shi) = (a.min(b), a.max(b));
        if shi.x < lo.x || shi.y < lo.y || slo.x > hi.x || slo.y > hi.y {
            return false;
        }
        segment_quad_distance(a, b, quad) <= margin
    })
}

/// Distance between segment `ab` and the convex polygon `quad`: zero when
/// they meet, else the least distance between a vertex of one and the
/// other's boundary.
fn segment_quad_distance(a: Point2, b: Point2, quad: &[Point2]) -> Scalar {
    if in_convex(a, quad) || in_convex(b, quad) {
        return 0.0;
    }
    let n = quad.len();
    let mut best = Scalar::INFINITY;
    for k in 0..n {
        let (p, q) = (quad[k], quad[(k + 1) % n]);
        if segments_meet(a, b, p, q) {
            return 0.0;
        }
        best = best
            .min(point_segment(a, p, q))
            .min(point_segment(b, p, q))
            .min(point_segment(p, a, b));
    }
    best
}

/// Inside a convex polygon (either winding), boundary included; a polygon
/// with no area contains nothing (its edges are tested separately).
fn in_convex(p: Point2, quad: &[Point2]) -> bool {
    let n = quad.len();
    let mut positive = false;
    let mut negative = false;
    for k in 0..n {
        let s = (quad[(k + 1) % n] - quad[k]).perp_dot(p - quad[k]);
        positive |= s > 0.0;
        negative |= s < 0.0;
    }
    !(positive && negative) && (positive || negative)
}

fn point_segment(p: Point2, a: Point2, b: Point2) -> Scalar {
    let ab = b - a;
    let len = ab.length_squared();
    let t = if len > 0.0 {
        ((p - a).dot(ab) / len).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - (a + ab * t)).length()
}

/// Whether closed segments `pq` and `rs` properly cross (touches are left
/// to the distance test).
fn segments_meet(p: Point2, q: Point2, r: Point2, s: Point2) -> bool {
    let orient = |a: Point2, b: Point2, c: Point2| (b - a).perp_dot(c - a);
    let (d1, d2) = (orient(r, s, p), orient(r, s, q));
    let (d3, d4) = (orient(p, q, r), orient(p, q, s));
    ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0))
        && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: Scalar, y: Scalar) -> Point3 {
        Point3::new(x, y, 0.0)
    }

    /// Unit squares at the given lower-left corners, two triangles each,
    /// on a shared vertex lattice so neighbouring squares share edges.
    fn squares(at: &[(i32, i32)]) -> (Vec<[Point3; 3]>, Vec<[u32; 3]>) {
        let id = |x: i32, y: i32| (x + 10) as u32 * 100 + (y + 10) as u32;
        let mut triangles = Vec::new();
        let mut ids = Vec::new();
        for &(x, y) in at {
            let (fx, fy) = (Scalar::from(x), Scalar::from(y));
            triangles.push([p(fx, fy), p(fx + 1.0, fy), p(fx + 1.0, fy + 1.0)]);
            ids.push([id(x, y), id(x + 1, y), id(x + 1, y + 1)]);
            triangles.push([p(fx, fy), p(fx + 1.0, fy + 1.0), p(fx, fy + 1.0)]);
            ids.push([id(x, y), id(x + 1, y + 1), id(x, y + 1)]);
        }
        (triangles, ids)
    }

    fn piece(lo: (Scalar, Scalar), hi: (Scalar, Scalar), z: Scalar) -> [Point3; 4] {
        [
            Point3::new(lo.0, lo.1, z),
            Point3::new(hi.0, lo.1, z),
            Point3::new(hi.0, hi.1, z),
            Point3::new(lo.0, hi.1, z),
        ]
    }

    #[test]
    fn a_piece_across_a_diagonal_is_covered_by_its_square() {
        let (triangles, ids) = squares(&[(0, 0)]);
        let flat = Flat::new(&triangles, &ids);
        let bound = flat.bound(
            &piece((0.3, 0.3), (0.7, 0.7), 0.01),
            &[0, 1],
            Scalar::INFINITY,
        );
        assert!((bound - 0.01).abs() <= 1e-12, "{bound}");
    }

    /// An L of three squares: a piece over its notch is partly off the
    /// region, so the region must not cover it, while a piece across the
    /// inner corner's interior edges is covered.
    #[test]
    fn a_piece_over_a_notch_is_not_covered() {
        let (triangles, ids) = squares(&[(0, 0), (1, 0), (0, 1)]);
        let flat = Flat::new(&triangles, &ids);
        let all: Vec<usize> = (0..triangles.len()).collect();
        let over = flat.bound(&piece((0.8, 0.8), (1.2, 1.2), 0.0), &all, Scalar::INFINITY);
        assert_eq!(over, Scalar::INFINITY);
        let across = flat.bound(&piece((0.8, 0.2), (1.2, 0.9), 0.0), &all, Scalar::INFINITY);
        assert!(across <= 1e-12, "{across}");
    }

    /// A piece that is the region, or ends where it does, is covered to a few
    /// roundings, off the plane or on it; one that reaches a nanometre past an outer
    /// edge or into a notch is not (#468).
    #[test]
    fn a_piece_that_ends_on_the_boundary_is_covered() {
        let (triangles, ids) = squares(&[(0, 0), (1, 0), (0, 1)]);
        let flat = Flat::new(&triangles, &ids);
        let all: Vec<usize> = (0..triangles.len()).collect();
        let bound = |lo, hi, z| flat.bound(&piece(lo, hi, z), &all, Scalar::INFINITY);
        for (lo, hi) in [
            ((0.0, 0.0), (2.0, 1.0)),
            ((0.0, 0.0), (1.0, 2.0)),
            ((0.3, 0.0), (2.0, 0.4)),
            ((-1e-15, 0.0), (2.0 + 1e-15, 1.0)),
        ] {
            let level = bound(lo, hi, 0.0);
            assert!(level <= 1e-13, "{lo:?} {hi:?}: {level}");
            // The region's own rounding and the reach of a right corner.
            let rounding = 64.0 * Scalar::EPSILON * 8.0_f64.sqrt();
            let least = rounding * (1.0 + RIMS[0] * core::f64::consts::SQRT_2);
            assert!(level >= least * (1.0 - 1e-6), "{level} under {least}");
            assert!((bound(lo, hi, 0.25) - 0.25).abs() <= 1e-13);
        }
        for (lo, hi) in [
            ((0.0, 0.0), (2.0 + 1e-9, 1.0)),
            ((0.0, 0.0), (2.0, 1.0 + 1e-9)),
            ((-1e-9, 0.2), (0.5, 0.8)),
            ((1.0 - 1e-9, 1.0 - 1e-9), (1.5, 1.5)),
            // Beside the region, along its edge.
            ((2.0, 0.0), (3.0, 1.0)),
            ((1.0, 1.0), (2.0, 2.0)),
        ] {
            assert_eq!(bound(lo, hi, 0.0), Scalar::INFINITY, "{lo:?} {hi:?}");
        }
    }

    /// A slit into the region under a piece, however narrow, is not covered: its
    /// sides are boundary, and cross the piece less its rim. Without the slit it is.
    #[test]
    fn a_piece_over_a_slit_is_not_covered() {
        // Two rows of two squares; the lower right one has its own copy of the
        // corner it shares with its left neighbour, `open` to the right of it.
        let bound = |open: Scalar| {
            let (mut triangles, mut ids) = squares(&[(0, 0), (1, 0), (0, 1), (1, 1)]);
            if open > 0.0 {
                for t in [2, 3] {
                    for k in 0..3 {
                        if triangles[t][k] == p(1.0, 0.0) {
                            triangles[t][k].x += open;
                            ids[t][k] += 10_000;
                        }
                    }
                }
            }
            let flat = Flat::new(&triangles, &ids);
            let over = piece((0.0, 0.0), (2.0, 2.0), 0.0);
            flat.bound(&over, &[0, 1, 2, 3, 4, 5, 6, 7], Scalar::INFINITY)
        };
        assert!(bound(0.0) <= 1e-13);
        for open in [1e-12, 1e-6, 0.1] {
            assert_eq!(bound(open), Scalar::INFINITY, "{open}");
        }
    }

    /// The shrunk piece lies inside by the rim, and every point of the piece is
    /// within the reach of it: convex pieces of any shape, slivers included, against
    /// points across them. A right corner's reach is `rim * sqrt 2`.
    #[test]
    fn a_shrunk_piece_is_within_its_reach_of_the_piece() {
        let square = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(Point2::from);
        let (_, reach) = shrunk(&square, 0.01).unwrap();
        assert!((reach - 0.01 * core::f64::consts::SQRT_2).abs() < 1e-15);
        assert!(shrunk(&square, 0.51).is_none());
        let mut clockwise = square;
        clockwise.reverse();
        let (inner, turned) = shrunk(&clockwise, 0.01).unwrap();
        assert!((turned - reach).abs() < 1e-15 && inner.len() == 4);
        let mut seed = 0x9e37_79b9_u64;
        let mut random = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as Scalar / (1_u64 << 53) as Scalar
        };
        for case in 0..2000 {
            // Corners in order on an ellipse, wound either way.
            let n = 3 + case % 5;
            let mut angles: Vec<Scalar> =
                (0..n).map(|_| random() * core::f64::consts::TAU).collect();
            angles.sort_by(Scalar::total_cmp);
            if case % 2 == 0 {
                angles.reverse();
            }
            let flatness = [1.0, 0.1, 0.01][case % 3];
            let polygon: Vec<Point2> = angles
                .iter()
                .map(|a| Point2::new(a.cos(), flatness * a.sin()))
                .collect();
            let rim = 1e-4;
            let Some((inner, reach)) = shrunk(&polygon, rim) else {
                continue;
            };
            let away = |p: Point2, ring: &[Point2]| {
                (0..ring.len())
                    .map(|k| point_segment(p, ring[k], ring[(k + 1) % ring.len()]))
                    .fold(Scalar::INFINITY, Scalar::min)
            };
            for _ in 0..50 {
                let weights: Vec<Scalar> = (0..n).map(|_| random().powi(4)).collect();
                let sum: Scalar = weights.iter().sum();
                let p = polygon
                    .iter()
                    .zip(&weights)
                    .fold(Point2::ZERO, |s, (&q, &w)| s + q * (w / sum));
                if !in_convex(p, &inner) {
                    assert!(away(p, &inner) <= reach * (1.0 + 1e-9) + 1e-15);
                }
            }
            // Its corners are the rim inside of every side longer than it.
            for &p in &inner {
                for k in 0..n {
                    let (a, b) = (polygon[k], polygon[(k + 1) % n]);
                    if a.distance(b) > rim {
                        let level = (b - a).perp_dot(p - a).abs() / a.distance(b);
                        assert!(level >= rim - 1e-12, "{level}");
                    }
                }
            }
        }
    }

    /// A neighbour whose winding disagrees across a shared edge is no
    /// manifold neighbour: it does not join the region.
    #[test]
    fn a_neighbour_wound_against_its_edge_does_not_join() {
        let (mut triangles, mut ids) = squares(&[(0, 0)]);
        triangles[1].swap(1, 2);
        ids[1].swap(1, 2);
        let flat = Flat::new(&triangles, &ids);
        let bound = flat.bound(
            &piece((0.3, 0.3), (0.7, 0.7), 0.0),
            &[0, 1],
            Scalar::INFINITY,
        );
        assert_eq!(bound, Scalar::INFINITY);
    }

    /// A neighbour that folds back over the shared edge (consistent
    /// indices, opposite normal) lies on the same side of it: the union has
    /// that edge as boundary, so the two must not form a region that covers
    /// a piece across it.
    #[test]
    fn a_folded_neighbour_does_not_join() {
        let triangles = vec![
            [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0)],
            [p(0.0, 0.0), p(1.0, 1.0), p(0.9, 0.2)],
        ];
        let ids = vec![[0, 1, 2], [0, 2, 3]];
        let flat = Flat::new(&triangles, &ids);
        let bound = flat.bound(
            &piece((0.4, 0.35), (0.6, 0.55), 0.0),
            &[0, 1],
            Scalar::INFINITY,
        );
        assert_eq!(bound, Scalar::INFINITY);
    }
}
