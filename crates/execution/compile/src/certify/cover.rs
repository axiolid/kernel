//! Cells of the exact surface that lie under the feet of mesh triangles (#563).
//!
//! The parent module bounds a cell by one triangle or one flat region, so where a
//! surface bends both ways it splits down along every edge between two facets.
//! Here a cell is bounded by all the triangles about it at once, and by nothing
//! but their own distance from the surface.
//!
//! # The bound
//!
//! Let `S` be the surface a patch is part of and `f` the foot of a point on it, its
//! nearest point. A triangle *lies over* `S` ([`Over`]) when each of its points has
//! one foot, within `distance`, and its normal never turns across the surface's
//! there. Then `f` maps it into `S` one to one near every point, and all triangles
//! wound the same way keep `S`'s sense. So, as for a flat region
//! ([`super::flat`]), the feet of a set `G` of such triangles have a neighbourhood
//! in `f(G)` everywhere but at the feet of edges that only one triangle of `G` has:
//! call those creases. A connected part of `S` without the foot of a crease is
//! therefore covered by `f(G)` whole, or not at all.
//!
//! Take the part `W` of `S` within `radius` of the cell's centre `q`. It is
//! connected while `radius` is at most half the least radius of curvature, and it
//! holds the cell. `G` grows from one triangle across every edge that comes within
//! `radius + enough` of `q`, `enough` being the most any triangle taken may be off
//! `S`; edges further away have their feet outside `W`. If no crease is left,
//! `W` is covered as soon as one foot of `G` is in it, and each point `p` of the
//! cell is the foot of a point of the mesh no further than the triangles'
//! `distance`: that is the bound. The cell's size does not enter it.
//!
//! # Where the triangles end
//!
//! A face is trimmed, and the triangles over it end near there. Let a crease run
//! along the line `e`, and let `out` be the direction square to `e` in the cell's
//! tangent plane, away from the crease's triangle. Its foot is within `enough` of it. So of the cell
//!
//! - what lies further than a strip before `e` is covered as above, if one point of
//!   it is: it is connected (`W` over a half-plane, and `W` is a graph over
//!   a convex part of the tangent plane), and
//! - what lies beyond, strip included, is bounded as the parent module bounds a
//!   piece, over the tangent plane with the stray of the surface added.
//!
//! Where creases follow one another each is given the slab of the cell between
//! planes through its ends that halve the corners. The slabs of a chain cover the
//! cell: a point is in the first slab whose far end it does not pass. A crease that
//! comes into the covered part of another's slab leaves the cell to be split.
//!
//! # Margins
//!
//! With `strip` a little over `enough`, and `stray` how far the surface leaves the
//! tangent parallelogram over the cell:
//!
//! - the covered part of a slab, `R`, is taken as what lies deeper than `2 strip`
//!   before the crease, between its planes moved out by `2 strip + 2 stray`: the
//!   crease's own foot is not deeper than `strip`;
//! - a point of the cell belongs to `R` when its tangent point is deeper than
//!   `3 strip + stray`;
//! - the triangle over such a tangent point `x`, met along the cell's normal within
//!   `enough + stray`, has its foot in `R`: `out` is square to the normal, so the
//!   foot is deeper than `2 strip + stray`, and it moves along the crease by no more
//!   than `2 enough + stray`. It is within `reach + 2 stray + 2 enough` of `q`,
//!   which `radius` allows for;
//! - another crease has no foot in `R` when no point of it is deeper than `strip`
//!   between the planes moved out by `3 strip + 2 stray`.

use std::cell::RefCell;
use std::collections::HashMap;

use axiolid_core::{Point3, Scalar, Vec3};

use super::{piece_bound, segment_distance, TriangleIndex};

/// How a triangle lies over a surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Over {
    /// The furthest any of its points is from the surface.
    pub distance: Scalar,
    /// Whether it is wound as the surface's normal says.
    pub forward: bool,
    /// The inverse of the least distance at which the surface about it bends
    /// back on itself: its largest curvature there, or more.
    pub bend: Scalar,
}

/// Triangles one cell may gather before it is split instead.
const MOST: usize = 512;

/// The mesh's triangles across their sides, and what is known of them over each
/// patch.
pub(super) struct Cover {
    /// Across the side from corner `k` to the next, for a side two triangles
    /// share and run opposite ways.
    across: Vec<[Option<usize>; 3]>,
    known: RefCell<HashMap<(usize, usize), Option<Over>>>,
    /// The most a triangle may be off the surface, and the bound worth having.
    enough: Scalar,
    rounding: Scalar,
}

/// A cell as [`Cover::bound`] reads it.
pub(super) struct Around<'a> {
    pub patch: usize,
    /// The surface's point at its middle, and its normal there.
    pub centre: Point3,
    pub normal: Vec3,
    /// How far its tangent parallelogram reaches from the centre.
    pub reach: Scalar,
    /// How far the surface leaves that over the cell.
    pub stray: Scalar,
    /// Convex pieces of the parallelogram that hold its part of the face.
    pub pieces: &'a [Vec<Point3>],
    /// Triangles about it, for what lies beyond a crease.
    pub candidates: &'a [usize],
}

/// An edge where the triangles over a cell end: its ends and the triangle's
/// third corner.
type Crease = [Point3; 3];

impl Cover {
    /// Over triangles with the corner indices `ids`; `enough` as the field says.
    pub(super) fn new(ids: &[[u32; 3]], enough: Scalar, rounding: Scalar) -> Self {
        let mut directed: HashMap<(u32, u32), (usize, bool)> = HashMap::new();
        for (t, id) in ids.iter().enumerate() {
            for k in 0..3 {
                directed
                    .entry((id[k], id[(k + 1) % 3]))
                    .and_modify(|(_, alone)| *alone = false)
                    .or_insert((t, true));
            }
        }
        let alone = |from: u32, to: u32| {
            let &(t, alone) = directed.get(&(from, to))?;
            alone.then_some(t)
        };
        let across = |id: &[u32; 3], k: usize| {
            let (a, b) = (id[k], id[(k + 1) % 3]);
            alone(a, b).and(alone(b, a))
        };
        Self {
            across: ids
                .iter()
                .map(|id| [0, 1, 2].map(|k| across(id, k)))
                .collect(),
            known: RefCell::default(),
            enough,
            rounding,
        }
    }

    /// A bound of at most `enough` on the distance from the mesh of the cell's
    /// part of the face, where the triangles over it show one. `ask` says how a
    /// triangle lies over the cell's patch.
    pub(super) fn bound(
        &self,
        index: &TriangleIndex,
        cell: &Around<'_>,
        ask: impl Fn(&[Point3; 3]) -> Option<Over>,
    ) -> Option<Scalar> {
        if self.enough.is_nan() || self.enough <= 0.0 || cell.normal == Vec3::ZERO {
            return None;
        }
        let over = |t: usize| {
            let mut known = self.known.borrow_mut();
            *known.entry((cell.patch, t)).or_insert_with(|| {
                ask(&index.triangles[t]).filter(|over| over.distance <= self.enough)
            })
        };
        let strip = self.enough + self.rounding;
        let (seed, off, first) = cell
            .candidates
            .iter()
            .filter_map(|&t| Some((t, index.distance(cell.centre, t), over(t)?)))
            .min_by(|a, b| a.1.total_cmp(&b.1))?;
        let radius =
            (cell.reach + 2.0 * cell.stray + 2.0 * strip).max(off + first.distance) + self.rounding;
        let range = radius + strip;
        let mut found = vec![seed];
        let mut creases: Vec<Crease> = Vec::new();
        let (mut worst, mut bend) = (first.distance, first.bend);
        let mut next = 0;
        while let Some(&t) = found.get(next) {
            next += 1;
            let corners = index.triangles[t];
            for k in 0..3 {
                let (a, b) = (corners[k], corners[(k + 1) % 3]);
                if segment_distance(cell.centre, a, b) > range {
                    continue;
                }
                let beside = self.across[t][k].and_then(|u| Some((u, over(u)?)));
                match beside.filter(|(_, o)| o.forward == first.forward) {
                    None => creases.push([a, b, corners[(k + 2) % 3]]),
                    Some((u, o)) => {
                        if !found.contains(&u) {
                            worst = worst.max(o.distance);
                            bend = bend.max(o.bend);
                            found.push(u);
                        }
                    }
                }
            }
            if found.len() > MOST || radius * bend > 0.5 {
                return None;
            }
        }
        for at in 0..creases.len() {
            worst = worst.max(self.along(index, cell, &found, &creases, at, strip)?);
            if worst > self.enough {
                return None;
            }
        }
        (worst <= self.enough).then_some(worst)
    }

    /// A bound over the slab of the crease `at`, for what lies beyond it; what lies
    /// before it is shown to be covered. `None` where it is not.
    fn along(
        &self,
        index: &TriangleIndex,
        cell: &Around<'_>,
        found: &[usize],
        creases: &[Crease],
        at: usize,
        strip: Scalar,
    ) -> Option<Scalar> {
        let [a, b, c] = creases[at];
        let run = (b - a).try_normalize()?;
        let out = cell.normal.cross(run).try_normalize()?;
        let out = if out.dot(c - a) > 0.0 { -out } else { out };
        // Per end that another crease goes on from, the plane between the two,
        // facing this one.
        let mut ends: Vec<(Point3, Vec3)> = Vec::with_capacity(2);
        for (end, way) in [(a, run), (b, -run)] {
            let far = |&[u, v, _]: &Crease| {
                if u == end {
                    Some(v)
                } else {
                    (v == end).then_some(u)
                }
            };
            let mut others = creases
                .iter()
                .enumerate()
                .filter(|&(k, _)| k != at)
                .filter_map(|(_, other)| far(other));
            if let Some(far) = others.next() {
                let between = way - (far - end).try_normalize()?;
                // Three creases at a corner, or a corner too sharp to halve.
                if others.next().is_some() || between.dot(way) <= 1.0 {
                    return None;
                }
                ends.push((end, between.normalize()));
            }
        }
        let moved = 3.0 * strip + 2.0 * cell.stray;
        for (k, &[u, v, _]) in creases.iter().enumerate() {
            let slab = ends.iter().fold(vec![u, v], |left, &(end, way)| {
                clip(&left, end, way, -moved)
            });
            if k != at && !clip(&slab, a, -out, strip).is_empty() {
                return None;
            }
        }
        let deep = 3.0 * strip + cell.stray;
        let mut worst: Scalar = 0.0;
        for piece in cell.pieces {
            let slab = ends.iter().fold(piece.clone(), |left, &(end, way)| {
                clip(&left, end, way, 0.0)
            });
            let before = clip(&slab, a, -out, deep);
            if !before.is_empty() {
                let sum = before.iter().fold(Point3::ZERO, |sum, p| sum + *p);
                let x = sum / before.len() as Scalar;
                let over = |&t: &usize| self.is_over(index.triangles[t], cell, x);
                if !found.iter().any(over) {
                    return None;
                }
            }
            let beyond = clip(&slab, a, out, -deep);
            if !beyond.is_empty() {
                worst = worst.max(piece_bound(&beyond, cell.candidates, index) + cell.stray);
            }
        }
        Some(worst)
    }

    /// Whether the line through `x` along the cell's normal meets a triangle
    /// inside, within `enough + stray` of `x`.
    fn is_over(&self, [a, b, c]: [Point3; 3], cell: &Around<'_>, x: Point3) -> bool {
        let side = |u: Point3, v: Point3| cell.normal.dot((v - u).cross(x - u));
        let sides = [side(a, b), side(b, c), side(c, a)];
        let normal = (b - a).cross(c - a);
        let height = normal.dot(a - x) / normal.dot(cell.normal);
        (sides.iter().all(|s| *s > 0.0) || sides.iter().all(|s| *s < 0.0))
            && height.abs() <= self.enough + cell.stray
    }
}

/// The part of a convex polygon, or a segment as one of two corners, where
/// `(p - at) . way >= level`.
fn clip(polygon: &[Point3], at: Point3, way: Vec3, level: Scalar) -> Vec<Point3> {
    let over = |p: Point3| (p - at).dot(way) - level;
    let mut kept = Vec::with_capacity(polygon.len() + 1);
    for (k, &p) in polygon.iter().enumerate() {
        let q = polygon[(k + 1) % polygon.len()];
        let (dp, dq) = (over(p), over(q));
        if dp >= 0.0 {
            kept.push(p);
        }
        if (dp < 0.0) != (dq < 0.0) {
            kept.push(p + (q - p) * (dp / (dp - dq)));
        }
    }
    kept
}

#[cfg(test)]
mod tests {
    use axiolid_mesh::TriMesh;

    use super::*;

    const ENOUGH: Scalar = 0.01;

    fn p(x: Scalar, y: Scalar, z: Scalar) -> Point3 {
        Point3::new(x, y, z)
    }

    /// The bound over the square of half side `half` about `(x, 0)` in the plane
    /// `z = 0`, taken for the surface, and the furthest any of its points is from
    /// the mesh.
    fn over_plane(mesh: &TriMesh, x: Scalar, half: Scalar) -> (Option<Scalar>, Scalar) {
        let index = TriangleIndex::with_flatness(mesh, 0.0, ENOUGH).unwrap();
        let at = |i: Scalar, j: Scalar| p(x + half * i, half * j, 0.0);
        let square = vec![at(-1.0, -1.0), at(1.0, -1.0), at(1.0, 1.0), at(-1.0, 1.0)];
        let candidates: Vec<usize> = (0..index.triangles.len()).collect();
        let cell = Around {
            patch: 0,
            centre: at(0.0, 0.0),
            normal: Vec3::Z,
            reach: 2.0 * half,
            stray: 0.0,
            pieces: &[square],
            candidates: &candidates,
        };
        let bound = index.cover.bound(&index, &cell, |t| {
            Some(Over {
                distance: t.iter().map(|q| q.z.abs()).fold(0.0, Scalar::max),
                forward: (t[1] - t[0]).cross(t[2] - t[0]).z > 0.0,
                bend: 1e-6,
            })
        });
        let mut most: Scalar = 0.0;
        for i in -20..=20 {
            for j in -20..=20 {
                let q = at(Scalar::from(i) / 20.0, Scalar::from(j) / 20.0);
                most = most.max(index.nearest(q));
            }
        }
        (bound, most)
    }

    /// Two triangles over `x0..x1`, `y` from -9 to 9, at a height per side.
    fn sheet([x0, x1]: [Scalar; 2], [z0, z1]: [Scalar; 2]) -> TriMesh {
        let corners = vec![
            p(x0, -9.0, z0),
            p(x1, -9.0, z1),
            p(x1, 9.0, z1),
            p(x0, 9.0, z0),
        ];
        TriMesh::new(corners, vec![0, 1, 2, 0, 2, 3])
    }

    #[test]
    fn a_cell_under_triangles_is_bounded_by_the_furthest_of_them() {
        let (bound, most) = over_plane(&sheet([-9.0, 9.0], [0.004, 0.004]), 0.0, 0.5);
        assert_eq!((bound, most), (Some(0.004), 0.004));
        // Beside the triangle nearest the centre is one further off.
        let mut mesh = sheet([-9.0, 0.1], [0.0, 0.0]);
        mesh.positions
            .extend([p(9.0, -9.0, 0.009), p(9.0, 9.0, 0.009)]);
        mesh.indices.extend([1, 4, 5, 1, 5, 2]);
        let (bound, most) = over_plane(&mesh, 0.0, 0.5);
        assert!(
            most > 0.0 && bound.is_some_and(|b| b >= most),
            "{bound:?} {most}"
        );
        assert_eq!(bound, Some(0.009));
        // Further than what is worth having is no bound.
        let far = sheet([-9.0, 9.0], [0.011, 0.011]);
        assert_eq!(over_plane(&far, 0.0, 0.5).0, None);
    }

    #[test]
    fn a_cell_past_the_rim_is_bounded_by_what_lies_past_it() {
        for past in [0.001, 0.008, 0.2, 0.9] {
            let (bound, most) = over_plane(&sheet([-9.0, 0.5 - past], [0.0; 2]), 0.0, 0.5);
            assert!((most - past).abs() < 1e-12);
            match bound {
                Some(bound) => assert!(bound >= most && past < ENOUGH, "{past}: {bound}"),
                None => assert!(past > 0.9 * ENOUGH, "{past}"),
            }
        }
    }

    /// Triangles that fold back at `x = 0` share its edge, run opposite ways, and
    /// cover nothing past it.
    #[test]
    fn a_fold_is_a_rim() {
        let mut mesh = sheet([-9.0, 0.0], [0.0; 2]);
        mesh.positions
            .extend([p(-9.0, -9.0, 0.002), p(-9.0, 9.0, 0.002)]);
        mesh.indices.extend([1, 4, 5, 1, 5, 2]);
        let (bound, most) = over_plane(&mesh, 0.2, 0.5);
        assert!(most > 0.6);
        assert_eq!(bound, None);
    }

    /// A band narrower than the strips along its rims: neither rim sees the other,
    /// and nothing but the band is covered.
    #[test]
    fn a_band_covers_no_more_than_itself() {
        for width in [0.1, 0.5, 0.9, 2.0, 5.0] {
            let half = 0.5 * width * ENOUGH;
            let (bound, most) = over_plane(&sheet([-half, half], [0.0; 2]), 0.0, 0.3);
            assert!(most > 0.2);
            assert_eq!(bound, None, "{width}");
        }
    }
}
