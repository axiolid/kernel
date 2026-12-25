//! Segments of the arrangement that come from edges, clipping and the crop.

use std::cmp::Ordering;

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult};
use axiolid_core::Point2;
use axiolid_exact::Dyadic;
use axiolid_exact_arrangement::{PointId, Segment};
use axiolid_mesh_hidden_lines_contract::{EdgeKind, HiddenLineMesh};

use super::points::Points;
use super::{Error, Faces, Work};
use crate::caps::Cap;
use crate::cuts::{up_to, Cuts, Spent};
use crate::decide::decide;
use crate::edges::DrawEdge;
use crate::occlusion::{resolve, Resolved, Work as Resolver};
use crate::recipe::{Constraint, Kind, ValueSign};
use crate::view::{Bounds, Vert};

/// The resource a pair-count refusal names.
pub(crate) const PAIRS: &str = "visible-face candidate pairs";

/// The visible pieces of the edges of every triangle that covers area.
///
/// With `prune` off every piece becomes a segment, hidden or not.
pub(crate) fn edge_segments(
    faces: &Faces<'_>,
    points: &mut Points,
    prune: bool,
    work: &mut Work,
    options: &ExecutionOptions,
    out: &mut Vec<Segment>,
) -> Result<(), Error> {
    let mut edges: Vec<(u32, u32, usize)> = Vec::new();
    for (t, tri) in faces.tris.iter().enumerate() {
        if !faces.covers(t) {
            continue;
        }
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let (a, b) = (tri.v[i], tri.v[j]);
            edges.push((a.min(b), a.max(b), t));
        }
    }
    edges.sort_unstable_by_key(|&(a, b, _)| (a, b));
    edges.dedup_by_key(|&mut (a, b, _)| (a, b));
    let scene = faces.scene();
    let mut resolver = Resolver {
        candidate_pairs: work.budget.used,
        escalations: 0,
    };
    for (a, b, t) in edges {
        options.check_cancelled()?;
        let mesh = faces.mesh_of[t];
        let ends = [a, b];
        let edge = DrawEdge {
            mesh,
            local: ends.map(|v| v - faces.bases[mesh]),
            ends,
            kind: EdgeKind::Boundary,
            bounds: Bounds::of(faces.verts, &ends),
        };
        let resolved = resolve(&scene, &edge, work.budget.max, &mut resolver)
            .map_err(|error| faces.blame(t, rename(error)))?;
        let Resolved::Pieces(pieces) = resolved else {
            continue;
        };
        for piece in pieces {
            if piece.hidden && prune {
                continue;
            }
            let [from, to] =
                [piece.lo, piece.hi].map(|param| points.at_param(faces.verts, a, b, param));
            out.push(Segment {
                ends: [
                    from.map_err(|error| faces.blame(t, error))?,
                    to.map_err(|error| faces.blame(t, error))?,
                ],
            });
        }
    }
    work.budget.used = resolver.candidate_pairs;
    work.escalations += resolver.escalations;
    Ok(())
}

/// The refusal of the resolver names its own resource; faces name theirs.
fn rename(error: GeomError) -> GeomError {
    match error {
        GeomError::BudgetExceeded {
            resource: "hidden-line candidate pairs",
        } => GeomError::BudgetExceeded { resource: PAIRS },
        other => other,
    }
}

/// The plane points of a triangle against a plane, as `(point, is_vertex)`:
/// the vertices on the plane and the crossings of edges whose ends lie
/// strictly on opposite sides. At most two for a triangle that is not
/// contained in the plane.
pub(crate) fn plane_points(
    points: &mut Points,
    verts: &[crate::view::Vert],
    corners: [u32; 3],
    signs: [Ordering; 3],
    value: impl Fn(u32) -> Dyadic,
) -> GeomResult<Vec<(PointId, bool)>> {
    // By vertex, not round the triangle: the points then get the same numbers
    // whichever way the triangle is wound, and so does all that follows.
    let mut order = [0, 1, 2];
    order.sort_unstable_by_key(|&k| corners[k]);
    let [first, second, third] = order;
    let mut found = Vec::with_capacity(2);
    for k in order {
        if signs[k] == Ordering::Equal {
            found.push((points.vertex(verts, corners[k])?, true));
        }
    }
    for (i, j) in [(first, second), (first, third), (second, third)] {
        if signs[i] != Ordering::Equal && signs[j] != Ordering::Equal && signs[i] != signs[j] {
            let ends = [corners[i], corners[j]];
            let values = ends.map(&value);
            found.push((
                points.crossing(verts, ends, [&values[0], &values[1]])?,
                false,
            ));
        }
    }
    Ok(found)
}

/// Which triangles belong to solids a plane cuts.
struct Capped {
    near: Vec<bool>,
    /// Per clip plane.
    clips: Vec<Vec<bool>>,
}

impl Capped {
    fn new(faces: &Faces<'_>) -> Self {
        let of = |caps: &[Cap]| {
            let mut of = vec![false; faces.tris.len()];
            for cap in caps {
                of[cap.tris.clone()].fill(true);
            }
            of
        };
        Self {
            near: of(faces.caps),
            clips: faces.clips.iter().map(|clip| of(&clip.caps)).collect(),
        }
    }

    /// The planes that may cut triangle `t`, each positive on its kept side.
    fn kinds<'k>(&'k self, faces: &'k Faces<'_>, t: usize) -> impl Iterator<Item = Kind> + 'k {
        let covers = faces.covers(t);
        let near = faces.near.filter(|_| covers || self.near[t]);
        let far = faces.far.filter(|_| covers);
        let clips = faces.clips.iter().zip(&self.clips);
        let clips = clips.filter(move |(_, cut)| covers || cut[t]);
        [near.map(Kind::BelowNear), far.map(Kind::AboveFar)]
            .into_iter()
            .flatten()
            .chain(clips.map(|(clip, _)| Kind::Clip { plane: clip.plane }))
    }
}

/// The segments where a triangle meets the near, the far or a clip plane.
///
/// A triangle needs one with a vertex strictly on the removed side and two
/// plane points. Triangles that cover area, and every triangle of a solid the
/// near plane cuts (seen edge-on or not, since a wall seen edge-on carries
/// the outline of the cap), contribute to the near plane; so for a clip
/// plane.
pub(crate) fn clip_segments(
    faces: &Faces<'_>,
    points: &mut Points,
    work: &mut Work,
    options: &ExecutionOptions,
    out: &mut Vec<Segment>,
) -> Result<(), Error> {
    let capped = Capped::new(faces);
    for (t, tri) in faces.tris.iter().enumerate() {
        if t % 1024 == 0 {
            options.check_cancelled()?;
        }
        for kind in capped.kinds(faces, t) {
            let constraint = Constraint::new(kind, false);
            let found = (|| -> GeomResult<Option<[PointId; 2]>> {
                let mut signs = [Ordering::Equal; 3];
                for (k, sign) in signs.iter_mut().enumerate() {
                    let value = ValueSign {
                        verts: faces.verts,
                        constraint: &constraint,
                        at: tri.v[k],
                    };
                    *sign = decide(&value, &mut work.escalations)?;
                }
                // The removed side has a strictly negative value.
                if !signs.contains(&Ordering::Less) {
                    return Ok(None);
                }
                let value = |v: u32| constraint.value::<Dyadic>(faces.verts, v);
                let found = plane_points(points, faces.verts, tri.v, signs, value)?;
                Ok(match found[..] {
                    [(a, _), (b, _)] => Some([a, b]),
                    _ => None,
                })
            })()
            .map_err(|error| faces.blame(t, error))?;
            if let Some(ends) = found {
                out.push(Segment { ends });
            }
        }
    }
    Ok(())
}

/// The lines of a scene that are found in space: [`Cuts`] for faces.
pub(crate) struct Lines<'a> {
    cuts: Cuts<'a>,
    /// Bytes already declared for the scene.
    declared: usize,
}

impl<'a> Lines<'a> {
    pub(crate) fn new(
        faces: &Faces<'a>,
        meshes: &'a [HiddenLineMesh<'a>],
        declared: usize,
    ) -> Self {
        let ends = faces
            .firsts
            .iter()
            .skip(1)
            .copied()
            .chain([faces.tris.len()]);
        let ranges = faces.firsts.iter().zip(ends).map(|(&from, to)| from..to);
        let cuts = Cuts::new(
            meshes,
            ranges.collect(),
            faces.verts,
            faces.tris,
            faces.broad,
            (faces.near, faces.far),
            faces.perspective,
        );
        Self { cuts, declared }
    }

    /// Run `find` on the budget of `work`.
    fn spend<R>(
        &self,
        work: &mut Work,
        find: impl FnOnce(&Cuts<'a>, &mut Spent<'_>) -> Result<R, Error>,
    ) -> Result<R, Error> {
        let mut spent = Spent {
            pairs: &mut work.budget.used,
            max_pairs: work.budget.max,
            escalations: &mut work.escalations,
            declared: self.declared,
        };
        find(&self.cuts, &mut spent).map_err(|Error { error, mesh, .. }| match mesh {
            Some(mesh) => Error::mesh(mesh, rename(error)),
            None => rename(error).into(),
        })
    }

    /// The lines inside solids where a clip plane meets the near plane, the far
    /// plane or another clip plane: a cap in either ends there.
    pub(crate) fn cap_edges(
        &self,
        faces: &Faces<'_>,
        points: &mut Points,
        work: &mut Work,
        options: &ExecutionOptions,
        out: &mut Vec<Segment>,
    ) -> Result<(), Error> {
        for (index, clip) in faces.clips.iter().enumerate() {
            let own = Kind::Clip { plane: clip.plane };
            let near = faces.near.map(|near| (faces.caps, Kind::BelowNear(near)));
            let far = faces.far.map(|far| (&clip.caps[..], Kind::AboveFar(far)));
            let earlier = faces.clips[..index].iter().map(|other| {
                let plane = other.plane;
                (&other.caps[..], Kind::Clip { plane })
            });
            for (caps, kind) in near.into_iter().chain(far).chain(earlier) {
                let found = self.spend(work, |cuts, spent| {
                    cuts.cap_edges(caps, (kind, own), &[], spent, options)
                })?;
                for line in found {
                    project(faces, points, line.ends, out)?;
                }
            }
        }
        Ok(())
    }

    /// [`clip_segments`] of a perspective view.
    pub(crate) fn clips(
        &self,
        faces: &Faces<'_>,
        points: &mut Points,
        work: &mut Work,
        options: &ExecutionOptions,
        out: &mut Vec<Segment>,
    ) -> Result<(), Error> {
        let capped = Capped::new(faces);
        for t in 0..faces.tris.len() {
            if t % 1024 == 0 {
                options.check_cancelled()?;
            }
            for kind in capped.kinds(faces, t) {
                let chord = self.spend(work, |cuts, spent| {
                    cuts.chord_on(t, kind, spent)
                        .map_err(|error| faces.blame(t, error))
                })?;
                if let Some(ends) = chord {
                    project(faces, points, ends, out)?;
                }
            }
        }
        Ok(())
    }

    /// The cross-sections of a perspective view.
    pub(crate) fn crossings(
        &self,
        faces: &Faces<'_>,
        points: &mut Points,
        work: &mut Work,
        options: &ExecutionOptions,
        out: &mut Vec<Segment>,
    ) -> Result<(), Error> {
        let mut found = Vec::new();
        self.spend(work, |cuts, spent| {
            cuts.crossings(spent, options, &mut found)
        })?;
        for line in found {
            project(faces, points, line.ends, out)?;
        }
        Ok(())
    }
}

/// The image of what a line of space has in front of the near plane, if it has
/// a length.
fn project(
    faces: &Faces<'_>,
    points: &mut Points,
    ends: [Vert; 2],
    out: &mut Vec<Segment>,
) -> Result<(), Error> {
    let ends = match faces.near.filter(|_| faces.perspective) {
        Some(near) => up_to(ends, near)?,
        None => Some(ends),
    };
    let Some([a, b]) = ends else {
        return Ok(());
    };
    let ends = [points.constructed(&a)?, points.constructed(&b)?];
    if !points.store.same(ends[0], ends[1])? {
        out.push(Segment { ends });
    }
    Ok(())
}

/// The four sides of the crop box.
pub(crate) fn crop_segments(
    faces: &Faces<'_>,
    points: &mut Points,
    out: &mut Vec<Segment>,
) -> Result<(), Error> {
    let Some(region) = faces.region else {
        return Ok(());
    };
    let (min, max) = (region.min, region.max);
    let corners = [
        Point2::new(min.x, min.y),
        Point2::new(max.x, min.y),
        Point2::new(max.x, max.y),
        Point2::new(min.x, max.y),
    ];
    let mut ids = Vec::with_capacity(4);
    for corner in corners {
        ids.push(points.store.push_flat(corner)?);
    }
    for k in 0..4 {
        let next = (k + 1) % 4;
        if corners[k] != corners[next] {
            out.push(Segment {
                ends: [ids[k], ids[next]],
            });
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use axiolid_core::{Aabb2, Point2};
    use axiolid_mesh::TriMesh;
    use axiolid_mesh_hidden_lines_contract::MeshRole::{Sheet, Solid};

    use super::*;
    use crate::faces::testing::{flat, options, p, plan, sheet, solid, Setup};

    fn edges(setup: &Setup, prune: bool) -> (Vec<Segment>, Points) {
        let mut work = setup.work(usize::MAX);
        let faces = setup.faces(&mut work);
        let mut points = setup.points();
        let mut out = Vec::new();
        edge_segments(&faces, &mut points, prune, &mut work, &options(), &mut out).expect("edges");
        (out, points)
    }

    #[test]
    fn a_fully_hidden_edge_yields_no_segment() {
        let under = sheet(0.5, 0.5, 1.5, 1.5, -1.0);
        let alone = Setup::new(&[(Solid, solid([0.0; 3], [2.0, 2.0, 1.0]))], plan(), None);
        let both = Setup::new(
            &[(Solid, solid([0.0; 3], [2.0, 2.0, 1.0])), (Sheet, under)],
            plan(),
            None,
        );
        assert_eq!(edges(&alone, true).0.len(), edges(&both, true).0.len());
        // Unpruned, the sheet's five edges stay in.
        assert_eq!(
            edges(&both, false).0.len(),
            edges(&alone, false).0.len() + 5
        );
    }

    #[test]
    fn an_edge_on_triangle_contributes_no_edge_of_its_own() {
        let wall = TriMesh::new(
            vec![
                p(0.0, 0.0, 0.0),
                p(2.0, 0.0, 0.0),
                p(2.0, 0.0, 3.0),
                p(0.0, 0.0, 3.0),
            ],
            vec![0, 1, 2, 0, 2, 3],
        );
        let setup = Setup::new(&[(Sheet, wall)], plan(), None);
        assert!(edges(&setup, false).0.is_empty());
    }

    #[test]
    fn an_edge_on_an_edge_on_walls_line_is_kept() {
        // The wall stands on the floor's bottom edge and is edge-on in plan.
        let wall = TriMesh::new(
            vec![
                p(0.0, 0.0, 0.0),
                p(2.0, 0.0, 0.0),
                p(2.0, 0.0, 3.0),
                p(0.0, 0.0, 3.0),
            ],
            vec![0, 1, 2, 0, 2, 3],
        );
        let setup = Setup::new(
            &[(Sheet, sheet(0.0, 0.0, 2.0, 2.0, 0.0)), (Sheet, wall)],
            plan(),
            None,
        );
        let (segments, points) = edges(&setup, true);
        let found = segments
            .iter()
            .any(|s| flat(&points, s) == [(0.0, 0.0), (2.0, 0.0)]);
        assert!(found, "the floor edge under the wall is a segment");
    }

    #[test]
    fn the_near_clip_of_a_cut_boxes_edge_on_face_is_present() {
        let setup = Setup::new(
            &[(Solid, solid([0.0; 3], [2.0, 2.0, 2.0]))],
            plan().with_near(1.0),
            None,
        );
        let mut work = setup.work(usize::MAX);
        let faces = setup.faces(&mut work);
        assert_eq!(faces.caps.len(), 1);
        let mut points = setup.points();
        let mut out = Vec::new();
        clip_segments(&faces, &mut points, &mut work, &options(), &mut out).expect("clip");
        // The wall at y = 0 is edge-on; its two triangles cut at z = 1 join
        // (0,0), (1,0) and (2,0).
        let on_wall: Vec<[(f64, f64); 2]> = out
            .iter()
            .map(|s| flat(&points, s))
            .filter(|ends| ends.iter().all(|e| e.1 == 0.0))
            .collect();
        let touches = |x: f64| on_wall.iter().any(|ends| ends.contains(&(x, 0.0)));
        assert!(touches(0.0) && touches(1.0) && touches(2.0), "{on_wall:?}");
    }

    #[test]
    fn the_crop_gives_the_four_sides_and_skips_degenerate_ones() {
        let region = Aabb2 {
            min: Point2::new(0.0, 0.0),
            max: Point2::new(2.0, 1.0),
        };
        let setup = Setup::new(
            &[(Sheet, sheet(0.0, 0.0, 4.0, 4.0, 0.0))],
            plan(),
            Some(region),
        );
        let mut work = setup.work(usize::MAX);
        let faces = setup.faces(&mut work);
        let mut points = setup.points();
        let mut out = Vec::new();
        crop_segments(&faces, &mut points, &mut out).expect("crop");
        assert_eq!(out.len(), 4);
        let flat_region = Aabb2 {
            min: Point2::new(0.0, 0.0),
            max: Point2::new(2.0, 0.0),
        };
        let setup = Setup::new(
            &[(Sheet, sheet(0.0, 0.0, 4.0, 4.0, 0.0))],
            plan(),
            Some(flat_region),
        );
        let mut work = setup.work(usize::MAX);
        let faces = setup.faces(&mut work);
        let mut points = setup.points();
        let mut out = Vec::new();
        crop_segments(&faces, &mut points, &mut out).expect("crop");
        assert_eq!(out.len(), 2, "the two vertical sides have no length");
    }

    #[test]
    fn the_pair_budget_is_enforced_for_edges() {
        let setup = Setup::new(&[(Solid, solid([0.0; 3], [2.0, 2.0, 1.0]))], plan(), None);
        let mut work = setup.work(0);
        let faces = setup.faces(&mut work);
        let mut points = setup.points();
        let error = edge_segments(
            &faces,
            &mut points,
            true,
            &mut work,
            &options(),
            &mut Vec::new(),
        )
        .expect_err("over budget");
        assert_eq!(error.error, GeomError::BudgetExceeded { resource: PAIRS });
    }
}
