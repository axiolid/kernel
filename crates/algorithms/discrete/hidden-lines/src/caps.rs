//! Caps of closed solids, where the near plane or the clip plane cuts them.
//!
//! A near plane that cuts a [`MeshRole::Solid`](axiolid_mesh_hidden_lines_contract::MeshRole)
//! removes what lies beyond it (`W > near`, nearer the viewer) and leaves
//! the solid's cross-section there: a cap that occludes. A point `P` of an
//! edge, with `W_P < near` (farther from the viewer than the plane), is hidden
//! by the cap of `M` exactly when the point of the plane above it,
//! `(U_P, V_P, near)`, lies in `M`. That is decided by ray parity: a ray from
//! it towards the viewer crosses the triangles of `M` that lie beyond the
//! plane an odd number of times if and only if it starts inside `M`.
//!
//! The ray runs through the image point perturbed by `δ = (ε, ε²)`, so it
//! never grazes an image edge: a point on the diagonal shared by two
//! triangles lies in exactly one of them. Triangles seen edge-on are skipped
//! for the same reason (they cover no area).
//!
//! A perspective view runs the same parity along the eye ray instead: the point
//! of the plane on the eye ray through `P` is inside `M` exactly when the ray
//! away from the eye, from that point on, crosses the triangles of `M` strictly
//! beyond the plane (`near·s - W_P > 0`, see `recipe`) an odd number of times.
//! Those triangles are found among all that reach the kept side of the plane.
//!
//! A triangle `T` of `M` whose plane is exactly at `near` over the edge's
//! image is not a crossing (the strict clip is empty), and needs no
//! refusal. Over the image of `T` every point `P` with `W_P < near` is
//! already hidden by `T` itself: its point over `P'` has depth `near > W_P`
//! and is not removed. Outside that image `T` contributes no toggles in
//! either reading. So deciding the tie as "not crossed" cannot change a
//! drawing.

use std::ops::Range;

use axiolid_contracts::{GeomError, GeomResult};

use crate::broad::Query;
use crate::edges::DrawEdge;
use crate::occlusion::Scene;
use crate::param::{Param, Solver, Span};
use crate::prepare::Clip;
use crate::recipe::{Constraint, Kind, Lift};
use std::cmp::Ordering;

/// A solid a plane cuts.
#[derive(Debug, Clone)]
pub(crate) struct Cap {
    /// Its triangles in the scene's triangle list.
    pub tris: Range<usize>,
}

/// The parts of `kept` hidden by the caps of `scene`, sorted and disjoint.
pub(crate) fn hidden_by_caps(
    solver: &mut Solver<'_>,
    scene: &Scene<'_>,
    edge: &DrawEdge,
    near: f64,
    kept: Span,
    pairs: &mut usize,
    max_pairs: usize,
) -> GeomResult<Vec<Span>> {
    // Orthographic: the triangles beyond the plane, crossed by the ray
    // towards the viewer. Perspective: the ray runs away from the eye, so
    // the triangles the plane has not removed.
    let depths = if scene.perspective {
        (f64::NEG_INFINITY, near)
    } else {
        (near, f64::INFINITY)
    };
    let beyond = |t: [u32; 3], clockwise: bool| Kind::PlaneAbove {
        t,
        neg: !clockwise,
        lift: Lift::Near(near),
    };
    // Equal depth does not occlude: not on the plane itself.
    let mut limits = vec![scene.constraint(Kind::BelowNear(near), true)];
    for clip in scene.clips {
        // The cap is there only where every clip plane keeps it.
        let (plane, neg) = (clip.plane, false);
        limits.push(scene.constraint(Kind::ClipNear { plane, near, neg }, false));
    }
    let plane = CapPlane {
        caps: scene.caps,
        depths,
        beyond: &beyond,
        limits: &limits,
    };
    hidden_by(solver, scene, edge, &plane, kept, pairs, max_pairs)
}

/// The parts of `kept` hidden by the caps a clip plane leaves that is seen
/// from its removed side.
///
/// The eye ray of a kept point meets such a plane once, in front of the point.
/// Its caps are decided as those of the near plane, by the triangles whose
/// point on the ray lies beyond the plane; in a perspective view, by those
/// whose point lies on the kept side.
pub(crate) fn hidden_by_clip_caps(
    solver: &mut Solver<'_>,
    scene: &Scene<'_>,
    edge: &DrawEdge,
    clip: &Clip,
    kept: Span,
    pairs: &mut usize,
    max_pairs: usize,
) -> GeomResult<Vec<Span>> {
    // Beyond the plane is beyond the point, which bounds the depths.
    let depths = if scene.perspective {
        (f64::NEG_INFINITY, f64::INFINITY)
    } else {
        (edge.bounds.lo[2], f64::INFINITY)
    };
    let plane = clip.plane;
    let beyond = |t: [u32; 3], clockwise: bool| {
        let neg = !clockwise;
        Kind::ClipAt { plane, t, neg }
    };
    let mut limits = vec![scene.constraint(Kind::Clip { plane }, true)];
    if let Some(near) = scene.near {
        let neg = true;
        limits.push(scene.constraint(Kind::ClipNear { plane, near, neg }, false));
    }
    // A plane that is not seen from its removed side keeps all in front of a
    // point it keeps.
    for other in scene.facing_clips().filter(|other| other.plane != plane) {
        let other = other.plane;
        limits.push(scene.constraint(Kind::ClipOn { plane, other }, false));
    }
    let plane = CapPlane {
        caps: &clip.caps,
        depths,
        beyond: &beyond,
        limits: &limits,
    };
    hidden_by(solver, scene, edge, &plane, kept, pairs, max_pairs)
}

/// A plane with the solids it cuts.
struct CapPlane<'a> {
    caps: &'a [Cap],
    /// The depths in which the triangles the parity counts lie.
    depths: (f64, f64),
    /// Positive where the point of a triangle, clockwise in the image or not,
    /// counts.
    beyond: &'a dyn Fn([u32; 3], bool) -> Kind,
    /// Where a cap hides a point behind it.
    limits: &'a [Constraint],
}

fn hidden_by(
    solver: &mut Solver<'_>,
    scene: &Scene<'_>,
    edge: &DrawEdge,
    plane: &CapPlane<'_>,
    kept: Span,
    pairs: &mut usize,
    max_pairs: usize,
) -> GeomResult<Vec<Span>> {
    let mut hidden: Vec<Span> = Vec::new();
    if plane.caps.is_empty() {
        return Ok(hidden);
    }
    let query = Query {
        image: edge.bounds,
        w_lo: plane.depths.0,
        w_hi: plane.depths.1,
    };
    let found = scene.broad.candidates(scene.tris, &query);
    // Every triangle found is counted, whichever of them the caps read.
    *pairs = pairs.saturating_add(found.len());
    if *pairs > max_pairs {
        return Err(GeomError::BudgetExceeded {
            resource: "hidden-line candidate pairs",
        });
    }
    for cap in plane.caps {
        let mut ends: Vec<Param> = Vec::new();
        let first = found.partition_point(|&t| t < cap.tris.start);
        let last = found.partition_point(|&t| t < cap.tris.end);
        for &t in &found[first..last] {
            let tri = &scene.tris[t];
            if tri.sigma == Ordering::Equal {
                continue;
            }
            let clockwise = tri.sigma == Ordering::Less;
            let [v0, v1, v2] = tri.v;
            let mut span = kept;
            let mut covered = true;
            for (p, q) in [(v0, v1), (v1, v2), (v2, v0)] {
                let side = scene.constraint(
                    Kind::ImageSide {
                        p,
                        q,
                        neg: clockwise,
                    },
                    false,
                );
                match solver.clip_perturbed(span, &side)? {
                    Some(clipped) => span = clipped,
                    None => {
                        covered = false;
                        break;
                    }
                }
            }
            if !covered {
                continue;
            }
            let above = scene.constraint((plane.beyond)(tri.v, clockwise), true);
            if let Some(crossing) = solver.clip(span, &above)? {
                sorted_insert(solver, &mut ends, crossing.lo)?;
                sorted_insert(solver, &mut ends, crossing.hi)?;
            }
        }
        // Odd parity between consecutive ends is inside the solid.
        let mut inside = false;
        let mut odd: Vec<Span> = Vec::new();
        for (i, &end) in ends.iter().enumerate() {
            inside = !inside;
            if let (true, Some(&next)) = (inside, ends.get(i + 1)) {
                if solver.cmp(end, next)? == Ordering::Less {
                    odd.push(Span { lo: end, hi: next });
                }
            }
        }
        for limit in plane.limits {
            odd = solver.clip_all(odd, limit)?;
        }
        for span in odd {
            solver.insert(&mut hidden, span)?;
        }
    }
    Ok(hidden)
}

/// Insert `param` into the sorted `list`, after its equals.
fn sorted_insert(solver: &mut Solver<'_>, list: &mut Vec<Param>, param: Param) -> GeomResult<()> {
    let (mut low, mut high) = (0, list.len());
    while low < high {
        let mid = low + (high - low) / 2;
        if solver.cmp(list[mid], param)? == Ordering::Greater {
            high = mid;
        } else {
            low = mid + 1;
        }
    }
    list.insert(low, param);
    Ok(())
}
