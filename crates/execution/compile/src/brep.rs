//! Faceted B-rep tessellation.
//!
//! A brep face is a planar polygon in an arbitrary plane, possibly
//! concave or holed. A triangle fan is wrong for both, so each face is
//! projected to its own plane, triangulated with the certified ear clipper
//! profiles use (`crate::planar`, ADR 0083, #260), and lifted back. Shared
//! vertices stay shared: the loop indices already reference interned
//! topology vertices.
//!
//! The clipper's certificate proves that the triangles tile the projected
//! face exactly once, every ring edge a triangle edge. Before #260 this
//! path triangulated with earcut and checked nothing, so a T-junction or a
//! partial cover went through silently; the `Proven(0)` bound of a planar
//! face and the slab bound of a warped one both assume that cover, which
//! is now certified rather than assumed. Rings touching at a single point
//! are accepted (a face is a surface patch); rings that do not bound a
//! region are refused by name. Curved faces triangulate their parameter
//! domain with the same clipper.
//!
//! # Shared edges and closure (#265)
//!
//! The clipper inserts a corner lying inside one of the face's own ring
//! edges into that edge (a pocket rim touching the face's outer edge). The
//! neighbouring face shares that edge, so before any face is triangulated
//! the corners every planar face would insert are collected and each face
//! using such an edge takes them too ([`crate::weld`]); the shell then
//! meets itself along the same pieces of the edge on both sides. A
//! declared solid is reported [`MeshClosure::Solid`] only when its mesh is
//! a closed, consistently wound two-manifold by index; otherwise it is
//! [`MeshClosure::OpenSolid`], never a solid with boundary edges.
//!
//! A curved face samples its edges more finely than their vertices, so
//! every edge a curved face uses is sampled once, before any face, from the
//! strictest requirement of all the faces using it ([`edges`], #336). Each
//! face then takes those samples, a planar face's straight edges included,
//! whatever order the shell lists the faces in.
//!
//! A use's own pcurve need not walk the edge at the pace of the one it was
//! sampled through. Each cached sample is located on it instead of being
//! read at a uniform parameter ([`locate`], #413): the located parameters
//! are strictly monotone, a sample that is nowhere on the pcurve is refused
//! by name, and the largest distance of a sample from the surface at its
//! parameters joins the trim terms of the deviation bound below. An exact
//! boolean closes a pcurve's end onto its vertex only within its reading,
//! which [`tessellate_exact`] admits up to the smaller of that reading and
//! the tolerance.
//!
//! # Supports (#412)
//!
//! The tessellator holds no graph. It reads a [`view::ResolvedBRep`]: an
//! edge's 3D curve, a use's pcurve with the parameter span the use runs
//! over, and a face's surface, each resolved once by [`view`]. A handle
//! that does not resolve to a node of its kind is refused up front, even
//! when no meshed face reaches it. Sampling a pcurve always runs from its
//! span's start to its end.
//!
//! A face's surface is a [`support::Support`]: an atomic surface, or a
//! surface relation read through [`crate::surface_relation`] (#411, ADR
//! 0103). The tessellator asks the support for points, tangents, periods, a
//! family name and derivative bounds only, so a face over a revolution, a
//! linear extrusion or a ruled surface is meshed and bounded as one over an
//! atomic surface is. An edge use without a pcurve is inverted onto it as
//! onto an atomic surface ([`inversion`], #454, ADR 0110).
//!
//! # Deviation (#232)
//!
//! Every face also reports a certified bound on how far its exact surface
//! lies from its triangles, as a [`Deviation`] per surface family:
//!
//! - A planar face with straight edges is its own polygon: the bound is
//!   how far its vertices sit off its declared plane, which is its exact
//!   surface; an edge's samples it takes (#336) add how far they sit off
//!   the plane and off the segment between the edge's vertices. A face on a declared plane with an edge that follows a
//!   curve (an IFC cap bounded by a circle) is meshed as a curved face
//!   whose surface is the plane (#310): its boundary is the edges' shared
//!   samples, the same vertices as the wall across each edge, and its bound
//!   is their chord bounds plus each sample's distance from the plane. A
//!   face skipped for having no area is unbounded by name.
//! - A face that declares no surface (#257) is its boundary polygon and
//!   nothing else. Its corners exactly coplanar (decided in exact
//!   arithmetic on the stored coordinates), it is planar and exact, `0`.
//!   Otherwise it has no single flat surface, however little it is warped
//!   (#343: a warp within the linear tolerance read `0` before), so it is
//!   measured as a warped authored polygon face is
//!   (`crate::planar`, #261): projected along the outer ring's Newell
//!   normal, exactly as it is triangulated here, it reports the width of
//!   the slab its corners (holes included) span about the fit plane,
//!   `Certified` under `"non-planar face without a surface"`, never
//!   `Proven`. It is reported, not refused: such faces come from faceted
//!   exports (poly-loop faces of a faceted B-rep) whose quads the exporter
//!   left warped, and the mesh is all anyone builds from them, since the
//!   exact compiler refuses a B-rep node altogether. Like the exact `0` of
//!   a planar face, the bound presumes the triangulation covers the face's
//!   projection, which this path does not check by area.
//! - A curved face is bounded per triangle in its parameter domain. With
//!   `L` the linear interpolant of the surface at the triangle's parameter
//!   corners, Taylor's theorem gives `|S(x) - L(x)| <= 1/2 sum_i l_i
//!   q(y_i - x)`, `l_i` the barycentric weights and `q(d) = A d_u^2 + 2 B
//!   |d_u d_v| + C d_v^2 <= (A + B) d_u^2 + (C + B) d_v^2`, where `A, B, C`
//!   bound `|S_uu|, |S_uv|, |S_vv|` over the triangle's parameter box
//!   ([`axiolid_reference::bound::SurfaceBoundOracle`]). In coordinates
//!   scaled by `sqrt(A + B)` and `sqrt(C + B)` the sum is `R^2 - |z - c|^2`
//!   for any centre `c` and the corners' largest distance `R` from it, so
//!   at most the squared radius of the triangle's smallest enclosing
//!   circle there. Where a knot line of full multiplicity crosses the box
//!   the first-order bound `max_edges (|S_u| |d_u| + |S_v| |d_v|)` is used
//!   instead. Each mesh vertex's distance from the surface at its own
//!   parameters (a seam vertex shared from the neighbouring face) is added.
//! - The trim: the exact domain differs from the triangulated polygon by
//!   lenses between each pcurve span and its chord. A lens point is within
//!   the span's certified chord bound `d` of the chord
//!   ([`axiolid_reference::bound::chord_bound2`]), which is an edge of a
//!   triangle, so its surface point is within `G d` of that triangle's
//!   bound, `G = sqrt(|S_u|^2 + |S_v|^2)` over the lens. A gap between
//!   consecutive pcurves adds the same way. An edge use without a pcurve
//!   takes its parameters from its shared 3D samples inverted onto the
//!   surface, and its lens is bounded as [`inversion`] describes (#310).
//!
//! A face reaching a pole of its surface (a sphere's poles, a cone's apex,
//! a revolution's profile on its axis, a ruled apex) closes its ring there
//! with a row of samples welded to the pole's vertex, and a grid's pole row
//! is meshed in fans bounded over their whole quads ([`pole`], #463, ADR
//! 0112). A triangle the mesh drops because two of its corners share a
//! vertex (a pole) still covers its parameter triangle; its bound counts
//! only if the segment it collapses to is an edge of the face's emitted
//! triangles.
//! For a rational B-spline the interpolation coefficients come from its
//! homogeneous numerator and weight, not from the quotient rule
//! ([`axiolid_reference::bound::SurfaceBounds::interpolation`]); both sets
//! are tried and the smaller bound kept.
//!
//! The bound also steers the mesh where that is cheap: a triangle whose
//! certified bound misses the budget has its widest free edge split, and
//! a trim edge is sampled until its certified chord bound fits, both up to
//! caps beyond which the bound is reported as it stands.

use self::pole::{fan_rows, notch, off_meridians, pole_ring, split_fan, Fan, RingRole, UseSamples};
pub(crate) use self::support::{Support, SupportOracle};
use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Point2, Scalar, Vec3};

use crate::deviation::{Deviation, DeviationBound, DeviationPath};
use axiolid_mesh::TriMesh;
use axiolid_mesh_compile_contract::MeshClosure;
use axiolid_model::NodeId;
use axiolid_topology::{BRep, Orientation};
use std::collections::{BTreeMap, HashMap, HashSet};

use crate::planar::{
    clip_projected, clip_shell_face, edge_touches, newell_normal, plane_axes, Projection,
};
use crate::weld::EdgeSplits;

mod edges;
mod exchange;
mod inversion;
mod locate;
mod pole;
mod support;
mod trim;
mod view;

#[cfg(test)]
mod exact_tests;

pub(crate) use view::relation_support;
use view::{Pcurve, ResolvedBRep};

const MAX_BREP_FACES: usize = 1 << 16;
const MAX_BREP_TOPOLOGY_ITEMS: usize = 1 << 20;
const MAX_BREP_EDGE_USES: usize = 1 << 20;
const MAX_TOTAL_CURVED_RECORDS: usize = 1 << 22;
const MAX_MESH_POSITIONS: usize = 1 << 22;
const MAX_MESH_INDICES: usize = 1 << 24;

fn check_tessellation_input_budget<C3, C2, S>(brep: &BRep<C3, C2, S>) -> GeomResult<()> {
    for (count, resource) in [
        (brep.vertices().len(), "B-rep vertices"),
        (brep.edges().len(), "B-rep edges"),
        (brep.loops().len(), "B-rep loops"),
        (brep.shells().len(), "B-rep shells"),
        (brep.solids().len(), "B-rep solids"),
    ] {
        if count > MAX_BREP_TOPOLOGY_ITEMS {
            return Err(GeomError::BudgetExceeded { resource });
        }
    }
    if brep.faces().len() > MAX_BREP_FACES {
        return Err(GeomError::BudgetExceeded {
            resource: "B-rep faces",
        });
    }
    let edge_uses = brep.loops().iter().try_fold(0_usize, |total, wire| {
        total
            .checked_add(wire.edges.len())
            .ok_or(GeomError::BudgetExceeded {
                resource: "B-rep edge uses",
            })
    })?;
    if edge_uses > MAX_BREP_EDGE_USES {
        return Err(GeomError::BudgetExceeded {
            resource: "B-rep edge uses",
        });
    }
    let face_bounds = brep.faces().iter().try_fold(0_usize, |total, face| {
        total
            .checked_add(face.bounds.len())
            .ok_or(GeomError::BudgetExceeded {
                resource: "B-rep face bounds",
            })
    })?;
    let shell_faces = brep.shells().iter().try_fold(0_usize, |total, shell| {
        total
            .checked_add(shell.faces.len())
            .ok_or(GeomError::BudgetExceeded {
                resource: "B-rep shell face uses",
            })
    })?;
    for (count, resource) in [
        (face_bounds, "B-rep face bounds"),
        (shell_faces, "B-rep shell face uses"),
    ] {
        if count > MAX_BREP_EDGE_USES {
            return Err(GeomError::BudgetExceeded { resource });
        }
    }
    Ok(())
}

fn consume_tessellation_work(total: &mut usize, count: usize) -> GeomResult<()> {
    let next = total.checked_add(count).ok_or(GeomError::BudgetExceeded {
        resource: "expanded B-rep tessellation work",
    })?;
    if next > MAX_BREP_EDGE_USES {
        return Err(GeomError::BudgetExceeded {
            resource: "expanded B-rep tessellation work",
        });
    }
    *total = next;
    Ok(())
}

/// A face the certified clipper refused (#260), named, the error's kind
/// kept: `InvalidInput` for rings that bound no region, `Degenerate` for a
/// failed certificate.
fn face_triangulation_error(what: &str, error: GeomError) -> GeomError {
    match error {
        GeomError::InvalidInput(reason) => {
            GeomError::InvalidInput(format!("{what} cannot be triangulated: {reason}"))
        }
        GeomError::Degenerate(reason) => {
            GeomError::Degenerate(format!("{what} cannot be triangulated: {reason}"))
        }
        other => other,
    }
}

fn checked_output_len(
    current: usize,
    add: usize,
    limit: usize,
    resource: &'static str,
) -> GeomResult<usize> {
    current
        .checked_add(add)
        .filter(|&next| next <= limit)
        .ok_or(GeomError::BudgetExceeded { resource })
}

fn extend_output<T: Copy>(
    target: &mut Vec<T>,
    values: &[T],
    limit: usize,
    resource: &'static str,
) -> GeomResult<()> {
    checked_output_len(target.len(), values.len(), limit, resource)?;
    target.extend_from_slice(values);
    Ok(())
}

fn check_mesh_budget(mesh: &TriMesh) -> GeomResult<()> {
    if mesh.positions.len() > MAX_MESH_POSITIONS {
        return Err(GeomError::BudgetExceeded {
            resource: "tessellated mesh positions",
        });
    }
    if mesh.indices.len() > MAX_MESH_INDICES {
        return Err(GeomError::BudgetExceeded {
            resource: "tessellated mesh indices",
        });
    }
    Ok(())
}

/// Tessellate one faceted B-rep into a triangle mesh.
///
/// With solids, every solid's outer shell and void shells contribute
/// surface and the result is [`MeshClosure::Solid`] once the mesh is
/// checked to close, [`MeshClosure::OpenSolid`] when it does not (#265);
/// several disjoint solids
/// mesh as several closed components. A void is a cavity: its
/// triangles face into it, away from the material, so the mesh's signed
/// volume is the outer volume less every cavity. A void can only remove
/// material, so one authored facing the other way (the STEP convention
/// stores a void shell outward and reverses it on use) is turned round
/// rather than added. A void shell that is not closed is refused: it would
/// leave the mesh open.
///
/// Without a solid -- a surface model, e.g. IFC `IfcShellBasedSurfaceModel`
/// -- every shell is tessellated as authored and the result is
/// [`MeshClosure::Surface`], open or closed alike (#161). Promoting a shell
/// to a solid here would claim a volume the source never declared, so the
/// flag travels with the mesh and volume readers refuse it. Faces that
/// belong to no shell (a B-rep of loose faces, #311) are tessellated as
/// one surface model, each face as authored.
pub fn tessellate(
    brep: &BRep<NodeId>,
    graph: &axiolid_model::GeometryGraph,
    tolerance: axiolid_core::Tolerance,
    chord_error: Scalar,
) -> GeomResult<(TriMesh, MeshClosure, Deviation)> {
    // Before the copy, so an oversized B-rep is refused without being read.
    check_tessellation_input_budget(brep)?;
    // Structure before handles: a broken topology is reported as such, not
    // as the first handle that does not resolve.
    check_tessellable(brep)?;
    tessellate_resolved(
        &view::from_graph(brep, graph, &view::exchanged_in_graph(brep, graph))?,
        tolerance,
        chord_error,
        0.0,
        Facing::Flags,
    )
}

/// Structure before geometry. A dangling handle or an open loop produces a
/// mesh that looks plausible and is wrong, so the topology is audited before
/// a single triangle is emitted.
fn check_tessellable<C3, C2, S>(brep: &BRep<C3, C2, S>) -> GeomResult<()> {
    let health = axiolid_topology::audit_brep(brep);
    if !health.is_tessellable() {
        return Err(GeomError::InvalidInput(format!(
            "brep topology is not tessellable: {health:?}"
        )));
    }
    Ok(())
}

/// Tessellate an exact B-rep, reading its supports from its own catalogs and
/// its pcurve intervals (#391).
///
/// What [`tessellate`] does for a graph B-rep, with the same closure and
/// certified [`Deviation`]: a family whose bound is not certified is
/// `Unbounded` by name, never a number.
///
/// An exact boolean closes its result only within its reading, so a
/// pcurve's end may sit up to `endpoint_slack` from its topology vertex,
/// where a graph B-rep's may sit only within the chord budget (#413).
///
/// A curved face's side is read from its outer loop ([`Facing::Loop`]).
pub(crate) fn tessellate_exact(
    exact: &axiolid_brep::ExactBRep,
    tolerance: axiolid_core::Tolerance,
    chord_error: Scalar,
    endpoint_slack: Scalar,
) -> GeomResult<(TriMesh, MeshClosure, Deviation)> {
    check_tessellation_input_budget(exact.topology())?;
    check_tessellable(exact.topology())?;
    tessellate_resolved(
        &view::from_exact(exact, &view::exchanged_in_exact(exact))?,
        tolerance,
        chord_error,
        endpoint_slack,
        Facing::Loop,
    )
}

/// Where a curved face's side comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Facing {
    /// The orientation flag of the face alone. A graph B-rep's loop, turned by
    /// its bound's flag, runs about the face's normal; a producer may walk a
    /// reversed face's about the surface's, and the flag says which side either
    /// way (#531). Only a forward face whose loop its bound turns against it
    /// takes the loop's.
    Flags,
    /// The way its outer loop runs in the parameters, turned by the face's
    /// flag, as the topology audit and mass properties (ADR 0073) read an
    /// exact B-rep. Its walls are built that way: one swept by a falling
    /// profile segment is used forward and its loop runs clockwise (#503).
    Loop,
}

/// The normal a reversed face's loops run anticlockwise about (#500).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LoopSense {
    /// The face's own, against its surface's, as STEP has it.
    Face,
    /// Its surface's: the flag turns the face and not its loops.
    Surface,
}

/// [`tessellate`] over a B-rep whose supports are already resolved (#412).
fn tessellate_resolved(
    brep: &ResolvedBRep<'_>,
    tolerance: axiolid_core::Tolerance,
    chord_error: Scalar,
    endpoint_slack: Scalar,
    facing: Facing,
) -> GeomResult<(TriMesh, MeshClosure, Deviation)> {
    check_tessellation_input_budget(brep)?;
    check_tessellable(brep)?;

    // Each shell with whether it is a void. Every solid contributes: a
    // B-rep of several disjoint solids (a composite profile whose members
    // do not touch) meshes all of them.
    // Loose faces (#311): no shell gathers them, so one is made here, each
    // face as authored.
    let loose = axiolid_topology::Shell {
        faces: (0..brep.faces().len())
            .filter_map(|index| brep.face_id_at(index))
            .map(|face| (face, Orientation::Forward))
            .collect(),
        closed: false,
    };
    let (shells, closure): (Vec<(&axiolid_topology::Shell, bool)>, MeshClosure) =
        if brep.solids().is_empty() {
            if brep.shells().is_empty() {
                if loose.faces.is_empty() {
                    return Err(GeomError::InvalidInput(
                        "brep has neither a solid nor a shell".to_string(),
                    ));
                }
                (vec![(&loose, false)], MeshClosure::Surface)
            } else {
                (
                    brep.shells().iter().map(|shell| (shell, false)).collect(),
                    MeshClosure::Surface,
                )
            }
        } else {
            let mut shells = Vec::new();
            for solid in brep.solids() {
                let shell = brep
                    .shells()
                    .get(solid.outer.index())
                    .ok_or_else(|| GeomError::InvalidInput("outer shell missing".to_string()))?;
                shells.push((shell, false));
                for void in &solid.voids {
                    let shell = brep
                        .shells()
                        .get(void.index())
                        .ok_or_else(|| GeomError::InvalidInput("void shell missing".to_string()))?;
                    check_void_closed(brep, shell)?;
                    shells.push((shell, true));
                }
            }
            (shells, MeshClosure::Solid)
        };
    if shells.iter().any(|(shell, _)| shell.faces.is_empty()) {
        return Err(GeomError::InvalidInput(
            "a tessellated shell has no faces".to_string(),
        ));
    }
    let shell_faces = || shells.iter().flat_map(|(shell, _)| shell.faces.iter());

    let mut expanded_work = 0_usize;
    for &(face_id, _) in shell_faces() {
        consume_tessellation_work(&mut expanded_work, 1)?;
        let face = brep
            .faces()
            .get(face_id.index())
            .ok_or_else(|| GeomError::InvalidInput("face missing".to_owned()))?;
        consume_tessellation_work(&mut expanded_work, face.bounds.len())?;
        for bound in &face.bounds {
            let wire = brep
                .loops()
                .get(bound.loop_id.index())
                .ok_or_else(|| GeomError::InvalidInput("loop missing".to_owned()))?;
            consume_tessellation_work(&mut expanded_work, wire.edges.len())?;
        }
    }

    let mut mesh = TriMesh::default();
    let ctx = FaceContext {
        brep,
        tolerance,
        chord_error,
        endpoint_slack,
        facing,
        reversed_loops: pole::reversed_loops(brep, tolerance),
        closure,
        splits: shared_edge_splits(brep, &shells),
    };
    let mut edge_cache: EdgeSamples = EdgeSamples::new();
    let mut welded: std::collections::HashMap<axiolid_topology::VertexId, u32> =
        std::collections::HashMap::new();
    let mut total_curved_records = 0_usize;
    // Every edge a curved face uses is sampled once, before any face, from
    // the strictest requirement of all the faces using it (#336).
    edges::sample_shell_edges(
        &mut mesh,
        &ctx,
        &shells,
        &mut welded,
        &mut edge_cache,
        &mut total_curved_records,
    )?;
    let mut deviation = Deviation::empty();
    for &(shell, void) in &shells {
        let first_index = mesh.indices.len();
        for &(face_id, shell_sense) in &shell.faces {
            let face = brep
                .faces()
                .get(face_id.index())
                .ok_or_else(|| GeomError::InvalidInput("face missing".to_string()))?;
            let flip = (shell_sense == Orientation::Reversed)
                ^ (face.orientation == Orientation::Reversed);
            append_face(
                &mut mesh,
                &ctx,
                face,
                flip,
                &mut welded,
                &mut edge_cache,
                &mut total_curved_records,
                &mut deviation,
            )?;
            check_mesh_budget(&mesh)?;
        }
        if void {
            face_into_cavity(&mut mesh, first_index);
        }
    }
    let closure = checked_closure(&mesh, closure);
    Ok((mesh, closure, deviation))
}

/// A void shell must be closed on its own: every edge its faces use is
/// used exactly twice within it.
fn check_void_closed(brep: &ResolvedBRep<'_>, shell: &axiolid_topology::Shell) -> GeomResult<()> {
    let mut uses: std::collections::HashMap<axiolid_topology::EdgeId, usize> =
        std::collections::HashMap::new();
    for &(face_id, _) in &shell.faces {
        let face = brep
            .faces()
            .get(face_id.index())
            .ok_or_else(|| GeomError::InvalidInput("face missing".to_owned()))?;
        for bound in &face.bounds {
            let wire = brep
                .loops()
                .get(bound.loop_id.index())
                .ok_or_else(|| GeomError::InvalidInput("loop missing".to_owned()))?;
            for use_ in &wire.edges {
                *uses.entry(use_.edge).or_default() += 1;
            }
        }
    }
    if shell.faces.is_empty() || uses.values().any(|&count| count != 2) {
        return Err(GeomError::InvalidInput(
            "a void shell is not closed: a cavity must be bounded on every side".to_owned(),
        ));
    }
    Ok(())
}

/// Turn the triangles from `first_index` on so they enclose negative
/// volume: a cavity removes material whichever way it was authored.
fn face_into_cavity(mesh: &mut TriMesh, first_index: usize) {
    let positions = &mesh.positions;
    let volume: Scalar = mesh.indices[first_index..]
        .as_chunks::<3>()
        .0
        .iter()
        .map(|t| {
            let (a, b, c) = (
                positions[t[0] as usize],
                positions[t[1] as usize],
                positions[t[2] as usize],
            );
            a.dot(b.cross(c))
        })
        .sum();
    if volume > 0.0 {
        for triangle in mesh.indices[first_index..].as_chunks_mut::<3>().0 {
            triangle.swap(1, 2);
        }
    }
}

/// Triangulate one face and append it to the mesh.
/// Everything a face needs that does not vary within one shell.
struct FaceContext<'a> {
    brep: &'a ResolvedBRep<'a>,
    tolerance: axiolid_core::Tolerance,
    /// How far a chord may sit from a curved face or edge (#165).
    chord_error: Scalar,
    /// A pcurve's end may sit up to the larger of `chord_error` and this from
    /// the first pcurve end welded to its topology vertex: an exact
    /// boolean's reading (#413); zero for a graph B-rep.
    endpoint_slack: Scalar,
    /// Where a curved face's side comes from.
    facing: Facing,
    /// Which normal the loops of the B-rep's reversed faces run about, where
    /// its planar ones say ([`pole::reversed_loops`]).
    reversed_loops: Option<LoopSense>,
    /// What the tessellated shells are: [`MeshClosure::Surface`] for a
    /// surface model, where a planar face that encloses no area covers
    /// nothing and is skipped (#171). In a solid it stays refused.
    closure: MeshClosure,
    /// The corners planar faces insert into shared edges, which every face
    /// using such an edge takes too (#265).
    splits: EdgeSplits<Corner>,
}

impl FaceContext<'_> {
    /// How far a pcurve's end may sit from the first pcurve end welded to
    /// its topology vertex.
    fn endpoint_limit(&self) -> Scalar {
        self.chord_error.max(self.endpoint_slack)
    }
}

#[allow(clippy::too_many_arguments)]
fn append_face(
    mesh: &mut TriMesh,
    ctx: &FaceContext<'_>,
    face: &axiolid_topology::Face<Support<'_>>,
    flip: bool,
    welded: &mut std::collections::HashMap<axiolid_topology::VertexId, u32>,
    cache: &mut EdgeSamples,
    total_curved_records: &mut usize,
    deviation: &mut Deviation,
) -> GeomResult<()> {
    let brep = ctx.brep;
    // A curved support cannot be tessellated by projecting the boundary onto
    // a plane: the interior curves away from it and the error is invisible in
    // the output. Sample the surface itself when the face states its boundary
    // in surface parameters, and refuse when it does not: a missing wall is
    // cheap, a wrong wall corrupts every downstream quantity.
    let support = face.surface;
    if let Some(surface) = support {
        if takes_curved_path(brep, face, surface) {
            let mut bound = FaceBound::new(surface);
            with_curved_face_transaction(
                mesh,
                welded,
                cache,
                total_curved_records,
                (ctx.chord_error, ctx.endpoint_limit()),
                |state| append_curved_face(state, ctx, face, surface, flip, &mut bound),
            )?;
            deviation.add_directed(
                DeviationPath::BRepFace,
                surface.family(),
                bound.finish(),
                bound.mesh_to_exact(),
            );
            return Ok(());
        }
    }
    deviation.add_both_ways(
        DeviationPath::BRepFace,
        "plane",
        planar_face_bound(
            ctx,
            face,
            support.and_then(Support::atomic),
            cache,
            welded,
            &mesh.positions,
        )?,
    );
    // An edge the edge pass sampled is taken with its samples, straight or
    // not (#336): the face then runs along it in the pieces the face
    // across uses.
    let mut rings = planar_rings(brep, face, Some((cache, &mesh.positions)))?;

    for (index, ring) in rings.iter().enumerate() {
        if plane_axes(newell_normal(ring.iter().map(|&(_, p)| p))).is_none() {
            // A surface model's outer bound that encloses no area adds no
            // surface: skipping it removes nothing the file drew. Real
            // exports (Nova pipe fittings) write each end cap as a strip of
            // bowtie quads through the pipe axis, whose signed area cancels
            // exactly, and every edge of such a strip is still used twice
            // by the fitting's real faces. A solid is not skipped: a face
            // it declares to bound a volume must enclose area, and a hole
            // with no area is refused in both, since skipping it would
            // leave real area of its face uncut.
            let finite = ring.iter().all(|&(_, p)| p.is_finite());
            if index == 0 && finite && ctx.closure == MeshClosure::Surface {
                // Its winding may still enclose lobes of area (a bowtie),
                // which the mesh then lacks.
                deviation.add(
                    DeviationPath::BRepFace,
                    "plane",
                    DeviationBound::Unbounded("planar face with no net area, skipped"),
                );
                return Ok(());
            }
            return Err(GeomError::Degenerate(
                "planar face bound has zero or non-finite area".into(),
            ));
        }
    }
    if support.is_none() {
        report_warp(&rings, deviation)?;
    }
    let flip = flip != loop_runs_about_face(ctx, face, &rings[0]);
    // Weld through every corner a face inserts into a shared edge (#265):
    // this face takes each such corner on its own copy of the edge.
    ctx.splits
        .split(&mut rings, |corner| corner, |vertex, point| (vertex, point));
    let (flat, hole_starts, projection) = project_rings(&rings).ok_or_else(|| {
        GeomError::Degenerate("planar face outer bound has no stable plane".into())
    })?;
    let positions: Vec<(Corner, Vec3)> = rings.iter().flatten().copied().collect();

    // A face of a shell: a keyhole's seam is never a triangle edge (#283).
    let corners: Vec<Vec3> = positions.iter().map(|&(_, point)| point).collect();
    let cover = clip_shell_face(
        &flat,
        &hole_starts,
        ctx.tolerance.linear(),
        &corners,
        &projection,
    )
    .map_err(|error| face_triangulation_error("planar face", error))?;
    report_steiner(&rings, &cover.steiner, deviation)?;
    let indices = cover.indices;
    checked_output_len(
        mesh.indices.len(),
        indices.len(),
        MAX_MESH_INDICES,
        "mesh indices",
    )?;

    // Weld by topological vertex. Adjacent facets already share interned
    // vertices upstream; emitting per-face copies would leave every edge
    // unshared, so the mesh would look correct yet fail a manifold check.
    // An edge sample is already a mesh vertex, shared by index.
    let new_vertices: HashSet<_> = positions
        .iter()
        .filter_map(|(corner, _)| match corner {
            Corner::Vertex(vertex) => Some(*vertex),
            Corner::Sample(_) => None,
        })
        .filter(|vertex| !welded.contains_key(vertex))
        .collect();
    checked_output_len(
        mesh.positions.len(),
        new_vertices.len() + cover.steiner.len(),
        MAX_MESH_POSITIONS,
        "mesh positions",
    )?;
    let mut local: Vec<u32> = Vec::with_capacity(positions.len() + cover.steiner.len());
    for &(corner, point) in &positions {
        let index = match corner {
            Corner::Sample(index) => index,
            Corner::Vertex(vertex) => *welded.entry(vertex).or_insert_with(|| {
                let next = mesh.positions.len() as u32;
                mesh.positions.push(point);
                next
            }),
        };
        local.push(index);
    }
    // Steiner points belong to this face alone and weld with nothing.
    for &point in &cover.steiner {
        local.push(mesh.positions.len() as u32);
        mesh.positions.push(point);
    }

    for triangle in indices.as_chunks::<3>().0 {
        let (a, b, c) = (local[triangle[0]], local[triangle[1]], local[triangle[2]]);
        if flip {
            mesh.indices.extend([a, c, b]);
        } else {
            mesh.indices.extend([a, b, c]);
        }
    }
    Ok(())
}

/// A corner of a planar face's ring: a topological vertex, or an interior
/// sample of an edge the edge pass sampled (#336), by its mesh index.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Corner {
    Vertex(axiolid_topology::VertexId),
    Sample(u32),
}

/// One ring of a planar face: its corners and their positions.
type Ring = Vec<(Corner, Vec3)>;

/// The shared edge samples and the mesh positions they index.
type SampledEdges<'a> = (&'a EdgeSamples, &'a [Vec3]);

/// A planar face's bounds as rings of corners, the outer ring first and the
/// holes in their authored order after it. With `samples`, each edge the
/// edge pass sampled contributes its interior samples too (#336).
fn planar_rings(
    brep: &ResolvedBRep<'_>,
    face: &axiolid_topology::Face<Support<'_>>,
    samples: Option<SampledEdges<'_>>,
) -> GeomResult<Vec<Ring>> {
    let mut rings: Vec<Ring> = Vec::new();
    let mut outer_index = None;
    for bound in &face.bounds {
        let points = loop_points(brep, bound, samples)?;
        let vertices = points
            .iter()
            .filter(|(corner, _)| matches!(corner, Corner::Vertex(_)))
            .count();
        if vertices < 3 {
            return Err(GeomError::Degenerate(
                "planar face bound has fewer than three vertices".into(),
            ));
        }
        if bound.outer && outer_index.is_none() {
            outer_index = Some(rings.len());
        }
        rings.push(points);
    }
    if rings.is_empty() {
        return Err(GeomError::Degenerate(
            "planar face has no non-degenerate bounds".into(),
        ));
    }
    let outer_index = outer_index.ok_or_else(|| {
        GeomError::InvalidInput("planar face has no outer bound after topology audit".into())
    })?;
    rings.swap(0, outer_index);
    Ok(rings)
}

/// A planar face's rings projected onto the plane of the outer ring's
/// Newell normal, about its first corner, with the index in the
/// projection at which each hole starts, and the projection; `None` when
/// the outer ring has no stable plane.
fn project_rings(rings: &[Ring]) -> Option<(Vec<[Scalar; 2]>, Vec<usize>, Projection)> {
    let outer = rings.first()?;
    let (u, v) = plane_axes(newell_normal(outer.iter().map(|&(_, p)| p)))?;
    let projection = Projection {
        origin: outer.first()?.1,
        u,
        v,
    };
    let mut flat: Vec<[Scalar; 2]> = Vec::new();
    let mut hole_starts: Vec<usize> = Vec::new();
    for (index, ring) in rings.iter().enumerate() {
        if index > 0 {
            hole_starts.push(flat.len());
        }
        flat.extend(ring.iter().map(|&(_, point)| projection.apply(point)));
    }
    Some((flat, hole_starts, projection))
}

/// The corners the planar faces of `shells` insert into their own ring
/// edges, recorded against those edges (#265, [`crate::weld`]). A face that
/// cannot be read or projected here is skipped: tessellating it refuses it
/// by name.
fn shared_edge_splits(
    brep: &ResolvedBRep<'_>,
    shells: &[(&axiolid_topology::Shell, bool)],
) -> EdgeSplits<Corner> {
    let mut splits = EdgeSplits::new();
    for &(face_id, _) in shells.iter().flat_map(|(shell, _)| shell.faces.iter()) {
        let Some(face) = brep.faces().get(face_id.index()) else {
            continue;
        };
        match face.surface {
            None => {}
            Some(surface) if !takes_curved_path(brep, face, surface) => {}
            Some(_) => continue,
        }
        // Recorded between vertices: a corner inside an edge the edge pass
        // samples is not taken by the faces across it, and the closure
        // check reports the shell open there.
        let Ok(rings) = planar_rings(brep, face, None) else {
            continue;
        };
        // One triangle has no corner inside its own edge.
        if rings.len() == 1 && rings[0].len() == 3 {
            continue;
        }
        let Some((flat, hole_starts, _)) = project_rings(&rings) else {
            continue;
        };
        let touches = edge_touches(&flat, &hole_starts);
        if !touches.is_empty() {
            let corners: Vec<_> = rings.into_iter().flatten().collect();
            splits.record(&corners, &touches);
        }
    }
    splits
}

/// The declared closure, unless a declared solid's mesh does not close:
/// then [`MeshClosure::OpenSolid`] ([`crate::channels::checked_solid`]).
/// The weld of [`crate::weld`] closes every shell the clipper's insertions
/// would otherwise open; this check is why a declared solid is never
/// reported as one while its mesh is still open (#265), for instance where
/// a curved face, which samples its edges itself, could not take a corner.
fn checked_closure(mesh: &TriMesh, declared: MeshClosure) -> MeshClosure {
    if declared == MeshClosure::Solid {
        crate::channels::checked_solid(mesh)
    } else {
        declared
    }
}

/// Measure the warp of a face that declares no surface (#257) and report it
/// by name unless its corners lie exactly in one plane (#343), however
/// little they leave it. `rings` holds the outer ring first, as the face
/// is triangulated: projected along the outer ring's Newell normal, the
/// plane [`crate::planar::polygon_slab`] measures against. The module
/// notes say why it is certified rather than refused.
fn report_warp(rings: &[Ring], deviation: &mut Deviation) -> GeomResult<()> {
    let points: Vec<Vec<Vec3>> = rings
        .iter()
        .map(|ring| ring.iter().map(|&(_, p)| p).collect())
        .collect();
    let views: Vec<&[Vec3]> = points.iter().map(Vec::as_slice).collect();
    let warp = crate::planar::polygon_slab(&views).map_err(|refusal| {
        GeomError::Degenerate(format!("planar face cannot be measured: {refusal}"))
    })?;
    if let Some(warp) = warp {
        deviation.add_both_ways(
            DeviationPath::BRepFace,
            crate::deviation::WARPED_BREP_FACE,
            DeviationBound::Certified(warp),
        );
    }
    Ok(())
}

/// Report the Steiner points a keyhole face added inside itself (#283)
/// when they lie off an axis plane: within rounding of the face, bounded
/// by [`crate::planar::steiner_offset`]. A face in an axis plane holds
/// them exactly and reports nothing.
fn report_steiner(rings: &[Ring], steiner: &[Vec3], deviation: &mut Deviation) -> GeomResult<()> {
    if steiner.is_empty() {
        return Ok(());
    }
    let points: Vec<Vec<Vec3>> = rings
        .iter()
        .map(|ring| ring.iter().map(|&(_, p)| p).collect())
        .collect();
    let views: Vec<&[Vec3]> = points.iter().map(Vec::as_slice).collect();
    let offset = crate::planar::steiner_offset(&views, steiner).map_err(|refusal| {
        GeomError::Degenerate(format!("planar face cannot be measured: {refusal}"))
    })?;
    if let Some(offset) = offset {
        deviation.add_both_ways(
            DeviationPath::BRepFace,
            crate::deviation::KEYHOLE_STEINER_POINT,
            DeviationBound::Certified(offset),
        );
    }
    Ok(())
}

/// Walk a bound loop and collect its vertex positions in order, each
/// edge's interior samples after its start when `samples` holds the edge.
fn loop_points(
    brep: &ResolvedBRep<'_>,
    bound: &axiolid_topology::FaceBound,
    samples: Option<SampledEdges<'_>>,
) -> GeomResult<Ring> {
    let wire = brep
        .loops()
        .get(bound.loop_id.index())
        .ok_or_else(|| GeomError::InvalidInput("loop missing".to_string()))?;
    let mut points: Ring = Vec::with_capacity(wire.edges.len());
    for use_ in &wire.edges {
        let edge = brep
            .edges()
            .get(use_.edge.index())
            .ok_or_else(|| GeomError::InvalidInput("edge missing".to_string()))?;
        // Each edge contributes its start under traversal orientation; the
        // loop is closed, so the final end repeats the first start.
        let vertex = if use_.orientation == Orientation::Forward {
            edge.start
        } else {
            edge.end
        };
        let position = brep
            .vertices()
            .get(vertex.index())
            .ok_or_else(|| GeomError::InvalidInput("vertex missing".to_string()))?
            .position;
        points.push((Corner::Vertex(vertex), position));
        let Some((cache, positions)) = samples else {
            continue;
        };
        if let Some(shared) = cache.get(&use_.edge) {
            let (indices, _) = shared.in_direction(use_.orientation);
            let interior = indices.get(1..indices.len().saturating_sub(1));
            for &index in interior.into_iter().flatten() {
                let position = positions
                    .get(index as usize)
                    .copied()
                    .ok_or_else(|| GeomError::InvalidInput("edge sample missing".to_string()))?;
                points.push((Corner::Sample(index), position));
            }
        }
    }
    if bound.orientation == Orientation::Reversed {
        points.reverse();
    }
    Ok(points)
}

/// Whether an exact support surface is planar.
///
/// A planar support adds nothing the boundary polygon does not already say,
/// so those faces stay on the fast path. Every other surface family
/// curves away from the boundary plane, and projecting it there is a
/// silent modelling error.
fn surface_is_planar(surface: Support<'_>) -> bool {
    matches!(surface.atomic(), Some(axiolid_surface::Surface::Plane(_)))
}

/// Whether a face with the support `surface` is meshed as a curved face:
/// its surface curves, or it is a plane with an edge that follows a curve.
/// Whether the loop of a reversed planar face runs about the face's own normal,
/// against its plane's (#531).
///
/// Its triangles follow the loop, and the face's flag turns them from the
/// plane's normal to the face's. A loop that runs about the face's has turned
/// them already: a producer may walk it about either ([`Facing::Flags`]). An
/// exact B-rep's loop is turned by the flag either way (ADR 0073).
fn loop_runs_about_face(
    ctx: &FaceContext<'_>,
    face: &axiolid_topology::Face<Support<'_>>,
    outer: &[(Corner, Vec3)],
) -> bool {
    let (Facing::Flags, Orientation::Reversed) = (ctx.facing, face.orientation) else {
        return false;
    };
    let Some(axiolid_surface::Surface::Plane(plane)) = face.surface.and_then(Support::atomic)
    else {
        return false;
    };
    let normal = plane.frame.x.cross(plane.frame.y);
    newell_normal(outer.iter().map(|&(_, point)| point)).dot(normal) < 0.0
}

fn takes_curved_path(
    brep: &ResolvedBRep<'_>,
    face: &axiolid_topology::Face<Support<'_>>,
    surface: Support<'_>,
) -> bool {
    !surface_is_planar(surface) || curved_plane(brep, face)
}

/// Whether a face on a declared plane has an edge that follows a curve
/// (#310): an IFC cap bounded by a circle. Its vertices alone do not bound
/// it, so it takes the curved path with the plane as its surface: the
/// edge's shared 3D samples, inverted onto the plane, are its boundary,
/// shared by index with the wall across the edge, and its report is the
/// edges' chord bounds plus each sample's distance from the plane. A face
/// that declares no surface keeps the planar path.
fn curved_plane(brep: &ResolvedBRep<'_>, face: &axiolid_topology::Face<Support<'_>>) -> bool {
    face.bounds
        .iter()
        .filter_map(|bound| brep.loops().get(bound.loop_id.index()))
        .flat_map(|wire| wire.edges.iter())
        .filter_map(|use_| brep.edges().get(use_.edge.index()))
        .filter_map(|edge| edge.curve)
        .any(|curve| !inversion::straight_curve(curve))
}

fn seed_grid_vertices(
    state: &mut CurvedMeshState<'_>,
    boundary: &CurvedBoundary,
    patch: &GridPatch,
    surface: Support<'_>,
) -> GeomResult<Option<(Vec<SurfaceVertex>, u32)>> {
    let columns = patch.nu.checked_add(1).ok_or(GeomError::BudgetExceeded {
        resource: "curved-face grid columns",
    })?;
    let rows = patch.nv.checked_add(1).ok_or(GeomError::BudgetExceeded {
        resource: "curved-face grid rows",
    })?;
    let total = columns
        .checked_mul(rows)
        .filter(|&count| count <= MAX_CURVED_FACE_VERTICES)
        .ok_or(GeomError::BudgetExceeded {
            resource: "curved-face grid vertices",
        })?;
    // Index boundary points by their grid cell so existing vertices win.
    let mut lookup: HashMap<(usize, usize), SurfaceVertex> =
        HashMap::with_capacity(boundary.uv.len());
    for (position, p) in boundary.uv.iter().enumerate() {
        if let (Some(iu), Some(iv)) = (patch.index(p.x, 0), patch.index(p.y, 1)) {
            let current = SurfaceVertex {
                uv: *p,
                mesh: boundary.shared[position],
                local: u32::try_from(position).map_err(|_| GeomError::BudgetExceeded {
                    resource: "curved-face local vertices",
                })?,
            };
            if let Some(previous) = lookup.insert((iu, iv), current) {
                if previous.mesh != current.mesh {
                    return Ok(None);
                }
            }
        }
    }
    let interior = total.saturating_sub(lookup.len());
    state.reserve_face_vertices(interior)?;
    let mut next_local =
        u32::try_from(boundary.uv.len()).map_err(|_| GeomError::BudgetExceeded {
            resource: "curved-face local vertices",
        })?;
    let mut grid = Vec::with_capacity(total);
    for iv in 0..rows {
        for iu in 0..columns {
            if let Some(&existing) = lookup.get(&(iu, iv)) {
                grid.push(existing);
                continue;
            }
            let (u, v) = (patch.coordinate(iu, 0), patch.coordinate(iv, 1));
            let uv = Point2::new(u, v);
            let point = surface.evaluate(u, v)?;
            let mesh = state.push_face_position(point)?;
            let local = take_local_vertex(&mut next_local)?;
            grid.push(SurfaceVertex { uv, mesh, local });
        }
    }
    Ok(Some((grid, next_local)))
}

/// Shared boundary samples, keyed by edge: the output of the edge pass
/// ([`edges`], #336), which every face then takes. Interior refinement is
/// deliberately face-local.
type EdgeSamples = HashMap<axiolid_topology::EdgeId, SharedEdge>;

/// The certified bounds of an edge's spans on its 3D curve, or why it has
/// none.
type SpanBounds = Result<Vec<inversion::SpanBound>, &'static str>;

/// One edge's samples, as the edge pass fixed them.
struct SharedEdge {
    /// Mesh indices, both endpoints included, in the direction of `sense`.
    indices: Vec<u32>,
    /// The direction the samples run in.
    sense: Orientation,
    /// The certified bounds of each span on the edge's 3D curve, in the
    /// same direction, when the samples were taken from that curve (#310);
    /// otherwise why there are none: samples taken through a pcurve, or a
    /// curve family with no chord bound.
    spans: SpanBounds,
}

impl SharedEdge {
    /// The indices and span bounds in the direction of a use with `sense`.
    /// The COMPLETE endpoint-inclusive sequence is reversed: reversing an
    /// endpoint-excluding one shifts every sample by one segment.
    fn in_direction(&self, sense: Orientation) -> (Vec<u32>, SpanBounds) {
        let mut indices = self.indices.clone();
        let mut spans = self.spans.clone();
        if self.sense != sense {
            indices.reverse();
            if let Ok(spans) = spans.as_mut() {
                spans.reverse();
            }
        }
        (indices, spans)
    }
}
type WeldedVertices = HashMap<axiolid_topology::VertexId, u32>;
type LocalEdgeKey = (u32, u32);

/// Mutable state for one curved face plus the shell-wide boundary caches.
struct CurvedMeshState<'a> {
    mesh: &'a mut TriMesh,
    welded: &'a mut WeldedVertices,
    edge_samples: &'a mut EdgeSamples,
    chord_error: Scalar,
    /// How far a pcurve's end may sit from the first pcurve end welded to
    /// its topology vertex (#413).
    endpoint_limit: Scalar,
    /// Boundary occurrences plus refinement vertices for this face. This is
    /// deliberately independent of shell vertices created by earlier faces.
    face_local_vertices: usize,
    total_curved_records: &'a mut usize,
    new_welded: Vec<axiolid_topology::VertexId>,
    new_edge_samples: Vec<axiolid_topology::EdgeId>,
}

fn with_curved_face_transaction(
    mesh: &mut TriMesh,
    welded: &mut WeldedVertices,
    edge_samples: &mut EdgeSamples,
    total_curved_records: &mut usize,
    (chord_error, endpoint_limit): (Scalar, Scalar),
    operation: impl FnOnce(&mut CurvedMeshState<'_>) -> GeomResult<()>,
) -> GeomResult<()> {
    let positions_start = mesh.positions.len();
    let indices_start = mesh.indices.len();
    let records_start = *total_curved_records;
    let mut state = CurvedMeshState {
        mesh,
        welded,
        edge_samples,
        chord_error,
        endpoint_limit,
        face_local_vertices: 0,
        total_curved_records,
        new_welded: Vec::new(),
        new_edge_samples: Vec::new(),
    };
    let result = operation(&mut state);
    if result.is_err() {
        state.mesh.positions.truncate(positions_start);
        state.mesh.indices.truncate(indices_start);
        for vertex in &state.new_welded {
            state.welded.remove(vertex);
        }
        for edge in &state.new_edge_samples {
            state.edge_samples.remove(edge);
        }
        *state.total_curved_records = records_start;
    }
    result
}

impl CurvedMeshState<'_> {
    fn reserve_face_vertices(&mut self, count: usize) -> GeomResult<()> {
        let next =
            self.face_local_vertices
                .checked_add(count)
                .ok_or(GeomError::BudgetExceeded {
                    resource: "curved-face local vertices",
                })?;
        if next > MAX_CURVED_FACE_VERTICES {
            return Err(GeomError::BudgetExceeded {
                resource: "curved-face local vertices",
            });
        }
        let total =
            self.total_curved_records
                .checked_add(count)
                .ok_or(GeomError::BudgetExceeded {
                    resource: "total curved-face records",
                })?;
        if total > MAX_TOTAL_CURVED_RECORDS {
            return Err(GeomError::BudgetExceeded {
                resource: "total curved-face records",
            });
        }
        self.face_local_vertices = next;
        *self.total_curved_records = total;
        Ok(())
    }

    fn push_face_position(&mut self, point: Vec3) -> GeomResult<u32> {
        if !point.is_finite() {
            return Err(GeomError::Degenerate(
                "curved-face position is non-finite".to_owned(),
            ));
        }
        let next =
            u32::try_from(self.mesh.positions.len()).map_err(|_| GeomError::BudgetExceeded {
                resource: "mesh vertex indices",
            })?;
        extend_output(
            &mut self.mesh.positions,
            &[point],
            MAX_MESH_POSITIONS,
            "mesh positions",
        )?;
        Ok(next)
    }
}

#[derive(Debug, Clone, Copy)]
struct SurfaceVertex {
    uv: Point2,
    mesh: u32,
    /// Face-local identity. Unlike `mesh`, periodic seam occurrences remain
    /// distinct while adjacent trim triangles share the same occurrence.
    local: u32,
}

#[derive(Debug, Clone, Copy)]
struct SurfaceTriangle {
    vertices: [SurfaceVertex; 3],
    /// Boundary provenance for edges AB, BC, and CA. Pcurve-sampled trim
    /// segments are immutable during support-surface interior refinement.
    boundary: [bool; 3],
    depth: u8,
    /// A fan into a pole (#463): the corner at the pole and the other
    /// pole corner of its parameter quad, with which the fan is bounded and
    /// split ([`Fan`]); `None` for a nominal triangle.
    fan: Option<Fan>,
}

const MAX_CURVED_EDGE_SEGMENTS: usize = 4_096;
const MAX_REFINEMENT_DEPTH: u8 = 20;
const MAX_CURVED_FACE_VERTICES: usize = 1 << 18;

/// Samples an edge needs so its 3D image meets the chord budget.
///
/// The trim is flattened in PARAMETER space, but tolerance is a claim about
/// 3D. A cylinder rim is the straight pcurve v = 0,
/// u in [0, TAU]: two points in parameter space, a full circle in space.
/// Subdivide until the mapped midpoint is within tolerance of the chord.
fn edge_sample_count(
    pcurve: &Pcurve<'_>,
    surface: Support<'_>,
    tolerance: Scalar,
) -> GeomResult<usize> {
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(GeomError::InvalidInput(
            "curved-edge chord tolerance must be positive and finite".to_owned(),
        ));
    }
    let cuts = trim_cuts(pcurve, surface);
    let at = |t: Scalar| -> GeomResult<Vec3> {
        let p = axiolid_reference::curve::evaluate2(pcurve.curve, t)?;
        surface.evaluate(p.x, p.y)
    };
    // Powers of two keep the count stable: a face arriving later computes
    // the same value from the same inputs.
    let mut n = 1usize;
    loop {
        let mut worst: Scalar = 0.0;
        for span in trim_times(pcurve, &cuts, n).windows(2) {
            let (t0, t1) = (span[0], span[1]);
            let (a, b) = (at(t0)?, at(t1)?);
            let m = at(0.5 * (t0 + t1))?;
            worst = worst.max((m - 0.5 * (a + b)).length());
        }
        if worst <= tolerance {
            return Ok(certified_edge_count(pcurve, &cuts, surface, tolerance, n));
        }
        if n >= MAX_CURVED_EDGE_SEGMENTS {
            return Err(GeomError::BudgetExceeded {
                resource: "curved edge samples",
            });
        }
        n *= 2;
    }
}

/// `n`, doubled until every span's certified 3D chord bound is within
/// `tolerance` too, where that is cheap (#232); `n` itself when the
/// bound cannot be had or would need more than the segment cap.
///
/// A span's image `S(g(t))` is within `G d + q(D) / 8` of its chord: `d`
/// the pcurve's certified chord bound in parameters and `G` the surface's
/// Lipschitz bound, plus the surface's interpolation error along the
/// parameter segment `D` between the span's ends (the one-dimensional case
/// of the triangle bound in the module notes). A boundary edge is never
/// split by interior refinement, so a coarse one would leave its
/// triangles' bounds wide.
fn certified_edge_count(
    pcurve: &Pcurve<'_>,
    cuts: &[Scalar],
    surface: Support<'_>,
    tolerance: Scalar,
    n: usize,
) -> usize {
    let Some(oracle) = SupportOracle::new(surface) else {
        return n;
    };
    let curve = pcurve.curve;
    let breaks = axiolid_reference::bound::continuity_breaks2(curve, 1);
    let fits = |count: usize| -> Option<bool> {
        for span in trim_times(pcurve, cuts, count).windows(2) {
            if !span_fits(&oracle, (curve, &breaks), span[0], span[1], tolerance)? {
                return Some(false);
            }
        }
        Some(true)
    };
    let mut count = n;
    while count <= MAX_CURVED_EDGE_SEGMENTS {
        match fits(count) {
            Some(true) => return count,
            Some(false) => count *= 2,
            None => return n,
        }
    }
    n
}

/// The chord bound of the pcurve span `ts` whose ends are `ends`, across any
/// breaks inside it (a polyline corner, a chain or implicit join, a knot of
/// full multiplicity), where [`axiolid_reference::bound::chord_bound2`] has
/// none (#413).
///
/// Cut at the breaks, each piece is within its own bound `d_k` of its chord,
/// whose ends are the pcurve's points at the cuts; those lie within `e` of
/// the chord of the whole span, and a convex combination of them does too, so
/// the span is within `max d_k + e` of its chord. `breaks` are the curve's
/// breaks ([`axiolid_reference::bound::continuity_breaks2`]), found once by
/// the caller.
fn chord_bound_across_breaks(
    (curve, breaks): (&axiolid_curve::Curve2, &[Scalar]),
    (t0, t1): (Scalar, Scalar),
    (p0, p1): (Point2, Point2),
) -> Option<Scalar> {
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    let mut cuts: Vec<Scalar> = breaks
        .iter()
        .copied()
        .filter(|&k| k > lo && k < hi)
        .collect();
    if cuts.is_empty() {
        return axiolid_reference::bound::chord_bound2(curve, t0, t1);
    }
    cuts.sort_by(Scalar::total_cmp);
    if t0 > t1 {
        cuts.reverse();
    }
    let along = p1 - p0;
    let length = along.length_squared();
    let mut worst_piece: Scalar = 0.0;
    let mut off: Scalar = 0.0;
    let mut from = t0;
    for &cut in cuts.iter().chain(core::iter::once(&t1)) {
        worst_piece = worst_piece.max(axiolid_reference::bound::chord_bound2(curve, from, cut)?);
        if cut != t1 {
            let p = axiolid_reference::curve::evaluate2(curve, cut).ok()?;
            let t = if length > 0.0 {
                ((p - p0).dot(along) / length).clamp(0.0, 1.0)
            } else {
                0.0
            };
            off = off.max((p - (p0 + along * t)).length());
        }
        from = cut;
    }
    let total = worst_piece + off;
    total.is_finite().then_some(total)
}

/// Whether the pcurve span `[t0, t1]` has its certified 3D chord bound
/// within `tolerance` (the terms [`certified_edge_count`] describes), or
/// `None` when the bound cannot be had. The pcurve's lens takes at most
/// [`TRIM_SHARE`] of it.
fn span_fits(
    oracle: &SupportOracle<'_>,
    (curve, breaks): (&axiolid_curve::Curve2, &[Scalar]),
    t0: Scalar,
    t1: Scalar,
    tolerance: Scalar,
) -> Option<bool> {
    let a = axiolid_reference::curve::evaluate2(curve, t0).ok()?;
    let b = axiolid_reference::curve::evaluate2(curve, t1).ok()?;
    let d = chord_bound_across_breaks((curve, breaks), (t0, t1), (a, b))?;
    let (lo, hi) = (a.min(b), a.max(b));
    // The lens lies in the box grown by it; the parameter segment between the
    // ends in the box itself, which may end on a break the lens reaches over.
    let around = oracle.bounds((lo.x - d, hi.x + d), (lo.y - d, hi.y + d))?;
    let bounds = oracle.bounds((lo.x, hi.x), (lo.y, hi.y))?;
    let span = b - a;
    let [x, y, z] = bounds.interpolation;
    let along =
        0.125 * (x * span.x * span.x + 2.0 * y * (span.x * span.y).abs() + z * span.y * span.y);
    let along = if bounds.smooth {
        along
    } else {
        bounds.du * span.x.abs() + bounds.dv * span.y.abs()
    };
    let lens = (around.du * around.du + around.dv * around.dv).sqrt() * d;
    // A flat face's triangles need none of the budget.
    let flat = [x, y, z] == [0.0; 3];
    let misses = lens + along > tolerance || (!flat && lens > TRIM_SHARE * tolerance);
    Some(!misses)
}

/// Sample a trim as `n` uniform segments cut again at its [`trim_cuts`],
/// including both endpoints: the curve's parameters and its points, a point at
/// a cut across one of the surface's breaks exactly on it.
///
/// The complete sequence is cached so a reversed edge use can reverse it
/// without shifting the pcurve-to-vertex pairing. Callers omit the final
/// point when appending the edge to a loop; the next edge contributes that
/// junction.
fn trim_samples(
    pcurve: &Pcurve<'_>,
    surface: Support<'_>,
    n: usize,
) -> GeomResult<(Vec<Scalar>, Vec<Point2>)> {
    let ts = trim_times(pcurve, &trim_cuts(pcurve, surface), n);
    let breaks = surface.breaks();
    let points = ts
        .iter()
        .map(|&t| {
            axiolid_reference::curve::evaluate2(pcurve.curve, t).map(|p| on_breaks(&breaks, p))
        })
        .collect::<GeomResult<_>>()?;
    Ok((ts, points))
}

/// The `n + 1` uniform parameters of a trim's span, both ends included, and
/// the `cuts` between them, in the span's direction.
fn trim_times(pcurve: &Pcurve<'_>, cuts: &[Scalar], n: usize) -> Vec<Scalar> {
    let (start, end) = (pcurve.span.start, pcurve.span.end);
    let mut ts: Vec<Scalar> = (0..=n)
        .map(|i| start + (end - start) * (i as Scalar) / (n as Scalar))
        .collect();
    if cuts.is_empty() {
        return ts;
    }
    // A cut beside a uniform sample takes its place, so no span is a rounding
    // long.
    let near = 1e-9 * (end - start).abs() / n as Scalar;
    for &cut in cuts {
        match ts.iter_mut().find(|t| (**t - cut).abs() <= near) {
            Some(t) if *t == start || *t == end => {}
            Some(t) => *t = cut,
            None => ts.push(cut),
        }
    }
    ts.sort_by(|a, b| {
        if start <= end {
            a.total_cmp(b)
        } else {
            b.total_cmp(a)
        }
    });
    ts
}

/// Spans a trim is searched in for where it crosses a break of its surface.
const CROSSING_SPANS: usize = 64;

/// The parameters strictly inside a trim's span where a sample is needed
/// whatever the count: the curve's own breaks (#436), an implicit curve's cell
/// joins or a polyline's corners, across which a chord has no certified bound of
/// its own, and where it crosses a break of its surface (#466), across which
/// the surface has none. A crossing is sought between uniform samples, so two
/// within one of them are missed: the trim's bound is then what it was.
fn trim_cuts(pcurve: &Pcurve<'_>, surface: Support<'_>) -> Vec<Scalar> {
    let curve = pcurve.curve;
    let (start, end) = (pcurve.span.start, pcurve.span.end);
    let (lo, hi) = (start.min(end), start.max(end));
    let mut cuts = axiolid_reference::bound::continuity_breaks2(curve, 1);
    let at = |t: Scalar| axiolid_reference::curve::evaluate2(curve, t).ok();
    for (axis, breaks) in surface.breaks().into_iter().enumerate() {
        for value in breaks {
            let level = |t: Scalar| at(t).map(|p| p[axis] - value);
            let step = (hi - lo) / CROSSING_SPANS as Scalar;
            for i in 0..CROSSING_SPANS {
                let (mut a, mut b) = (lo + step * i as Scalar, lo + step * (i + 1) as Scalar);
                let (Some(from), Some(to)) = (level(a), level(b)) else {
                    continue;
                };
                // A sample on the break, unless the trim runs along it.
                if from == 0.0 && to != 0.0 {
                    cuts.push(a);
                }
                if from * to >= 0.0 {
                    continue;
                }
                for _ in 0..80 {
                    let m = 0.5 * (a + b);
                    match level(m) {
                        Some(l) if m > a && m < b => {
                            if (l > 0.0) == (from > 0.0) {
                                a = m;
                            } else {
                                b = m;
                            }
                        }
                        _ => break,
                    }
                }
                cuts.push(b);
            }
        }
    }
    cuts.retain(|t| *t > lo && *t < hi);
    cuts.sort_by(Scalar::total_cmp);
    cuts.dedup();
    cuts
}

/// `p`, moved onto a break of the surface it lies on but for rounding, so that
/// it is on neither side of it.
fn on_breaks(breaks: &[Vec<Scalar>; 2], p: Point2) -> Point2 {
    Point2::new(
        support::on_break(&breaks[0], p.x),
        support::on_break(&breaks[1], p.y),
    )
}

/// Boundary of a curved face in parameter space, paired with the shared 3D
/// vertex index for each point.
///
/// The pairing is what makes a seam watertight: (u, v) drives triangulation,
/// and the index says which already-created vertex to emit.
struct CurvedBoundary {
    uv: Vec<axiolid_core::Point2>,
    shared: Vec<u32>,
    hole_starts: Vec<usize>,
    /// Whether the triangles, laid anticlockwise in the parameters, are to be
    /// turned beside the face's own flag ([`Facing`]).
    winding_reversed: bool,
}

type CurvedRing = (usize, usize, bool, bool);

fn validate_curved_rings(rings: &[CurvedRing]) -> GeomResult<usize> {
    if rings
        .iter()
        .any(|&(start, end, _, _)| end.checked_sub(start).is_none_or(|len| len < 3))
    {
        return Err(GeomError::Degenerate(
            "curved bound has fewer than three samples".to_owned(),
        ));
    }
    let mut outers = rings.iter().enumerate().filter(|(_, ring)| ring.2);
    let Some((index, _)) = outers.next() else {
        return Err(GeomError::Degenerate(
            "curved face must declare one outer bound".to_owned(),
        ));
    };
    if outers.next().is_some() {
        return Err(GeomError::Degenerate(
            "curved face declares multiple outer bounds".to_owned(),
        ));
    }
    Ok(index)
}

/// A face boundary recognised as a rectangle in parameter space.
///
/// Cylinders, cones, spheres and tori are trimmed by constant-u and
/// constant-v curves in the overwhelmingly common case, and such a patch
/// has a structure a polygon triangulator cannot see. The clipper works in UV,
/// where one unit of u and one unit of v are interchangeable; in 3D they
/// are not. On a cylinder of radius r, a step in u is r times longer than
/// the same step in v, so a triangulation that is perfectly reasonable in
/// parameter space can join a point on the bottom rim to a distant point
/// on the top rim, and that chord cuts THROUGH the tube rather than
/// running along it. The mesh stays closed and its area grows.
///
/// Recognising the rectangle lets the patch be meshed as a grid, where
/// every quad spans exactly one cell and no chord can cut across.
struct GridPatch {
    /// Cells along u and v.
    nu: usize,
    nv: usize,
    u_start: Scalar,
    v_start: Scalar,
    du: Scalar,
    dv: Scalar,
    /// The lattice's coordinates along `u` and `v` where they are not
    /// uniform: a ring with a pole row (#463) or over a break (#466).
    lattice: Option<(Vec<Scalar>, Vec<Scalar>)>,
}

/// Recognise a boundary as a rectangular patch, or decline.
///
/// Declining is not a failure: a trimmed face with a hole, a slanted trim
/// or an irregular sample layout is genuinely not a grid, and the polygon
/// triangulator remains the right tool for it. This only claims the cases it can prove.
/// `broken` says whether the surface has a break the sides may be cut at.
fn recognise_grid(boundary: &CurvedBoundary, broken: bool) -> Option<GridPatch> {
    // A hole means the patch is not simply a rectangle.
    if !boundary.hole_starts.is_empty() || boundary.uv.len() < 4 {
        return None;
    }
    let (mut u_min, mut u_max) = (Scalar::INFINITY, Scalar::NEG_INFINITY);
    let (mut v_min, mut v_max) = (Scalar::INFINITY, Scalar::NEG_INFINITY);
    for p in &boundary.uv {
        if !p.x.is_finite() || !p.y.is_finite() {
            return None;
        }
        u_min = u_min.min(p.x);
        u_max = u_max.max(p.x);
        v_min = v_min.min(p.y);
        v_max = v_max.max(p.y);
    }
    let (u_span, v_span) = (u_max - u_min, v_max - v_min);
    if !(u_span > 0.0 && v_span > 0.0) {
        return None;
    }
    // Every boundary point must lie ON the rectangle's border, and the
    // spacing must be uniform. Counting distinct coordinates recovers the
    // cell counts without assuming which side the walk started on.
    let on_edge = |value: Scalar, lo: Scalar, hi: Scalar, span: Scalar| {
        (value - lo).abs() <= span * 1e-9 || (value - hi).abs() <= span * 1e-9
    };
    let mut us: Vec<Scalar> = Vec::new();
    let mut vs: Vec<Scalar> = Vec::new();
    for p in &boundary.uv {
        let u_on = on_edge(p.x, u_min, u_max, u_span);
        let v_on = on_edge(p.y, v_min, v_max, v_span);
        if !u_on && !v_on {
            return None;
        }
        if v_on {
            us.push(p.x);
        }
        if u_on {
            vs.push(p.y);
        }
    }
    let (mut u_lattice, mut v_lattice) = (us.clone(), vs.clone());
    let uniform = distinct_steps(&mut us, u_min, u_span)
        .zip(distinct_steps(&mut vs, v_min, v_span))
        .filter(|&(nu, nv)| nu > 0 && nv > 0)
        .map(|(nu, nv)| GridPatch {
            nu,
            nv,
            u_start: u_min,
            v_start: v_min,
            du: u_span / nu as Scalar,
            dv: v_span / nv as Scalar,
            lattice: None,
        })
        .filter(|patch| ordered_grid_perimeter(boundary, patch));
    if uniform.is_some() || !(has_pole_row(boundary) || broken) {
        return uniform;
    }
    // A ring with a pole row (#463): its rows copy their rim's `u` and its
    // meridians share their samples' `v`, a lattice however unevenly the
    // edges were sampled. So do the sides of a patch over a surface with a
    // break (#466), each cut where it crosses one.
    let distinct = |values: &mut Vec<Scalar>, span: Scalar| {
        values.sort_by(Scalar::total_cmp);
        values.dedup_by(|a, b| (*a - *b).abs() <= span * 1e-9);
    };
    distinct(&mut u_lattice, u_span);
    distinct(&mut v_lattice, v_span);
    let (nu, nv) = (
        u_lattice.len().checked_sub(1)?,
        v_lattice.len().checked_sub(1)?,
    );
    if nu == 0 || nv == 0 {
        return None;
    }
    let patch = GridPatch {
        nu,
        nv,
        u_start: u_min,
        v_start: v_min,
        du: u_span / nu as Scalar,
        dv: v_span / nv as Scalar,
        lattice: Some((u_lattice, v_lattice)),
    };
    ordered_grid_perimeter(boundary, &patch).then_some(patch)
}

/// Whether two consecutive samples of the boundary are one vertex at two
/// parameter points: a pole row (#463).
fn has_pole_row(boundary: &CurvedBoundary) -> bool {
    let n = boundary.uv.len();
    (0..n).any(|i| {
        let j = (i + 1) % n;
        boundary.shared[i] == boundary.shared[j] && boundary.uv[i] != boundary.uv[j]
    })
}

impl GridPatch {
    /// The lattice index of `value` along `u` (`axis` 0) or `v` (1).
    fn index(&self, value: Scalar, axis: usize) -> Option<usize> {
        let (start, step, cells) = if axis == 0 {
            (self.u_start, self.du, self.nu)
        } else {
            (self.v_start, self.dv, self.nv)
        };
        let Some((us, vs)) = &self.lattice else {
            return grid_lattice_index(value, start, step, cells);
        };
        let lattice = if axis == 0 { us } else { vs };
        let span = lattice[cells] - lattice[0];
        let at = lattice.partition_point(|&c| c < value);
        [at.checked_sub(1), Some(at)]
            .into_iter()
            .flatten()
            .filter(|&i| i <= cells)
            .min_by(|&i, &j| {
                (lattice[i] - value)
                    .abs()
                    .total_cmp(&(lattice[j] - value).abs())
            })
            .filter(|&i| (lattice[i] - value).abs() <= span * 1e-9)
    }

    /// The lattice coordinate `i` along `u` (`axis` 0) or `v` (1).
    fn coordinate(&self, i: usize, axis: usize) -> Scalar {
        match (&self.lattice, axis) {
            (Some((us, _)), 0) => us[i],
            (Some((_, vs)), _) => vs[i],
            (None, 0) => self.u_start + self.du * i as Scalar,
            (None, _) => self.v_start + self.dv * i as Scalar,
        }
    }
}

fn grid_lattice_index(value: Scalar, start: Scalar, step: Scalar, cells: usize) -> Option<usize> {
    let raw = (value - start) / step;
    if !raw.is_finite() {
        return None;
    }
    let index = raw.round();
    if index < 0.0 || index > cells as Scalar {
        return None;
    }
    Some(index as usize)
}

fn ordered_grid_perimeter(boundary: &CurvedBoundary, patch: &GridPatch) -> bool {
    let Some(expected) = patch
        .nu
        .checked_mul(2)
        .and_then(|u| patch.nv.checked_mul(2).and_then(|v| u.checked_add(v)))
    else {
        return false;
    };
    if boundary.uv.len() != expected {
        return false;
    }
    let mut keys = Vec::with_capacity(expected);
    for point in &boundary.uv {
        let Some(i) = patch.index(point.x, 0) else {
            return false;
        };
        let Some(j) = patch.index(point.y, 1) else {
            return false;
        };
        if i != 0 && i != patch.nu && j != 0 && j != patch.nv {
            return false;
        }
        keys.push((i, j));
    }
    if keys.iter().copied().collect::<HashSet<_>>().len() != expected {
        return false;
    }
    keys.iter()
        .zip(keys.iter().cycle().skip(1))
        .all(|(&(a, b), &(c, d))| a.abs_diff(c) + b.abs_diff(d) == 1)
}

/// Count uniform cells spanned by a set of coordinates, or decline.
///
/// Non-uniform spacing means the sides were sampled at different rates and
/// a grid would not line up with the boundary, so the caller must fall
/// back rather than weld mismatched vertices.
fn distinct_steps(values: &mut Vec<Scalar>, start: Scalar, span: Scalar) -> Option<usize> {
    values.sort_by(Scalar::total_cmp);
    values.dedup_by(|a, b| (*a - *b).abs() <= span * 1e-9);
    // At least two distinct values survive dedup whenever the span is
    // positive, which recognise_grid has already established, so cells
    // is at least one and the division below is safe.
    let cells = values.len().checked_sub(1)?;
    let step = span / cells as Scalar;
    for (index, value) in values.iter().enumerate() {
        let want = start + step * index as Scalar;
        if (value - want).abs() > span * 1e-6 {
            return None;
        }
    }
    Some(cells)
}

/// Collect a curved face's boundary, sampling each edge exactly once across
/// the whole shell.
fn curved_boundary(
    state: &mut CurvedMeshState<'_>,
    ctx: &FaceContext<'_>,
    face: &axiolid_topology::Face<Support<'_>>,
    surface: Support<'_>,
    bound: &mut FaceBound<'_>,
) -> GeomResult<CurvedBoundary> {
    let brep = ctx.brep;
    let mut out = CurvedBoundary {
        uv: Vec::new(),
        shared: Vec::new(),
        hole_starts: Vec::new(),
        winding_reversed: false,
    };
    let mut rings: Vec<CurvedRing> = Vec::with_capacity(face.bounds.len());
    let mut open_at_pole: Vec<bool> = Vec::with_capacity(face.bounds.len());
    // Built at the first edge use without a pcurve (#310).
    let mut inverter: Option<inversion::SurfaceInverter<'_>> = None;
    let tau = ctx.tolerance.linear();
    for face_bound in &face.bounds {
        let ring_start = out.uv.len();
        let wire = brep
            .loops()
            .get(face_bound.loop_id.index())
            .ok_or_else(|| GeomError::InvalidInput("loop missing".to_string()))?;
        let mut uses: Vec<UseSamples> = Vec::with_capacity(wire.edges.len());
        // The previous use's end, where an inverted edge is aligned.
        let mut previous_end: Option<Point2> = None;
        for use_ in &wire.edges {
            let Some(pcurve) = use_.pcurve else {
                // No pcurve: the edge's shared 3D samples are inverted onto
                // the surface instead ([`inversion`]).
                let inverter = match inverter.as_mut() {
                    Some(inverter) => inverter,
                    None => {
                        inverter.insert(inversion::SurfaceInverter::new(surface, ctx.tolerance)?)
                    }
                };
                let (params, shared, at_pole) =
                    inversion::inverted_edge_use(state, ctx, use_, inverter, bound, previous_end)?;
                previous_end = params.last().copied();
                uses.push(UseSamples {
                    params,
                    shared,
                    pcurve: false,
                    at_pole,
                });
                continue;
            };
            let (params, ts, shared) = match state.edge_samples.get(&use_.edge) {
                // The edge pass sampled it: this use's pcurve need not walk
                // it at the pace the sampling use's did (#413).
                Some(cached) => {
                    let (shared, _) = cached.in_direction(use_.orientation);
                    let n = shared.len().checked_sub(1).ok_or_else(|| {
                        GeomError::Degenerate("cached edge has no segments".to_owned())
                    })?;
                    state.reserve_face_vertices(n)?;
                    let targets: Vec<Vec3> = shared
                        .iter()
                        .map(|&index| state.mesh.positions[index as usize])
                        .collect();
                    let limits = locate::Limits {
                        interior: ctx.chord_error,
                        end: state.endpoint_limit,
                    };
                    let located = locate::locate_samples(&pcurve, surface, &targets, limits)?;
                    let breaks = surface.breaks();
                    let params = located
                        .params
                        .into_iter()
                        .map(|p| on_breaks(&breaks, p))
                        .collect();
                    (params, located.ts, shared)
                }
                None => {
                    let n = edge_sample_count(&pcurve, surface, ctx.chord_error)?;
                    let (ts, params) = trim_samples(&pcurve, surface, n)?;
                    state.reserve_face_vertices(ts.len() - 1)?;
                    // Evaluate the trim on the surface: these are the seam's
                    // 3D points, and they are interned under the edge.
                    let points: Vec<Vec3> = params
                        .iter()
                        .map(|p| surface.evaluate(p.x, p.y))
                        .collect::<GeomResult<_>>()?;
                    let edge = brep
                        .edges()
                        .get(use_.edge.index())
                        .ok_or_else(|| GeomError::InvalidInput("edge missing".to_string()))?;
                    let (start_vertex, end_vertex) = if use_.orientation == Orientation::Forward {
                        (edge.start, edge.end)
                    } else {
                        (edge.end, edge.start)
                    };
                    let shared = edge_samples(
                        state,
                        use_.edge,
                        use_.orientation,
                        start_vertex,
                        end_vertex,
                        &points,
                        Err(inversion::THROUGH_PCURVE),
                    )?;
                    (params, ts, shared)
                }
            };
            bound.trim(&pcurve, &ts, &params);
            let ends = [params[0], params[params.len() - 1]];
            previous_end = Some(ends[1]);
            uses.push(UseSamples {
                params,
                shared,
                pcurve: true,
                at_pole: ends.map(|p| surface.is_pole(p, tau)),
            });
        }
        if uses.is_empty() {
            return Err(GeomError::Degenerate(
                "curved bound has fewer than three samples".to_owned(),
            ));
        }
        let turned = face_bound.orientation == Orientation::Reversed;
        let anticlockwise = pole::runs_anticlockwise(ctx, face.orientation)
            .map(|about_surface| about_surface != turned);
        let role = RingRole {
            outer: face_bound.outer,
            anticlockwise,
        };
        let ring = pole_ring(state, ctx, surface, bound, uses, role)?;
        out.uv.extend(ring.uv);
        out.shared.extend(ring.shared);
        open_at_pole.push(ring.open_at_pole);
        if turned {
            out.uv[ring_start..].reverse();
            out.shared[ring_start..].reverse();
        }
        rings.push((ring_start, out.uv.len(), face_bound.outer, turned));
    }
    let outer_index = validate_curved_rings(&rings)?;
    rings.swap(0, outer_index);
    open_at_pole.swap(0, outer_index);
    // An exact face's side is its loop's, which its bound's flag turns; a graph
    // face's is its own flag's, and its bound's turns the loop alone (#531).
    let outer_turned = rings[0].3;
    out.winding_reversed = outer_turned && ctx.facing == Facing::Loop;
    let raw_uv = core::mem::take(&mut out.uv);
    let raw_shared = core::mem::take(&mut out.shared);
    // The holes that reach a pole go into the outer ring first (#501): the others
    // follow it.
    let mut order: Vec<usize> = (0..rings.len()).collect();
    order.sort_by_key(|&index| index > 0 && !open_at_pole[index]);
    for (index, (start, end, _, _)) in order.into_iter().map(|index| (index, rings[index])) {
        if open_at_pole[index] {
            let chain = (raw_uv[start..end].to_vec(), raw_shared[start..end].to_vec());
            notch((&mut out.uv, &mut out.shared), chain, surface.periods().0)?;
            continue;
        }
        let outer_anchor = if index == 0 {
            None
        } else {
            Some(parameter_chart_center(&out.uv).ok_or_else(|| {
                GeomError::Degenerate("curved outer trim has no parameter center".to_owned())
            })?)
        };
        if index > 0 {
            out.hole_starts.push(out.uv.len());
        }
        let ring_start = out.uv.len();
        out.uv.extend_from_slice(&raw_uv[start..end]);
        out.shared.extend_from_slice(&raw_shared[start..end]);
        unwrap_parameter_ring(surface, &mut out.uv[ring_start..], outer_anchor)?;
        if index == 0 {
            // The ring as the bound walks it. A rim that runs once round the
            // surface has no side in the parameters, and the flags stay.
            let clockwise = runs_clockwise(surface, &out.uv);
            if ctx.facing == Facing::Loop {
                out.winding_reversed = clockwise.unwrap_or(out.winding_reversed);
            } else if outer_turned && face.orientation == Orientation::Forward {
                // A bound that turns the loop of a forward face against it has
                // turned the face, as a planar one's loop would (#531).
                out.winding_reversed = clockwise == Some(true);
            }
        }
    }
    Ok(out)
}

/// Whether an unwrapped ring runs clockwise in the parameters, by the sign of
/// its area; `None` when it does not close there or has no area.
fn runs_clockwise(surface: Support<'_>, ring: &[Point2]) -> Option<bool> {
    let (first, last) = (*ring.first()?, *ring.last()?);
    let (u_period, v_period) = surface.periods();
    let apart = |a: Scalar, b: Scalar, period: Option<Scalar>| {
        period.is_some_and(|period| (a - b).abs() > 0.5 * period)
    };
    if apart(first.x, last.x, u_period) || apart(first.y, last.y, v_period) {
        return None;
    }
    let twice: Scalar = ring
        .iter()
        .zip(ring.iter().cycle().skip(1))
        .map(|(a, b)| (*a - first).perp_dot(*b - first))
        .sum();
    (twice != 0.0).then_some(twice < 0.0)
}

/// Intern one edge's 3D samples, or return the existing ones.
///
/// Interning is keyed by EDGE, not by face. The edge pass ([`edges`],
/// #336) creates every shell edge's vertices before any face; each face
/// then reuses the identical indices, so the seam is shared rather than
/// merely coincident. `spans` is stored with new samples (#310).
fn edge_samples(
    state: &mut CurvedMeshState<'_>,
    edge: axiolid_topology::EdgeId,
    sense: Orientation,
    start_vertex: axiolid_topology::VertexId,
    end_vertex: axiolid_topology::VertexId,
    points: &[Vec3],
    spans: SpanBounds,
) -> GeomResult<Vec<u32>> {
    if let Some(cached) = state.edge_samples.get(&edge) {
        let (out, _) = cached.in_direction(sense);
        if out.len() != points.len() {
            return Err(GeomError::Degenerate(
                "shared edge pcurves produced different sample counts".to_owned(),
            ));
        }
        for (&index, point) in out.iter().zip(points) {
            let disagreement = (state.mesh.positions[index as usize] - *point).length();
            if !disagreement.is_finite() || disagreement > state.chord_error {
                return Err(GeomError::Degenerate(
                    "shared edge pcurves disagree in 3D".to_owned(),
                ));
            }
        }
        return Ok(out);
    }
    if points.len() < 2 {
        return Err(GeomError::Degenerate(
            "curved edge needs both endpoint samples".to_owned(),
        ));
    }

    let mut indices: Vec<u32> = Vec::with_capacity(points.len());
    for (i, point) in points.iter().enumerate() {
        let index = if i == 0 {
            welded_vertex(state, start_vertex, *point)?
        } else if i + 1 == points.len() {
            welded_vertex(state, end_vertex, *point)?
        } else {
            state.push_face_position(*point)?
        };
        indices.push(index);
    }

    state.edge_samples.insert(
        edge,
        SharedEdge {
            indices: indices.clone(),
            sense,
            spans,
        },
    );
    state.new_edge_samples.push(edge);
    Ok(indices)
}

fn welded_vertex(
    state: &mut CurvedMeshState<'_>,
    vertex: axiolid_topology::VertexId,
    point: Vec3,
) -> GeomResult<u32> {
    if let Some(&existing) = state.welded.get(&vertex) {
        let disagreement = (state.mesh.positions[existing as usize] - point).length();
        if !disagreement.is_finite() || disagreement > state.endpoint_limit {
            return Err(GeomError::Degenerate(
                "pcurve endpoint disagrees with the welded topology vertex".to_owned(),
            ));
        }
        Ok(existing)
    } else {
        let next = state.push_face_position(point)?;
        state.welded.insert(vertex, next);
        state.new_welded.push(vertex);
        Ok(next)
    }
}

/// Tessellate a face whose support surface is curved.
///
/// The boundary comes from shared edge samples, so a seam between two curved
/// faces uses one set of vertices. Interior detail still comes from the
/// surface: the boundary alone would flatten the patch.
fn append_curved_face(
    state: &mut CurvedMeshState<'_>,
    ctx: &FaceContext<'_>,
    face: &axiolid_topology::Face<Support<'_>>,
    surface: Support<'_>,
    flip: bool,
    bound: &mut FaceBound<'_>,
) -> GeomResult<()> {
    let boundary = curved_boundary(state, ctx, face, surface, bound)?;
    if boundary.uv.len() < 3 {
        return Err(GeomError::Degenerate(
            "curved face boundary is underspecified".to_owned(),
        ));
    }
    let broken = surface.breaks().iter().any(|breaks| !breaks.is_empty());
    if let Some(patch) = recognise_grid(&boundary, broken) {
        let boundary_edges = local_boundary_edges(boundary.uv.len(), &boundary.hole_starts)?;
        if let Some((grid, next_local)) = seed_grid_vertices(state, &boundary, &patch, surface)? {
            let columns = patch.nu + 1;
            let capacity = patch.nu.saturating_mul(patch.nv).saturating_mul(2);
            let mut triangles = Vec::with_capacity(capacity);
            let cell = |iv: usize, iu: usize| {
                [
                    grid[iv * columns + iu],
                    grid[iv * columns + iu + 1],
                    grid[(iv + 1) * columns + iu + 1],
                    grid[(iv + 1) * columns + iu],
                ]
            };
            // A pole row's cells are one fan each (#463), unless the row is
            // demoted to the nominal triangles.
            let fans = fan_rows(
                (state.mesh, state.chord_error),
                surface,
                bound,
                &patch,
                cell,
                &boundary_edges,
            )?;
            for iv in 0..patch.nv {
                for iu in 0..patch.nu {
                    if let Some(fan) = (iv == 0)
                        .then_some(fans[0].as_ref())
                        .flatten()
                        .or_else(|| (iv + 1 == patch.nv).then_some(fans[1].as_ref()).flatten())
                    {
                        triangles.push(fan[iu]);
                        continue;
                    }
                    let [a, b, c, d] = cell(iv, iu);
                    triangles.push(surface_triangle([a, b, d], &boundary_edges));
                    triangles.push(surface_triangle([b, c, d], &boundary_edges));
                }
            }
            return refine_curved_face(
                state,
                surface,
                triangles,
                next_local,
                flip ^ boundary.winding_reversed,
                bound,
            );
        }
    }
    let flat: Vec<[Scalar; 2]> = boundary.uv.iter().map(|p| [p.x, p.y]).collect();
    // Every trim sample is a corner of the clipper's triangles, so a
    // straight trim sampled into many points (a shared edge, for the curved
    // face across it) keeps every sample its neighbour uses; earcut dropped
    // them and they had to be put back (#232).
    let indices = clip_projected(&flat, &boundary.hole_starts)
        .map_err(|error| face_triangulation_error("curved face trim", error))?;
    let ring_edges = local_boundary_edges(boundary.uv.len(), &boundary.hole_starts)?;
    // Flipped in a metric where a unit of u and of v are about as long on
    // the surface: a cylinder's u is its radius times longer than its v.
    let metric = parameter_metric(surface, &boundary.uv);
    let scaled: Vec<[Scalar; 2]> = flat
        .iter()
        .map(|p| [p[0] * metric.0, p[1] * metric.1])
        .collect();
    let mut indices = delaunay_flips(&scaled, indices, &ring_edges);
    if surface.pole_kind().is_some() {
        let tau = ctx.tolerance.linear();
        let poles: Vec<bool> = boundary
            .uv
            .iter()
            .map(|&p| surface.is_pole(p, tau))
            .collect();
        off_meridians(&boundary.uv, &poles, &mut indices, &ring_edges);
    }

    let boundary_edges = local_boundary_edges(boundary.uv.len(), &boundary.hole_starts)?;
    let mut triangles = Vec::with_capacity(indices.len() / 3);
    for t in indices.as_chunks::<3>().0 {
        let vertex = |index: usize| -> GeomResult<SurfaceVertex> {
            Ok(SurfaceVertex {
                uv: boundary.uv[index],
                mesh: boundary.shared[index],
                local: u32::try_from(index).map_err(|_| GeomError::BudgetExceeded {
                    resource: "curved-face local vertices",
                })?,
            })
        };
        let vertices = [vertex(t[0])?, vertex(t[1])?, vertex(t[2])?];
        // Three samples of one pole's rows span no surface but cover their
        // parameter triangle: the triangulation is wrong (#463).
        let [a, b, c] = vertices.map(|vertex| vertex.uv);
        if vertices
            .iter()
            .all(|vertex| vertex.mesh == vertices[0].mesh)
            && (b - a).perp_dot(c - a) != 0.0
        {
            return Err(GeomError::Degenerate(
                "a curved face's triangulation spans three samples of one pole".to_owned(),
            ));
        }
        triangles.push(SurfaceTriangle {
            vertices,
            boundary: [
                boundary_edges.contains(&local_edge_key(vertices[0], vertices[1])),
                boundary_edges.contains(&local_edge_key(vertices[1], vertices[2])),
                boundary_edges.contains(&local_edge_key(vertices[2], vertices[0])),
            ],
            depth: 0,
            fan: None,
        });
    }

    let mut next_local =
        u32::try_from(boundary.uv.len()).map_err(|_| GeomError::BudgetExceeded {
            resource: "curved-face local vertices",
        })?;
    let triangles = cut_at_breaks(state, surface, triangles, &mut next_local)?;
    // The clipper certifies its cover of the trim polygon; the parameter
    // area is still compared after the flips, and a triangulation whose
    // area misses the polygon's would leave part of the face unmeshed, so
    // the bound is withdrawn rather than claimed.
    if !covers_polygon(&boundary, &triangles) {
        bound.unbounded("curved face triangulation does not cover its trim");
    }
    refine_curved_face(
        state,
        surface,
        triangles,
        next_local,
        flip ^ boundary.winding_reversed,
        bound,
    )
}

fn surface_triangle(
    vertices: [SurfaceVertex; 3],
    boundary_edges: &HashSet<LocalEdgeKey>,
) -> SurfaceTriangle {
    SurfaceTriangle {
        vertices,
        boundary: [
            boundary_edges.contains(&local_edge_key(vertices[0], vertices[1])),
            boundary_edges.contains(&local_edge_key(vertices[1], vertices[2])),
            boundary_edges.contains(&local_edge_key(vertices[2], vertices[0])),
        ],
        depth: 0,
        fan: None,
    }
}

fn local_boundary_edges(
    vertex_count: usize,
    hole_starts: &[usize],
) -> GeomResult<HashSet<LocalEdgeKey>> {
    let mut ring_starts = Vec::with_capacity(hole_starts.len() + 2);
    ring_starts.push(0);
    ring_starts.extend_from_slice(hole_starts);
    ring_starts.push(vertex_count);
    let mut edges = HashSet::with_capacity(vertex_count);
    for range in ring_starts.windows(2) {
        let (start, end) = (range[0], range[1]);
        if end.saturating_sub(start) < 3 {
            return Err(GeomError::Degenerate(
                "curved trim ring has fewer than three samples".to_owned(),
            ));
        }
        for index in start..end {
            let next = if index + 1 == end { start } else { index + 1 };
            let a = u32::try_from(index).map_err(|_| GeomError::BudgetExceeded {
                resource: "curved-face local vertices",
            })?;
            let b = u32::try_from(next).map_err(|_| GeomError::BudgetExceeded {
                resource: "curved-face local vertices",
            })?;
            edges.insert(sorted_local_edge(a, b));
        }
    }
    Ok(edges)
}

/// `triangles`, cut along the lines of the parameters where the surface may
/// not be `C^1` (#466), so that each lies on one side of every one.
///
/// Only edges inside the face are cut, each at its crossing and once for both
/// triangles beside it. A trim is sampled where it crosses a break, so its
/// spans cross none; one whose crossing was missed keeps its triangle across
/// the line, bounded to first order as before.
fn cut_at_breaks(
    state: &mut CurvedMeshState<'_>,
    surface: Support<'_>,
    mut triangles: Vec<SurfaceTriangle>,
    next_local: &mut u32,
) -> GeomResult<Vec<SurfaceTriangle>> {
    for (axis, breaks) in surface.breaks().into_iter().enumerate() {
        for value in breaks {
            let mut cache = HashMap::new();
            let mut cut = Vec::with_capacity(triangles.len());
            for triangle in triangles {
                let mut mask = 0_u8;
                let mut at = midpoints(&triangle);
                for (edge, at) in at.iter_mut().enumerate() {
                    let (a, b) = triangle_edge(triangle.vertices, edge);
                    // From the edge's lower end, so both triangles beside it
                    // compute one crossing.
                    let (a, b) = if a.local <= b.local { (a, b) } else { (b, a) };
                    let (from, to) = (a.uv[axis] - value, b.uv[axis] - value);
                    if triangle.boundary[edge] || from * to >= 0.0 {
                        continue;
                    }
                    *at = a.uv + (b.uv - a.uv) * (from / (from - to));
                    at[axis] = value;
                    mask |= 1 << edge;
                }
                if mask == 0 || triangle.fan.is_some() {
                    cut.push(triangle);
                    continue;
                }
                let first = cut.len();
                split_requested_edges(
                    state,
                    surface,
                    (triangle, at),
                    mask,
                    &mut cache,
                    next_local,
                    &mut cut,
                )?;
                for piece in &mut cut[first..] {
                    piece.depth = 0;
                }
            }
            triangles = cut;
        }
    }
    Ok(triangles)
}

/// Refine a curved face, also splitting where its certified bound misses
/// the budget (#232) while that stays within the refinement limits.
///
/// The face's bound is its worst triangle's and its worst trim lens's
/// together, so the triangles get what the trims, sampled before, leave of the
/// budget (#462). Trims that leave next to nothing have cost the budget by
/// themselves, and the triangles settle within the whole of it.
///
/// The certified splits are best effort, never a new refusal: if a pass that
/// makes them runs out of depth or vertices, or misses the budget at the
/// smaller target, everything it added is discarded.
/// The face is then refined to the whole budget, and failing that on the
/// midpoint and centroid checks alone, its bound reported as it is.
fn refine_curved_face(
    state: &mut CurvedMeshState<'_>,
    surface: Support<'_>,
    triangles: Vec<SurfaceTriangle>,
    next_local: u32,
    flip: bool,
    bound: &mut FaceBound<'_>,
) -> GeomResult<()> {
    let positions = state.mesh.positions.len();
    let indices = state.mesh.indices.len();
    let local = state.face_local_vertices;
    let records = *state.total_curved_records;
    let budget = state.chord_error;
    let before = (bound.interior, bound.unbounded);
    let left = budget - bound.trim;
    let shared = (left < budget && left > LEAST_INTERIOR * budget).then_some(left);
    for target in shared.into_iter().chain([budget]) {
        let pass = refine_pass(
            state,
            surface,
            triangles.clone(),
            next_local,
            flip,
            bound,
            Some(target),
        );
        // Splits stop at a face's vertex budget wherever they are then, so a
        // target the face cannot reach may leave it coarser than the whole
        // budget would.
        let short = target < budget && bound.interior + bound.trim > budget;
        if !(short || matches!(pass, Err(GeomError::BudgetExceeded { .. }))) {
            return pass;
        }
        (bound.interior, bound.unbounded) = before;
        state.mesh.positions.truncate(positions);
        state.mesh.indices.truncate(indices);
        state.face_local_vertices = local;
        *state.total_curved_records = records;
    }
    refine_pass(state, surface, triangles, next_local, flip, bound, None)
}

#[allow(clippy::too_many_arguments)]
fn refine_pass(
    state: &mut CurvedMeshState<'_>,
    surface: Support<'_>,
    mut triangles: Vec<SurfaceTriangle>,
    mut next_local: u32,
    flip: bool,
    bound: &mut FaceBound<'_>,
    certified: Option<Scalar>,
) -> GeomResult<()> {
    let interior = certified.unwrap_or(state.chord_error);
    let certified = certified.is_some();
    let mut midpoint_cache: HashMap<LocalEdgeKey, SurfaceVertex> = HashMap::new();
    loop {
        let mut requested_edges = HashSet::new();
        let mut self_masks = Vec::with_capacity(triangles.len());
        let mut centroid_failures = Vec::with_capacity(triangles.len());
        let mut pending = Vec::with_capacity(triangles.len());
        for triangle in triangles {
            if let Some(fan) = triangle.fan {
                // A fan is steered by its bound alone, which no measurement
                // exceeds: its far edge is split while the term along the
                // row could still bring the bound within the budget, and
                // its meridians are never split (#463).
                let mut self_mask = 0_u8;
                let limit = if certified {
                    CERTIFIED_DEPTH
                } else {
                    MAX_REFINEMENT_DEPTH - 1
                };
                let opposite = fan.opposite();
                if triangle.depth < limit && !triangle.boundary[opposite] {
                    if let Some(terms) = bound.fan(state.mesh, surface, &triangle)? {
                        if terms.along + terms.rest > interior && terms.rest < interior {
                            let (a, b) = triangle_edge(triangle.vertices, opposite);
                            requested_edges.insert(local_edge_key(a, b));
                            self_mask = 1 << opposite;
                        }
                    }
                }
                self_masks.push(self_mask);
                centroid_failures.push(false);
                pending.push(triangle);
                continue;
            }
            let (edge_errors, centroid_error) =
                curved_triangle_errors(state.mesh, surface, triangle.vertices)?;
            let mut self_mask = 0_u8;
            for (edge, &edge_error) in edge_errors.iter().enumerate() {
                if !triangle.boundary[edge] && edge_error > state.chord_error {
                    let (a, b) = triangle_edge(triangle.vertices, edge);
                    requested_edges.insert(local_edge_key(a, b));
                    self_mask |= 1 << edge;
                }
            }
            // The midpoint and centroid checks above are measurements. Where
            // the certified bound still misses the budget, split the longest
            // edge that may be split, while it is cheap: shallow, within the
            // face's vertex budget, and with the bound not dominated by a
            // corner's own offset, which splitting cannot reduce (#232).
            if certified
                && self_mask == 0
                && triangle.depth < CERTIFIED_DEPTH
                && state.face_local_vertices < CERTIFIED_FACE_VERTICES
            {
                if let Some(certified) = bound.triangle_bound(state.mesh, surface, &triangle)? {
                    if certified > interior {
                        if let Some(edge) = bound.widest_free_edge(&triangle, interior) {
                            let (a, b) = triangle_edge(triangle.vertices, edge);
                            requested_edges.insert(local_edge_key(a, b));
                            self_mask |= 1 << edge;
                        }
                    }
                }
            }
            self_masks.push(self_mask);
            centroid_failures.push(centroid_error > state.chord_error);
            pending.push(triangle);
        }

        let mut changed = false;
        let mut next = Vec::with_capacity(pending.len().saturating_mul(2));
        for ((triangle, centroid_fails), self_mask) in
            pending.into_iter().zip(centroid_failures).zip(self_masks)
        {
            let mut mask = 0_u8;
            for edge in 0..3 {
                let (a, b) = triangle_edge(triangle.vertices, edge);
                if requested_edges.contains(&local_edge_key(a, b)) {
                    mask |= 1 << edge;
                }
            }
            debug_assert_eq!(mask & self_mask, self_mask);
            if mask == 0 && !centroid_fails {
                next.push(triangle);
                continue;
            }
            let limit = if certified {
                MAX_CERTIFIED_REFINEMENT_DEPTH
            } else {
                MAX_REFINEMENT_DEPTH
            };
            if triangle.depth >= limit {
                return Err(GeomError::BudgetExceeded {
                    resource: "curved-face refinement depth",
                });
            }
            changed = true;
            if let Some(fan) = triangle.fan {
                if mask != 1 << fan.opposite() {
                    return Err(GeomError::Degenerate(
                        "a curved face's refinement split a meridian into a pole".to_owned(),
                    ));
                }
                split_fan(
                    state,
                    surface,
                    triangle,
                    &mut midpoint_cache,
                    &mut next_local,
                    &mut next,
                )?;
            } else if mask == 0 {
                split_at_centroid(state, surface, triangle, &mut next_local, &mut next)?;
            } else {
                split_requested_edges(
                    state,
                    surface,
                    (triangle, midpoints(&triangle)),
                    mask,
                    &mut midpoint_cache,
                    &mut next_local,
                    &mut next,
                )?;
            }
        }

        if !changed {
            let triangle_count = next
                .iter()
                .filter(|triangle| {
                    let [a, b, c] = triangle.vertices.map(|vertex| vertex.mesh);
                    a != b && b != c && c != a
                })
                .count();
            let index_count = triangle_count
                .checked_mul(3)
                .ok_or(GeomError::BudgetExceeded {
                    resource: "mesh indices",
                })?;
            checked_output_len(
                state.mesh.indices.len(),
                index_count,
                MAX_MESH_INDICES,
                "mesh indices",
            )?;
            bound.triangles(state.mesh, surface, &next)?;
            for triangle in next {
                let [a, b, c] = triangle.vertices.map(|vertex| vertex.mesh);
                if a == b || b == c || c == a {
                    continue;
                }
                if flip {
                    state.mesh.indices.extend([a, c, b]);
                } else {
                    state.mesh.indices.extend([a, b, c]);
                }
            }
            return Ok(());
        }
        triangles = next;
    }
}

fn split_at_centroid(
    state: &mut CurvedMeshState<'_>,
    surface: Support<'_>,
    triangle: SurfaceTriangle,
    next_local: &mut u32,
    out: &mut Vec<SurfaceTriangle>,
) -> GeomResult<()> {
    let [a, b, c] = triangle.vertices;
    let uv = (a.uv + b.uv + c.uv) / 3.0;
    state.reserve_face_vertices(1)?;
    let exact = surface.evaluate(uv.x, uv.y)?;
    let center = SurfaceVertex {
        uv,
        mesh: state.push_face_position(exact)?,
        local: take_local_vertex(next_local)?,
    };
    let depth = triangle.depth + 1;
    out.extend([
        SurfaceTriangle {
            vertices: [a, b, center],
            boundary: [triangle.boundary[0], false, false],
            depth,
            fan: None,
        },
        SurfaceTriangle {
            vertices: [b, c, center],
            boundary: [triangle.boundary[1], false, false],
            depth,
            fan: None,
        },
        SurfaceTriangle {
            vertices: [c, a, center],
            boundary: [triangle.boundary[2], false, false],
            depth,
            fan: None,
        },
    ]);
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn split_requested_edges(
    state: &mut CurvedMeshState<'_>,
    surface: Support<'_>,
    (triangle, at): (SurfaceTriangle, [Point2; 3]),
    mask: u8,
    cache: &mut HashMap<LocalEdgeKey, SurfaceVertex>,
    next_local: &mut u32,
    out: &mut Vec<SurfaceTriangle>,
) -> GeomResult<()> {
    let [a, b, c] = triangle.vertices;
    let [e0, e1, e2] = triangle.boundary;
    let m0 = if mask & 1 != 0 {
        Some(edge_vertex(
            state,
            surface,
            (a, b, at[0]),
            cache,
            next_local,
        )?)
    } else {
        None
    };
    let m1 = if mask & 2 != 0 {
        Some(edge_vertex(
            state,
            surface,
            (b, c, at[1]),
            cache,
            next_local,
        )?)
    } else {
        None
    };
    let m2 = if mask & 4 != 0 {
        Some(edge_vertex(
            state,
            surface,
            (c, a, at[2]),
            cache,
            next_local,
        )?)
    } else {
        None
    };
    let depth = triangle.depth + 1;
    let triangle = |vertices, boundary| SurfaceTriangle {
        vertices,
        boundary,
        depth,
        fan: None,
    };
    match mask {
        1 => {
            let m0 = m0.unwrap();
            out.extend([
                triangle([a, m0, c], [e0, false, e2]),
                triangle([m0, b, c], [e0, e1, false]),
            ]);
        }
        2 => {
            let m1 = m1.unwrap();
            out.extend([
                triangle([b, m1, a], [e1, false, e0]),
                triangle([m1, c, a], [e1, e2, false]),
            ]);
        }
        4 => {
            let m2 = m2.unwrap();
            out.extend([
                triangle([c, m2, b], [e2, false, e1]),
                triangle([m2, a, b], [e2, e0, false]),
            ]);
        }
        3 => {
            let (m0, m1) = (m0.unwrap(), m1.unwrap());
            out.extend([
                triangle([m0, b, m1], [e0, e1, false]),
                triangle([a, m0, m1], [e0, false, false]),
                triangle([a, m1, c], [false, e1, e2]),
            ]);
        }
        6 => {
            let (m1, m2) = (m1.unwrap(), m2.unwrap());
            out.extend([
                triangle([m1, c, m2], [e1, e2, false]),
                triangle([b, m1, m2], [e1, false, false]),
                triangle([b, m2, a], [false, e2, e0]),
            ]);
        }
        5 => {
            let (m2, m0) = (m2.unwrap(), m0.unwrap());
            out.extend([
                triangle([m2, a, m0], [e2, e0, false]),
                triangle([c, m2, m0], [e2, false, false]),
                triangle([c, m0, b], [false, e0, e1]),
            ]);
        }
        7 => {
            let (m0, m1, m2) = (m0.unwrap(), m1.unwrap(), m2.unwrap());
            out.extend([
                triangle([a, m0, m2], [e0, false, e2]),
                triangle([m0, b, m1], [e0, e1, false]),
                triangle([m2, m1, c], [false, e1, e2]),
                triangle([m0, m1, m2], [false; 3]),
            ]);
        }
        _ => unreachable!("non-empty three-edge mask"),
    }
    Ok(())
}

fn triangle_edge(vertices: [SurfaceVertex; 3], edge: usize) -> (SurfaceVertex, SurfaceVertex) {
    match edge {
        0 => (vertices[0], vertices[1]),
        1 => (vertices[1], vertices[2]),
        2 => (vertices[2], vertices[0]),
        _ => unreachable!("triangle edge index"),
    }
}

fn local_edge_key(a: SurfaceVertex, b: SurfaceVertex) -> LocalEdgeKey {
    sorted_local_edge(a.local, b.local)
}

fn sorted_local_edge(a: u32, b: u32) -> LocalEdgeKey {
    if a <= b {
        (a, b)
    } else {
        (b, a)
    }
}

fn take_local_vertex(next: &mut u32) -> GeomResult<u32> {
    let current = *next;
    *next = next.checked_add(1).ok_or(GeomError::BudgetExceeded {
        resource: "curved-face local vertices",
    })?;
    Ok(current)
}

pub(crate) fn surface_periods(
    surface: &axiolid_surface::Surface,
) -> (Option<Scalar>, Option<Scalar>) {
    let tau = core::f64::consts::TAU;
    match surface {
        axiolid_surface::Surface::Cylinder(_)
        | axiolid_surface::Surface::EllipticalCylinder(_)
        | axiolid_surface::Surface::Cone(_)
        | axiolid_surface::Surface::Sphere(_) => (Some(tau), None),
        axiolid_surface::Surface::Torus(_) => (Some(tau), Some(tau)),
        _ => (None, None),
    }
}

fn parameter_chart_center(points: &[Point2]) -> Option<Point2> {
    let first = *points.first()?;
    let mut min = first;
    let mut max = first;
    for &point in &points[1..] {
        min.x = min.x.min(point.x);
        min.y = min.y.min(point.y);
        max.x = max.x.max(point.x);
        max.y = max.y.max(point.y);
    }
    Some((min + max) * 0.5)
}

fn unwrap_parameter_ring(
    surface: Support<'_>,
    ring: &mut [Point2],
    outer_anchor: Option<Point2>,
) -> GeomResult<()> {
    let Some(first) = ring.first().copied() else {
        return Err(GeomError::Degenerate(
            "curved trim ring is empty".to_owned(),
        ));
    };
    let (u_period, v_period) = surface.periods();
    if let Some(anchor) = outer_anchor {
        let aligned = Point2::new(
            localized_parameter(anchor.x, first.x, u_period),
            localized_parameter(anchor.y, first.y, v_period),
        );
        let shift = aligned - first;
        for point in ring.iter_mut() {
            *point += shift;
        }
    }
    for index in 1..ring.len() {
        ring[index] = Point2::new(
            localized_parameter(ring[index - 1].x, ring[index].x, u_period),
            localized_parameter(ring[index - 1].y, ring[index].y, v_period),
        );
        if !(ring[index].x.is_finite() && ring[index].y.is_finite()) {
            return Err(GeomError::InvalidInput(
                "periodic trim chart produced a non-finite parameter".to_owned(),
            ));
        }
    }
    Ok(())
}

fn localized_parameter(base: Scalar, value: Scalar, period: Option<Scalar>) -> Scalar {
    let Some(period) = period else {
        return value;
    };
    let mut offset = (value - base + period * 0.5).rem_euclid(period) - period * 0.5;
    // Exactly antipodal parameters have two equally short arcs. Choose the
    // same local chart after reversing an edge.
    if (offset + period * 0.5).abs() <= Scalar::EPSILON * period * 4.0 && value > base {
        offset = period * 0.5;
    }
    base + offset
}

fn curved_triangle_errors(
    mesh: &TriMesh,
    surface: Support<'_>,
    vertices: [SurfaceVertex; 3],
) -> GeomResult<([Scalar; 3], Scalar)> {
    let mut edge_errors = [0.0; 3];
    for (edge, edge_error) in edge_errors.iter_mut().enumerate() {
        let (a, b) = triangle_edge(vertices, edge);
        let uv = (a.uv + b.uv) * 0.5;
        let exact = surface.evaluate(uv.x, uv.y)?;
        let chord = (mesh.positions[a.mesh as usize] + mesh.positions[b.mesh as usize]) * 0.5;
        *edge_error = (exact - chord).length();
        if !edge_error.is_finite() {
            return Err(GeomError::Degenerate(
                "curved-face edge error is non-finite".to_owned(),
            ));
        }
    }

    let uv = (vertices[0].uv + vertices[1].uv + vertices[2].uv) / 3.0;
    let exact = surface.evaluate(uv.x, uv.y)?;
    let linear = (mesh.positions[vertices[0].mesh as usize]
        + mesh.positions[vertices[1].mesh as usize]
        + mesh.positions[vertices[2].mesh as usize])
        / 3.0;
    let centroid_error = (exact - linear).length();
    if !centroid_error.is_finite() {
        return Err(GeomError::Degenerate(
            "curved-face centroid error is non-finite".to_owned(),
        ));
    }
    Ok((edge_errors, centroid_error))
}

/// [`edge_vertex`] at the middle of the edge's parameters.
fn refinement_midpoint(
    state: &mut CurvedMeshState<'_>,
    surface: Support<'_>,
    a: SurfaceVertex,
    b: SurfaceVertex,
    cache: &mut HashMap<LocalEdgeKey, SurfaceVertex>,
    next_local: &mut u32,
) -> GeomResult<SurfaceVertex> {
    let middle = (a.uv + b.uv) * 0.5;
    edge_vertex(state, surface, (a, b, middle), cache, next_local)
}

/// The parameter middles of a triangle's edges.
fn midpoints(triangle: &SurfaceTriangle) -> [Point2; 3] {
    [0, 1, 2].map(|edge| {
        let (a, b) = triangle_edge(triangle.vertices, edge);
        (a.uv + b.uv) * 0.5
    })
}

/// The vertex that splits the edge `a`-`b` at `uv`, one for both triangles
/// beside it.
fn edge_vertex(
    state: &mut CurvedMeshState<'_>,
    surface: Support<'_>,
    (a, b, uv): (SurfaceVertex, SurfaceVertex, Point2),
    cache: &mut HashMap<LocalEdgeKey, SurfaceVertex>,
    next_local: &mut u32,
) -> GeomResult<SurfaceVertex> {
    let exact = surface.evaluate(uv.x, uv.y)?;
    let key = local_edge_key(a, b);
    if let Some(existing) = cache.get(&key).copied() {
        let distance = (state.mesh.positions[existing.mesh as usize] - exact).length();
        if distance > state.chord_error {
            return Err(GeomError::Degenerate(format!(
                "face-local refined edge {key:?} disagrees by {distance}"
            )));
        }
        return Ok(SurfaceVertex {
            uv,
            mesh: existing.mesh,
            local: existing.local,
        });
    }

    state.reserve_face_vertices(1)?;
    let vertex = SurfaceVertex {
        uv,
        mesh: state.push_face_position(exact)?,
        local: take_local_vertex(next_local)?,
    };
    cache.insert(key, vertex);
    Ok(vertex)
}

/// The surface family's name, for a report.
pub(crate) fn surface_family(surface: &axiolid_surface::Surface) -> &'static str {
    match surface {
        axiolid_surface::Surface::Plane(_) => "plane",
        axiolid_surface::Surface::Cylinder(_) => "cylinder",
        axiolid_surface::Surface::EllipticalCylinder(_) => "elliptical cylinder",
        axiolid_surface::Surface::Cone(_) => "cone",
        axiolid_surface::Surface::Sphere(_) => "sphere",
        axiolid_surface::Surface::Torus(_) => "torus",
        axiolid_surface::Surface::BSpline(_) => "B-spline surface",
        _ => "surface",
    }
}

/// A planar face's bound, when every edge is straight (#232): how far the
/// mesh vertices its triangles use lie off the declared plane and, on top,
/// off the segments between the topology's vertices, which bound the exact
/// face. They are not the topology's own positions where another face made
/// them first: a sampled edge's interior samples (#336), and an end that a
/// curved face's pcurve placed within its slack of the vertex (#453).
fn planar_face_bound(
    ctx: &FaceContext<'_>,
    face: &axiolid_topology::Face<Support<'_>>,
    support: Option<&axiolid_surface::Surface>,
    cache: &EdgeSamples,
    welded: &std::collections::HashMap<axiolid_topology::VertexId, u32>,
    positions: &[Vec3],
) -> GeomResult<DeviationBound> {
    let mut off_plane: Scalar = 0.0;
    let mut off_edge: Scalar = 0.0;
    let plane = match support {
        Some(axiolid_surface::Surface::Plane(plane)) => {
            let normal = plane.frame.x.cross(plane.frame.y).normalize_or_zero();
            (normal != Vec3::ZERO).then_some((plane.frame.origin, normal))
        }
        _ => None,
    };
    for bound in &face.bounds {
        let wire = ctx
            .brep
            .loops()
            .get(bound.loop_id.index())
            .ok_or_else(|| GeomError::InvalidInput("loop missing".to_owned()))?;
        for use_ in &wire.edges {
            let edge = ctx
                .brep
                .edges()
                .get(use_.edge.index())
                .ok_or_else(|| GeomError::InvalidInput("edge missing".to_owned()))?;
            let straight = edge.curve.is_none_or(inversion::straight_curve);
            if !straight {
                return Ok(DeviationBound::Unbounded(
                    "planar face with a curved edge, chorded vertex to vertex",
                ));
            }
            let position = |vertex: axiolid_topology::VertexId| -> GeomResult<Vec3> {
                Ok(ctx
                    .brep
                    .vertices()
                    .get(vertex.index())
                    .ok_or_else(|| GeomError::InvalidInput("vertex missing".to_owned()))?
                    .position)
            };
            let (start, end) = (position(edge.start)?, position(edge.end)?);
            let interior: Vec<Vec3> = match cache.get(&use_.edge) {
                Some(shared) => shared
                    .indices
                    .get(1..shared.indices.len().saturating_sub(1))
                    .into_iter()
                    .flatten()
                    .map(|&index| {
                        positions.get(index as usize).copied().ok_or_else(|| {
                            GeomError::InvalidInput("edge sample missing".to_owned())
                        })
                    })
                    .collect::<GeomResult<_>>()?,
                None => Vec::new(),
            };
            // A vertex no face has made yet is made where the topology says.
            let placed = |vertex, position| {
                welded
                    .get(&vertex)
                    .and_then(|&index: &u32| positions.get(index as usize).copied())
                    .unwrap_or(position)
            };
            let used = [placed(edge.start, start), placed(edge.end, end)];
            // An end made where the topology says is on its edge, whatever the
            // distance from its own segment rounds to (#519).
            for (&made, authored) in used.iter().zip([start, end]) {
                if made != authored {
                    off_edge = off_edge.max(segment_distance(made, start, end));
                }
            }
            for &sample in &interior {
                off_edge = off_edge.max(segment_distance(sample, start, end));
            }
            if let Some((origin, normal)) = plane {
                for point in used.into_iter().chain(interior) {
                    off_plane = off_plane.max((point - origin).dot(normal).abs());
                }
            }
        }
    }
    let bound = off_plane + off_edge;
    Ok(if bound == 0.0 {
        DeviationBound::Proven(0.0)
    } else {
        DeviationBound::Certified(bound * (1.0 + 1e-12))
    })
}

/// The distance of `point` from the segment `a`-`b`.
fn segment_distance(point: Vec3, a: Vec3, b: Vec3) -> Scalar {
    let along = b - a;
    let length = along.length_squared();
    let t = if length > 0.0 {
        ((point - a).dot(along) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (point - (a + along * t)).length()
}

/// The bound of one curved face, gathered while it is meshed (#232).
struct FaceBound<'s> {
    surface: Support<'s>,
    oracle: Option<SupportOracle<'s>>,
    /// The worst triangle bound: interpolation plus vertex offsets.
    interior: Scalar,
    /// The worst trim lens or pcurve gap term.
    trim: Scalar,
    /// The worst trim term the other way, mesh to surface (#492): a lens
    /// between a pcurve and its chord is crossed from either side within
    /// the same term; along an edge without a pcurve the term reaches the
    /// 3D chord, and the edge lies its chord bound further.
    trim_back: Scalar,
    /// How slow and how fast a B-spline surface leaves the point it ends in at
    /// the start and at the end of `v` ([`Self::leaving_poles`]).
    leaving: [Option<(Scalar, Scalar)>; 2],
    unbounded: Option<&'static str>,
}

impl<'s> FaceBound<'s> {
    fn new(surface: Support<'s>) -> Self {
        let oracle = SupportOracle::new(surface);
        let mut bound = Self {
            surface,
            unbounded: oracle
                .is_none()
                .then_some("curved face whose surface has no derivative bound"),
            oracle,
            interior: 0.0,
            trim: 0.0,
            trim_back: 0.0,
            leaving: [None, None],
        };
        bound.leaving = bound.leaving_poles();
        bound
    }

    /// Fold in a trim term, and what the edge lies beyond it when the mesh
    /// is measured against the surface.
    fn trimmed(&mut self, term: Scalar, edge: Scalar) {
        self.trim = self.trim.max(term);
        self.trim_back = self.trim_back.max(term + edge);
    }

    /// [`Self::finish`] for the other direction: how far a point of the
    /// face's triangles lies from the exact face.
    fn mesh_to_exact(&self) -> Option<Scalar> {
        self.unbounded
            .is_none()
            .then_some((self.interior + self.trim_back) * (1.0 + 1e-12))
    }

    fn unbounded(&mut self, reason: &'static str) {
        self.unbounded.get_or_insert(reason);
    }

    fn finish(&self) -> DeviationBound {
        match self.unbounded {
            Some(reason) => DeviationBound::Unbounded(reason),
            None => DeviationBound::Certified((self.interior + self.trim) * (1.0 + 1e-12)),
        }
    }

    /// `sqrt(|S_u|^2 + |S_v|^2)` over a box, the surface's Lipschitz bound
    /// in parameter distance.
    fn lipschitz(&self, lo: Point2, hi: Point2) -> Option<Scalar> {
        let b = self.oracle.as_ref()?.bounds((lo.x, hi.x), (lo.y, hi.y))?;
        Some((b.du * b.du + b.dv * b.dv).sqrt())
    }

    /// The lens terms of one pcurve sampled at the parameters `ts`, whose
    /// points are `params` (#413): a lens point is within `G d` of its chord.
    /// The samples' distance off the surface is the vertex offset the
    /// triangles' bound already carries.
    fn trim(&mut self, pcurve: &Pcurve<'_>, ts: &[Scalar], params: &[Point2]) {
        if self.unbounded.is_some() {
            return;
        }
        let curve = pcurve.curve;
        let breaks = axiolid_reference::bound::continuity_breaks2(curve, 1);
        for (span, ends) in ts.windows(2).zip(params.windows(2)) {
            let (a, b) = (ends[0], ends[1]);
            let Some(d) = chord_bound_across_breaks((curve, &breaks), (span[0], span[1]), (a, b))
            else {
                self.unbounded(no_chord_bound(curve));
                return;
            };
            if d == 0.0 {
                continue;
            }
            let grow = Point2::splat(d);
            let Some(g) = self.lipschitz(a.min(b) - grow, a.max(b) + grow) else {
                self.unbounded("surface has no derivative bound over a trim");
                return;
            };
            self.trimmed(g * d, 0.0);
        }
    }

    /// A gap between one pcurve's end and the next one's start.
    fn gap(&mut self, end: Point2, start: Point2, surface: Support<'_>) {
        if self.unbounded.is_some() || end == start {
            return;
        }
        let (u_period, v_period) = surface.periods();
        let near = Point2::new(
            localized_parameter(end.x, start.x, u_period),
            localized_parameter(end.y, start.y, v_period),
        );
        let gap = (near - end).length();
        if gap == 0.0 {
            return;
        }
        match self.lipschitz(end.min(near), end.max(near)) {
            Some(g) => self.trimmed(g * gap, 0.0),
            None => self.unbounded("surface has no derivative bound over a trim gap"),
        }
    }

    /// The final triangles of one face.
    fn triangles(
        &mut self,
        mesh: &TriMesh,
        surface: Support<'_>,
        triangles: &[SurfaceTriangle],
    ) -> GeomResult<()> {
        if self.unbounded.is_some() {
            return Ok(());
        }
        // Edges of the emitted triangles, for the dropped ones.
        let mut emitted: HashSet<(u32, u32)> = HashSet::new();
        for triangle in triangles {
            let [a, b, c] = triangle.vertices.map(|vertex| vertex.mesh);
            if a != b && b != c && c != a {
                for (x, y) in [(a, b), (b, c), (c, a)] {
                    emitted.insert(sorted_local_edge(x, y));
                }
            }
        }
        // Keyed by vertex AND parameters: a seam vertex has two occurrences.
        let mut offsets: HashMap<(u32, u64, u64), Scalar> = HashMap::new();
        for triangle in triangles {
            if triangle.fan.is_some() {
                let Some(terms) = self.fan(mesh, surface, triangle)? else {
                    self.unbounded("surface has no derivative bound over a triangle");
                    return Ok(());
                };
                self.interior = self.interior.max(terms.along + terms.rest);
                continue;
            }
            let [a, b, c] = triangle.vertices.map(|vertex| vertex.mesh);
            if a == b || b == c || c == a {
                let pair = if a == b { (b, c) } else { (a, b) };
                let covered = if pair.0 == pair.1 {
                    emitted.iter().any(|&(x, y)| x == pair.0 || y == pair.0)
                } else {
                    emitted.contains(&sorted_local_edge(pair.0, pair.1))
                };
                if !covered {
                    self.unbounded("a dropped degenerate triangle is not covered by the mesh");
                    return Ok(());
                }
            }
            let mut offset: Scalar = 0.0;
            for vertex in triangle.vertices {
                let key = (vertex.mesh, vertex.uv.x.to_bits(), vertex.uv.y.to_bits());
                let value = match offsets.get(&key) {
                    Some(&value) => value,
                    None => {
                        let exact = surface.evaluate(vertex.uv.x, vertex.uv.y)?;
                        let value = (mesh.positions[vertex.mesh as usize] - exact).length();
                        offsets.insert(key, value);
                        value
                    }
                };
                offset = offset.max(value);
            }
            let Some(interp) = self.interpolation(triangle.vertices.map(|vertex| vertex.uv)) else {
                self.unbounded("surface has no derivative bound over a triangle");
                return Ok(());
            };
            self.interior = self.interior.max(interp + offset);
        }
        Ok(())
    }

    /// The bound on `|S - L|` over one parameter triangle.
    fn interpolation(&self, uv: [Point2; 3]) -> Option<Scalar> {
        let lo = uv[0].min(uv[1]).min(uv[2]);
        let hi = uv[0].max(uv[1]).max(uv[2]);
        let b = self.oracle.as_ref()?.bounds((lo.x, hi.x), (lo.y, hi.y))?;
        let first = [(0, 1), (1, 2), (2, 0)]
            .iter()
            .map(|&(i, j)| {
                let d = uv[j] - uv[i];
                b.du * d.x.abs() + b.dv * d.y.abs()
            })
            .fold(0.0, Scalar::max);
        if !b.smooth {
            return Some(first);
        }
        // `2 B |d_u d_v| <= B (alpha d_u^2 + d_v^2 / alpha)` for any
        // `alpha > 0`: each choice is a bound, so a few are tried, centred
        // on the triangle's own aspect (a ruled cone's triangles are long
        // along the rulings, where `C = 0`).
        let extent = hi - lo;
        let aspect = if extent.x > 0.0 && extent.y > 0.0 {
            extent.y / extent.x
        } else {
            1.0
        };
        let mut best = first;
        for alpha in [
            1.0,
            aspect / 4.0,
            aspect / 2.0,
            aspect,
            2.0 * aspect,
            4.0 * aspect,
        ] {
            if !(alpha > 0.0 && alpha.is_finite()) {
                continue;
            }
            // Either coefficient set bounds the error on its own (they
            // differ only for a rational spline); the better one is kept.
            for [a2, b2, c2] in [b.interpolation, [b.duu, b.duv, b.dvv]] {
                let (su, sv) = ((a2 + b2 * alpha).sqrt(), (c2 + b2 / alpha).sqrt());
                let z = uv.map(|p| Point2::new((p.x - lo.x) * su, (p.y - lo.y) * sv));
                let radius = enclosing_radius(z);
                best = best.min(0.5 * radius * radius);
            }
        }
        Some(best)
    }

    /// The edge whose split narrows the triangle's bound, in the metric that is
    /// measured in: the widest one.
    ///
    /// A trim edge is not split. Where it is the widest, the bound of an obtuse
    /// triangle on it is its own and stays; an acute one's is larger, and comes
    /// down to it as the widest free edge is split, until that is half as long.
    /// It is not worth splitting where the trim edge misses `budget` alone.
    fn widest_free_edge(&self, triangle: &SurfaceTriangle, budget: Scalar) -> Option<usize> {
        let uv = triangle.vertices.map(|vertex| vertex.uv);
        let lo = uv[0].min(uv[1]).min(uv[2]);
        let hi = uv[0].max(uv[1]).max(uv[2]);
        let b = self.oracle.as_ref()?.bounds((lo.x, hi.x), (lo.y, hi.y))?;
        let [x, y, z] = b.interpolation;
        let width = |edge: usize| {
            let (p, q) = triangle_edge(triangle.vertices, edge);
            let d = q.uv - p.uv;
            x * d.x * d.x + 2.0 * y * (d.x * d.y).abs() + z * d.y * d.y
        };
        let widest = (0..3).max_by(|&i, &j| width(i).total_cmp(&width(j)))?;
        if !triangle.boundary[widest] {
            return Some(widest);
        }
        if 0.125 * width(widest) > budget {
            return None;
        }
        (0..3)
            .filter(|&edge| !triangle.boundary[edge] && width(edge) > 0.25 * width(widest))
            .max_by(|&i, &j| width(i).total_cmp(&width(j)))
    }

    /// One triangle's bound while the face is refined: interpolation plus
    /// its corners' distance off the surface, or a fan's [`Self::fan`]
    /// bound; `None` when unbounded.
    fn triangle_bound(
        &self,
        mesh: &TriMesh,
        surface: Support<'_>,
        triangle: &SurfaceTriangle,
    ) -> GeomResult<Option<Scalar>> {
        if self.unbounded.is_some() {
            return Ok(None);
        }
        if triangle.fan.is_some() {
            return Ok(self
                .fan(mesh, surface, triangle)?
                .map(|terms| terms.along + terms.rest));
        }
        let vertices = triangle.vertices;
        let mut offset: Scalar = 0.0;
        for vertex in vertices {
            let exact = surface.evaluate(vertex.uv.x, vertex.uv.y)?;
            offset = offset.max((mesh.positions[vertex.mesh as usize] - exact).length());
        }
        Ok(self
            .interpolation(vertices.map(|vertex| vertex.uv))
            .map(|interp| interp + offset))
    }
}

/// The part of the budget a trim's lens may take. The face's triangles have to
/// make do with the rest, over the whole face and not only beside the trim
/// that took it (#462).
const TRIM_SHARE: Scalar = 0.5;
/// The part of the budget the trims must leave for the triangles to be
/// refined to what is left (#462).
const LEAST_INTERIOR: Scalar = 0.125;
/// Refinement depth below which a triangle whose certified bound misses
/// the budget has its widest free edge split (#232); deeper ones are
/// accepted and their bound reported as it is.
const CERTIFIED_DEPTH: u8 = 24;
/// The depth guard of the pass that makes certified splits. Ear clipping
/// fans thin triangles out of a trim corner, and narrowing them by halving takes
/// more generations than the measurement checks ever asked for; the face's
/// vertex budget still bounds the work, and a pass that exhausts either is
/// discarded (see [`refine_curved_face`]).
const MAX_CERTIFIED_REFINEMENT_DEPTH: u8 = 40;
/// Vertices a face may reach before certified splits stop. Beyond it the
/// bound is reported as it stands rather than paid for: bounds can ask for many
/// times the triangles the measurement checks need. A ruling that pivots about a
/// rim a few hundredths as long as the one across takes 50,000 (#497).
const CERTIFIED_FACE_VERTICES: usize = 1 << 16;

/// Why a trim's chord has no certified bound, by its pcurve's family (#436).
/// The families with a closed form have one wherever they evaluate; a missing
/// one there is a curve that does not.
fn no_chord_bound(curve: &axiolid_curve::Curve2) -> &'static str {
    use axiolid_curve::Curve2;
    match curve {
        Curve2::BSpline(_) => {
            "trim along a B-spline pcurve with no chord bound: a weight that is not positive, or \
             data that is not finite"
        }
        Curve2::Intrinsic(_) => {
            "trim along an intrinsic pcurve with no chord bound: its curvature law has no \
             closed-form bound"
        }
        Curve2::Chain(_) => {
            "trim along an arc-length chain with no chord bound: a piece has no certified position"
        }
        Curve2::Implicit(_) => {
            "trim along an implicit pcurve with no chord bound: a cell of it cannot be enclosed"
        }
        Curve2::Lifted(_) => {
            "trim along a lifted pcurve with no chord bound: its space curve, or the surface it \
             is lifted to, has no bound there"
        }
        Curve2::QuadraticGraph(_) | Curve2::AngleGraph(_) => {
            "trim along a graph pcurve with no chord bound: a branch point of it lies on the trim"
        }
        _ => "trim along a pcurve with no chord bound: it does not evaluate there",
    }
}

/// Scales for u and v that make them about equally long on the surface:
/// the bounds of `|S_u|` and `|S_v|` over the trim's box, or unit scales
/// when the surface has none.
fn parameter_metric(surface: Support<'_>, uv: &[Point2]) -> (Scalar, Scalar) {
    let Some(oracle) = SupportOracle::new(surface) else {
        return (1.0, 1.0);
    };
    let lo = uv
        .iter()
        .fold(Point2::splat(Scalar::INFINITY), |m, p| m.min(*p));
    let hi = uv
        .iter()
        .fold(Point2::splat(Scalar::NEG_INFINITY), |m, p| m.max(*p));
    match oracle.bounds((lo.x, hi.x), (lo.y, hi.y)) {
        Some(b) if b.du > 0.0 && b.dv > 0.0 && b.du.is_finite() && b.dv.is_finite() => (b.du, b.dv),
        _ => (1.0, 1.0),
    }
}

/// Flip interior edges of a polygon triangulation until it is Delaunay in
/// the parameter plane (Lawson), never flipping a trim edge.
///
/// Putting skipped samples back fans thin triangles out of one corner;
/// slivers that long put their 3D triangles off the surface by more than
/// the surface itself bends, and leave the refinement nothing it can
/// split usefully (#232). A flip only replaces the diagonal of a convex
/// quad, so the triangles still tile the same polygon.
fn delaunay_flips(
    flat: &[[Scalar; 2]],
    mut indices: Vec<usize>,
    ring_edges: &HashSet<LocalEdgeKey>,
) -> Vec<usize> {
    let key = |a: usize, b: usize| sorted_local_edge(a as u32, b as u32);
    let orient = |a: usize, b: usize, c: usize| {
        let (pa, pb, pc) = (flat[a], flat[b], flat[c]);
        (pb[0] - pa[0]) * (pc[1] - pa[1]) - (pb[1] - pa[1]) * (pc[0] - pa[0])
    };
    let incircle = |a: usize, b: usize, c: usize, d: usize| {
        let row = |p: usize| {
            let (x, y) = (flat[p][0] - flat[d][0], flat[p][1] - flat[d][1]);
            [x, y, x * x + y * y]
        };
        let (ra, rb, rc) = (row(a), row(b), row(c));
        ra[0] * (rb[1] * rc[2] - rb[2] * rc[1]) - ra[1] * (rb[0] * rc[2] - rb[2] * rc[0])
            + ra[2] * (rb[0] * rc[1] - rb[1] * rc[0])
    };
    let triangles = indices.len() / 3;
    // A pass flips every edge that fails; Lawson's flips terminate, the
    // cap only guards against rounding cycling on cocircular points.
    for _ in 0..4 * triangles.max(1) {
        // Ordered by edge key: the visit order decides which of two
        // competing flips happens, so it must not depend on a hash seed.
        let mut owners: BTreeMap<LocalEdgeKey, Vec<(usize, usize)>> = BTreeMap::new();
        for t in 0..triangles {
            for e in 0..3 {
                let (a, b) = (indices[3 * t + e], indices[3 * t + (e + 1) % 3]);
                owners.entry(key(a, b)).or_default().push((t, e));
            }
        }
        let mut flipped = false;
        let mut touched = vec![false; triangles];
        for (edge, uses) in &owners {
            if uses.len() != 2 || ring_edges.contains(edge) {
                continue;
            }
            let ((t1, e1), (t2, e2)) = (uses[0], uses[1]);
            if touched[t1] || touched[t2] {
                continue;
            }
            let (a, b, c) = (
                indices[3 * t1 + e1],
                indices[3 * t1 + (e1 + 1) % 3],
                indices[3 * t1 + (e1 + 2) % 3],
            );
            let d = indices[3 * t2 + (e2 + 2) % 3];
            let side = orient(a, b, c);
            // A convex quad a, d, b, c: d across ab from c, and a, b on
            // opposite sides of cd.
            let convex = side * orient(a, b, d) < 0.0 && orient(c, d, a) * orient(c, d, b) < 0.0;
            if !convex || side * incircle(a, b, c, d) <= 0.0 {
                continue;
            }
            indices[3 * t1..3 * t1 + 3].copy_from_slice(&[a, d, c]);
            indices[3 * t2..3 * t2 + 3].copy_from_slice(&[d, b, c]);
            touched[t1] = true;
            touched[t2] = true;
            flipped = true;
        }
        if !flipped {
            break;
        }
    }
    indices
}

/// Radius of the smallest circle enclosing a triangle: half the longest
/// side when the triangle is right, obtuse or flat, else its circumradius.
fn enclosing_radius([a, b, c]: [Point2; 3]) -> Scalar {
    let (ab, bc, ca) = (
        (b - a).length_squared(),
        (c - b).length_squared(),
        (a - c).length_squared(),
    );
    let mut sides = [ab, bc, ca];
    sides.sort_by(Scalar::total_cmp);
    let [s0, s1, longest] = sides;
    if s0 + s1 <= longest {
        return 0.5 * longest.sqrt();
    }
    let twice_area = ((b - a).x * (c - a).y - (b - a).y * (c - a).x).abs();
    if twice_area <= 0.0 || twice_area.is_nan() {
        return 0.5 * longest.sqrt();
    }
    // R = |ab| |bc| |ca| / (4 area), never below half the longest side.
    ((ab * bc * ca).sqrt() / (2.0 * twice_area)).max(0.5 * longest.sqrt())
}

/// Whether the triangles' parameter area matches the trim polygon's, to a
/// relative `1e-9`.
fn covers_polygon(boundary: &CurvedBoundary, triangles: &[SurfaceTriangle]) -> bool {
    let signed = |ring: &[Point2]| -> Scalar {
        let n = ring.len();
        (0..n)
            .map(|i| {
                let (p, q) = (ring[i], ring[(i + 1) % n]);
                p.x * q.y - q.x * p.y
            })
            .sum::<Scalar>()
            * 0.5
    };
    let mut starts = vec![0];
    starts.extend_from_slice(&boundary.hole_starts);
    starts.push(boundary.uv.len());
    let mut polygon = 0.0;
    for (k, w) in starts.windows(2).enumerate() {
        let area = signed(&boundary.uv[w[0]..w[1]]).abs();
        polygon += if k == 0 { area } else { -area };
    }
    let covered: Scalar = triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.vertices.map(|vertex| vertex.uv);
            0.5 * ((b - a).x * (c - a).y - (b - a).y * (c - a).x).abs()
        })
        .sum();
    (covered - polygon).abs() <= 1e-9 * polygon.abs().max(covered)
}

#[cfg(test)]
mod tests {
    use super::*;
    use axiolid_core::{Frame3, Point3};
    use axiolid_curve::{Curve2, Polyline2};
    use axiolid_surface::{Cylinder, Plane, Surface};

    #[test]
    fn curved_edge_sampling_fails_closed_when_the_budget_cannot_meet_tolerance() {
        let trim = Curve2::Polyline(Polyline2 {
            points: vec![
                Point2::new(0.0, 0.0),
                Point2::new(core::f64::consts::TAU, 0.0),
            ],
            closed: false,
        });
        let surface = Surface::Cylinder(Cylinder {
            frame: Frame3 {
                origin: Point3::ZERO,
                x: Vec3::X,
                y: Vec3::Y,
                z: Vec3::Z,
            },
            radius: 2.0,
        });

        let pcurve = Pcurve {
            span: axiolid_reference::curve::domain2(&trim),
            curve: &trim,
            key: 0,
        };
        let error = edge_sample_count(&pcurve, Support::Surface(&surface), 1.0e-20)
            .expect_err("the boundary sampler must not return an unverified polyline");
        assert!(matches!(
            error,
            GeomError::BudgetExceeded {
                resource: "curved edge samples"
            }
        ));
    }

    #[test]
    fn adjacent_triangle_refinement_never_leaves_one_side_of_a_shared_edge() {
        let surface = Surface::Cylinder(Cylinder {
            frame: Frame3 {
                origin: Point3::ZERO,
                x: Vec3::X,
                y: Vec3::Y,
                z: Vec3::Z,
            },
            radius: 2.0,
        });
        let uv = [
            Point2::new(0.0, 0.0),
            Point2::new(0.01, 1.0),
            Point2::new(core::f64::consts::FRAC_PI_2, 0.0),
            Point2::new(0.02, 0.0),
        ];
        let mut mesh = TriMesh {
            positions: uv
                .iter()
                .map(|p| axiolid_reference::surface::evaluate(&surface, p.x, p.y).unwrap())
                .collect(),
            indices: Vec::new(),
            normals: None,
            attributes: Vec::new(),
        };
        let mut welded = WeldedVertices::new();
        let mut edge_samples = EdgeSamples::new();
        let mut total_curved_records = 4;
        let mut state = CurvedMeshState {
            mesh: &mut mesh,
            welded: &mut welded,
            edge_samples: &mut edge_samples,
            chord_error: 1.0e-3,
            endpoint_limit: 1.0e-3,
            face_local_vertices: 4,
            total_curved_records: &mut total_curved_records,
            new_welded: Vec::new(),
            new_edge_samples: Vec::new(),
        };
        let vertex = |index: u32| SurfaceVertex {
            uv: uv[index as usize],
            mesh: index,
            local: index,
        };
        let triangles = vec![
            SurfaceTriangle {
                vertices: [vertex(0), vertex(1), vertex(2)],
                boundary: [false; 3],
                depth: 0,
                fan: None,
            },
            SurfaceTriangle {
                vertices: [vertex(1), vertex(0), vertex(3)],
                boundary: [false; 3],
                depth: 0,
                fan: None,
            },
        ];

        let mut bound = FaceBound::new(Support::Surface(&surface));
        refine_curved_face(
            &mut state,
            Support::Surface(&surface),
            triangles,
            4,
            false,
            &mut bound,
        )
        .unwrap();

        let shared = (0_u32, 1_u32);
        let uses = state
            .mesh
            .indices
            .as_chunks::<3>()
            .0
            .iter()
            .flat_map(|triangle| {
                [
                    (triangle[0], triangle[1]),
                    (triangle[1], triangle[2]),
                    (triangle[2], triangle[0]),
                ]
            })
            .filter(|&(a, b)| (if a < b { (a, b) } else { (b, a) }) == shared)
            .count();
        assert_ne!(
            uses, 1,
            "a shared edge must be retained by both triangles or split by both"
        );

        let mut counts: HashMap<(u32, u32), usize> = HashMap::new();
        for triangle in state.mesh.indices.as_chunks::<3>().0 {
            for (a, b) in [
                (triangle[0], triangle[1]),
                (triangle[1], triangle[2]),
                (triangle[2], triangle[0]),
            ] {
                *counts.entry(sorted_local_edge(a, b)).or_default() += 1;
            }
        }
        let boundary = [
            (uv[1], uv[2]),
            (uv[2], uv[0]),
            (uv[0], uv[3]),
            (uv[3], uv[1]),
        ];
        let parameter = |index: u32| {
            let point = state.mesh.positions[index as usize];
            Point2::new(point.y.atan2(point.x), point.z)
        };
        let on_segment = |point: Point2, start: Point2, end: Point2| {
            let edge = end - start;
            let offset = point - start;
            let cross = edge.x * offset.y - edge.y * offset.x;
            cross.abs() <= 1.0e-8
                && offset.dot(edge) >= -1.0e-8
                && offset.dot(edge) <= edge.length_squared() + 1.0e-8
        };
        for ((a, b), count) in counts {
            if count == 1 {
                let (pa, pb) = (parameter(a), parameter(b));
                assert!(
                    boundary.iter().any(|&(start, end)| {
                        on_segment(pa, start, end) && on_segment(pb, start, end)
                    }),
                    "unpaired interior edge ({a}, {b}) at {pa:?}->{pb:?}"
                );
            } else {
                assert_eq!(count, 2, "non-manifold edge ({a}, {b})");
            }
        }
    }

    #[test]
    fn refinement_midpoints_are_cached_only_within_one_face() {
        let frame = Frame3 {
            origin: Point3::ZERO,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        let cylinder = Surface::Cylinder(Cylinder { frame, radius: 2.0 });
        let plane = Surface::Plane(Plane { frame });
        let mut mesh = TriMesh {
            positions: vec![Point3::ZERO, Point3::new(1.0, 1.0, 1.0)],
            indices: Vec::new(),
            normals: None,
            attributes: Vec::new(),
        };
        let mut welded = WeldedVertices::new();
        let mut edge_samples = EdgeSamples::new();
        let mut total_curved_records = 2;
        let mut state = CurvedMeshState {
            mesh: &mut mesh,
            welded: &mut welded,
            edge_samples: &mut edge_samples,
            chord_error: 1.0e-3,
            endpoint_limit: 1.0e-3,
            face_local_vertices: 2,
            total_curved_records: &mut total_curved_records,
            new_welded: Vec::new(),
            new_edge_samples: Vec::new(),
        };
        let a = SurfaceVertex {
            uv: Point2::new(0.0, 0.0),
            mesh: 0,
            local: 0,
        };
        let b = SurfaceVertex {
            uv: Point2::new(core::f64::consts::FRAC_PI_2, 1.0),
            mesh: 1,
            local: 1,
        };
        let mut first_face_cache = HashMap::new();
        let mut first_next = 2;
        let first = refinement_midpoint(
            &mut state,
            Support::Surface(&cylinder),
            a,
            b,
            &mut first_face_cache,
            &mut first_next,
        )
        .unwrap();
        let mut second_face_cache = HashMap::new();
        state.face_local_vertices = 2;
        let mut second_next = 2;
        let second = refinement_midpoint(
            &mut state,
            Support::Surface(&plane),
            a,
            b,
            &mut second_face_cache,
            &mut second_next,
        )
        .unwrap();

        assert_ne!(first.mesh, second.mesh);
        assert!(
            (state.mesh.positions[first.mesh as usize]
                - state.mesh.positions[second.mesh as usize])
                .length()
                > 0.1
        );
    }

    #[test]
    fn the_enclosing_circle_of_an_acute_triangle_is_its_circumcircle() {
        let s = 3.0_f64.sqrt();
        let equilateral = [
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 0.0),
            Point2::new(1.0, s),
        ];
        assert!((enclosing_radius(equilateral) - 2.0 / s).abs() < 1e-12);
        let obtuse = [
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 0.0),
            Point2::new(1.0, 0.1),
        ];
        assert!((enclosing_radius(obtuse) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn a_chord_bound_across_a_corner_reaches_the_corner() {
        let corner = Curve2::Polyline(Polyline2 {
            points: vec![
                Point2::new(0.0, 0.0),
                Point2::new(1.0, 0.0),
                Point2::new(1.0, 1.0),
            ],
            closed: false,
        });
        let ends = (Point2::new(0.5, 0.0), Point2::new(1.0, 0.5));
        let bound = chord_bound_across_breaks((&corner, &[1.0]), (0.5, 1.5), ends).unwrap();
        // The corner is 0.5 / sqrt 2 off the chord.
        assert!((bound - 0.5 / 2.0_f64.sqrt()).abs() < 1e-12, "{bound}");
        // Walked backwards it is the same span.
        let back =
            chord_bound_across_breaks((&corner, &[1.0]), (1.5, 0.5), (ends.1, ends.0)).unwrap();
        assert!((back - bound).abs() < 1e-12, "{back}");
    }

    #[test]
    fn a_pcurve_family_with_no_chord_bound_leaves_the_trim_unbounded_by_name() {
        let surface = Surface::Plane(Plane {
            frame: Frame3 {
                origin: Point3::ZERO,
                x: Vec3::X,
                y: Vec3::Y,
                z: Vec3::Z,
            },
        });
        // A spline with a weight of no sign has no chord bound.
        let spiral = Curve2::BSpline(axiolid_curve::BSplineCurve {
            degree: 2,
            control_points: vec![
                Point2::new(0.0, 0.0),
                Point2::new(0.5, 0.5),
                Point2::new(1.0, 0.0),
            ],
            knots: vec![0.0, 1.0],
            multiplicities: vec![3, 3],
            weights: Some(vec![1.0, -1.0, 1.0]),
            closed: false,
            self_intersect: None,
            knot_spec: axiolid_curve::KnotSpec::Unspecified,
        });
        assert_eq!(
            axiolid_reference::bound::chord_bound2(&spiral, 0.0, 0.5),
            None
        );
        let pcurve = Pcurve {
            span: axiolid_reference::curve::domain2(&spiral),
            curve: &spiral,
            key: 0,
        };
        let mut bound = FaceBound::new(Support::Surface(&surface));
        let params = [Point2::new(0.0, 0.0), Point2::new(0.5, 0.1)];
        bound.trim(&pcurve, &[0.0, 0.5], &params);
        let DeviationBound::Unbounded(reason) = bound.finish() else {
            panic!("{:?}", bound.finish());
        };
        assert!(reason.contains("B-spline pcurve"), "{reason}");
    }

    #[test]
    fn a_chord_bound_across_a_hairpin_reaches_the_corner_past_the_chord() {
        // Out to x = 1 and back: the corner projects past the chord's end at
        // x = 0.7, 0.3 away, not onto it.
        let hairpin = Curve2::Polyline(Polyline2 {
            points: vec![
                Point2::new(0.0, 0.0),
                Point2::new(1.0, 0.0),
                Point2::new(0.5, 0.0),
            ],
            closed: false,
        });
        let ends = (Point2::new(0.2, 0.0), Point2::new(0.7, 0.0));
        let bound = chord_bound_across_breaks((&hairpin, &[1.0]), (0.2, 1.6), ends).unwrap();
        assert!((bound - 0.3).abs() < 1e-12, "{bound}");
    }

    #[test]
    fn a_chord_bound_across_a_spline_knot_adds_its_pieces() {
        // Two quadratic arcs meeting in a corner at the knot 0.5.
        let spline = Curve2::BSpline(axiolid_curve::BSplineCurve {
            degree: 2,
            control_points: vec![
                Point2::new(0.0, 0.0),
                Point2::new(0.25, 0.5),
                Point2::new(0.5, 0.0),
                Point2::new(0.75, -0.5),
                Point2::new(1.0, 0.0),
            ],
            knots: vec![0.0, 0.5, 1.0],
            multiplicities: vec![3, 2, 3],
            weights: None,
            closed: false,
            self_intersect: None,
            knot_spec: axiolid_curve::KnotSpec::Unspecified,
        });
        let at = |t| axiolid_reference::curve::evaluate2(&spline, t).unwrap();
        let (a, corner, b) = (at(0.2), at(0.5), at(0.9));
        let bound = chord_bound_across_breaks((&spline, &[0.5]), (0.2, 0.9), (a, b)).unwrap();
        let piece = |t0, t1| axiolid_reference::bound::chord_bound2(&spline, t0, t1).unwrap();
        let worst = piece(0.2, 0.5).max(piece(0.5, 0.9));
        let along = b - a;
        let off =
            (corner - (a + along * ((corner - a).dot(along) / along.length_squared()))).length();
        assert!(worst > 0.0 && off > 0.0);
        assert!(
            (bound - (worst + off)).abs() < 1e-12,
            "{bound} against {worst} + {off}"
        );
    }

    /// A seam vertex shared from the face across sits off this face's
    /// surface; that offset is part of the bound, since interpolation
    /// cannot reach it.
    #[test]
    fn a_vertex_off_its_surface_widens_the_triangle_bound() {
        let surface = Surface::Cylinder(Cylinder {
            frame: Frame3 {
                origin: Point3::ZERO,
                x: Vec3::X,
                y: Vec3::Y,
                z: Vec3::Z,
            },
            radius: 2.0,
        });
        let uv = [
            Point2::new(0.0, 0.0),
            Point2::new(0.01, 0.0),
            Point2::new(0.0, 0.01),
        ];
        let mut positions: Vec<Vec3> = uv
            .iter()
            .map(|p| axiolid_reference::surface::evaluate(&surface, p.x, p.y).unwrap())
            .collect();
        positions[1] += Vec3::new(0.0, 0.0, 0.01);
        let mesh = TriMesh {
            positions,
            indices: vec![0, 1, 2],
            normals: None,
            attributes: Vec::new(),
        };
        let vertex = |i: u32| SurfaceVertex {
            uv: uv[i as usize],
            mesh: i,
            local: i,
        };
        let triangle = SurfaceTriangle {
            vertices: [vertex(0), vertex(1), vertex(2)],
            boundary: [false; 3],
            depth: 0,
            fan: None,
        };
        let mut bound = FaceBound::new(Support::Surface(&surface));
        bound
            .triangles(&mesh, Support::Surface(&surface), &[triangle])
            .unwrap();
        assert!(bound.interior >= 0.01, "{}", bound.interior);
        assert!(bound.interior < 0.0101, "{}", bound.interior);
    }

    #[test]
    fn grid_rejects_bow_tie() {
        let uv = vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 1.0),
            Point2::new(1.0, 0.0),
            Point2::new(0.0, 1.0),
        ];
        let b = CurvedBoundary {
            uv,
            shared: vec![0; 4],
            hole_starts: vec![],
            winding_reversed: false,
        };

        assert!(recognise_grid(&b, false).is_none());
    }

    #[test]
    fn curved_rings_require_one_complete_outer() {
        assert!(validate_curved_rings(&[(0, 2, true, false)]).is_err());
        assert!(validate_curved_rings(&[(0, 3, false, false)]).is_err());
        assert!(validate_curved_rings(&[(0, 3, true, false), (3, 6, true, false)]).is_err());
        assert_eq!(
            validate_curved_rings(&[(0, 3, false, false), (3, 6, true, true)]),
            Ok(1)
        );
    }

    #[test]
    fn curved_face_failure_rolls_back_partial_output() {
        let mut mesh = TriMesh {
            positions: vec![Point3::new(1.0, 2.0, 3.0)],
            indices: vec![0],
            normals: None,
            attributes: Vec::new(),
        };
        let before_positions = mesh.positions.clone();
        let before_indices = mesh.indices.clone();
        let mut welded = WeldedVertices::new();
        let mut edge_samples = EdgeSamples::new();
        let mut records = 7;
        let result = with_curved_face_transaction(
            &mut mesh,
            &mut welded,
            &mut edge_samples,
            &mut records,
            (1.0e-3, 1.0e-3),
            |state| {
                state.reserve_face_vertices(1)?;
                state.push_face_position(Point3::new(4.0, 5.0, 6.0))?;
                state.mesh.indices.push(1);
                Err(GeomError::BudgetExceeded {
                    resource: "mesh positions",
                })
            },
        );
        assert!(result.is_err());
        assert_eq!(mesh.positions, before_positions);
        assert_eq!(mesh.indices, before_indices);
        assert_eq!(records, 7);
    }

    #[test]
    fn mesh_growth_is_checked_before_mutation() {
        let positions = checked_output_len(
            MAX_MESH_POSITIONS - 1,
            1,
            MAX_MESH_POSITIONS,
            "mesh positions",
        )
        .unwrap();
        assert_eq!(positions, MAX_MESH_POSITIONS);
        assert!(
            checked_output_len(MAX_MESH_POSITIONS, 1, MAX_MESH_POSITIONS, "mesh positions")
                .is_err()
        );
        assert!(checked_output_len(MAX_MESH_INDICES, 3, MAX_MESH_INDICES, "mesh indices").is_err());
        assert!(checked_output_len(usize::MAX, 1, usize::MAX, "mesh indices").is_err());
        let mut output = vec![7_u32];
        assert!(extend_output(&mut output, &[8], 1, "mesh indices").is_err());
        assert_eq!(output, vec![7]);
    }

    #[test]
    fn expanded_tessellation_work_is_bounded_transactionally() {
        let mut total = MAX_BREP_EDGE_USES - 1;
        consume_tessellation_work(&mut total, 1).expect("the exact budget is admitted");
        assert_eq!(total, MAX_BREP_EDGE_USES);
        let error = consume_tessellation_work(&mut total, 1)
            .expect_err("expanded shell references must not exceed the budget");
        assert!(matches!(
            error,
            GeomError::BudgetExceeded {
                resource: "expanded B-rep tessellation work"
            }
        ));
        assert_eq!(total, MAX_BREP_EDGE_USES);
    }

    #[test]
    fn curved_face_vertex_budget_ignores_prior_faces_and_bounds_local_work() {
        let mut mesh = TriMesh {
            positions: vec![Point3::ZERO; MAX_CURVED_FACE_VERTICES + 1],
            indices: Vec::new(),
            normals: None,
            attributes: Vec::new(),
        };
        let mut welded = WeldedVertices::new();
        let mut edge_samples = EdgeSamples::new();
        let mut total_curved_records = 0;
        let mut state = CurvedMeshState {
            mesh: &mut mesh,
            welded: &mut welded,
            edge_samples: &mut edge_samples,
            chord_error: 1.0e-3,
            endpoint_limit: 1.0e-3,
            face_local_vertices: 0,
            total_curved_records: &mut total_curved_records,
            new_welded: Vec::new(),
            new_edge_samples: Vec::new(),
        };
        state
            .reserve_face_vertices(1)
            .expect("prior shell geometry must not consume this face's budget");
        let error = state
            .reserve_face_vertices(MAX_CURVED_FACE_VERTICES)
            .expect_err("boundary plus refinement work must share one face-local budget");
        assert!(matches!(
            error,
            GeomError::BudgetExceeded {
                resource: "curved-face local vertices"
            }
        ));

        state.face_local_vertices = 0;
        *state.total_curved_records = MAX_TOTAL_CURVED_RECORDS;
        let error = state
            .reserve_face_vertices(1)
            .expect_err("curved-face records must also be bounded across the mesh");
        assert!(matches!(
            error,
            GeomError::BudgetExceeded {
                resource: "total curved-face records"
            }
        ));
        assert_eq!(*state.total_curved_records, MAX_TOTAL_CURVED_RECORDS);
    }

    #[test]
    fn an_elliptical_cylinder_is_periodic_in_u() {
        // The seam only closes if the u-period is known. A new surface that
        // falls into the catch-all arm silently reports (None, None), which
        // leaves the wall split open along its seam instead of wrapping.
        let frame = Frame3 {
            origin: Point3::ZERO,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        let surface = Surface::EllipticalCylinder(axiolid_surface::EllipticalCylinder {
            frame,
            semi_axis_x: 3.0,
            semi_axis_y: 1.0,
        });
        let (u, v) = surface_periods(&surface);
        assert_eq!(u, Some(core::f64::consts::TAU), "u must wrap");
        assert_eq!(v, None, "the axis direction does not wrap");
    }

    #[test]
    fn broken_topology_is_reported_before_a_mistyped_handle() {
        use axiolid_model::GeometryGraphBuilder;
        use axiolid_topology::{Face, FaceBound, Loop};
        let mut builder = GeometryGraphBuilder::default();
        let curve = builder
            .push_value(axiolid_curve::Curve3::Polyline(axiolid_curve::Polyline3 {
                points: vec![Point3::ZERO, Point3::new(1.0, 0.0, 0.0)],
                closed: false,
            }))
            .expect("curve node");
        let graph = builder.finish(vec![curve]).expect("graph");
        // A loop handle the B-rep below has no loop for.
        let mut other = BRep::<NodeId>::default();
        other.add_loop(Loop { edges: Vec::new() });
        let dangling = other.add_loop(Loop { edges: Vec::new() });
        // The face's support is a Curve3 node, not a Surface.
        let mut brep = BRep::<NodeId>::default();
        brep.add_face(Face {
            surface: Some(curve),
            bounds: vec![FaceBound {
                loop_id: dangling,
                orientation: Orientation::Forward,
                outer: true,
            }],
            orientation: Orientation::Forward,
        });
        let tolerance = axiolid_core::Tolerance::new(1e-9, 1e-9).expect("tolerance");
        let error = tessellate(&brep, &graph, tolerance, 0.1).expect_err("refused");
        assert!(
            matches!(&error, GeomError::InvalidInput(text)
                if text.starts_with("brep topology is not tessellable")),
            "{error:?}"
        );
    }
}
