//! Faces that reach a pole of their surface (#463, ADR 0112).
//!
//! A pole is a line of parameters, `v = v_pole`, that one point carries for
//! every `u`: a sphere's poles, a cone's apex, a revolution's profile on its
//! axis, a ruled surface's apex side ([`super::support::PoleKind`]). The
//! B-rep has no edge there (ADR 0059): the pole is a vertex, and a face's
//! loop leaves the pole line with a gap in parameters that is no gap on the
//! surface. A sphere or a revolution reaching its axis also needs a seam; a
//! trim that circles a pole with no seam edge stays as it was.
//!
//! **Rows.** Where two uses of a ring meet at a pole (both an end at it,
//! read from the use's pcurve by [`Support::is_pole`] or from the inverter
//! for a use without one), the ring gets a row of samples `(u_k, v_pole)`
//! between them, each carrying the pole vertex's mesh index, so the row's
//! segments are ring edges of no length on the surface (I1). The ring is cut
//! into chains at its pole junctions, each localised by continuity and,
//! where a use carries a pcurve, shifted by whole periods so its first
//! pcurve use keeps its parameters (I2). With one pole the row runs from the
//! chain's end back to its start; with several, every chain anchored, the
//! rows run as the pcurves place them, so between two poles the pcurves
//! name the side of the meridians the face covers (the far meridian of a
//! second half at `u + pi`, not back at `0`); two poles without that, on a
//! periodic `u`, joined by one seam whose samples the two chains use once
//! each way, are one full turn; two distinct meridians bound the side the loop has on
//! its left, where the face's flags say which way it runs (#500); anything else is
//! refused (P2). A row narrower than the
//! angular tolerance is no row, one wider than a period is invalid (P3). A
//! hole reaching a pole is a notch in the outer ring's row there and is cut
//! out of it ([`notch`], #501); one that is none is refused (P4) (I3). A row
//! copies the `u` of the
//! ring's one run of samples at one `v` spanning it (a rim), bit for bit,
//! so the face stays a lattice; otherwise it is uniform, no step above an
//! eighth of a period or the surface's bend along `u` allows (I4).
//!
//! **Fans.** A ring that is a rectangle with a pole row is meshed as a grid
//! ([`super::recognise_grid`], whose lattice may then be uneven), and each
//! cell of a pole row is one triangle into the pole, a [`Fan`], bounded over
//! the cell's whole parameter quad by the bilinear interpolation bound
//! ([`FaceBound::fan`]): second order, where the triangle bound is first
//! order at a pole. A fan is split only at the middle of its edge opposite
//! the pole, into two fans, while the term along the row is what keeps it
//! above the budget. A row whose cells' term across it and corner offsets
//! already miss the budget is demoted, all of it, to the nominal triangles
//! (I7). A ring that is no grid, or a demoted row, is meshed by the
//! clipper and bounded by the triangle bound, whose first-order term near a
//! pole needs fine triangles there and can leave the face above the budget
//! (I8).
//!
//! **B-spline surfaces.** One whose control points at an end of `v` are one
//! point ends in a pole there (#499); one that ends so along `u` is read with
//! its parameters exchanged ([`super::exchange`]). A trim that closes across a
//! collapsed edge this leaves, on a surface that ends in a point both ways, is
//! refused by name (P1).

use super::support::Support;
use super::view::ResolvedBRep;
use super::{
    inversion, localized_parameter, refinement_midpoint, surface_triangle, CurvedMeshState,
    FaceBound, FaceContext, Facing, GridPatch, LocalEdgeKey, LoopSense, SurfaceTriangle,
    SurfaceVertex, MAX_CURVED_EDGE_SEGMENTS,
};
use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Point2, Scalar, Tolerance, Vec3};
use axiolid_mesh::TriMesh;
use axiolid_surface::Surface;
use axiolid_topology::Orientation;
use std::collections::{HashMap, HashSet};

/// Whether a trim jumps from `end` to `start` across a collapsed edge of
/// `surface` that is no pole the tessellator closes: both are points where one
/// parameter does not move the point but not the same parameter point. Along
/// `u` that is read on supports without a [`support::PoleKind`] only; a
/// B-spline surface that ends in a point along `v` too, or whose pcurves could
/// not be exchanged ([`super::exchange`]), leaves one along `v`.
fn across_pole(support: Support<'_>, end: Point2, start: Point2) -> bool {
    // A surface relation without a pole kind has no poles of its own.
    let Some(surface) = support.atomic() else {
        return false;
    };
    let along_u = support.pole_kind().is_none();
    let still = |p: Point2| match axiolid_reference::surface::partials(surface, p.x, p.y) {
        Ok((du, dv)) => {
            let (du, dv) = (du.length(), dv.length());
            [along_u && du <= 1e-9 * (1.0 + dv), dv <= 1e-9 * (1.0 + du)]
        }
        Err(_) => [false, false],
    };
    let ([u0, v0], [u1, v1]) = (still(end), still(start));
    end != start && ((u0 && u1) || (v0 && v1))
}

/// P1: the refusal for a face [`across_pole`] names.
fn pole_refusal() -> GeomError {
    GeomError::UnsupportedInput {
        backend: crate::BACKEND_ID,
        operation: axiolid_contracts::Operation::Tessellation,
        input: "a curved B-rep face whose trim closes across a collapsed edge of a B-spline \
                surface that also ends in a point along its other parameter, or whose p-curves \
                cannot be read with their coordinates exchanged",
    }
}

/// One edge use's samples on a ring of a curved face, both ends included.
pub(super) struct UseSamples {
    pub(super) params: Vec<Point2>,
    pub(super) shared: Vec<u32>,
    /// Whether the use carries a pcurve, whose parameters are as authored.
    pub(super) pcurve: bool,
    /// Whether its first and its last sample are a pole of the surface.
    pub(super) at_pole: [bool; 2],
}

impl UseSamples {
    fn first(&self) -> Point2 {
        self.params[0]
    }

    fn last(&self) -> Point2 {
        self.params[self.params.len() - 1]
    }

    /// Move the use by the whole periods that bring `from`, one of its own
    /// parameters, nearest `to`.
    fn shift(&mut self, from: Point2, to: Point2, periods: (Option<Scalar>, Option<Scalar>)) {
        let shift = Point2::new(
            localized_parameter(to.x, from.x, periods.0),
            localized_parameter(to.y, from.y, periods.1),
        ) - from;
        for p in &mut self.params {
            *p += shift;
        }
    }
}

/// One ring's samples and their mesh vertices.
pub(super) struct Ring {
    pub(super) uv: Vec<Point2>,
    pub(super) shared: Vec<u32>,
    /// A hole that leaves a pole and comes back to it, both ends given and
    /// nothing between them: [`notch`] cuts it out of the outer ring.
    pub(super) open_at_pole: bool,
}

/// The uses between two pole junctions of a ring, in ring order.
struct Chain {
    uses: Vec<UseSamples>,
    /// Whether a use of it carries a pcurve: its position is then authored.
    anchored: bool,
}

impl Chain {
    fn first(&self) -> Point2 {
        self.uses[0].first()
    }

    fn last(&self) -> Point2 {
        self.uses[self.uses.len() - 1].last()
    }

    /// Localise the uses by continuity, from the first pcurve use, which
    /// keeps its parameters, or from the first use.
    fn localise(&mut self, periods: (Option<Scalar>, Option<Scalar>)) {
        let anchor = self.uses.iter().position(|u| u.pcurve).unwrap_or(0);
        for i in anchor + 1..self.uses.len() {
            let (from, to) = (self.uses[i].first(), self.uses[i - 1].last());
            self.uses[i].shift(from, to, periods);
        }
        for i in (0..anchor).rev() {
            let (from, to) = (self.uses[i].last(), self.uses[i + 1].first());
            self.uses[i].shift(from, to, periods);
        }
    }

    fn shift_by(&mut self, du: Scalar) {
        for use_ in &mut self.uses {
            for p in &mut use_.params {
                p.x += du;
            }
        }
    }
}

/// Whether two chains between the same two poles are one seam's samples
/// used once each way: the mesh indices of the second, the shared end of
/// each pair of its uses read once, are the first's reversed.
fn one_seam(first: &Chain, second: &Chain) -> bool {
    let indices = |chain: &Chain| {
        let mut out: Vec<u32> = Vec::new();
        for use_ in &chain.uses {
            for &index in &use_.shared {
                if out.last() != Some(&index) {
                    out.push(index);
                }
            }
        }
        out
    };
    let (mut a, b) = (indices(first), indices(second));
    a.reverse();
    a.len() >= 2 && a == b
}

/// P2: two or more poles without the pcurves that place the meridians
/// between them, and a loop that does not say it either: a reversed face's
/// whose B-rep walks its reversed loops one does not know which way, more than
/// two meridians, or two along each other.
fn sides_refusal() -> GeomError {
    GeomError::UnsupportedInput {
        backend: crate::BACKEND_ID,
        operation: axiolid_contracts::Operation::Tessellation,
        input: "a curved B-rep face between two poles whose edge uses carry no pcurves: the side \
                of its meridians it covers is not determined",
    }
}

/// One ring of a curved face from its uses' samples (#463, ADR 0112): each
/// use's samples but its last, and where two uses meet at a pole of the
/// surface, a row of samples along the pole line, all welded to the pole's
/// vertex. Gaps between uses that do not meet at a pole are bounded as
/// before.
///
/// The ring is cut into chains at its pole junctions, each localised by
/// continuity and anchored by its first pcurve use. With one pole the row
/// runs from the chain's end back to its start; with several, every chain
/// anchored, the rows run as the pcurves place them; two poles without
/// that, on a periodic `u`, close as one full turn where one seam joins them,
/// and else on the side of the two meridians the loop has on its left
/// ([`between_poles`], #500); anything else is refused (P2). A row wider than one period is invalid (P3). A hole
/// reaching a pole is left open there, for [`notch`].
pub(super) fn pole_ring(
    state: &mut CurvedMeshState<'_>,
    ctx: &FaceContext<'_>,
    surface: Support<'_>,
    bound: &mut FaceBound<'_>,
    uses: Vec<UseSamples>,
    RingRole {
        outer,
        anticlockwise,
    }: RingRole,
) -> GeomResult<Ring> {
    let count = uses.len();
    let junctions: Vec<bool> = (0..count)
        .map(|j| uses[j].at_pole[1] && uses[(j + 1) % count].at_pole[0])
        .collect();
    // A row runs along one `v`: a B-spline surface whose other edge ends in the same point has
    // its trim leave the pole line there.
    let ((_, _), (v0, v1)) = surface.open_domain();
    for j in 0..count {
        let (end, start) = (uses[j].last(), uses[(j + 1) % count].first());
        let slants = surface.pole_kind() == Some(super::support::PoleKind::Collapsed)
            && (end.y - start.y).abs() > 1e-6 * (v1 - v0);
        let refused = if junctions[j] {
            slants
        } else {
            across_pole(surface, end, start)
        };
        if refused {
            return Err(pole_refusal());
        }
    }
    let Some(first) = junctions.iter().position(|&pole| pole) else {
        let mut uv = Vec::new();
        let mut shared = Vec::new();
        for (j, use_) in uses.iter().enumerate() {
            bound.gap(use_.last(), uses[(j + 1) % count].first(), surface);
            let n = use_.params.len() - 1;
            uv.extend_from_slice(&use_.params[..n]);
            shared.extend_from_slice(&use_.shared[..n]);
        }
        return Ok(Ring {
            uv,
            shared,
            open_at_pole: false,
        });
    };
    // Chains in ring order, starting after the first pole junction.
    let mut chains: Vec<Chain> = Vec::new();
    let mut uses: Vec<Option<UseSamples>> = uses.into_iter().map(Some).collect();
    let mut current: Vec<UseSamples> = Vec::new();
    for k in 1..=count {
        let j = (first + k) % count;
        let use_ = uses[j].take().ok_or_else(|| {
            GeomError::Degenerate("a curved ring's use was taken twice".to_owned())
        })?;
        current.push(use_);
        if junctions[j] {
            let anchored = current.iter().any(|u| u.pcurve);
            chains.push(Chain {
                uses: core::mem::take(&mut current),
                anchored,
            });
        }
    }
    let periods = surface.periods();
    for chain in &mut chains {
        chain.localise(periods);
        for pair in chain.uses.windows(2) {
            bound.gap(pair[0].last(), pair[1].first(), surface);
        }
    }
    let k = chains.len();
    let angular = ctx.tolerance.angular();
    if !outer {
        // The outer ring's row runs along the pole, not this one's.
        let [chain] = chains.as_slice() else {
            return Err(hole_refusal());
        };
        if (chain.last().x - chain.first().x).abs() <= angular {
            return Err(hole_refusal());
        }
        let (mut uv, mut shared) = (Vec::new(), Vec::new());
        for use_ in &chain.uses {
            let n = use_.params.len() - 1;
            uv.extend_from_slice(&use_.params[..n]);
            shared.extend_from_slice(&use_.shared[..n]);
        }
        let last = &chain.uses[chain.uses.len() - 1];
        uv.push(last.last());
        shared.push(last.shared[last.shared.len() - 1]);
        if shared[0] != shared[shared.len() - 1] {
            return Err(two_vertices());
        }
        return Ok(Ring {
            uv,
            shared,
            open_at_pole: true,
        });
    }
    if let (false, Some(period)) = (chains.iter().all(|chain| chain.anchored), periods.0) {
        if k == 2 && one_seam(&chains[0], &chains[1]) {
            // Two poles joined by one seam, its samples used once each way: one
            // full turn. Two distinct edges between the poles are none, however
            // near each other they run.
            let turn = chains[0].last().x + period - chains[1].first().x;
            chains[1].shift_by((turn / period).round() * period);
        } else if k >= 2 {
            let [first, second] = chains.as_mut_slice() else {
                return Err(sides_refusal());
            };
            let anticlockwise = anticlockwise.ok_or_else(sides_refusal)?;
            between_poles(first, second, anticlockwise, period, angular)?;
        }
    }
    // Along an open `u` two meridians have one side, the one between them.
    let (mut uv, mut shared) = (Vec::new(), Vec::new());
    let runs = level_runs(&chains);
    let samples: Vec<Point2> = chains
        .iter()
        .flat_map(|chain| chain.uses.iter())
        .flat_map(|use_| use_.params.iter().copied())
        .collect();
    let ring_box = parameter_box(&samples);
    for c in 0..k {
        for use_ in &chains[c].uses {
            let n = use_.params.len() - 1;
            uv.extend_from_slice(&use_.params[..n]);
            shared.extend_from_slice(&use_.shared[..n]);
        }
        let (end, start) = (chains[c].last(), chains[(c + 1) % k].first());
        let last = &chains[c].uses[chains[c].uses.len() - 1];
        let pole = last.shared[last.shared.len() - 1];
        if chains[(c + 1) % k].uses[0].shared[0] != pole {
            return Err(two_vertices());
        }
        let du = start.x - end.x;
        if du.abs() <= angular {
            bound.gap(end, start, surface);
            continue;
        }
        if periods.0.is_some_and(|period| du.abs() > period + angular) {
            return Err(GeomError::InvalidInput(
                "a pole row of a curved B-rep face spans more than one period".to_owned(),
            ));
        }
        uv.push(end);
        shared.push(pole);
        let row = row_samples(ctx, surface, bound, &runs, (end, start), ring_box)?;
        state.reserve_face_vertices(row.len())?;
        shared.extend(core::iter::repeat_n(pole, row.len()));
        uv.extend(row);
    }
    // A ring that runs the other way about the surface than its face covers it
    // is the border of the rest, which on a surface closed at both poles is a
    // face with no seam (ADR 0059) and not the one the ring encloses (#500).
    if let (1, Some(anticlockwise), false) = (k, anticlockwise, chains[0].anchored) {
        let shoelace: Scalar = (0..uv.len())
            .map(|i| uv[i].perp_dot(uv[(i + 1) % uv.len()]))
            .sum();
        let closed = periods.0.is_some() && closed_at_both_poles(ctx, surface);
        if (shoelace > 0.0) != anticlockwise && closed {
            return Err(rest_refusal());
        }
    }
    Ok(Ring {
        uv,
        shared,
        open_at_pole: false,
    })
}

/// Place two meridians between the poles so that the face lies to the left of
/// the ring, or to its right where it runs clockwise (#500): left of the one
/// that rises and right of the one that falls, less than a turn away.
fn between_poles(
    first: &mut Chain,
    second: &mut Chain,
    anticlockwise: bool,
    period: Scalar,
    angular: Scalar,
) -> GeomResult<()> {
    let rises = first.last().y > first.first().y;
    let side = if rises == anticlockwise { -1.0 } else { 1.0 };
    let gap = second.first().x - first.last().x;
    let width = (side * gap).rem_euclid(period);
    // Two meridians along each other bound a sliver or the whole turn but it:
    // which, is below the reading of their angle.
    if width <= angular || width >= period - angular {
        return Err(sides_refusal());
    }
    second.shift_by(((side * width - gap) / period).round() * period);
    // The row at the other pole closes the same width the other way.
    let back = first.first().x - second.last().x;
    if side * back >= -angular || back.abs() >= period - angular {
        return Err(sides_refusal());
    }
    Ok(())
}

/// Whether the surface has a pole at both ends of `v`, so that a loop on it
/// parts it in two bounded faces.
fn closed_at_both_poles(ctx: &FaceContext<'_>, surface: Support<'_>) -> bool {
    let (v0, v1) = surface.v_range();
    let tau = ctx.tolerance.linear();
    [v0, v1]
        .into_iter()
        .all(|v| v.is_finite() && surface.is_pole(Point2::new(0.0, v), tau))
}

/// What a ring is to its face.
#[derive(Debug, Clone, Copy)]
pub(super) struct RingRole {
    /// The face's outer bound.
    pub(super) outer: bool,
    /// Whether it runs anticlockwise about the surface's normal by the face's
    /// flags ([`runs_anticlockwise`]); `None` where they do not say.
    pub(super) anticlockwise: Option<bool>,
}

/// Whether the loops of a face of the given flag, as its bounds turn them, run
/// anticlockwise about its surface's normal (#500).
///
/// About its own normal a face's loop runs so. A face with its surface's normal
/// leaves no doubt then. A producer may walk a reversed face's loop about either
/// ([`Facing`]), so its B-rep has to say which: [`FaceContext::reversed_loops`].
/// An exact B-rep's flags say neither ([`Facing::Loop`]).
pub(super) fn runs_anticlockwise(ctx: &FaceContext<'_>, flag: Orientation) -> Option<bool> {
    if ctx.facing == Facing::Loop {
        return None;
    }
    match flag {
        Orientation::Forward => Some(true),
        Orientation::Reversed => ctx.reversed_loops.map(|sense| sense == LoopSense::Surface),
    }
}

/// The normal the loops of the reversed faces of `brep` run about, as its
/// reversed planar faces have it; `None` where there is none to read or they
/// disagree.
pub(super) fn reversed_loops(brep: &ResolvedBRep<'_>, tolerance: Tolerance) -> Option<LoopSense> {
    let mut found = None;
    for face in brep.faces() {
        let (Some(Support::Surface(Surface::Plane(plane))), Orientation::Reversed) =
            (face.surface, face.orientation)
        else {
            continue;
        };
        let Some(bound) = face.bounds.iter().find(|bound| bound.outer) else {
            continue;
        };
        let Some(area) = loop_area(brep, bound.loop_id, tolerance) else {
            continue;
        };
        let normal = plane.frame.x.cross(plane.frame.y);
        let along = area.dot(normal)
            * if bound.orientation == Orientation::Forward {
                1.0
            } else {
                -1.0
            };
        // A loop that encloses next to nothing seen along the normal says nothing.
        if along.is_nan() || along.abs() <= 0.5 * area.length() * normal.length() {
            continue;
        }
        let sense = if along > 0.0 {
            LoopSense::Surface
        } else {
            LoopSense::Face
        };
        if found.is_some_and(|other| other != sense) {
            return None;
        }
        found = Some(sense);
    }
    found
}

/// Twice the vector area of a loop as it is walked, its curved edges by a few
/// points of each; `None` where one cannot be read.
fn loop_area(
    brep: &ResolvedBRep<'_>,
    loop_id: axiolid_topology::LoopId,
    tolerance: Tolerance,
) -> Option<Vec3> {
    let mut points = Vec::new();
    for use_ in &brep.loops().get(loop_id.index())?.edges {
        let edge = brep.edges().get(use_.edge.index())?;
        let trace = inversion::trace_of(brep, edge, tolerance).ok()?;
        for k in 0..4 {
            let s = Scalar::from(k) / 4.0;
            let s = match use_.orientation {
                Orientation::Forward => s,
                Orientation::Reversed => 1.0 - s,
            };
            points.push(trace.at(s).ok()?);
        }
    }
    let origin = *points.first()?;
    let next = points.iter().skip(1);
    Some(
        points
            .iter()
            .zip(next)
            .map(|(a, b)| (*a - origin).cross(*b - origin))
            .sum(),
    )
}

fn two_vertices() -> GeomError {
    GeomError::Degenerate(
        "a curved ring's uses meet at a pole on two different vertices".to_owned(),
    )
}

/// P10: a face round the rest of a closed surface (#500).
fn rest_refusal() -> GeomError {
    GeomError::UnsupportedInput {
        backend: crate::BACKEND_ID,
        operation: axiolid_contracts::Operation::Tessellation,
        input: "a curved B-rep face that covers a closed surface but for the region its loop \
                encloses at a pole, with no seam edge",
    }
}

/// P4: a hole that reaches a pole and is no notch of the outer ring's pole row.
fn hole_refusal() -> GeomError {
    GeomError::UnsupportedInput {
        backend: crate::BACKEND_ID,
        operation: axiolid_contracts::Operation::Tessellation,
        input: "a hole of a curved B-rep face whose trim reaches a pole its outer trim does not, \
                reaches it across the outer trim's seam, or runs between two poles",
    }
}

/// Flip away the triangles of two samples on one meridian and a point of a pole's
/// row (#501).
///
/// The row's point is the pole, which is on that meridian: such a triangle has
/// area in the parameters and none on the surface, where its side to the pole
/// lies along the trim. On a seam the triangle opposite has the same three
/// vertices, and their sides are used twice each way. The side of the sample
/// farther from the pole goes, into the triangle beyond it, so the nearer sample
/// takes its place; the farthest such triangle has something off the meridian
/// beyond it, and each flip leaves one fewer or moves one along the row. A flip
/// that would turn a triangle over is not made, and their number is capped: what is
/// left is bounded as it is.
pub(super) fn off_meridians(
    uv: &[Point2],
    poles: &[bool],
    indices: &mut [usize],
    ring_edges: &HashSet<LocalEdgeKey>,
) {
    if !poles.contains(&true) {
        return;
    }
    let (lo, hi) = uv
        .iter()
        .fold((uv[0].x, uv[0].x), |(lo, hi), p| (lo.min(p.x), hi.max(p.x)));
    let level = 1e-9 * (hi - lo);
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let on_ring = |a: usize, b: usize| {
        let (a, b) = key(a, b);
        ring_edges.contains(&(a as u32, b as u32))
    };
    // A triangle's far sample, near sample and row point.
    let flat = |t: &[usize]| {
        (0..3).find_map(|k| {
            let (p, a, b) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
            if !poles[p] || poles[a] || poles[b] || (uv[a].x - uv[b].x).abs() > level {
                return None;
            }
            let height = |i: usize| (uv[i].y - uv[p].y).abs();
            Some(if height(a) > height(b) {
                (a, b, p)
            } else {
                (b, a, p)
            })
        })
    };
    let area = |a: usize, b: usize, c: usize| (uv[b] - uv[a]).perp_dot(uv[c] - uv[a]);
    let mut beside: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (k, t) in indices.as_chunks::<3>().0.iter().enumerate() {
        for i in 0..3 {
            beside.entry(key(t[i], t[(i + 1) % 3])).or_default().push(k);
        }
    }
    let mut open: Vec<usize> = (0..indices.len() / 3)
        .filter(|&k| flat(&indices[3 * k..3 * k + 3]).is_some())
        .collect();
    let mut left = 4 * indices.len();
    while left > 0 {
        // The farthest first; ties by position.
        let next = open
            .iter()
            .enumerate()
            .filter_map(|(at, &k)| {
                let (far, near, p) = flat(&indices[3 * k..3 * k + 3])?;
                if on_ring(far, p) {
                    return None;
                }
                let other = *beside.get(&key(far, p))?.iter().find(|&&o| o != k)?;
                let x = *indices[3 * other..3 * other + 3]
                    .iter()
                    .find(|&&i| i != far && i != p)?;
                let turn = area(indices[3 * k], indices[3 * k + 1], indices[3 * k + 2]);
                let sense = if turn > 0.0 { 1.0 } else { -1.0 };
                // Walked as the old triangle walks `far -> near -> p`.
                let walk = area(far, near, p).signum();
                let holds = walk * area(far, near, x) > 0.0 && walk * area(near, p, x) > 0.0;
                (holds && turn != 0.0).then_some((
                    (uv[far].y - uv[p].y).abs(),
                    at,
                    (k, other),
                    (far, near, p, x),
                    sense == walk,
                ))
            })
            .max_by(|a, b| a.0.total_cmp(&b.0).then(b.1.cmp(&a.1)));
        let Some((_, at, (k, other), (far, near, p, x), same)) = next else {
            return;
        };
        left -= 1;
        for (edge, was, is) in [(key(near, p), k, other), (key(far, x), other, k)] {
            if let Some(list) = beside.get_mut(&edge) {
                for entry in list.iter_mut().filter(|entry| **entry == was) {
                    *entry = is;
                }
            }
        }
        beside.remove(&key(far, p));
        beside.insert(key(near, x), vec![k, other]);
        let mut write = |slot: usize, t: [usize; 3]| {
            let t = if same { t } else { [t[0], t[2], t[1]] };
            indices[3 * slot..3 * slot + 3].copy_from_slice(&t);
        };
        write(k, [far, near, x]);
        write(other, [near, p, x]);
        open.swap_remove(at);
        for slot in [k, other] {
            if flat(&indices[3 * slot..3 * slot + 3]).is_some() && !open.contains(&slot) {
                open.push(slot);
            }
        }
    }
}

/// Cut a hole that reaches a pole out of the outer ring (#501): `chain`, its
/// samples from the pole round to the pole again, takes the place of the stretch
/// of the ring's pole row between its ends.
///
/// Beyond the pole line there is no surface, so a face with such a hole reaches
/// the pole itself, on both sides of it, and its outer ring runs along the line
/// there: the hole is a notch in it, and the face has one ring the less. The
/// chain is moved by whole periods onto the row and walked the way the row is; a
/// hole's flag says nothing its place does not. Refused (P4) where no row of the
/// ring at the same vertex holds both ends.
pub(super) fn notch(
    ring: (&mut Vec<Point2>, &mut Vec<u32>),
    mut chain: (Vec<Point2>, Vec<u32>),
    period: Option<Scalar>,
) -> GeomResult<()> {
    let (uv, shared) = ring;
    let pole = chain.1[0];
    let count = uv.len();
    let on_pole = |i: usize| shared[i % count] == pole;
    // A ring all at the pole has no area and is refused by the clipper.
    let Some(off) = (0..count).find(|&i| !on_pole(i)) else {
        return Err(hole_refusal());
    };
    let mut start = off + 1;
    while start < off + count {
        if !on_pole(start) {
            start += 1;
            continue;
        }
        let mut end = start;
        while end + 1 < off + count && on_pole(end + 1) {
            end += 1;
        }
        let (a, b) = (uv[start % count], uv[end % count]);
        let (lo, hi) = (a.x.min(b.x), a.x.max(b.x));
        let slack = 1e-9 * (hi - lo);
        let ends = |chain: &[Point2]| (chain[0].x, chain[chain.len() - 1].x);
        let (from, to) = ends(&chain.0);
        let shift =
            localized_parameter(0.5 * (lo + hi), 0.5 * (from + to), period) - 0.5 * (from + to);
        let (first, last) = (from.min(to) + shift, from.max(to) + shift);
        if hi > lo && first >= lo - slack && last <= hi + slack {
            for p in &mut chain.0 {
                p.x += shift;
            }
            if (to > from) != (b.x > a.x) {
                chain.0.reverse();
                chain.1.reverse();
            }
            let n = chain.0.len();
            (chain.0[0].y, chain.0[n - 1].y) = (a.y, b.y);
            // The row's samples clear of the notch stay.
            let row: Vec<Point2> = (start..=end).map(|i| uv[i % count]).collect();
            let mut out = Vec::with_capacity(count + n);
            out.extend(row.iter().copied().filter(|p| {
                if b.x > a.x {
                    p.x < first - slack
                } else {
                    p.x > last + slack
                }
            }));
            let before = out.len();
            out.append(&mut chain.0);
            out.extend(row.iter().copied().filter(|p| {
                if b.x > a.x {
                    p.x > last + slack
                } else {
                    p.x < first - slack
                }
            }));
            let mut indices = vec![pole; out.len()];
            indices[before..before + n].copy_from_slice(&chain.1);
            out.extend((end + 1..start + count).map(|i| uv[i % count]));
            indices.extend((end + 1..start + count).map(|i| shared[i % count]));
            (*uv, *shared) = (out, indices);
            return Ok(());
        }
        start = end + 1;
    }
    Err(hole_refusal())
}

/// The maximal runs of a ring's samples at one `v`, strictly monotone in
/// `u`, as `(u values, v)`: a rim the pole rows may copy (#463).
fn level_runs(chains: &[Chain]) -> Vec<(Vec<Scalar>, Scalar)> {
    // A pole's samples are no rim: each breaks a run (`None`).
    let samples: Vec<Option<Point2>> = chains
        .iter()
        .flat_map(|chain| chain.uses.iter())
        .flat_map(|use_| {
            let last = use_.params.len() - 1;
            use_.params.iter().enumerate().map(move |(k, &p)| {
                let pole = (k == 0 && use_.at_pole[0]) || (k == last && use_.at_pole[1]);
                (!pole).then_some(p)
            })
        })
        .collect();
    // Relative to the ring's spans, as `recognise_grid` reads its border.
    let all = chains
        .iter()
        .flat_map(|chain| chain.uses.iter())
        .flat_map(|use_| use_.params.iter());
    let (lo, hi) = all
        .clone()
        .fold((Scalar::INFINITY, Scalar::NEG_INFINITY), |(lo, hi), p| {
            (lo.min(p.y), hi.max(p.y))
        });
    let (left, right) = all.fold((Scalar::INFINITY, Scalar::NEG_INFINITY), |(lo, hi), p| {
        (lo.min(p.x), hi.max(p.x))
    });
    let same = |a: Scalar, b: Scalar| (a - b).abs() <= 1e-9 * (hi - lo);
    // Two uses' shared end, read once.
    let repeated =
        |a: Point2, b: Point2| same(a.y, b.y) && (a.x - b.x).abs() <= 1e-9 * (right - left);
    let mut runs: Vec<(Vec<Scalar>, Scalar)> = Vec::new();
    let mut current: Vec<Point2> = Vec::new();
    let mut close = |current: &mut Vec<Point2>| {
        let monotone = current.windows(2).all(|w| w[1].x > w[0].x)
            || current.windows(2).all(|w| w[1].x < w[0].x);
        if current.len() >= 2 && monotone {
            runs.push((current.iter().map(|p| p.x).collect(), current[0].y));
        }
        current.clear();
    };
    for p in samples {
        let Some(p) = p else {
            close(&mut current);
            continue;
        };
        if let Some(&previous) = current.last() {
            if repeated(previous, p) {
                continue;
            }
            if !same(previous.y, p.y) {
                close(&mut current);
            }
        }
        current.push(p);
    }
    close(&mut current);
    runs
}

/// The samples strictly inside a pole row from `end` to `start` (I4): a
/// run's `u` values bit for bit where exactly one run spans the row's
/// ends, else uniform, as fine as a period over eight and as the surface's
/// bend along `u` over the ring asks.
fn row_samples(
    ctx: &FaceContext<'_>,
    surface: Support<'_>,
    bound: &FaceBound<'_>,
    runs: &[(Vec<Scalar>, Scalar)],
    (end, start): (Point2, Point2),
    ring_box: Option<(Point2, Point2)>,
) -> GeomResult<Vec<Point2>> {
    let (lo, hi) = (end.x.min(start.x), end.x.max(start.x));
    let slack = 1e-9 * (hi - lo);
    let spanning: Vec<&Vec<Scalar>> = runs
        .iter()
        .filter(|(us, _)| {
            let (a, b) = (us[0].min(us[us.len() - 1]), us[0].max(us[us.len() - 1]));
            a <= lo + slack && b >= hi - slack
        })
        .map(|(us, _)| us)
        .collect();
    let along = |u: Scalar| {
        let t = (u - end.x) / (start.x - end.x);
        Point2::new(u, end.y + (start.y - end.y) * t)
    };
    if let [run] = spanning.as_slice() {
        let mut us: Vec<Scalar> = run
            .iter()
            .copied()
            .filter(|&u| u > lo + slack && u < hi - slack)
            .collect();
        if us.windows(2).all(|w| w[1] > w[0]) != (start.x > end.x) {
            us.reverse();
        }
        return Ok(us.into_iter().map(along).collect());
    }
    let du = start.x - end.x;
    let mut step = surface.periods().0.map_or(Scalar::INFINITY, |p| p / 8.0);
    if let Some(box_) = ring_box {
        if let Some(b) = bound
            .oracle
            .as_ref()
            .and_then(|oracle| oracle.bounds((box_.0.x, box_.1.x), (box_.0.y, box_.1.y)))
        {
            if b.duu > 0.0 {
                step = step.min((8.0 * ctx.chord_error / b.duu).sqrt());
            }
        }
    }
    let cells = (du.abs() / step).ceil();
    let cells = if cells.is_finite() && cells >= 1.0 {
        cells
    } else {
        1.0
    };
    if cells > MAX_CURVED_EDGE_SEGMENTS as Scalar {
        return Err(GeomError::BudgetExceeded {
            resource: "curved edge samples",
        });
    }
    let n = (cells as usize).next_power_of_two();
    if n > MAX_CURVED_EDGE_SEGMENTS {
        return Err(GeomError::BudgetExceeded {
            resource: "curved edge samples",
        });
    }
    Ok((1..n)
        .map(|i| along(end.x + du * (i as Scalar / n as Scalar)))
        .collect())
}

/// The parameter box of a ring's samples.
fn parameter_box(ring: &[Point2]) -> Option<(Point2, Point2)> {
    let first = *ring.first()?;
    Some(
        ring.iter()
            .fold((first, first), |(lo, hi), p| (lo.min(*p), hi.max(*p))),
    )
}

/// A triangle into a pole that stands for a whole quad of a grid's pole row
/// (#463, ADR 0112). The quad's corners are the pole corner
/// `vertices[corner]`, the far corners `vertices[corner + 1]` (on the pole
/// corner's meridian) and `vertices[corner + 2]`, and `other`, the pole
/// corner on the second far corner's meridian; both pole corners carry the
/// pole's mesh vertex, so the quad's bilinear interpolant of the mesh lies
/// on the triangle.
#[derive(Debug, Clone, Copy)]
pub(super) struct Fan {
    corner: u8,
    other: Point2,
}

impl Fan {
    /// The quad's corners in order: pole, first far, second far, other
    /// pole.
    fn quad(self, vertices: [SurfaceVertex; 3]) -> [Point2; 4] {
        let p = usize::from(self.corner);
        [
            vertices[p].uv,
            vertices[(p + 1) % 3].uv,
            vertices[(p + 2) % 3].uv,
            self.other,
        ]
    }

    /// The edge opposite the pole, the only one a fan splits.
    pub(super) fn opposite(self) -> usize {
        (usize::from(self.corner) + 1) % 3
    }
}

/// A fan's bound ([`FaceBound::fan`]), split by what splitting reduces.
pub(super) struct FanTerms {
    /// The term along the pole row, which splitting the far edge quarters.
    pub(super) along: Scalar,
    /// The term across the row plus the corners' offsets.
    pub(super) rest: Scalar,
}

/// The fans of a grid's bottom (`v` lowest) and top pole rows, or `None`
/// for a row that is no pole row or is demoted (#463, ADR 0112). A border
/// lattice row whose vertices are all one mesh vertex is a pole row; each
/// of its cells is one fan, from the nominal triangle that does not
/// collapse. The row is demoted, all of it, when a cell's bound without
/// its term along the row, `dvv dv^2 / 8` and the corners' offsets,
/// misses the budget or has no smooth bound: splitting the edge opposite
/// the pole cannot reduce those.
pub(super) fn fan_rows(
    (mesh, budget): (&TriMesh, Scalar),
    surface: Support<'_>,
    bound: &FaceBound<'_>,
    patch: &GridPatch,
    cell: impl Fn(usize, usize) -> [SurfaceVertex; 4],
    boundary_edges: &HashSet<LocalEdgeKey>,
) -> GeomResult<[Option<Vec<SurfaceTriangle>>; 2]> {
    let pole_row = |iv: usize, top: bool| {
        (0..patch.nu).all(|iu| {
            let [a, b, c, d] = cell(iv, iu);
            if top {
                c.mesh == d.mesh && d.mesh == cell(iv, 0)[3].mesh
            } else {
                a.mesh == b.mesh && a.mesh == cell(iv, 0)[0].mesh
            }
        })
    };
    let rows = [pole_row(0, false), pole_row(patch.nv - 1, true)];
    let mut fans = [None, None];
    for (side, slot) in fans.iter_mut().enumerate() {
        // One cell high between two poles: no cell has a far edge.
        if !rows[side] || (patch.nv == 1 && rows == [true, true]) {
            continue;
        }
        let mut row = Vec::with_capacity(patch.nu);
        for iu in 0..patch.nu {
            let triangle = if side == 0 {
                let [a, b, c, d] = cell(0, iu);
                fan_triangle([b, c, d], 0, a.uv, boundary_edges)
            } else {
                let [a, b, c, d] = cell(patch.nv - 1, iu);
                fan_triangle([d, a, b], 0, c.uv, boundary_edges)
            };
            match bound.fan(mesh, surface, &triangle)? {
                Some(terms) if terms.rest <= budget => row.push(triangle),
                _ => break,
            }
        }
        if row.len() == patch.nu {
            *slot = Some(row);
        }
    }
    Ok(fans)
}

fn fan_triangle(
    vertices: [SurfaceVertex; 3],
    corner: u8,
    other: Point2,
    boundary_edges: &HashSet<LocalEdgeKey>,
) -> SurfaceTriangle {
    SurfaceTriangle {
        fan: Some(Fan { corner, other }),
        ..surface_triangle(vertices, boundary_edges)
    }
}

/// Split a fan at the middle of its far edge into two fans: the bilinear
/// quad's line `s = 1/2` cuts it into two quads, whose pole corners meet at
/// the middle of the pole row's span, the same mesh vertex.
pub(super) fn split_fan(
    state: &mut CurvedMeshState<'_>,
    surface: Support<'_>,
    triangle: SurfaceTriangle,
    cache: &mut HashMap<LocalEdgeKey, SurfaceVertex>,
    next_local: &mut u32,
    out: &mut Vec<SurfaceTriangle>,
) -> GeomResult<()> {
    let Some(fan) = triangle.fan else {
        return Err(GeomError::Degenerate(
            "a nominal curved triangle split as a fan".to_owned(),
        ));
    };
    let p = usize::from(fan.corner);
    let (pole, near, far) = (
        triangle.vertices[p],
        triangle.vertices[(p + 1) % 3],
        triangle.vertices[(p + 2) % 3],
    );
    let middle = refinement_midpoint(state, surface, near, far, cache, next_local)?;
    let split_pole = SurfaceVertex {
        uv: (pole.uv + fan.other) * 0.5,
        ..pole
    };
    let edge = |i: usize| triangle.boundary[(p + i) % 3];
    let depth = triangle.depth + 1;
    out.extend([
        SurfaceTriangle {
            vertices: [pole, near, middle],
            boundary: [edge(0), false, false],
            depth,
            fan: Some(Fan {
                corner: 0,
                other: split_pole.uv,
            }),
        },
        SurfaceTriangle {
            vertices: [split_pole, middle, far],
            boundary: [false, false, edge(2)],
            depth,
            fan: Some(Fan {
                corner: 0,
                other: fan.other,
            }),
        },
    ]);
    Ok(())
}

impl FaceBound<'_> {
    /// The bound of a fan over its parameter quad (#463, ADR 0112), or
    /// `None` where the quad's box has no smooth second-derivative bound.
    ///
    /// With `A, B` the quad's pole corners and `D, C` its far corners on
    /// their meridians, map the unit square onto the quad bilinearly,
    /// `phi(s, t) = (1 - t) ((1 - s) A + s B) + t ((1 - s) D + s C)`, and
    /// let `F = S o phi`. Interpolating `F` linearly in `s` and then in `t`
    /// errs by at most `(sup|F_ss| + sup|F_tt|) / 8`: each linear step's
    /// error is `s (1 - s) / 2` times a second derivative, and the second
    /// step only blends the first's errors on its two edges. `phi` is
    /// linear along each of `s` and `t`, so `F_ss = S''[phi_s, phi_s]`,
    /// `phi_s` a blend of `B - A` and `C - D` (`phi_t` of `D - A` and `C -
    /// B`), and `|F_ss| <= A d_u^2 + 2 B d_u d_v + C d_v^2`, with `A, B, C`
    /// bounding `|S_uu|, |S_uv|, |S_vv|` over the quad's box and `d` the
    /// larger component of the two. Replacing the corners' surface points by
    /// the mesh vertices moves the interpolant by at most their largest
    /// offset. Both pole corners carry the pole's vertex `P`, so the
    /// interpolant of the mesh is `(1 - t) P + t ((1 - s) X_D + s X_C)`:
    /// every point of the quad's surface is within the bound of the fan's
    /// triangle, and every point of the triangle is reached. The term along
    /// the row is `along`; `rest` is the term across it plus the offsets,
    /// which splitting the edge opposite the pole does not reduce.
    pub(super) fn fan(
        &self,
        mesh: &TriMesh,
        surface: Support<'_>,
        triangle: &SurfaceTriangle,
    ) -> GeomResult<Option<FanTerms>> {
        let (Some(fan), Some(oracle)) = (triangle.fan, self.oracle.as_ref()) else {
            return Ok(None);
        };
        let [a, d, c, b] = fan.quad(triangle.vertices);
        let (lo, hi) = (a.min(b).min(c).min(d), a.max(b).max(c).max(d));
        let Some(bounds) = oracle.bounds((lo.x, hi.x), (lo.y, hi.y)) else {
            return Ok(None);
        };
        if !bounds.smooth {
            return Ok(None);
        }
        let reach = |x: Point2, y: Point2| (x.x.abs().max(y.x.abs()), x.y.abs().max(y.y.abs()));
        let q = |(du, dv): (Scalar, Scalar)| {
            0.125 * (bounds.duu * du * du + 2.0 * bounds.duv * du * dv + bounds.dvv * dv * dv)
        };
        let along = q(reach(b - a, c - d));
        let across = q(reach(d - a, c - b));
        let p = usize::from(fan.corner);
        let pole = mesh.positions[triangle.vertices[p].mesh as usize];
        let mut offset: Scalar = 0.0;
        for (uv, at) in [
            (a, pole),
            (b, pole),
            (
                d,
                mesh.positions[triangle.vertices[(p + 1) % 3].mesh as usize],
            ),
            (
                c,
                mesh.positions[triangle.vertices[(p + 2) % 3].mesh as usize],
            ),
        ] {
            offset = offset.max((surface.evaluate(uv.x, uv.y)? - at).length());
        }
        let rest = across + offset;
        if !(along.is_finite() && rest.is_finite()) {
            return Ok(None);
        }
        Ok(Some(FanTerms { along, rest }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::{refine_curved_face, EdgeSamples, WeldedVertices};
    use crate::deviation::DeviationBound;
    use axiolid_core::{Frame3, Point3, Vec3};
    use axiolid_measure::proximity::closest_point_on_triangle;
    use axiolid_surface::{Cone, Sphere, Surface};
    use std::f64::consts::{FRAC_PI_2, TAU};

    /// Two sides of a face between the poles are placed less than a turn apart (#500), and
    /// refused where they leave a pole along each other, wherever they reach the other one.
    #[test]
    fn sides_that_leave_a_pole_along_each_other_are_refused() {
        let chain = |from: (Scalar, Scalar), to: (Scalar, Scalar)| Chain {
            uses: vec![UseSamples {
                params: vec![Point2::from(from), Point2::from(to)],
                shared: vec![0, 1],
                pcurve: false,
                at_pole: [true, true],
            }],
            anchored: false,
        };
        let placed = |leaves: Scalar, ends: Scalar| {
            let mut first = chain((0.2, 0.0), (0.2, 1.0));
            let mut second = chain((leaves, 1.0), (ends, 0.0));
            between_poles(&mut first, &mut second, true, TAU, 1e-9)?;
            Ok::<_, GeomError>(second.first().x)
        };
        // The face to the left of the one that rises: the other is brought to its left.
        let left = placed(0.7, 0.6).expect("a face");
        assert!((left - (0.7 - TAU)).abs() < 1e-12, "{left}");
        assert_eq!(placed(-0.3, -0.4).expect("a face"), -0.3);
        for (leaves, ends) in [
            (0.2, -0.3),
            (0.2 + 1e-12, -0.3),
            (0.2 - 1e-12, -0.3),
            (-0.3, 0.2),
        ] {
            assert!(placed(leaves, ends).is_err(), "{leaves} to {ends}");
        }
    }

    fn frame() -> Frame3 {
        Frame3 {
            origin: Point3::new(0.1, -0.2, 0.3),
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        }
    }

    /// A sphere with its north pole at `v = pi / 2`, and a cone with its apex
    /// at `v = 0.8`.
    fn surfaces() -> [(Surface, Scalar); 2] {
        let (radius, height) = (0.5, 0.8);
        [
            (
                Surface::Sphere(Sphere {
                    frame: frame(),
                    radius,
                }),
                FRAC_PI_2,
            ),
            (
                Surface::Cone(Cone {
                    frame: frame(),
                    radius,
                    semi_angle: -(radius / height).atan(),
                }),
                height,
            ),
        ]
    }

    fn at(surface: &Surface, u: Scalar, v: Scalar) -> Point3 {
        axiolid_reference::surface::evaluate(surface, u, v).unwrap()
    }

    /// The distance from `p` to the triangle.
    fn distance(p: Point3, triangle: [Point3; 3]) -> Scalar {
        closest_point_on_triangle(p, triangle)
            .map(|q| p.distance(q))
            .unwrap()
    }

    /// I7 against dense closed-form sampling: every surface point over a
    /// fan's quad lies within its bound of the fan's triangle, for quads
    /// next to a sphere's pole and a cone's apex, small and large, square
    /// and slanted; and the bound is of second order, a quarter of it for
    /// half the quad.
    #[test]
    fn a_fan_bounds_its_whole_quad() {
        for (surface, pole_v) in surfaces() {
            let support = Support::Surface(&surface);
            let bound = FaceBound::new(support);
            let mut previous: Option<Scalar> = None;
            for (du, dv) in [
                (1.6, 0.6),
                (0.8, 0.3),
                (0.4, 0.15),
                (0.2, 0.075),
                (0.05, 0.4),
            ] {
                let u0 = 0.3;
                let (a, b) = (Point2::new(u0, pole_v), Point2::new(u0 + du, pole_v));
                let (d, c) = (
                    Point2::new(u0, pole_v - dv),
                    Point2::new(u0 + du, pole_v - dv),
                );
                let mesh = TriMesh {
                    positions: vec![
                        at(&surface, d.x, d.y),
                        at(&surface, c.x, c.y),
                        at(&surface, a.x, a.y),
                    ],
                    indices: Vec::new(),
                    normals: None,
                    attributes: Vec::new(),
                };
                let vertex = |uv: Point2, mesh: u32| SurfaceVertex {
                    uv,
                    mesh,
                    local: mesh,
                };
                let fan = SurfaceTriangle {
                    vertices: [vertex(a, 2), vertex(d, 0), vertex(c, 1)],
                    boundary: [false; 3],
                    depth: 0,
                    fan: Some(Fan {
                        corner: 0,
                        other: b,
                    }),
                };
                let terms = bound.fan(&mesh, support, &fan).unwrap().unwrap();
                let q = terms.along + terms.rest;
                let triangle = [2, 0, 1].map(|i| mesh.positions[i]);
                let mut measured: Scalar = 0.0;
                for i in 0..=60 {
                    for j in 0..=60 {
                        let (s, t) = (i as Scalar / 60.0, j as Scalar / 60.0);
                        let p = at(&surface, u0 + du * s, pole_v - dv * t);
                        measured = measured.max(distance(p, triangle));
                    }
                }
                assert!(
                    measured <= q,
                    "{surface:?} {du} {dv}: measured {measured:e} above {q:e}"
                );
                if let (Some(previous), true) = (previous, du < 1.0 && dv < 0.4) {
                    assert!(q <= 0.3 * previous, "{du} {dv}: {q:e} after {previous:e}");
                }
                previous = Some(q);
            }
        }
    }

    /// A fan's corners off the surface (a far corner, the pole vertex) widen
    /// its bound by their offsets, which the measured deviation needs.
    #[test]
    fn a_fan_bound_holds_its_corners_off_the_surface() {
        let (surface, pole_v) = surfaces()[0].clone();
        let support = Support::Surface(&surface);
        let (u0, du, dv) = (0.3, 0.2, 0.075);
        let (a, b) = (Point2::new(u0, pole_v), Point2::new(u0 + du, pole_v));
        let (d, c) = (
            Point2::new(u0, pole_v - dv),
            Point2::new(u0 + du, pole_v - dv),
        );
        for (corner, lift) in [(0, 0.01), (2, 0.004)] {
            let mut positions = vec![
                at(&surface, d.x, d.y),
                at(&surface, c.x, c.y),
                at(&surface, a.x, a.y),
            ];
            positions[corner] += Vec3::new(0.3, -0.2, 0.9).normalize() * lift;
            let mesh = TriMesh {
                positions,
                indices: Vec::new(),
                normals: None,
                attributes: Vec::new(),
            };
            let vertex = |uv: Point2, mesh: u32| SurfaceVertex {
                uv,
                mesh,
                local: mesh,
            };
            let fan = SurfaceTriangle {
                vertices: [vertex(a, 2), vertex(d, 0), vertex(c, 1)],
                boundary: [false; 3],
                depth: 0,
                fan: Some(Fan {
                    corner: 0,
                    other: b,
                }),
            };
            let terms = FaceBound::new(support)
                .fan(&mesh, support, &fan)
                .unwrap()
                .unwrap();
            let triangle = [2, 0, 1].map(|i| mesh.positions[i]);
            let mut measured: Scalar = 0.0;
            for i in 0..=60 {
                for j in 0..=60 {
                    let (s, t) = (i as Scalar / 60.0, j as Scalar / 60.0);
                    let p = at(&surface, u0 + du * s, pole_v - dv * t);
                    measured = measured.max(distance(p, triangle));
                }
            }
            let q = terms.along + terms.rest;
            assert!(measured <= q, "corner {corner}: {measured:e} above {q:e}");
            assert!(
                measured > q - lift,
                "corner {corner}: the offset is not needed, {measured:e} against {q:e}"
            );
        }
    }

    /// A pole row whose cells' term across the row misses the budget is
    /// demoted, all of it, to the nominal triangles (I7), which are still
    /// bounded, and certified, by the triangle bound (I8); with a budget it
    /// meets, the row is fans.
    #[test]
    fn a_demoted_pole_row_is_still_certified() {
        let (surface, pole_v) = surfaces()[0].clone();
        let support = Support::Surface(&surface);
        let (nu, dv) = (4, 0.3);
        let du = TAU / 8.0 / nu as Scalar;
        let rim = pole_v - dv;
        let mut positions: Vec<Vec3> = (0..=nu)
            .map(|i| at(&surface, du * i as Scalar, rim))
            .collect();
        positions.push(at(&surface, 0.0, pole_v));
        let pole = nu as u32 + 1;
        let lattice: Vec<SurfaceVertex> = (0..=nu)
            .map(|i| SurfaceVertex {
                uv: Point2::new(du * i as Scalar, rim),
                mesh: i as u32,
                local: i as u32,
            })
            .chain((0..=nu).map(|i| SurfaceVertex {
                uv: Point2::new(du * i as Scalar, pole_v),
                mesh: pole,
                local: (nu + 1 + i) as u32,
            }))
            .collect();
        let patch = GridPatch {
            nu,
            nv: 1,
            u_start: 0.0,
            v_start: rim,
            du,
            dv,
            lattice: None,
        };
        let cell = |iv: usize, iu: usize| {
            let row = |j: usize, i: usize| lattice[j * (nu + 1) + i];
            [
                row(iv, iu),
                row(iv, iu + 1),
                row(iv + 1, iu + 1),
                row(iv + 1, iu),
            ]
        };
        let mut mesh = TriMesh {
            positions,
            indices: Vec::new(),
            normals: None,
            attributes: Vec::new(),
        };
        let bound = FaceBound::new(support);
        let edges = HashSet::new();
        let tight = fan_rows((&mesh, 1e-3), support, &bound, &patch, cell, &edges).unwrap();
        assert!(tight[0].is_none() && tight[1].is_none(), "demoted at 1e-3");
        let loose = fan_rows((&mesh, 1e-2), support, &bound, &patch, cell, &edges).unwrap();
        assert_eq!(loose[1].as_ref().map(Vec::len), Some(nu), "fans at 1e-2");

        let triangles: Vec<SurfaceTriangle> = (0..nu)
            .flat_map(|iu| {
                let [a, b, c, d] = cell(0, iu);
                [
                    surface_triangle([a, b, d], &edges),
                    surface_triangle([b, c, d], &edges),
                ]
            })
            .collect();
        let mut welded = WeldedVertices::new();
        let mut edge_samples = EdgeSamples::new();
        let mut records = lattice.len();
        let mut state = CurvedMeshState {
            mesh: &mut mesh,
            welded: &mut welded,
            edge_samples: &mut edge_samples,
            chord_error: 1e-3,
            endpoint_limit: 1e-3,
            face_local_vertices: lattice.len(),
            total_curved_records: &mut records,
            new_welded: Vec::new(),
            new_edge_samples: Vec::new(),
        };
        let mut bound = FaceBound::new(support);
        let next_local = lattice.len() as u32;
        refine_curved_face(
            &mut state, support, triangles, next_local, false, &mut bound,
        )
        .unwrap();
        let DeviationBound::Certified(certified) = bound.finish() else {
            panic!("the nominal triangles of a demoted row are bounded");
        };
        let triangles: Vec<[Point3; 3]> = mesh
            .indices
            .as_chunks::<3>()
            .0
            .iter()
            .map(|t| t.map(|i| mesh.positions[i as usize]))
            .collect();
        let mut measured: Scalar = 0.0;
        for i in 0..=80 {
            for j in 0..=40 {
                let p = at(
                    &surface,
                    du * nu as Scalar * i as Scalar / 80.0,
                    rim + dv * j as Scalar / 40.0,
                );
                let near = triangles
                    .iter()
                    .map(|&t| distance(p, t))
                    .fold(Scalar::INFINITY, Scalar::min);
                measured = measured.max(near);
            }
        }
        assert!(
            measured <= certified,
            "measured {measured:e} above {certified:e}"
        );
    }

    /// A ring's rim run, its pole samples apart, is what a row copies (I4).
    #[test]
    fn a_row_copies_its_rim_and_unwrapping_leaves_it() {
        let uses = vec![
            UseSamples {
                params: (0..=4).map(|i| Point2::new(i as Scalar, 0.0)).collect(),
                shared: (0..=4).collect(),
                pcurve: true,
                at_pole: [false, false],
            },
            UseSamples {
                params: vec![
                    Point2::new(4.0, 0.0),
                    Point2::new(4.0, 0.5),
                    Point2::new(4.0, 1.0),
                ],
                shared: vec![4, 5, 9],
                pcurve: true,
                at_pole: [false, true],
            },
            UseSamples {
                params: vec![
                    Point2::new(0.0, 1.0),
                    Point2::new(0.0, 0.5),
                    Point2::new(0.0, 0.0),
                ],
                shared: vec![9, 6, 0],
                pcurve: true,
                at_pole: [true, false],
            },
        ];
        let chains = [Chain {
            uses,
            anchored: true,
        }];
        let runs = level_runs(&chains);
        assert_eq!(runs.len(), 1, "{runs:?}");
        assert_eq!(runs[0].0, vec![0.0, 1.0, 2.0, 3.0, 4.0]);
        // The row from the chain's end back to its start, unwrapped by
        // continuity on a periodic support, keeps its `u` values.
        let mut ring: Vec<Point2> = [4.0, 3.0, 2.0, 1.0, 0.0]
            .iter()
            .map(|&u| Point2::new(u, 1.0))
            .collect();
        let before = ring.clone();
        let sphere = &surfaces()[0].0;
        super::super::unwrap_parameter_ring(Support::Surface(sphere), &mut ring, None).unwrap();
        assert_eq!(ring, before);
    }
}
