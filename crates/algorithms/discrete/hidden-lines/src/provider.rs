//! The scalar exact hidden-line provider.

use axiolid_contracts::{
    Backend, BackendDescriptor, BackendId, CancellationGranularity, ExecutionOptions,
    ExecutionTarget, GeomError, GeomResult, ScratchRequirement,
};
use axiolid_core::Point2;
use axiolid_mesh_hidden_lines_contract::{
    CutLine, CutLineEvidence, CutLineOutcome, CutLineSelection, CutLineSource, EdgeKind,
    HiddenLineError, HiddenLineEvidence, HiddenLineOutcome, HiddenLineRequest, HiddenLineSegment,
    MeshHiddenLines, Occlusion, SourceEdge, SourceTriangle, ViewProjection, Visibility,
    MAX_CLIP_PLANES,
};

use crate::broad::{Broad, BroadPhase};
use crate::caps::Cap;
use crate::cuts::{Cuts, Line, Source, Spent};
use crate::edges::{collect, DrawEdge, MeshEdges};
use crate::groups::resolve_groups;
use crate::occlusion::{resolve, Piece, Resolved, Scene, Work};
use crate::output::endpoint;
use crate::prepare::{prepare, Prepared, ResourceNames, SharedLimits};
use crate::recipe::Kind;
use crate::view::{Bounds, Vert};

/// Bytes declared per position and triangle; the lines `cut_lines` finds are
/// charged on top.
const SCRATCH_PER_ELEMENT: usize = 1024;

/// Portable exact hidden-line provider for orthographic and perspective views.
///
/// Visibility is decided exactly in the view's affine frame: nothing is
/// rounded before a decision, only the endpoints of the output pieces are
/// (each the exact point rounded once). For every edge it examines the
/// triangles whose view-space bounding box can matter, found in an
/// `axiolid-spatial` BVH; in the worst case (everything overlaps in the
/// image) the cost still grows with edges times triangles, and
/// `max_candidate_pairs` bounds it.
///
/// A near clipping plane that cuts a [`MeshRole::Solid`](axiolid_mesh_hidden_lines_contract::MeshRole::Solid) leaves a cap that
/// occludes (decided by ray parity with a symbolic perturbation of the image
/// point); a solid wholly beyond the plane is removed: it neither occludes
/// nor is drawn. A failure to produce an endpoint (a coordinate beyond the
/// binary64 range) is `Degenerate` and names the mesh of the edge.
///
/// A see-through triangle (ADR 0111) hides nothing and is counted in the
/// `seen_through` of the visible pieces behind it; the cap of a cut solid is
/// decided from all of its triangles and occludes whatever their flags.
#[derive(Debug, Default, Clone, Copy)]
pub struct ScalarHiddenLines;

impl ScalarHiddenLines {
    /// Stable identity of this provider.
    pub const ID: BackendId = BackendId::new("scalar-hidden-lines");

    /// Construct the provider.
    #[must_use]
    pub const fn new() -> Self {
        Self
    }
}

impl Backend for ScalarHiddenLines {
    fn descriptor(&self) -> BackendDescriptor {
        BackendDescriptor::new(Self::ID, ExecutionTarget::PortableCpu)
    }
}

impl MeshHiddenLines for ScalarHiddenLines {
    fn scratch_requirement(&self) -> ScratchRequirement {
        // Exact view-space vertices, triangles, edge records and the spans
        // of one edge.
        ScratchRequirement::PerElement {
            bytes_per_element: SCRATCH_PER_ELEMENT,
        }
    }

    fn cancellation_granularity(&self) -> CancellationGranularity {
        CancellationGranularity::Incremental
    }

    fn supports_projection(&self, projection: ViewProjection) -> bool {
        matches!(
            projection,
            ViewProjection::Orthographic | ViewProjection::Perspective
        )
    }

    fn supports_clip(&self) -> bool {
        true
    }

    fn max_clip_planes(&self) -> usize {
        MAX_CLIP_PLANES
    }

    fn supports_occlusion(&self, occlusion: Occlusion) -> bool {
        matches!(occlusion, Occlusion::Opaque | Occlusion::SeeThrough)
    }

    fn hidden_lines(
        &self,
        request: &HiddenLineRequest<'_>,
        options: &ExecutionOptions,
    ) -> Result<HiddenLineOutcome, HiddenLineError> {
        draw(BroadPhase::Tree, request, options)
    }

    fn cut_lines(
        &self,
        request: &HiddenLineRequest<'_>,
        selection: CutLineSelection,
        options: &ExecutionOptions,
    ) -> Result<CutLineOutcome, HiddenLineError> {
        cut(BroadPhase::Tree, request, selection, options)
    }
}

fn draw(
    phase: BroadPhase,
    request: &HiddenLineRequest<'_>,
    options: &ExecutionOptions,
) -> Result<HiddenLineOutcome, HiddenLineError> {
    options.check_cancelled()?;
    if request
        .edges
        .crease_cosine
        .is_some_and(|cosine| !(-1.0..=1.0).contains(&cosine))
    {
        return Err(GeomError::InvalidInput(
            "hidden-line crease cosine must lie in [-1, 1]".into(),
        )
        .into());
    }
    let limits = request.limits;
    let Prepared {
        verts,
        tris,
        caps,
        clips,
        ranges,
        mut escalations,
        total_triangles,
        ..
    } = prepare(
        request.meshes,
        &request.view,
        request.region,
        SharedLimits {
            max_meshes: limits.max_meshes,
            max_source_vertices: limits.max_source_vertices,
            max_source_triangles: limits.max_source_triangles,
        },
        &ResourceNames::HIDDEN_LINES,
        options,
    )?;
    let mut edges: Vec<DrawEdge> = Vec::new();
    for (index, (entry, range)) in request.meshes.iter().zip(&ranges).enumerate() {
        // Groups are read only when their boundaries are drawn.
        let groups = if request.edges.group_boundary {
            Some(resolve_groups(entry, options, &mut escalations)?)
        } else {
            None
        };
        let input = MeshEdges {
            index,
            id: entry.id,
            role: entry.role,
            mesh: entry.mesh,
            base: range.base,
            first_tri: range.triangles.start,
            groups: groups.as_deref(),
        };
        collect(
            &input,
            &verts,
            &tris,
            &request.edges,
            options,
            &mut escalations,
            &mut edges,
        )?;
    }

    let broad = Broad::build_view(
        &tris,
        phase,
        request.view.projection == ViewProjection::Perspective,
    );
    let scene = Scene {
        verts: &verts,
        tris: &tris,
        near: request.view.near,
        far: request.view.far,
        region: request.region,
        caps: &caps,
        clips: &clips,
        broad: &broad,
        edge_on_occludes: true,
        perspective: request.view.projection == ViewProjection::Perspective,
        count_see_through: true,
    };
    let mut evidence = HiddenLineEvidence::input_mesh(request.meshes.len(), total_triangles);
    evidence.see_through_triangles = request
        .meshes
        .iter()
        .map(|entry| entry.occlusion.see_through_count())
        .sum();
    evidence.selected_edges = edges.len();
    let mut work = Work::default();
    let mut segments: Vec<HiddenLineSegment> = Vec::new();
    for edge in &edges {
        options.check_cancelled()?;
        let id = request.meshes[edge.mesh].id;
        let resolved = resolve(&scene, edge, request.limits.max_candidate_pairs, &mut work)
            .map_err(|error| match error {
                GeomError::Degenerate(_) => HiddenLineError::mesh(id, error),
                other => HiddenLineError::from(other),
            })?;
        let pieces = match resolved {
            Resolved::Point => {
                evidence.point_edges += 1;
                continue;
            }
            Resolved::Clipped => {
                evidence.clipped_edges += 1;
                continue;
            }
            Resolved::Pieces(pieces) => pieces,
        };
        let source = SourceEdge {
            mesh: id,
            vertices: edge.local,
        };
        let drawn = round_pieces(&verts, edge.ends, &pieces, request.edges.hidden)
            .map_err(|error| HiddenLineError::mesh(id, error))?;
        evidence.collapsed_segments += drawn.collapsed;
        reserve(&mut segments, drawn.pieces.len(), request)?;
        segments.extend(drawn.pieces.iter().map(|piece| {
            HiddenLineSegment::new(source, edge.kind, piece.visibility, piece.start, piece.end)
                .with_seen_through(piece.seen_through)
        }));
    }
    for segment in &segments {
        match segment.visibility {
            Visibility::Hidden => evidence.hidden_segments += 1,
            _ => evidence.visible_segments += 1,
        }
        if segment.seen_through > 0 {
            evidence.seen_through_segments += 1;
        }
    }
    evidence.candidate_pairs = work.candidate_pairs;
    evidence.exact_escalations = work.escalations + escalations;
    Ok(HiddenLineOutcome::new(request.view, segments, evidence))
}

/// A piece with its ends rounded.
struct Rounded {
    visibility: Visibility,
    seen_through: u32,
    start: Point2,
    end: Point2,
}

/// The pieces of one edge or line, rounded.
struct Drawn {
    pieces: Vec<Rounded>,
    /// How many had one point left after rounding.
    collapsed: usize,
}

/// Round the ends of `pieces` and drop what rounding left without a length;
/// the neighbours of a dropped piece are one where they are alike. The hidden
/// ones are left out unless asked for.
fn round_pieces(
    verts: &[Vert],
    [start, end]: [u32; 2],
    pieces: &[Piece],
    with_hidden: bool,
) -> GeomResult<Drawn> {
    let mut drawn = Drawn {
        pieces: Vec::with_capacity(pieces.len()),
        collapsed: 0,
    };
    // A collapsed piece since the last pushed one.
    let mut collapsed = false;
    for piece in pieces {
        if piece.hidden && !with_hidden {
            collapsed = false;
            continue;
        }
        let from = endpoint(verts, start, end, piece.lo)?;
        let to = endpoint(verts, start, end, piece.hi)?;
        if from == to {
            drawn.collapsed += 1;
            collapsed = true;
            continue;
        }
        let visibility = if piece.hidden {
            Visibility::Hidden
        } else {
            Visibility::Visible
        };
        let seen_through = piece.seen_through;
        match drawn.pieces.last_mut() {
            Some(last)
                if collapsed
                    && last.visibility == visibility
                    && last.seen_through == seen_through =>
            {
                last.end = to;
            }
            _ => drawn.pieces.push(Rounded {
                visibility,
                seen_through,
                start: from,
                end: to,
            }),
        }
        collapsed = false;
    }
    Ok(drawn)
}

/// Room for `more` pieces in `out`, within the request's output limit.
fn reserve<T>(
    out: &mut Vec<T>,
    more: usize,
    request: &HiddenLineRequest<'_>,
) -> Result<(), HiddenLineError> {
    if out.len().saturating_add(more) > request.limits.max_output_segments {
        return Err(GeomError::BudgetExceeded {
            resource: "hidden-line output segments",
        }
        .into());
    }
    out.try_reserve(more)
        .map_err(|_| GeomError::BudgetExceeded { resource: "memory" }.into())
}

/// The lines of a drawing that no mesh edge carries (`cuts`).
fn cut(
    phase: BroadPhase,
    request: &HiddenLineRequest<'_>,
    selection: CutLineSelection,
    options: &ExecutionOptions,
) -> Result<CutLineOutcome, HiddenLineError> {
    options.check_cancelled()?;
    let limits = request.limits;
    let Prepared {
        mut verts,
        tris,
        caps,
        clips,
        ranges,
        mut escalations,
        total_triangles,
        ..
    } = prepare(
        request.meshes,
        &request.view,
        request.region,
        SharedLimits {
            max_meshes: limits.max_meshes,
            max_source_vertices: limits.max_source_vertices,
            max_source_triangles: limits.max_source_triangles,
        },
        &ResourceNames::HIDDEN_LINES,
        options,
    )?;
    let perspective = request.view.projection == ViewProjection::Perspective;
    let broad = Broad::build_view(&tris, phase, perspective);
    let mut evidence = CutLineEvidence::input_mesh(request.meshes.len(), total_triangles);
    let mut work = Work::default();
    let mut found: Vec<Line> = Vec::new();
    let cuts = Cuts::new(
        request.meshes,
        ranges.iter().map(|range| range.triangles.clone()).collect(),
        &verts,
        &tris,
        &broad,
        (request.view.near, request.view.far),
        perspective,
    );
    let mut spent = Spent {
        pairs: &mut work.candidate_pairs,
        max_pairs: limits.max_candidate_pairs,
        escalations: &mut escalations,
        declared: SCRATCH_PER_ELEMENT.saturating_mul(verts.len().saturating_add(tris.len())),
    };
    if selection.intersections {
        cuts.crossings(&mut spent, options, &mut found)?;
    }
    evidence.intersections = found.len();
    if selection.caps {
        if let Some(near) = request.view.near {
            let kind = Kind::BelowNear(near);
            cuts.outlines(&caps, kind, Source::Cap, &mut spent, options, &mut found)?;
        }
        // Each plane with the solids it cuts, the near plane first.
        let mut planes: Vec<(Kind, &[Cap])> = Vec::with_capacity(clips.len() + 1);
        planes.extend(request.view.near.map(|n| (Kind::BelowNear(n), &caps[..])));
        for clip in &clips {
            let kind = Kind::Clip { plane: clip.plane };
            let source = |t| Source::ClipCap(clip.index, t);
            cuts.outlines(&clip.caps, kind, source, &mut spent, options, &mut found)?;
            planes.push((kind, &clip.caps));
        }
        let outlines = &found[evidence.intersections..];
        let mut edges = Vec::new();
        for (i, &(first, caps)) in planes.iter().enumerate() {
            for &(second, _) in &planes[i + 1..] {
                let both = (first, second);
                edges.extend(cuts.cap_edges(caps, both, outlines, &mut spent, options)?);
            }
        }
        // By mesh, and of one mesh in the order of the planes.
        edges.sort_by_key(|line| line.source);
        found.extend(edges);
    }
    evidence.cap_outlines = found.len() - evidence.intersections;
    let triangle = |t: usize| {
        let mesh = cuts.mesh_of(t);
        SourceTriangle {
            mesh: request.meshes[mesh].id,
            triangle: (t - ranges[mesh].triangles.start) as u32,
        }
    };
    let sources: Vec<(usize, CutLineSource)> = found
        .iter()
        .map(|line| match line.source {
            Source::Crossing(a, b) => {
                let (first, second) = (triangle(a), triangle(b));
                (
                    cuts.mesh_of(a),
                    CutLineSource::Intersection { first, second },
                )
            }
            Source::Cap(t) => {
                let triangle = triangle(t);
                (cuts.mesh_of(t), CutLineSource::Cap { triangle })
            }
            Source::ClipCap(plane, t) => {
                let triangle = triangle(t);
                let source = match plane {
                    0 => CutLineSource::ClipCap { triangle },
                    plane => CutLineSource::FurtherClipCap { plane, triangle },
                };
                (cuts.mesh_of(t), source)
            }
            Source::CapEdge(mesh) => {
                let id = request.meshes[mesh].id;
                (mesh, CutLineSource::CapEdge { mesh: id })
            }
        })
        .collect();

    // The ends of the lines are vertices of the scene like any other.
    let base = u32::try_from(verts.len())
        .ok()
        .filter(|_| u32::try_from(verts.len().saturating_add(2 * found.len())).is_ok())
        .ok_or(GeomError::BudgetExceeded {
            resource: "hidden-line source vertices",
        })?;
    verts.extend(found.into_iter().flat_map(|line| line.ends));
    let scene = Scene {
        verts: &verts,
        tris: &tris,
        near: request.view.near,
        far: request.view.far,
        region: request.region,
        caps: &caps,
        clips: &clips,
        broad: &broad,
        edge_on_occludes: true,
        perspective,
        count_see_through: true,
    };
    let mut lines: Vec<CutLine> = Vec::new();
    for (index, &(mesh, source)) in sources.iter().enumerate() {
        options.check_cancelled()?;
        let start = base + 2 * index as u32;
        let ends = [start, start + 1];
        let edge = DrawEdge {
            mesh,
            local: ends,
            ends,
            kind: EdgeKind::Boundary,
            bounds: Bounds::of(&verts, &ends),
        };
        let blame = |error: GeomError| match error {
            GeomError::Degenerate(_) => HiddenLineError::mesh(request.meshes[mesh].id, error),
            other => HiddenLineError::from(other),
        };
        let pieces =
            match resolve(&scene, &edge, limits.max_candidate_pairs, &mut work).map_err(blame)? {
                Resolved::Point => {
                    evidence.point_lines += 1;
                    continue;
                }
                Resolved::Clipped => {
                    evidence.clipped_lines += 1;
                    continue;
                }
                Resolved::Pieces(pieces) => pieces,
            };
        let drawn = round_pieces(&verts, ends, &pieces, request.edges.hidden).map_err(blame)?;
        evidence.collapsed_pieces += drawn.collapsed;
        reserve(&mut lines, drawn.pieces.len(), request)?;
        lines.extend(drawn.pieces.iter().map(|piece| {
            CutLine::new(source, piece.visibility, piece.start, piece.end)
                .with_seen_through(piece.seen_through)
        }));
    }
    let hidden = |line: &&CutLine| line.visibility == Visibility::Hidden;
    evidence.hidden_lines = lines.iter().filter(hidden).count();
    evidence.visible_lines = lines.len() - evidence.hidden_lines;
    evidence.candidate_pairs = work.candidate_pairs;
    evidence.exact_escalations = work.escalations + escalations;
    Ok(CutLineOutcome::new(request.view, lines, evidence))
}

/// The scalar provider with a linear-scan broad phase: the baseline the
/// benchmark times the BVH against, and the reference its candidates must
/// equal. Its output is identical to [`ScalarHiddenLines`]; it is slower on
/// large scenes. Not part of the supported API.
#[doc(hidden)]
#[derive(Debug, Default, Clone, Copy)]
pub struct ScanHiddenLines;

impl Backend for ScanHiddenLines {
    fn descriptor(&self) -> BackendDescriptor {
        BackendDescriptor::new(
            BackendId::new("scalar-hidden-lines-scan"),
            ExecutionTarget::PortableCpu,
        )
    }
}

impl MeshHiddenLines for ScanHiddenLines {
    fn scratch_requirement(&self) -> ScratchRequirement {
        ScalarHiddenLines.scratch_requirement()
    }

    fn cancellation_granularity(&self) -> CancellationGranularity {
        CancellationGranularity::Incremental
    }

    fn supports_projection(&self, projection: ViewProjection) -> bool {
        matches!(
            projection,
            ViewProjection::Orthographic | ViewProjection::Perspective
        )
    }

    fn supports_clip(&self) -> bool {
        true
    }

    fn max_clip_planes(&self) -> usize {
        MAX_CLIP_PLANES
    }

    fn supports_occlusion(&self, occlusion: Occlusion) -> bool {
        matches!(occlusion, Occlusion::Opaque | Occlusion::SeeThrough)
    }

    fn hidden_lines(
        &self,
        request: &HiddenLineRequest<'_>,
        options: &ExecutionOptions,
    ) -> Result<HiddenLineOutcome, HiddenLineError> {
        draw(BroadPhase::Scan, request, options)
    }

    fn cut_lines(
        &self,
        request: &HiddenLineRequest<'_>,
        selection: CutLineSelection,
        options: &ExecutionOptions,
    ) -> Result<CutLineOutcome, HiddenLineError> {
        cut(BroadPhase::Scan, request, selection, options)
    }
}
