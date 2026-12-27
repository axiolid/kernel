//! `ScalarSection::section_request` (ADR 0091): faces lying in the plane
//! become regions, and cut curves are transversal crossings only.
//!
//! The vertex classification and segment building are the legacy path's.
//! What differs is the treatment of an edge lying in the plane, by its
//! incident triangles:
//!
//! - two off-plane triangles whose third vertices lie on opposite sides: a
//!   cut segment between the edge's ends;
//! - two off-plane triangles on one side: a touching edge, counted and not
//!   emitted;
//! - an in-plane triangle: a region boundary, never a cut.
//!
//! In-plane faces are merged on an exact arrangement (`arrangement`,
//! `regions`, ADR 0093). A cut request also refuses a region edge that bounds
//! the cut while in-plane faces cover the plane on the cut's side of it.
//!
//! A `SectionRole::Sheet` may be open. A mesh edge lying in the plane with one
//! incident triangle is then either a region boundary (the triangle is in the
//! plane) or a touching edge (it is off the plane), and a chain can end on a
//! boundary edge or boundary vertex of the mesh. A solid refuses an edge with
//! one incident triangle.

use std::collections::{BTreeMap, BTreeSet};

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult, Operation, Sign};
use axiolid_mesh::TriMesh;
use axiolid_mesh_section_contract::{
    CutRegionLimits, PlaneSection, PlaneSectionEvidence, SectionRequest, SectionRole,
    REFUSED_CROSSING_CUT_RINGS,
};

use super::arrangement::{Class, InPlaneArrangement};
use super::chains::{assemble_chains, has_adjacent_duplicate, written_chains, ChainContext};
use super::cut_regions::{build_cut_regions, Cut, CutInputs};
use super::plane_points::PlanePoints;
use super::regions::{build_regions, InPlaneTriangle, Projection, Regions};
use super::settle::{settle, Drafts, Limits, Settled};
use super::{
    check_source_limits, classify_vertices, insert_segment, internal_topology_error, mesh_index,
    opposite, Classification, EdgeKey, ExactSectionPlane, NodeKey, ScalarSection, Segment,
};
use crate::orient3::orient3d;

/// A triangle incident to a mesh edge that lies in the plane.
#[derive(Debug, Clone, Copy)]
enum Incidence {
    /// An off-plane triangle with its third vertex on this side; the cut along
    /// the edge runs from the first vertex to the second.
    Off(Sign, u32, u32),
    /// An in-plane triangle with its facing.
    In(Sign),
}

/// A refusal of the cut by name.
fn refused(input: &'static str) -> GeomError {
    GeomError::UnsupportedInput {
        backend: ScalarSection::ID,
        operation: Operation::MeshPlaneSection,
        input,
    }
}

/// Whether a region edge bounds the cut (ADR 0092): the off-plane triangle
/// next to it leaves the plane on the side opposite the region's material.
/// `facing` is positive for a face whose material lies below the plane, and
/// `third` is negative for a triangle that rises above it.
fn region_edge_borders_cut(facing: Sign, third: Sign) -> bool {
    opposite(facing, third)
}

pub(super) fn plane_section(
    mesh: &TriMesh,
    request: &SectionRequest,
    options: &ExecutionOptions,
) -> GeomResult<PlaneSection> {
    plane_section_of(mesh, request, options, &mut Shared::default(), None)
}

/// What the sections of one mesh have in common.
#[derive(Debug, Default)]
pub(super) struct Shared {
    /// A place for every vertex. Only those of the plane at hand's triangles are
    /// that plane's.
    classes: Vec<Classification>,
    /// The mesh's boundary, once a sheet's section asked for it.
    boundary: Option<Boundary>,
}

/// [`plane_section`], looking only at the triangles and further vertices in `near`
/// where it is given: no other triangle may meet the plane.
pub(super) fn plane_section_of(
    mesh: &TriMesh,
    request: &SectionRequest,
    options: &ExecutionOptions,
    shared: &mut Shared,
    near: Option<(&[u32], &[u32])>,
) -> GeomResult<PlaneSection> {
    options.check_cancelled()?;
    let limits = request.limits;
    check_source_limits(mesh, limits)?;

    let frame = request.frame;
    let plane = ExactSectionPlane::new(frame)?;
    let projection = Projection::new(&plane)?;
    let mut exact = PlanePoints::new(&plane, projection)?;
    let corners = |triangle: u32| {
        let first = 3 * triangle as usize;
        [0, 1, 2].map(|corner| mesh.indices[first + corner])
    };
    match near {
        None => shared.classes = classify_vertices(mesh, plane)?,
        Some((triangles, loose)) => {
            let unread = Classification {
                sign: Sign::Zero,
                distance: f64::NAN,
            };
            shared.classes.resize(mesh.positions.len(), unread);
            let of_triangles = triangles.iter().flat_map(|&triangle| corners(triangle));
            for vertex in of_triangles.chain(loose.iter().copied()) {
                let vertex = mesh_index(vertex)?;
                shared.classes[vertex] = plane.classify(mesh.positions[vertex])?;
            }
        }
    }
    let sheet = match request.role {
        SectionRole::Solid => false,
        SectionRole::Sheet => true,
        _ => {
            return Err(GeomError::Unsupported {
                backend: ScalarSection::ID,
                operation: Operation::MeshPlaneSection,
            })
        }
    };
    if sheet && request.cut_regions.is_some() {
        return Err(GeomError::InvalidInput(
            "cut regions need SectionRole::Solid: a sheet has no inside".into(),
        ));
    }
    let no_boundary = Boundary::default();
    if sheet && shared.boundary.is_none() {
        shared.boundary = Some(Boundary::of(mesh, options)?);
    }
    let boundary = match &shared.boundary {
        Some(boundary) if sheet => boundary,
        _ => &no_boundary,
    };
    let classifications = &shared.classes;

    let mut segments = BTreeSet::<Segment>::new();
    let mut on_plane_edges = BTreeMap::<EdgeKey, Vec<Incidence>>::new();
    let mut in_plane = Vec::new();
    // Per segment, whether the cut runs from its first node to its second with
    // the solid on its left. The triangles are outward oriented, so the cut
    // leaves a triangle's boundary where the winding goes from above the plane
    // (negative `orient3d`) to below it, and enters where it goes back up.
    let mut directions = BTreeMap::<Segment, bool>::new();
    // Third vertices of the triangles on each crossing edge.
    let mut crossing_thirds = BTreeMap::<EdgeKey, Vec<u32>>::new();
    let all = 0..if near.is_some() {
        0
    } else {
        mesh.triangle_count()
    };
    let some = near.map_or(&[][..], |(triangles, _)| triangles);
    for triangle_index in all.chain(some.iter().map(|&triangle| triangle as usize)) {
        let triangle = corners(triangle_index as u32);
        options.check_cancelled()?;
        let vertices = [
            mesh_index(triangle[0])?,
            mesh_index(triangle[1])?,
            mesh_index(triangle[2])?,
        ];
        let signs = vertices.map(|index| classifications[index].sign);
        let zero_count = signs.iter().filter(|&&sign| sign == Sign::Zero).count();
        match zero_count {
            3 => {
                let in_plane_triangle =
                    InPlaneTriangle::new(mesh, projection, triangle_index, triangle)?;
                let facing = in_plane_triangle.facing;
                in_plane.push(in_plane_triangle);
                for (from, to) in [(0, 1), (1, 2), (2, 0)] {
                    on_plane_edges
                        .entry(EdgeKey::new(triangle[from], triangle[to]))
                        .or_default()
                        .push(Incidence::In(facing));
                }
            }
            2 => {
                let mut zeros = triangle
                    .into_iter()
                    .zip(signs)
                    .filter_map(|(index, sign)| (sign == Sign::Zero).then_some(index));
                let left = zeros.next().ok_or_else(internal_topology_error)?;
                let right = zeros.next().ok_or_else(internal_topology_error)?;
                let corner = (0..3)
                    .find(|&corner| signs[corner] != Sign::Zero)
                    .ok_or_else(internal_topology_error)?;
                let third = signs[corner];
                // The winding order of the two on-plane vertices. Above the
                // plane the cut follows it; below, it runs against it.
                let (first, second) = (triangle[(corner + 1) % 3], triangle[(corner + 2) % 3]);
                let (from, to) = if third == Sign::Negative {
                    (first, second)
                } else {
                    (second, first)
                };
                on_plane_edges
                    .entry(EdgeKey::new(left, right))
                    .or_default()
                    .push(Incidence::Off(third, from, to));
            }
            1 => {
                let zero_corner = (0..3)
                    .find(|&corner| signs[corner] == Sign::Zero)
                    .ok_or_else(internal_topology_error)?;
                let (first, second) = match zero_corner {
                    0 => (1, 2),
                    1 => (0, 2),
                    2 => (0, 1),
                    _ => return Err(internal_topology_error()),
                };
                if opposite(signs[first], signs[second]) {
                    let vertex = NodeKey::Vertex(triangle[zero_corner]);
                    let edge = EdgeKey::new(triangle[first], triangle[second]);
                    let segment = Segment::new(vertex, NodeKey::Edge(edge))?;
                    insert_segment(&mut segments, segment, limits)?;
                    // The winding runs zero corner, next, previous; the edge
                    // is crossed from the next to the previous vertex.
                    let next = (zero_corner + 1) % 3;
                    if signs[next] == Sign::Negative {
                        record_direction(&mut directions, NodeKey::Edge(edge), vertex)?;
                    } else {
                        record_direction(&mut directions, vertex, NodeKey::Edge(edge))?;
                    }
                    crossing_thirds
                        .entry(edge)
                        .or_default()
                        .push(triangle[zero_corner]);
                }
            }
            0 => {
                let mut crossing = [None, None];
                let mut crossing_count = 0usize;
                for (left, right) in [(0, 1), (1, 2), (2, 0)] {
                    if opposite(signs[left], signs[right]) {
                        if crossing_count >= crossing.len() {
                            return Err(internal_topology_error());
                        }
                        let edge = EdgeKey::new(triangle[left], triangle[right]);
                        // The cut starts on the edge that goes from above to below.
                        crossing[crossing_count] =
                            Some((NodeKey::Edge(edge), signs[left] == Sign::Negative));
                        crossing_thirds
                            .entry(edge)
                            .or_default()
                            .push(triangle[3 - left - right]);
                        crossing_count += 1;
                    }
                }
                match (crossing[0], crossing[1]) {
                    (Some((first, first_starts)), Some((second, _))) => {
                        insert_segment(&mut segments, Segment::new(first, second)?, limits)?;
                        if first_starts {
                            record_direction(&mut directions, first, second)?;
                        } else {
                            record_direction(&mut directions, second, first)?;
                        }
                    }
                    (None, None) => {}
                    _ => return Err(internal_topology_error()),
                }
            }
            _ => return Err(internal_topology_error()),
        }
    }

    // Region edges that bound the cut, directed with the material on the left.
    let mut cut_edges = BTreeSet::<(u32, u32)>::new();
    let mut touching_edges = 0usize;
    for (edge, incidences) in on_plane_edges {
        options.check_cancelled()?;
        match incidences.as_slice() {
            [Incidence::Off(first, from, to), Incidence::Off(second, _, _)] => {
                if opposite(*first, *second) {
                    insert_segment(
                        &mut segments,
                        Segment::new(NodeKey::Vertex(edge.0), NodeKey::Vertex(edge.1))?,
                        limits,
                    )?;
                    record_direction(
                        &mut directions,
                        NodeKey::Vertex(*from),
                        NodeKey::Vertex(*to),
                    )?;
                } else {
                    touching_edges += 1;
                }
            }
            [Incidence::In(facing), Incidence::Off(third, from, to)]
            | [Incidence::Off(third, from, to), Incidence::In(facing)] => {
                if region_edge_borders_cut(*facing, *third) {
                    cut_edges.insert((*from, *to));
                }
            }
            [Incidence::In(_), Incidence::In(_)] => {}
            // Boundary edges of a sheet: a region boundary, or an edge the
            // sheet touches the plane in.
            [Incidence::In(_)] if sheet => {}
            [Incidence::Off(..)] if sheet => touching_edges += 1,
            _ => {
                return Err(GeomError::NotManifold(format!(
                    "on-plane mesh edge {:?} has {} incident triangles",
                    edge,
                    incidences.len()
                )))
            }
        }
    }

    let in_plane_triangles = in_plane.len();
    let region_vertices: BTreeSet<u32> = in_plane
        .iter()
        .flat_map(|triangle| triangle.vertices)
        .collect();
    let arrangement = InPlaneArrangement::build(
        mesh,
        classifications,
        &in_plane,
        &mut exact,
        request.region_limits.max_in_plane_pairs,
        options,
    )?;
    let segment_vertices: BTreeSet<u32> = segments
        .iter()
        .flat_map(|&Segment(left, right)| [left, right])
        .filter_map(|node| match node {
            NodeKey::Vertex(vertex) => Some(vertex),
            NodeKey::Edge(_) => None,
        })
        .collect();
    let Regions {
        regions,
        ring_vertices,
        both_rings,
        drafts: region_drafts,
        pairs: in_plane_pairs,
    } = build_regions(
        &arrangement,
        &mut exact,
        &segment_vertices,
        request.region_limits,
        options,
    )?;
    let coplanar_edges = coplanar_crossing_edges(mesh, &crossing_thirds)?;
    let mut meeting = BTreeMap::<u32, usize>::new();
    for &Segment(left, right) in &segments {
        for node in [left, right] {
            if let NodeKey::Vertex(vertex) = node {
                *meeting.entry(vertex).or_default() += 1;
            }
        }
    }
    let saddles: BTreeSet<u32> = meeting
        .into_iter()
        .filter_map(|(vertex, count)| (count > 2).then_some(vertex))
        .collect();
    let chain_context = ChainContext {
        mesh,
        classifications,
        projection,
        directions: &directions,
        coplanar_edges: &coplanar_edges,
        region_vertices: &region_vertices,
        saddles: &saddles,
        role: request.role,
        boundary_edges: &boundary.edges,
        boundary_vertices: &boundary.vertices,
    };
    let cut_inputs = CutInputs {
        chains: &chain_context,
        segments: &segments,
        region_edges: &cut_edges,
        region_ring_vertices: &ring_vertices,
    };
    let chain_drafts = assemble_chains(&cut_inputs, &mut exact, limits, options)?;
    let mut cut: Option<Cut> = None;
    if let Some(cut_limits) = request.cut_regions {
        // A region edge bounds the cut only if nothing covers the plane
        // on the cut's side of it: in-plane faces there mean the shells
        // overlap in volume.
        for &(from, to) in &cut_edges {
            options.check_cancelled()?;
            if arrangement
                .left_of(from, to)?
                .iter()
                .any(|&class| class != Class::Empty)
            {
                return Err(refused(REFUSED_CROSSING_CUT_RINGS));
            }
        }
        cut = Some(build_cut_regions(
            &cut_inputs,
            &both_rings,
            &mut exact,
            cut_limits,
            options,
        )?);
    }

    // On the grid: the exact points rounded once, unless that would change how
    // anything lies.
    let settle_limits = Limits {
        chains: limits,
        regions: request.region_limits,
        cut: request.cut_regions,
    };
    let settle_with = |cut: Option<&Cut>, exact: &mut PlanePoints| {
        let drafts = Drafts {
            regions: &region_drafts,
            chains: &chain_drafts,
            cut,
        };
        settle(&drafts, request.role, settle_limits, exact, options)
    };
    let mut settled = settle_with(cut.as_ref(), &mut exact)?;
    if let Settled::NeedsCut(snapping) = settled {
        // The chains of a solid run along the rings of its cut. Where those
        // cannot be told apart, the points rounded once have to do.
        let unbounded = CutRegionLimits::new(usize::MAX, usize::MAX, usize::MAX);
        let found = build_cut_regions(&cut_inputs, &both_rings, &mut exact, unbounded, options);
        settled = match found {
            Ok(cut) => settle_with(Some(&cut), &mut exact)?,
            Err(GeomError::Cancelled) => return Err(GeomError::Cancelled),
            Err(_) => Settled::AsRounded(snapping),
        };
    }
    let (chains, regions, cut_regions, snapping, pairs) = match settled {
        Settled::Retraced(retraced) => {
            let retraced = *retraced;
            let retraced_cut = request.cut_regions.map(|_| retraced.cut);
            let nested = cut.as_ref().map_or(0, |cut| cut.nested.pairs);
            let [more, cut_pairs] = retraced.pairs;
            let pairs = [in_plane_pairs + more, nested + cut_pairs];
            (
                retraced.chains,
                retraced.regions,
                retraced_cut,
                retraced.snapping,
                pairs,
            )
        }
        Settled::AsRounded(snapping) => {
            for region in &regions {
                for ring in std::iter::once(&region.outer).chain(&region.holes) {
                    if has_adjacent_duplicate(ring, true) {
                        return Err(GeomError::Degenerate(
                            "in-plane region collapsed under projection".into(),
                        ));
                    }
                }
            }
            let chains = written_chains(&chain_drafts, request.role, &mut exact)?;
            let pairs = cut.as_ref().map_or(0, |cut| cut.nested.pairs);
            let cut = cut.map(|cut| cut.nested.regions);
            for region in cut.iter().flatten() {
                for ring in std::iter::once(&region.outer).chain(&region.holes) {
                    if has_adjacent_duplicate(ring, true) {
                        return Err(GeomError::Degenerate(
                            "cut region collapsed under projection".into(),
                        ));
                    }
                }
            }
            (chains, regions, cut, snapping, [in_plane_pairs, pairs])
        }
        Settled::NeedsCut(_) => return Err(internal_topology_error()),
    };

    let evidence = PlaneSectionEvidence::input_mesh(mesh.triangle_count())
        .with_source_counts(in_plane_triangles, touching_edges, pairs[0])
        .with_in_plane_crossings(arrangement.crossings)
        .with_role(request.role, boundary.edges.len())
        .with_output(&chains, &regions)
        .with_cut_pairs(pairs[1])
        .with_cut_output(cut_regions.as_deref().unwrap_or_default())
        .with_snapping(snapping.displacement, snapping.rerouted_edges)
        .with_collapsed(
            snapping.collapsed_regions,
            snapping.collapsed_holes,
            snapping.collapsed_chains,
        );
    let section = PlaneSection::new(frame, chains, regions, evidence);
    Ok(match cut_regions {
        Some(cut) => section.with_cut_regions(cut),
        None => section,
    })
}

/// The boundary of a sheet: edges used by one triangle, and their vertices.
#[derive(Debug, Default)]
struct Boundary {
    edges: BTreeSet<EdgeKey>,
    vertices: BTreeSet<u32>,
}

impl Boundary {
    fn of(mesh: &TriMesh, options: &ExecutionOptions) -> GeomResult<Self> {
        let mut uses = BTreeMap::<EdgeKey, usize>::new();
        for triangle in mesh.triangles() {
            options.check_cancelled()?;
            for (from, to) in [(0, 1), (1, 2), (2, 0)] {
                *uses
                    .entry(EdgeKey::new(triangle[from], triangle[to]))
                    .or_default() += 1;
            }
        }
        let mut boundary = Self::default();
        for (edge, count) in uses {
            match count {
                1 => {
                    boundary.edges.insert(edge);
                    boundary.vertices.extend([edge.0, edge.1]);
                }
                2 => {}
                _ => {
                    return Err(GeomError::NotManifold(format!(
                        "mesh edge {edge:?} has {count} incident triangles"
                    )))
                }
            }
        }
        Ok(boundary)
    }
}

/// Record that the cut runs from `from` to `to`.
fn record_direction(
    directions: &mut BTreeMap<Segment, bool>,
    from: NodeKey,
    to: NodeKey,
) -> GeomResult<()> {
    let segment = Segment::new(from, to)?;
    directions.insert(segment, from == segment.0);
    Ok(())
}

/// Crossing edges whose two triangles are exactly coplanar: the four vertices
/// have a zero `orient3d`.
fn coplanar_crossing_edges(
    mesh: &TriMesh,
    thirds: &BTreeMap<EdgeKey, Vec<u32>>,
) -> GeomResult<BTreeSet<EdgeKey>> {
    let mut coplanar = BTreeSet::new();
    for (edge, thirds) in thirds {
        let [first, second] = thirds.as_slice() else {
            continue;
        };
        let point = |index: u32| -> GeomResult<_> { Ok(mesh.positions[mesh_index(index)?]) };
        let certified = orient3d(
            point(edge.0)?,
            point(edge.1)?,
            point(*first)?,
            point(*second)?,
        );
        if certified.sign() == Some(Sign::Zero) {
            coplanar.insert(*edge);
        }
    }
    Ok(coplanar)
}
