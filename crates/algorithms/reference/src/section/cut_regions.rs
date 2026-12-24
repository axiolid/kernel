//! Closed regions of a solid's cut (ADR 0092, #372).
//!
//! The cut is bounded by the cut chains and by the region edges the cut lies
//! across (`request.rs`). Both are directed with the material on the left, so
//! together they form a directed graph in which every node has as many
//! outgoing as incoming edges. Which edge links to which is decided on source
//! topology and exact source signs, never on coordinates:
//!
//! 1. Every cut segment is an edge in its recorded direction, tagged `Cut`;
//!    every bounding region edge is a vertex-to-vertex edge tagged `Region`.
//! 2. A node with unequal degrees breaks the topology. At a vertex with two
//!    or more outgoing edges the boundary meets itself (a pinch, #373). Its
//!    edges are ordered counter-clockwise in the frame by exact signs (the
//!    half-plane on the projected axes, then `orient`), outgoing and incoming
//!    edges alternate, and each incoming edge continues with the next
//!    outgoing edge clockwise, the one that opens its material wedge. Edges
//!    that do not alternate, or two of one direction along one ray, are
//!    refused as crossing rings; an edge in and an edge out along one ray as
//!    a pinch.
//! 3. Each closed walk is split wherever it comes back to a vertex, so no
//!    ring repeats a vertex: corners that touch give rings that touch there,
//!    and a hole that touches its outer ring stays a hole that touches it.
//!    Each region is one connected piece of the cut's inside, written as
//!    `axiolid-overlay` writes regions (ADR 0104). The chains are the runs of cut
//!    segments along these rings (#479), so they part where the rings do.
//! 4. A node of a ring is dropped when both its edges are cut segments and
//!    they are exactly collinear (`chains::is_droppable`), or when both are
//!    region edges and the region ring itself dropped the vertex. A junction
//!    of a cut segment and a region edge is a vertex of both outputs and
//!    stays, and so does a vertex where more than two cut segments meet.
//! 5. Every node gets its exact point (`plane_points`): a source vertex in the
//!    plane or the exact crossing of a source edge with it. `ring_nesting`
//!    decides on those points whether a ring is an outer ring or a hole and
//!    groups them; the returned coordinates only label the output.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult, Operation, Sign};
use axiolid_mesh_section_contract::{
    CutRegionLimits, REFUSED_CROSSING_CUT_RINGS, REFUSED_PINCHED_CUT_REGION,
};

use super::chains::{is_droppable, ChainContext};
use super::plane_points::PlanePoints;
use super::ring_nesting::{nest_rings, Nested, TracedRing};
use super::{internal_topology_error, NodeKey, ScalarSection, Segment};

/// What an edge of the cut graph is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Link {
    /// A cut segment.
    Cut,
    /// An edge of an in-plane region that the cut lies across.
    Region,
}

/// What ring tracing needs besides the chain context.
pub(super) struct CutInputs<'a> {
    pub(super) chains: &'a ChainContext<'a>,
    pub(super) segments: &'a BTreeSet<Segment>,
    /// Region edges that bound the cut, directed with the material on the left.
    pub(super) region_edges: &'a BTreeSet<(u32, u32)>,
    /// Source vertices the in-plane regions keep on their rings.
    pub(super) region_ring_vertices: &'a BTreeSet<u32>,
}

/// One directed edge of the cut graph, with the material on its left.
#[derive(Debug, Clone, Copy)]
struct CutEdge {
    from: NodeKey,
    to: NodeKey,
    link: Link,
}

fn refused(input: &'static str) -> GeomError {
    GeomError::UnsupportedInput {
        backend: ScalarSection::ID,
        operation: Operation::MeshPlaneSection,
        input,
    }
}

/// The edges of the cut graph: cut segments in their recorded direction, then
/// bounding region edges, both in their set order.
fn cut_edges(inputs: &CutInputs<'_>) -> GeomResult<Vec<CutEdge>> {
    let mut edges = Vec::with_capacity(inputs.segments.len() + inputs.region_edges.len());
    for &segment in inputs.segments {
        let Segment(left, right) = segment;
        let forward = *inputs
            .chains
            .directions
            .get(&segment)
            .ok_or_else(internal_topology_error)?;
        let (from, to) = if forward {
            (left, right)
        } else {
            (right, left)
        };
        edges.push(CutEdge {
            from,
            to,
            link: Link::Cut,
        });
    }
    for &(from, to) in inputs.region_edges {
        edges.push(CutEdge {
            from: NodeKey::Vertex(from),
            to: NodeKey::Vertex(to),
            link: Link::Region,
        });
    }
    Ok(edges)
}

/// Incoming and outgoing edges of one node.
#[derive(Default)]
struct Incident {
    incoming: Vec<usize>,
    outgoing: Vec<usize>,
}

/// The edge that follows each edge, before rings are split at repeated
/// vertices.
fn successors(
    ctx: &ChainContext<'_>,
    edges: &[CutEdge],
    exact: &mut PlanePoints,
    options: &ExecutionOptions,
) -> GeomResult<Vec<usize>> {
    let mut nodes = BTreeMap::<NodeKey, Incident>::new();
    for (index, edge) in edges.iter().enumerate() {
        nodes.entry(edge.from).or_default().outgoing.push(index);
        nodes.entry(edge.to).or_default().incoming.push(index);
    }
    let mut next = vec![usize::MAX; edges.len()];
    for (&node, incident) in &nodes {
        options.check_cancelled()?;
        if incident.incoming.len() != incident.outgoing.len() {
            return Err(internal_topology_error());
        }
        match (node, incident.outgoing.as_slice()) {
            (_, &[only]) => next[incident.incoming[0]] = only,
            (NodeKey::Edge(_), _) => return Err(internal_topology_error()),
            (NodeKey::Vertex(_), _) => {
                for (into, onward) in pair_at_pinch(ctx, edges, exact, node, incident)? {
                    next[into] = onward;
                }
            }
        }
    }
    Ok(next)
}

/// An edge at a pinch vertex, seen from the vertex.
struct Spoke {
    edge: usize,
    /// Whether the edge ends at the vertex.
    incoming: bool,
    /// The exact point of its other end.
    towards: usize,
    /// Whether that end lies in the lower half-plane around the vertex:
    /// below it on the second projected axis, or level and not after it on
    /// the first.
    lower: bool,
}

/// The edges at a vertex counter-clockwise in the frame around it.
fn spokes_around(
    ctx: &ChainContext<'_>,
    edges: &[CutEdge],
    exact: &mut PlanePoints,
    node: NodeKey,
    incident: &Incident,
) -> GeomResult<Vec<Spoke>> {
    let here = exact.node(ctx.mesh, ctx.classifications, node)?;
    let mut spokes = Vec::with_capacity(2 * incident.outgoing.len());
    for (list, incoming) in [(&incident.incoming, true), (&incident.outgoing, false)] {
        for &edge in list {
            let far = if incoming {
                edges[edge].from
            } else {
                edges[edge].to
            };
            let towards = exact.node(ctx.mesh, ctx.classifications, far)?;
            if exact.same(towards, here)? {
                return Err(GeomError::Degenerate(
                    "an edge without a length meets a pinch of the cut".into(),
                ));
            }
            let upper = match exact.compare(towards, here, 1)? {
                Ordering::Greater => true,
                Ordering::Equal => exact.compare(towards, here, 0)? == Ordering::Greater,
                Ordering::Less => false,
            };
            spokes.push(Spoke {
                edge,
                incoming,
                towards,
                lower: !upper,
            });
        }
    }
    // Insertion sort: the comparison is fallible and a pinch has few edges.
    for index in 1..spokes.len() {
        let mut at = index;
        while at > 0 && spoke_before(exact, here, &spokes[at], &spokes[at - 1])? {
            spokes.swap(at, at - 1);
            at -= 1;
        }
    }
    Ok(spokes)
}

/// Pair the edges at a vertex where the boundary meets itself: around the
/// vertex, counter-clockwise in the frame, outgoing and incoming edges
/// alternate, and the material lies in the wedge from an outgoing edge to the
/// next incoming one. Each incoming edge continues with the outgoing edge that
/// opens its wedge, the next outgoing edge clockwise.
fn pair_at_pinch(
    ctx: &ChainContext<'_>,
    edges: &[CutEdge],
    exact: &mut PlanePoints,
    node: NodeKey,
    incident: &Incident,
) -> GeomResult<Vec<(usize, usize)>> {
    let spokes = spokes_around(ctx, edges, exact, node, incident)?;
    let count = spokes.len();
    for index in 0..count {
        if spokes[index].incoming == spokes[(index + 1) % count].incoming {
            return Err(refused(REFUSED_CROSSING_CUT_RINGS));
        }
    }
    Ok(spokes
        .iter()
        .enumerate()
        .filter(|(_, spoke)| spoke.incoming)
        .map(|(index, spoke)| (spoke.edge, spokes[(index + count - 1) % count].edge))
        .collect())
}

/// Whether spoke `a` comes before spoke `b` counter-clockwise from the
/// direction of the frame's positive first projected axis.
fn spoke_before(exact: &PlanePoints, here: usize, a: &Spoke, b: &Spoke) -> GeomResult<bool> {
    if a.lower != b.lower {
        return Ok(!a.lower);
    }
    match exact.orient(here, a.towards, b.towards)? {
        Sign::Positive => Ok(true),
        Sign::Negative => Ok(false),
        // Two edges of one direction along one ray: their material overlaps.
        _ if a.incoming == b.incoming => Err(refused(REFUSED_CROSSING_CUT_RINGS)),
        // An edge in and an edge out along one ray: their pairing is not
        // decided.
        _ => Err(refused(REFUSED_PINCHED_CUT_REGION)),
    }
}

/// The closed walks of the successor map, from the smallest unused edge.
fn walks(next: &[usize], options: &ExecutionOptions) -> GeomResult<Vec<Vec<usize>>> {
    let mut used = vec![false; next.len()];
    let mut walks = Vec::new();
    for start in 0..next.len() {
        if used[start] {
            continue;
        }
        options.check_cancelled()?;
        let mut walk = Vec::new();
        let mut edge = start;
        loop {
            if used[edge] {
                return Err(internal_topology_error());
            }
            used[edge] = true;
            walk.push(edge);
            edge = *next.get(edge).ok_or_else(internal_topology_error)?;
            if edge == start {
                break;
            }
        }
        walks.push(walk);
    }
    Ok(walks)
}

/// Split a closed walk wherever it comes back to a vertex it left before, so
/// that no ring visits a vertex twice.
fn split_walk(edges: &[CutEdge], walk: &[usize], rings: &mut Vec<Vec<usize>>) {
    let mut stack: Vec<usize> = Vec::with_capacity(walk.len());
    let mut position = BTreeMap::<NodeKey, usize>::new();
    for &edge in walk {
        let node = edges[edge].from;
        if let Some(&at) = position.get(&node) {
            let ring = stack.split_off(at);
            for &done in &ring {
                position.remove(&edges[done].from);
            }
            rings.push(ring);
        }
        position.insert(node, stack.len());
        stack.push(edge);
    }
    rings.push(stack);
}

/// The rings of the cut's boundary as edges in order, none visiting a vertex twice.
fn trace_rings(
    inputs: &CutInputs<'_>,
    edges: &[CutEdge],
    exact: &mut PlanePoints,
    options: &ExecutionOptions,
) -> GeomResult<Vec<Vec<usize>>> {
    let next = successors(inputs.chains, edges, exact, options)?;
    let mut traced = Vec::new();
    for walk in walks(&next, options)? {
        split_walk(edges, &walk, &mut traced);
    }
    Ok(traced)
}

/// The nodes of the chains of a solid's cut whose boundary meets itself at a
/// vertex (#479), and whether each closes: the runs of cut segments along the
/// rings, so that a chain and the ring beside it part at the same vertices.
pub(super) fn runs_of_rings(
    inputs: &CutInputs<'_>,
    exact: &mut PlanePoints,
    options: &ExecutionOptions,
) -> GeomResult<Vec<(Vec<NodeKey>, bool)>> {
    let edges = cut_edges(inputs)?;
    let mut runs = Vec::new();
    for ring in trace_rings(inputs, &edges, exact, options)? {
        let count = ring.len();
        let link = |index: usize| edges[ring[index % count]].link;
        let Some(region) = (0..count).find(|&index| link(index) == Link::Region) else {
            runs.push((ring.iter().map(|&edge| edges[edge].from).collect(), true));
            continue;
        };
        let mut run = Vec::new();
        for index in region + 1..=region + count {
            let edge = edges[ring[index % count]];
            if edge.link == Link::Cut {
                if run.is_empty() {
                    run.push(edge.from);
                }
                run.push(edge.to);
            } else if !run.is_empty() {
                runs.push((std::mem::take(&mut run), false));
            }
        }
    }
    Ok(runs)
}

/// The cut segments of a sheet that go on into each other at a vertex where more
/// than two meet, as pairs of their other ends; `None` where they cannot be told
/// apart (#479).
///
/// A sheet has no inside, but its faces point one way: around the vertex the
/// segments leave and arrive in turn, and one that arrives goes on with the next
/// that leaves clockwise, as along the ring of a solid ([`pair_at_pinch`]). At the
/// sheet's own boundary one may be left over and ends there, and at an in-plane
/// region those whose neighbour is the region's edge. Anything else is a sheet
/// that passes through itself.
pub(super) fn pair_at_saddle(
    inputs: &CutInputs<'_>,
    exact: &mut PlanePoints,
    vertex: u32,
) -> GeomResult<Option<Vec<(NodeKey, NodeKey)>>> {
    let node = NodeKey::Vertex(vertex);
    let ctx = inputs.chains;
    let edges: Vec<CutEdge> = cut_edges(inputs)?
        .into_iter()
        .filter(|edge| edge.from == node || edge.to == node)
        .collect();
    let mut incident = Incident::default();
    for (index, edge) in edges.iter().enumerate() {
        if edge.to == node {
            incident.incoming.push(index);
        } else {
            incident.outgoing.push(index);
        }
    }
    let spokes = match spokes_around(ctx, &edges, exact, node, &incident) {
        Err(GeomError::UnsupportedInput { .. }) => return Ok(None),
        spokes => spokes?,
    };
    let count = spokes.len();
    let mut left = edges.iter().filter(|edge| edge.link == Link::Cut).count();
    let mut pairs = Vec::new();
    for (index, spoke) in spokes.iter().enumerate() {
        let onward = &spokes[(index + count - 1) % count];
        let (into, out) = (edges[spoke.edge], edges[onward.edge]);
        if spoke.incoming && !onward.incoming && (into.link, out.link) == (Link::Cut, Link::Cut) {
            pairs.push((into.from, out.to));
            left -= 2;
        }
    }
    let told = if ctx.region_vertices.contains(&vertex) {
        true
    } else if ctx.boundary_vertices.contains(&vertex) {
        left <= 1
    } else {
        left == 0
    };
    Ok(told.then_some(pairs))
}

/// A ring of the cut on its exact points, no two neighbours at one position.
#[derive(Debug, Clone)]
pub(super) struct CutRing {
    pub(super) nodes: Vec<usize>,
    /// Per node, whether the edge that leaves it is a cut segment, and not an
    /// edge of a region.
    pub(super) cut: Vec<bool>,
}

/// The rings of a solid's cut.
fn cut_rings(
    inputs: &CutInputs<'_>,
    exact: &mut PlanePoints,
    options: &ExecutionOptions,
) -> GeomResult<Vec<CutRing>> {
    let ctx = inputs.chains;
    let edges = cut_edges(inputs)?;
    let traced = trace_rings(inputs, &edges, exact, options)?;

    let mut rings = Vec::new();
    for ring_edges in &traced {
        options.check_cancelled()?;
        let count = ring_edges.len();
        let path: Vec<(NodeKey, Link)> = (0..count)
            .map(|index| {
                (
                    edges[ring_edges[index]].from,
                    edges[ring_edges[(index + count - 1) % count]].link,
                )
            })
            .collect();
        let ring = simplified_ring(inputs, &path)?;
        if ring.len() < 3 {
            return Err(GeomError::Degenerate(
                "cut region collapsed below three vertices".into(),
            ));
        }
        let mut nodes = Vec::with_capacity(ring.len());
        let mut cut = Vec::with_capacity(ring.len());
        for &(node, link) in &ring {
            let node = exact.node(ctx.mesh, ctx.classifications, node)?;
            match nodes.last() {
                // An edge without a length: the next one leaves from here.
                Some(&last) if exact.same(last, node)? => {
                    cut.pop();
                }
                _ => nodes.push(node),
            }
            cut.push(link == Link::Cut);
        }
        if nodes.len() > 1 && exact.same(nodes[0], nodes[nodes.len() - 1])? {
            nodes.pop();
            cut.pop();
        }
        if nodes.len() < 3 {
            return Err(GeomError::Degenerate(
                "cut region ring has no signed area".into(),
            ));
        }
        // A ring whose vertices are all collinear has no area; the nesting
        // relies on a turn at its smallest vertex.
        let mut turns = false;
        for &node in &nodes[2..] {
            if exact.orient(nodes[0], nodes[1], node)? != Sign::Zero {
                turns = true;
                break;
            }
        }
        if !turns {
            return Err(GeomError::Degenerate(
                "cut region ring has no signed area".into(),
            ));
        }
        rings.push(CutRing { nodes, cut });
    }
    Ok(rings)
}

/// The cut of a solid.
#[derive(Debug)]
pub(super) struct Cut {
    /// The rings of its transversal part, then those of its `Both` regions.
    pub(super) rings: Vec<CutRing>,
    /// How many of them are of its transversal part.
    pub(super) transversal: usize,
    pub(super) nested: Nested,
}

/// The cut regions of a solid, from the rings of its cut and those of its
/// `Both` regions.
pub(super) fn build_cut_regions(
    inputs: &CutInputs<'_>,
    both: &[TracedRing],
    exact: &mut PlanePoints,
    limits: CutRegionLimits,
    options: &ExecutionOptions,
) -> GeomResult<Cut> {
    let mut rings = cut_rings(inputs, exact, options)?;
    let transversal = rings.len();
    let mut traced = Vec::with_capacity(transversal + both.len());
    for ring in &rings {
        traced.push(TracedRing {
            nodes: ring.nodes.clone(),
            points: exact.outputs(&ring.nodes)?,
        });
    }
    traced.extend(both.iter().cloned());
    rings.extend(both.iter().map(|ring| CutRing {
        nodes: ring.nodes.clone(),
        cut: vec![false; ring.nodes.len()],
    }));
    let nested = nest_rings(exact, traced, limits, options)?;
    Ok(Cut {
        rings,
        transversal,
        nested,
    })
}

/// The nodes of a traced ring that remain after dropping the redundant ones,
/// each with what the edge that leaves it is.
fn simplified_ring(
    inputs: &CutInputs<'_>,
    path: &[(NodeKey, Link)],
) -> GeomResult<Vec<(NodeKey, Link)>> {
    let count = path.len();
    let mut kept = Vec::with_capacity(count);
    for (index, &(node, entered)) in path.iter().enumerate() {
        let (next, leaves) = path[(index + 1) % count];
        let previous = path[(index + count - 1) % count].0;
        let droppable = match (entered, leaves) {
            (Link::Cut, Link::Cut) => is_droppable(inputs.chains, previous, node, next)?,
            (Link::Region, Link::Region) => match node {
                NodeKey::Vertex(vertex) => !inputs.region_ring_vertices.contains(&vertex),
                NodeKey::Edge(_) => return Err(internal_topology_error()),
            },
            // A junction is a vertex of both the chain and the region.
            _ => false,
        };
        if !droppable {
            kept.push((node, leaves));
        }
    }
    Ok(kept)
}

#[cfg(test)]
mod tests {
    use axiolid_core::{Frame3, Point2, Point3, Tolerance, Vec3};
    use axiolid_mesh::TriMesh;
    use axiolid_mesh_section_contract::{CutRegion, SectionLimits, SectionRole};

    use super::super::chains::{assemble_chains, written_chains};
    use super::super::regions::Projection;
    use super::super::{classify_vertices, ExactSectionPlane};
    use super::*;

    /// Source vertices on the plane z = 0, all cut-segment nodes:
    /// 0 = (0,0), 1 = (1,0), 2 = (2,0), 3 = (2,1), 4 = (0,1), 5 = (-1,0).
    /// Vertex 1 lies exactly between 0 and 2, on the line y = 0.
    fn positions() -> Vec<Point3> {
        [
            (0.0, 0.0),
            (1.0, 0.0),
            (2.0, 0.0),
            (2.0, 1.0),
            (0.0, 1.0),
            (-1.0, 0.0),
        ]
        .map(|(x, y)| Point3::new(x, y, 0.0))
        .to_vec()
    }

    fn vertex(index: u32) -> NodeKey {
        NodeKey::Vertex(index)
    }

    /// Cut paths (closed or open) and region runs over `positions`, traced
    /// with the given ring vertices and region vertices.
    fn trace(
        positions: Vec<Point3>,
        cut_paths: &[(&[u32], bool)],
        region_runs: &[&[u32]],
        ring_vertices: &[u32],
        region_vertices: &[u32],
    ) -> GeomResult<(Vec<CutRegion>, usize)> {
        traced(
            positions,
            cut_paths,
            region_runs,
            ring_vertices,
            region_vertices,
        )
        .map(|(regions, pairs, _)| (regions, pairs))
    }

    /// [`trace`], with the points of the chains and whether each closes.
    #[allow(clippy::type_complexity)]
    fn traced(
        positions: Vec<Point3>,
        cut_paths: &[(&[u32], bool)],
        region_runs: &[&[u32]],
        ring_vertices: &[u32],
        region_vertices: &[u32],
    ) -> GeomResult<(Vec<CutRegion>, usize, Vec<(Vec<Point2>, bool)>)> {
        let mesh = TriMesh::new(positions, vec![]);
        let frame = Frame3 {
            origin: Point3::ZERO,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        let plane = ExactSectionPlane::new(frame).expect("plane");
        let mut segments = BTreeSet::new();
        let mut directions = BTreeMap::new();
        for &(path, closed) in cut_paths {
            let count = if closed { path.len() } else { path.len() - 1 };
            for index in 0..count {
                let (from, to) = (vertex(path[index]), vertex(path[(index + 1) % path.len()]));
                let segment = Segment::new(from, to).expect("segment");
                directions.insert(segment, from == segment.0);
                segments.insert(segment);
            }
        }
        let region_edges: BTreeSet<(u32, u32)> = region_runs
            .iter()
            .flat_map(|run| run.windows(2).map(|pair| (pair[0], pair[1])))
            .collect();
        let region_vertices: BTreeSet<u32> = region_vertices.iter().copied().collect();
        let ring_vertices: BTreeSet<u32> = ring_vertices.iter().copied().collect();
        let classifications = classify_vertices(&mesh, plane).expect("classes");
        let chains = ChainContext {
            mesh: &mesh,
            classifications: &classifications,
            projection: Projection::new(&plane).expect("projection"),
            directions: &directions,
            coplanar_edges: &BTreeSet::new(),
            region_vertices: &region_vertices,
            saddles: &BTreeSet::new(),
            role: SectionRole::Solid,
            boundary_edges: &BTreeSet::new(),
            boundary_vertices: &BTreeSet::new(),
        };
        let inputs = CutInputs {
            chains: &chains,
            segments: &segments,
            region_edges: &region_edges,
            region_ring_vertices: &ring_vertices,
        };
        let mut exact = PlanePoints::new(&plane, chains.projection).expect("points");
        let options = ExecutionOptions::new(Tolerance::METRE);
        let limits = CutRegionLimits::new(10, 100, 1_000);
        let cut = build_cut_regions(&inputs, &[], &mut exact, limits, &options)?;
        let (regions, pairs) = (cut.nested.regions, cut.nested.pairs);
        let limits = SectionLimits::new(100, 100, 100, 10);
        let drafts = assemble_chains(&inputs, &mut exact, limits, &options)?;
        let runs = written_chains(&drafts, SectionRole::Solid, &mut exact)?
            .into_iter()
            .map(|chain| (chain.points.clone(), chain.is_closed()))
            .collect();
        Ok((regions, pairs, runs))
    }

    fn ring(points: &[(f64, f64)]) -> Vec<Point2> {
        points.iter().map(|&(x, y)| Point2::new(x, y)).collect()
    }

    #[test]
    fn a_chain_closes_along_a_region_edge() {
        // The chain runs 2 -> 3 -> 4 -> 0; the region edge 0 -> 2 closes it.
        let (regions, _) = trace(
            positions(),
            &[(&[2, 3, 4, 0], false)],
            &[&[0, 2]],
            &[0, 2],
            &[0, 2],
        )
        .expect("cut");
        assert_eq!(regions.len(), 1);
        assert_eq!(
            regions[0].outer,
            ring(&[(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)])
        );
        assert!(regions[0].holes.is_empty());
    }

    #[test]
    fn a_collinear_region_run_vertex_is_kept_only_if_the_region_ring_kept_it() {
        let run: &[&[u32]] = &[&[0, 1, 2]];
        let chain: &[(&[u32], bool)] = &[(&[2, 3, 4, 0], false)];
        let (dropped, _) = trace(positions(), chain, run, &[0, 2], &[0, 1, 2]).expect("cut");
        assert_eq!(
            dropped[0].outer,
            ring(&[(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)])
        );
        let (kept, _) = trace(positions(), chain, run, &[0, 1, 2], &[0, 1, 2]).expect("cut");
        assert_eq!(
            kept[0].outer,
            ring(&[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)])
        );
    }

    #[test]
    fn a_collinear_junction_of_a_chain_and_a_region_edge_stays() {
        // Region edge 0 -> 1, then the chain 1 -> 2 -> 3 -> 4 -> 0. Vertex 1
        // lies between 0 and 2 but is where the region ends.
        let (regions, _) = trace(
            positions(),
            &[(&[1, 2, 3, 4, 0], false)],
            &[&[0, 1]],
            &[0, 1],
            &[0, 1],
        )
        .expect("cut");
        assert_eq!(
            regions[0].outer,
            ring(&[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)])
        );
    }

    #[test]
    fn a_ring_with_no_area_is_degenerate() {
        // Vertex 1 is protected, so the three collinear vertices stay.
        let flat = trace(positions(), &[(&[0, 1, 2], true)], &[], &[], &[1]);
        assert!(matches!(flat, Err(GeomError::Degenerate(_))), "{flat:?}");
    }

    #[test]
    fn a_pinch_of_cut_segments_alone_parts_its_chains() {
        // Two triangles share vertex 1, where four cut segments meet: two rings
        // that touch there, and each of them is a closed chain (#479).
        let (regions, _, chains) = traced(
            positions(),
            &[(&[0, 1, 4], true), (&[1, 2, 3], true)],
            &[],
            &[],
            &[],
        )
        .expect("cut");
        let rings = [
            ring(&[(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)]),
            ring(&[(1.0, 0.0), (2.0, 0.0), (2.0, 1.0)]),
        ];
        assert_eq!(regions.len(), 2);
        assert_eq!(
            [&regions[0].outer, &regions[1].outer],
            [&rings[0], &rings[1]]
        );
        assert_eq!(chains, rings.map(|points| (points, true)));
    }

    #[test]
    fn a_chain_end_without_a_region_edge_breaks_the_topology() {
        let open = trace(
            positions(),
            &[(&[2, 3, 4, 0], false)],
            &[],
            &[0, 2],
            &[0, 2],
        );
        assert!(matches!(
            open,
            Err(GeomError::BackendContractViolation { .. })
        ));
    }

    #[test]
    fn a_ring_far_from_the_origin_is_an_outer_ring_by_its_exact_area() {
        // Counter-clockwise, 1e8 from the origin, where the float area has
        // the wrong sign; a float test would call it a hole and refuse it.
        let triangle = vec![
            Point3::new(100000002.228125, 100000001.5671875, 0.0),
            Point3::new(100000001.9375, 100000001.275, 0.0),
            Point3::new(100000002.615625, 100000000.5578125, 0.0),
        ];
        let (regions, _) = trace(triangle, &[(&[0, 1, 2], true)], &[], &[], &[]).expect("cut");
        assert_eq!(regions.len(), 1);
        let reversed = trace(
            vec![
                Point3::new(100000002.228125, 100000001.5671875, 0.0),
                Point3::new(100000001.9375, 100000001.275, 0.0),
                Point3::new(100000002.615625, 100000000.5578125, 0.0),
            ],
            &[(&[2, 1, 0], true)],
            &[],
            &[],
            &[],
        );
        assert!(
            reversed.is_err(),
            "a clockwise ring alone is a hole without an outer ring"
        );
    }

    fn at(points: &[(f64, f64)]) -> Vec<Point3> {
        points
            .iter()
            .map(|&(x, y)| Point3::new(x, y, 0.0))
            .collect()
    }

    fn refused_as(result: &GeomResult<(Vec<CutRegion>, usize)>, name: &str) -> bool {
        matches!(result, Err(GeomError::UnsupportedInput { input, .. }) if *input == name)
    }

    #[test]
    fn two_rings_pinched_at_a_region_corner_split_there() {
        // 2 = (1,1) is a corner of both: A runs 0 1 2 3, B runs 2 4 5 6. The
        // region edges 1->2, 2->3, 6->2 and 2->4 meet at 2.
        let points = at(&[
            (0.0, 0.0),
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (2.0, 1.0),
            (2.0, 2.0),
            (1.0, 2.0),
        ]);
        let corners = [1, 2, 3, 4, 6];
        let (regions, _) = trace(
            points,
            &[(&[3, 0, 1], false), (&[4, 5, 6], false)],
            &[&[1, 2, 3], &[6, 2, 4]],
            &corners,
            &corners,
        )
        .expect("cut");
        assert_eq!(regions.len(), 2);
        assert_eq!(
            regions[0].outer,
            ring(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])
        );
        assert_eq!(
            regions[1].outer,
            ring(&[(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0)])
        );
    }

    #[test]
    fn three_rings_pinched_at_one_vertex_split_there() {
        let points = at(&[
            (0.0, 0.0),
            (2.0, 0.0),
            (2.0, 2.0),
            (0.0, 2.0),
            (-2.0, 0.0),
            (-2.0, -2.0),
            (0.0, -2.0),
        ]);
        let corners = [0, 1, 2, 3, 4, 5, 6];
        let (regions, _) = trace(
            points,
            &[(&[1, 2], false), (&[3, 4], false), (&[5, 6], false)],
            &[&[2, 0, 1], &[4, 0, 3], &[6, 0, 5]],
            &corners,
            &corners,
        )
        .expect("cut");
        assert_eq!(
            regions
                .iter()
                .map(|region| region.outer.clone())
                .collect::<Vec<_>>(),
            [
                ring(&[(-2.0, -2.0), (0.0, -2.0), (0.0, 0.0)]),
                ring(&[(-2.0, 0.0), (0.0, 0.0), (0.0, 2.0)]),
                ring(&[(0.0, 0.0), (2.0, 0.0), (2.0, 2.0)]),
            ]
        );
    }

    #[test]
    fn a_hole_pinched_against_its_outer_ring_is_a_hole_that_touches_it() {
        // The closed chain passes 1 = (1.5,0); the region edges 1->5, 5->6,
        // 6->1 bound a triangular hole whose corner is 1.
        let points = at(&[
            (0.0, 0.0),
            (1.5, 0.0),
            (3.0, 0.0),
            (3.0, 3.0),
            (0.0, 3.0),
            (0.5, 2.0),
            (2.5, 2.0),
        ]);
        let (regions, _) = trace(
            points,
            &[(&[0, 1, 2, 3, 4], true)],
            &[&[1, 5, 6, 1]],
            &[1, 5, 6],
            &[1, 5, 6],
        )
        .expect("cut");
        assert_eq!(regions.len(), 1);
        assert_eq!(
            regions[0].outer,
            ring(&[(0.0, 0.0), (1.5, 0.0), (3.0, 0.0), (3.0, 3.0), (0.0, 3.0)])
        );
        assert_eq!(
            regions[0].holes,
            [ring(&[(0.5, 2.0), (2.5, 2.0), (1.5, 0.0)])]
        );
    }

    #[test]
    fn a_chain_is_parted_where_the_rings_are() {
        // The cut segments 2 -> 0 -> 3 pass 0, where P (0 1 2) and Q (0 3 4) touch:
        // they are on different rings, so each is a chain that ends there.
        let points = at(&[
            (0.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, 0.0),
            (1.0, 1.0),
        ]);
        let all = [0, 1, 2, 3, 4];
        let (regions, _, chains) = traced(
            points,
            &[(&[2, 0, 3], false)],
            &[&[0, 1, 2], &[3, 4, 0]],
            &all,
            &all,
        )
        .expect("cut");
        assert_eq!(regions.len(), 2);
        assert_eq!(
            chains,
            [
                (ring(&[(0.0, -1.0), (0.0, 0.0)]), false),
                (ring(&[(0.0, 0.0), (1.0, 0.0)]), false),
            ]
        );
    }

    #[test]
    fn edges_leaving_a_pinch_along_one_ray_are_refused_by_name() {
        // A leaves 0 towards 1 = (2,0); B enters 0 from 3 = (1,0).
        let points = at(&[(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 0.0), (0.0, -1.0)]);
        let all = [0, 1, 2, 3, 4];
        let ray = trace(points, &[], &[&[0, 1, 2, 0], &[3, 0, 4, 3]], &all, &all);
        assert!(refused_as(&ray, REFUSED_PINCHED_CUT_REGION), "{ray:?}");
    }

    #[test]
    fn two_outgoing_edges_along_one_ray_are_crossing_rings() {
        // A leaves 0 towards 1 = (2,0) and B towards 3 = (1,0): the material
        // of the two overlaps along the ray.
        let points = at(&[(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 0.0), (1.0, 1.0)]);
        let all = [0, 1, 2, 3, 4];
        let overlap = trace(points, &[], &[&[0, 1, 2, 0], &[0, 3, 4, 0]], &all, &all);
        assert!(
            refused_as(&overlap, REFUSED_CROSSING_CUT_RINGS),
            "{overlap:?}"
        );
    }

    #[test]
    fn two_outgoing_edges_side_by_side_at_a_pinch_are_crossing_rings() {
        // A leaves 0 at 0 degrees and returns at 90; B leaves at 45 and
        // returns at 135: their material overlaps between 45 and 90.
        let points = at(&[(0.0, 0.0), (2.0, 0.0), (0.0, 2.0), (1.0, 1.0), (-1.0, 1.0)]);
        let all = [0, 1, 2, 3, 4];
        let overlap = trace(points, &[], &[&[0, 1, 2, 0], &[0, 3, 4, 0]], &all, &all);
        assert!(
            refused_as(&overlap, REFUSED_CROSSING_CUT_RINGS),
            "{overlap:?}"
        );
    }

    #[test]
    fn an_island_touching_a_hole_at_every_corner_is_a_region_beside_it() {
        // A square with a hole 4 9 6 8 5 7 whose corners 4, 5 and 6 also bound
        // the triangle 4 5 6: no vertex of the triangle is strictly inside or
        // outside the hole, so an edge midpoint decides.
        let points = at(&[
            (0.0, 0.0),
            (6.0, 0.0),
            (6.0, 6.0),
            (0.0, 6.0),
            (2.0, 2.0),
            (4.0, 2.0),
            (4.0, 4.0),
            (3.0, 1.0),
            (5.0, 3.0),
            (2.0, 4.0),
        ]);
        let all = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9];
        let (regions, _) = trace(
            points,
            &[],
            &[&[0, 1, 2, 3, 0], &[4, 9, 6, 8, 5, 7, 4], &[4, 5, 6, 4]],
            &all,
            &all,
        )
        .expect("cut");
        assert_eq!(
            regions
                .iter()
                .map(|region| (region.outer.len(), region.holes.clone()))
                .collect::<Vec<_>>(),
            [
                (
                    4,
                    vec![ring(&[
                        (2.0, 2.0),
                        (2.0, 4.0),
                        (4.0, 4.0),
                        (5.0, 3.0),
                        (4.0, 2.0),
                        (3.0, 1.0)
                    ])]
                ),
                (3, vec![]),
            ]
        );
    }

    /// A square whose bottom and top pass 1 = (1.5,0) and 4 = (1.5,3), and a
    /// diamond 1 6 4 7 that touches it at both.
    fn split_square() -> Vec<Point3> {
        at(&[
            (0.0, 0.0),
            (1.5, 0.0),
            (3.0, 0.0),
            (3.0, 3.0),
            (1.5, 3.0),
            (0.0, 3.0),
            (0.5, 1.5),
            (2.5, 1.5),
        ])
    }

    #[test]
    fn a_hole_touching_its_outer_ring_twice_leaves_two_regions() {
        // All region edges: the diamond cuts the square's material in two, and
        // each piece is one region with a connected inside.
        let all = [0, 1, 2, 3, 4, 5, 6, 7];
        let (regions, _) = trace(
            split_square(),
            &[],
            &[&[0, 1, 2, 3, 4, 5, 0], &[1, 6, 4, 7, 1]],
            &all,
            &all,
        )
        .expect("cut");
        assert_eq!(
            regions
                .iter()
                .map(|region| (region.outer.clone(), region.holes.len()))
                .collect::<Vec<_>>(),
            [
                (
                    ring(&[(0.0, 0.0), (1.5, 0.0), (0.5, 1.5), (1.5, 3.0), (0.0, 3.0)]),
                    0
                ),
                (
                    ring(&[(1.5, 0.0), (3.0, 0.0), (3.0, 3.0), (1.5, 3.0), (2.5, 1.5)]),
                    0
                ),
            ]
        );
    }

    #[test]
    fn a_closed_chain_through_both_contacts_of_such_a_hole_is_parted_in_two() {
        // The same cut with the square as one closed chain: it runs along two
        // rings, and each has its part from one contact to the other.
        let all = [0, 1, 2, 3, 4, 5, 6, 7];
        let (regions, _, chains) = traced(
            split_square(),
            &[(&[0, 1, 2, 3, 4, 5], true)],
            &[&[1, 6, 4, 7, 1]],
            &all,
            &all,
        )
        .expect("cut");
        assert_eq!(regions.len(), 2);
        assert_eq!(
            chains,
            [
                (
                    ring(&[(1.5, 0.0), (0.0, 0.0), (0.0, 3.0), (1.5, 3.0)]),
                    false
                ),
                (
                    ring(&[(1.5, 0.0), (3.0, 0.0), (3.0, 3.0), (1.5, 3.0)]),
                    false
                ),
            ]
        );
    }

    #[test]
    fn a_zero_length_edge_at_a_pinch_is_degenerate() {
        // B leaves 0 for 3, a second vertex at the same position.
        let points = at(&[
            (0.0, 0.0),
            (2.0, 0.0),
            (0.0, 2.0),
            (0.0, 0.0),
            (-2.0, 0.0),
            (0.0, -2.0),
        ]);
        let all = [0, 1, 2, 3, 4, 5];
        let zero = trace(points, &[], &[&[0, 1, 2, 0], &[0, 3, 4, 5, 0]], &all, &all);
        assert!(matches!(zero, Err(GeomError::Degenerate(_))), "{zero:?}");
    }
}
