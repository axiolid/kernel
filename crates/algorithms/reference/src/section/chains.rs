//! Assembly of cut segments into plane-local polylines.
//!
//! `assemble_contours` is the legacy path: every node has degree two and every
//! polyline is a closed contour. `assemble_chains` serves requests (ADR 0091):
//! it also yields open chains that end on an in-plane region, and parts them
//! where the cut meets itself at a vertex (#479).

use std::collections::{BTreeMap, BTreeSet};

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult, Operation, Sign};
use axiolid_core::{Frame3, Point2};
use axiolid_mesh::TriMesh;
use axiolid_mesh_section_contract::{
    ChainEnd, SectionChain, SectionContour, SectionLimits, SectionRole, REFUSED_SADDLE_VERTEX,
};

use super::cut_regions::{pair_at_saddle, runs_of_rings, CutInputs};
use super::plane_points::PlanePoints;
use super::regions::{canonical_rotation, corners, strictly_between, Projection};
use super::{
    exact_area_sign, internal_topology_error, node_point, point_order, sequence_order, signed_area,
    simplify_collinear, Classification, EdgeKey, NodeKey, ScalarSection, Segment,
};

pub(super) fn assemble_contours(
    mesh: &TriMesh,
    frame: Frame3,
    classifications: &[Classification],
    segments: &BTreeSet<Segment>,
    limits: SectionLimits,
    options: &ExecutionOptions,
) -> GeomResult<Vec<SectionContour>> {
    let mut adjacency = BTreeMap::<NodeKey, Vec<NodeKey>>::new();
    for &Segment(left, right) in segments {
        adjacency.entry(left).or_default().push(right);
        adjacency.entry(right).or_default().push(left);
    }
    for neighbours in adjacency.values_mut() {
        neighbours.sort_unstable();
        if neighbours.len() != 2 {
            return Err(GeomError::NotManifold(format!(
                "section graph has degree {}, expected 2",
                neighbours.len()
            )));
        }
    }

    let mut visited = BTreeSet::<Segment>::new();
    let mut contours = Vec::new();
    for &start in adjacency.keys() {
        let start_is_complete = adjacency[&start].iter().try_fold(true, |complete, &next| {
            let segment = Segment::new(start, next)?;
            Ok::<bool, GeomError>(complete && visited.contains(&segment))
        })?;
        if start_is_complete {
            continue;
        }
        options.check_cancelled()?;
        if contours.len() >= limits.max_contours {
            return Err(GeomError::BudgetExceeded {
                resource: "section contours",
            });
        }
        let mut nodes = Vec::new();
        let mut previous = None;
        let mut current = start;
        loop {
            if nodes.len() >= limits.max_output_vertices {
                return Err(GeomError::BudgetExceeded {
                    resource: "section output vertices",
                });
            }
            nodes.push(current);
            let neighbours = adjacency
                .get(&current)
                .ok_or_else(internal_topology_error)?;
            let next = match previous {
                None => neighbours[0],
                Some(previous) if neighbours[0] == previous => neighbours[1],
                Some(_) => neighbours[0],
            };
            let edge = Segment::new(current, next)?;
            if !visited.insert(edge) && next != start {
                return Err(GeomError::NotManifold(
                    "section graph revisited an edge before closing a contour".into(),
                ));
            }
            previous = Some(current);
            current = next;
            if current == start {
                break;
            }
            if nodes.len() > segments.len() {
                return Err(internal_topology_error());
            }
        }
        if nodes.len() < 3 {
            return Err(GeomError::Degenerate(
                "section contour has fewer than three source-topology nodes".into(),
            ));
        }
        let mut points = Vec::new();
        points
            .try_reserve_exact(nodes.len())
            .map_err(|_| GeomError::BudgetExceeded { resource: "memory" })?;
        for node in nodes {
            let world = node_point(mesh, classifications, node)?;
            let local = world - frame.origin;
            let point = Point2::new(local.dot(frame.x), local.dot(frame.y));
            if !point.is_finite() {
                return Err(GeomError::Degenerate(
                    "section projection exceeded finite arithmetic".into(),
                ));
            }
            points.push(point);
        }
        simplify_collinear(&mut points, options.tolerance().linear());
        if points.len() < 3 {
            return Err(GeomError::Degenerate(
                "section contour collapsed below three vertices".into(),
            ));
        }
        let area = signed_area(&points);
        if !area.is_finite() || area == 0.0 {
            return Err(GeomError::Degenerate(
                "section contour has no finite signed area".into(),
            ));
        }
        if area < 0.0 {
            points[1..].reverse();
        }
        contours.push(SectionContour::new(points));
    }
    contours.sort_by(|left, right| point_order(&left.points[0], &right.points[0]));
    Ok(contours)
}

/// What chain assembly needs besides the segments.
pub(super) struct ChainContext<'a> {
    pub(super) mesh: &'a TriMesh,
    pub(super) classifications: &'a [Classification],
    pub(super) projection: Projection,
    /// Per segment: whether the cut runs from its first node to its second,
    /// with the solid on the left (counter-clockwise in the frame). Decided
    /// from the exact vertex signs of the segment's triangle.
    pub(super) directions: &'a BTreeMap<Segment, bool>,
    /// Crossing edges whose two triangles are exactly coplanar: the cut points
    /// on either side of such an edge's node are collinear with it.
    pub(super) coplanar_edges: &'a BTreeSet<EdgeKey>,
    /// Vertices of in-plane triangles.
    pub(super) region_vertices: &'a BTreeSet<u32>,
    /// Vertices where more than two cut segments meet.
    pub(super) saddles: &'a BTreeSet<u32>,
    /// What the mesh is.
    pub(super) role: SectionRole,
    /// Mesh edges used by one triangle only; empty for a solid.
    pub(super) boundary_edges: &'a BTreeSet<EdgeKey>,
    /// Vertices of those edges.
    pub(super) boundary_vertices: &'a BTreeSet<u32>,
}

impl ChainContext<'_> {
    /// What an open chain ending at the degree-one `node` ends on: the
    /// boundary of an in-plane region at a vertex of an in-plane triangle,
    /// else the mesh boundary of a sheet: a boundary edge crossed, or a
    /// boundary vertex. Anything else breaks the topology.
    fn end_of(&self, node: NodeKey) -> GeomResult<ChainEnd> {
        match node {
            NodeKey::Vertex(vertex) if self.region_vertices.contains(&vertex) => {
                Ok(ChainEnd::InPlaneRegion)
            }
            NodeKey::Vertex(vertex) if self.boundary_vertices.contains(&vertex) => {
                Ok(ChainEnd::MeshBoundary)
            }
            NodeKey::Edge(edge) if self.boundary_edges.contains(&edge) => {
                Ok(ChainEnd::MeshBoundary)
            }
            _ => Err(internal_topology_error()),
        }
    }
}

/// Open and closed chains of the cut segments of a request (ADR 0091).
///
/// A node of degree one ends an open chain: at a vertex of an in-plane
/// triangle it meets a region boundary, and on the boundary of a sheet it
/// meets the mesh boundary (`ChainContext::end_of`). Where the cut meets itself
/// at a vertex the chains part there (`strands`).
///
/// Simplification and orientation are exact, decided on source data. A closed
/// chain is made counter-clockwise by the segment directions. A node is
/// dropped only when its two cut segments are exactly collinear: a vertex node
/// between two vertex nodes with a zero `orient2d`, or an edge node whose two
/// triangles are exactly coplanar (`orient3d`). Vertices of in-plane triangles
/// are never dropped, so a chain end stays bit-identical to the region vertex
/// it meets, and the ends of an open chain are never dropped.
pub(super) fn assemble_chains(
    inputs: &CutInputs<'_>,
    exact: &mut PlanePoints,
    limits: SectionLimits,
    options: &ExecutionOptions,
) -> GeomResult<Vec<ChainDraft>> {
    let ctx = inputs.chains;
    let mut chains = Vec::new();
    let mut chain_vertices = 0usize;
    for (nodes, closed) in strands(inputs, exact, options)? {
        options.check_cancelled()?;
        let (nodes, ends) = if closed {
            (closed_chain(ctx, nodes)?, None)
        } else {
            let ends = [ctx.end_of(nodes[0])?, ctx.end_of(nodes[nodes.len() - 1])?];
            (simplify_nodes(ctx, nodes, false)?, Some(ends))
        };
        if chains.len() >= limits.max_contours {
            return Err(GeomError::BudgetExceeded {
                resource: "section contours",
            });
        }
        chain_vertices += nodes.len();
        if chain_vertices > limits.max_output_vertices {
            return Err(GeomError::BudgetExceeded {
                resource: "section output vertices",
            });
        }
        let nodes = nodes
            .into_iter()
            .map(|node| exact.node(ctx.mesh, ctx.classifications, node))
            .collect::<GeomResult<Vec<_>>>()?;
        chains.push(ChainDraft {
            nodes: exact.distinct(&nodes, closed)?,
            ends,
        });
    }
    Ok(chains)
}

/// A chain on its exact points, no two neighbours at one position.
#[derive(Debug, Clone)]
pub(super) struct ChainDraft {
    pub(super) nodes: Vec<usize>,
    /// What an open chain ends on; `None` for a closed one.
    pub(super) ends: Option<[ChainEnd; 2]>,
}

/// The chains of `drafts` with every point rounded once.
pub(super) fn written_chains(
    drafts: &[ChainDraft],
    role: SectionRole,
    exact: &mut PlanePoints,
) -> GeomResult<Vec<SectionChain>> {
    let mut chains = Vec::with_capacity(drafts.len());
    for draft in drafts {
        chains.push(written(exact.outputs(&draft.nodes)?, draft.ends, role)?);
    }
    sort_chains(&mut chains);
    Ok(chains)
}

pub(super) fn sort_chains(chains: &mut [SectionChain]) {
    chains.sort_by(|left, right| {
        sequence_order(&left.points, &right.points)
            .then_with(|| right.is_closed().cmp(&left.is_closed()))
    });
}

/// One chain in canonical start and direction.
pub(super) fn written(
    mut points: Vec<Point2>,
    ends: Option<[ChainEnd; 2]>,
    role: SectionRole,
) -> GeomResult<SectionChain> {
    let least = if ends.is_some() { 2 } else { 3 };
    if points.len() < least || has_adjacent_duplicate(&points, ends.is_none()) {
        return Err(GeomError::Degenerate(
            "section chain collapsed under projection".into(),
        ));
    }
    let Some(mut ends) = ends else {
        match role {
            SectionRole::Solid => {}
            SectionRole::Sheet => counter_clockwise(&mut points)?,
            _ => return Err(internal_topology_error()),
        }
        return Ok(SectionChain::closed(canonical_rotation(points)));
    };
    match point_order(&points[0], &points[points.len() - 1]) {
        std::cmp::Ordering::Equal => {
            return Err(GeomError::Degenerate(
                "open section chain starts and ends at one point".into(),
            ))
        }
        std::cmp::Ordering::Greater => {
            points.reverse();
            ends.reverse();
        }
        std::cmp::Ordering::Less => {}
    }
    Ok(SectionChain::open(points, ends[0], ends[1]))
}

/// The nodes of one closed chain, oriented and simplified.
fn closed_chain(ctx: &ChainContext<'_>, mut nodes: Vec<NodeKey>) -> GeomResult<Vec<NodeKey>> {
    if nodes.len() < 3 {
        return Err(GeomError::Degenerate(
            "section contour has fewer than three source-topology nodes".into(),
        ));
    }
    orient_nodes(ctx, &mut nodes)?;
    let nodes = simplify_nodes(ctx, nodes, true)?;
    if nodes.len() < 3 {
        return Err(GeomError::Degenerate(
            "section contour collapsed below three vertices".into(),
        ));
    }
    Ok(nodes)
}

/// Which of a node's neighbours follows which, both ways round.
type Partners = BTreeMap<(NodeKey, NodeKey), NodeKey>;

/// The chains as nodes in order, and whether each closes: the open ones first.
///
/// A node of two cut segments joins them. Where the cut meets itself at a vertex
/// the chains part as its boundary does (#479):
///
/// - **A solid.** The rings of the cut are traced over the cut segments and the
///   region edges that bound it (`cut_regions`), and a chain is a run of cut segments
///   along a ring. No chain passes a vertex twice, and a chain that reaches an
///   in-plane region at a pinch ends there where the ring goes on along the region.
///   Where the rings cannot be told apart, the chains can if no vertex has more than
///   two cut segments: they are joined there as anywhere.
/// - **A sheet.** Its segments are paired around each vertex where more than two
///   meet (`pair_at_saddle`), and a chain that comes back to a vertex is parted there
///   into the loop and the rest.
fn strands(
    inputs: &CutInputs<'_>,
    exact: &mut PlanePoints,
    options: &ExecutionOptions,
) -> GeomResult<Vec<(Vec<NodeKey>, bool)>> {
    let ctx = inputs.chains;
    let mut adjacency = BTreeMap::<NodeKey, Vec<NodeKey>>::new();
    for &Segment(left, right) in inputs.segments {
        adjacency.entry(left).or_default().push(right);
        adjacency.entry(right).or_default().push(left);
    }
    let saddle = adjacency.values().any(|neighbours| neighbours.len() > 2);
    if ctx.role == SectionRole::Solid && (saddle || pinched(inputs)?) {
        match runs_of_rings(inputs, exact, options) {
            Ok(mut runs) => {
                runs.sort_by_key(|run| run.1);
                return Ok(runs);
            }
            Err(GeomError::UnsupportedInput { .. }) if saddle => return Err(refused_saddle()),
            Err(GeomError::UnsupportedInput { .. }) => {}
            Err(error) => return Err(error),
        }
    }
    let mut partners = Partners::new();
    let mut join = |node: NodeKey, a: NodeKey, b: NodeKey| {
        partners.insert((node, a), b);
        partners.insert((node, b), a);
    };
    for (&node, neighbours) in &adjacency {
        match (node, neighbours.as_slice()) {
            (_, [_]) => {}
            (_, &[a, b]) => join(node, a, b),
            (NodeKey::Vertex(vertex), _) => {
                let pairs = pair_at_saddle(inputs, exact, vertex)?.ok_or_else(refused_saddle)?;
                for (a, b) in pairs {
                    join(node, a, b);
                }
            }
            (NodeKey::Edge(_), _) => return Err(internal_topology_error()),
        }
    }
    let mut visited = BTreeSet::<Segment>::new();
    let mut open = Vec::new();
    let mut closed = Vec::new();
    // Open walks from their ends first; what remains is closed.
    for from_ends in [true, false] {
        for (&start, neighbours) in &adjacency {
            for &onward in neighbours {
                if from_ends && partners.contains_key(&(start, onward))
                    || visited.contains(&Segment::new(start, onward)?)
                {
                    continue;
                }
                options.check_cancelled()?;
                let mut walk = vec![start];
                let (mut previous, mut current) = (start, onward);
                loop {
                    if !visited.insert(Segment::new(previous, current)?) {
                        // Back at the first segment of a closed walk.
                        walk.pop();
                        break;
                    }
                    walk.push(current);
                    let Some(&next) = partners.get(&(current, previous)) else {
                        break;
                    };
                    (previous, current) = (current, next);
                }
                part_at_repeats(walk, from_ends, &mut open, &mut closed);
            }
        }
    }
    open.extend(closed);
    Ok(open)
}

/// Whether the boundary of a solid's cut meets itself at a vertex.
fn pinched(inputs: &CutInputs<'_>) -> GeomResult<bool> {
    let mut leaving = BTreeSet::new();
    for (&segment, &forward) in inputs.chains.directions {
        let Segment(left, right) = segment;
        if !leaving.insert(if forward { left } else { right }) {
            return Ok(true);
        }
    }
    Ok(inputs
        .region_edges
        .iter()
        .any(|&(from, _)| !leaving.insert(NodeKey::Vertex(from))))
}

/// Part a walk wherever it comes back to a node: the loop closes, and the rest goes
/// on. What is left of an open walk is open.
fn part_at_repeats(
    walk: Vec<NodeKey>,
    is_open: bool,
    open: &mut Vec<(Vec<NodeKey>, bool)>,
    closed: &mut Vec<(Vec<NodeKey>, bool)>,
) {
    let mut path: Vec<NodeKey> = Vec::with_capacity(walk.len());
    let mut position = BTreeMap::<NodeKey, usize>::new();
    for node in walk {
        if let Some(&at) = position.get(&node) {
            let ring = path.split_off(at);
            for done in &ring {
                position.remove(done);
            }
            closed.push((ring, true));
        }
        position.insert(node, path.len());
        path.push(node);
    }
    if !is_open {
        closed.push((path, true));
    } else if path.len() > 1 {
        open.push((path, false));
    }
}

fn refused_saddle() -> GeomError {
    GeomError::UnsupportedInput {
        backend: ScalarSection::ID,
        operation: Operation::MeshPlaneSection,
        input: REFUSED_SADDLE_VERTEX,
    }
}

/// Make a closed polyline counter-clockwise by the exact sign of the signed
/// area of the polygon itself: a sheet has no inside to orient it by.
fn counter_clockwise(points: &mut [Point2]) -> GeomResult<()> {
    match exact_area_sign(points)? {
        Sign::Negative => points.reverse(),
        Sign::Positive => {}
        _ => {
            return Err(GeomError::Degenerate(
                "section chain has no signed area".into(),
            ))
        }
    }
    Ok(())
}

pub(super) fn has_adjacent_duplicate(points: &[Point2], ring: bool) -> bool {
    let pairs = if ring {
        points.len()
    } else {
        points.len().saturating_sub(1)
    };
    (0..pairs).any(|index| points[index] == points[(index + 1) % points.len()])
}

/// Make a closed chain keep the solid on its left by its segment directions
/// (counter-clockwise around a cut, clockwise around a hole); the directions
/// of all its segments must agree.
fn orient_nodes(ctx: &ChainContext<'_>, nodes: &mut [NodeKey]) -> GeomResult<()> {
    let mut forward = None;
    for index in 0..nodes.len() {
        let (from, to) = (nodes[index], nodes[(index + 1) % nodes.len()]);
        let segment = Segment::new(from, to)?;
        let runs_forward = ctx
            .directions
            .get(&segment)
            .map(|&first_to_second| first_to_second == (from == segment.0))
            .ok_or_else(internal_topology_error)?;
        match forward {
            None => forward = Some(runs_forward),
            Some(known) if known != runs_forward => {
                return Err(GeomError::NotManifold(
                    "section chain segments disagree on their direction".into(),
                ))
            }
            Some(_) => {}
        }
    }
    if forward == Some(false) {
        nodes.reverse();
    }
    Ok(())
}

/// Whether the cut segments on both sides of a node are exactly collinear,
/// so the node can go without moving the polyline.
pub(super) fn is_droppable(
    ctx: &ChainContext<'_>,
    previous: NodeKey,
    node: NodeKey,
    next: NodeKey,
) -> GeomResult<bool> {
    match node {
        NodeKey::Edge(edge) => Ok(ctx.coplanar_edges.contains(&edge)),
        NodeKey::Vertex(vertex) => {
            if ctx.region_vertices.contains(&vertex) || ctx.saddles.contains(&vertex) {
                return Ok(false);
            }
            let (NodeKey::Vertex(before), NodeKey::Vertex(after)) = (previous, next) else {
                return Ok(false);
            };
            let [a, b, c] = corners(ctx.mesh, [before, vertex, after])?;
            Ok(ctx.projection.orient(a, b, c)? == Sign::Zero && strictly_between(a, b, c))
        }
    }
}

/// Drop every node of a chain whose two cut segments are exactly collinear.
/// Collinearity is judged on the original neighbours: a dropped neighbour lies
/// on the same line, so one pass suffices. An open chain keeps its ends.
fn simplify_nodes(
    ctx: &ChainContext<'_>,
    nodes: Vec<NodeKey>,
    ring: bool,
) -> GeomResult<Vec<NodeKey>> {
    let last = nodes.len() - 1;
    let mut kept = Vec::with_capacity(nodes.len());
    for (index, &node) in nodes.iter().enumerate() {
        if !ring && (index == 0 || index == last) {
            kept.push(node);
            continue;
        }
        let previous = nodes[(index + nodes.len() - 1) % nodes.len()];
        let next = nodes[(index + 1) % nodes.len()];
        if !is_droppable(ctx, previous, node, next)? {
            kept.push(node);
        }
    }
    Ok(kept)
}

#[cfg(test)]
mod tests {
    use axiolid_core::{Point3, Tolerance, Vec3};

    use super::super::{classify_vertices, ExactSectionPlane};
    use super::*;

    /// Source vertices on the plane z = 0, all cut-segment nodes:
    /// 0 = (0,0), 1 = (1,0), 2 = (2,0), 3 = (2,1), 4 = (0,1), 5 = (-1,0).
    /// Vertex 1 lies exactly between 0 and 2, on the line y = 0.
    struct Fixture {
        mesh: TriMesh,
        frame: Frame3,
        projection: Projection,
    }

    fn fixture() -> Fixture {
        let positions = [
            (0.0, 0.0),
            (1.0, 0.0),
            (2.0, 0.0),
            (2.0, 1.0),
            (0.0, 1.0),
            (-1.0, 0.0),
        ]
        .map(|(x, y)| Point3::new(x, y, 0.0))
        .to_vec();
        let frame = Frame3 {
            origin: Point3::ZERO,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        let plane = ExactSectionPlane::new(frame).expect("plane");
        Fixture {
            mesh: TriMesh::new(positions, vec![]),
            frame,
            projection: Projection::new(&plane).expect("projection"),
        }
    }

    fn vertex(index: u32) -> NodeKey {
        NodeKey::Vertex(index)
    }

    /// Chains of the given vertex path, run in the given direction.
    fn chains(path: &[u32], closed: bool, region_vertices: &[u32]) -> Vec<SectionChain> {
        let fixture = fixture();
        let region_vertices: BTreeSet<u32> = region_vertices.iter().copied().collect();
        let mut segments = BTreeSet::new();
        let mut directions = BTreeMap::new();
        let count = if closed { path.len() } else { path.len() - 1 };
        for index in 0..count {
            let (from, to) = (vertex(path[index]), vertex(path[(index + 1) % path.len()]));
            let segment = Segment::new(from, to).expect("segment");
            directions.insert(segment, from == segment.0);
            segments.insert(segment);
        }
        let plane = ExactSectionPlane::new(fixture.frame).expect("plane");
        let classifications = classify_vertices(&fixture.mesh, plane).expect("classes");
        let coplanar_edges = BTreeSet::new();
        let ctx = ChainContext {
            mesh: &fixture.mesh,
            classifications: &classifications,
            projection: fixture.projection,
            directions: &directions,
            coplanar_edges: &coplanar_edges,
            region_vertices: &region_vertices,
            saddles: &BTreeSet::new(),
            role: SectionRole::Solid,
            boundary_edges: &BTreeSet::new(),
            boundary_vertices: &BTreeSet::new(),
        };
        let options = ExecutionOptions::new(Tolerance::METRE);
        let mut exact = PlanePoints::new(&plane, fixture.projection).expect("points");
        let drafts = assemble_chains(
            &CutInputs {
                chains: &ctx,
                segments: &segments,
                region_edges: &BTreeSet::new(),
                region_ring_vertices: &BTreeSet::new(),
            },
            &mut exact,
            SectionLimits::new(100, 100, 100, 10),
            &options,
        )
        .expect("chains");
        written_chains(&drafts, SectionRole::Solid, &mut exact).expect("points")
    }

    #[test]
    fn a_closed_polyline_is_oriented_by_its_exact_area() {
        // Counter-clockwise, 1e8 from the origin, where the float area has
        // the wrong sign (-2; twice the exact area is about 0.41).
        let ccw = [
            Point2::new(100000002.228125, 100000001.5671875),
            Point2::new(100000001.9375, 100000001.275),
            Point2::new(100000002.615625, 100000000.5578125),
        ];
        assert!(signed_area(&ccw) < 0.0);
        let mut kept = ccw;
        counter_clockwise(&mut kept).expect("orient");
        assert_eq!(kept, ccw);
        let mut turned = [ccw[2], ccw[1], ccw[0]];
        counter_clockwise(&mut turned).expect("orient");
        assert_eq!(turned, ccw);
        let mut flat = [ccw[0], ccw[0], ccw[1]];
        assert!(counter_clockwise(&mut flat).is_err());
    }

    fn points(chain: &SectionChain) -> Vec<(f64, f64)> {
        chain.points.iter().map(|p| (p.x, p.y)).collect()
    }

    #[test]
    fn a_closed_chain_drops_an_exactly_collinear_vertex_unless_it_is_protected() {
        // 0 -> 1 -> 2 -> 3 -> 4 is counter-clockwise; vertex 1 is collinear.
        let path = [0, 1, 2, 3, 4];
        let plain = chains(&path, true, &[]);
        assert_eq!(
            points(&plain[0]),
            [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)]
        );
        let kept = chains(&path, true, &[1]);
        assert_eq!(
            points(&kept[0]),
            [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)]
        );
    }

    #[test]
    fn an_open_chain_keeps_its_ends_and_a_protected_vertex_it_passes_through() {
        // The ends are region vertices; the middle one is collinear.
        let plain = chains(&[0, 1, 2], false, &[0, 2]);
        assert_eq!(points(&plain[0]), [(0.0, 0.0), (2.0, 0.0)]);
        let through = chains(&[0, 1, 2], false, &[0, 1, 2]);
        assert_eq!(points(&through[0]), [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]);
    }

    #[test]
    fn the_ends_of_an_open_chain_are_never_candidates() {
        // 0 lies between 5 and 1, so a ring would drop it; an open chain's
        // end must stay.
        let fixture = fixture();
        let region_vertices = BTreeSet::new();
        let coplanar_edges = BTreeSet::new();
        let directions = BTreeMap::new();
        let ctx = ChainContext {
            mesh: &fixture.mesh,
            classifications: &[],
            projection: fixture.projection,
            directions: &directions,
            coplanar_edges: &coplanar_edges,
            region_vertices: &region_vertices,
            saddles: &BTreeSet::new(),
            role: SectionRole::Solid,
            boundary_edges: &BTreeSet::new(),
            boundary_vertices: &BTreeSet::new(),
        };
        let nodes = vec![vertex(0), vertex(1), vertex(5)];
        assert_eq!(
            simplify_nodes(&ctx, nodes.clone(), false).expect("nodes"),
            nodes
        );
    }
}
