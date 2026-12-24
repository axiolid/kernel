//! Regions, cut regions and chains on the binary64 grid (#435, ADR 0100).
//!
//! Everything before this stage is decided on exact points; an output point
//! is one of them rounded once. Rounding each on its own is right almost
//! always, but it can put two vertices on one place, or a vertex on the other
//! side of an edge it is beside, by an ulp. Rings then collapse, touch or cross
//! that did not.
//!
//! 1. Where every vertex is clear of every edge but its own by more than any
//!    rounding, which plain arithmetic shows ([`Woven::clear`]), the points
//!    rounded once are the answer as they stand ([`Settled::AsRounded`]).
//! 2. Otherwise the edges of every region, cut ring and chain go into one
//!    `axiolid_exact_arrangement::snap_round`, which routes an edge through
//!    the rounded place of every vertex it passes within rounding of. Where
//!    no edge bends, none vanishes and no two vertices meet, they still are.
//! 3. If not, the boundary of each class (the regions of one side; each
//!    region of the cut, as two bodies side by side stay two) is netted on the
//!    routed pieces and traced again. A part without width vanishes and is
//!    counted. A ring keeps its own vertices and those it bends at.
//! 4. The chains of a solid are read off the retraced rings of its cut, so
//!    that they stay parts of them bit for bit; a chain of a sheet follows
//!    its own route.
//!
//! Sections of bodies that overlap in volume have chains and regions that do
//! cross. Nothing on the grid is right for them; their points are rounded
//! each on its own, and a part that collapses then is refused.

use std::collections::{BTreeMap, BTreeSet};

use axiolid_contracts::{DisplacementBound, ExecutionOptions, GeomError, GeomResult, Sign};
use axiolid_core::Point2;
use axiolid_exact_arrangement::{
    check_winding, rounding_displacement, sequence_order, snap_round, trace, HalfEdge, PairBudget,
    PieceId, Segment, Snapped, TracedRegion, TracedRing, VertexId,
};
use axiolid_mesh_section_contract::{
    ChainEnd, CutRegion, CutRegionLimits, InPlaneRegion, InPlaneSide, RegionLimits, SectionChain,
    SectionLimits, SectionRole,
};

use super::chains::{sort_chains, written, ChainDraft};
use super::cut_regions::Cut;
use super::plane_points::PlanePoints;
use super::regions::{canonical_rotation, RegionDraft};

/// The bits of an output point: a place on the grid.
type Place = [u64; 2];

fn place(point: Point2) -> Place {
    [point.x.to_bits(), point.y.to_bits()]
}

/// The output on its exact points.
pub(super) struct Drafts<'a> {
    pub(super) regions: &'a [RegionDraft],
    pub(super) chains: &'a [ChainDraft],
    /// The cut of a solid, where it is known.
    pub(super) cut: Option<&'a Cut>,
}

/// The distinct edges of the drafts, between exact points.
#[derive(Default)]
struct Edges {
    ends: Vec<[usize; 2]>,
    by_ends: BTreeMap<[usize; 2], usize>,
}

impl Edges {
    /// The edge from `from` to `to`, and whether that is its own direction.
    fn element(&mut self, from: usize, to: usize) -> (usize, bool) {
        let ends = [from.min(to), from.max(to)];
        let edge = *self.by_ends.entry(ends).or_insert_with(|| {
            self.ends.push(ends);
            self.ends.len() - 1
        });
        (edge, from < to)
    }

    /// The edges of a polyline, in order.
    fn along(&mut self, nodes: &[usize], ring: bool) -> Vec<(usize, bool)> {
        let count = if ring {
            nodes.len()
        } else {
            nodes.len().saturating_sub(1)
        };
        (0..count)
            .map(|at| self.element(nodes[at], nodes[(at + 1) % nodes.len()]))
            .collect()
    }
}

/// Everything of the drafts as edges.
struct Woven {
    edges: Edges,
    /// Per region, per ring, its edges.
    regions: Vec<Vec<Vec<(usize, bool)>>>,
    chains: Vec<Vec<(usize, bool)>>,
    cut: Vec<Vec<(usize, bool)>>,
}

impl Woven {
    fn new(drafts: &Drafts<'_>) -> Self {
        let mut edges = Edges::default();
        let mut regions = Vec::with_capacity(drafts.regions.len());
        for region in drafts.regions {
            let rings = region.rings.iter();
            regions.push(rings.map(|ring| edges.along(ring, true)).collect());
        }
        let chains = drafts.chains.iter();
        let chains = chains.map(|chain| edges.along(&chain.nodes, chain.ends.is_none()));
        let chains = chains.collect();
        let cut = drafts.cut.iter().flat_map(|cut| &cut.rings);
        let cut = cut.map(|ring| edges.along(&ring.nodes, true)).collect();
        Self {
            edges,
            regions,
            chains,
            cut,
        }
    }

    /// Whether plain arithmetic shows that rounding changes nothing: every
    /// vertex is farther from every edge but its own than all the rounding
    /// here. An exact point is within half a unit in the last place of its
    /// rounded one, so an edge between two passes within a unit of the edge
    /// between the rounded ones, and a cell reaches a unit from its centre.
    fn clear(&self, exact: &mut PlanePoints) -> GeomResult<bool> {
        let mut nodes: Vec<usize> = self.edges.ends.iter().flatten().copied().collect();
        nodes.sort_unstable();
        nodes.dedup();
        let mut points = Vec::with_capacity(nodes.len());
        let mut largest = 0.0f64;
        for &node in &nodes {
            let at = exact.output(node)?;
            largest = largest.max(at.x.abs()).max(at.y.abs());
            points.push((at, node));
        }
        // Below the smallest normal number, or near the largest, the bounds
        // here do not hold.
        if !(1e-100..=1e100).contains(&largest) {
            return Ok(false);
        }
        let near = 16.0 * f64::EPSILON * largest;
        points.sort_unstable_by(|(a, _), (b, _)| a.x.total_cmp(&b.x));
        let at = |node: usize| nodes.binary_search(&node).unwrap_or(0);
        let mut place = vec![Point2::ZERO; nodes.len()];
        for &(point, node) in &points {
            place[at(node)] = point;
        }
        for &[from, to] in &self.edges.ends {
            let (a, b) = (place[at(from)], place[at(to)]);
            let low = a.min(b) - Point2::splat(near);
            let high = a.max(b) + Point2::splat(near);
            let along = b - a;
            // The distance is the cross product over the length, at most its
            // sum; the product itself is off by less than a unit of either
            // factor times the other.
            let apart = near * (along.x.abs() + along.y.abs() + near);
            let first = points.partition_point(|(p, _)| p.x < low.x);
            for &(p, node) in &points[first..] {
                if p.x > high.x {
                    break;
                }
                let beside = node != from && node != to && p.y >= low.y && p.y <= high.y;
                if beside && along.perp_dot(p - a).abs() <= apart {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The edges on the grid; `None` where two of them cross.
    fn snap(
        &self,
        exact: &mut PlanePoints,
        options: &ExecutionOptions,
    ) -> GeomResult<Option<Snapped>> {
        let mut edges = Vec::with_capacity(self.edges.ends.len());
        for &[from, to] in &self.edges.ends {
            let ends = [exact.local(from)?, exact.local(to)?];
            edges.push(Segment { ends });
        }
        // Work grows with the vertices beside an edge, and the output limits
        // bound both. The state is charged against the budget by itself: what
        // the request declared served the arrangement and the nesting, which
        // are done.
        let mut budget = PairBudget::new(usize::MAX, "section snap pairs");
        match snap_round(exact.locals(), &edges, &mut budget, 0, options) {
            Ok(snapped) => Ok(Some(snapped)),
            Err(GeomError::Degenerate(_)) => Ok(None),
            Err(error) => Err(error),
        }
    }

    /// The edges that no longer run straight from end to end, and whether
    /// rounding changed how anything lies: an edge bent or vanished, or two
    /// vertices met.
    fn changed(&self, exact: &mut PlanePoints, snapped: &Snapped) -> GeomResult<(usize, bool)> {
        let mut at = BTreeMap::<Place, usize>::new();
        let mut changed = false;
        for &node in self.edges.ends.iter().flatten() {
            let place = place(exact.output(node)?);
            match at.get(&place) {
                Some(&known) if known != node => changed |= !exact.same(known, node)?,
                Some(_) => {}
                None => {
                    at.insert(place, node);
                }
            }
        }
        let mut bent = 0;
        for (edge, &[from, to]) in self.edges.ends.iter().enumerate() {
            let route = snapped.route_vertices(edge);
            let [first, inner @ .., last] = route.as_slice() else {
                changed = true;
                continue;
            };
            let point = |v: VertexId| snapped.arrangement.vertices[v.0].point;
            let mut straight = true;
            for &vertex in inner {
                let node = at[&place(snapped.point(vertex)?)];
                // A vertex exactly on the edge that is still on it after
                // rounding changes nothing.
                let kept = exact.orient(from, to, node)? == Sign::Zero
                    && snapped
                        .points
                        .orient(point(*first), point(vertex), point(*last))?
                        == Sign::Zero;
                straight &= kept;
            }
            bent += usize::from(!straight);
        }
        Ok((bent, changed || bent > 0))
    }
}

/// The limits the output keeps.
#[derive(Clone, Copy)]
pub(super) struct Limits {
    pub(super) chains: SectionLimits,
    pub(super) regions: RegionLimits,
    pub(super) cut: Option<CutRegionLimits>,
}

/// What rounding did.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Snapping {
    pub(super) displacement: DisplacementBound,
    pub(super) rerouted_edges: usize,
    pub(super) collapsed_regions: usize,
    pub(super) collapsed_holes: usize,
    pub(super) collapsed_chains: usize,
}

/// The output traced again on the grid.
pub(super) struct Retraced {
    pub(super) regions: Vec<InPlaneRegion>,
    pub(super) chains: Vec<SectionChain>,
    /// The regions of the cut, `Both` regions included, where a solid's cut
    /// was given.
    pub(super) cut: Vec<CutRegion>,
    pub(super) snapping: Snapping,
    /// Candidate pairs of the retraced regions, and of the retraced cut.
    pub(super) pairs: [usize; 2],
}

pub(super) enum Settled {
    /// The exact points rounded once are the output.
    AsRounded(Snapping),
    /// Rounding would change how rings lie: here they are again.
    Retraced(Box<Retraced>),
    /// Rounding would change how the rings of a solid lie, whose cut was not
    /// given; to be asked again with it.
    NeedsCut(Snapping),
}

/// Put `drafts` on the grid.
pub(super) fn settle(
    drafts: &Drafts<'_>,
    role: SectionRole,
    limits: Limits,
    exact: &mut PlanePoints,
    options: &ExecutionOptions,
) -> GeomResult<Settled> {
    let woven = Woven::new(drafts);
    if woven.clear(exact)? {
        return Ok(Settled::AsRounded(Snapping {
            displacement: rounding(&woven.edges, exact)?,
            ..Snapping::default()
        }));
    }
    let Some(snapped) = woven.snap(exact, options)? else {
        return Ok(Settled::AsRounded(Snapping {
            displacement: rounding(&woven.edges, exact)?,
            ..Snapping::default()
        }));
    };
    let (bent, changed) = woven.changed(exact, &snapped)?;
    let snapping = Snapping {
        displacement: snapped.displacement,
        rerouted_edges: bent,
        ..Snapping::default()
    };
    if !changed {
        return Ok(Settled::AsRounded(snapping));
    }
    if role == SectionRole::Solid && drafts.cut.is_none() && !drafts.chains.is_empty() {
        return Ok(Settled::NeedsCut(Snapping {
            rerouted_edges: 0,
            ..snapping
        }));
    }
    let mut out = Retraced {
        regions: Vec::new(),
        chains: Vec::new(),
        cut: Vec::new(),
        snapping,
        pairs: [0; 2],
    };
    retrace_regions(drafts, &woven, &snapped, limits, exact, options, &mut out)?;
    if role == SectionRole::Solid {
        retrace_cut(drafts, &woven, &snapped, limits, exact, options, &mut out)?;
    } else {
        for (draft, elements) in drafts.chains.iter().zip(&woven.chains) {
            follow(draft, elements, &snapped, role, &mut out)?;
        }
    }
    let vertices: usize = out.chains.iter().map(|chain| chain.points.len()).sum();
    if out.chains.len() > limits.chains.max_contours {
        return Err(GeomError::BudgetExceeded {
            resource: "section contours",
        });
    }
    if vertices > limits.chains.max_output_vertices {
        return Err(GeomError::BudgetExceeded {
            resource: "section output vertices",
        });
    }
    sort_chains(&mut out.chains);
    Ok(Settled::Retraced(Box::new(out)))
}

/// How far rounding each point on its own moves one at most, per coordinate.
fn rounding(edges: &Edges, exact: &mut PlanePoints) -> GeomResult<DisplacementBound> {
    let mut most = 0.0f64;
    for &node in edges.ends.iter().flatten() {
        let at = exact.output(node)?;
        if !exact.on_grid(node)? {
            most = most.max(rounding_displacement(at));
        }
    }
    DisplacementBound::new(most).ok_or_else(|| {
        GeomError::Degenerate("section projection exceeded finite arithmetic".into())
    })
}

/// The places of `nodes`: vertices a ring through them keeps.
fn places<'n>(
    nodes: impl Iterator<Item = &'n usize>,
    exact: &mut PlanePoints,
) -> GeomResult<BTreeSet<Place>> {
    nodes.map(|&node| Ok(place(exact.output(node)?))).collect()
}

/// The rings and regions of the class whose boundary is `chain`, certified.
fn retraced(
    chain: &[(usize, bool)],
    own: &BTreeSet<Place>,
    snapped: &Snapped,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> GeomResult<(Vec<HalfEdge>, Vec<TracedRing>, Vec<TracedRegion>)> {
    let net = snapped.class_boundary(chain)?.half_edges;
    let keep = |vertex: VertexId| {
        snapped
            .point(vertex)
            .is_ok_and(|point| own.contains(&place(point)))
    };
    let (points, arrangement) = (&snapped.points, &snapped.arrangement);
    let (rings, regions) = trace(points, arrangement, &net, &keep, budget, options)?;
    check_winding(points, arrangement, &rings, &regions, budget, options)?;
    Ok((net, rings, regions))
}

fn ring_points(snapped: &Snapped, ring: &TracedRing) -> GeomResult<Vec<Point2>> {
    let points = ring.vertices.iter().map(|&vertex| snapped.point(vertex));
    Ok(canonical_rotation(points.collect::<GeomResult<Vec<_>>>()?))
}

/// The outer ring and the sorted holes of a retraced region.
fn region_points(
    snapped: &Snapped,
    rings: &[TracedRing],
    region: &TracedRegion,
) -> GeomResult<(Vec<Point2>, Vec<Vec<Point2>>)> {
    let outer = ring_points(snapped, &rings[region.outer])?;
    let holes = region.holes.iter();
    let holes = holes.map(|&hole| ring_points(snapped, &rings[hole]));
    let mut holes = holes.collect::<GeomResult<Vec<_>>>()?;
    holes.sort_by(|left, right| sequence_order(left, right));
    Ok((outer, holes))
}

fn retrace_regions(
    drafts: &Drafts<'_>,
    woven: &Woven,
    snapped: &Snapped,
    limits: Limits,
    exact: &mut PlanePoints,
    options: &ExecutionOptions,
    out: &mut Retraced,
) -> GeomResult<()> {
    let limits = limits.regions;
    let mut budget = PairBudget::new(limits.max_in_plane_pairs, "section in-plane pairs");
    let mut vertices = 0;
    for side in [InPlaneSide::Below, InPlaneSide::Above, InPlaneSide::Both] {
        // The class's boundary, and per ring whether it is an outer one.
        let (mut chain, mut of_ring, mut outer) = (Vec::new(), Vec::new(), Vec::new());
        let mut nodes = Vec::new();
        for (draft, rings) in drafts.regions.iter().zip(&woven.regions) {
            if draft.side != side {
                continue;
            }
            for (index, ring) in rings.iter().enumerate() {
                chain.extend(ring);
                of_ring.extend(ring.iter().map(|_| outer.len()));
                outer.push(index == 0);
            }
            nodes.extend(draft.rings.iter().flatten());
        }
        if chain.is_empty() {
            continue;
        }
        let own = places(nodes.into_iter(), exact)?;
        let mut region_gone = false;
        let left = snapped.ring_boundaries(&chain, &of_ring, outer.len())?;
        for (pieces, &outer) in left.iter().zip(&outer) {
            if outer {
                region_gone = pieces.is_empty();
                out.snapping.collapsed_regions += usize::from(region_gone);
            } else if !region_gone {
                out.snapping.collapsed_holes += usize::from(pieces.is_empty());
            }
        }
        let (_, rings, regions) = retraced(&chain, &own, snapped, &mut budget, options)?;
        for region in &regions {
            let (outer, holes) = region_points(snapped, &rings, region)?;
            vertices += outer.len() + holes.iter().map(Vec::len).sum::<usize>();
            out.regions.push(InPlaneRegion::new(side, outer, holes));
        }
    }
    if out.regions.len() > limits.max_regions {
        return Err(GeomError::BudgetExceeded {
            resource: "section in-plane regions",
        });
    }
    if vertices > limits.max_region_vertices {
        return Err(GeomError::BudgetExceeded {
            resource: "section in-plane region vertices",
        });
    }
    out.regions.sort_by(|left, right| {
        let sides = left.side.cmp(&right.side);
        sides.then_with(|| sequence_order(&left.outer, &right.outer))
    });
    out.pairs[0] = budget.used;
    Ok(())
}

/// The regions of a solid's cut and its chains, which run along their rings.
fn retrace_cut(
    drafts: &Drafts<'_>,
    woven: &Woven,
    snapped: &Snapped,
    limits: Limits,
    exact: &mut PlanePoints,
    options: &ExecutionOptions,
    out: &mut Retraced,
) -> GeomResult<()> {
    let Some(cut) = drafts.cut else {
        return Ok(());
    };
    let max_pairs = limits.cut.map_or(usize::MAX, |cut| cut.max_pairs);
    let mut budget = PairBudget::new(max_pairs, "section cut pairs");
    let mut surviving = BTreeSet::<PieceId>::new();
    for group in &cut.nested.groups {
        // The regions of both sides are in the plane, and retraced already.
        if group[0] >= cut.transversal {
            continue;
        }
        let (mut chain, mut of_ring, mut nodes) = (Vec::new(), Vec::new(), Vec::new());
        // The pieces an edge of a region runs along; the others are cut.
        let mut of_region = BTreeSet::<HalfEdge>::new();
        for (index, &ring) in group.iter().enumerate() {
            let elements = &woven.cut[ring];
            chain.extend(elements);
            of_ring.extend(elements.iter().map(|_| index));
            nodes.extend(&cut.rings[ring].nodes);
            for (&(edge, forward), &is_cut) in elements.iter().zip(&cut.rings[ring].cut) {
                if !is_cut {
                    let pieces = snapped.routes[edge].iter();
                    of_region.extend(pieces.map(|&(piece, along)| HalfEdge {
                        piece,
                        forward: along == forward,
                    }));
                }
            }
        }
        if limits.cut.is_some() {
            let left = snapped.ring_boundaries(&chain, &of_ring, group.len())?;
            if left[0].is_empty() {
                out.snapping.collapsed_regions += 1;
            } else {
                let gone = left[1..].iter().filter(|pieces| pieces.is_empty());
                out.snapping.collapsed_holes += gone.count();
            }
        }
        let own = places(nodes.into_iter(), exact)?;
        let (net, traced, regions) = retraced(&chain, &own, snapped, &mut budget, options)?;
        let cut_pieces = net.iter().filter(|piece| !of_region.contains(piece));
        surviving.extend(cut_pieces.map(|half_edge| half_edge.piece));
        for ring in &traced {
            chains_along(ring, &of_region, snapped, out)?;
        }
        for region in &regions {
            let (outer, holes) = region_points(snapped, &traced, region)?;
            out.cut.push(CutRegion::new(outer, holes));
        }
    }
    let gone = woven.chains.iter().filter(|elements| {
        !elements.iter().any(|&(edge, _)| {
            snapped.routes[edge]
                .iter()
                .any(|(p, _)| surviving.contains(p))
        })
    });
    out.snapping.collapsed_chains += gone.count();
    let both = out.regions.iter().filter(|r| r.side == InPlaneSide::Both);
    let both: Vec<CutRegion> = both
        .map(|region| CutRegion::new(region.outer.clone(), region.holes.clone()))
        .collect();
    out.cut.extend(both);
    out.cut
        .sort_by(|left, right| sequence_order(&left.outer, &right.outer));
    out.pairs[1] = budget.used;
    let Some(limits) = limits.cut else {
        return Ok(());
    };
    let vertices: usize = out
        .cut
        .iter()
        .map(|region| region.outer.len() + region.holes.iter().map(Vec::len).sum::<usize>())
        .sum();
    if out.cut.len() > limits.max_regions {
        return Err(GeomError::BudgetExceeded {
            resource: "section cut regions",
        });
    }
    if vertices > limits.max_region_vertices {
        return Err(GeomError::BudgetExceeded {
            resource: "section cut region vertices",
        });
    }
    Ok(())
}

/// The runs of cut segments along a retraced ring, as chains.
fn chains_along(
    ring: &TracedRing,
    of_region: &BTreeSet<HalfEdge>,
    snapped: &Snapped,
    out: &mut Retraced,
) -> GeomResult<()> {
    let count = ring.half_edges.len();
    let at = |index: usize| ring.half_edges[index % count];
    let ends = |half_edge: HalfEdge| {
        let [a, b] = snapped.arrangement.pieces[half_edge.piece.0].ends;
        if half_edge.forward {
            [a, b]
        } else {
            [b, a]
        }
    };
    let mut push = |vertices: &[VertexId], ends: Option<[ChainEnd; 2]>| -> GeomResult<()> {
        let points = vertices.iter().map(|&vertex| snapped.point(vertex));
        let points = points.collect::<GeomResult<Vec<_>>>()?;
        out.chains.push(written(points, ends, SectionRole::Solid)?);
        Ok(())
    };
    let Some(region) = (0..count).find(|&index| of_region.contains(&at(index))) else {
        return push(&ring.vertices, None);
    };
    let kept: BTreeSet<VertexId> = ring.vertices.iter().copied().collect();
    let on_regions = Some([ChainEnd::InPlaneRegion; 2]);
    let mut run: Vec<VertexId> = Vec::new();
    for index in region + 1..=region + count {
        let half_edge = at(index);
        if of_region.contains(&half_edge) {
            if !run.is_empty() {
                // The run ends where this edge starts, kept or not.
                run.push(ends(half_edge)[0]);
                push(&run, on_regions)?;
                run.clear();
            }
            continue;
        }
        let from = ends(half_edge)[0];
        if run.is_empty() || kept.contains(&from) {
            run.push(from);
        }
    }
    Ok(())
}

/// A chain of a sheet along its own route: parted where it comes back to a
/// place, and without the spurs it runs out and back.
fn follow(
    draft: &ChainDraft,
    elements: &[(usize, bool)],
    snapped: &Snapped,
    role: SectionRole,
    out: &mut Retraced,
) -> GeomResult<()> {
    let mut route: Vec<VertexId> = Vec::new();
    for &(edge, forward) in elements {
        let mut vertices = snapped.route_vertices(edge);
        if !forward {
            vertices.reverse();
        }
        for vertex in vertices {
            if route.last() != Some(&vertex) {
                route.push(vertex);
            }
        }
    }
    let before = out.chains.len();
    let mut path: Vec<VertexId> = Vec::with_capacity(route.len());
    for vertex in route {
        if let Some(at) = path.iter().position(|&seen| seen == vertex) {
            let ring = path.split_off(at);
            // Two places are a spur, out and back.
            if ring.len() > 2 {
                push_sheet_chain(&ring, None, snapped, role, out)?;
            }
        }
        path.push(vertex);
    }
    if draft.ends.is_some() && path.len() > 1 {
        push_sheet_chain(&path, draft.ends, snapped, role, out)?;
    }
    out.snapping.collapsed_chains += usize::from(out.chains.len() == before);
    Ok(())
}

fn push_sheet_chain(
    vertices: &[VertexId],
    ends: Option<[ChainEnd; 2]>,
    snapped: &Snapped,
    role: SectionRole,
    out: &mut Retraced,
) -> GeomResult<()> {
    let points = vertices.iter().map(|&vertex| snapped.point(vertex));
    let points = points.collect::<GeomResult<Vec<_>>>()?;
    out.chains.push(written(points, ends, role)?);
    Ok(())
}
