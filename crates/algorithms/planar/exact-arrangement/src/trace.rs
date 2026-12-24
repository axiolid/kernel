//! Rings of labelled half-edges, outer boundaries and their holes.
//!
//! The caller says which pieces bound a class (a region of one label) and on
//! which side the class lies: a half-edge is a piece with a direction and the
//! class on its left. [`trace`] closes them into rings and nests them:
//!
//! 1. Cycles: at a vertex the half-edge that follows an incoming one is the
//!    first boundary of the class met turning clockwise from the way it came
//!    (the pieces at a vertex are ordered by [`Arrangement::fan`]), so a
//!    vertex where a region pinches is resolved per fan.
//! 2. A cycle is split wherever it comes back to a vertex, so no ring visits
//!    one twice: a region whose boundary meets itself there is written as
//!    simple rings that touch (#478, the rule of ADR 0104).
//! 3. Each ring is an outer ring or a hole by the exact turn at its extreme
//!    vertex.
//! 4. Vertices that the caller does not need are dropped when they lie
//!    strictly between their neighbours on a line.
//! 5. Each hole belongs to the innermost outer ring that holds it, decided
//!    with exact point location.

use std::collections::{BTreeMap, BTreeSet};

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult, Sign};
use axiolid_exact::Arith;

use crate::arrangement::{Arrangement, PairBudget, PieceId, VertexId};
use crate::points::{inconsistent, ExactPoints, Location, PointId, RingBox};

/// A piece with a direction: from `ends[0]` to `ends[1]` when `forward`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct HalfEdge {
    /// The piece.
    pub piece: PieceId,
    /// Whether it runs from `ends[0]` to `ends[1]`.
    pub forward: bool,
}

/// A closed boundary of a class.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TracedRing {
    /// The half-edges of the ring, before vertices were dropped, from the
    /// smallest by `(from, to)` vertex.
    pub half_edges: Vec<HalfEdge>,
    /// The vertices kept, in the order of the half-edges; none twice.
    pub vertices: Vec<VertexId>,
    /// Whether the ring is a hole (clockwise in the frame) rather than an
    /// outer boundary.
    pub hole: bool,
}

/// An outer ring and its holes, as indices into the rings of [`trace`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TracedRegion {
    /// The outer ring.
    pub outer: usize,
    /// The holes, ascending.
    pub holes: Vec<usize>,
}

/// Whether a simple ring is an outer boundary (counter-clockwise in the
/// frame), by the exact turn at its lexicographically smallest vertex, which is
/// a convex corner.
fn is_outer(arrangement: &Arrangement, exact: &ExactPoints, ring: &[usize]) -> GeomResult<bool> {
    let point = |index: usize| arrangement.vertices[ring[index % ring.len()]].point;
    let mut smallest = 0;
    for index in 1..ring.len() {
        if exact.lexicographic(point(index), point(smallest))?.is_lt() {
            smallest = index;
        }
    }
    match exact.orient(
        point(smallest + ring.len() - 1),
        point(smallest),
        point(smallest + 1),
    )? {
        Sign::Positive => Ok(true),
        Sign::Negative => Ok(false),
        _ => Err(GeomError::Degenerate(
            "a ring has a spike at its extreme vertex".into(),
        )),
    }
}

/// Split a closed walk of half-edges by `(from, to)` vertex wherever it comes
/// back to a vertex it left before. Each ring starts at its smallest half-edge.
fn split_walk(walk: &[(usize, usize)], rings: &mut Vec<Vec<(usize, usize)>>) {
    let mut done = |mut ring: Vec<(usize, usize)>| {
        let first = (0..ring.len()).min_by_key(|&at| ring[at]).unwrap_or(0);
        ring.rotate_left(first);
        rings.push(ring);
    };
    let mut stack: Vec<(usize, usize)> = Vec::with_capacity(walk.len());
    let mut position = BTreeMap::<usize, usize>::new();
    for &edge in walk {
        if let Some(&at) = position.get(&edge.0) {
            let ring = stack.split_off(at);
            for (from, _) in &ring {
                position.remove(from);
            }
            done(ring);
        }
        position.insert(edge.0, stack.len());
        stack.push(edge);
    }
    done(stack);
}

/// Drop vertices that lie strictly between their neighbours on a line and
/// that `keep` does not ask for; a spike is refused.
fn simplify(
    arrangement: &Arrangement,
    exact: &ExactPoints,
    ring: &mut Vec<usize>,
    keep: &dyn Fn(VertexId) -> bool,
    options: &ExecutionOptions,
) -> GeomResult<()> {
    let collapsed = || GeomError::Degenerate("a ring collapsed under simplification".into());
    let mut index = 0usize;
    let mut clean = 0usize;
    while clean < ring.len() {
        options.check_cancelled()?;
        if ring.len() < 3 {
            return Err(collapsed());
        }
        let at = index % ring.len();
        let (previous, vertex, next) = (
            ring[(at + ring.len() - 1) % ring.len()],
            ring[at],
            ring[(at + 1) % ring.len()],
        );
        let point = |vertex: usize| arrangement.vertices[vertex].point;
        if exact.orient(point(previous), point(vertex), point(next))? != Sign::Zero {
            clean += 1;
            index = at + 1;
            continue;
        }
        if !exact.strictly_between(point(previous), point(vertex), point(next))? {
            return Err(GeomError::Degenerate(
                "a ring has a zero-width spike".into(),
            ));
        }
        if keep(VertexId(vertex)) {
            clean += 1;
            index = at + 1;
            continue;
        }
        ring.remove(at);
        clean = 0;
        index = (at + ring.len().saturating_sub(1)) % ring.len().max(1);
    }
    if ring.len() < 3 {
        return Err(collapsed());
    }
    Ok(())
}

/// Whether `inner` lies in `outer`: its vertices not on the boundary agree.
/// Where every vertex touches `outer`, the midpoint of the first edge of
/// `inner` that is off it decides: the rings are simple and meet only at
/// points. `Degenerate` where the vertices disagree or nothing decides.
fn within(exact: &ExactPoints, inner: &[PointId], outer: &[PointId]) -> GeomResult<bool> {
    let (mut inside, mut outside) = (false, false);
    for &node in inner {
        match exact.locate(node, outer)? {
            Location::Inside => inside = true,
            Location::Outside => outside = true,
            Location::Boundary => {}
        }
    }
    match (inside, outside) {
        (true, false) => return Ok(true),
        (false, true) => return Ok(false),
        (true, true) => return Err(undecided_nesting()),
        (false, false) => {}
    }
    let mut store = ExactPoints::with_frame_sign(exact.frame_sign());
    let outline = outer
        .iter()
        .map(|&id| store.push(exact.exact(id).clone()))
        .collect::<GeomResult<Vec<_>>>()?;
    for (index, &from) in inner.iter().enumerate() {
        let [x1, y1, w1] = exact.exact(from);
        let [x2, y2, w2] = exact.exact(inner[(index + 1) % inner.len()]);
        let weight = w1.mul(w2);
        let middle = store.push([
            x1.mul(w2).add(&x2.mul(w1)),
            y1.mul(w2).add(&y2.mul(w1)),
            weight.add(&weight),
        ])?;
        match store.locate(middle, &outline)? {
            Location::Inside => return Ok(true),
            Location::Outside => return Ok(false),
            Location::Boundary => {}
        }
    }
    Err(undecided_nesting())
}

fn undecided_nesting() -> GeomError {
    GeomError::Degenerate("rings cross or coincide where one is to lie in the other".into())
}

/// Close `half_edges`, which all carry one class on their left, into rings
/// and nest them.
///
/// `keep` says which vertices a ring must keep even where it runs straight
/// through them, typically those where other boundary meets; a region's own
/// boundary meeting itself is such a vertex. Each pair of
/// rings whose containment is decided counts against `budget`. Returns the
/// rings in the order of their smallest half-edge by `(from, to)` vertex, and
/// the regions, one per outer ring in that order. No ring visits a vertex
/// twice.
pub fn trace(
    points: &ExactPoints,
    arrangement: &Arrangement,
    half_edges: &[HalfEdge],
    keep: &dyn Fn(VertexId) -> bool,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> GeomResult<(Vec<TracedRing>, Vec<TracedRegion>)> {
    let mut by_ends = BTreeMap::<(usize, usize), HalfEdge>::new();
    for &half_edge in half_edges {
        let ends = arrangement.pieces[half_edge.piece.0].ends;
        let (from, to) = if half_edge.forward {
            (ends[0].0, ends[1].0)
        } else {
            (ends[1].0, ends[0].0)
        };
        by_ends.insert((from, to), half_edge);
    }
    let mut fans = BTreeMap::<usize, Vec<(PieceId, bool)>>::new();
    let mut seen = BTreeSet::<(usize, usize)>::new();
    let mut simple = Vec::<Vec<(usize, usize)>>::new();
    for &start in by_ends.keys() {
        if seen.contains(&start) {
            continue;
        }
        let mut edges = Vec::new();
        let mut edge = start;
        loop {
            options.check_cancelled()?;
            seen.insert(edge);
            edges.push(edge);
            let after = next_vertex(points, arrangement, &mut fans, &by_ends, edge)?;
            edge = (edge.1, after);
            if edge == start {
                break;
            }
            if !by_ends.contains_key(&edge) || seen.contains(&edge) || edges.len() > by_ends.len() {
                return Err(inconsistent());
            }
        }
        split_walk(&edges, &mut simple);
    }
    simple.sort_unstable_by_key(|ring| ring[0]);
    let mut cycles = Vec::with_capacity(simple.len());
    for edges in simple {
        let mut ring: Vec<usize> = edges.iter().map(|&(from, _)| from).collect();
        let outer = is_outer(arrangement, points, &ring)?;
        simplify(arrangement, points, &mut ring, keep, options)?;
        cycles.push((edges, ring, outer));
    }

    let rings: Vec<Vec<PointId>> = cycles
        .iter()
        .map(|(_, ring, _)| {
            ring.iter()
                .map(|&vertex| arrangement.vertices[vertex].point)
                .collect()
        })
        .collect();
    let boxes: Vec<RingBox> = rings.iter().map(|ring| points.ring_box(ring)).collect();
    let mut owner = vec![None::<usize>; cycles.len()];
    for (hole, (_, _, outer)) in cycles.iter().enumerate() {
        if *outer {
            continue;
        }
        let mut containers = Vec::new();
        for (candidate, (_, _, other_outer)) in cycles.iter().enumerate() {
            if !other_outer || !boxes[hole].possibly_within(&boxes[candidate]) {
                continue;
            }
            options.check_cancelled()?;
            budget.count()?;
            if within(points, &rings[hole], &rings[candidate])? {
                containers.push(candidate);
            }
        }
        let mut innermost = Vec::new();
        for &candidate in &containers {
            let mut holds_all = true;
            for &other in &containers {
                if other == candidate {
                    continue;
                }
                budget.count()?;
                if !within(points, &rings[candidate], &rings[other])? {
                    holds_all = false;
                    break;
                }
            }
            if holds_all {
                innermost.push(candidate);
            }
        }
        match innermost.as_slice() {
            [only] => owner[hole] = Some(*only),
            _ => {
                return Err(GeomError::Degenerate(
                    "a hole has no single innermost outer boundary".into(),
                ))
            }
        }
    }
    if owner
        .iter()
        .zip(&cycles)
        .any(|(owned, (_, _, outer))| !outer && owned.is_none())
    {
        return Err(GeomError::Degenerate(
            "a component has a hole but no outer boundary".into(),
        ));
    }
    let regions = cycles
        .iter()
        .enumerate()
        .filter(|(_, (_, _, outer))| *outer)
        .map(|(index, _)| TracedRegion {
            outer: index,
            holes: owner
                .iter()
                .enumerate()
                .filter(|(_, owned)| **owned == Some(index))
                .map(|(hole, _)| hole)
                .collect(),
        })
        .collect();
    let rings = cycles
        .into_iter()
        .map(|(edges, ring, outer)| TracedRing {
            half_edges: edges.iter().map(|ends| by_ends[ends]).collect(),
            vertices: ring.into_iter().map(VertexId).collect(),
            hole: !outer,
        })
        .collect();
    Ok((rings, regions))
}

/// Refuse a class that winds more than once at some point.
///
/// Every point has winding 0 or 1 for the class when each outer ring lies in
/// as many outer rings as holes of the class, and each hole in one more
/// outer ring than holes. Counts each ring's containment in every other ring
/// whose box can hold it; each decided containment counts against `budget`.
pub fn check_winding(
    points: &ExactPoints,
    arrangement: &Arrangement,
    rings: &[TracedRing],
    regions: &[TracedRegion],
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> GeomResult<()> {
    if regions.iter().any(|region| {
        rings[region.outer].hole || region.holes.iter().any(|&hole| !rings[hole].hole)
    }) {
        return Err(inconsistent());
    }
    let outlines: Vec<Vec<PointId>> = rings
        .iter()
        .map(|ring| {
            ring.vertices
                .iter()
                .map(|vertex| arrangement.vertices[vertex.0].point)
                .collect()
        })
        .collect();
    let boxes: Vec<RingBox> = outlines.iter().map(|ring| points.ring_box(ring)).collect();
    for (index, ring) in rings.iter().enumerate() {
        let (mut outers, mut holes) = (0i64, 0i64);
        for (other, container) in rings.iter().enumerate() {
            if other == index || !boxes[index].possibly_within(&boxes[other]) {
                continue;
            }
            options.check_cancelled()?;
            budget.count()?;
            if within(points, &outlines[index], &outlines[other])? {
                if container.hole {
                    holes += 1;
                } else {
                    outers += 1;
                }
            }
        }
        if outers - holes != i64::from(ring.hole) {
            return Err(GeomError::Degenerate(
                "a class winds twice after snap rounding".into(),
            ));
        }
    }
    Ok(())
}

/// The vertex the boundary leaves `edge.1` for, after it came along `edge`:
/// the first half-edge met turning clockwise from the way it came.
fn next_vertex(
    points: &ExactPoints,
    arrangement: &Arrangement,
    fans: &mut BTreeMap<usize, Vec<(PieceId, bool)>>,
    half_edges: &BTreeMap<(usize, usize), HalfEdge>,
    (from, at): (usize, usize),
) -> GeomResult<usize> {
    let fan = match fans.entry(at) {
        std::collections::btree_map::Entry::Occupied(known) => known.into_mut(),
        std::collections::btree_map::Entry::Vacant(vacant) => {
            vacant.insert(arrangement.fan(points, VertexId(at))?)
        }
    };
    let to_of = |&(piece, forward): &(PieceId, bool)| {
        arrangement.pieces[piece.0].ends[usize::from(forward)].0
    };
    let index = fan
        .iter()
        .position(|spoke| to_of(spoke) == from)
        .ok_or_else(inconsistent)?;
    for step in 1..=fan.len() {
        let to = to_of(&fan[(index + fan.len() - step) % fan.len()]);
        if half_edges.contains_key(&(at, to)) {
            return Ok(to);
        }
    }
    Err(inconsistent())
}

#[cfg(test)]
mod tests {
    use super::split_walk;

    /// A ring a walk comes to at a vertex that is not its smallest starts at its
    /// smallest half-edge all the same.
    #[test]
    fn a_split_ring_starts_at_its_smallest_half_edge() {
        let mut rings = Vec::new();
        split_walk(
            &[(0, 5), (5, 3), (3, 4), (4, 5), (5, 1), (1, 0)],
            &mut rings,
        );
        assert_eq!(
            rings,
            [vec![(3, 4), (4, 5), (5, 3)], vec![(0, 5), (5, 1), (1, 0)]]
        );
    }
}
