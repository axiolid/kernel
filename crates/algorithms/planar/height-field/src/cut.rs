//! The boundaries of one result, rounded.
//!
//! A result is made of classes of faces: the faces one piece of a field wins,
//! the faces between two fields. Its boundary is where the class changes. The
//! vertices the boundary runs straight through are dropped while the
//! coordinates are exact, and what is left is snap-rounded once for all of the
//! result's classes, so that neighbours share every vertex.

use std::collections::{BTreeMap, HashMap};

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult, Sign};
use axiolid_core::Point2;
use axiolid_exact_arrangement::{
    round_ratio, snap_round, trace, HalfEdge, PairBudget, Segment, Snapped, TracedRegion,
    TracedRing, VertexId,
};
use axiolid_predicates::orient2d;
use axiolid_triangulate::{triangulate_domain, Ring};

use crate::overlay::{inconsistent, HeightArrangement, PAIRS};
use crate::{HeightSource, SnapEvidence};

/// Rings on the snapped arrangement and how they nest.
pub(crate) type Traced = (Vec<TracedRing>, Vec<TracedRegion>);

/// The vertices a boundary must keep, given the two ends of each of its
/// pieces: all but those two pieces run straight through.
fn kept(
    count: usize,
    pieces: impl Iterator<Item = [usize; 2]>,
    straight: impl Fn(usize, usize, usize) -> GeomResult<bool>,
) -> GeomResult<Vec<bool>> {
    let mut around: Vec<Vec<usize>> = vec![Vec::new(); count];
    for [a, b] in pieces {
        around[a].push(b);
        around[b].push(a);
    }
    around
        .iter()
        .enumerate()
        .map(|(vertex, others)| match others[..] {
            // Two distinct pieces at a vertex never fold onto each other.
            [a, b] => Ok(!straight(a, vertex, b)?),
            _ => Ok(true),
        })
        .collect()
}

/// The rounded boundaries of one result.
pub(crate) struct Cut<'a> {
    pub whole: &'a HeightArrangement,
    pub snapped: Snapped,
    /// Per piece of the exact arrangement, the edge it is part of and whether
    /// it runs the edge's way; `None` off the boundary.
    edge_of: Vec<Option<(usize, bool)>>,
    /// Per edge, one of its pieces.
    piece_of: Vec<usize>,
    /// Per snapped vertex, the exact vertex its heights are read at.
    origin: Vec<usize>,
    pub budget: PairBudget,
}

impl<'a> Cut<'a> {
    /// Round the pieces where `changes` says some class of the result differs
    /// between the faces left and right.
    pub(crate) fn new(
        whole: &'a HeightArrangement,
        changes: impl Fn(usize, usize) -> bool,
        options: &ExecutionOptions,
    ) -> GeomResult<Self> {
        let mut budget = PairBudget::new(whole.limits.max_candidate_pairs, PAIRS);
        let pieces = &whole.arrangement.pieces;
        let on: Vec<bool> = (0..pieces.len())
            .map(|piece| {
                let [left, right] = whole.sides(piece);
                changes(left, right)
            })
            .collect();
        let ends = |piece: usize| pieces[piece].ends.map(|end| end.0);
        let point = |vertex: usize| whole.arrangement.vertices[vertex].point;
        let keep = kept(
            whole.arrangement.vertices.len(),
            (0..pieces.len()).filter(|&piece| on[piece]).map(ends),
            |a, at, b| Ok(whole.points.orient(point(a), point(at), point(b))? == Sign::Zero),
        )?;

        // Walk the pieces between two kept vertices as one edge.
        let mut at: Vec<Vec<usize>> = vec![Vec::new(); keep.len()];
        for piece in (0..pieces.len()).filter(|&piece| on[piece]) {
            for end in ends(piece) {
                at[end].push(piece);
            }
        }
        let mut edge_of: Vec<Option<(usize, bool)>> = vec![None; pieces.len()];
        let mut piece_of = Vec::new();
        let mut segments: Vec<Segment> = Vec::new();
        let mut corners: Vec<usize> = Vec::new();
        for start in (0..keep.len()).filter(|&vertex| keep[vertex]) {
            for &first in &at[start] {
                if edge_of[first].is_some() {
                    continue;
                }
                let edge = segments.len();
                let (mut piece, mut from) = (first, start);
                loop {
                    let [a, b] = ends(piece);
                    edge_of[piece] = Some((edge, a == from));
                    from = if a == from { b } else { a };
                    if keep[from] {
                        break;
                    }
                    piece = *at[from]
                        .iter()
                        .find(|&&next| next != piece)
                        .ok_or_else(inconsistent)?;
                }
                piece_of.push(first);
                corners.extend([start, from]);
                segments.push(Segment {
                    ends: [point(start), point(from)],
                });
            }
        }
        if (0..pieces.len()).any(|piece| on[piece] && edge_of[piece].is_none()) {
            return Err(inconsistent());
        }
        let snapped = snap_round(&whole.points, &segments, &mut budget, 0, options)?;
        corners.sort_unstable();
        corners.dedup();
        let origin = origins(whole, &snapped, &corners)?;
        Ok(Self {
            whole,
            snapped,
            edge_of,
            piece_of,
            origin,
            budget,
        })
    }

    pub(crate) fn evidence(&self) -> SnapEvidence {
        SnapEvidence {
            displacement: self.snapped.displacement,
            rerouted_edges: self.snapped.rerouted,
        }
    }

    /// The plan position of a snapped vertex.
    pub(crate) fn at(&self, vertex: usize) -> GeomResult<Point2> {
        self.snapped.point(VertexId(vertex))
    }

    pub(crate) fn source(&self, piece: usize) -> HeightSource {
        let piece = &self.whole.pieces[piece];
        HeightSource {
            field: piece.field,
            piece: piece.source,
        }
    }

    /// The height of the field of `piece` at a snapped vertex: that at the
    /// exact vertex it came from, on the plane of `piece` where the field ends
    /// short of it.
    pub(crate) fn height(&self, vertex: usize, piece: usize) -> GeomResult<f64> {
        let whole = self.whole;
        let origin = self.origin[vertex];
        let height = whole.heights[origin * whole.field_count + whole.pieces[piece].field];
        if !height.is_nan() {
            return Ok(height);
        }
        let [n, d] = whole.height_at(origin, piece);
        round_ratio(&n, &d).ok_or_else(inconsistent)
    }

    /// The net boundary of every class of faces after rounding: `class_of`
    /// says which class a face is in.
    pub(crate) fn boundaries<K: Ord + Copy>(
        &self,
        class_of: impl Fn(usize) -> Option<K>,
    ) -> GeomResult<Vec<(K, Vec<HalfEdge>)>> {
        let mut chains: BTreeMap<K, Vec<(usize, bool)>> = BTreeMap::new();
        // The class on either side is the same all along an edge: where it
        // changes, a third boundary piece meets it.
        for (edge, &piece) in self.piece_of.iter().enumerate() {
            let (_, along) = self.edge_of[piece].ok_or_else(inconsistent)?;
            let [left, right] = self.whole.sides(piece).map(&class_of);
            if left == right {
                continue;
            }
            for (class, forward) in [(left, along), (right, !along)] {
                if let Some(class) = class {
                    chains.entry(class).or_default().push((edge, forward));
                }
            }
        }
        chains
            .into_iter()
            .map(|(class, chain)| Ok((class, self.snapped.class_boundary(&chain)?.half_edges)))
            .collect()
    }

    /// The vertices the rings of a result must keep, given its net boundaries.
    pub(crate) fn kept<'b>(
        &self,
        boundaries: impl Iterator<Item = &'b Vec<HalfEdge>>,
    ) -> GeomResult<Vec<bool>> {
        let pieces = &self.snapped.arrangement.pieces;
        let mut on = vec![false; pieces.len()];
        for half_edge in boundaries.flatten() {
            on[half_edge.piece.0] = true;
        }
        let ends = pieces.iter().zip(&on).filter(|(_, &on)| on);
        kept(
            self.snapped.arrangement.vertices.len(),
            ends.map(|(piece, _)| piece.ends.map(|end| end.0)),
            |a, at, b| {
                let turn = orient2d(self.at(a)?, self.at(at)?, self.at(b)?);
                Ok(turn.sign() == Some(Sign::Zero))
            },
        )
    }

    pub(crate) fn rings(
        &mut self,
        half_edges: &[HalfEdge],
        keep: &[bool],
        options: &ExecutionOptions,
    ) -> GeomResult<Traced> {
        trace(
            &self.snapped.points,
            &self.snapped.arrangement,
            half_edges,
            &|vertex| keep[vertex.0],
            &mut self.budget,
            options,
        )
    }

    /// The triangles of the regions of one class, counter-clockwise, over the
    /// ring vertices alone.
    pub(crate) fn fill(&self, (rings, regions): &Traced) -> GeomResult<Vec<[usize; 3]>> {
        let mut out = Vec::new();
        for region in regions {
            let outer = &rings[region.outer].vertices;
            if let ([a, b, c], []) = (&outer[..], &region.holes[..]) {
                out.push([a.0, b.0, c.0]);
                continue;
            }
            let mut loops = Vec::new();
            for &ring in std::iter::once(&region.outer).chain(&region.holes) {
                split(&rings[ring].vertices, &mut loops);
            }
            let mut index: HashMap<usize, u32> = HashMap::new();
            let mut vertices = Vec::new();
            let mut positions = Vec::new();
            let mut bounds = Vec::new();
            for simple in loops {
                let mut ring = Vec::with_capacity(simple.len());
                for &vertex in &simple {
                    let next = vertices.len() as u32;
                    let local = *index.entry(vertex).or_insert(next);
                    if local == next {
                        vertices.push(vertex);
                        positions.push(self.at(vertex)?);
                    }
                    ring.push(local);
                }
                bounds.push(if counter_clockwise(&positions, &ring)? {
                    Ring::outer(ring)
                } else {
                    Ring::hole(ring)
                });
            }
            let filled = triangulate_domain(&positions, &[], &bounds).map_err(|error| {
                GeomError::Degenerate(format!("a height-field region cannot be filled: {error}"))
            })?;
            out.extend(
                filled
                    .triangles()
                    .as_chunks::<3>()
                    .0
                    .iter()
                    .map(|corners| corners.map(|k| vertices[k as usize])),
            );
        }
        Ok(out)
    }
}

/// The exact vertex each snapped one is read at. Where several of `corners`
/// round to one position, the one where most fields agree, so that a crossing
/// stays one.
fn origins(
    whole: &HeightArrangement,
    snapped: &Snapped,
    corners: &[usize],
) -> GeomResult<Vec<usize>> {
    let key = |p: Point2| [(p.x + 0.0).to_bits(), (p.y + 0.0).to_bits()];
    let count = snapped.arrangement.vertices.len();
    let mut at: HashMap<[u64; 2], usize> = HashMap::new();
    for vertex in 0..count {
        at.insert(key(snapped.point(VertexId(vertex))?), vertex);
    }
    let agreeing = |vertex: usize| {
        let first = vertex * whole.field_count;
        let heights = &whole.heights[first..first + whole.field_count];
        let mut pairs = 0usize;
        for (k, a) in heights.iter().enumerate() {
            pairs += heights[k + 1..].iter().filter(|&b| a == b).count();
        }
        pairs
    };
    let mut origin: Vec<Option<(usize, usize)>> = vec![None; count];
    for &vertex in corners {
        let position = whole
            .points
            .round(whole.arrangement.vertices[vertex].point)?;
        // A vertex whose every edge collapsed has no snapped one.
        let Some(&snapped) = at.get(&key(position)) else {
            continue;
        };
        let pairs = agreeing(vertex);
        if origin[snapped].is_none_or(|(_, best)| pairs > best) {
            origin[snapped] = Some((vertex, pairs));
        }
    }
    origin
        .into_iter()
        .map(|found| found.map(|(vertex, _)| vertex).ok_or_else(inconsistent))
        .collect()
}

/// Cut a ring where it returns to a vertex, into rings that visit every
/// vertex once.
fn split(ring: &[VertexId], out: &mut Vec<Vec<usize>>) {
    let mut path: Vec<usize> = Vec::with_capacity(ring.len());
    let mut position: HashMap<usize, usize> = HashMap::new();
    for vertex in ring.iter().map(|vertex| vertex.0) {
        if let Some(&from) = position.get(&vertex) {
            let inner = path.split_off(from + 1);
            for dropped in &inner {
                position.remove(dropped);
            }
            let mut simple = vec![vertex];
            simple.extend(inner);
            out.push(simple);
        } else {
            position.insert(vertex, path.len());
            path.push(vertex);
        }
    }
    out.push(path);
}

/// The sense of a simple ring, by the turn at its smallest vertex.
fn counter_clockwise(positions: &[Point2], ring: &[u32]) -> GeomResult<bool> {
    let at = |k: usize| positions[ring[k % ring.len()] as usize];
    let count = ring.len();
    let extreme = (0..count)
        .min_by(|&a, &b| {
            let (a, b) = (at(a), at(b));
            a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y))
        })
        .ok_or_else(inconsistent)?;
    match orient2d(at(extreme + count - 1), at(extreme), at(extreme + 1)).sign() {
        Some(Sign::Positive) => Ok(true),
        Some(Sign::Negative) => Ok(false),
        _ => Err(inconsistent()),
    }
}
