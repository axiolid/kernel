//! Exact subdivision of the plane by any number of arc rings (#120).
//!
//! The two-operand boolean keeps only the pieces one operation needs. A
//! stepped or stacked solid needs every piece at once: the section changes
//! with height, and the wall between two heights, the ledge where the
//! section steps and each cap are all bounded by pieces of the same
//! boundaries. Computing them from one subdivision is what makes the faces
//! of such a solid agree on every shared vertex, which separate overlays
//! could not promise after rounding.
//!
//! Every decision here is the same exact sign the boolean uses: where
//! boundaries cross, whether two rings share a piece, which rings contain
//! the region on each side of a piece.
//!
//! Soups whose rings share no edges (#218) are cut into many pieces, and
//! two facts spare most of them a search: a segment no other boundary runs
//! along (no other segment meets it in two points) is carried by its own
//! ring only, since another boundary through one of its pieces would cross
//! it there and make a stop; and along such a segment, a stop where
//! exactly one other segment crosses, interior to both, enters or leaves
//! only that segment's ring, which one following from whether the
//! previous piece lay in it. The rings
//! containing each later piece follow from the previous piece's; the first
//! piece counts windings from a sample.
//!
//! A long edge that many others stand on (rooms on a corridor, #448) would
//! cost the square of their number if each piece were tested against all of
//! them, so each shared stretch is placed on the edge's stops and the pieces
//! are swept in order, testing a piece against the stretches covering it.
//!
//! Soups of overlapping slender parts (#315) cross one another about `k^2`
//! times, and their long, turned edges have boxes holding much of the
//! soup, so every search a piece made through the boxes found `O(k)`
//! candidates: the time grew about `k^2.65`. Four facts keep each piece's
//! work near constant, each exact:
//!
//! - A boundary carrying a piece of an edge runs along it for a stretch,
//!   whose two ends both are points the edge has in common with it. So
//!   the carriers are searched among the edge itself and the edges it
//!   shares two or more points with, recorded while splitting, and of
//!   those only the ones whose stretch covers the piece.
//! - Across any stop that is not a simple crossing, only the rings met
//!   there can change their winding number between the two pieces' samples,
//!   so only they are counted again; the others carry over.
//! - The points met along an edge are collected and sorted along it once,
//!   copies of a point merged, instead of each being looked up among the
//!   points met before.
//! - A segment given more than once (a soup overlaid with itself, a face
//!   and its twin) meets each other segment at the same points every
//!   time: they are computed once per pair of distinct segments and
//!   shared, so their copies are one point to every later question.
//!
//! Soups whose parts line up (#338) give many copies of one segment and
//! many edges through one vertex. Two more facts keep that near linear:
//!
//! - Of the edges with the same two ends, in either order, the first
//!   (by ring) keeps every piece, which the others carry too. So the
//!   later copies are not paired among themselves; each is paired with
//!   the first, which puts the first among its carriers.
//! - A point at an edge's own end is its first or last stop whatever else
//!   meets it there, and the rings met at a stop are read only between
//!   two pieces, so that point is not recorded for that edge.
//!
//! With a memory budget (`crate::budget`, ADR 0088) the build charges the
//! edges, every recorded point, the pieces and each piece's rings before
//! it holds them.
//!
//! Debug builds search and count as before for every piece and check the
//! shortcuts against that.

use axiolid_guarantees::Sign;

use axiolid_core::Point2;

use crate::arc::ArcRing;
use crate::budget::{self, Charge};
use crate::{OverlayError, OverlayRefusal};

use super::boxes::BoxTree;
use super::edge::Bounds;
use super::edge::{crossings, Edge};
use super::point::{same_point, sign, Pred, XPoint};
use super::{
    assemble, cmp_y, crossing, edges_of, monotone, sample, tangent_of, Carrier, Mono, Piece,
    WordMap,
};

/// One piece of the subdivision, before rounding.
pub(crate) struct RawEdge {
    /// Index of the exact start vertex in [`Raw::vertices`].
    pub(crate) from: usize,
    /// Index of the exact end vertex.
    pub(crate) to: usize,
    /// Bulge of the piece, for its direction of travel.
    pub(crate) bulge: f64,
    /// Rings that contain the piece, and so both sides of it, without
    /// carrying it; ascending. Kept sparse: a subdivision of thousands of
    /// rings has each piece inside a handful.
    pub(crate) inside: Vec<usize>,
    /// Rings whose boundary carries the piece: `(ring, edge, same way)`.
    pub(crate) sources: Vec<(usize, usize, bool)>,
}

/// The exact subdivision: vertices, pieces, and their memberships.
pub(crate) struct Raw {
    pieces: Vec<Piece>,
    vertices: Vec<XPoint>,
    pub(crate) edges: Vec<RawEdge>,
}

impl Raw {
    /// Rounded vertex positions, one per distinct exact point.
    pub(crate) fn vertex_positions(&self) -> Vec<axiolid_core::Point2> {
        self.vertices.iter().map(XPoint::rounded).collect()
    }

    /// The rounded position of one vertex (see [`Raw::vertex_positions`]).
    pub(crate) fn vertex_position(&self, index: usize) -> axiolid_core::Point2 {
        self.vertices[index].rounded()
    }

    /// The exact point strictly inside piece `index`, the one the piece's
    /// memberships were read at.
    pub(crate) fn sample(&self, index: usize) -> &XPoint {
        &self.pieces[index].sample
    }

    /// Whether a boundary arriving along one use and leaving along the next
    /// goes straight on: both pieces straight, exactly parallel and the
    /// same way. Such a vertex only marks where another ring's boundary
    /// touched and can be dropped without moving the boundary.
    pub(crate) fn straight_on(&self, arriving: (usize, bool), leaving: (usize, bool)) -> bool {
        let (a, b) = (&self.pieces[arriving.0], &self.pieces[leaving.0]);
        if a.arc.is_some() || b.arc.is_some() {
            return false;
        }
        let travel = |piece: &Piece, reversed: bool| {
            if reversed {
                piece.clone().reversed().tangent
            } else {
                piece.tangent.clone()
            }
        };
        let (u, v) = (travel(a, arriving.1), travel(b, leaving.1));
        let at = if leaving.1 { &b.to } else { &b.from };
        let ask = |cross| {
            sign(Pred::Tangents {
                at,
                u: &u,
                v: &v,
                cross,
            })
        };
        ask(true) == Sign::Zero && ask(false) == Sign::Positive
    }

    /// Link the pieces with `keep[i] = Some(reversed)` into regions.
    ///
    /// Each region is its outer ring and its holes, every ring a list of
    /// `(piece, reversed)` uses in travel order.
    pub(crate) fn regions(
        &self,
        keep: &[Option<bool>],
    ) -> Result<Vec<(RingUses, Vec<RingUses>)>, OverlayError> {
        let kept: Vec<Piece> = self
            .pieces
            .iter()
            .zip(keep)
            .filter_map(|(piece, keep)| {
                keep.map(|reversed| {
                    if reversed {
                        piece.clone().reversed()
                    } else {
                        piece.clone()
                    }
                })
            })
            .collect();
        let uses = |ring: &[Piece]| ring.iter().map(|p| (p.tag, p.flipped)).collect();
        Ok(assemble(kept)?
            .into_iter()
            .map(|(outer, holes)| (uses(&outer), holes.iter().map(|h| uses(h)).collect()))
            .collect())
    }
}

/// A ring as `(piece, reversed)` uses.
pub(crate) type RingUses = Vec<(usize, bool)>;

/// A point where another ring's boundary meets an edge: the point, the
/// crossing edge when the crossing is simple, and the other ring (`None`
/// for the edge's own ends).
type Meeting = (XPoint, Option<usize>, Option<usize>);

/// One ring's boundary, split into monotone parts for winding numbers.
struct Winder {
    bounds: Bounds,
    /// In ring order, each part's end the next one's start.
    parts: Vec<Mono>,
    /// Boxes of runs of consecutive parts: [`RUN`] parts each at the first
    /// level, two runs of the level below at each other, up to one of them all.
    /// Empty for a ring short enough to scan, or with a box that cannot be
    /// tested.
    runs: Vec<Vec<Bounds>>,
}

/// Parts in one run of the first level.
const RUN: usize = 8;
/// Parts up to which a scan beats the runs.
const SCAN: usize = 32;

impl Winder {
    fn new<'a>(own: impl Iterator<Item = &'a Edge> + Clone) -> Self {
        let mut parts = Vec::new();
        let mut boxes = Vec::new();
        for edge in own.clone() {
            for part in monotone(edge) {
                parts.push(part);
                boxes.push(edge.bounds);
            }
        }
        let bounds = Bounds::hull(own.map(|e| e.bounds)).expect("a ring has edges");
        let mut runs: Vec<Vec<Bounds>> = Vec::new();
        if parts.len() > SCAN && !boxes.iter().any(Bounds::has_nan) {
            let hulls = |below: &[Bounds], each: usize| -> Vec<Bounds> {
                below
                    .chunks(each)
                    .filter_map(|run| Bounds::hull(run.iter().copied()))
                    .collect()
            };
            let mut level = hulls(&boxes, RUN);
            while level.len() > 1 {
                let above = hulls(&level, 2);
                runs.push(level);
                level = above;
            }
            runs.push(level);
        }
        Self {
            bounds,
            parts,
            runs,
        }
    }

    /// The winding number around `s`, which is not on the boundary: the
    /// parts' crossings of the horizontal through `s` right of it, up less
    /// down.
    fn winding(&self, s: &XPoint) -> i64 {
        match self.runs.len() {
            0 => self.scan(0, self.parts.len(), s),
            levels => self.run(levels - 1, 0, s),
        }
    }

    fn scan(&self, from: usize, to: usize, s: &XPoint) -> i64 {
        #[cfg(test)]
        CROSSED.with(|c| c.set(c.get() + to - from));
        self.parts[from..to]
            .iter()
            .map(|part| crossing(part, s))
            .sum()
    }

    /// What one run's parts add to the winding number around `s`.
    ///
    /// A run wholly left of `s`, above it or below it adds nothing. In a run
    /// wholly right of it every crossing counts, and a part goes up through
    /// the horizontal where its end lies above `s` and its start does not
    /// ([`crossing`]'s rule), so consecutive parts cancel and only the run's
    /// two ends are left (#512): a comb whose teeth all reach the height of `s`
    /// costs their number's logarithm.
    fn run(&self, level: usize, index: usize, s: &XPoint) -> i64 {
        let (sx, sy) = s.enclosures();
        let bounds = &self.runs[level][index];
        if !bounds.may_hold((sx.0, f64::INFINITY), sy) {
            return 0;
        }
        let parts = RUN << level;
        let (from, to) = (index * parts, ((index + 1) * parts).min(self.parts.len()));
        if bounds.is_right_of(sx) {
            let above = |p: &XPoint| i64::from(cmp_y(p, s) == Sign::Positive);
            return above(&self.parts[to - 1].b) - above(&self.parts[from].a);
        }
        if level == 0 {
            return self.scan(from, to, s);
        }
        let below = &self.runs[level - 1];
        let mut sum = self.run(level - 1, 2 * index, s);
        if 2 * index + 1 < below.len() {
            sum += self.run(level - 1, 2 * index + 1, s);
        }
        sum
    }
}

/// Winding numbers of closed rings around exact points: the rings'
/// monotone parts, a box tree over the rings and, per long ring, boxes of
/// runs of its parts (the ring build's counting, shared).
pub(crate) struct Windings {
    rings: Vec<Winder>,
    tree: BoxTree,
    near: Vec<usize>,
    stack: Vec<usize>,
}

impl Windings {
    pub(crate) fn new(rings: &[ArcRing]) -> Self {
        let rings: Vec<Winder> = rings
            .iter()
            .map(|ring| Winder::new(edges_of(ring).iter()))
            .collect();
        let tree = BoxTree::new(rings.iter().map(|w| w.bounds).collect());
        Self {
            rings,
            tree,
            near: Vec::new(),
            stack: Vec::new(),
        }
    }

    /// The rings, ascending, with a nonzero winding number around `s`
    /// (which lies on no ring's boundary), leaving out those `skip` names.
    pub(crate) fn holding(
        &mut self,
        s: &XPoint,
        skip: impl Fn(usize) -> bool,
        out: &mut Vec<usize>,
    ) {
        let (sx, sy) = s.enclosures();
        self.tree
            .query_into(|b| b.may_hold(sx, sy), &mut self.near, &mut self.stack);
        out.clear();
        out.extend(
            self.near
                .iter()
                .copied()
                .filter(|&ring| !skip(ring) && self.rings[ring].winding(s) != 0),
        );
    }
}

#[cfg(test)]
thread_local! {
    /// Edges tested as carriers, summed over pieces, for the test below.
    static CANDIDATES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Parts whose crossing was read, summed over winding numbers (#512).
    static CROSSED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Pieces cut by [`build_charged`] and [`build_partial`], summed, for
    /// the cost tests (#344).
    pub(crate) static PIECES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// The first and last of `xs` along `edge`, which has all of them: `xs`
/// itself when it holds two or fewer.
fn extremes(edge: &Edge, xs: &[XPoint]) -> Vec<XPoint> {
    if xs.len() <= 2 {
        return xs.to_vec();
    }
    let mut ends = (&xs[0], &xs[0]);
    for x in &xs[1..] {
        if edge.order(x, ends.0) == Sign::Negative {
            ends.0 = x;
        }
        if edge.order(x, ends.1) == Sign::Positive {
            ends.1 = x;
        }
    }
    vec![ends.0.clone(), ends.1.clone()]
}

/// For each edge in `shared`, the stops of `edge` where the stretch it
/// shares begins and ends: `(edge, first stop, last stop)`, covering the
/// pieces `first..last`. The ends of a shared stretch are among the points
/// the two edges have in common, which are stops of both. A pair whose
/// points cannot be placed on the stops covers every piece.
fn spans_of(
    edge: &Edge,
    stops: &[(XPoint, Option<usize>, std::ops::Range<usize>)],
    shared: &[(usize, Vec<XPoint>)],
) -> Vec<(usize, usize, usize)> {
    let stop_of = |x: &XPoint| {
        let at = stops.partition_point(|s| edge.order(&s.0, x) == Sign::Negative);
        (at < stops.len() && same_point(&stops[at].0, x)).then_some(at)
    };
    shared
        .iter()
        .map(|(near, xs)| {
            let placed: Option<Vec<usize>> = xs.iter().map(stop_of).collect();
            match placed {
                Some(at) if !at.is_empty() => (
                    *near,
                    *at.iter().min().unwrap_or(&0),
                    *at.iter().max().unwrap_or(&0),
                ),
                _ => (*near, 0, stops.len() - 1),
            }
        })
        .collect()
}

/// Subdivide the plane by `rings`, each simple and counter-clockwise.
///
/// # Errors
///
/// [`OverlayError::RepeatedVertex`] for a piece whose ends are one point
/// (#309), which only unvalidated rings give.
pub(crate) fn build(rings: &[ArcRing]) -> Result<Raw, OverlayError> {
    build_charged(rings, &mut Charge::unlimited()).map_err(budget::unbudgeted)
}

/// [`build`], charging what it holds against `charge` before allocating
/// it (#338, `crate::budget`).
///
/// # Errors
///
/// As [`build`], and [`OverlayRefusal::BudgetExceeded`] when a charge
/// passes the budget.
pub(crate) fn build_charged(rings: &[ArcRing], charge: &mut Charge) -> Result<Raw, OverlayRefusal> {
    charge.add(
        rings.iter().map(|ring| ring.vertices.len()).sum(),
        budget::PER_EDGE,
    )?;
    let edges = rings.iter().map(indexed_edges).collect();
    subdivide(rings, edges, &[], true, charge)
}

/// [`build`] over the edges of each ring with `keep[ring][edge]` set, for a
/// soup that has already dropped the edges that cannot matter (#344).
///
/// Each ring's kept edges are a group that never splits itself, as a whole
/// ring does not. Every point of `splits` that lies strictly inside a kept
/// edge becomes a stop of that edge, so the pieces end at every vertex the
/// caller names. No winding numbers are counted: every
/// [`RawEdge::inside`] is empty, and the caller reads a piece's sides from
/// its `sources` and its own tests at [`Raw::sample`]. Sources name the
/// edge's index in its ring, so they read like the ring build's. Pieces,
/// owners and order follow the ring build's rules: the first carrier by
/// ring keeps a shared piece, and edges come ring by ring in ring order.
///
/// The rings are simple, and the kept edges straight.
///
/// # Errors
///
/// As [`build`].
pub(crate) fn build_partial(
    rings: &[ArcRing],
    keep: &[Vec<bool>],
    splits: &[Point2],
) -> Result<Raw, OverlayError> {
    let edges = rings
        .iter()
        .zip(keep)
        .map(|(ring, keep)| {
            let mut flags = keep.iter();
            let mut edges = indexed_edges(ring);
            edges.retain(|_| *flags.next().expect("a flag per edge"));
            edges
        })
        .collect();
    // Repeated points cut an edge once.
    let mut splits = splits.to_vec();
    splits.sort_by_key(|p| (p.x.to_bits(), p.y.to_bits()));
    splits.dedup_by_key(|p| (p.x.to_bits(), p.y.to_bits()));
    subdivide(rings, edges, &splits, false, &mut Charge::unlimited()).map_err(budget::unbudgeted)
}

/// A ring's edges with their index in the ring.
fn indexed_edges(ring: &ArcRing) -> Vec<(usize, Edge)> {
    edges_of(ring).into_iter().enumerate().collect()
}

/// The subdivision of the plane by the given edges of `rings`:
/// `edges[ring]` holds `(index in the ring, edge)`. With `wind` the pieces
/// also record the rings containing them; `splits` are extra stops (see
/// [`build_partial`]).
fn subdivide(
    rings: &[ArcRing],
    edges: Vec<Vec<(usize, Edge)>>,
    splits: &[Point2],
    wind: bool,
    charge: &mut Charge,
) -> Result<Raw, OverlayRefusal> {
    // Broad phase over every edge and every monotone part of every ring
    // (#173): a subdivision of thousands of rings asks, for each edge,
    // which edges of other rings it may meet, and for each piece, which
    // boundaries may carry it or pass right of it. Scanning every ring for
    // each answer made the cost quadratic in the ring count.
    let flat: Vec<(usize, usize)> = edges
        .iter()
        .enumerate()
        .flat_map(|(ring, own)| (0..own.len()).map(move |edge| (ring, edge)))
        .collect();
    let edge_tree = BoxTree::new(
        flat.iter()
            .map(|&(ring, edge)| edges[ring][edge].1.bounds)
            .collect(),
    );
    // Each ring's monotone parts, for winding numbers. Only rings whose
    // box holds a sample can contain it; a ring with many parts also gets
    // boxes of its runs, so they are not all scanned.
    let windings: Vec<Winder> = if wind {
        edges
            .iter()
            .map(|own| Winder::new(own.iter().map(|e| &e.1)))
            .collect()
    } else {
        Vec::new()
    };
    let ring_tree = BoxTree::new(windings.iter().map(|w| w.bounds).collect());

    // Split every edge at every point another ring's boundary meets it.
    // Rings are simple, so a ring never splits itself. The points two
    // edges share are the same seen from either, so each pair is asked
    // once.
    //
    // Every meeting is recorded first, `(point, simple, ring)` per edge,
    // and merged by position along the edge afterwards (#315): looking
    // each one up among the stops already found made a long edge cut
    // `m` times cost `m^2` point comparisons. A stable sort keeps the
    // first copy of each point met, as the lookup did.
    //
    // `simple` is the edge (flat index) whose boundary crosses this one
    // there when that crossing is simple (#218): two segments, one point
    // in common, interior to both, and no other boundary through it.
    // Only then does passing the stop along the edge change exactly one
    // ring's winding number, by one, so that ring alone is entered or
    // left. `ring` is the other ring met there; the edge's own ends carry
    // neither.
    let mut cuts: Vec<Vec<Meeting>> = flat
        .iter()
        .map(|&(ring, edge)| {
            let edge = &edges[ring][edge].1;
            let mut stops = Vec::with_capacity(4);
            stops.extend([(edge.p0.clone(), None, None), (edge.p1.clone(), None, None)]);
            stops
        })
        .collect();
    // Segments another ring's boundary runs along for a stretch: their
    // pieces may have other carriers.
    let mut overlapped = vec![false; flat.len()];
    // For each edge, the edges of other rings it has two or more points in
    // common with (#315): the only ones besides itself that can carry a
    // piece of it (see the carrier search below).
    let mut shared: Vec<Vec<(usize, Vec<XPoint>)>> = vec![Vec::new(); flat.len()];
    // Segments given more than once, in rings of their own (#315): a soup
    // overlaid with itself, or a face and its twin below it, repeats
    // whole rings. Each segment is named by the first edge with its two
    // ends, bit for bit and in order, and the crossings of a pair of
    // named segments are computed once and shared by every repetition of
    // the pair: the same points, built from the same doubles, so copies
    // met along an edge are one point to `same_point` at once rather
    // than by exact arithmetic. Unrepeated pairs are not stored.
    let mut first_of: WordMap<[u64; 4], usize> = WordMap::default();
    let named: Vec<usize> = flat
        .iter()
        .enumerate()
        .map(|(index, &(ring, edge))| {
            let (at, edge) = &edges[ring][edge];
            if edge.is_arc() {
                return index;
            }
            let vertices = &rings[ring].vertices;
            let (a, b) = (
                vertices[*at].point,
                vertices[(at + 1) % vertices.len()].point,
            );
            let key = [a.x, a.y, b.x, b.y].map(f64::to_bits);
            *first_of.entry(key).or_insert(index)
        })
        .collect();
    let mut repeated = vec![false; flat.len()];
    for (index, &name) in named.iter().enumerate() {
        if name != index {
            repeated[index] = true;
            repeated[name] = true;
        }
    }
    drop(first_of);
    // Each straight edge's first twin (#338): the first edge, by flat
    // index and so by ring, with the same two ends in either order. Twins
    // carry each other's every piece, so the first twin's ring keeps those
    // pieces and every later twin skips its own. A pair of later twins
    // therefore records nothing a kept piece reads, and is not asked.
    let mut first_twin: WordMap<[u64; 4], usize> = WordMap::default();
    let twin: Vec<usize> = flat
        .iter()
        .enumerate()
        .map(|(index, &(ring, edge))| {
            let (at, edge) = &edges[ring][edge];
            if edge.is_arc() {
                return index;
            }
            let vertices = &rings[ring].vertices;
            let bits = |p: axiolid_core::Point2| [(p.x + 0.0).to_bits(), (p.y + 0.0).to_bits()];
            let (a, b) = (
                bits(vertices[*at].point),
                bits(vertices[(at + 1) % vertices.len()].point),
            );
            let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
            *first_twin
                .entry([lo[0], lo[1], hi[0], hi[1]])
                .or_insert(index)
        })
        .collect();
    drop(first_twin);
    let mut met_before: WordMap<(usize, usize), Vec<XPoint>> = WordMap::default();
    // Query buffers, reused for every edge and piece.
    let (mut hits, mut stack) = (Vec::new(), Vec::new());
    let mut ring_hits = Vec::new();
    for (index, &(ring, own)) in flat.iter().enumerate() {
        let edge = &edges[ring][own].1;
        edge_tree.query_into(|b| b.overlaps(&edge.bounds), &mut hits, &mut stack);
        for &near in &hits {
            let (other, their) = flat[near];
            if near <= index || other == ring {
                continue;
            }
            if twin[index] == twin[near] && twin[index] != index {
                // Two later twins: neither keeps a piece.
                continue;
            }
            let theirs = &edges[other][their].1;
            let xs = if repeated[index] || repeated[near] {
                match met_before.entry((named[index], named[near])) {
                    std::collections::hash_map::Entry::Occupied(held) => held.get().clone(),
                    std::collections::hash_map::Entry::Vacant(slot) => {
                        let xs = crossings(edge, theirs);
                        charge.add(xs.len() + 1, budget::PER_SHARED_CROSSING)?;
                        slot.insert(xs).clone()
                    }
                }
            } else {
                crossings(edge, theirs)
            };
            let straight = !edge.is_arc() && !theirs.is_arc();
            let recorded = xs.iter().filter(|x| !edge.plainly_ends_at(x)).count()
                + xs.iter().filter(|x| !theirs.plainly_ends_at(x)).count();
            charge.add(recorded, budget::PER_MEETING)?;
            if xs.len() > 1 {
                charge.add(2, budget::PER_MEMBER)?;
                // Two segments with two points in common share the
                // stretch between them.
                if straight {
                    overlapped[index] = true;
                    overlapped[near] = true;
                }
                // Only the ends of the shared stretch place it on a side's
                // stops, so no more than two points are kept.
                shared[index].push((near, extremes(edge, &xs)));
                shared[near].push((index, extremes(theirs, &xs)));
            }
            // A point at an end of either segment is met again: the end
            // is a stop already, or a vertex the next edge of its ring
            // meets too, so the merge below clears its tag.
            //
            // At an edge's own end nothing is recorded for that edge
            // (#338): the end is its first or last stop, kept as the copy
            // pushed first, with no tag, and the rings met at a stop are
            // read only between two pieces. Where many rings share a
            // vertex, recording every pair of their edges there for both
            // cost the square of their number.
            let simple = straight && xs.len() == 1;
            for x in &xs {
                if !edge.plainly_ends_at(x) {
                    cuts[index].push((x.clone(), simple.then_some(near), Some(other)));
                }
                if !theirs.plainly_ends_at(x) {
                    cuts[near].push((x.clone(), simple.then_some(index), Some(ring)));
                }
            }
        }
    }

    // The points the caller names are stops of the edges they lie inside
    // (#344). An end of the edge is a stop already.
    if !splits.is_empty() {
        let at = BoxTree::new(
            splits
                .iter()
                .map(|p| Bounds::around(std::slice::from_ref(p), 0.0))
                .collect(),
        );
        for (index, &(ring, own)) in flat.iter().enumerate() {
            let edge = &edges[ring][own].1;
            debug_assert!(!edge.is_arc(), "split points are placed on straight edges");
            at.query_into(|b| b.overlaps(&edge.bounds), &mut hits, &mut stack);
            for &near in &hits {
                let x = XPoint::from_f64(splits[near]);
                if !edge.plainly_ends_at(&x) && edge.contains(&x) {
                    cuts[index].push((x, None, None));
                }
            }
        }
    }

    // At most one piece between consecutive stops.
    let count: usize = cuts.iter().map(|stops| stops.len() - 1).sum();
    charge.add(count, budget::PER_PIECE)?;
    #[cfg(test)]
    PIECES.with(|c| c.set(c.get() + count));
    let mut pieces = Vec::with_capacity(count);
    let mut out = Vec::with_capacity(count);
    // Buffers reused for every edge: the rings met at each stop, the rings
    // met at one stop, and the edges that may carry a piece.
    let mut rings_met: Vec<usize> = Vec::new();
    let mut met: Vec<usize> = Vec::new();
    #[cfg(debug_assertions)]
    let mut candidates: Vec<usize> = Vec::new();
    let cut_edges = flat
        .iter()
        .copied()
        .zip(edges.iter().flatten().map(|e| &e.1).zip(cuts));
    for (index, ((ring, own), (edge, mut meetings))) in cut_edges.enumerate() {
        // Stable: of the copies of one point, the first met stays first.
        meetings.sort_by(|a, b| match edge.order(&a.0, &b.0) {
            Sign::Negative => std::cmp::Ordering::Less,
            Sign::Positive => std::cmp::Ordering::Greater,
            _ => std::cmp::Ordering::Equal,
        });
        // One stop per distinct point: the first copy met, its tag kept
        // only when nothing else met the edge there, and the range of
        // `rings_met` holding the rings met there.
        let mut stops: Vec<(XPoint, Option<usize>, std::ops::Range<usize>)> =
            Vec::with_capacity(meetings.len());
        rings_met.clear();
        for (x, tag, other) in meetings {
            match stops.last_mut() {
                Some(held) if same_point(&held.0, &x) => {
                    // Met again, from another edge or at an end: not
                    // simple.
                    held.1 = None;
                    rings_met.extend(other);
                    held.2.end = rings_met.len();
                }
                _ => {
                    let start = rings_met.len();
                    rings_met.extend(other);
                    stops.push((x, tag, start..rings_met.len()));
                }
            }
        }
        let split = stops.len() > 2;
        let arc = match &edge.carrier {
            Carrier::Segment => None,
            Carrier::Arc { circle, turn, .. } => Some((circle.clone(), *turn)),
        };
        let whole = match &edge.carrier {
            Carrier::Arc { bulge, .. } if !split => Some(bulge.to_f64()),
            _ => None,
        };
        // A segment no other boundary runs along (#218). Another ring's
        // boundary through a point inside one of its pieces would cross
        // it there, which would be a stop, so its own ring is the only
        // carrier of every piece; and between two pieces the rings
        // containing them differ only by the ring crossing at a simple
        // stop, entered or left by the direction of the crossing.
        let lone = !edge.is_arc() && !overlapped[index];
        // The edges that may carry a piece of this one (#315): itself,
        // and the edges of other rings it has two or more points in
        // common with, ascending. Another edge through a point inside a
        // piece either crosses this one there, which would be a stop, or
        // runs along it for a stretch, whose two distinct ends are both
        // among the points `crossings` reports (no edge is a whole
        // circle). Every other edge fails the carrier test below, so
        // searching these finds what searching every edge whose box
        // holds the sample finds, in the same order.
        #[cfg(debug_assertions)]
        {
            candidates.clear();
            candidates.push(index);
            candidates.extend(shared[index].iter().map(|(near, _)| *near));
            candidates.sort_unstable();
        }
        // The stretch of each shared edge, as the stops it spans, so a
        // piece is tested against the edges covering it only, not against
        // every edge shared with some other piece of a long one: the
        // sweep below keeps them in `active` (#448).
        let spans = spans_of(edge, &stops, &shared[index]);
        let mut by_start: Vec<usize> = (0..spans.len()).collect();
        by_start.sort_unstable_by_key(|&k| spans[k].1);
        let mut by_end: Vec<usize> = (0..spans.len()).collect();
        by_end.sort_unstable_by_key(|&k| spans[k].2);
        let (mut next_start, mut next_end) = (0, 0);
        let mut active: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
        let mut piece_candidates: Vec<usize> = Vec::new();
        // The rings containing the previous piece, and its carriers.
        let mut before: Option<(Vec<usize>, Vec<usize>)> = None;
        for (at, w) in stops.windows(2).enumerate() {
            while next_start < by_start.len() && spans[by_start[next_start]].1 <= at {
                active.insert(spans[by_start[next_start]].0);
                next_start += 1;
            }
            while next_end < by_end.len() && spans[by_end[next_end]].2 <= at {
                active.remove(&spans[by_end[next_end]].0);
                next_end += 1;
            }
            piece_candidates.clear();
            piece_candidates.push(index);
            piece_candidates.extend(active.iter().copied());
            piece_candidates.sort_unstable();
            #[cfg(test)]
            CANDIDATES.with(|c| c.set(c.get() + piece_candidates.len()));
            let piece = Piece {
                sample: sample(edge, &w[0].0, &w[1].0)?,
                from: w[0].0.clone(),
                to: w[1].0.clone(),
                tangent: tangent_of(edge),
                arc: arc.clone(),
                whole_bulge: whole,
                tag: pieces.len(),
                flipped: false,
            };
            let (sx, sy) = piece.sample.enclosures();
            // The boundaries carrying the piece: `(ring, edge index,
            // twin)`, at most one edge per ring, since the sample lies
            // strictly inside the piece and every ring is simple.
            // An edge with the same two ends as this one (a triangle
            // soup's shared and repeated edges) carries every piece of
            // it, the same way when its ends come in the same order.
            let mut carriers: Vec<(usize, usize, Option<bool>)> = Vec::with_capacity(2);
            let mut kept_earlier = false;
            if lone && !cfg!(debug_assertions) {
                carriers.push((ring, own, Some(true)));
            } else {
                // Debug builds search every edge whose box holds the
                // sample, and check the lone shortcut and the candidates
                // against that search.
                let search: &[usize] = if cfg!(debug_assertions) {
                    edge_tree.query_into(|b| b.may_hold(sx, sy), &mut hits, &mut stack);
                    &hits
                } else {
                    &piece_candidates
                };
                for &index in search {
                    let (other, their) = flat[index];
                    if carriers.iter().any(|c| c.0 == other) {
                        continue;
                    }
                    let theirs = &edges[other][their].1;
                    let twin = edge.same_segment(theirs);
                    if twin.is_some() || theirs.contains(&piece.sample) {
                        #[cfg(debug_assertions)]
                        debug_assert!(
                            candidates.binary_search(&index).is_ok(),
                            "a carrier has two points in common with the edge"
                        );
                        debug_assert!(
                            piece_candidates.binary_search(&index).is_ok(),
                            "a carrier's shared stretch covers the piece"
                        );
                        // Splitting is mutual, so a boundary shared by two
                        // rings yields identical pieces; the first ring
                        // keeps it. Candidates come ring by ring.
                        if other < ring {
                            kept_earlier = true;
                            break;
                        }
                        carriers.push((other, their, twin));
                    }
                }
                debug_assert!(
                    !lone || (!kept_earlier && carriers == [(ring, own, Some(true))]),
                    "a lone segment is carried by its own ring only"
                );
            }
            if kept_earlier {
                // The next piece counts afresh.
                before = None;
                continue;
            }
            let mut sources = Vec::with_capacity(carriers.len());
            carriers.sort_unstable();
            for &(other, index, twin) in &carriers {
                // A counter-clockwise ring has its inside on the left
                // of its own direction of travel.
                let same = twin.unwrap_or_else(|| {
                    sign(Pred::Tangents {
                        at: &piece.sample,
                        u: &piece.tangent,
                        v: &tangent_of(&edges[other][index].1),
                        cross: false,
                    }) == Sign::Positive
                });
                sources.push((other, edges[other][index].0, same));
            }
            let carried_by = |other: usize| carriers.iter().any(|c| c.0 == other);
            // The rings containing this piece, from the previous piece's,
            // across the stop between them.
            let carried = before.as_ref().map(|(previous, previous_carriers)| {
                match w[0].1 {
                    // A simple stop of a lone segment: the crossing ring's
                    // winding number changes by one, between zero and one
                    // for a simple ring, so it is left when it held the
                    // previous piece and entered otherwise.
                    Some(crossing) if lone => {
                        let other = flat[crossing].0;
                        let mut inside = Vec::with_capacity(previous.len() + 1);
                        inside.extend_from_slice(previous);
                        match inside.binary_search(&other) {
                            Ok(at) => {
                                inside.remove(at);
                            }
                            Err(at) => inside.insert(at, other),
                        }
                        inside
                    }
                    // Any other stop (#315): a ring whose boundary does
                    // not pass through the stop has the same winding
                    // number around both samples, since the path along
                    // the edge between them meets its boundary nowhere:
                    // a boundary meeting the edge inside a piece either
                    // crosses it there, which would be a stop, or carries
                    // that piece, and a ring carrying one of the two
                    // pieces and not the other leaves or joins the edge
                    // at the stop. So the rings not met there keep their
                    // membership, and the rings met there, carriers of
                    // neither piece included, are counted afresh.
                    _ => {
                        met.clear();
                        met.extend_from_slice(&rings_met[w[0].2.clone()]);
                        met.sort_unstable();
                        met.dedup();
                        debug_assert!(
                            previous_carriers
                                .iter()
                                .all(|c| carried_by(*c) || met.binary_search(c).is_ok()),
                            "a ring leaving the edge is met at the stop"
                        );
                        let mut inside: Vec<usize> = previous
                            .iter()
                            .copied()
                            .filter(|other| met.binary_search(other).is_err())
                            .collect();
                        for &other in &met {
                            if !carried_by(other) && windings[other].winding(&piece.sample) != 0 {
                                inside.push(other);
                            }
                        }
                        inside.sort_unstable();
                        inside
                    }
                }
            });
            let mut counted = || -> Vec<usize> {
                // Winding numbers of the other rings, from the parts that
                // may pass right of the sample.
                ring_tree.query_into(|b| b.may_hold(sx, sy), &mut ring_hits, &mut stack);
                // Ascending, as the query returns them.
                ring_hits
                    .iter()
                    .copied()
                    .filter(|&other| !carried_by(other))
                    .filter(|&other| windings[other].winding(&piece.sample) != 0)
                    .collect()
            };
            let inside = match carried {
                _ if !wind => Vec::new(),
                Some(inside) => {
                    debug_assert_eq!(inside, counted(), "rings carried across a stop");
                    inside
                }
                None => counted(),
            };
            charge.add(inside.len() + carriers.len(), budget::PER_MEMBER)?;
            if wind {
                before = Some((inside.clone(), carriers.iter().map(|c| c.0).collect()));
            }
            out.push(RawEdge {
                from: 0,
                to: 0,
                bulge: piece.bulge(),
                inside,
                sources,
            });
            pieces.push(piece);
        }
    }

    // One vertex per distinct exact point, so every face built from this
    // subdivision names a shared vertex by the same index.
    let mut vertices: Vec<XPoint> = Vec::new();
    // Interned points by the low end of their `x` box, in a tree: a point
    // equal to `x` has a box meeting `x`'s, so its low end lies within the
    // widest box seen of `x`'s.
    let mut by_lo: std::collections::BTreeMap<(u64, usize), (f64, usize)> =
        std::collections::BTreeMap::new();
    // Ordered keys for finite floats: flip the sign bit, or every bit of a
    // negative number.
    let key = |v: f64| {
        let bits = v.to_bits();
        if bits >> 63 == 1 {
            !bits
        } else {
            bits | (1 << 63)
        }
    };
    let mut reach = 0.0f64;
    let mut interned = |x: &XPoint| -> usize {
        let ((lo, hi), _) = x.enclosures();
        let floor = lo - reach;
        if floor.is_finite() && hi.is_finite() {
            for (_, &(_, index)) in by_lo.range((key(floor), 0)..=(key(hi), usize::MAX)) {
                if same_point(&vertices[index], x) {
                    return index;
                }
            }
        } else if let Some(index) = vertices.iter().position(|v| same_point(v, x)) {
            return index;
        }
        let index = vertices.len();
        vertices.push(x.clone());
        let width = hi - lo;
        reach = if width.is_nan() {
            f64::INFINITY
        } else {
            reach.max(width)
        };
        if lo.is_finite() {
            by_lo.insert((key(lo), index), (hi, index));
        }
        index
    };
    // Copies of one point share its identity (#218): a stop ends one piece
    // and starts the next, and a crossing splits two edges, so most points
    // are met again as the same copy and need no search.
    let mut by_id: WordMap<usize, usize> = WordMap::default();
    let mut intern = |x: &XPoint| -> usize {
        if let Some(&index) = by_id.get(&x.id()) {
            return index;
        }
        let index = interned(x);
        by_id.insert(x.id(), index);
        index
    };
    for (piece, edge) in pieces.iter().zip(out.iter_mut()) {
        edge.from = intern(&piece.from);
        edge.to = intern(&piece.to);
    }
    Ok(Raw {
        pieces,
        vertices,
        edges: out,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> ArcRing {
        ArcRing::from_points(&[
            Point2::new(x0, y0),
            Point2::new(x1, y0),
            Point2::new(x1, y1),
            Point2::new(x0, y1),
        ])
    }

    /// Rooms standing on a corridor's long edge: a piece of the corridor's
    /// edge is tested against the room above it, not against every room
    /// (#448). Searching every shared edge per piece tests about `k * k`.
    #[test]
    fn a_long_shared_edge_is_searched_by_the_edges_covering_each_piece() {
        let k = 300;
        let mut rings = vec![rect(0.0, 0.0, k as f64, 1.0)];
        rings.extend((0..k).map(|i| rect(i as f64, 1.0, i as f64 + 1.0, 5.0)));
        CANDIDATES.with(|c| c.set(0));
        let raw = build(&rings).expect("an arrangement");
        let tested = CANDIDATES.with(std::cell::Cell::get);
        assert!(!raw.edges.is_empty());
        assert!(tested < 20 * k, "{tested} candidate tests for {k} rooms");
    }

    /// A comb of `teeth` tips standing on the lower wall of a square (`up`)
    /// or hanging below it, the wall cut at every tip, so each of its pieces
    /// counts its windings afresh at a height every tooth reaches.
    fn comb(teeth: usize, up: bool) -> Vec<ArcRing> {
        let width = teeth as f64;
        let mut points = Vec::new();
        for k in 0..teeth {
            points.push(Point2::new(k as f64 + 0.25, 0.0));
            points.push(Point2::new(k as f64 + 0.75, 1.0));
        }
        points.extend([Point2::new(width, 2.0), Point2::new(0.0, 2.0)]);
        if !up {
            points.iter_mut().for_each(|p| p.y = -p.y);
            points.reverse();
        }
        let mut square = vec![Point2::new(-1.0, 0.0)];
        square.extend((0..teeth).map(|k| Point2::new(k as f64 + 0.25, 0.0)));
        square.extend([
            Point2::new(width + 1.0, 0.0),
            Point2::new(width + 1.0, 10.0),
            Point2::new(-1.0, 10.0),
        ]);
        vec![ArcRing::from_points(&square), ArcRing::from_points(&points)]
    }

    #[test]
    fn a_comb_whose_teeth_reach_the_sample_is_counted_by_its_runs() {
        let read = |teeth: usize, up: bool| {
            let rings = comb(teeth, up);
            CROSSED.with(|c| c.set(0));
            let raw = build(&rings).expect("an arrangement");
            assert!(raw.edges.len() > 2 * teeth);
            CROSSED.with(std::cell::Cell::get) as f64 / raw.edges.len() as f64
        };
        for up in [true, false] {
            let (few, many) = (read(50, up), read(400, up));
            assert!(
                many < 2.0 * few + 40.0,
                "up {up}: {few} parts a piece, then {many}"
            );
        }
    }

    /// The runs count what a scan of every part counts, on long rings of
    /// segments and arcs and samples at every height, vertex heights
    /// included.
    #[test]
    fn runs_count_as_a_scan_does() {
        let mut next = {
            let mut seed = 512_u64;
            move || {
                seed = seed
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                (seed >> 33) as f64 / (1_u64 << 31) as f64
            }
        };
        let mut held = [0; 2];
        for bulge in [0.0, 0.2] {
            for n in [40_usize, 41, 200, 333] {
                // A star-shaped ring with radii on a coarse grid, so many
                // vertices share a height.
                let vertices = (0..n)
                    .map(|k| {
                        let t = core::f64::consts::TAU * k as f64 / n as f64;
                        let radius = 4.0 + 4.0 * next();
                        let snap = |v: f64| {
                            if bulge == 0.0 {
                                (v * 8.0).round() / 8.0
                            } else {
                                v
                            }
                        };
                        let point = Point2::new(snap(radius * t.cos()), snap(radius * t.sin()));
                        crate::ArcVertex::bulged(point, if k % 3 == 0 { bulge } else { 0.0 })
                    })
                    .collect();
                let ring = ArcRing::new(vertices);
                let edges = edges_of(&ring);
                let winder = Winder::new(edges.iter());
                assert!(!winder.runs.is_empty());
                for k in 0..400 {
                    let mut p = Point2::new(20.0 * next() - 10.0, 20.0 * next() - 10.0);
                    if k % 2 == 0 {
                        p.y = ring.vertices[k % n].point.y;
                    }
                    let s = XPoint::from_f64(p);
                    if edges.iter().any(|e| e.contains(&s)) {
                        continue;
                    }
                    let runs = winder.winding(&s);
                    assert_eq!(runs, winder.scan(0, winder.parts.len(), &s), "{p:?}");
                    held[usize::from(runs != 0)] += 1;
                }
            }
        }
        assert!(held.iter().all(|&n| n > 300), "{held:?}");
    }

    /// A deterministic soup of grid-snapped rectangles, many sharing
    /// edges and corners.
    fn grid_soup(count: usize, mut seed: u64) -> Vec<ArcRing> {
        let mut next = move |n: u64| {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 33) % n
        };
        (0..count)
            .map(|_| {
                let (x, y) = (next(8) as f64, next(8) as f64);
                rect(x, y, x + 1.0 + next(4) as f64, y + 1.0 + next(4) as f64)
            })
            .collect()
    }

    /// A piece's ends, rounded, its bulge bits and what carries it.
    type Shape = (Point2, Point2, u64, Vec<(usize, usize, bool)>);

    fn shape(raw: &Raw) -> Vec<Shape> {
        raw.edges
            .iter()
            .map(|e| {
                (
                    raw.vertex_position(e.from),
                    raw.vertex_position(e.to),
                    e.bulge.to_bits(),
                    e.sources.clone(),
                )
            })
            .collect()
    }

    fn every_vertex(rings: &[ArcRing]) -> Vec<Point2> {
        rings
            .iter()
            .flat_map(|r| r.vertices.iter().map(|v| v.point))
            .collect()
    }

    #[test]
    fn a_partial_build_of_whole_rings_cuts_as_the_ring_build() {
        let mut soups = vec![
            vec![rect(0.0, 0.0, 4.0, 4.0), rect(2.0, 2.0, 6.0, 6.0)],
            // Shared edges and a corner on an edge.
            vec![
                rect(0.0, 0.0, 2.0, 2.0),
                rect(2.0, 0.0, 4.0, 2.0),
                rect(1.0, 2.0, 3.0, 3.0),
            ],
        ];
        // A corridor with rooms standing on it.
        let mut corridor = vec![rect(0.0, 0.0, 12.0, 1.0)];
        corridor.extend((0..12).map(|i| rect(f64::from(i), 1.0, f64::from(i) + 1.0, 5.0)));
        soups.push(corridor);
        soups.extend((0..12).map(|seed| grid_soup(10 + seed as usize, seed)));
        for (case, rings) in soups.iter().enumerate() {
            let whole = build(rings).expect("the ring build");
            let keep: Vec<Vec<bool>> = rings.iter().map(|r| vec![true; r.vertices.len()]).collect();
            let partial =
                build_partial(rings, &keep, &every_vertex(rings)).expect("a partial build");
            assert_eq!(shape(&partial), shape(&whole), "soup {case}");
            assert!(
                partial.edges.iter().all(|e| e.inside.is_empty()),
                "soup {case} counted windings"
            );
        }
    }

    #[test]
    fn splits_cut_an_edge_at_points_on_it_only() {
        let rings = [rect(0.0, 0.0, 4.0, 4.0)];
        let keep = [vec![true; 4]];
        let cuts = |splits: &[Point2]| {
            build_partial(&rings, &keep, splits)
                .expect("a build")
                .edges
                .len()
        };
        assert_eq!(cuts(&[]), 4);
        // On the edge, inside it.
        assert_eq!(cuts(&[Point2::new(1.0, 0.0)]), 5);
        // Near the edge, a hair off it, either side.
        assert_eq!(cuts(&[Point2::new(2.0, 1e-12)]), 4);
        assert_eq!(cuts(&[Point2::new(2.0, -1e-12)]), 4);
        // On the line, beyond the edge.
        assert_eq!(cuts(&[Point2::new(5.0, 0.0)]), 4);
        // At an end.
        assert_eq!(cuts(&[Point2::new(0.0, 0.0), Point2::new(4.0, 0.0)]), 4);
        // Twice, and on two edges.
        assert_eq!(
            cuts(&[
                Point2::new(1.0, 0.0),
                Point2::new(1.0, 0.0),
                Point2::new(4.0, 3.0)
            ]),
            6
        );
        // A dropped edge is not cut, and its neighbours stay whole.
        let keep = [vec![true, false, true, true]];
        let raw = build_partial(&rings, &keep, &[Point2::new(4.0, 2.0)]).expect("a build");
        assert_eq!(raw.edges.len(), 3);
        assert!(raw.edges.iter().all(|e| e.sources[0].1 != 1));
    }

    #[test]
    fn windings_list_the_rings_holding_a_point() {
        let mut checked = 0;
        for seed in 0..12u64 {
            let rings = grid_soup(12, 100 + seed);
            let raw = build(&rings).expect("the ring build");
            let mut windings = Windings::new(&rings);
            let mut held = Vec::new();
            for (index, edge) in raw.edges.iter().enumerate() {
                let carried = |ring: usize| edge.sources.iter().any(|s| s.0 == ring);
                windings.holding(raw.sample(index), carried, &mut held);
                assert_eq!(held, edge.inside, "seed {seed} piece {index}");
                checked += held.len();
            }
        }
        assert!(checked > 0, "no piece lay inside a ring");
    }
}
