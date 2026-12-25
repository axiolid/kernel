//! The arrangement of segments and arcs that lie anywhere (#157): every curve
//! cut where it meets another, and the faces between.
//!
//! The pieces come from the same exact cuts as a boolean's. Around a vertex they
//! are put in order by the exact signs of their tangents' cross products, and
//! where two leave it the same way by which bends further to the left: of two
//! arcs on one side the smaller circle, compared by the squares of the radii.
//! Pieces of one carrier between the same ends are one edge with several
//! sources, so no two different edges can tie.
//!
//! # Which loop bounds what
//!
//! Walking on from each half-edge by the next one clockwise gives one loop for
//! each side of a connected part that some face lies on. All but one bound a
//! face of their own from outside. The one is the part's own outline, seen from
//! the face the part lies in: the loop above the part's highest point. No area is
//! computed for it, so slivers and parts that enclose nothing need no care.
//! Which face a part lies in is asked of its highest point by winding numbers.

use axiolid_core::Point2;
use axiolid_exact::Arith;
use axiolid_guarantees::Sign;

use super::edge::{crossings, Carrier};
use super::point::{cmp_y, same_point, sign, Direction, Pred, Tangent, XPoint};
use super::{dy, ring_parts, sample, sgn, tangent_of, winding, Edge, Mono, Piece};
use crate::OverlayError;
use std::cmp::Ordering;
use std::sync::Arc;

/// A piece of the arrangement: its curve and what it came from.
#[derive(Debug, Clone)]
pub(crate) struct Cut {
    pub(crate) ends: [usize; 2],
    pub(crate) bulge: f64,
    /// Input curves along it, each with whether it runs the same way.
    pub(crate) sources: Vec<(usize, bool)>,
    /// The faces to the left and the right.
    pub(crate) sides: [usize; 2],
    piece: Piece,
    /// The piece in parts that only rise or only fall.
    parts: Vec<Mono>,
}

/// Loops as half-edges, `2 k` along cut `k` and `2 k + 1` against it.
type Loop = Vec<usize>;

/// The arrangement with its exact points.
#[derive(Debug, Clone)]
pub(crate) struct Plane {
    pub(crate) vertices: Vec<XPoint>,
    pub(crate) cuts: Vec<Cut>,
    /// Per face the loop round it, none for the unbounded face 0, and the loops
    /// round what lies in it.
    pub(crate) faces: Vec<(Option<Loop>, Vec<Loop>)>,
}

/// Where a point lies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Spot {
    Vertex(usize),
    Cut(usize),
    Face(usize),
}

fn ordering(s: Sign) -> Ordering {
    match s {
        Sign::Negative => Ordering::Less,
        Sign::Positive => Ordering::Greater,
        _ => Ordering::Equal,
    }
}

/// The points of a list by the first of each place, and the place of each.
fn places(points: &[XPoint]) -> (Vec<XPoint>, Vec<usize>) {
    let mut order: Vec<usize> = (0..points.len()).collect();
    let low = |k: usize| points[k].enclosures().0 .0;
    order.sort_by(|&a, &b| low(a).total_cmp(&low(b)));
    let mut first: Vec<usize> = (0..points.len()).collect();
    // Points whose boxes may still reach the next ones.
    let mut open: Vec<usize> = Vec::new();
    for &k in &order {
        open.retain(|&j| points[j].enclosures().0 .1 >= low(k));
        match open.iter().find(|&&j| same_point(&points[j], &points[k])) {
            Some(&j) => first[k] = j,
            None => open.push(k),
        }
    }
    let mut number = vec![usize::MAX; points.len()];
    let mut out = Vec::new();
    // Numbered as given, whatever the order of the boxes.
    let place = (0..points.len())
        .map(|k| {
            let j = first[k];
            if number[j] == usize::MAX {
                number[j] = out.len();
                out.push(points[j].clone());
            }
            number[j]
        })
        .collect();
    (out, place)
}

/// Which of two curves leaving a point the same way bends further to the left.
fn bends(a: &Piece, b: &Piece) -> Ordering {
    let side = |p: &Piece| match &p.arc {
        None => 0,
        Some((_, Sign::Negative)) => -1,
        Some(_) => 1,
    };
    let (sa, sb) = (side(a), side(b));
    if sa != sb || sa == 0 {
        return sa.cmp(&sb);
    }
    let (Some((ca, _)), Some((cb, _))) = (&a.arc, &b.arc) else {
        return Ordering::Equal;
    };
    // One over the squared radius is `4 alpha^2 / delta`.
    let tighter = ca
        .alpha
        .square()
        .mul(&cb.delta())
        .sub(&cb.alpha.square().mul(&ca.delta()));
    let order = ordering(sgn(&tighter));
    if sa > 0 {
        order
    } else {
        order.reverse()
    }
}

/// Curves leaving `at`, counter-clockwise from the way east on, that included.
fn turns(at: &XPoint, east: &Tangent, a: &Piece, b: &Piece) -> Ordering {
    let ask = |u: &Tangent, v: &Tangent, cross| sign(Pred::Tangents { at, u, v, cross });
    let half = |p: &Piece| match ask(east, &p.tangent, true) {
        Sign::Positive => 0,
        Sign::Negative => 1,
        _ if ask(east, &p.tangent, false) == Sign::Positive => 0,
        _ => 1,
    };
    half(a)
        .cmp(&half(b))
        .then_with(|| ordering(ask(&b.tangent, &a.tangent, true)))
        .then_with(|| bends(a, b))
}

/// Cut every curve where it meets another. One that ends where it starts is
/// refused, as it has no point inside ([`sample`]).
fn cut(edges: &[Edge], bulges: &[f64]) -> Result<Vec<Piece>, OverlayError> {
    let mut out = Vec::new();
    for (index, edge) in edges.iter().enumerate() {
        let mut stops = vec![edge.p0.clone(), edge.p1.clone()];
        let others = edges.iter().enumerate();
        for (_, other) in others.filter(|(k, e)| *k != index && e.bounds.overlaps(&edge.bounds)) {
            for x in crossings(edge, other) {
                if !stops.iter().any(|y| same_point(y, &x)) {
                    stops.push(x);
                }
            }
        }
        stops.sort_by(|a, b| ordering(edge.order(a, b)));
        let split = stops.len() > 2;
        let arc = match &edge.carrier {
            Carrier::Segment => None,
            Carrier::Arc { circle, turn, .. } => Some((circle.clone(), *turn)),
        };
        for w in stops.windows(2) {
            out.push(Piece {
                sample: sample(edge, &w[0], &w[1])?,
                from: w[0].clone(),
                to: w[1].clone(),
                tangent: tangent_of(edge),
                arc: arc.clone(),
                whole_bulge: (!split && arc.is_some()).then(|| bulges[index]),
                tag: index,
                flipped: false,
            });
        }
    }
    Ok(out)
}

/// Whether two pieces between the same ends are one, `same` when they run the
/// same way: on one circle the turn tells its two arcs apart.
fn is_one(a: &Piece, b: &Piece, same: bool) -> bool {
    match (&a.arc, &b.arc) {
        (None, None) => true,
        (Some((ca, ta)), Some((cb, tb))) => (ta == tb) == same && ca.same_as(cb),
        _ => false,
    }
}

/// The arrangement of curves given with their bulges.
pub(crate) fn arrange(edges: &[Edge], bulges: &[f64]) -> Result<Plane, OverlayError> {
    let pieces = cut(edges, bulges)?;
    let ends: Vec<XPoint> = pieces
        .iter()
        .flat_map(|p| [p.from.clone(), p.to.clone()])
        .collect();
    let (vertices, place) = places(&ends);
    // Pieces that lie on each other are one.
    let mut between: std::collections::BTreeMap<[usize; 2], Vec<usize>> = Default::default();
    let mut cuts: Vec<Cut> = Vec::new();
    for (k, piece) in pieces.into_iter().enumerate() {
        let ends = [place[2 * k], place[2 * k + 1]];
        let key = [ends[0].min(ends[1]), ends[0].max(ends[1])];
        let there = between.entry(key).or_default();
        let twin = there
            .iter()
            .find(|&&c| is_one(&cuts[c].piece, &piece, cuts[c].ends == ends));
        match twin {
            Some(&c) => {
                let same = cuts[c].ends == ends;
                cuts[c].sources.push((piece.tag, same));
            }
            None => {
                there.push(cuts.len());
                cuts.push(Cut {
                    ends,
                    bulge: piece.bulge(),
                    sources: vec![(piece.tag, true)],
                    sides: [0, 0],
                    parts: ring_parts(std::slice::from_ref(&piece)),
                    piece,
                });
            }
        }
    }
    let mut plane = Plane {
        vertices,
        cuts,
        faces: vec![(None, Vec::new())],
    };
    plane.trace();
    Ok(plane)
}

impl Plane {
    /// The piece a half-edge runs along, its way.
    fn half(&self, h: usize) -> Piece {
        let piece = self.cuts[h / 2].piece.clone();
        if h.is_multiple_of(2) {
            piece
        } else {
            piece.reversed()
        }
    }

    fn start(&self, h: usize) -> usize {
        self.cuts[h / 2].ends[h % 2]
    }

    /// Follow the loops, tell each part's outline from the loops that bound
    /// faces, and put each part in the face it lies in.
    fn trace(&mut self) {
        let count = 2 * self.cuts.len();
        let halves: Vec<Piece> = (0..count).map(|h| self.half(h)).collect();
        let east = Tangent::Fixed(Arc::new(Direction::new(dy(1.0), dy(0.0))));
        let mut around: Vec<Vec<usize>> = vec![Vec::new(); self.vertices.len()];
        for h in 0..count {
            around[self.start(h)].push(h);
        }
        for (v, out) in around.iter_mut().enumerate() {
            let at = &self.vertices[v];
            out.sort_by(|&a, &b| turns(at, &east, &halves[a], &halves[b]));
        }
        // On from a half-edge: back along it, and the next one clockwise.
        let mut next = vec![0; count];
        for out in &around {
            for (k, &h) in out.iter().enumerate() {
                next[h ^ 1] = out[(k + out.len() - 1) % out.len()];
            }
        }
        let mut loop_of = vec![usize::MAX; count];
        let mut loops: Vec<Loop> = Vec::new();
        for first in 0..count {
            if loop_of[first] != usize::MAX {
                continue;
            }
            let mut ring = Vec::new();
            let mut h = first;
            while loop_of[h] == usize::MAX {
                loop_of[h] = loops.len();
                ring.push(h);
                h = next[h];
            }
            loops.push(ring);
        }
        // Connected parts, by the least vertex of each.
        let mut part: Vec<usize> = (0..self.vertices.len()).collect();
        fn root(part: &mut [usize], mut v: usize) -> usize {
            while part[v] != v {
                part[v] = part[part[v]];
                v = part[v];
            }
            v
        }
        for cut in &self.cuts {
            let (a, b) = (root(&mut part, cut.ends[0]), root(&mut part, cut.ends[1]));
            part[a.max(b)] = a.min(b);
        }
        // Each part's highest point, and the half-edge under the sky there.
        let mut tops: std::collections::BTreeMap<usize, (XPoint, usize)> = Default::default();
        let mut offer = |of: usize, p: XPoint, h: usize| match tops.get_mut(&of) {
            Some(top) if cmp_y(&p, &top.0) != Sign::Positive => {}
            Some(top) => *top = (p, h),
            None => {
                tops.insert(of, (p, h));
            }
        };
        for (v, out) in around.iter().enumerate() {
            // Up lies past the last way in the east's half, or past all.
            let at = &self.vertices[v];
            let eastward = |h: usize| {
                let v = &halves[h].tangent;
                let ask = |cross| {
                    sign(Pred::Tangents {
                        at,
                        u: &east,
                        v,
                        cross,
                    })
                };
                ask(true) == Sign::Zero && ask(false) == Sign::Positive
            };
            let last = out.iter().rev().find(|&&h| eastward(h)).or(out.last());
            if let Some(&h) = last {
                offer(root(&mut part, v), at.clone(), h);
            }
        }
        for (k, cut) in self.cuts.iter().enumerate() {
            let Some((circle, turn)) = &cut.piece.arc else {
                continue;
            };
            let top = circle.extreme(Sign::Positive);
            let chord = super::orient(&cut.piece.from, &cut.piece.to, &top);
            if chord == turn.flip() {
                // Over the top the sky is to the left of the way east, which
                // is clockwise.
                let h = 2 * k + usize::from(*turn != Sign::Negative);
                offer(root(&mut part, cut.ends[0]), top, h);
            }
        }
        // Loops but the outlines get faces, numbered as they come.
        let outline: Vec<(usize, XPoint, usize)> = tops
            .into_iter()
            .map(|(of, (p, h))| (of, p, loop_of[h]))
            .collect();
        let mut face_of = vec![usize::MAX; loops.len()];
        let mut bounds: Vec<usize> = Vec::new();
        for (k, ring) in loops.iter().enumerate() {
            if outline.iter().any(|o| o.2 == k) {
                continue;
            }
            face_of[k] = self.faces.len();
            self.faces.push((Some(ring.clone()), Vec::new()));
            bounds.push(k);
        }
        // A part lies in the innermost of the faces round its highest point:
        // the one whose own part lies in most.
        let own: Vec<usize> = loops
            .iter()
            .map(|ring| root(&mut part, self.start(ring[0])))
            .collect();
        let owner: Vec<usize> = bounds.iter().map(|&k| own[k]).collect();
        let round: Vec<Vec<usize>> = outline
            .iter()
            .map(|(_, p, _)| {
                // Nothing of its own part goes round it.
                let turns = self.turns(p);
                (0..bounds.len())
                    .filter(|&f| wound(&turns, &loops[bounds[f]]))
                    .collect()
            })
            .collect();
        let depth = |part: usize| {
            let at = outline.iter().position(|o| o.0 == part);
            at.map_or(0, |k| round[k].len())
        };
        for ((_, _, k), round) in outline.iter().zip(&round) {
            let inner = round.iter().max_by_key(|&&f| depth(owner[f]));
            let face = inner.map_or(0, |&f| f + 1);
            face_of[*k] = face;
            self.faces[face].1.push(loops[*k].clone());
        }
        for (h, &l) in loop_of.iter().enumerate() {
            self.cuts[h / 2].sides[h % 2] = face_of[l];
        }
    }

    /// What each cut adds to the winding number round a point of a loop along
    /// it.
    fn turns(&self, p: &XPoint) -> Vec<i64> {
        self.cuts.iter().map(|c| winding(p, &c.parts)).collect()
    }

    /// Where a point lies, exactly.
    pub(crate) fn locate(&self, p: Point2) -> Spot {
        let p = XPoint::from_f64(p);
        if let Some(v) = self.vertices.iter().position(|v| same_point(v, &p)) {
            return Spot::Vertex(v);
        }
        if let Some(k) = self.cuts.iter().position(|c| holds(&c.piece, &p)) {
            return Spot::Cut(k);
        }
        let turns = self.turns(&p);
        let inside = |ring: &Loop| wound(&turns, ring);
        for (f, (outer, holes)) in self.faces.iter().enumerate().skip(1) {
            if outer.as_ref().is_some_and(inside) && !holes.iter().any(inside) {
                return Spot::Face(f);
            }
        }
        Spot::Face(0)
    }
}

/// Whether a loop goes round the point the turns are of.
fn wound(turns: &[i64], ring: &Loop) -> bool {
    let along = |h: &usize| turns[h / 2] * if h.is_multiple_of(2) { 1 } else { -1 };
    ring.iter().map(along).sum::<i64>() != 0
}

/// Whether a point, no end of it, lies on a piece.
fn holds(piece: &Piece, p: &XPoint) -> bool {
    let side = super::orient(&piece.from, &piece.to, p);
    match &piece.arc {
        Some((circle, turn)) => {
            side == turn.flip() && sign(Pred::OnCircle(p, circle)) == Sign::Zero
        }
        None => {
            let Tangent::Fixed(way) = &piece.tangent else {
                return false;
            };
            side == Sign::Zero
                && sign(Pred::Dot(&piece.from, p, way)) == Sign::Positive
                && sign(Pred::Dot(p, &piece.to, way)) == Sign::Positive
        }
    }
}
