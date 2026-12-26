//! Output polygons that lie apart, as a [`crate::Region`]'s must (#580).
//!
//! [`crate::settle`] repairs each ring by itself: it merges short edges and
//! puts a vertex on an edge it nearly touches. Two rings that share the vertex
//! or the edge may then differ by up to the tolerance, and overlap, so that
//! `union_soup` returned polygons `Region::new` refused. [`apart`] settles, asks
//! [`crate::nesting::check`] whether the polygons still lie apart, and only
//! where they do not, starts again from the boolean's own output with repairs
//! that hold for every ring at once:
//!
//! 1. Vertices close to an earlier one move onto it, in every ring.
//! 2. An edge that comes within the tolerance of a vertex is led through it, in
//!    every ring that has the edge. Only the edge and the vertices decide, not
//!    which ring asks, so two rings along one edge stay along one path.
//! 3. Rings are cut where they pass a vertex twice, and stretches run there and
//!    back go.
//! 4. An edge led through a vertex may cross another. The exact boolean of the
//!    whole, read by winding numbers, resolves that, and the rounds repeat
//!    until the polygons settle without a change and lie apart.
//!
//! A hole all of whose corners lie near the outline has no owner after settling
//! alone, and was dropped. Led through its corners, the outline is
//! several, and the gap lies between them.
//!
//! No round makes vertices but the crossings of the boolean, and a merged
//! vertex never comes back, so the rounds run out: walls of thousands of
//! slivers take one to three. A set that takes more than [`ROUNDS`] is refused as
//! [`OverlayError::Unsettled`], not returned as it is.
//!
//! `scripts/probe_weld_mutants.py` lists the faults the tests in
//! `tests/settled_regions.rs` must catch.

use std::collections::HashMap;

use axiolid_core::{Point2, Tolerance};

use crate::contact::on_segment;
use crate::exact_arc::boxes::BoxTree;
use crate::exact_arc::Bounds;
use crate::exact_overlay::{boolean, on_one_line};
use crate::settle::{cut, settle_validated, split_point, Validated};
use crate::{budget, canonical_polygons, first_touching_pair, nesting};
use crate::{FillRule, OverlayError, OverlayOperation, Polygon, Ring};

/// The most rounds [`apart`] takes.
const ROUNDS: usize = 32;

/// How near a vertex moves onto an earlier one, in tolerances. Touching asks
/// for the segment's box widened by the tolerance, whose corners lie up to
/// `sqrt(2)` tolerances from the segment's end: a vertex there is to be merged
/// with the end, as no way through it leads on.
const MERGED: f64 = 1.5;

/// `polygons`, a boolean's or an offset's output, settled and lying apart, with
/// the proof that every ring is valid.
pub(crate) fn apart(
    polygons: Vec<Polygon>,
    tolerance: Tolerance,
) -> Result<(Vec<Polygon>, Option<Validated>), OverlayError> {
    let mut rings = rings_of(&polygons);
    if let Some(settled) = settled_apart(polygons, tolerance) {
        return Ok(settled);
    }
    for _ in 0..ROUNDS {
        let whole: Vec<Polygon> = welded(rings, tolerance.linear())
            .into_iter()
            .map(|points| Polygon {
                outer: Ring { points },
                holes: Vec::new(),
            })
            .collect();
        // Every ring counts by its winding: outer rings one, holes one less.
        let united = boolean(
            &whole,
            &[],
            OverlayOperation::Union,
            FillRule::Positive,
            0.0,
            &mut budget::Charge::unlimited(),
        )
        .map_err(budget::unbudgeted)?;
        let united = canonical_polygons(united);
        rings = rings_of(&united);
        if let Some(settled) = settled_apart(united, tolerance) {
            return Ok(settled);
        }
    }
    Err(OverlayError::Unsettled)
}

/// The polygons settled ring by ring, if they lie apart and no hole is lost.
fn settled_apart(
    polygons: Vec<Polygon>,
    tolerance: Tolerance,
) -> Option<(Vec<Polygon>, Option<Validated>)> {
    let settled = settle_validated(polygons, tolerance);
    let apart = !settled.lost && nesting::check(&settled.polygons).is_ok();
    apart.then_some((settled.polygons, settled.validated))
}

fn rings_of(polygons: &[Polygon]) -> Vec<Vec<Point2>> {
    polygons
        .iter()
        .flat_map(|p| std::iter::once(&p.outer).chain(&p.holes))
        .map(|ring| ring.points.clone())
        .collect()
}

/// The rings after steps 1 to 3, each simple, so that their windings add up to
/// those of the rings led through the same vertices.
fn welded(mut rings: Vec<Vec<Point2>>, eps: f64) -> Vec<Vec<Point2>> {
    merge(&mut rings, MERGED * eps);
    lead_through(&mut rings, eps);
    let mut out = Vec::new();
    let mut work = rings;
    while let Some(mut ring) = work.pop() {
        there_and_back(&mut ring);
        if ring.len() < 3 {
            continue;
        }
        if let Some((i, j)) = split_point(&ring) {
            let (a, b) = cut(&ring, i, j);
            work.extend([a, b]);
        } else if first_touching_pair(&ring, 0.0).is_none() {
            out.push(ring);
        } else {
            // A ring crossing itself winds as the triangles from one corner do.
            out.extend(ring[1..].windows(2).map(|w| vec![ring[0], w[0], w[1]]));
        }
    }
    out.retain(|ring| !on_one_line(ring));
    out
}

/// Every vertex within `reach` of an earlier one moved onto it, in all rings.
fn merge(rings: &mut [Vec<Point2>], reach: f64) {
    if reach <= 0.0 {
        return;
    }
    let cell = |p: Point2| ((p.x / reach).floor(), (p.y / reach).floor());
    let key = |x: f64, y: f64| ((x + 0.0).to_bits(), (y + 0.0).to_bits());
    let mut kept: HashMap<(u64, u64), Vec<Point2>> = HashMap::new();
    for p in rings.iter_mut().flatten() {
        let (x, y) = cell(*p);
        let near = [-1.0, 0.0, 1.0]
            .iter()
            .flat_map(|dx| [-1.0, 0.0, 1.0].map(|dy| key(x + dx, y + dy)))
            .filter_map(|k| kept.get(&k))
            .flatten()
            .find(|&&q| (q - *p).length() <= reach)
            .copied();
        match near {
            Some(q) => *p = q,
            None => kept.entry(key(x, y)).or_default().push(*p),
        }
    }
}

/// Every edge led through the vertices, of any ring, that it touches within
/// `eps` between its ends.
fn lead_through(rings: &mut [Vec<Point2>], eps: f64) {
    let mut vertices: Vec<Point2> = rings.iter().flatten().copied().collect();
    vertices.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    vertices.dedup();
    let boxes = vertices
        .iter()
        .map(|&p| Bounds::around(&[p], eps))
        .collect();
    let tree = BoxTree::new(boxes);
    let (mut near, mut stack) = (Vec::new(), Vec::new());
    for ring in rings {
        let mut led = Vec::with_capacity(ring.len());
        for (i, &p) in ring.iter().enumerate() {
            let q = ring[(i + 1) % ring.len()];
            led.push(p);
            let own = Bounds::around(&[p, q], 0.0);
            tree.query_into(|b| b.overlaps(&own), &mut near, &mut stack);
            // From the lesser end, so that both directions agree on the order.
            let turned = (q.x, q.y) < (p.x, p.y);
            let (a, b) = if turned { (q, p) } else { (p, q) };
            let along = |v: Point2| (v - a).dot(b - a) / (b - a).length_squared();
            let mut through: Vec<(f64, Point2)> = near
                .iter()
                .map(|&k| vertices[k])
                .filter(|&v| v != a && v != b && on_segment(a, b, v, eps))
                .map(|v| (along(v), v))
                .filter(|&(t, _)| t > 0.0 && t < 1.0)
                .collect();
            through.sort_by(|a, b| a.0.total_cmp(&b.0));
            if turned {
                through.reverse();
            }
            led.extend(through.into_iter().map(|(_, v)| v));
        }
        *ring = led;
    }
}

/// Leaves out repeats of a vertex and stretches run there and straight back.
fn there_and_back(ring: &mut Vec<Point2>) {
    let mut out: Vec<Point2> = Vec::with_capacity(ring.len());
    for &p in ring.iter() {
        if out.last() == Some(&p) {
            continue;
        }
        if out.len() > 1 && out[out.len() - 2] == p {
            out.pop();
            continue;
        }
        out.push(p);
    }
    // The same across the ring's start.
    loop {
        let n = out.len();
        if n > 1 && out[0] == out[n - 1] {
            out.pop();
        } else if n > 2 && out[0] == out[n - 2] {
            out.truncate(n - 2);
        } else if n > 2 && out[1] == out[n - 1] {
            out.pop();
            out.remove(0);
        } else {
            break;
        }
    }
    *ring = out;
}
