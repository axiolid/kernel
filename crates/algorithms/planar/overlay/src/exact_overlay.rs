//! Exact straight-edge boolean (#173).
//!
//! The polygon path used to hand its rings to an integer backend that maps
//! the operands' bounding box onto an `i32` grid and back, so every output
//! coordinate, even an input vertex the operation does not move, came back
//! snapped to a step of about 1.5e-8 of the extent. It now runs on the
//! exact subdivision the arc path uses (`exact_arc::arrangement`; a
//! straight ring is an arc ring without arcs):
//!
//! 1. Cut the plane by every ring of both operands at once. Where
//!    boundaries cross, which pieces coincide and which rings contain the
//!    region on each side of a piece are exact signs.
//! 2. Count, on each side of every piece, each operand's winding number:
//!    the rings containing that side, each counted `+1` when given
//!    counter-clockwise and `-1` when clockwise. The fill rule reads the
//!    count, the operation combines the two operands.
//! 3. Keep the pieces with the result on exactly one side, facing it, and
//!    link them into regions. A vertex where the boundary goes straight on
//!    (it only marked where another ring touched) is dropped, exactly.
//! 4. Round once: an input vertex is a double already and comes back
//!    bit-identical, and a crossing is the double nearest to it.
//!
//! Before step 1, each operand's rings are reduced as a chain: a winding
//! number is a sum over directed edges, so an edge given once each way
//! between the same two exact points cancels without changing any winding
//! number off it. A mesh given as a soup of its triangles shrinks to its
//! outline this way. What is left is split into cycles through distinct
//! vertices; if every one is simple, decided exactly, they replace the
//! operand's rings. Else the rings joined by cancelled edges are reduced
//! group by group, each group's cycles kept when all are simple and its
//! rings as given otherwise (#338, see [`reduce`]): a soup of overlapping
//! convex parts fanned into triangles reduces to the parts' outlines.
//!
//! The tolerance enters once, before step 1: features closer than it are
//! taken as touching and snapped together (see [`snap_within`], #222).
//! Past that it enters no decision. It validates operands, and
//! the result is settled like every other output ([`crate::settle`]), which
//! merges edges that rounding left shorter than the tolerance.
//!
//! # Culling an intersection (#315)
//!
//! An intersection of a small operand with a large soup need not cut the
//! whole soup. Just before step 1, a ring whose box misses the box of the
//! other operand's rings (both closed, compared on the vertices' doubles,
//! which are exact) is left out ([`cull`]). The output is the same, bit
//! for bit:
//!
//! - **Membership.** Write `S` and `C` for the boxes of the subject's and
//!   the clip's rings. Every point outside `S` has subject winding number
//!   zero, which no fill rule fills, so the intersection lies in `S`, and
//!   likewise in `C`. A clip ring whose box misses `S` has winding number
//!   zero all over `S` (a ring encloses nothing outside its box), so
//!   leaving it out changes no clip winding number there; the same holds
//!   for a subject ring and `C`. Inside `S` and `C` every count is as
//!   before, and outside them the result is empty either way.
//! - **Pieces.** The result's boundary lies in `S` and `C`, and a left-out
//!   ring's boundary meets neither, so no stop on a piece of that boundary
//!   comes from a left-out ring, and no left-out ring carries one. The
//!   kept pieces are the same pieces between the same exact points, met
//!   in the same order (left-out rings only remove items from the
//!   subdivision's ordered loops), so linking, the dropped straight-on
//!   vertices, hole ownership and rounding come out the same.
//! - **Snap and merge.** The cull runs after [`snap_within`] and the chain
//!   reduction, on the rings they produced from every ring of both
//!   operands, so no snap or merge chain through a left-out ring is lost:
//!   each was already applied. It adds no distance of its own. Settling
//!   ([`crate::settle`]) reads only the output, which is unchanged.
//!
//! Only the intersection is culled. A union, difference or xor keeps the
//! parts of an operand away from the other, so no ring can be left out on
//! box grounds alone.

use axiolid_core::Point2;
use axiolid_guarantees::Sign;

use crate::arc::{ArcRing, ArcVertex};
use crate::budget::Charge;
use crate::exact_arc::{arrangement, orient_doubles, WordMap as HashMap};
use crate::{
    first_touching_pair, orientation, FillRule, OverlayError, OverlayOperation, OverlayRefusal,
    Polygon, Ring,
};

/// Which operand a ring belongs to, and how it counts.
struct Counted {
    clip: bool,
    /// `+1` for a counter-clockwise ring as given, `-1` for clockwise.
    weight: i64,
}

fn filled(fill: FillRule, winding: i64) -> bool {
    match fill {
        FillRule::EvenOdd => winding % 2 != 0,
        FillRule::NonZero => winding != 0,
        FillRule::Positive => winding > 0,
        FillRule::Negative => winding < 0,
    }
}

fn combined(operation: OverlayOperation, subject: bool, clip: bool) -> bool {
    match operation {
        OverlayOperation::Intersection => subject && clip,
        OverlayOperation::Union => subject || clip,
        OverlayOperation::Difference => subject && !clip,
        OverlayOperation::Xor => subject != clip,
    }
}

/// The boolean of two sets of polygons, each ring counted by its own
/// orientation. Rings must be simple (validated); they may overlap each
/// other, within an operand too.
///
/// Returns the result's rings as `(outer, holes)`, before canonical
/// orientation and settling. What the subdivision holds is charged
/// against `charge` before it is allocated (#338, `crate::budget`).
///
/// # Errors
///
/// [`OverlayError::RepeatedVertex`] for a ring with two equal consecutive
/// vertices (#309). Every public entry validates first, which refuses
/// them; a caller that skips validation gets this refusal instead of a
/// subdivision cut by an edge of no length.
/// [`OverlayRefusal::BudgetExceeded`] when a charge passes the budget.
pub(crate) fn boolean(
    subject: &[Polygon],
    clip: &[Polygon],
    operation: OverlayOperation,
    fill: FillRule,
    snap: f64,
    charge: &mut Charge,
) -> Result<Vec<(Ring, Vec<Ring>)>, OverlayRefusal> {
    let repeats = |ring: &Ring| {
        let n = ring.points.len();
        (0..n).any(|i| ring.points[i] == ring.points[(i + 1) % n])
    };
    if subject
        .iter()
        .chain(clip)
        .flat_map(|p| std::iter::once(&p.outer).chain(&p.holes))
        .any(repeats)
    {
        return Err(OverlayError::RepeatedVertex.into());
    }
    boolean_with(
        subject,
        clip,
        operation,
        fill,
        snap,
        Steps {
            reduce: true,
            cull: true,
        },
        charge,
    )
}

/// Which of the boolean's shortcuts run: none changes the output, which
/// the tests check by turning each off.
#[derive(Clone, Copy)]
struct Steps {
    /// Cancel edges given both ways within an operand ([`reduce`]).
    reduce: bool,
    /// Leave out an intersection's rings that cannot meet the other
    /// operand ([`cull`]).
    cull: bool,
}

/// [`boolean`], with the chain reduction on or off.
#[cfg(test)]
fn boolean_reduced(
    subject: &[Polygon],
    clip: &[Polygon],
    operation: OverlayOperation,
    fill: FillRule,
    snap: f64,
    reduced: bool,
) -> Result<Vec<(Ring, Vec<Ring>)>, OverlayError> {
    let steps = Steps {
        reduce: reduced,
        cull: true,
    };
    boolean_with(
        subject,
        clip,
        operation,
        fill,
        snap,
        steps,
        &mut Charge::unlimited(),
    )
    .map_err(crate::budget::unbudgeted)
}

/// [`boolean`], with the shortcuts in `steps`, charged against `charge`.
fn boolean_with(
    subject: &[Polygon],
    clip: &[Polygon],
    operation: OverlayOperation,
    fill: FillRule,
    snap: f64,
    steps: Steps,
    charge: &mut Charge,
) -> Result<Vec<(Ring, Vec<Ring>)>, OverlayRefusal> {
    let mut all: Vec<(bool, Vec<Point2>)> = Vec::new();
    for (is_clip, polygons) in [(false, subject), (true, clip)] {
        for ring in polygons
            .iter()
            .flat_map(|p| std::iter::once(&p.outer).chain(&p.holes))
        {
            all.push((is_clip, ring.points.clone()));
        }
    }
    snap_within(&mut all, snap);
    let mut rings: Vec<ArcRing> = Vec::new();
    let mut counted: Vec<Counted> = Vec::new();
    for is_clip in [false, true] {
        let given: Vec<Vec<Point2>> = all
            .iter()
            .filter(|(clip, _)| *clip == is_clip)
            .map(|(_, points)| points.clone())
            // A ring on one line -- the shadow of a vertical face, say --
            // encloses nothing and changes no winding number (#219).
            .filter(|points| points.len() >= 3 && !on_one_line(points))
            .collect();
        let rings_of = if steps.reduce { reduce(given) } else { given };
        for mut points in rings_of {
            // Exact, so a sliver far from the origin keeps its winding
            // (#274).
            let positive = orientation(&points) == Sign::Positive;
            if !positive {
                points.reverse();
            }
            rings.push(ArcRing {
                vertices: points.into_iter().map(ArcVertex::straight).collect(),
            });
            counted.push(Counted {
                clip: is_clip,
                weight: if positive { 1 } else { -1 },
            });
        }
    }
    if steps.cull && operation == OverlayOperation::Intersection {
        cull(&mut rings, &mut counted);
    }
    if rings.is_empty() {
        return Ok(Vec::new());
    }

    let raw = arrangement::build_charged(&rings, charge)?;
    // Whether the result holds the region on one side of a piece: the
    // rings containing that side are the ones containing the piece, and
    // each carrier whose inside faces that side.
    let result = |edge: &arrangement::RawEdge, left: bool| {
        let (mut subject, mut clip) = (0, 0);
        let rings = edge.inside.iter().copied().chain(
            edge.sources
                .iter()
                .filter(|source| source.2 == left)
                .map(|source| source.0),
        );
        for ring in rings {
            let count = &counted[ring];
            if count.clip {
                clip += count.weight;
            } else {
                subject += count.weight;
            }
        }
        combined(operation, filled(fill, subject), filled(fill, clip))
    };
    let keep: Vec<Option<bool>> = raw
        .edges
        .iter()
        .map(|edge| {
            let (left, right) = (result(edge, true), result(edge, false));
            // Kept pieces face the result: reversed when it lies right.
            (left != right).then_some(right)
        })
        .collect();

    // Only the vertices of kept pieces are rounded: rounding a crossing
    // exactly is not free, and most vertices of a soup are discarded.
    let positions: std::cell::RefCell<HashMap<usize, Point2>> = Default::default();
    let to_ring = |uses: &arrangement::RingUses| {
        let n = uses.len();
        let points = (0..n)
            .filter(|&i| !raw.straight_on(uses[(i + n - 1) % n], uses[i]))
            .map(|i| {
                let (piece, reversed) = uses[i];
                let edge = &raw.edges[piece];
                let vertex = if reversed { edge.to } else { edge.from };
                *positions
                    .borrow_mut()
                    .entry(vertex)
                    .or_insert_with(|| raw.vertex_position(vertex))
            })
            .collect();
        Ring { points }
    };
    Ok(raw
        .regions(&keep)?
        .iter()
        .map(|(outer, holes)| (to_ring(outer), holes.iter().map(to_ring).collect()))
        .collect())
}

/// Leave out of an intersection the rings that cannot meet the other
/// operand (#315): those whose box misses the box of the other operand's
/// rings, both closed. The module docs say why the output stays the same
/// bit for bit.
fn cull(rings: &mut Vec<ArcRing>, counted: &mut Vec<Counted>) {
    let boxes: Vec<[f64; 4]> = rings.iter().map(ring_box).collect();
    let hull = |clip: bool| {
        boxes
            .iter()
            .zip(counted.iter())
            .filter(|(_, count)| count.clip == clip)
            .map(|(b, _)| *b)
            .reduce(|a, b| {
                [
                    a[0].min(b[0]),
                    a[1].min(b[1]),
                    a[2].max(b[2]),
                    a[3].max(b[3]),
                ]
            })
    };
    let (subject, clip) = (hull(false), hull(true));
    let kept: Vec<bool> = boxes
        .iter()
        .zip(counted.iter())
        .map(|(b, count)| {
            let other = if count.clip { subject } else { clip };
            other.is_some_and(|other| boxes_meet(b, &other))
        })
        .collect();
    let mut flags = kept.iter();
    rings.retain(|_| *flags.next().expect("a flag per ring"));
    let mut flags = kept.iter();
    counted.retain(|_| *flags.next().expect("a flag per ring"));
}

/// A straight ring's box, `[x0, y0, x1, y1]`: its vertices' extremes.
fn ring_box(ring: &ArcRing) -> [f64; 4] {
    ring.vertices.iter().fold(
        [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ],
        |b, v| {
            let p = v.point;
            [b[0].min(p.x), b[1].min(p.y), b[2].max(p.x), b[3].max(p.y)]
        },
    )
}

/// Whether two closed boxes `[x0, y0, x1, y1]` share a point.
fn boxes_meet(a: &[f64; 4], b: &[f64; 4]) -> bool {
    a[0] <= b[2] && b[0] <= a[2] && a[1] <= b[3] && b[1] <= a[3]
}

/// Take features closer than `tolerance` as touching (#222): a vertex that
/// near an earlier one moves onto it, and a vertex that near another ring's
/// edge is inserted into it. Coordinates computed two ways -- a door's jamb
/// at `4.199999999999999` beside a wall face at `4.2` -- then meet exactly,
/// as the caller meant, where the exact boolean would keep a gap one ulp
/// wide. Inputs with nothing that near another feature come back
/// unchanged, bit for bit. A ring snapping would pinch onto itself, or make
/// cross itself, keeps its own vertices.
fn snap_within(rings: &mut [(bool, Vec<Point2>)], tolerance: f64) {
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return;
    }
    let cell = |p: Point2| -> Option<(i64, i64)> {
        let (x, y) = ((p.x / tolerance).floor(), (p.y / tolerance).floor());
        (x.abs() < 1e17 && y.abs() < 1e17).then_some((x as i64, y as i64))
    };
    let original: Vec<Vec<Point2>> = rings.iter().map(|(_, r)| r.clone()).collect();
    // Vertices onto earlier ones, through a grid of `tolerance` cells.
    let mut grid: HashMap<(i64, i64), Vec<Point2>> = HashMap::default();
    let mut moved = false;
    for (_, ring) in rings.iter_mut() {
        for v in ring.iter_mut() {
            let Some((cx, cy)) = cell(*v) else {
                return;
            };
            let mut found = None;
            'search: for dx in -1..=1 {
                for dy in -1..=1 {
                    if let Some(reps) = grid.get(&(cx + dx, cy + dy)) {
                        for r in reps {
                            if (*r - *v).length() <= tolerance {
                                found = Some(*r);
                                break 'search;
                            }
                        }
                    }
                }
            }
            match found {
                Some(r) => {
                    if identity(r) != identity(*v) {
                        moved = true;
                    }
                    *v = r;
                }
                None => grid.entry((cx, cy)).or_default().push(*v),
            }
        }
    }
    // Vertices onto the edges of other rings, found by x range.
    let mut reps: Vec<(Point2, usize)> = Vec::new();
    for (index, (_, ring)) in rings.iter().enumerate() {
        reps.extend(ring.iter().map(|p| (*p, index)));
    }
    reps.sort_by(|a, b| a.0.x.total_cmp(&b.0.x).then(a.0.y.total_cmp(&b.0.y)));
    reps.dedup_by(|a, b| identity(a.0) == identity(b.0) && a.1 == b.1);
    let cells = RepGrid::new(&reps);
    let mut near: Vec<usize> = Vec::new();
    for (index, entry) in rings.iter_mut().enumerate() {
        let ring = entry.1.clone();
        let n = ring.len();
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let (p, q) = (ring[i], ring[(i + 1) % n]);
            out.push(p);
            let d = q - p;
            let length2 = d.dot(d);
            if length2.is_nan() || length2 <= 0.0 {
                continue;
            }
            let (lo, hi) = (p.x.min(q.x) - tolerance, p.x.max(q.x) + tolerance);
            let first = reps.partition_point(|r| r.0.x < lo);
            let last = reps.partition_point(|r| r.0.x <= hi);
            // The vertices in the edge's box widened by the tolerance, in
            // `reps` order: from the grid when it holds fewer candidates
            // than the band of `x` (#218), else the band. Every vertex the
            // test below accepts lies in that box, so the edges come out
            // the same either way.
            let (ylo, yhi) = (p.y.min(q.y), p.y.max(q.y));
            let slack = tolerance + 1e-9 * (ylo.abs().max(yhi.abs()) + tolerance);
            let (xs, ys) = ((lo, hi), (ylo - slack, yhi + slack));
            if !cells.gather(&reps, xs, ys, last - first, &mut near) {
                near.clear();
                near.extend(first..last);
            }
            let mut inside: Vec<(f64, Point2)> = Vec::new();
            for &(r, owner) in near.iter().map(|&k| &reps[k]) {
                if owner == index || identity(r) == identity(p) || identity(r) == identity(q) {
                    continue;
                }
                let t = (r - p).dot(d) / length2;
                if !(t > 0.0 && t < 1.0) {
                    continue;
                }
                let foot = p + d * t;
                if (r - foot).length() <= tolerance
                    && !inside.iter().any(|(_, s)| identity(*s) == identity(r))
                {
                    inside.push((t, r));
                }
            }
            if !inside.is_empty() {
                moved = true;
                inside.sort_by(|a, b| a.0.total_cmp(&b.0));
                out.extend(inside.into_iter().map(|(_, r)| r));
            }
        }
        entry.1 = out;
    }
    if !moved {
        return;
    }
    for (index, (_, ring)) in rings.iter_mut().enumerate() {
        // Consecutive duplicates go; a spike back along an edge goes.
        ring.dedup_by(|a, b| identity(*a) == identity(*b));
        while ring.len() > 1 && identity(ring[0]) == identity(ring[ring.len() - 1]) {
            ring.pop();
        }
        let mut changed = true;
        while changed && ring.len() >= 3 {
            changed = false;
            let n = ring.len();
            for i in 0..n {
                if identity(ring[i]) == identity(ring[(i + 2) % n]) {
                    let drop = [(i + 1) % n, (i + 2) % n];
                    let (a, b) = (drop[0].max(drop[1]), drop[0].min(drop[1]));
                    ring.remove(a);
                    ring.remove(b);
                    changed = true;
                    break;
                }
            }
        }
        // A ring that is pinched, or crosses itself now, keeps its own
        // vertices: the subdivision reads each ring as a simple one (#580).
        let mut seen = std::collections::HashSet::new();
        let pinched = !ring.iter().all(|p| seen.insert(identity(*p)));
        if pinched || (*ring != original[index] && first_touching_pair(ring, 0.0).is_some()) {
            *ring = original[index].clone();
        }
    }
}

/// The snap's vertices by grid cell, so an edge finds the vertices near it
/// without scanning every vertex in its band of `x` (#218): in a mesh
/// given as a soup that band holds a whole column of the mesh.
struct RepGrid {
    /// Cell side; zero leaves every query to the band.
    cell: f64,
    /// Indices into the sorted vertices, ascending within each cell.
    cells: HashMap<(i64, i64), Vec<usize>>,
}

impl RepGrid {
    /// Cells holding about one vertex each on average.
    fn new(reps: &[(Point2, usize)]) -> Self {
        let mut grid = Self {
            cell: 0.0,
            cells: HashMap::default(),
        };
        let Some(bounds) = reps.iter().map(|r| (r.0, r.0)).reduce(|a, b| {
            (
                Point2::new(a.0.x.min(b.0.x), a.0.y.min(b.0.y)),
                Point2::new(a.1.x.max(b.1.x), a.1.y.max(b.1.y)),
            )
        }) else {
            return grid;
        };
        let (w, h) = (bounds.1.x - bounds.0.x, bounds.1.y - bounds.0.y);
        let n = reps.len() as f64;
        let cell = if w > 0.0 && h > 0.0 {
            (w * h / n).sqrt()
        } else {
            w.max(h) / n
        };
        if !(cell.is_finite() && cell > 0.0) {
            return grid;
        }
        grid.cell = cell;
        for (k, r) in reps.iter().enumerate() {
            let Some(key) = grid.key(r.0.x, r.0.y) else {
                grid.cell = 0.0;
                grid.cells.clear();
                return grid;
            };
            grid.cells.entry(key).or_default().push(k);
        }
        grid
    }

    fn index(&self, v: f64) -> Option<i64> {
        let i = (v / self.cell).floor();
        (i.abs() < 1e15).then_some(i as i64)
    }

    fn key(&self, x: f64, y: f64) -> Option<(i64, i64)> {
        Some((self.index(x)?, self.index(y)?))
    }

    /// The indices of the vertices in `[x.0, x.1] x [y.0, y.1]`, ascending,
    /// into `out`, when fewer cells cover the box than `band` vertices lie
    /// in its band of `x`; `false` leaves the scan to the caller.
    fn gather(
        &self,
        reps: &[(Point2, usize)],
        x: (f64, f64),
        y: (f64, f64),
        band: usize,
        out: &mut Vec<usize>,
    ) -> bool {
        if self.cell == 0.0 {
            return false;
        }
        let (Some((x0, y0)), Some((x1, y1))) = (self.key(x.0, y.0), self.key(x.1, y.1)) else {
            return false;
        };
        let count = (x1 - x0 + 1).saturating_mul(y1 - y0 + 1);
        if usize::try_from(count).map_or(true, |count| count >= band) {
            return false;
        }
        out.clear();
        for cx in x0..=x1 {
            for cy in y0..=y1 {
                let Some(held) = self.cells.get(&(cx, cy)) else {
                    continue;
                };
                out.extend(held.iter().copied().filter(|&k| {
                    let r = reps[k].0;
                    r.x >= x.0 && r.x <= x.1 && r.y >= y.0 && r.y <= y.1
                }));
            }
        }
        out.sort_unstable();
        true
    }
}

/// Whether every vertex of a ring lies on one line, exactly: then the
/// ring encloses no area, whatever its rounded area says, and a boolean
/// leaves it out. The exact subdivision assumes simple rings, and a ring
/// running back over itself along a line is not one (#219).
pub(crate) fn on_one_line(points: &[Point2]) -> bool {
    let Some(&a) = points.first() else {
        return true;
    };
    let Some(&b) = points.iter().find(|p| **p != a) else {
        return true;
    };
    points
        .iter()
        .all(|&p| orient_doubles(a, b, p) == Sign::Zero)
}

/// An exact point's identity: its coordinates' bits, `-0.0` read as `0.0`.
fn identity(p: Point2) -> (u64, u64) {
    ((p.x + 0.0).to_bits(), (p.y + 0.0).to_bits())
}

/// One operand's rings, as a chain with every edge given both ways
/// cancelled, split into cycles through distinct vertices -- or the rings
/// as given, when nothing cancels or a cycle is not simple.
///
/// When a cycle of the whole chain is not simple, the chain is reduced
/// again group by group (#338): rings joined by an edge one gives each way
/// form a group, and each group's chain is split into cycles of its own,
/// kept when every one is simple and replaced by the group's rings as
/// given otherwise. An edge cancels only within its group, so every
/// group's cycles hold its rings' net edges and the winding numbers off
/// the edges are the same as the rings'. One walk through the whole chain
/// can pass from one ring into another at a vertex they share, and the
/// cycle it closes then crosses itself where the two rings overlap; the
/// walk within a group cannot leave it. A soup of convex parts, each
/// fanned into triangles, so reduces to the parts' outlines even where
/// the parts overlap and share vertices.
fn reduce(rings: Vec<Vec<Point2>>) -> Vec<Vec<Point2>> {
    let Some(cycles) = cycles(&rings) else {
        return rings;
    };
    if cycles.iter().all(|cycle| simple(cycle)) {
        return cycles;
    }
    grouped(rings)
}

/// [`reduce`] group by group: the rings joined by edges given each way.
fn grouped(rings: Vec<Vec<Point2>>) -> Vec<Vec<Point2>> {
    type Key = ((u64, u64), (u64, u64));
    let undirected = |a: Point2, b: Point2| -> (Key, bool) {
        let (a, b) = (identity(a), identity(b));
        if a < b {
            ((a, b), true)
        } else {
            ((b, a), false)
        }
    };
    fn edges_of(ring: &[Point2]) -> impl Iterator<Item = (Point2, Point2)> + '_ {
        let n = ring.len();
        (0..n)
            .map(move |i| (ring[i], ring[(i + 1) % n]))
            .filter(|(a, b)| identity(*a) != identity(*b))
    }
    // Each edge's first ring, and the ways it is given.
    let mut seen: HashMap<Key, (usize, bool, bool)> = HashMap::default();
    for (index, ring) in rings.iter().enumerate() {
        for (a, b) in edges_of(ring) {
            let (key, forward) = undirected(a, b);
            let entry = seen.entry(key).or_insert((index, false, false));
            if forward {
                entry.1 = true;
            } else {
                entry.2 = true;
            }
        }
    }
    let mut parent: Vec<usize> = (0..rings.len()).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    for (index, ring) in rings.iter().enumerate() {
        for (a, b) in edges_of(ring) {
            let (first, forward, back) = seen[&undirected(a, b).0];
            if forward && back {
                let (x, y) = (root(&mut parent, index), root(&mut parent, first));
                // The lower index roots, so groups keep their first ring's
                // place.
                parent[x.max(y)] = x.min(y);
            }
        }
    }
    drop(seen);
    // Groups in the order of their first ring, members in given order.
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); rings.len()];
    for index in 0..rings.len() {
        let group = root(&mut parent, index);
        members[group].push(index);
    }
    let mut rings: Vec<Option<Vec<Point2>>> = rings.into_iter().map(Some).collect();
    let mut out = Vec::new();
    for group in members.into_iter().filter(|m| !m.is_empty()) {
        let given: Vec<Vec<Point2>> = group
            .iter()
            .map(|&i| rings[i].take().expect("each ring in one group"))
            .collect();
        match cycles(&given) {
            Some(cycles) if cycles.iter().all(|cycle| simple(cycle)) => out.extend(cycles),
            _ => out.extend(given),
        }
    }
    out
}

/// The chain of `rings` with every edge given both ways cancelled, split
/// into cycles through distinct vertices; `None` when nothing cancels.
fn cycles(rings: &[Vec<Point2>]) -> Option<Vec<Vec<Point2>>> {
    let mut ids: HashMap<(u64, u64), usize> = HashMap::default();
    let mut points: Vec<Point2> = Vec::new();
    // Net multiplicity of each edge, `+` from the lower vertex id.
    let mut net: HashMap<(usize, usize), i64> = HashMap::default();
    let mut total = 0usize;
    for ring in rings {
        let mut id = |p: Point2| {
            *ids.entry(identity(p)).or_insert_with(|| {
                points.push(p);
                points.len() - 1
            })
        };
        let n = ring.len();
        let vertices: Vec<usize> = ring.iter().map(|p| id(*p)).collect();
        for i in 0..n {
            let (a, b) = (vertices[i], vertices[(i + 1) % n]);
            if a == b {
                continue;
            }
            total += 1;
            let (edge, step) = if a < b { ((a, b), 1) } else { ((b, a), -1) };
            *net.entry(edge).or_default() += step;
        }
    }
    let left: i64 = net.values().map(|m| m.abs()).sum();
    if usize::try_from(left).is_ok_and(|left| left == total) {
        return None;
    }
    let mut edges: Vec<((usize, usize), i64)> = net.into_iter().filter(|(_, m)| *m != 0).collect();
    edges.sort_unstable();
    let mut out: Vec<Vec<usize>> = vec![Vec::new(); points.len()];
    for ((lo, hi), m) in edges {
        let (from, to) = if m > 0 { (lo, hi) } else { (hi, lo) };
        for _ in 0..m.unsigned_abs() {
            out[from].push(to);
        }
    }
    // Every vertex has as many edges in as out, so a walk only stops where
    // it started. A walk returning to a vertex it passed closes a cycle
    // there, which is cut off: each cycle meets each vertex once.
    let mut cycles: Vec<Vec<usize>> = Vec::new();
    let mut position = vec![usize::MAX; points.len()];
    for start in 0..points.len() {
        while !out[start].is_empty() {
            let mut path = vec![start];
            position[start] = 0;
            let mut at = start;
            loop {
                let next = out[at].pop()?;
                if position[next] == usize::MAX {
                    position[next] = path.len();
                    path.push(next);
                    at = next;
                    continue;
                }
                let from = position[next];
                let cycle: Vec<usize> = path.drain(from..).collect();
                for &v in &cycle {
                    position[v] = usize::MAX;
                }
                cycles.push(cycle);
                if path.is_empty() {
                    break;
                }
                position[next] = path.len();
                path.push(next);
                at = next;
            }
        }
    }
    Some(
        cycles
            .into_iter()
            .map(|cycle| cycle.into_iter().map(|v| points[v]).collect())
            .collect(),
    )
}

/// Whether the closed segments `a-b` and `c-d` share a point, exactly.
fn segments_meet(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    let within = |p: Point2, q: Point2, r: Point2| {
        r.x >= p.x.min(q.x) && r.x <= p.x.max(q.x) && r.y >= p.y.min(q.y) && r.y <= p.y.max(q.y)
    };
    let (o1, o2) = (orient_doubles(a, b, c), orient_doubles(a, b, d));
    let (o3, o4) = (orient_doubles(c, d, a), orient_doubles(c, d, b));
    let opposite = |p: Sign, q: Sign| {
        matches!(
            (p, q),
            (Sign::Positive, Sign::Negative) | (Sign::Negative, Sign::Positive)
        )
    };
    if opposite(o1, o2) && opposite(o3, o4) {
        return true;
    }
    (o1 == Sign::Zero && within(a, b, c))
        || (o2 == Sign::Zero && within(a, b, d))
        || (o3 == Sign::Zero && within(c, d, a))
        || (o4 == Sign::Zero && within(c, d, b))
}

/// Whether a ring through distinct vertices is simple, exactly: edges
/// apart from their neighbours, and each pair of neighbours sharing only
/// their common vertex.
fn simple(ring: &[Point2]) -> bool {
    let n = ring.len();
    if n < 3 {
        return false;
    }
    let edge = |i: usize| (ring[i], ring[(i + 1) % n]);
    let mut order: Vec<usize> = (0..n).collect();
    let low = |i: usize| edge(i).0.x.min(edge(i).1.x);
    order.sort_by(|&i, &j| low(i).total_cmp(&low(j)));
    let mut active: Vec<usize> = Vec::new();
    for &i in &order {
        let (a, b) = edge(i);
        active.retain(|&j| {
            let (c, d) = edge(j);
            c.x.max(d.x) >= low(i)
        });
        for &j in &active {
            let (c, d) = edge(j);
            if a.y.max(b.y) < c.y.min(d.y) || c.y.max(d.y) < a.y.min(b.y) {
                continue;
            }
            let (first, second) = (i.min(j), i.max(j));
            let neighbours = second == first + 1 || (first == 0 && second == n - 1);
            if neighbours {
                // The shared vertex, and the far ends: on one line and on
                // one side of it, the edges overlap.
                let (v, u, w) = if second == first + 1 {
                    (ring[second], ring[first], ring[(second + 1) % n])
                } else {
                    (ring[0], ring[1], ring[n - 1])
                };
                if orient_doubles(u, v, w) == Sign::Zero {
                    let ahead = |p: Point2| ((p.x - v.x).signum(), (p.y - v.y).signum());
                    let (du, dw) = (ahead(u), ahead(w));
                    if (du.0 == dw.0 && u.x != v.x) || (du.1 == dw.1 && u.y != v.y) {
                        return false;
                    }
                }
            } else if segments_meet(a, b, c, d) {
                return false;
            }
        }
        active.push(i);
    }
    true
}

#[cfg(test)]
mod tests {
    //! The exact boolean against the integer backend it replaced: the same
    //! regions, up to that backend's grid.
    use super::*;
    use axiolid_core::Point2;
    use i_overlay::core::{fill_rule::FillRule as Fill, overlay_rule::OverlayRule};
    use i_overlay::float::single::SingleFloatOverlay;

    /// A small deterministic generator, so failures reproduce.
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// A star-shaped ring around `(cx, cy)`: simple by construction.
    fn star(rng: &mut Lcg, cx: f64, cy: f64, n: usize, clockwise: bool) -> Ring {
        let mut points: Vec<Point2> = (0..n)
            .map(|i| {
                let angle = std::f64::consts::TAU * (i as f64 + 0.8 * rng.next()) / n as f64;
                let radius = 0.4 + rng.next();
                Point2::new(cx + radius * angle.cos(), cy + radius * angle.sin())
            })
            .collect();
        if clockwise {
            points.reverse();
        }
        Ring { points }
    }

    /// Even-odd membership over all rings of a result.
    fn inside(polygons: &[(Ring, Vec<Ring>)], p: Point2) -> bool {
        let crosses = |ring: &Ring| {
            let n = ring.points.len();
            (0..n)
                .filter(|&i| {
                    let (a, b) = (ring.points[i], ring.points[(i + 1) % n]);
                    (a.y > p.y) != (b.y > p.y)
                        && p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x
                })
                .count()
                % 2
                == 1
        };
        polygons
            .iter()
            .flat_map(|(outer, holes)| std::iter::once(outer).chain(holes))
            .filter(|ring| crosses(ring))
            .count()
            % 2
            == 1
    }

    fn backend(polygons: &[Polygon]) -> Vec<Vec<Vec<[f64; 2]>>> {
        polygons
            .iter()
            .map(|p| {
                std::iter::once(&p.outer)
                    .chain(&p.holes)
                    .map(|r| r.points.iter().map(|q| [q.x, q.y]).collect())
                    .collect()
            })
            .collect()
    }

    fn distance_to_boundary(polygons: &[Polygon], p: Point2) -> f64 {
        let mut best = f64::INFINITY;
        for ring in polygons
            .iter()
            .flat_map(|q| std::iter::once(&q.outer).chain(&q.holes))
        {
            let n = ring.points.len();
            for i in 0..n {
                let (a, b) = (ring.points[i], ring.points[(i + 1) % n]);
                let t = ((p - a).dot(b - a) / (b - a).length_squared()).clamp(0.0, 1.0);
                best = best.min((a + (b - a) * t - p).length());
            }
        }
        best
    }

    /// A jittered grid of `n x n` cells from `(x0, y0)`, two triangles
    /// each, clockwise when asked: a mesh as a soup of its triangles.
    fn mesh(rng: &mut Lcg, n: usize, x0: f64, y0: f64, clockwise: bool) -> Vec<Polygon> {
        let at: Vec<Vec<Point2>> = (0..=n)
            .map(|i| {
                (0..=n)
                    .map(|j| {
                        let jitter = if i % n == 0 || j % n == 0 { 0.0 } else { 0.04 };
                        Point2::new(
                            x0 + i as f64 * 0.25 + jitter * (rng.next() - 0.5),
                            y0 + j as f64 * 0.25 + jitter * (rng.next() - 0.5),
                        )
                    })
                    .collect()
            })
            .collect();
        let mut out = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let (a, b, c, d) = (at[i][j], at[i + 1][j], at[i + 1][j + 1], at[i][j + 1]);
                for mut points in [vec![a, b, c], vec![a, c, d]] {
                    if clockwise {
                        points.reverse();
                    }
                    out.push(Polygon {
                        outer: Ring { points },
                        holes: Vec::new(),
                    });
                }
            }
        }
        out
    }

    /// Cancelling a soup's shared edges changes no result: every operation
    /// and fill rule, on meshes (overlapping, touching at a corner, with a
    /// cell missing, clockwise), triangles, and polygons with holes, gives
    /// the same polygons, bit for bit, with the reduction as without.
    #[test]
    fn the_reduction_changes_nothing() {
        let mut rng = Lcg(198);
        let operations = [
            OverlayOperation::Intersection,
            OverlayOperation::Union,
            OverlayOperation::Difference,
            OverlayOperation::Xor,
        ];
        let fills = [
            FillRule::EvenOdd,
            FillRule::NonZero,
            FillRule::Positive,
            FillRule::Negative,
        ];
        let mut reduced_somewhere = false;
        for case in 0..64 {
            let mut subject = mesh(&mut rng, 3 + case % 4, 0.0, 0.0, case % 5 == 4);
            if case % 3 == 0 {
                // A cell missing: the outline has a hole.
                subject.remove(2 * (1 + case % 3) + 1);
                subject.remove(2 * (1 + case % 3));
            }
            if case % 4 == 1 {
                // A second mesh touching the first at a corner only.
                subject.extend(mesh(&mut rng, 2, -0.5, -0.5, false));
            }
            let mut clip = if case % 2 == 0 {
                let x0 = 0.3 + 0.1 * rng.next();
                mesh(&mut rng, 3, x0, 0.2, case % 7 == 6)
            } else {
                (0..4)
                    .map(|_| {
                        let (cx, cy, cw) = (rng.next(), rng.next(), rng.next() < 0.3);
                        Polygon {
                            outer: star(&mut rng, cx, cy, 3, cw),
                            holes: Vec::new(),
                        }
                    })
                    .collect()
            };
            if case % 6 == 5 {
                clip.push(Polygon {
                    outer: Ring {
                        points: vec![
                            Point2::new(-1.0, -1.0),
                            Point2::new(2.0, -1.0),
                            Point2::new(2.0, 2.0),
                            Point2::new(-1.0, 2.0),
                        ],
                    },
                    holes: vec![Ring {
                        points: vec![
                            Point2::new(0.25, 0.25),
                            Point2::new(0.25, 0.5),
                            Point2::new(0.5, 0.5),
                            Point2::new(0.5, 0.25),
                        ],
                    }],
                });
            }
            let given = |polygons: &[Polygon]| -> Vec<Vec<Point2>> {
                polygons
                    .iter()
                    .flat_map(|p| std::iter::once(&p.outer).chain(&p.holes))
                    .map(|r| r.points.clone())
                    .collect()
            };
            reduced_somewhere |= reduce(given(&subject)).len() < given(&subject).len();
            let operation = operations[case % 4];
            let fill = fills[(case / 4) % 4];
            let with = boolean_reduced(&subject, &clip, operation, fill, 0.0, true).unwrap();
            let without = boolean_reduced(&subject, &clip, operation, fill, 0.0, false).unwrap();
            let canonical = |rings: Vec<(Ring, Vec<Ring>)>| {
                crate::canonical_polygons(rings)
                    .into_iter()
                    .map(|p| {
                        std::iter::once(p.outer)
                            .chain(p.holes)
                            .map(|r| {
                                r.points
                                    .iter()
                                    .map(|q| (q.x.to_bits(), q.y.to_bits()))
                                    .collect::<Vec<_>>()
                            })
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>()
            };
            assert_eq!(
                canonical(with),
                canonical(without),
                "case {case}: {operation:?} {fill:?}"
            );
        }
        assert!(reduced_somewhere);
    }

    /// A mesh reduces to its outline: one ring, and one more per hole.
    #[test]
    fn a_mesh_reduces_to_its_outline() {
        let mut rng = Lcg(1);
        let mut soup = mesh(&mut rng, 6, 0.0, 0.0, false);
        let rings = |polygons: &[Polygon]| -> Vec<Vec<Point2>> {
            polygons.iter().map(|p| p.outer.points.clone()).collect()
        };
        let outline = reduce(rings(&soup));
        assert_eq!(outline.len(), 1);
        assert_eq!(outline[0].len(), 24);
        // A cell missing inside: its two triangles out, a hole in.
        let k = 2 * (6 * 2 + 2);
        soup.drain(k..k + 2);
        assert_eq!(reduce(rings(&soup)).len(), 2);
        // Crossing triangles cancel nothing: kept as given.
        let crossing = vec![
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(2.0, 0.0),
                Point2::new(1.0, 2.0),
            ],
            vec![
                Point2::new(0.0, 1.0),
                Point2::new(2.0, 1.0),
                Point2::new(1.0, -1.0),
            ],
        ];
        assert_eq!(reduce(crossing.clone()), crossing);
    }

    /// A ring whose vertex touches another of its edges is not simple,
    /// however it is started or run; one that only comes near is.
    #[test]
    fn a_ring_touching_itself_is_not_simple() {
        let p = Point2::new;
        let touching = [
            p(0.0, 0.0),
            p(4.0, 0.0),
            p(4.0, 2.0),
            p(2.0, 0.0),
            p(0.0, 2.0),
        ];
        let near = [
            p(0.0, 0.0),
            p(4.0, 0.0),
            p(4.0, 2.0),
            p(2.0, 0.5),
            p(0.0, 2.0),
        ];
        for shift in 0..5 {
            for reversed in [false, true] {
                let turn = |ring: &[Point2]| {
                    let mut out: Vec<Point2> = (0..5).map(|i| ring[(i + shift) % 5]).collect();
                    if reversed {
                        out.reverse();
                    }
                    out
                };
                assert!(!simple(&turn(&touching)), "{shift} {reversed}");
                assert!(simple(&turn(&near)), "{shift} {reversed}");
            }
        }
        // Neighbours folding back along one line: only the neighbour
        // check sees it, every edge of a triangle being a neighbour.
        assert!(!simple(&[p(0.0, 0.0), p(2.0, 0.0), p(1.0, 0.0)]));
        assert!(!simple(&[p(0.0, 0.0), p(0.0, 2.0), p(0.0, 1.0)]));
    }

    /// Two simple rings sharing an edge each way, the second reaching back
    /// over the first: the cycle left crosses itself, so the reduction
    /// keeps the rings as given -- and the result is the same either way.
    #[test]
    fn a_crossing_cycle_keeps_the_rings() {
        let p = Point2::new;
        let square = vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
        let hook = vec![
            p(1.0, 1.0),
            p(1.0, 0.0),
            p(2.0, 0.0),
            p(2.0, 2.0),
            p(0.5, 2.0),
            p(0.5, 0.5),
            p(0.7, 0.5),
            p(0.7, 1.5),
        ];
        let polygon = |points: &Vec<Point2>| Polygon {
            outer: Ring {
                points: points.clone(),
            },
            holes: Vec::new(),
        };
        let given = vec![square.clone(), hook.clone()];
        assert_eq!(reduce(given.clone()), given);
        let soup = [polygon(&square), polygon(&hook)];
        let with = boolean_reduced(
            &soup,
            &[],
            OverlayOperation::Union,
            FillRule::NonZero,
            0.0,
            true,
        );
        let without = boolean_reduced(
            &soup,
            &[],
            OverlayOperation::Union,
            FillRule::NonZero,
            0.0,
            false,
        );
        assert_eq!(format!("{with:?}"), format!("{without:?}"));
    }

    /// `run`'s answer, or a panic when it takes longer than ten seconds:
    /// the regression tests of #309 must end, not hang the suite.
    fn within<T: Send + 'static>(run: impl FnOnce() -> T + Send + 'static) -> T {
        let (send, receive) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let _ = send.send(run());
        });
        receive
            .recv_timeout(std::time::Duration::from_secs(10))
            .expect("finishes within ten seconds")
    }

    /// An unvalidated ring with a repeated vertex is refused by name, in
    /// either operand, as an outer ring or a hole, inside the ring or
    /// across its closing edge, by every operation (#309). Before, the
    /// subdivision cut a piece of no length and its sample's bisection
    /// never ended.
    #[test]
    fn a_repeated_vertex_is_refused_by_name() {
        let p = Point2::new;
        let square = box_ring(0.0, 0.0, 1.0, 1.0);
        let middle = Ring {
            points: vec![
                p(0.5, 0.5),
                p(2.0, 0.5),
                p(2.0, 0.5),
                p(2.0, 2.0),
                p(0.5, 2.0),
            ],
        };
        let closing = Ring {
            points: vec![p(0.5, 0.5), p(2.0, 0.5), p(2.0, 2.0), p(0.5, 0.5)],
        };
        let polygon = |outer: &Ring| Polygon {
            outer: outer.clone(),
            holes: Vec::new(),
        };
        let mut hole = middle.clone();
        hole.points.reverse();
        let holed = Polygon {
            outer: box_ring(-5.0, -5.0, 5.0, 5.0),
            holes: vec![hole],
        };
        let cases = [
            (vec![polygon(&middle)], vec![polygon(&square)]),
            (vec![polygon(&square)], vec![polygon(&middle)]),
            (vec![polygon(&closing)], vec![polygon(&square)]),
            (vec![holed], vec![polygon(&square)]),
        ];
        for (subject, clip) in cases {
            for operation in [
                OverlayOperation::Intersection,
                OverlayOperation::Union,
                OverlayOperation::Difference,
                OverlayOperation::Xor,
            ] {
                let (s, c) = (subject.clone(), clip.clone());
                let result = within(move || {
                    let mut charge = Charge::unlimited();
                    boolean(&s, &c, operation, FillRule::NonZero, 1e-9, &mut charge)
                        .map_err(crate::budget::unbudgeted)
                });
                assert_eq!(result, Err(OverlayError::RepeatedVertex), "{operation:?}");
            }
        }
    }

    /// A piece whose ends are one point is refused by name where its
    /// sample is taken (#309): the two-operand arc boolean, which splits
    /// edges itself, reaches it with an unvalidated repeated vertex.
    #[test]
    fn a_piece_of_no_length_is_refused_by_name() {
        let p = Point2::new;
        let ring = |points: &[Point2]| ArcRing {
            vertices: points.iter().copied().map(ArcVertex::straight).collect(),
        };
        let subject = ring(&[
            p(0.5, 0.5),
            p(2.0, 0.5),
            p(2.0, 0.5),
            p(2.0, 2.0),
            p(0.5, 2.0),
        ]);
        let clip = ring(&[p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)]);
        let result = within(move || {
            crate::exact_arc::boolean(&subject, &clip, OverlayOperation::Union).map(|_| ())
        });
        assert_eq!(result, Err(OverlayError::RepeatedVertex));
    }

    /// A counter-clockwise box ring.
    fn box_ring(x0: f64, y0: f64, x1: f64, y1: f64) -> Ring {
        let p = Point2::new;
        Ring {
            points: vec![p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)],
        }
    }

    /// Which of `subject` then `clip` the cull keeps.
    fn culled(subject: &[Ring], clip: &[Ring]) -> Vec<bool> {
        let mut rings = Vec::new();
        let mut counted = Vec::new();
        for (is_clip, operand) in [(false, subject), (true, clip)] {
            for ring in operand {
                rings.push(ArcRing {
                    vertices: ring
                        .points
                        .iter()
                        .copied()
                        .map(ArcVertex::straight)
                        .collect(),
                });
                counted.push(Counted {
                    clip: is_clip,
                    weight: 1,
                });
            }
        }
        let all: Vec<ArcRing> = rings.clone();
        cull(&mut rings, &mut counted);
        let mut kept = rings.iter().peekable();
        all.iter()
            .map(|ring| {
                let same = kept
                    .peek()
                    .is_some_and(|k| format!("{k:?}") == format!("{ring:?}"));
                if same {
                    kept.next();
                }
                same
            })
            .collect()
    }

    /// The cull keeps a ring whose closed box meets the other operand's,
    /// one only touching it at a corner and one enclosing it with no edge
    /// near included; it leaves out rings apart from it on any side, by
    /// as little as an ulp, on either operand, and every ring when the
    /// other operand has none.
    #[test]
    fn the_cull_keeps_what_may_meet_the_other_operand() {
        let square = box_ring(0.0, 0.0, 1.0, 1.0);
        let clip = [
            // Enclosing the square, every edge far from it.
            box_ring(-10.0, -10.0, 10.0, 10.0),
            // Touching at the corner (1, 1).
            box_ring(1.0, 1.0, 2.0, 2.0),
            // Right, by an ulp.
            box_ring(1.0f64.next_up(), 0.2, 2.0, 0.8),
            // Left, below, above.
            box_ring(-3.0, 0.2, -2.0, 0.8),
            box_ring(0.2, -3.0, 0.8, -2.0),
            box_ring(0.2, 1.0f64.next_up(), 0.8, 3.0),
        ];
        assert_eq!(
            culled(std::slice::from_ref(&square), &clip),
            [true, true, true, false, false, false, false]
        );
        // A subject ring apart from the clip's box goes too, measured
        // against the clip's box, not its own operand's.
        let far = box_ring(30.0, 0.0, 31.0, 1.0);
        assert_eq!(
            culled(&[square.clone(), far], &clip[..1]),
            [true, false, true]
        );
        assert_eq!(culled(&[square], &[]), [false]);
    }

    /// Culling changes no output: every operation and fill rule on small
    /// subjects against clips spread far around them, with a ring around
    /// the subject whose edges are all far away and a polygon whose hole
    /// holds the subject, gives the same polygons, bit for bit, culled or
    /// not -- and the cull leaves rings out.
    #[test]
    fn the_cull_changes_nothing() {
        let mut rng = Lcg(315);
        let operations = [
            OverlayOperation::Intersection,
            OverlayOperation::Union,
            OverlayOperation::Difference,
            OverlayOperation::Xor,
        ];
        let fills = [
            FillRule::EvenOdd,
            FillRule::NonZero,
            FillRule::Positive,
            FillRule::Negative,
        ];
        let polygon = |outer: Ring| Polygon {
            outer,
            holes: Vec::new(),
        };
        let mut dropped = 0;
        for case in 0..48 {
            let subject: Vec<Polygon> = (0..1 + case % 3)
                .map(|_| {
                    let (cx, cy, cw) = (rng.next(), rng.next(), rng.next() < 0.3);
                    polygon(star(&mut rng, cx, cy, 3 + case % 5, cw))
                })
                .collect();
            let mut clip: Vec<Polygon> = (0..12)
                .map(|_| {
                    let (cx, cy) = (8.0 * rng.next() - 4.0, 8.0 * rng.next() - 4.0);
                    let n = 3 + (rng.next() * 6.0) as usize;
                    polygon(star(&mut rng, cx, cy, n, false))
                })
                .collect();
            if case % 2 == 0 {
                clip.push(polygon(box_ring(-20.0, -20.0, 20.0, 20.0)));
            } else {
                clip.push(Polygon {
                    outer: box_ring(-30.0, -30.0, 30.0, 30.0),
                    holes: vec![{
                        let mut hole = box_ring(-2.0, -2.0, 3.0, 3.0);
                        hole.points.reverse();
                        hole
                    }],
                });
            }
            let rings = |polygons: &[Polygon]| -> Vec<Ring> {
                polygons
                    .iter()
                    .flat_map(|p| std::iter::once(&p.outer).chain(&p.holes))
                    .cloned()
                    .collect()
            };
            dropped += culled(&rings(&subject), &rings(&clip))
                .iter()
                .filter(|kept| !**kept)
                .count();
            let operation = operations[case % 4];
            let fill = fills[(case / 4) % 4];
            for (a, b) in [(&subject, &clip), (&clip, &subject)] {
                let run = |cull| {
                    let steps = Steps { reduce: true, cull };
                    let rings =
                        boolean_with(a, b, operation, fill, 1e-9, steps, &mut Charge::unlimited())
                            .unwrap();
                    crate::canonical_polygons(rings)
                        .into_iter()
                        .map(|p| {
                            std::iter::once(p.outer)
                                .chain(p.holes)
                                .map(|r| {
                                    r.points
                                        .iter()
                                        .map(|q| (q.x.to_bits(), q.y.to_bits()))
                                        .collect::<Vec<_>>()
                                })
                                .collect::<Vec<_>>()
                        })
                        .collect::<Vec<_>>()
                };
                assert_eq!(run(true), run(false), "case {case}: {operation:?} {fill:?}");
            }
        }
        assert!(dropped > 100, "{dropped}");
    }

    #[test]
    fn agrees_with_the_integer_backend() {
        let mut rng = Lcg(173);
        let operations = [
            (OverlayOperation::Intersection, OverlayRule::Intersect),
            (OverlayOperation::Union, OverlayRule::Union),
            (OverlayOperation::Difference, OverlayRule::Difference),
            (OverlayOperation::Xor, OverlayRule::Xor),
        ];
        let fills = [
            (FillRule::EvenOdd, Fill::EvenOdd),
            (FillRule::NonZero, Fill::NonZero),
            (FillRule::Positive, Fill::Positive),
            (FillRule::Negative, Fill::Negative),
        ];
        let mut compared = 0;
        for case in 0..256 {
            let mut operand = |count: usize| -> Vec<Polygon> {
                (0..count)
                    .map(|_| {
                        let (cx, cy) = (2.0 * rng.next(), 2.0 * rng.next());
                        // Every eighth case has long rings, which the
                        // subdivision indexes rather than scans.
                        let n = if case % 8 == 7 {
                            40 + (rng.next() * 40.0) as usize
                        } else {
                            3 + (rng.next() * 9.0) as usize
                        };
                        let clockwise = rng.next() < 0.3;
                        Polygon {
                            outer: star(&mut rng, cx, cy, n, clockwise),
                            holes: Vec::new(),
                        }
                    })
                    .collect()
            };
            let subject = operand(1 + case % 3);
            let clip = operand(1 + case % 2);
            let (operation, rule) = operations[case % 4];
            let (fill, backend_fill) = fills[(case / 4) % 4];
            let exact = boolean(
                &subject,
                &clip,
                operation,
                fill,
                0.0,
                &mut Charge::unlimited(),
            )
            .expect("simple rings link");
            let grid: Vec<(Ring, Vec<Ring>)> = backend(&subject)
                .overlay(&backend(&clip), rule, backend_fill)
                .into_iter()
                .map(|shape| {
                    let mut rings = shape.into_iter().map(|r| Ring {
                        points: r.into_iter().map(|p| Point2::new(p[0], p[1])).collect(),
                    });
                    let outer = rings.next().expect("a shape has an outer ring");
                    (outer, rings.collect())
                })
                .collect();
            let all: Vec<Polygon> = subject.iter().chain(&clip).cloned().collect();
            for _ in 0..200 {
                let p = Point2::new(4.0 * rng.next() - 1.0, 4.0 * rng.next() - 1.0);
                // Away from every input boundary, the grid cannot matter.
                if distance_to_boundary(&all, p) < 1e-6 {
                    continue;
                }
                compared += 1;
                assert_eq!(
                    inside(&exact, p),
                    inside(&grid, p),
                    "case {case}: {operation:?} {fill:?} at {p:?}"
                );
            }
        }
        assert!(compared > 40_000, "{compared}");
    }

    /// #338's clip soup at `n` facets: per strip triangle, the hull of its
    /// corners grown by the circumscribed 16-gon, fanned from the hull's
    /// first vertex. Each hull's triangles, counter-clockwise.
    fn grown_hulls(n: usize) -> Vec<Vec<Vec<Point2>>> {
        let y = |i: usize| {
            let t = std::f64::consts::TAU * (i % n) as f64 / n as f64 + 0.1;
            0.01 + 0.12 * t.cos()
        };
        let step = std::f64::consts::PI / 8.0;
        let r = 0.051 / (step / 2.0).cos();
        let disc: Vec<(f64, f64)> = (0..16)
            .map(|k| {
                let a = step / 2.0 + step * k as f64;
                (r * a.cos(), r * a.sin())
            })
            .collect();
        let cross = |o: (f64, f64), a: (f64, f64), b: (f64, f64)| {
            (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
        };
        let mut out = Vec::new();
        for i in 0..n {
            let (a, b) = (y(i), y(i + 1));
            for t in [
                [(0.0, a), (0.0, b), (6.0, b)],
                [(0.0, a), (6.0, b), (6.0, a)],
            ] {
                let mut pts: Vec<(f64, f64)> = t
                    .iter()
                    .flat_map(|p| disc.iter().map(move |d| (p.0 + d.0, p.1 + d.1)))
                    .collect();
                pts.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
                pts.dedup();
                // Monotone chain, collinear points dropped.
                let mut h: Vec<(f64, f64)> = Vec::new();
                for pass in 0..2 {
                    let floor = h.len() + 1;
                    let it: Vec<_> = if pass == 1 {
                        pts.iter().rev().skip(1).copied().collect()
                    } else {
                        pts.clone()
                    };
                    for p in it {
                        while h.len() >= floor.max(2)
                            && cross(h[h.len() - 2], h[h.len() - 1], p) <= 0.0
                        {
                            h.pop();
                        }
                        h.push(p);
                    }
                }
                h.pop();
                let fan = h[1..]
                    .windows(2)
                    .map(|w| {
                        let mut q = vec![h[0], w[0], w[1]];
                        if cross(q[0], q[1], q[2]) < 0.0 {
                            q.reverse();
                        }
                        q.into_iter().map(|(x, y)| Point2::new(x, y)).collect()
                    })
                    .collect();
                out.push(fan);
            }
        }
        out
    }

    /// #338: overlapping hulls, each fanned into triangles and snapped as
    /// the boolean snaps them, share vertices, and one walk through the
    /// whole chain closes a cycle that crosses itself, which kept all
    /// 1,965 triangles. Reduced group by group, every fan becomes its
    /// hull's outline: 128 simple rings.
    #[test]
    fn overlapping_fans_reduce_group_by_group() {
        let hulls = grown_hulls(64);
        let mut tagged: Vec<(bool, Vec<Point2>)> = hulls
            .iter()
            .flatten()
            .map(|ring| (false, ring.clone()))
            .collect();
        snap_within(&mut tagged, 1e-9);
        let given: Vec<Vec<Point2>> = tagged.into_iter().map(|(_, ring)| ring).collect();
        assert_eq!(given.len(), 1965);
        let whole = cycles(&given).expect("the fans cancel their diagonals");
        assert!(!whole.iter().all(|cycle| simple(cycle)));
        let reduced = reduce(given.clone());
        assert_eq!(reduced.len(), 128);
        assert!(reduced.iter().all(|ring| simple(ring)));
        // The net edges are the same: every directed edge given, less
        // those given back.
        type Edge = ((u64, u64), (u64, u64));
        let net = |rings: &[Vec<Point2>]| {
            let mut net: HashMap<Edge, i64> = HashMap::default();
            for ring in rings {
                for i in 0..ring.len() {
                    let (a, b) = (identity(ring[i]), identity(ring[(i + 1) % ring.len()]));
                    let (key, step) = if a < b { ((a, b), 1) } else { ((b, a), -1) };
                    *net.entry(key).or_default() += step;
                }
            }
            let mut left: Vec<_> = net.into_iter().filter(|(_, m)| *m != 0).collect();
            left.sort_unstable();
            left
        };
        assert_eq!(net(&reduced), net(&given));
    }
}
