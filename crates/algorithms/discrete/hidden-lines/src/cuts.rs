//! The lines no mesh edge carries: crossings of triangles, outlines of caps
//! (#474).
//!
//! Both are segments on known planes, decided in view space, so an
//! orthographic and a perspective view find the same ones:
//!
//! - The *chord* of a triangle on a plane is where its corners and edges meet
//!   it. Two triangles that cross share the overlap of their chords, which lie
//!   on the line where the planes meet. Corner signs come from the filtered
//!   determinant, the points are exact rationals ([`Vert::constructed`]).
//! - A chord that is an edge of its triangle is on two triangles, and the
//!   surface may only touch the other one there. It crosses when the two
//!   leave the plane on opposite sides; where the other chord is an edge as
//!   well, when the two triangles of one edge are in different wedges between
//!   those of the other ([`crosses`]). Either is found from one pair of
//!   triangles only, so a line is listed once.
//! - The chord on the near plane of a triangle that reaches beyond it bounds
//!   the cross-section of its solid, except where it is an edge from which
//!   both triangles go beyond: the section meets itself there in no width.
//! - Where the near plane and the clip plane meet inside a solid, its two caps
//!   share an edge that is on no triangle ([`Cuts::cap_edges`]). The outline
//!   of the near cap crosses the clip plane where such an edge ends.
//!
//! The visibility of a line is that of an edge (`occlusion`): its ends are two
//! more vertices of the scene, on no triangle of it.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult};
use axiolid_exact::{Arith, Dyadic};
use axiolid_exact_arrangement::CROSSING_SCRATCH_BYTES;
use axiolid_guarantees::Sign;
use axiolid_mesh_hidden_lines_contract::{HiddenLineError, HiddenLineMesh};

use crate::broad::{Broad, Query};
use crate::caps::Cap;
use crate::decide::decide;
use crate::edges::{triangle_points, Crease, Tri};
use crate::recipe::{Constraint, Kind, Lift, ValueSign};
use crate::view::{Bounds, Vert};

/// Bytes charged for one line: its two exact ends.
const LINE_SCRATCH_BYTES: usize = 2 * CROSSING_SCRATCH_BYTES;

/// What makes a line, as triangles of the scene.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Source {
    Crossing(usize, usize),
    Cap(usize),
    /// By a clip plane, at this position in the view.
    ClipCap(u32, usize),
    /// Where two caps of one mesh meet, by its position in the request.
    CapEdge(usize),
}

/// A line: what makes it and its two ends, the first by `U`, then `V`, `W`.
pub(crate) struct Line {
    pub source: Source,
    pub ends: [Vert; 2],
}

/// A point of view space, `at / scale` with `scale > 0`.
#[derive(Debug, Clone)]
struct Point {
    at: [Dyadic; 3],
    scale: Dyadic,
}

/// Where a triangle meets a plane it does not lie in: two points, and the edge
/// they are the corners of, if they are.
struct Chord {
    ends: [Point; 2],
    edge: Option<[u32; 2]>,
}

/// The scene lines are looked for in.
pub(crate) struct Cuts<'a> {
    pub meshes: &'a [HiddenLineMesh<'a>],
    /// Per mesh, its triangles.
    pub ranges: Vec<Range<usize>>,
    pub verts: &'a [Vert],
    pub tris: &'a [Tri],
    pub broad: &'a Broad,
    pub near: Option<f64>,
    pub far: Option<f64>,
    pub perspective: bool,
    /// Per edge, by ascending vertex id, its one or two triangles.
    around: BTreeMap<(u32, u32), Vec<usize>>,
}

/// The work counted against the request's limits.
pub(crate) struct Spent<'a> {
    pub pairs: &'a mut usize,
    pub max_pairs: usize,
    pub escalations: &'a mut usize,
    /// Bytes already declared for the scene.
    pub declared: usize,
}

fn undecided() -> GeomError {
    GeomError::Degenerate("a point where two triangles meet could not be decided exactly".into())
}

fn ordering(sign: Option<Sign>) -> GeomResult<Ordering> {
    match sign {
        Some(Sign::Negative) => Ok(Ordering::Less),
        Some(Sign::Zero) => Ok(Ordering::Equal),
        Some(Sign::Positive) => Ok(Ordering::Greater),
        _ => Err(undecided()),
    }
}

impl Point {
    fn of(vert: &Vert) -> Self {
        let one = || Dyadic::from_parts(1.into(), 0);
        Self {
            at: [0, 1, 2].map(|axis| vert.exact[axis].value().clone()),
            scale: vert.scale.as_ref().map_or_else(one, |s| s.value().clone()),
        }
    }

    /// Whether it is on the line through `a` and `b`, which differ.
    fn in_line(&self, a: &Self, b: &Self) -> GeomResult<bool> {
        let from_a =
            |p: &Self| [0, 1, 2].map(|k| p.at[k].mul(&a.scale).sub(&a.at[k].mul(&p.scale)));
        let (p, q) = (from_a(self), from_a(b));
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            if ordering(p[i].mul(&q[j]).sub(&p[j].mul(&q[i])).sign())? != Ordering::Equal {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The order of two points by `U`, then `V`, then `W`.
    fn cmp(&self, other: &Self) -> GeomResult<Ordering> {
        for axis in 0..3 {
            let difference = self.at[axis]
                .mul(&other.scale)
                .sub(&other.at[axis].mul(&self.scale));
            let order = ordering(difference.sign())?;
            if order != Ordering::Equal {
                return Ok(order);
            }
        }
        Ok(Ordering::Equal)
    }
}

/// The part of a line of space that is not nearer than the depth `near`.
pub(crate) fn up_to(ends: [Vert; 2], near: f64) -> GeomResult<Option<[Vert; 2]>> {
    let near = Dyadic::from_f64(near);
    let [a, b] = ends.each_ref().map(Point::of);
    let left = |p: &Point| near.mul(&p.scale).sub(&p.at[2]);
    let (at_a, at_b) = (left(&a), left(&b));
    let less = |value: &Dyadic| Ok::<_, GeomError>(ordering(value.sign())? == Ordering::Less);
    let cut = || {
        // Where the value is nought; the scale has the sign of `at_b - at_a`.
        let mix = |p: &Dyadic, q: &Dyadic| p.mul(&at_b).sub(&q.mul(&at_a));
        (
            [0, 1, 2].map(|k| mix(&a.at[k], &b.at[k])),
            mix(&a.scale, &b.scale),
        )
    };
    let [first, second] = ends;
    Ok(match (less(&at_a)?, less(&at_b)?) {
        (false, false) => Some([first, second]),
        (true, true) => None,
        (first_is_beyond, _) => {
            let (mut at, mut scale) = cut();
            if !first_is_beyond {
                at = at.map(|value| value.neg());
                scale = scale.neg();
            }
            let on_plane = Vert::constructed(at, scale, true);
            Some(if first_is_beyond {
                [on_plane, second]
            } else {
                [first, on_plane]
            })
        }
    })
}

/// The overlap of two chords of one line, when it has a length.
fn overlap(first: Chord, second: Chord) -> GeomResult<Option<[Point; 2]>> {
    let sorted = |chord: Chord| -> GeomResult<[Point; 2]> {
        let [a, b] = chord.ends;
        Ok(if a.cmp(&b)? == Ordering::Greater {
            [b, a]
        } else {
            [a, b]
        })
    };
    let ([a0, a1], [b0, b1]) = (sorted(first)?, sorted(second)?);
    let from = if a0.cmp(&b0)? == Ordering::Less {
        b0
    } else {
        a0
    };
    let to = if a1.cmp(&b1)? == Ordering::Less {
        a1
    } else {
        b1
    };
    Ok((from.cmp(&to)? == Ordering::Less).then_some([from, to]))
}

impl<'a> Cuts<'a> {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        meshes: &'a [HiddenLineMesh<'a>],
        ranges: Vec<Range<usize>>,
        verts: &'a [Vert],
        tris: &'a [Tri],
        broad: &'a Broad,
        (near, far): (Option<f64>, Option<f64>),
        perspective: bool,
    ) -> Self {
        let mut around = BTreeMap::<(u32, u32), Vec<usize>>::new();
        for (t, tri) in tris.iter().enumerate() {
            for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                let (a, b) = (tri.v[i], tri.v[j]);
                around.entry((a.min(b), a.max(b))).or_default().push(t);
            }
        }
        Self {
            meshes,
            ranges,
            verts,
            tris,
            broad,
            near,
            far,
            perspective,
            around,
        }
    }

    /// The position of the mesh of triangle `t` in the request.
    pub(crate) fn mesh_of(&self, t: usize) -> usize {
        self.ranges.partition_point(|range| range.end <= t)
    }

    /// A refusal over triangle `t`, naming its mesh where the geometry is at
    /// fault.
    fn blame(&self, t: usize, error: GeomError) -> HiddenLineError {
        match error {
            GeomError::Degenerate(_) => {
                HiddenLineError::mesh(self.meshes[self.mesh_of(t)].id, error)
            }
            other => other.into(),
        }
    }

    /// The position against the plane of the vertices `t`, up to its sign.
    fn plane(&self, t: [u32; 3]) -> Constraint {
        let (neg, lift) = (false, Lift::Own);
        Constraint::in_view(Kind::PlaneAbove { t, neg, lift }, false, self.perspective)
    }

    fn side(
        &self,
        constraint: &Constraint,
        at: u32,
        spent: &mut Spent<'_>,
    ) -> GeomResult<Ordering> {
        let verts = self.verts;
        let value = ValueSign {
            verts,
            constraint,
            at,
        };
        decide(&value, spent.escalations)
    }

    /// The sides of the plane `constraint` measures the corners of `t` are on.
    fn sides(
        &self,
        t: usize,
        constraint: &Constraint,
        spent: &mut Spent<'_>,
    ) -> GeomResult<[Ordering; 3]> {
        let mut signs = [Ordering::Equal; 3];
        for (sign, at) in signs.iter_mut().zip(self.tris[t].v) {
            *sign = self.side(constraint, at, spent)?;
        }
        Ok(signs)
    }

    /// The chord of `t` on the plane, on whose sides its corners are `signs`.
    fn chord(&self, t: usize, constraint: &Constraint, signs: [Ordering; 3]) -> Option<Chord> {
        let corners = self.tris[t].v;
        let coordinate = |v: u32, axis: usize| self.verts[v as usize].exact[axis].value();
        let mut found: Vec<(Point, Option<u32>)> = Vec::with_capacity(2);
        for (&v, sign) in corners.iter().zip(signs) {
            if sign == Ordering::Equal {
                let at = [0, 1, 2].map(|axis| coordinate(v, axis).clone());
                let scale = Dyadic::from_parts(1.into(), 0);
                found.push((Point { at, scale }, Some(v)));
            }
        }
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            if signs[i] == Ordering::Equal || signs[j] == Ordering::Equal || signs[i] == signs[j] {
                continue;
            }
            // From the corner on the positive side: the denominator is then
            // positive, and the point the same however the triangle is wound.
            let (p, q) = if signs[i] == Ordering::Greater {
                (corners[i], corners[j])
            } else {
                (corners[j], corners[i])
            };
            let value = |v: u32| constraint.value::<Dyadic>(self.verts, v);
            let (above, below) = (value(p), value(q));
            let at = [0, 1, 2].map(|axis| {
                above
                    .mul(coordinate(q, axis))
                    .sub(&below.mul(coordinate(p, axis)))
            });
            let scale = above.sub(&below);
            found.push((Point { at, scale }, None));
        }
        let mut found = found.into_iter();
        let ((a, va), (b, vb)) = (found.next()?, found.next()?);
        if found.next().is_some() {
            return None;
        }
        Some(Chord {
            ends: [a, b],
            edge: va.zip(vb).map(|(a, b)| [a.min(b), a.max(b)]),
        })
    }

    /// The triangle across `edge` from `t`, `None` at a boundary.
    fn across(&self, edge: [u32; 2], t: usize) -> Option<usize> {
        self.around[&(edge[0], edge[1])]
            .iter()
            .copied()
            .find(|&other| other != t)
    }

    /// The corner of `t` that is not on `edge`.
    fn apex(&self, t: usize, edge: [u32; 2]) -> u32 {
        let [a, b, c] = self.tris[t].v;
        if !edge.contains(&a) {
            a
        } else if !edge.contains(&b) {
            b
        } else {
            c
        }
    }

    /// Per mesh that does not cross itself, the boxes of the meshes whose boxes
    /// meet its own; empty for the others, which are not asked.
    fn beside(&self) -> Vec<Vec<Bounds>> {
        let mut out = vec![Vec::new(); self.meshes.len()];
        if self.meshes.iter().all(|mesh| mesh.may_cross_itself) {
            return out;
        }
        let mut boxes: Vec<(usize, Bounds)> = self
            .ranges
            .iter()
            .enumerate()
            .filter_map(|(mesh, range)| {
                let boxes = self.tris[range.clone()].iter().map(|tri| tri.bounds);
                Some((mesh, boxes.reduce(|all, one| all.union(&one))?))
            })
            .collect();
        boxes.sort_by(|a, b| a.1.lo[0].total_cmp(&b.1.lo[0]).then(a.0.cmp(&b.0)));
        // Those a line across the image, moving along `U`, is in.
        let mut open: Vec<(usize, Bounds)> = Vec::new();
        for (mesh, bounds) in boxes {
            open.retain(|(_, other)| other.hi[0] >= bounds.lo[0]);
            for (other, theirs) in open.iter().filter(|(_, other)| other.overlaps(&bounds)) {
                if !self.meshes[mesh].may_cross_itself {
                    out[mesh].push(*theirs);
                }
                if !self.meshes[*other].may_cross_itself {
                    out[*other].push(bounds);
                }
            }
            open.push((mesh, bounds));
        }
        out
    }

    /// Every crossing of two triangles, in the order of the pairs.
    pub(crate) fn crossings(
        &self,
        spent: &mut Spent<'_>,
        options: &ExecutionOptions,
        out: &mut Vec<Line>,
    ) -> Result<(), HiddenLineError> {
        let first = out.len();
        // The pairs of edges that lie along each other, taken once each.
        let mut edges = BTreeSet::<([u32; 2], [u32; 2])>::new();
        let beside = self.beside();
        for a in 0..self.tris.len() {
            options.check_cancelled()?;
            let bounds = self.tris[a].bounds;
            let mesh = self.mesh_of(a);
            let alone = !self.meshes[mesh].may_cross_itself;
            // Nothing of another mesh is near, and its own is not asked for.
            if alone && !beside[mesh].iter().any(|other| other.overlaps(&bounds)) {
                continue;
            }
            // Certainly beyond a depth bound: nothing of it is drawn.
            if self.near.is_some_and(|near| bounds.lo[2] > near)
                || self.far.is_some_and(|far| bounds.hi[2] < far)
            {
                continue;
            }
            let query = Query {
                image: bounds,
                w_lo: bounds.lo[2],
                w_hi: bounds.hi[2],
            };
            let mut found = self.broad.candidates(self.tris, &query);
            if alone {
                found.retain(|b| !self.ranges[mesh].contains(b));
            }
            *spent.pairs = spent.pairs.saturating_add(found.len());
            if *spent.pairs > spent.max_pairs {
                return Err(GeomError::BudgetExceeded {
                    resource: "hidden-line candidate pairs",
                }
                .into());
            }
            for b in found {
                if b <= a {
                    continue;
                }
                let shared = |v: &&u32| self.tris[b].v.contains(v);
                if self.tris[a].v.iter().filter(shared).count() >= 2 {
                    continue;
                }
                let line = self
                    .crossing(a, b, &mut edges, spent)
                    .map_err(|error| self.blame(a, error))?;
                if let Some(line) = line {
                    self.push(line, first, spent, options, out)?;
                }
            }
        }
        out[first..].sort_by_key(|line| line.source);
        Ok(())
    }

    /// Append `line`, charging it like a crossing of the arrangement.
    fn push(
        &self,
        line: Line,
        first: usize,
        spent: &Spent<'_>,
        options: &ExecutionOptions,
        out: &mut Vec<Line>,
    ) -> Result<(), HiddenLineError> {
        let memory = || HiddenLineError::from(GeomError::BudgetExceeded { resource: "memory" });
        let charged = LINE_SCRATCH_BYTES.saturating_mul(out.len() - first + 1);
        if let Some(budget) = options.memory_budget_bytes() {
            if spent.declared.saturating_add(charged) > budget {
                return Err(memory());
            }
        }
        out.try_reserve(1).map_err(|_| memory())?;
        out.push(line);
        Ok(())
    }

    /// Where the triangle `t` meets the plane of `kind`, positive on the side it
    /// keeps, if any of it is on the other.
    pub(crate) fn chord_on(
        &self,
        t: usize,
        kind: Kind,
        spent: &mut Spent<'_>,
    ) -> GeomResult<Option<[Vert; 2]>> {
        let plane = Constraint::in_view(kind, false, self.perspective);
        let signs = self.sides(t, &plane, spent)?;
        if !signs.contains(&Ordering::Less) {
            return Ok(None);
        }
        let vert = |end: Point| Vert::constructed(end.at, end.scale, self.perspective);
        Ok(self
            .chord(t, &plane, signs)
            .map(|chord| chord.ends.map(vert)))
    }

    fn line(&self, source: Source, ends: [Point; 2]) -> Line {
        Line {
            source,
            ends: ends.map(|end| Vert::constructed(end.at, end.scale, self.perspective)),
        }
    }

    /// The line on which the surfaces of `a < b` cross there, if they do.
    fn crossing(
        &self,
        a: usize,
        b: usize,
        edges: &mut BTreeSet<([u32; 2], [u32; 2])>,
        spent: &mut Spent<'_>,
    ) -> GeomResult<Option<Line>> {
        // On one side of the other's plane, or in it: apart, or touching.
        let apart = |signs: [Ordering; 3]| signs[0] == signs[1] && signs[1] == signs[2];
        let (plane_a, plane_b) = (self.plane(self.tris[a].v), self.plane(self.tris[b].v));
        let on_b = self.sides(a, &plane_b, spent)?;
        if apart(on_b) {
            return Ok(None);
        }
        let on_a = self.sides(b, &plane_a, spent)?;
        if apart(on_a) {
            return Ok(None);
        }
        let Some(first) = self.chord(a, &plane_b, on_b) else {
            return Ok(None);
        };
        let Some(second) = self.chord(b, &plane_a, on_a) else {
            return Ok(None);
        };
        // The sides the triangles at an edge of `t` leave the other plane on.
        let mut passes = |edge: [u32; 2], t: usize, plane: &Constraint| -> GeomResult<bool> {
            let Some(other) = self.across(edge, t).filter(|&other| t < other) else {
                return Ok(false);
            };
            let here = self.side(plane, self.apex(t, edge), spent)?;
            let there = self.side(plane, self.apex(other, edge), spent)?;
            Ok(there != Ordering::Equal && there != here)
        };
        let source = match (first.edge, second.edge) {
            (None, None) => Source::Crossing(a, b),
            (Some(edge), None) if passes(edge, a, &plane_b)? => Source::Crossing(a, b),
            (None, Some(edge)) if passes(edge, b, &plane_a)? => Source::Crossing(a, b),
            (Some(e), Some(f)) if edges.insert((e.min(f), e.max(f))) => {
                let (Some(a2), Some(b2)) = (self.across(e, a), self.across(f, b)) else {
                    return Ok(None);
                };
                if !self.crosses(e, (a, a2), (f, b, b2), spent)? {
                    return Ok(None);
                }
                let (first, second) = (a.min(a2), b.min(b2));
                Source::Crossing(first.min(second), first.max(second))
            }
            _ => return Ok(None),
        };
        Ok(overlap(first, second)?.map(|ends| self.line(source, ends)))
    }

    /// Whether two surfaces cross along a common stretch of the edges `e` and
    /// `f`: round it, the triangles of `f` lie strictly in the two wedges
    /// between those of `e`, one in each.
    fn crosses(
        &self,
        e: [u32; 2],
        (a1, a2): (usize, usize),
        (f, b1, b2): ([u32; 2], usize, usize),
        spent: &mut Spent<'_>,
    ) -> GeomResult<bool> {
        let (from, to) = (self.apex(a1, e), self.apex(a2, e));
        // The turn about `e` from the half-plane of `x` to that of `y`.
        let mut turn = |x: u32, y: u32| self.side(&self.plane([e[0], e[1], x]), y, spent);
        let whole = turn(from, to)?;
        // Folded back onto itself: no wedge.
        if whole == Ordering::Equal && !self.flat(a1, a2)? {
            return Ok(false);
        }
        // In the open wedge from `x` round to `y`, whose turn is `open`.
        let mut within = |x: u32, y: u32, open: Ordering, at: u32| -> GeomResult<bool> {
            Ok(match open {
                Ordering::Greater => {
                    turn(x, at)? == Ordering::Greater && turn(at, y)? == Ordering::Greater
                }
                Ordering::Equal => turn(x, at)? == Ordering::Greater,
                Ordering::Less => turn(y, at)? == Ordering::Less || turn(at, x)? == Ordering::Less,
            })
        };
        let (b1, b2) = (self.apex(b1, f), self.apex(b2, f));
        let back = whole.reverse();
        Ok(
            (within(from, to, whole, b1)? && within(to, from, back, b2)?)
                || (within(from, to, whole, b2)? && within(to, from, back, b1)?),
        )
    }

    /// Whether two coplanar triangles at one edge lie on either side of it:
    /// their normals agree, as both are wound for one side of the surface.
    fn flat(&self, a: usize, b: usize) -> GeomResult<bool> {
        let points = |t: usize| {
            let mesh = self.mesh_of(t);
            let local = t - self.ranges[mesh].start;
            let mesh = self.meshes[mesh].mesh;
            triangle_points(mesh, &mesh.indices[3 * local..][..3])
        };
        let crease = Crease {
            first: &points(a),
            second: &points(b),
            cosine: 0.0,
        };
        Ok(decide(&crease, &mut 0)? == Ordering::Greater)
    }

    /// The edges shared by the caps in two planes, here the near plane and a clip
    /// plane, by mesh. `caps` are those of the first, `outlines` the lines found
    /// for all. Other planes may cut the edges, as they do any line.
    ///
    /// The outline of a solid's near cap crosses the clip plane an even number
    /// of times; between the first and the second crossing, and so on, the line
    /// both planes share is inside the solid. What touches a plane is beyond it,
    /// so that parts that only touch one give no crossing. That is decided per
    /// edge of the solid, and both its triangles agree
    /// on that, so the number stays even. Where a face runs along the shared
    /// line, its outline is that line already and is taken out.
    pub(crate) fn cap_edges(
        &self,
        caps: &[Cap],
        (near, clip): (Kind, Kind),
        outlines: &[Line],
        spent: &mut Spent<'_>,
        options: &ExecutionOptions,
    ) -> Result<Vec<Line>, HiddenLineError> {
        let planes = [near, clip].map(|kind| Constraint::in_view(kind, false, self.perspective));
        let mut out = Vec::new();
        for cap in caps {
            options.check_cancelled()?;
            let mesh = self.mesh_of(cap.tris.start);
            let mut ends = Vec::<Point>::new();
            for t in cap.tris.clone() {
                if t % 1024 == 0 {
                    options.check_cancelled()?;
                }
                let crossing = self.on_both(t, &planes, spent);
                let Some(point) = crossing.map_err(|error| self.blame(t, error))? else {
                    continue;
                };
                let mut place = ends.len();
                let (mut low, mut high) = (0, ends.len());
                while low < high {
                    place = low.midpoint(high);
                    if ends[place].cmp(&point)? == Ordering::Less {
                        low = place + 1;
                    } else {
                        high = place;
                    }
                    place = low;
                }
                ends.insert(place, point);
            }
            let [first, .., last] = &ends[..] else {
                continue;
            };
            if ends.len() % 2 == 1 {
                return Err(self.blame(cap.tris.start, undecided()));
            }
            if first.cmp(last)? == Ordering::Equal {
                continue;
            }
            let mut drawn = Vec::<[Point; 2]>::new();
            for line in outlines {
                let of_mesh = match line.source {
                    Source::Cap(t) | Source::ClipCap(_, t) => cap.tris.contains(&t),
                    _ => false,
                };
                if of_mesh {
                    let [a, b] = line.ends.each_ref().map(Point::of);
                    if a.in_line(first, last)? && b.in_line(first, last)? {
                        drawn.push([a, b]);
                    }
                }
            }
            for [from, to] in ends.as_chunks::<2>().0 {
                let mut left = vec![[from.clone(), to.clone()]];
                for [a, b] in &drawn {
                    let mut next = Vec::with_capacity(left.len() + 1);
                    for [from, to] in left {
                        if b.cmp(&from)? != Ordering::Greater || a.cmp(&to)? != Ordering::Less {
                            next.push([from, to]);
                            continue;
                        }
                        if from.cmp(a)? == Ordering::Less {
                            next.push([from, a.clone()]);
                        }
                        if b.cmp(&to)? == Ordering::Less {
                            next.push([b.clone(), to]);
                        }
                    }
                    left = next;
                }
                for [from, to] in left {
                    if from.cmp(&to)? == Ordering::Less {
                        let line = self.line(Source::CapEdge(mesh), [from, to]);
                        self.push(line, 0, spent, options, &mut out)?;
                    }
                }
            }
        }
        Ok(out)
    }

    /// Where the outline `t` gives the near cap passes the clip plane, if it
    /// does; see [`Self::cap_edges`] for what lies on a plane.
    fn on_both(
        &self,
        t: usize,
        [near, clip]: &[Constraint; 2],
        spent: &mut Spent<'_>,
    ) -> GeomResult<Option<Point>> {
        let below = self
            .sides(t, near, spent)?
            .map(|side| side == Ordering::Greater);
        let v = self.tris[t].v;
        // The two edges the near plane cuts, each from its corner below.
        let mut ends = Vec::with_capacity(2);
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            if below[i] != below[j] {
                let (p, q) = if below[i] { (v[i], v[j]) } else { (v[j], v[i]) };
                let value = |plane: &Constraint, at: u32| plane.value::<Dyadic>(self.verts, at);
                let (np, nq) = (value(near, p), value(near, q));
                let (cp, cq) = (value(clip, p), value(clip, q));
                // The point `at / scale` of the edge on the near plane, and the
                // clip plane's value there, times `scale` as well.
                let mix = |p: &Dyadic, q: &Dyadic| q.mul(&np).sub(&p.mul(&nq));
                let coordinate = |v: u32, k: usize| self.verts[v as usize].exact[k].value();
                let at = [0, 1, 2].map(|k| mix(coordinate(p, k), coordinate(q, k)));
                let here = mix(&cp, &cq);
                let scale = np.sub(&nq);
                let kept = ordering(here.sign())? == Ordering::Greater;
                ends.push((Point { at, scale }, here, kept));
            }
        }
        let Ok([a, b]) = <[_; 2]>::try_from(ends) else {
            return Ok(None);
        };
        if a.2 == b.2 {
            return Ok(None);
        }
        let ((gone, g, _), (kept, k, _)) = if a.2 { (b, a) } else { (a, b) };
        Ok(Some(Point {
            at: [0, 1, 2].map(|axis| gone.at[axis].mul(&k).sub(&kept.at[axis].mul(&g))),
            scale: gone.scale.mul(&k).sub(&kept.scale.mul(&g)),
        }))
    }

    /// The outlines of the `caps` in a plane, by triangle; `kind` is positive
    /// on the kept side of the plane, `source` names the lines.
    pub(crate) fn outlines(
        &self,
        caps: &[Cap],
        kind: Kind,
        source: impl Fn(usize) -> Source,
        spent: &mut Spent<'_>,
        options: &ExecutionOptions,
        out: &mut Vec<Line>,
    ) -> Result<(), HiddenLineError> {
        let first = out.len();
        let plane = Constraint::in_view(kind, false, self.perspective);
        for t in caps.iter().flat_map(|cap| cap.tris.clone()) {
            if t % 1024 == 0 {
                options.check_cancelled()?;
            }
            let ends = (|| -> GeomResult<Option<[Point; 2]>> {
                let signs = self.sides(t, &plane, spent)?;
                // Nothing of it beyond the plane, where the values are
                // negative: it bounds no cross-section.
                if !signs.contains(&Ordering::Less) {
                    return Ok(None);
                }
                let Some(chord) = self.chord(t, &plane, signs) else {
                    return Ok(None);
                };
                if let Some((edge, other)) = chord.edge.and_then(|e| Some((e, self.across(e, t)?)))
                {
                    if self.side(&plane, self.apex(other, edge), spent)? == Ordering::Less {
                        return Ok(None);
                    }
                }
                let [a, b] = chord.ends;
                Ok(match a.cmp(&b)? {
                    Ordering::Less => Some([a, b]),
                    Ordering::Equal => None,
                    Ordering::Greater => Some([b, a]),
                })
            })()
            .map_err(|error| self.blame(t, error))?;
            if let Some(ends) = ends {
                self.push(self.line(source(t), ends), first, spent, options, out)?;
            }
        }
        Ok(())
    }
}
