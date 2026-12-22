//! The fields overlaid over the plan.
//!
//! The plan is cut by the edges of every field's triangles, the lines where
//! two fields have one height, and the edges of the domain. Over each face of
//! that arrangement every field is one plane or absent, and the fields keep
//! one order, so a face is decided once, at a point just beside its boundary.
//! Each result then rounds the boundaries it needs ([`crate::cut`]).

use std::cmp::Ordering;
use std::collections::HashMap;

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult, Sign};
use axiolid_core::{Aabb, Point2, Point3};
use axiolid_exact::{Arith, Dyadic, Enclosed, Interval, SignExpr};
use axiolid_exact_arrangement::{
    arrange, faces, round_ratio, Affine, Arrangement, Beside, ExactPoints, FaceId, Faces,
    PairBudget, PieceId, PointId, Segment, VertexId,
};
use axiolid_spatial::{Bvh, SpatialItem};

use crate::error::HeightFieldError;
use crate::field::{prepare, HeightDomain, HeightField, Piece, Plane, Prepared};
use crate::{HeightEvidence, HeightLimits};

/// No triangle.
pub(crate) const NONE: u32 = u32::MAX;

/// The resource named by a pair-budget refusal.
pub(crate) const PAIRS: &str = "height-field candidate pairs";

/// The side of a plane one point lies on.
struct Offset<'a> {
    plane: &'a Plane,
    at: Point3,
}

impl SignExpr for Offset<'_> {
    fn sign_in<T: Arith>(&self) -> Option<Sign> {
        self.plane.offset::<T>(self.at).sign()
    }
}

/// `z_a - z_b` as a form in the plan, times both positive `n_z`.
struct Over<'a>(&'a Plane, &'a Plane);

impl Affine for Over<'_> {
    fn coeffs<T: Arith>(&self) -> [T; 3] {
        let (a, b) = (self.0, self.1);
        let (az, bz) = (T::from_enclosed(&a.n[2]), T::from_enclosed(&b.n[2]));
        let minor = |x: &Enclosed, y: &Enclosed| {
            T::from_enclosed(x)
                .mul(&bz)
                .sub(&T::from_enclosed(y).mul(&az))
        };
        [
            minor(&a.n[0], &b.n[0]).neg(),
            minor(&a.n[1], &b.n[1]).neg(),
            minor(&a.c, &b.c),
        ]
    }
}

/// `orient2d(p, q, ·)` as a form in the plan.
struct Left(Point2, Point2);

impl Affine for Left {
    fn coeffs<T: Arith>(&self) -> [T; 3] {
        let [px, py, qx, qy] = [self.0.x, self.0.y, self.1.x, self.1.y].map(T::from_f64);
        let (alpha, beta) = (py.sub(&qy), qx.sub(&px));
        let gamma = alpha.mul(&px).add(&beta.mul(&py)).neg();
        [alpha, beta, gamma]
    }
}

fn plan(p: Point3) -> Point2 {
    Point2::new(p.x, p.y)
}

/// The fields over the plan: one label per face of the exact arrangement, the
/// heights at its vertices, and the arrangement snap-rounded.
#[derive(Debug, Clone)]
pub struct HeightArrangement {
    pub(crate) limits: HeightLimits,
    pub(crate) field_count: usize,
    pub(crate) pieces: Vec<Piece>,
    pub(crate) points: ExactPoints,
    pub(crate) arrangement: Arrangement,
    pub(crate) faces: Faces,
    /// Per face and field, the piece over it, [`NONE`] outside the domain.
    labels: Vec<u32>,
    /// Per face, an edge beside it and whether it is on its left; `None` for
    /// the unbounded face.
    beside: Vec<Option<(usize, bool)>>,
    /// Per vertex and field, the height rounded once, NaN where the field is
    /// absent all round.
    pub(crate) heights: Vec<f64>,
    pub(crate) evidence: HeightEvidence,
}

impl HeightArrangement {
    /// Overlay `fields`, cropped to `domain` when one is given.
    ///
    /// Every decision is exact: which triangles overlap, where two fields
    /// cross, which is higher over a face. With a domain, every part of it
    /// must be covered by at least one field.
    ///
    /// # Errors
    ///
    /// See [`HeightFieldError`]; every variant but
    /// [`HeightFieldError::NoSuchPair`] can come from here.
    pub fn build(
        fields: &[HeightField<'_>],
        domain: Option<HeightDomain<'_>>,
        limits: HeightLimits,
        options: &ExecutionOptions,
    ) -> Result<Self, HeightFieldError> {
        options.check_cancelled()?;
        let Prepared {
            mut points,
            pieces,
            rim,
            mask,
            welded,
        } = prepare(fields, domain, limits.max_source_triangles, options)?;
        let mut budget = PairBudget::new(limits.max_candidate_pairs, PAIRS);
        let mut escalations = 0;

        let tree = Bvh::build(pieces.iter().enumerate().map(|(index, piece)| {
            let (min, max) = piece.bounds();
            SpatialItem::new(index, Aabb { min, max })
        }));
        let mut segments = Vec::new();
        let mut edges: Vec<[PointId; 2]> = rim;
        for piece in &pieces {
            edges.extend(piece.edges().map(|(i, j)| [piece.at[i], piece.at[j]]));
        }
        for ends in &mut edges {
            ends.sort_unstable();
        }
        edges.sort_unstable();
        edges.dedup();
        segments.extend(edges.into_iter().map(|ends| Segment { ends }));
        let outlines = segments.len();
        crossings(
            &pieces,
            &tree,
            &mut points,
            (&mut budget, &mut escalations),
            options,
            &mut segments,
        )?;
        let crossing_segments = segments.len() - outlines;

        let arrangement = arrange(&mut points, &segments, &mut budget, 0, options)?;
        let faces = faces(&points, &arrangement, &mut budget, options)?;
        let mut this = Self {
            limits,
            field_count: fields.len(),
            labels: vec![NONE; faces.count() * fields.len()],
            beside: vec![None; faces.count()],
            heights: vec![f64::NAN; arrangement.vertices.len() * fields.len()],
            pieces,
            points,
            arrangement,
            faces,
            evidence: HeightEvidence::default(),
        };
        this.label(
            &tree,
            mask.as_deref(),
            (&mut budget, &mut escalations),
            options,
        )?;
        this.level(options)?;
        this.evidence = HeightEvidence {
            source_pieces: this.pieces.len(),
            crossing_segments,
            edges: this.arrangement.pieces.len(),
            faces: this.faces.count() - 1,
            candidate_pairs: budget.used,
            exact_escalations: escalations + this.points.escalations(),
            height_displacement: welded,
        };
        Ok(this)
    }

    /// What the arrangement took and how far its output lies from the exact
    /// one.
    pub fn evidence(&self) -> HeightEvidence {
        self.evidence
    }

    /// The piece of `field` over `face`.
    pub(crate) fn over(&self, face: usize, field: usize) -> Option<usize> {
        let label = self.labels[face * self.field_count + field];
        (label != NONE).then_some(label as usize)
    }

    /// The faces left and right of a piece.
    pub(crate) fn sides(&self, piece: usize) -> [usize; 2] {
        let piece = PieceId(piece);
        [self.faces.left(piece).0, self.faces.right(piece).0]
    }

    fn point_of(&self, vertex: VertexId) -> PointId {
        self.arrangement.vertices[vertex.0].point
    }

    /// The order of the heights of two pieces over `face`, both over it.
    pub(crate) fn order(&self, face: usize, a: usize, b: usize) -> GeomResult<Ordering> {
        let (piece, left) = self.beside[face].ok_or_else(inconsistent)?;
        let ends = self.arrangement.pieces[piece].ends;
        let beside = Beside::new(&self.points, self.point_of(ends[0]), self.point_of(ends[1]));
        let form = Over(&self.pieces[a].plane, &self.pieces[b].plane);
        Ok(beside.signs(&form, 0, &mut 0)?[usize::from(!left)])
    }

    /// Find the piece of every field over every face.
    fn label(
        &mut self,
        tree: &Bvh<usize>,
        mask: Option<&[[Point2; 3]]>,
        (budget, escalations): (&mut PairBudget, &mut usize),
        options: &ExecutionOptions,
    ) -> Result<(), HeightFieldError> {
        for piece in 0..self.arrangement.pieces.len() {
            for (face, left) in self.sides(piece).into_iter().zip([true, false]) {
                if FaceId(face) != Faces::UNBOUNDED && self.beside[face].is_none() {
                    self.beside[face] = Some((piece, left));
                }
            }
        }
        // The vertices of the arrangement at the fields' own corners: an edge
        // form is zero there by identity.
        let mut vertex_of: HashMap<PointId, usize> = HashMap::new();
        for (index, vertex) in self.arrangement.vertices.iter().enumerate() {
            vertex_of.extend(vertex.inputs.iter().map(|&input| (input, index)));
        }
        let mask_tree = mask.map(|mask| {
            Bvh::build(mask.iter().enumerate().map(|(index, corners)| {
                let (min, max) = corners
                    .iter()
                    .fold((corners[0], corners[0]), |(min, max), &p| {
                        (min.min(p), max.max(p))
                    });
                SpatialItem::new(
                    index,
                    Aabb {
                        min: Point3::new(min.x, min.y, 0.0),
                        max: Point3::new(max.x, max.y, 0.0),
                    },
                )
            }))
        });
        let mut hits = Vec::new();
        for face in 1..self.faces.count() {
            if face % 256 == 0 {
                options.check_cancelled()?;
            }
            let (piece, left) = self.beside[face].ok_or_else(inconsistent)?;
            let side = usize::from(!left);
            let ends = self.arrangement.pieces[piece].ends;
            let from = self.point_of(ends[0]);
            let beside = Beside::new(&self.points, from, self.point_of(ends[1]));
            // Whether the point is left of the line `p -> q`, whose ends are at
            // the vertices `at` where known.
            let mut left_of = |line: Left, at: [Option<usize>; 2]| -> GeomResult<bool> {
                let on = |end: VertexId| at.contains(&Some(end.0));
                let known = usize::from(on(ends[0])) + usize::from(on(ends[0]) && on(ends[1]));
                Ok(beside.signs(&line, known, escalations)?[side] == Ordering::Greater)
            };
            let [x_lo, y_lo, x_hi, y_hi] = self.points.bounds(from);
            let probe = Aabb {
                min: Point3::new(x_lo, y_lo, f64::NEG_INFINITY),
                max: Point3::new(x_hi, y_hi, f64::INFINITY),
            };
            if let (Some(mask), Some(tree)) = (mask, &mask_tree) {
                tree.query_aabb(&probe, &mut hits);
                budget.charge(hits.len())?;
                let mut covered = false;
                for &hit in &hits {
                    let [a, b, c] = mask[hit];
                    covered = left_of(Left(a, b), [None; 2])?
                        && left_of(Left(b, c), [None; 2])?
                        && left_of(Left(c, a), [None; 2])?;
                    if covered {
                        break;
                    }
                }
                if !covered {
                    continue;
                }
            }
            tree.query_aabb(&probe, &mut hits);
            budget.charge(hits.len())?;
            // Input order, whatever the hierarchy's.
            hits.sort_unstable();
            let first = face * self.field_count;
            for &hit in &hits {
                let piece = &self.pieces[hit];
                let mut inside = true;
                for (i, j) in piece.edges() {
                    let line = Left(plan(piece.corners[i]), plan(piece.corners[j]));
                    let at = [i, j].map(|k| vertex_of.get(&piece.at[k]).copied());
                    if !left_of(line, at)? {
                        inside = false;
                        break;
                    }
                }
                if !inside {
                    continue;
                }
                let label = &mut self.labels[first + piece.field];
                if *label != NONE {
                    let other = self.pieces[*label as usize].source;
                    return Err(HeightFieldError::NotAFunction {
                        field: piece.field,
                        pieces: [other.min(piece.source), other.max(piece.source)],
                    });
                }
                *label = u32::try_from(hit)
                    .map_err(|_| GeomError::BudgetExceeded { resource: "memory" })?;
            }
            let labels = &self.labels[first..first + self.field_count];
            if mask.is_some() && labels.iter().all(|&label| label == NONE) {
                return Err(HeightFieldError::Uncovered {
                    at: self.points.round(from)?,
                });
            }
        }
        Ok(())
    }

    /// The exact height of a piece's plane at a vertex.
    pub(crate) fn height_at(&self, vertex: usize, piece: usize) -> [Dyadic; 2] {
        let at = self.points.exact(self.arrangement.vertices[vertex].point);
        self.pieces[piece].plane.height(at)
    }

    /// Read every field's height at every vertex, and refuse a field whose
    /// pieces disagree there.
    fn level(&mut self, options: &ExecutionOptions) -> Result<(), HeightFieldError> {
        let mut around: Vec<(usize, usize, usize)> = Vec::new();
        for piece in 0..self.arrangement.pieces.len() {
            let ends = self.arrangement.pieces[piece].ends;
            for face in self.sides(piece) {
                for field in 0..self.field_count {
                    if let Some(tri) = self.over(face, field) {
                        around.extend(ends.map(|end| (end.0, field, tri)));
                    }
                }
            }
        }
        around.sort_unstable();
        around.dedup();
        for (count, group) in around.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)).enumerate() {
            if count % 1024 == 0 {
                options.check_cancelled()?;
            }
            let (vertex, field, first) = group[0];
            let inputs = &self.arrangement.vertices[vertex].inputs;
            // A corner of the piece has its height as given.
            let corner = |piece: usize| {
                let piece = &self.pieces[piece];
                let mut corners = piece.at.iter().zip(&piece.corners);
                corners
                    .find(|(at, _)| inputs.contains(at))
                    .map(|(_, corner)| corner.z)
            };
            let mut exact: Option<[Dyadic; 2]> = None;
            let known = corner(first);
            let height = match known {
                Some(z) => z + 0.0,
                None => {
                    let [n, d] = exact.insert(self.height_at(vertex, first));
                    round_ratio(n, d).ok_or_else(inconsistent)?
                }
            };
            for &(_, _, tri) in &group[1..] {
                let same = match (known, corner(tri)) {
                    (Some(a), Some(b)) => a == b,
                    _ => {
                        let [n, d] = exact.get_or_insert_with(|| self.height_at(vertex, first));
                        let [m, e] = self.height_at(vertex, tri);
                        n.mul(&e) == m.mul(d)
                    }
                };
                if !same {
                    let [m, e] = self.height_at(vertex, tri);
                    let other = round_ratio(&m, &e).ok_or_else(inconsistent)?;
                    return Err(HeightFieldError::Discontinuous {
                        field,
                        at: self.points.round(self.arrangement.vertices[vertex].point)?,
                        step: (other - height).abs(),
                    });
                }
            }
            self.heights[vertex * self.field_count + field] = height;
        }
        Ok(())
    }
}

pub(crate) fn inconsistent() -> GeomError {
    GeomError::Degenerate("the height arrangement is inconsistent".into())
}

/// Add the plan segments along which two pieces of different fields have
/// one height.
fn crossings(
    pieces: &[Piece],
    tree: &Bvh<usize>,
    points: &mut ExactPoints,
    (budget, escalations): (&mut PairBudget, &mut usize),
    options: &ExecutionOptions,
    out: &mut Vec<Segment>,
) -> GeomResult<()> {
    let mut hits = Vec::new();
    for (a, piece) in pieces.iter().enumerate() {
        if a % 256 == 0 {
            options.check_cancelled()?;
        }
        let (min, max) = piece.bounds();
        tree.query_aabb(&Aabb { min, max }, &mut hits);
        budget.charge(hits.len())?;
        hits.sort_unstable();
        for &b in &hits {
            let other = &pieces[b];
            if b <= a || other.field == piece.field {
                continue;
            }
            let Some(first) = sides(piece, &other.plane, escalations)? else {
                continue;
            };
            let Some(second) = sides(other, &piece.plane, escalations)? else {
                continue;
            };
            let Some(first) = chord(piece, &other.plane, &first, points)? else {
                continue;
            };
            let Some(second) = chord(other, &piece.plane, &second, points)? else {
                continue;
            };
            // Both chords lie on the line where the planes meet; the pieces
            // meet where the chords overlap.
            let start = later(points, first[0], second[0])?;
            let end = earlier(points, first[1], second[1])?;
            if points.lexicographic(start, end)? == Ordering::Less {
                out.push(Segment { ends: [start, end] });
            }
        }
    }
    Ok(())
}

fn later(points: &ExactPoints, a: PointId, b: PointId) -> GeomResult<PointId> {
    Ok(if points.lexicographic(a, b)? == Ordering::Less {
        b
    } else {
        a
    })
}

fn earlier(points: &ExactPoints, a: PointId, b: PointId) -> GeomResult<PointId> {
    Ok(if points.lexicographic(a, b)? == Ordering::Less {
        a
    } else {
        b
    })
}

/// The sides of `plane` the corners of `piece` lie on, or `None` when the
/// whole piece lies on one.
fn sides(
    piece: &Piece,
    plane: &Plane,
    escalations: &mut usize,
) -> GeomResult<Option<Vec<Ordering>>> {
    let mut signs = Vec::with_capacity(piece.corners.len());
    for &at in &piece.corners {
        let offset = Offset { plane, at };
        let sign = match offset.sign_in::<Interval>() {
            Some(sign) => sign,
            None => {
                *escalations += 1;
                offset.sign_in::<Dyadic>().ok_or_else(inconsistent)?
            }
        };
        signs.push(match sign {
            Sign::Positive => Ordering::Greater,
            Sign::Negative => Ordering::Less,
            _ => Ordering::Equal,
        });
    }
    let one_sided = signs[0] != Ordering::Equal && signs.iter().all(|&sign| sign == signs[0]);
    Ok((!one_sided).then_some(signs))
}

/// Where `piece` meets `plane`: the two ends in the plan in lexicographic
/// order, or `None` when that is a point, nothing, or the whole piece.
fn chord(
    piece: &Piece,
    plane: &Plane,
    signs: &[Ordering],
    points: &mut ExactPoints,
) -> GeomResult<Option<[PointId; 2]>> {
    if signs.iter().all(|&sign| sign == Ordering::Equal) {
        return Ok(None);
    }
    let mut found: Vec<PointId> = signs
        .iter()
        .zip(&piece.at)
        .filter(|(&sign, _)| sign == Ordering::Equal)
        .map(|(_, &at)| at)
        .collect();
    for (i, j) in piece.edges() {
        if signs[i] == Ordering::Equal || signs[j] != signs[i].reverse() {
            continue;
        }
        let (p, q) = (piece.corners[i], piece.corners[j]);
        let (a, b) = (plane.offset::<Dyadic>(p), plane.offset::<Dyadic>(q));
        // p + a / (a - b) (q - p), over the denominator a - b.
        let coordinate = |p: f64, q: f64| {
            a.mul(&Dyadic::from_f64(q))
                .sub(&b.mul(&Dyadic::from_f64(p)))
        };
        let hint = |p: f64, q: f64| (p == q).then_some(p);
        found.push(points.push_hinted(
            [coordinate(p.x, q.x), coordinate(p.y, q.y), a.sub(&b)],
            [hint(p.x, q.x), hint(p.y, q.y)],
        )?);
    }
    // The piece is convex, so what is found lies on one chord; corners on a
    // straight edge can make it more than two points.
    let Some(&first) = found.first() else {
        return Ok(None);
    };
    let (mut low, mut high) = (first, first);
    for &at in &found[1..] {
        low = earlier(points, low, at)?;
        high = later(points, high, at)?;
    }
    Ok((points.lexicographic(low, high)? == Ordering::Less).then_some([low, high]))
}
