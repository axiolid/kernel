//! The input: fields read as triangles over the plan, and the domain.

use std::collections::HashMap;

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult, Sign};
use axiolid_core::{Point2, Point3, Vec2};
use axiolid_exact::{Arith, Dyadic, Enclosed};
use axiolid_exact_arrangement::{round_ratio, ExactPoints, PointId};
use axiolid_mesh::TriMesh;
use axiolid_predicates::orient2d;
use axiolid_triangulate::{triangulate_domain, Ring};

use crate::error::HeightFieldError;

/// One plane over a convex region of the plan.
#[derive(Debug, Clone, PartialEq)]
pub struct PlanePatch {
    /// A point of the plane.
    pub origin: Point3,
    /// The rise of the plane per unit of `x` and of `y`: the height at `p` is
    /// `origin.z + gradient · (p - (origin.x, origin.y))`.
    pub gradient: Vec2,
    /// The corners of the convex region the plane is defined over, in either
    /// orientation, the first not repeated. A corner may lie on a straight
    /// edge, which it needs to where a neighbouring patch has one.
    pub region: Vec<Point2>,
}

/// A piecewise-linear height field over the plan `(x, y)`, with `z` up.
///
/// Its support is the union of its pieces; the field has no height outside.
/// Two pieces may share edges and corners but no area, and where they touch
/// their heights agree. Both are decided exactly for the triangles; see
/// [`HeightField::Planes`] for the one tolerance.
#[non_exhaustive]
#[derive(Debug, Clone, Copy)]
pub enum HeightField<'a> {
    /// The triangles of a mesh, in either orientation, none of them vertical.
    Surface(&'a TriMesh),
    /// Planes over convex regions that meet edge to edge.
    ///
    /// Each corner's height is the plane's there, rounded once. Corners of
    /// two patches at one plan position take the height of the first patch;
    /// a difference above the linear tolerance is
    /// [`HeightFieldError::Discontinuous`].
    Planes(&'a [PlanePatch]),
}

/// The part of the plan an arrangement covers: an outer ring and holes, in
/// either orientation, no first corner repeated.
#[derive(Debug, Clone, Copy)]
pub struct HeightDomain<'a> {
    /// The outer boundary.
    pub outer: &'a [Point2],
    /// The holes.
    pub holes: &'a [Vec<Point2>],
}

/// The supporting plane `n · P = c` of a triangle, with `n_z > 0`.
#[derive(Debug, Clone)]
pub(crate) struct Plane {
    pub n: [Enclosed; 3],
    pub c: Enclosed,
}

impl Plane {
    fn new([a, b, c]: [Point3; 3]) -> Self {
        let e = |p: Point3| [p.x, p.y, p.z].map(Dyadic::from_f64);
        let (a, b, c) = (e(a), e(b), e(c));
        let d = |p: &[Dyadic; 3]| [0, 1, 2].map(|k| p[k].sub(&a[k]));
        let (u, v) = (d(&b), d(&c));
        let n = [(1, 2), (2, 0), (0, 1)].map(|(i, j)| u[i].mul(&v[j]).sub(&u[j].mul(&v[i])));
        let at = n[0].mul(&a[0]).add(&n[1].mul(&a[1])).add(&n[2].mul(&a[2]));
        Self {
            n: n.map(Enclosed::new),
            c: at.into(),
        }
    }

    /// `n · P - c`: positive above the plane.
    pub(crate) fn offset<T: Arith>(&self, at: Point3) -> T {
        let term = |k: usize, x: f64| T::from_enclosed(&self.n[k]).mul(&T::from_f64(x));
        term(0, at.x)
            .add(&term(1, at.y))
            .add(&term(2, at.z))
            .sub(&T::from_enclosed(&self.c))
    }

    /// The height above the point `(x / w, y / w)`, as a ratio with a positive
    /// denominator.
    pub(crate) fn height(&self, [x, y, w]: &[Dyadic; 3]) -> [Dyadic; 2] {
        let numerator = self
            .c
            .value()
            .mul(w)
            .sub(&self.n[0].value().mul(x))
            .sub(&self.n[1].value().mul(y));
        [numerator, self.n[2].value().mul(w)]
    }
}

/// One flat convex piece of a field, counter-clockwise in the plan.
#[derive(Debug, Clone)]
pub(crate) struct Piece {
    pub field: usize,
    /// The triangle of the mesh or the patch it comes from.
    pub source: u32,
    pub corners: Vec<Point3>,
    /// The plan points of the corners.
    pub at: Vec<PointId>,
    pub plane: Plane,
}

impl Piece {
    pub(crate) fn bounds(&self) -> (Point3, Point3) {
        let first = self.corners[0];
        self.corners
            .iter()
            .fold((first, first), |(min, max), &p| (min.min(p), max.max(p)))
    }

    /// Each edge, as indices of its corners.
    pub(crate) fn edges(&self) -> impl Iterator<Item = (usize, usize)> {
        let count = self.corners.len();
        (0..count).map(move |k| (k, (k + 1) % count))
    }
}

/// The input as pieces over shared plan points.
pub(crate) struct Prepared {
    pub points: ExactPoints,
    pub pieces: Vec<Piece>,
    /// The boundary edges of the domain.
    pub rim: Vec<[PointId; 2]>,
    /// The domain as counter-clockwise triangles; `None` without a domain.
    pub mask: Option<Vec<[Point2; 3]>>,
    /// The largest height a patch corner was moved by to meet its neighbour.
    pub welded: f64,
}

/// The plan points, one per position.
#[derive(Default)]
struct Plan {
    points: ExactPoints,
    known: HashMap<[u64; 2], PointId>,
}

impl Plan {
    fn at(&mut self, p: Point2) -> GeomResult<PointId> {
        // `-0.0` and `0.0` are one position.
        let p = Point2::new(p.x + 0.0, p.y + 0.0);
        if let Some(&known) = self.known.get(&[p.x.to_bits(), p.y.to_bits()]) {
            return Ok(known);
        }
        let point = self.points.push_flat(p)?;
        self.known.insert([p.x.to_bits(), p.y.to_bits()], point);
        Ok(point)
    }
}

fn plan(p: Point3) -> Point2 {
    Point2::new(p.x, p.y)
}

/// Read every field and the domain.
pub(crate) fn prepare(
    fields: &[HeightField<'_>],
    domain: Option<HeightDomain<'_>>,
    max_triangles: usize,
    options: &ExecutionOptions,
) -> Result<Prepared, HeightFieldError> {
    if fields.is_empty() {
        return Err(HeightFieldError::NoField);
    }
    let mut store = Plan::default();
    let mut pieces = Vec::new();
    let mut read = 0usize;
    let mut welded = 0.0f64;
    for (field, input) in fields.iter().enumerate() {
        options.check_cancelled()?;
        let count = match input {
            HeightField::Surface(mesh) => mesh.triangle_count(),
            // A patch of `n` corners is `n - 2` triangles.
            HeightField::Planes(patches) => patches
                .iter()
                .map(|patch| patch.region.len().saturating_sub(2))
                .sum(),
        };
        read = read.saturating_add(count);
        if read > max_triangles {
            return Err(HeightFieldError::from(GeomError::BudgetExceeded {
                resource: "height-field triangles",
            }));
        }
        match input {
            HeightField::Surface(mesh) => {
                for (source, corners) in mesh.indices.chunks(3).enumerate() {
                    let source = u32::try_from(source)
                        .map_err(|_| GeomError::BudgetExceeded { resource: "memory" })?;
                    let corners = <[u32; 3]>::try_from(corners).map_err(|_| {
                        invalid(field, "the mesh's indices are not a list of triangles")
                    })?;
                    let mut at = [Point3::ZERO; 3];
                    for (at, corner) in at.iter_mut().zip(corners) {
                        *at = *mesh
                            .positions
                            .get(corner as usize)
                            .ok_or_else(|| invalid(field, "a triangle's corner is out of range"))?;
                    }
                    pieces.push(triangle(field, source, at, &mut store)?);
                }
            }
            HeightField::Planes(patches) => {
                patch_pieces(
                    field,
                    patches,
                    options,
                    &mut store,
                    &mut welded,
                    &mut pieces,
                )?;
            }
        }
    }
    let mut rim = Vec::new();
    let mask = match domain {
        None => None,
        Some(domain) => Some(mask(domain, &mut store, &mut rim)?),
    };
    Ok(Prepared {
        points: store.points,
        pieces,
        rim,
        mask,
        welded,
    })
}

pub(crate) fn invalid(field: usize, reason: &str) -> HeightFieldError {
    HeightFieldError::InvalidField {
        field,
        reason: reason.to_owned(),
    }
}

fn triangle(
    field: usize,
    source: u32,
    [a, b, c]: [Point3; 3],
    store: &mut Plan,
) -> Result<Piece, HeightFieldError> {
    if ![a, b, c].iter().all(|p| p.is_finite()) {
        return Err(invalid(field, "a height is not finite"));
    }
    let corners = match orient2d(plan(a), plan(b), plan(c)).sign() {
        Some(Sign::Positive) => [a, b, c],
        Some(Sign::Negative) => [a, c, b],
        _ => {
            return Err(HeightFieldError::Vertical {
                field,
                triangle: source,
            })
        }
    };
    let mut at = Vec::with_capacity(3);
    for corner in corners {
        at.push(store.at(plan(corner))?);
    }
    Ok(Piece {
        field,
        source,
        corners: corners.to_vec(),
        at,
        plane: Plane::new(corners),
    })
}

/// `value` rounded once.
fn rounded(value: &Dyadic) -> GeomResult<f64> {
    round_ratio(value, &Dyadic::from_f64(1.0))
        .ok_or_else(|| GeomError::Degenerate("a height is beyond the finite range".into()))
}

/// The patches of a field, their corners at one plan position at one height.
/// A patch whose corners are exactly flat is one piece; rounding its corner
/// heights usually bends it by an ulp, and then it is triangles.
fn patch_pieces(
    field: usize,
    patches: &[PlanePatch],
    options: &ExecutionOptions,
    store: &mut Plan,
    welded: &mut f64,
    out: &mut Vec<Piece>,
) -> Result<(), HeightFieldError> {
    let tolerance = options.tolerance().linear();
    let mut heights: HashMap<[u64; 2], f64> = HashMap::new();
    for (index, patch) in patches.iter().enumerate() {
        let source =
            u32::try_from(index).map_err(|_| GeomError::BudgetExceeded { resource: "memory" })?;
        let finite = patch.origin.is_finite()
            && patch.gradient.is_finite()
            && patch.region.iter().all(|p| p.is_finite());
        if !finite {
            return Err(invalid(field, "a plane patch is not finite"));
        }
        let region = convex(&patch.region).ok_or(HeightFieldError::PatchNotConvex {
            field,
            patch: index,
        })?;
        let d = Dyadic::from_f64;
        let mut corners = Vec::with_capacity(region.len());
        for p in region {
            let rise = |g: f64, x: f64, o: f64| d(g).mul(&d(x).sub(&d(o)));
            let exact = d(patch.origin.z)
                .add(&rise(patch.gradient.x, p.x, patch.origin.x))
                .add(&rise(patch.gradient.y, p.y, patch.origin.y));
            let own = rounded(&exact)?;
            let key = [(p.x + 0.0).to_bits(), (p.y + 0.0).to_bits()];
            let z = *heights.entry(key).or_insert(own);
            let step = (z - own).abs();
            if step > tolerance {
                return Err(HeightFieldError::Discontinuous { field, at: p, step });
            }
            *welded = welded.max(step);
            corners.push(Point3::new(p.x, p.y, z));
        }
        let flat: Vec<Point2> = corners.iter().copied().map(plan).collect();
        let ring = [Ring::outer((0..flat.len() as u32).collect::<Vec<_>>())];
        let filled = triangulate_domain(&flat, &[], &ring)
            .map_err(|error| invalid(field, &error.to_string()))?;
        let triangles: Vec<[Point3; 3]> = filled
            .triangles()
            .as_chunks::<3>()
            .0
            .iter()
            .map(|corner| corner.map(|k| corners[k as usize]))
            .collect();
        let whole = triangle(field, source, triangles[0], store)?;
        let is_flat = corners
            .iter()
            .all(|&p| whole.plane.offset::<Dyadic>(p).sign() == Some(Sign::Zero));
        if is_flat {
            let at = flat
                .into_iter()
                .map(|p| store.at(p))
                .collect::<GeomResult<Vec<_>>>()?;
            out.push(Piece {
                corners,
                at,
                ..whole
            });
        } else {
            for corners in triangles {
                out.push(triangle(field, source, corners, store)?);
            }
        }
    }
    Ok(())
}

/// The region counter-clockwise when it is convex, or `None`. Corners on a
/// straight edge are allowed: they are where neighbours meet it.
fn convex(region: &[Point2]) -> Option<Vec<Point2>> {
    let count = region.len();
    if count < 3 {
        return None;
    }
    // Every corner on one side of every edge: a ring that does so and turns
    // one way winds once.
    let mut sense = Sign::Zero;
    for k in 0..count {
        let (a, b) = (region[k], region[(k + 1) % count]);
        if a == b {
            return None;
        }
        for &p in region {
            let side = orient2d(a, b, p).sign()?;
            if side == Sign::Zero {
                continue;
            }
            if sense == Sign::Zero {
                sense = side;
            } else if side != sense {
                return None;
            }
        }
    }
    let mut out = region.to_vec();
    match sense {
        Sign::Positive => {}
        Sign::Negative => out.reverse(),
        _ => return None,
    }
    Some(out)
}

/// The domain as triangles, its ring edges added to `rim`.
fn mask(
    domain: HeightDomain<'_>,
    store: &mut Plan,
    rim: &mut Vec<[PointId; 2]>,
) -> Result<Vec<[Point2; 3]>, HeightFieldError> {
    let mut positions: Vec<Point2> = Vec::new();
    let mut rings = Vec::new();
    let all = std::iter::once((domain.outer, true))
        .chain(domain.holes.iter().map(|hole| (hole.as_slice(), false)));
    for (ring, outer) in all {
        let first = positions.len() as u32;
        positions.extend_from_slice(ring);
        let vertices: Vec<u32> = (first..positions.len() as u32).collect();
        rings.push(if outer {
            Ring::outer(vertices)
        } else {
            Ring::hole(vertices)
        });
        for k in 0..ring.len() {
            if !(ring[k].is_finite() && ring[(k + 1) % ring.len()].is_finite()) {
                return Err(HeightFieldError::InvalidDomain {
                    reason: "a corner is not finite".into(),
                });
            }
            rim.push([store.at(ring[k])?, store.at(ring[(k + 1) % ring.len()])?]);
        }
    }
    let filled = triangulate_domain(&positions, &[], &rings).map_err(|error| {
        HeightFieldError::InvalidDomain {
            reason: error.to_string(),
        }
    })?;
    Ok(filled
        .triangles()
        .as_chunks::<3>()
        .0
        .iter()
        .map(|corners| corners.map(|k| positions[k as usize]))
        .collect())
}
