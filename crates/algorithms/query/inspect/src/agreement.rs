//! Whether a mesh is the boolean of other meshes, up to a distance from their
//! surfaces (#513).
//!
//! # What is shown
//!
//! [`boolean_agreement`] shows that every point where a result mesh and the
//! boolean of its operand meshes disagree lies near an operand's surface, and
//! says how near. It looks at the result alone, not at how it was made: a
//! boolean that dropped a shell, kept a strip or read two faces as one is found,
//! whoever cut it.
//!
//! It is not a distance between surfaces. Two surfaces can lie close together
//! and bound very different bodies; this is about the bodies.
//!
//! # How
//!
//! Every triangle `T` of an operand gets a *prism*: the intersection of a few
//! half-spaces, each pushed out by `reach`, that holds every point within
//! `reach` of `T`. Outside all prisms no operand has a surface, so whether a
//! point is in the boolean cannot change along a path there. The space around
//! the meshes is halved into boxes until few triangles are near one; each box
//! less its prisms is cut into convex pieces, and for each piece
//!
//! - no triangle of the result may enter it, so the result does not change in it
//!   either, and
//! - the two must agree at one point of it.
//!
//! The pieces and the prisms cover the box, so the bodies can disagree only in a
//! prism. A prism's farthest corner from its triangle bounds the distance: at
//! most `sqrt(3) reach` for a triangle that is not a sliver, and measured, not
//! assumed.
//!
//! *Flat areas.* However many triangles an operand cuts a plane into, away from
//! their rim they cover it. Take the triangles near a box and let them all lie in
//! one plane, each operand's all facing the same way. An edge there is run as
//! often one way as the other, for the mesh closes, so it has a triangle on either
//! side and is no rim. (A fin without thickness, whose two sides lie on each other,
//! has a rim: its sides face opposite ways.) So an operand with one triangle over a
//! point of the plane in the box covers the plane there. The slab about the plane
//! then stands for all their prisms, and the pieces are the box's parts on its two
//! sides.
//!
//! *Triangles the result kept.* Away from the cut a result has an operand's own
//! triangles, corner for corner. In a box where all of its triangles are one
//! operand's, that operand has no other there, and the boolean depends on none of
//! the other operands that have a surface there, both winding numbers change
//! together along any way through the box, or against each other where the triangles
//! are turned round. So the bodies agree in all of it, prisms included, as soon as
//! the operator says at the box's point what the result does, for either side of
//! the operand's surface (#563). Here an operand's inside is where it winds round a
//! point at all: that it winds once is only looked at where a box is cut into
//! pieces.
//!
//! Which side of each surface a point is on is carried from box to box: along a
//! segment inside a box only the triangles that meet the box can be crossed, and
//! each crossing is decided by exact orientation signs.
//!
//! # Rounding
//!
//! Coordinates are taken relative to the middle of the meshes. Pieces overlap by
//! a margin far above the rounding of cutting them, so none is lost between two,
//! and reach far less into the prisms than the triangles lie inside them. The
//! margin and the rounding are part of the distance returned; a `reach` too
//! small to leave room for them is refused.

use std::collections::HashMap;

use axiolid_core::{BooleanOperator, Point3, Scalar, Vec3};
use axiolid_guarantees::{Certified, Sign};
use axiolid_mesh::TriMesh;
use axiolid_predicates::orient3d;

/// A boolean over meshes, as [`boolean_agreement`] reads it.
#[derive(Debug, Clone)]
pub enum BooleanOperand<'a> {
    /// The body a closed, outward-wound mesh bounds.
    Solid(&'a TriMesh),
    /// The side of a plane its normal points away from.
    HalfSpace {
        /// A point of the plane.
        point: Point3,
        /// The plane's normal, out of the body; of any length but zero.
        outward: Vec3,
    },
    /// A boolean of two others.
    Boolean {
        /// The operator.
        operator: BooleanOperator,
        /// The left operand.
        left: Box<Self>,
        /// The right operand.
        right: Box<Self>,
    },
}

/// Why a mesh could not be shown to be the boolean of others.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum AgreementError {
    /// The reach is not finite and positive, a plane has no normal, or an
    /// operator is not one of the four this reads.
    #[error("the reach must be finite and positive, a half-space needs a normal and an operator a meaning")]
    InvalidInput,
    /// A mesh has a coordinate that is not finite or an index out of range.
    #[error("a mesh has a coordinate that is not finite or an index out of range")]
    InvalidMesh,
    /// The reach is within the rounding of the meshes' extent.
    #[error("the reach is within the rounding of the meshes' extent")]
    ReachTooSmall,
    /// The mesh does not close: some directed edge has no opposite.
    #[error("a mesh does not close")]
    Open,
    /// An operand's surface winds round a point more than once, or backwards,
    /// where the result does not have its triangles.
    #[error("an operand is not the boundary of a body")]
    NotABody,
    /// The boolean has no end, as the union with a half-space has none.
    #[error("the boolean of the operands is unbounded")]
    Unbounded,
    /// The result has a surface at this point, away from every operand's.
    #[error("the result has a surface away from its operands' at {at:?}")]
    Stray {
        /// A point of the surface.
        at: Point3,
    },
    /// The result and the boolean disagree about this point, away from every
    /// operand's surface.
    #[error("the result and the boolean of its operands disagree at {at:?}")]
    Differs {
        /// The point.
        at: Point3,
    },
    /// No verdict within the work allowed.
    #[error("the comparison takes more than the work allowed")]
    WorkLimit,
    /// No point of a piece had a decided position against every surface.
    #[error("a point's side of a surface could not be decided")]
    Undecided,
}

/// Triangles a box may meet before it is cut into pieces rather than halved.
const FEW: usize = 10;
/// How far the corners of triangles near a box may be off one plane, in reaches,
/// for it to be a flat area.
const FLAT: Scalar = 0.01;
/// Half the height of a flat area's slab, in reaches: every point of it is
/// within this and `FLAT` of a triangle of the area.
const SLAB: Scalar = 1.05;
/// Pieces of one box before it is halved instead.
const MANY_PIECES: usize = 200;
/// Boxes and pieces examined before giving up.
const WORK: usize = 6_000_000;
/// The rounding of positions within the extent, in machine epsilons: what
/// cutting a convex piece by a plane is allowed to be off by, with room.
const MARGIN: Scalar = 256.0;

/// Shows that `result` is the boolean `operands` states except near the
/// operands' surfaces, and returns how near: every point in one and not in the
/// other lies within the returned distance, at least `reach` and about
/// `sqrt(3) reach`, of a surface of an operand.
///
/// # Errors
///
/// [`AgreementError::Differs`] where they disagree further away, with a point of
/// disagreement; [`AgreementError::Stray`] where the result has a surface
/// further away, which is a disagreement unless the result has a second one
/// there that cancels it (two shells sharing an inner face). The other
/// [`AgreementError`]s where the input states no such question or no verdict was
/// reached: they say nothing about the result.
pub fn boolean_agreement(
    result: &TriMesh,
    operands: &BooleanOperand<'_>,
    reach: Scalar,
) -> Result<Scalar, AgreementError> {
    if !(reach.is_finite() && reach > 0.0) {
        return Err(AgreementError::InvalidInput);
    }
    let mut bodies = Vec::new();
    let expression = Expression::of(operands, &mut bodies)?;
    let mut bounds: Option<(Point3, Point3)> = None;
    for mesh in core::iter::once(result).chain(bodies.iter().filter_map(|b| match b {
        Body::Mesh(mesh) => Some(*mesh),
        Body::HalfSpace(..) => None,
    })) {
        check_mesh(mesh)?;
        for &p in &mesh.positions {
            let (lo, hi) = bounds.get_or_insert((p, p));
            (*lo, *hi) = (lo.min(p), hi.max(p));
        }
    }
    // Beyond the meshes only half-spaces have a say.
    if expression.beyond(&bodies)[1] {
        return Err(AgreementError::Unbounded);
    }
    let Some((lo, hi)) = bounds else {
        return Ok(0.0);
    };
    let middle = 0.5 * (lo + hi);
    let extent = (hi - lo).max_element() + 16.0 * reach;
    let margin = MARGIN * Scalar::EPSILON * extent;
    if margin.is_nan() || reach < 1e3 * margin {
        return Err(AgreementError::ReachTooSmall);
    }
    let half = 0.5 * (hi - lo) + Vec3::splat(8.0 * reach);
    let mut faces = Vec::new();
    for (owner, body) in bodies.iter().enumerate() {
        match body {
            Body::Mesh(mesh) => {
                faces.extend(
                    triangles(mesh, middle).map(|corners| Face::triangle(owner, corners, reach)),
                );
            }
            Body::HalfSpace(point, outward) => {
                let length = outward.length();
                if !(length.is_finite() && length > 0.0 && point.is_finite()) {
                    return Err(AgreementError::InvalidInput);
                }
                let normal = *outward / length;
                let at = normal.dot(*point - middle);
                faces.push(Face::plane(owner, normal, at, reach));
            }
        }
    }
    let distance = faces
        .iter()
        .map(|f| f.spread)
        .fold((SLAB + FLAT) * reach, Scalar::max);
    let result: Vec<[Point3; 3]> = triangles(result, middle).collect();
    let (twins, kept) = twins(&result, &faces);
    let mut search = Search {
        expression,
        faces,
        planes: bodies
            .iter()
            .map(|body| match body {
                Body::Mesh(_) => None,
                Body::HalfSpace(point, outward) => Some((*point - middle, *outward)),
            })
            .collect(),
        result,
        twins,
        kept,
        reach,
        distance,
        margin,
        middle,
        work: 0,
    };
    search.run(half)?;
    // Taking a coordinate relative to the middle, and the pieces' overlap.
    Ok(distance + 4.0 * margin)
}

/// Finite coordinates, indices in range, and every directed edge, by position,
/// run as often as its opposite: what makes a winding number the same along
/// every path.
fn check_mesh(mesh: &TriMesh) -> Result<(), AgreementError> {
    if !mesh.indices.len().is_multiple_of(3)
        || mesh.positions.iter().any(|p| !p.is_finite())
        || mesh
            .indices
            .iter()
            .any(|&i| i as usize >= mesh.positions.len())
    {
        return Err(AgreementError::InvalidMesh);
    }
    // Zero has two signs and one place.
    let key = |i: u32| {
        let p = mesh.positions[i as usize];
        [p.x, p.y, p.z].map(|x| (x + 0.0).to_bits())
    };
    let mut net: HashMap<[[u64; 3]; 2], i64> = HashMap::new();
    for t in mesh.indices.as_chunks::<3>().0 {
        let [a, b, c] = t.map(key);
        for (from, to) in [(a, b), (b, c), (c, a)] {
            match from.cmp(&to) {
                core::cmp::Ordering::Less => *net.entry([from, to]).or_default() += 1,
                core::cmp::Ordering::Greater => *net.entry([to, from]).or_default() -= 1,
                core::cmp::Ordering::Equal => {}
            }
        }
    }
    if net.values().any(|&n| n != 0) {
        return Err(AgreementError::Open);
    }
    Ok(())
}

fn triangles(mesh: &TriMesh, middle: Point3) -> impl Iterator<Item = [Point3; 3]> + '_ {
    mesh.indices
        .as_chunks::<3>()
        .0
        .iter()
        .map(move |t| t.map(|i| mesh.positions[i as usize] - middle))
}

/// Per triangle of `result` the operand's face with the same corners, one each,
/// and whether it is wound the same way; and per face whether it has one.
fn twins(result: &[[Point3; 3]], faces: &[Face]) -> (Vec<Option<(u32, bool)>>, Vec<bool>) {
    let bits = |p: Point3| [p.x, p.y, p.z].map(|x| (x + 0.0).to_bits());
    // From its least corner on, so that where a triangle starts does not matter.
    let key = |[a, b, c]: [Point3; 3]| {
        let k = [bits(a), bits(b), bits(c)];
        let least = (0..3).min_by_key(|&i| k[i]).unwrap_or(0);
        [k[least], k[(least + 1) % 3], k[(least + 2) % 3]]
    };
    let mut known: HashMap<[[u64; 3]; 3], Vec<u32>> = HashMap::new();
    for (f, face) in faces.iter().enumerate() {
        if let Some(corners) = face.corners {
            known.entry(key(corners)).or_default().push(f as u32);
        }
    }
    let mut kept = vec![false; faces.len()];
    let mut take = |key: &[[u64; 3]; 3]| {
        let face = known.get_mut(key)?.pop()?;
        kept[face as usize] = true;
        Some(face)
    };
    let twins = result
        .iter()
        .map(|&[a, b, c]| {
            take(&key([a, b, c]))
                .map(|f| (f, true))
                .or_else(|| take(&key([a, c, b])).map(|f| (f, false)))
        })
        .collect();
    (twins, kept)
}

enum Body<'a> {
    Mesh(&'a TriMesh),
    HalfSpace(Point3, Vec3),
}

/// The boolean over the bodies' numbers; an operator is what it says for a point
/// `[in neither, in the right only, in the left only, in both]`.
#[derive(Debug)]
enum Expression {
    Body(usize),
    Boolean([bool; 4], Box<Self>, Box<Self>),
}

impl Expression {
    fn of<'a>(
        operand: &BooleanOperand<'a>,
        bodies: &mut Vec<Body<'a>>,
    ) -> Result<Self, AgreementError> {
        match operand {
            BooleanOperand::Solid(mesh) => bodies.push(Body::Mesh(mesh)),
            BooleanOperand::HalfSpace { point, outward } => {
                bodies.push(Body::HalfSpace(*point, *outward));
            }
            BooleanOperand::Boolean {
                operator,
                left,
                right,
            } => {
                let table = match operator {
                    BooleanOperator::Union => [false, true, true, true],
                    BooleanOperator::Intersection => [false, false, false, true],
                    BooleanOperator::Difference => [false, false, true, false],
                    BooleanOperator::SymmetricDifference => [false, true, true, false],
                    _ => return Err(AgreementError::InvalidInput),
                };
                let left = Box::new(Self::of(left, bodies)?);
                let right = Box::new(Self::of(right, bodies)?);
                return Ok(Self::Boolean(table, left, right));
            }
        }
        Ok(Self::Body(bodies.len() - 1))
    }

    fn holds(&self, inside: &[bool]) -> bool {
        match self {
            Self::Body(body) => inside[*body],
            Self::Boolean(table, left, right) => {
                table[2 * usize::from(left.holds(inside)) + usize::from(right.holds(inside))]
            }
        }
    }

    /// Whether some point beyond every mesh can be outside, and inside: a
    /// half-space's can be either.
    fn beyond(&self, bodies: &[Body<'_>]) -> [bool; 2] {
        match self {
            Self::Body(body) => [true, matches!(bodies[*body], Body::HalfSpace(..))],
            Self::Boolean(table, left, right) => {
                let (a, b) = (left.beyond(bodies), right.beyond(bodies));
                let mut can = [false; 2];
                for (k, &value) in table.iter().enumerate() {
                    can[usize::from(value)] |= a[k / 2] && b[k % 2];
                }
                can
            }
        }
    }
}

/// The half-space `normal . x <= offset`.
#[derive(Debug, Clone, Copy)]
struct Plane {
    normal: Vec3,
    offset: Scalar,
}

impl Plane {
    fn over(self, p: Point3) -> Scalar {
        self.normal.dot(p) - self.offset
    }

    /// How far the box round `centre` reaches out of the half-space at least.
    fn least_over(self, centre: Point3, half: Vec3) -> Scalar {
        self.over(centre) - self.normal.abs().dot(half)
    }

    fn most_over(self, centre: Point3, half: Vec3) -> Scalar {
        self.over(centre) + self.normal.abs().dot(half)
    }
}

/// An operand's triangle, or a half-space's plane, with its prism.
#[derive(Debug)]
struct Face {
    owner: usize,
    /// `None` for a plane.
    corners: Option<[Point3; 3]>,
    /// The unit normal; `None` for a triangle too thin to have one.
    normal: Option<Vec3>,
    prism: Vec<Plane>,
    /// How far the prism reaches from the face at most.
    spread: Scalar,
}

impl Face {
    fn plane(owner: usize, normal: Vec3, at: Scalar, reach: Scalar) -> Self {
        Self {
            owner,
            corners: None,
            normal: Some(normal),
            prism: vec![
                Plane {
                    normal,
                    offset: at + reach,
                },
                Plane {
                    normal: -normal,
                    offset: reach - at,
                },
            ],
            spread: reach,
        }
    }

    /// The prism of a triangle: both sides of its plane, its edges pushed out,
    /// and its corners bevelled so that a sharp one does not run far out. Each
    /// half-space is put `reach` beyond the corner farthest along its normal, so
    /// it holds every point within `reach` whatever the normal is.
    fn triangle(owner: usize, corners: [Point3; 3], reach: Scalar) -> Self {
        let [a, b, c] = corners;
        let edges = [b - a, c - b, a - c];
        let longest = edges.into_iter().fold(Vec3::ZERO, |m, e| {
            if e.length_squared() > m.length_squared() {
                e
            } else {
                m
            }
        });
        // A triangle with a height worth the name; else a box along its longest
        // side.
        let normal = Some(edges[0].cross(-edges[2]))
            .filter(|n| n.length() > 1e-6 * longest.length_squared())
            .and_then(Vec3::try_normalize);
        let mut directions = Vec::with_capacity(8);
        if let Some(normal) = normal {
            let sides = edges.map(|e| e.cross(normal).normalize());
            directions.extend([normal, -normal]);
            directions.extend(sides);
            directions.extend(
                [(2, 0), (0, 1), (1, 2)]
                    .map(|(i, j): (usize, usize)| (sides[i] + sides[j]).try_normalize())
                    .into_iter()
                    .flatten(),
            );
        } else {
            let along = longest.try_normalize().unwrap_or(Vec3::X);
            let across = along.any_orthonormal_vector();
            for d in [along, across, along.cross(across)] {
                directions.extend([d, -d]);
            }
        }
        let prism: Vec<Plane> = directions
            .into_iter()
            .map(|normal| Plane {
                normal,
                offset: corners
                    .iter()
                    .map(|p| normal.dot(*p))
                    .fold(Scalar::NEG_INFINITY, Scalar::max)
                    + reach,
            })
            .collect();
        // Distance from a triangle is convex: the prism's farthest point is one
        // of its corners. A corner cut far off (a sliver's) shows here.
        let middle = (a + b + c) / 3.0;
        let mut solid = Piece::cube(middle, Vec3::splat(4.0 * (longest.length() + 8.0 * reach)));
        for plane in &prism {
            solid.cut(*plane);
        }
        let spread = solid
            .corners()
            .map(|p| to_triangle(p, corners))
            .fold(reach, Scalar::max);
        Self {
            owner,
            corners: Some(corners),
            normal,
            prism,
            spread,
        }
    }

    /// Whether the box round `centre` may meet the prism.
    fn meets(&self, centre: Point3, half: Vec3) -> bool {
        self.prism
            .iter()
            .all(|plane| plane.least_over(centre, half) <= 0.0)
    }

    /// Whether the prism holds the whole box.
    fn holds(&self, centre: Point3, half: Vec3) -> bool {
        self.prism
            .iter()
            .all(|plane| plane.most_over(centre, half) <= 0.0)
    }
}

/// The distance from `p` to a triangle.
fn to_triangle(p: Point3, [a, b, c]: [Point3; 3]) -> Scalar {
    let normal = (b - a).cross(c - a);
    let inside = [(a, b), (b, c), (c, a)]
        .into_iter()
        .all(|(u, v)| (v - u).cross(p - u).dot(normal) >= 0.0);
    if inside && normal.length_squared() > 0.0 {
        return ((p - a).dot(normal) / normal.length()).abs();
    }
    [(a, b), (b, c), (c, a)]
        .into_iter()
        .map(|(u, v)| {
            let uv = v - u;
            let length = uv.length_squared();
            let t = if length > 0.0 {
                ((p - u).dot(uv) / length).clamp(0.0, 1.0)
            } else {
                0.0
            };
            p.distance(u + uv * t)
        })
        .fold(Scalar::INFINITY, Scalar::min)
}

/// A convex polyhedron: its planes and its faces' corners, face after face.
#[derive(Debug, Clone)]
struct Piece {
    planes: Vec<Plane>,
    corners: Vec<Point3>,
    /// Where each face's corners end.
    ends: Vec<usize>,
}

impl Piece {
    fn cube(centre: Point3, half: Vec3) -> Self {
        let corner = |x: Scalar, y: Scalar, z: Scalar| centre + half * Vec3::new(x, y, z);
        let mut planes = Vec::with_capacity(6);
        let mut corners = Vec::with_capacity(24);
        let mut ends = Vec::with_capacity(6);
        for axis in 0..3 {
            for sign in [-1.0, 1.0] {
                let mut normal = Vec3::ZERO;
                normal[axis] = sign;
                planes.push(Plane {
                    normal,
                    offset: sign * centre[axis] + half[axis],
                });
                corners.extend([(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)].map(
                    |(u, v)| match axis {
                        0 => corner(sign, u, v),
                        1 => corner(u, sign, v),
                        _ => corner(u, v, sign),
                    },
                ));
                ends.push(corners.len());
            }
        }
        Self {
            planes,
            corners,
            ends,
        }
    }

    fn corners(&self) -> impl Iterator<Item = Point3> + '_ {
        self.corners.iter().copied()
    }

    /// Whether all of it lies in the half-space.
    fn within(&self, plane: Plane) -> bool {
        self.corners.iter().all(|p| plane.over(*p) <= 0.0)
    }

    /// Keep what lies in the half-space; `false` when nothing does.
    fn cut(&mut self, plane: Plane) -> bool {
        if self.within(plane) {
            return !self.ends.is_empty();
        }
        match self.part(plane) {
            Some(part) => {
                *self = part;
                true
            }
            None => false,
        }
    }

    /// What lies in a half-space; `None` when nothing does.
    fn part(&self, plane: Plane) -> Option<Self> {
        let mut corners = Vec::with_capacity(self.corners.len() + 12);
        let mut ends = Vec::with_capacity(self.ends.len() + 1);
        let mut rim: Vec<Point3> = Vec::with_capacity(16);
        let mut start = 0;
        for &end in &self.ends {
            let kept = corners.len();
            cut_polygon(&self.corners[start..end], plane, &mut corners, &mut rim);
            if corners.len() < kept + 3 {
                corners.truncate(kept);
            } else {
                ends.push(corners.len());
            }
            start = end;
        }
        if ends.is_empty() {
            return None;
        }
        // The new face: the cut points in order round their middle.
        if rim.len() >= 3 {
            let middle = rim.iter().copied().sum::<Vec3>() / rim.len() as Scalar;
            let u = plane.normal.any_orthonormal_vector();
            let v = plane.normal.cross(u);
            let mut turned: Vec<(Scalar, Point3)> = rim
                .iter()
                .map(|&p| {
                    let d = p - middle;
                    (turn(d.dot(u), d.dot(v)), p)
                })
                .collect();
            turned.sort_by(|p, q| p.0.total_cmp(&q.0));
            turned.dedup_by(|p, q| p.1 == q.1);
            corners.extend(turned.iter().map(|t| t.1));
            ends.push(corners.len());
        }
        let mut planes = Vec::with_capacity(self.planes.len() + 1);
        planes.extend_from_slice(&self.planes);
        planes.push(plane);
        Some(Self {
            planes,
            corners,
            ends,
        })
    }
}

/// A measure of the direction `(x, y)` that grows as its angle does, over one turn.
fn turn(x: Scalar, y: Scalar) -> Scalar {
    let along = y / (x.abs() + y.abs());
    if x >= 0.0 {
        along
    } else if y >= 0.0 {
        2.0 - along
    } else {
        -2.0 - along
    }
}

/// Adds the part of a convex polygon in a half-space to `kept`; the points cut on its
/// boundary also go to `rim`.
fn cut_polygon(face: &[Point3], plane: Plane, kept: &mut Vec<Point3>, rim: &mut Vec<Point3>) {
    let Some(&first) = face.first() else {
        return;
    };
    let start = plane.over(first);
    let (mut p, mut dp) = (first, start);
    for i in 1..=face.len() {
        let (q, dq) = match face.get(i) {
            Some(&q) => (q, plane.over(q)),
            None => (first, start),
        };
        if dp <= 0.0 {
            kept.push(p);
            if dp == 0.0 {
                rim.push(p);
            }
        }
        if (dp < 0.0 && dq > 0.0) || (dp > 0.0 && dq < 0.0) {
            // From the inside end, whichever way the face runs: the face on the
            // other side of the edge finds the same point to the bit.
            let at = if dp < 0.0 {
                p + (q - p) * (dp / (dp - dq))
            } else {
                q + (p - q) * (dq / (dq - dp))
            };
            kept.push(at);
            rim.push(at);
        }
        (p, dp) = (q, dq);
    }
}

/// A box still to be judged.
struct Cell {
    centre: Point3,
    half: Vec3,
    /// The operands' faces and the result's triangles that may meet it, or come
    /// within [`Search::round`] of it.
    faces: Vec<u32>,
    result: Vec<u32>,
    /// A point of it on no surface.
    anchor: Anchor,
}

/// A point with its winding number about each body, and about the result.
#[derive(Debug, Clone)]
struct Anchor {
    at: Point3,
    bodies: Vec<i32>,
    result: i32,
}

struct Search {
    expression: Expression,
    faces: Vec<Face>,
    /// The half-spaces: a point of the plane and the outward normal.
    planes: Vec<Option<(Point3, Vec3)>>,
    result: Vec<[Point3; 3]>,
    /// Per triangle of the result, the operand's that is the same one, and
    /// whether it is wound the same way.
    twins: Vec<Option<(u32, bool)>>,
    /// Per operand's face, whether the result has it.
    kept: Vec<bool>,
    reach: Scalar,
    /// The distance to be shown.
    distance: Scalar,
    margin: Scalar,
    middle: Point3,
    work: usize,
}

impl Search {
    fn run(&mut self, half: Vec3) -> Result<(), AgreementError> {
        // A corner of the whole box is outside every mesh.
        let mut stack = vec![Cell {
            centre: Point3::ZERO,
            half,
            faces: (0..self.faces.len() as u32).collect(),
            result: (0..self.result.len() as u32).collect(),
            anchor: Anchor {
                at: half,
                bodies: vec![0; self.planes.len()],
                result: 0,
            },
        }];
        while let Some(cell) = stack.pop() {
            self.step(1)?;
            // In one prism, or near enough to one triangle, is what the distance
            // allows. The second settles the boxes round a corner where many
            // triangles meet.
            let round = cell.half.length();
            if cell.faces.iter().any(|&f| {
                let face = &self.faces[f as usize];
                face.holds(cell.centre, cell.half)
                    || (round < self.distance
                        && face.corners.is_some_and(|corners| {
                            to_triangle(cell.centre, corners) + round <= self.distance
                        }))
            }) {
                continue;
            }
            if self.settled(&cell) {
                continue;
            }
            if let Some(plane) = self.flat(&cell) {
                self.sides(&cell, plane)?;
                continue;
            }
            // Smaller than a prism a box is in one or beside it: no use halving.
            let small = cell.half.max_element() < 0.125 * self.reach;
            let meeting: Vec<u32> = cell
                .faces
                .iter()
                .copied()
                .filter(|&f| self.faces[f as usize].meets(cell.centre, cell.half))
                .collect();
            if (meeting.len() <= FEW || small) && self.pieces(&cell, &meeting, small)? {
                continue;
            }
            self.halve(&cell, &mut stack)?;
        }
        Ok(())
    }

    fn step(&mut self, units: usize) -> Result<(), AgreementError> {
        self.work += units;
        if self.work > WORK {
            return Err(AgreementError::WorkLimit);
        }
        Ok(())
    }

    fn halve(&mut self, cell: &Cell, stack: &mut Vec<Cell>) -> Result<(), AgreementError> {
        // Across the triangles, not along them: a tall wall of narrow strips is
        // cut into tall boxes. The cut that leaves the fewest in both halves
        // together; where none is better, the longest side goes.
        let meeting = |axis: usize| {
            let mut half = cell.half;
            half[axis] *= 0.5;
            [1.0, -1.0]
                .map(|sign| {
                    let mut centre = cell.centre;
                    centre[axis] += sign * half[axis];
                    cell.faces
                        .iter()
                        .filter(|&&f| self.faces[f as usize].meets(centre, half))
                        .count()
                })
                .iter()
                .sum::<usize>()
        };
        let counts = [0, 1, 2].map(meeting);
        let axis = (0..3)
            .filter(|&axis| cell.half[axis] >= 0.125 * self.reach)
            .min_by(|&i, &j| {
                counts[i]
                    .cmp(&counts[j])
                    .then(cell.half[j].total_cmp(&cell.half[i]))
            })
            .unwrap_or(0);
        let mut half = cell.half;
        half[axis] *= 0.5;
        for sign in [1.0, -1.0] {
            let mut centre = cell.centre;
            centre[axis] += sign * half[axis];
            // A point of the half, off its middle: that is where surfaces of
            // round numbers run.
            let anchor = (0..32)
                .find_map(|k| {
                    let t = Scalar::from(k + 1);
                    let off = Vec3::new(
                        (t * 0.569_840_290_998).fract() - 0.5,
                        (t * 0.754_877_666_247).fract() - 0.5,
                        (t * 0.819_172_513_396).fract() - 0.5,
                    );
                    self.carry(cell, centre + half * off)
                })
                .ok_or(AgreementError::Undecided)?;
            stack.push(Cell {
                centre,
                half,
                faces: cell
                    .faces
                    .iter()
                    .copied()
                    .filter(|&f| self.faces[f as usize].meets(centre, half + self.round()))
                    .collect(),
                result: cell
                    .result
                    .iter()
                    .copied()
                    .filter(|&t| may_meet(self.result[t as usize], centre, half + self.round()))
                    .collect(),
                anchor,
            });
        }
        Ok(())
    }

    /// Judges the box less its prisms; `false` when that takes too many pieces
    /// and the box is better halved.
    fn pieces(&mut self, cell: &Cell, meeting: &[u32], last: bool) -> Result<bool, AgreementError> {
        let mut pieces = vec![Piece::cube(cell.centre, cell.half)];
        for &face in meeting {
            let mut left = Vec::with_capacity(pieces.len());
            for piece in pieces {
                self.step(1)?;
                self.without(piece, &self.faces[face as usize].prism, &mut left);
            }
            pieces = left;
            if pieces.is_empty() {
                return Ok(true);
            }
            if pieces.len() > MANY_PIECES && !last {
                return Ok(false);
            }
        }
        for piece in &pieces {
            self.step(1)?;
            self.judge(cell, piece)?;
        }
        Ok(true)
    }

    /// Whether the box is settled by what it holds: the result's surface there is
    /// one operand's, triangle for triangle, or none, and the boolean depends on
    /// no other operand there.
    ///
    /// Along any way through the box the winding number about the result then
    /// changes with that operand's, by as much or by the opposite, so what the
    /// two are at the box's point says what they are everywhere in it.
    fn settled(&self, cell: &Cell) -> bool {
        let mut shared: Option<(usize, bool)> = None;
        for &t in &cell.result {
            if !may_meet(self.result[t as usize], cell.centre, cell.half) {
                continue;
            }
            let Some((face, same)) = self.twins[t as usize] else {
                return false;
            };
            let this = (self.faces[face as usize].owner, same);
            if *shared.get_or_insert(this) != this {
                return false;
            }
        }
        let mut others: Vec<usize> = Vec::new();
        for &f in &cell.faces {
            let face = &self.faces[f as usize];
            let meets = match face.corners {
                Some(corners) => may_meet(corners, cell.centre, cell.half),
                None => face.meets(cell.centre, cell.half),
            };
            if !meets {
                continue;
            }
            if shared.is_some_and(|(owner, _)| owner == face.owner) {
                if !self.kept[f as usize] {
                    return false;
                }
            } else if !others.contains(&face.owner) {
                if others.len() == 4 {
                    return false;
                }
                others.push(face.owner);
            }
        }
        let anchor = &cell.anchor;
        let mut inside: Vec<bool> = Vec::with_capacity(self.planes.len());
        for (winding, plane) in anchor.bodies.iter().zip(&self.planes) {
            inside.push(match plane {
                Some((on, outward)) => (anchor.at - *on).dot(*outward) < 0.0,
                None => *winding > 0,
            });
        }
        let within: &[i32] = if shared.is_some() { &[0, 1] } else { &[0] };
        within.iter().all(|&winding| {
            let mut result = anchor.result;
            if let Some((owner, same)) = shared {
                let step = winding - anchor.bodies[owner];
                result += if same { step } else { -step };
                inside[owner] = winding > 0;
            }
            (0..1_u32 << others.len()).all(|choice| {
                for (k, &owner) in others.iter().enumerate() {
                    inside[owner] = choice >> k & 1 == 1;
                }
                result == i32::from(self.expression.holds(&inside))
            })
        })
    }

    /// How far round a box its triangles are looked for: as far as a flat area's
    /// slab reaches from its plane, and more.
    fn round(&self) -> Vec3 {
        Vec3::splat(1.5 * self.reach)
    }

    /// The plane an operand covers near the box, where none has another surface
    /// there (the module's "Flat areas").
    fn flat(&self, cell: &Cell) -> Option<Plane> {
        let first = &self.faces[*cell.faces.first()? as usize];
        let normal = first.normal?;
        let plane = Plane {
            normal,
            offset: normal.dot(first.corners?[0]),
        };
        // A point of the plane in the box and its round.
        let foot = cell.centre - normal * plane.over(cell.centre);
        if (foot - cell.centre)
            .abs()
            .cmpgt(cell.half + self.round())
            .any()
        {
            return None;
        }
        let mut facing = vec![0.0; self.planes.len()];
        let mut covered = false;
        for &f in &cell.faces {
            let face = &self.faces[f as usize];
            let (corners, own) = (face.corners?, face.normal?);
            let along = own.dot(normal).signum();
            let seen = &mut facing[face.owner];
            if along * *seen < 0.0
                || own.dot(normal) == 0.0
                || corners
                    .iter()
                    .any(|p| plane.over(*p).abs() > FLAT * self.reach)
            {
                return None;
            }
            *seen = along;
            let [a, b, c] = corners;
            covered |= [(a, b), (b, c), (c, a)]
                .into_iter()
                .all(|(u, v)| (v - u).cross(foot - u).dot(own) >= 0.0);
        }
        covered.then_some(plane)
    }

    /// Judges a box in a flat area by its two sides.
    fn sides(&mut self, cell: &Cell, plane: Plane) -> Result<(), AgreementError> {
        for sign in [1.0, -1.0] {
            self.step(1)?;
            let mut side = Piece::cube(cell.centre, cell.half);
            if side.cut(Plane {
                normal: -sign * plane.normal,
                offset: -sign * plane.offset - SLAB * self.reach,
            }) {
                self.judge(cell, &side)?;
            }
        }
        Ok(())
    }

    /// Shows that the result and the boolean agree in `piece`, which no operand's
    /// surface enters: nor does the result's, and they agree at one point.
    fn judge(&self, cell: &Cell, piece: &Piece) -> Result<(), AgreementError> {
        let (mut polygon, mut spare, mut rim) = (Vec::new(), Vec::new(), Vec::new());
        for &t in &cell.result {
            let corners = self.result[t as usize];
            if piece
                .planes
                .iter()
                .any(|plane| corners.iter().all(|p| plane.over(*p) > 0.0))
            {
                continue;
            }
            polygon.clear();
            polygon.extend(corners);
            for plane in &piece.planes {
                spare.clear();
                cut_polygon(&polygon, *plane, &mut spare, &mut rim);
                core::mem::swap(&mut polygon, &mut spare);
                if polygon.is_empty() {
                    break;
                }
            }
            if let Some(at) = polygon.first() {
                return Err(AgreementError::Stray {
                    at: *at + self.middle,
                });
            }
        }
        let corners: Vec<Point3> = piece.corners().collect();
        let point = (0..32)
            .find_map(|k| {
                let (mut sum, mut weights) = (Vec3::ZERO, 0.0);
                for (i, p) in corners.iter().enumerate() {
                    let t = (i + 1 + k * corners.len()) as Scalar;
                    let weight = 0.25 + (t * 0.618_033_988_75).fract();
                    sum += *p * weight;
                    weights += weight;
                }
                self.carry(cell, sum / weights)
            })
            .ok_or(AgreementError::Undecided)?;
        let mut inside = Vec::with_capacity(point.bodies.len());
        for (winding, plane) in point.bodies.iter().zip(&self.planes) {
            inside.push(match (plane, winding) {
                (Some((on, outward)), _) => (point.at - *on).dot(*outward) < 0.0,
                (None, 0) => false,
                (None, 1) => true,
                _ => return Err(AgreementError::NotABody),
            });
        }
        if point.result != i32::from(self.expression.holds(&inside)) {
            return Err(AgreementError::Differs {
                at: point.at + self.middle,
            });
        }
        Ok(())
    }

    /// `piece` less a prism, as convex pieces. A piece the prism only grazes
    /// stays whole.
    fn without(&self, piece: Piece, prism: &[Plane], out: &mut Vec<Piece>) {
        let moved = |plane: Plane, by: Scalar| Plane {
            normal: plane.normal,
            offset: plane.offset + by,
        };
        // Beyond one side of the prism, as most are: nothing to cut (#563).
        if prism.iter().any(|plane| {
            let plane = moved(*plane, -2.0 * self.margin);
            piece.corners.iter().all(|p| plane.over(*p) > 0.0)
        }) {
            out.push(piece);
            return;
        }
        let mut shared = piece.clone();
        if !prism
            .iter()
            .all(|plane| shared.cut(moved(*plane, -2.0 * self.margin)))
        {
            out.push(piece);
            return;
        }
        let mut rest = piece;
        for plane in prism {
            // The other side of the plane, and a margin of this one.
            out.extend(rest.part(Plane {
                normal: -plane.normal,
                offset: -(plane.offset - self.margin),
            }));
            if !rest.cut(moved(*plane, self.margin)) {
                return;
            }
        }
    }

    /// The anchor of `cell` moved to `to`, in the same box: every surface
    /// crossed on the way meets the box. `None` where a sign is zero and the
    /// crossing is a matter of convention.
    fn carry(&self, cell: &Cell, to: Point3) -> Option<Anchor> {
        let mut anchor = cell.anchor.clone();
        let from = anchor.at;
        for &f in &cell.faces {
            let face = &self.faces[f as usize];
            if let Some(corners) = face.corners {
                anchor.bodies[face.owner] += crossing(corners, from, to)?;
            }
        }
        for &t in &cell.result {
            anchor.result += crossing(self.result[t as usize], from, to)?;
        }
        anchor.at = to;
        Some(anchor)
    }
}

fn bounds([a, b, c]: [Point3; 3]) -> (Point3, Point3) {
    (a.min(b).min(c), a.max(b).max(c))
}

/// Whether a triangle's box, and its plane, meet the box round `centre`.
fn may_meet([a, b, c]: [Point3; 3], centre: Point3, half: Vec3) -> bool {
    // The least room that rounding needs, far below any reach.
    let room = half * 1e-9;
    let (lo, hi) = bounds([a, b, c]);
    if (lo - room).cmpgt(centre + half).any() || (hi + room).cmplt(centre - half).any() {
        return false;
    }
    let normal = (b - a).cross(c - a);
    let spread = normal.abs().dot(half + room);
    let size = normal.length() * (a.abs().max(b.abs()).max(c.abs()).max_element() + half.length());
    normal.dot(centre - a).abs() <= spread + 64.0 * Scalar::EPSILON * size
}

/// How much the winding number about a triangle's mesh grows along the segment
/// `from -> to`: `1` where it goes in through the triangle, `-1` where it comes
/// out, `0` where it misses it. `None` where the segment meets the triangle's
/// rim or ends on it.
fn crossing([a, b, c]: [Point3; 3], from: Point3, to: Point3) -> Option<i32> {
    let (lo, hi) = bounds([a, b, c]);
    if lo.cmpgt(from.max(to)).any() || hi.cmplt(from.min(to)).any() {
        return Some(0);
    }
    let sign = |a, b, c, d| match orient3d(a, b, c, d) {
        Certified::Certain { sign, .. } => Some(sign),
        _ => None,
    };
    let (start, end) = (sign(a, b, c, from)?, sign(a, b, c, to)?);
    if start == end && start != Sign::Zero {
        return Some(0);
    }
    let rims = [
        sign(from, to, a, b)?,
        sign(from, to, b, c)?,
        sign(from, to, c, a)?,
    ];
    if rims.contains(&Sign::Positive) && rims.contains(&Sign::Negative) {
        return Some(0);
    }
    if rims.contains(&Sign::Zero) || start == Sign::Zero || end == Sign::Zero {
        return None;
    }
    // `orient3d` is negative on the side the triangle's normal points to.
    Some(if start == Sign::Negative { 1 } else { -1 })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A search over one operand's `triangles` and a box about `centre` that has
    /// them all on its list.
    fn beside(triangles: &[[Point3; 3]], centre: Point3, half: Scalar) -> (Search, Cell) {
        let reach = 1e-3;
        let faces: Vec<Face> = triangles
            .iter()
            .map(|t| Face::triangle(0, *t, reach))
            .collect();
        let cell = Cell {
            centre,
            half: Vec3::splat(half),
            faces: (0..faces.len() as u32).collect(),
            result: Vec::new(),
            anchor: Anchor {
                at: centre,
                bodies: vec![0],
                result: 0,
            },
        };
        let search = Search {
            expression: Expression::Body(0),
            twins: Vec::new(),
            kept: vec![false; faces.len()],
            faces,
            planes: vec![None],
            result: Vec::new(),
            reach,
            distance: 2.0 * reach,
            margin: 1e-12,
            middle: Point3::ZERO,
            work: 0,
        };
        (search, cell)
    }

    /// A box may have triangles on its list that only come near it. The plane is
    /// covered where one is over the box's own point of it, by triangles that do
    /// not fold back.
    #[test]
    fn a_plane_is_flat_only_where_it_is_covered() {
        let p = |x: Scalar, y: Scalar, z: Scalar| Point3::new(x, y, z);
        let square = [
            [p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(1.0, 1.0, 0.0)],
            [p(0.0, 0.0, 0.0), p(1.0, 1.0, 0.0), p(0.0, 1.0, 0.0)],
        ];
        let flat = |triangles: &[[Point3; 3]], at: Point3| {
            let (search, cell) = beside(triangles, at, 0.1);
            search.flat(&cell).is_some()
        };
        assert!(flat(&square, p(0.5, 0.4, 0.05)));
        assert!(!flat(&square, p(1.05, 0.4, 0.05)), "past the triangles");
        assert!(!flat(&square, p(0.5, 0.4, 0.2)), "above the plane");
        // A triangle, and the same with its back on it.
        let first = square[0];
        assert!(flat(&[first], p(0.6, 0.3, 0.05)));
        let back = [first[0], first[2], first[1]];
        assert!(!flat(&[first, back], p(0.6, 0.3, 0.05)), "a fin");
        // One corner off the plane by more than a hundredth of the reach.
        let mut bent = square;
        bent[1][2].z = 2e-5;
        assert!(!flat(&bent, p(0.5, 0.4, 0.05)));
        bent[1][2].z = 5e-6;
        assert!(flat(&bent, p(0.5, 0.4, 0.05)));
    }

    /// Numbers in `[-1, 1)`, the same every run.
    fn noise() -> impl FnMut() -> Scalar {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as Scalar / (1_u64 << 52) as Scalar - 1.0
        }
    }

    #[test]
    fn a_turn_grows_as_the_angle_does() {
        let mut last = Scalar::NEG_INFINITY;
        for i in -1800..=1800 {
            let angle = (Scalar::from(i) / 10.0).to_radians();
            let at = turn(3.0 * angle.cos(), 3.0 * angle.sin());
            assert!(at > last && at.abs() <= 2.0, "{i}: {at} after {last}");
            last = at;
        }
    }

    /// Every face of a piece, however it was cut, is a convex polygon in one of its
    /// planes, run round in one direction, and its corners are in the piece.
    #[test]
    fn a_cut_pieces_faces_are_convex_and_in_order() {
        let mut noise = noise();
        let mut cuts = 0;
        for _ in 0..300 {
            let mut piece = Piece::cube(Vec3::ZERO, Vec3::new(1.0, 2.0, 0.5));
            for _ in 0..8 {
                let normal = Vec3::new(noise(), noise(), noise()).normalize();
                let plane = Plane {
                    normal,
                    offset: 0.4 * noise() + 0.5,
                };
                let before = piece.planes.len();
                if !piece.cut(plane) {
                    break;
                }
                cuts += piece.planes.len() - before;
                assert!(piece
                    .corners()
                    .all(|p| piece.planes.iter().all(|plane| plane.over(p) <= 1e-12)));
                let mut start = 0;
                for &end in &piece.ends {
                    let face = &piece.corners[start..end];
                    start = end;
                    let on = piece
                        .planes
                        .iter()
                        .find(|plane| face.iter().all(|p| plane.over(*p).abs() <= 1e-12))
                        .expect("a face lies in a plane of its piece");
                    let turns = |i: usize| {
                        let [a, b, c] = [0, 1, 2].map(|k| face[(i + k) % face.len()]);
                        (b - a).cross(c - b).dot(on.normal)
                    };
                    let least = (0..face.len()).map(turns).fold(0.0, Scalar::min);
                    let most = (0..face.len()).map(turns).fold(0.0, Scalar::max);
                    assert!(least >= -1e-12 || most <= 1e-12, "{least} {most}");
                }
            }
        }
        assert!(cuts > 1000, "{cuts}");
    }

    /// A box less a prism and the prism cover the box, wherever the prism lies.
    #[test]
    fn the_pieces_beside_a_prism_miss_nothing() {
        let mut noise = noise();
        let search = Search {
            twins: Vec::new(),
            kept: Vec::new(),
            expression: Expression::Body(0),
            faces: Vec::new(),
            planes: Vec::new(),
            result: Vec::new(),
            reach: 0.1,
            distance: 0.2,
            margin: 1e-9,
            middle: Vec3::ZERO,
            work: 0,
        };
        let mut outside = 0;
        for _ in 0..300 {
            let mut at = || Vec3::new(noise(), noise(), noise()) * 1.5;
            let face = Face::triangle(0, [at(), at(), at()], 0.1);
            let mut pieces = Vec::new();
            search.without(Piece::cube(Vec3::ZERO, Vec3::ONE), &face.prism, &mut pieces);
            for _ in 0..200 {
                let p = at() / 1.5;
                let holds = |planes: &[Plane], by: Scalar| planes.iter().all(|h| h.over(p) <= by);
                if !holds(&face.prism, 0.0) {
                    outside += 1;
                    assert!(pieces.iter().any(|piece| holds(&piece.planes, 1e-12)));
                }
                // And reach no further into the prism than the margin.
                if holds(&face.prism, -1e-6) {
                    assert!(!pieces.iter().any(|piece| holds(&piece.planes, 0.0)));
                }
            }
        }
        assert!(outside > 10_000, "{outside}");
    }
}
