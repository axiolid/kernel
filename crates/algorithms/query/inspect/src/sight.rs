//! Certified line of sight from an eye point to a mesh past blockers
//! (#185).
//!
//! # Visible: one ray, checked exactly
//!
//! A ray from the eye through a point `p` is a witness when it crosses the
//! interior of a target triangle strictly before it meets any blocker
//! triangle -- touching a blocker's edge counts as meeting it. Where a ray
//! meets a plane is a ratio of two exact `orient3d` values, so which comes
//! first is an exact comparison. Candidate rays aim at points spread over
//! each target triangle; the first that checks out is returned.
//!
//! # Hidden: every ray, by shadows
//!
//! Seen from the eye, a blocker triangle hides the points of a target
//! triangle that lie in its cone from the eye and beyond its plane, edges
//! included: an intersection of four half-planes, its shadow. The shadows of
//! every blocker triangle are cut from the target triangle one after another,
//! exactly. What is left is a set of convex polygons with area, and when none
//! is left in any target triangle the target is hidden, by however many
//! blockers together (#516): two walls standing end to end hide what lies
//! behind their seam. The blockers whose shadows took something away are
//! named; one that hides a target triangle by itself is preferred.
//!
//! Every edge of a polygon left over lies on a side of the target triangle or
//! on a side of some shadow, and every corner is where two of those lines
//! meet. So however many cuts are made, a corner is a determinant of the input
//! coordinates of one fixed degree, and signs at it stay cheap.
//!
//! A polygon left over is in view, all of it. A ray through its middle,
//! rounded to binary64 and checked as above, is then the witness that the
//! spread points missed.
//!
//! # Undecided
//!
//! The rest is undecided, never guessed: the budget ran out, or a part in view
//! is too thin for any point tried to round into it, or belongs to a triangle
//! seen edge-on, which no ray crosses.

use axiolid_core::Point3;
use axiolid_exact::{certify, Arith, Dyadic, SignExpr};
use axiolid_guarantees::{Certified, Sign};
use axiolid_mesh::TriangleMeshView;
use axiolid_predicates::orient3d;

/// Parts of the target triangles the hidden argument examines at most.
pub const MAX_SIGHT_CELLS: usize = 50_000;

/// What can be proven about the view from an eye to a target.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Sight {
    /// Some part of the target is in view.
    Visible {
        /// The ray from the eye through this point is the witness.
        through: Point3,
        /// The target triangle it crosses, strictly inside, before any
        /// blocker.
        triangle: usize,
    },
    /// No part of the target is in view.
    Hidden {
        /// Indices of the blockers the argument used, ascending.
        occluders: Vec<usize>,
    },
    /// Neither could be proven within the budget.
    Undecided,
}

/// Why the question was not asked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SightError {
    /// The eye or a vertex is not finite.
    NonFinite,
    /// The target has no triangles with area.
    EmptyTarget,
}

/// Whether any part of `target` is in view from `eye`, past `blockers`.
///
/// # Errors
///
/// [`SightError`] for non-finite input or an empty target.
pub fn line_of_sight<T, B>(eye: Point3, target: &T, blockers: &[&B]) -> Result<Sight, SightError>
where
    T: TriangleMeshView + ?Sized,
    B: TriangleMeshView + ?Sized,
{
    line_of_sight_within(eye, target, blockers, MAX_SIGHT_CELLS)
}

/// [`line_of_sight`] with a caller-chosen budget of parts of the target.
///
/// # Errors
///
/// As [`line_of_sight`].
pub fn line_of_sight_within<T, B>(
    eye: Point3,
    target: &T,
    blockers: &[&B],
    budget: usize,
) -> Result<Sight, SightError>
where
    T: TriangleMeshView + ?Sized,
    B: TriangleMeshView + ?Sized,
{
    if !eye.is_finite() {
        return Err(SightError::NonFinite);
    }
    let targets = triangles(target)?;
    if targets.is_empty() {
        return Err(SightError::EmptyTarget);
    }
    let mut walls: Vec<[Point3; 3]> = Vec::new();
    let mut owners: Vec<usize> = Vec::new();
    for (index, mesh) in blockers.iter().enumerate() {
        let own = triangles(*mesh)?;
        owners.resize(walls.len() + own.len(), index);
        walls.extend(own);
    }
    if let Some(sight) = witness(eye, &targets, &walls) {
        return Ok(sight);
    }
    Ok(shadowed(eye, &targets, &walls, &owners, budget))
}

fn triangles<M: TriangleMeshView + ?Sized>(mesh: &M) -> Result<Vec<[Point3; 3]>, SightError> {
    let mut out = Vec::with_capacity(mesh.triangle_count());
    for t in 0..mesh.triangle_count() {
        let corners = mesh.triangle(t).map(|i| mesh.position(i as usize));
        if !corners.iter().all(|p| p.is_finite()) {
            return Err(SightError::NonFinite);
        }
        let [a, b, c] = corners;
        if !collinear(a, b, c) {
            out.push(corners);
        }
    }
    Ok(out)
}

/// Whether three points are collinear, exactly.
fn collinear(a: Point3, b: Point3, c: Point3) -> bool {
    let d = |p: Point3| [exact(p.x), exact(p.y), exact(p.z)];
    let (a, b, c) = (d(a), d(b), d(c));
    let u = sub(&b, &a);
    let v = sub(&c, &a);
    let n = cross(&u, &v);
    n.iter().all(|x| x.sign() == Some(Sign::Zero))
}

// ---------------------------------------------------------------------
// Visible
// ---------------------------------------------------------------------

/// A ray through a point spread over some target triangle that meets it
/// before every blocker.
fn witness(eye: Point3, targets: &[[Point3; 3]], walls: &[[Point3; 3]]) -> Option<Sight> {
    // Barycentric weights: the centroid first, then a grid inside.
    let mut weights: Vec<[f64; 3]> = vec![[1.0 / 3.0; 3]];
    let n = 6;
    for i in 1..n {
        for j in 1..n - i {
            let (u, v) = (i as f64 / n as f64, j as f64 / n as f64);
            weights.push([u, v, 1.0 - u - v]);
        }
    }
    for (index, t) in targets.iter().enumerate() {
        for w in &weights {
            let through = t[0] * w[0] + t[1] * w[1] + t[2] * w[2];
            if through == eye {
                continue;
            }
            if in_view(eye, through, t, walls) {
                return Some(Sight::Visible {
                    through,
                    triangle: index,
                });
            }
        }
    }
    None
}

/// Whether the ray through `p` crosses the target triangle strictly inside,
/// before every blocker.
fn in_view(eye: Point3, p: Point3, target: &[Point3; 3], walls: &[[Point3; 3]]) -> bool {
    strict_hit(eye, p, target)
        .is_some_and(|near| walls.iter().all(|wall| !blocks(eye, p, wall, &near)))
}

/// Where the ray from `eye` through `p` meets a triangle's plane: the
/// parameter `t = O(eye) / (O(eye) - O(p))` along `eye + t (p - eye)`,
/// kept as numerator and denominator, exact.
#[derive(Debug, Clone)]
struct Param {
    num: Dyadic,
    den: Dyadic,
}

impl Param {
    fn of(eye: Point3, p: Point3, t: &[Point3; 3]) -> Option<Self> {
        let oe = orient(&t.map(dpoint), &dpoint(eye));
        let op = orient(&t.map(dpoint), &dpoint(p));
        let den = oe.sub(&op);
        if den.sign() == Some(Sign::Zero) {
            return None;
        }
        Some(Self { num: oe, den })
    }

    fn sign(&self) -> Sign {
        times(
            self.num.sign().unwrap_or(Sign::Zero),
            self.den.sign().unwrap_or(Sign::Zero),
        )
    }

    /// The sign of `self - other`.
    fn compare(&self, other: &Self) -> Sign {
        let gap = self.num.mul(&other.den).sub(&other.num.mul(&self.den));
        let d = times(
            self.den.sign().unwrap_or(Sign::Zero),
            other.den.sign().unwrap_or(Sign::Zero),
        );
        times(gap.sign().unwrap_or(Sign::Zero), d)
    }
}

/// The ray's parameter at a triangle it crosses strictly inside, ahead of
/// the eye.
fn strict_hit(eye: Point3, p: Point3, t: &[Point3; 3]) -> Option<Param> {
    let s = inside_signs(eye, p, t);
    let all_same = s[0] != Sign::Zero && s[0] == s[1] && s[1] == s[2];
    if !all_same {
        return None;
    }
    let param = Param::of(eye, p, t)?;
    (param.sign() == Sign::Positive).then_some(param)
}

/// Whether a blocker triangle meets the ray (edges included) no farther
/// than `near`.
fn blocks(eye: Point3, p: Point3, wall: &[Point3; 3], near: &Param) -> bool {
    let s = inside_signs(eye, p, wall);
    let has_pos = s.contains(&Sign::Positive);
    let has_neg = s.contains(&Sign::Negative);
    if has_pos && has_neg {
        return false;
    }
    let Some(param) = Param::of(eye, p, wall) else {
        // Parallel to the wall's plane: off it, the ray never meets the
        // wall; in it, count the wall as blocking, conservatively.
        let eye_side = orient(&wall.map(dpoint), &dpoint(eye)).sign();
        return eye_side == Some(Sign::Zero);
    };
    param.sign() != Sign::Negative && param.compare(near) != Sign::Positive
}

/// `orient3d(eye, p, t_i, t_{i+1})` for each edge: all one strict sign
/// when the line through the eye and `p` passes strictly inside.
fn inside_signs(eye: Point3, p: Point3, t: &[Point3; 3]) -> [Sign; 3] {
    [0, 1, 2].map(|i| {
        sign(&Orient3 {
            p: [dpoint(eye), dpoint(p), dpoint(t[i]), dpoint(t[(i + 1) % 3])],
        })
    })
}

// ---------------------------------------------------------------------
// Hidden
// ---------------------------------------------------------------------

type DPoint = [Dyadic; 3];

/// Three numbers against the barycentric coordinates of a target triangle: a
/// line, as the values of an affine function at the triangle's corners, or a
/// point, as homogeneous coordinates with a positive sum.
type Triple = [Dyadic; 3];

/// A convex polygon with area on a target triangle: its corners in order,
/// each with the line its next side lies on, by index into [`Lines`].
type Part = Vec<(Triple, usize)>;

/// The lines met so far on one target triangle: its own sides first.
struct Lines(Vec<Triple>);

impl Lines {
    /// The sides of the triangle, and the triangle as a part.
    fn of_triangle() -> (Self, Part) {
        let unit = |i: usize| [0, 1, 2].map(|k| exact(if k == i { 1.0 } else { 0.0 }));
        // The side after corner `i` is where the coordinate of `i + 2` is zero.
        let lines = Self((0..3).map(|i| unit((i + 2) % 3)).collect());
        (lines, (0..3).map(|i| (unit(i), i)).collect())
    }

    /// Where two lines meet that are known to at one finite point.
    fn meet(&self, a: usize, b: usize) -> Triple {
        let at = cross(&self.0[a], &self.0[b]);
        let sum = at[0].add(&at[1]).add(&at[2]);
        if sum.sign() == Some(Sign::Negative) {
            at.map(|x| x.neg())
        } else {
            at
        }
    }

    /// Which side of a line each corner of a part lies on.
    fn sides(&self, part: &Part, line: usize) -> Vec<Sign> {
        part.iter()
            .map(|(corner, _)| {
                sign(&Incidence {
                    line: &self.0[line],
                    at: corner,
                })
            })
            .collect()
    }

    /// The part on one side of a line that crosses it.
    fn clip(&self, part: &Part, line: usize, sides: &[Sign], keep: Sign) -> Part {
        let n = part.len();
        let mut out = Part::with_capacity(n + 1);
        for i in 0..n {
            let (corner, side) = &part[i];
            let (here, next) = (sides[i], sides[(i + 1) % n]);
            if here == keep {
                out.push((corner.clone(), *side));
                if next != keep && next != Sign::Zero {
                    out.push((self.meet(*side, line), line));
                }
            } else if here == Sign::Zero {
                out.push((corner.clone(), if next == keep { *side } else { line }));
            } else if next == keep {
                out.push((self.meet(*side, line), *side));
            }
        }
        out
    }

    /// What is left of `part` outside a shadow, or `None` when the shadow
    /// takes no area from it. `shadow` holds the lines of its sides, positive
    /// inside.
    fn outside(&self, part: &Part, shadow: &[usize; 4]) -> Option<Vec<Part>> {
        let mut left = Vec::new();
        let mut inside = part.clone();
        for &line in shadow {
            let sides = self.sides(&inside, line);
            if sides.contains(&Sign::Negative) {
                if !sides.contains(&Sign::Positive) {
                    return None;
                }
                left.push(self.clip(&inside, line, &sides, Sign::Negative));
                inside = self.clip(&inside, line, &sides, Sign::Positive);
            }
        }
        Some(left)
    }
}

/// The value of a line at a point, up to a positive factor.
struct Incidence<'a> {
    line: &'a Triple,
    at: &'a Triple,
}

impl SignExpr for Incidence<'_> {
    fn sign_in<T: Arith>(&self) -> Option<Sign> {
        let q = |x: &Triple| [0, 1, 2].map(|k| T::from_dyadic(&x[k]));
        dot(&q(self.line), &q(self.at)).sign()
    }
}

/// Cut every blocker triangle's shadow from every target triangle.
fn shadowed(
    eye: Point3,
    targets: &[[Point3; 3]],
    walls: &[[Point3; 3]],
    owners: &[usize],
    budget: usize,
) -> Sight {
    let mut used: Vec<usize> = Vec::new();
    let mut spent = 0usize;
    let mut open = false;
    for (index, target) in targets.iter().enumerate() {
        let (mut lines, whole) = Lines::of_triangle();
        let shadows: Vec<(usize, [usize; 4])> = walls
            .iter()
            .zip(owners)
            .filter_map(|(wall, &owner)| {
                let shadow = shadow_on(eye, wall, target)?;
                let first = lines.0.len();
                lines.0.extend(shadow);
                Some((owner, [first, first + 1, first + 2, first + 3]))
            })
            .collect();
        // One blocker that hides the triangle by itself, then all of them.
        let groups = shadows.chunk_by(|a, b| a.0 == b.0);
        let single = groups.clone().count() == 1;
        let mut hidden_by = None;
        let mut left = Vec::new();
        for group in groups.chain((!single).then_some(&shadows[..])) {
            match cut_all(&lines, &whole, group, &mut spent, budget) {
                None => return Sight::Undecided,
                Some((rest, by)) if rest.is_empty() => {
                    hidden_by = Some(by);
                    break;
                }
                Some((rest, _)) => left = rest,
            }
        }
        if let Some(by) = hidden_by {
            used.extend(by);
            continue;
        }
        // Every part left is in view, if a ray can be found to show it.
        for part in &left {
            let through = middle(part, target);
            if in_view(eye, through, target, walls) {
                return Sight::Visible {
                    through,
                    triangle: index,
                };
            }
        }
        open = true;
    }
    if open {
        return Sight::Undecided;
    }
    used.sort_unstable();
    used.dedup();
    Sight::Hidden { occluders: used }
}

/// Cut the shadows from a target triangle: what is left, and the blockers
/// whose shadows took something, or `None` past the budget.
fn cut_all(
    lines: &Lines,
    whole: &Part,
    shadows: &[(usize, [usize; 4])],
    spent: &mut usize,
    budget: usize,
) -> Option<(Vec<Part>, Vec<usize>)> {
    *spent += 1;
    let mut left = vec![whole.clone()];
    let mut used = Vec::new();
    for (owner, shadow) in shadows {
        let mut next = Vec::with_capacity(left.len());
        for part in left {
            if *spent > budget {
                return None;
            }
            match lines.outside(&part, shadow) {
                None => next.push(part),
                Some(rest) => {
                    if !used.contains(owner) {
                        used.push(*owner);
                    }
                    *spent += rest.len();
                    next.extend(rest);
                }
            }
        }
        left = next;
        if left.is_empty() {
            break;
        }
    }
    Some((left, used))
}

/// The four sides of a blocker triangle's shadow on a target triangle, each
/// positive inside: the planes through the eye and an edge, and the blocker's
/// own plane, beyond it. `None` when the shadow has no area there, or the
/// blocker is seen edge-on.
fn shadow_on(eye: Point3, wall: &[Point3; 3], target: &[Point3; 3]) -> Option<[Triple; 4]> {
    let [a, b, c] = *wall;
    let planes = [[eye, a, b], [eye, b, c], [eye, c, a], [a, b, c]];
    // The third corner is inside each plane of the cone, and the eye is
    // before the blocker's plane.
    let inner = [
        side(&planes[0], c),
        side(&planes[1], a),
        side(&planes[2], b),
        times(side(&planes[3], eye), Sign::Negative),
    ];
    if inner[3] == Sign::Zero {
        return None;
    }
    // A plane the target lies in holds it: the blocker touches the target's
    // plane, or lies in it, and touching blocks.
    let misses = |k: usize| {
        let sides = target.map(|t| side(&planes[k], t));
        sides != [Sign::Zero; 3] && !sides.contains(&inner[k])
    };
    if (0..4).any(misses) {
        return None;
    }
    let corners = target.map(dpoint);
    let mut shadow = planes.iter().zip(inner).map(|(plane, inside)| {
        let plane = plane.map(dpoint);
        [0, 1, 2].map(|k| {
            let value = orient(&plane, &corners[k]);
            if inside == Sign::Positive {
                value
            } else {
                value.neg()
            }
        })
    });
    Some([
        shadow.next()?,
        shadow.next()?,
        shadow.next()?,
        shadow.next()?,
    ])
}

/// The sign of [`orient`] for binary64 points.
fn side(plane: &[Point3; 3], d: Point3) -> Sign {
    let [a, b, c] = *plane;
    match orient3d(a, b, c, d) {
        Certified::Certain { sign, .. } => times(sign, Sign::Negative),
        // Only for a point that is not finite, which is refused before.
        _ => Sign::Zero,
    }
}

/// A point in the middle of a part, rounded.
fn middle(part: &Part, target: &[Point3; 3]) -> Point3 {
    let sum = part.iter().fold(Point3::ZERO, |sum, (corner, _)| {
        let total = corner[0].add(&corner[1]).add(&corner[2]);
        let (whole, scale) = total.approx_parts();
        let share = |k: usize| {
            let (part, power) = corner[k].approx_parts();
            // Neither power alone need be in range; their gap is.
            part / whole * 2f64.powi(i32::try_from(power - scale).unwrap_or(i32::MIN))
        };
        sum + target[0] * share(0) + target[1] * share(1) + target[2] * share(2)
    });
    sum / part.len() as f64
}

// ---------------------------------------------------------------------
// Exact helpers
// ---------------------------------------------------------------------

fn exact(x: f64) -> Dyadic {
    Dyadic::from_f64(x)
}

fn dpoint(p: Point3) -> DPoint {
    [exact(p.x), exact(p.y), exact(p.z)]
}

fn sub<T: Arith>(a: &[T; 3], b: &[T; 3]) -> [T; 3] {
    [a[0].sub(&b[0]), a[1].sub(&b[1]), a[2].sub(&b[2])]
}

fn cross<T: Arith>(u: &[T; 3], v: &[T; 3]) -> [T; 3] {
    [
        u[1].mul(&v[2]).sub(&u[2].mul(&v[1])),
        u[2].mul(&v[0]).sub(&u[0].mul(&v[2])),
        u[0].mul(&v[1]).sub(&u[1].mul(&v[0])),
    ]
}

fn dot<T: Arith>(u: &[T; 3], v: &[T; 3]) -> T {
    u[0].mul(&v[0]).add(&u[1].mul(&v[1])).add(&u[2].mul(&v[2]))
}

/// `orient3d(a, b, c, d)` exactly: positive when `d` lies on the side of
/// the plane through `a, b, c` that `(b - a) x (c - a)` points to.
fn orient(plane: &[DPoint; 3], d: &DPoint) -> Dyadic {
    let n = cross(&sub(&plane[1], &plane[0]), &sub(&plane[2], &plane[0]));
    dot(&n, &sub(d, &plane[0]))
}

/// [`orient`] as a filtered predicate: intervals first, dyadics if
/// undecided.
struct Orient3 {
    p: [DPoint; 4],
}

impl SignExpr for Orient3 {
    fn sign_in<T: Arith>(&self) -> Option<Sign> {
        let q = |i: usize| self.p[i].clone().map(|x| T::from_dyadic(&x));
        let (a, b, c, d) = (q(0), q(1), q(2), q(3));
        let n = cross(&sub(&b, &a), &sub(&c, &a));
        dot(&n, &sub(&d, &a)).sign()
    }
}

/// The inputs are finite, so the exact tier always decides.
fn sign<E: SignExpr>(e: &E) -> Sign {
    certify(e).unwrap_or(Sign::Zero)
}

fn times(a: Sign, b: Sign) -> Sign {
    match (a, b) {
        (Sign::Zero, _) | (_, Sign::Zero) => Sign::Zero,
        (x, y) if x == y => Sign::Positive,
        _ => Sign::Negative,
    }
}
