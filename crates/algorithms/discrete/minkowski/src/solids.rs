//! Sums and differences of solids of any shape, from their surfaces (#158).
//!
//! `x` lies in `A ⊕ B` exactly when `A` meets `x − B`. Where their surfaces meet, two triangles do,
//! and `x` lies in the sum of those two, a convex body. Where the surfaces do not meet and the
//! solids do, one holds a whole shell of the other, so `x` lies in `A` moved by a corner of a shell
//! of `B` or the other way round. So
//!
//! ```text
//! A ⊕ B = ⋃ (S ⊕ T)  ∪  ⋃ (A + b)  ∪  ⋃ (B + a)
//! ```
//!
//! over the triangles `S` of `A` and `T` of `B`, and a corner `a` and `b` of each shell. The
//! difference, the `x` for which `x + B` stays in `A`, is what is in `A − b` for each `b` and in
//! none of `S ⊕ −T` and `a − B`. A convex solid stands for all its triangles at once.
//!
//! All of these bodies are cut in one arrangement (ADR 0117), which finds what they cover. Neither
//! solid is taken apart, and nothing is united step by step.

use std::collections::HashMap;

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Point2, Point3, Tolerance, Vec3};
use axiolid_exact_arrangement::PairBudget;
use axiolid_guarantees::Sign;
use axiolid_mesh::TriMesh;
use axiolid_mesh_arrangement::{Extracted, MeshArrangement};
use axiolid_predicates::{orient2d, orient3d};

use crate::{require_solid, translated, MinkowskiError};

/// What stands for a solid in the sums.
struct Operand {
    /// The corners of a convex solid, or of each convex face.
    parts: Vec<Vec<Point3>>,
    /// Whether that is the solid itself.
    convex: bool,
    /// A corner of each shell.
    shells: Vec<Point3>,
}

impl Operand {
    fn new(mesh: &TriMesh) -> Self {
        let mut parent: Vec<usize> = (0..mesh.positions.len()).collect();
        let root = |parent: &mut Vec<usize>, mut k: usize| {
            while parent[k] != k {
                parent[k] = parent[parent[k]];
                k = parent[k];
            }
            k
        };
        let (triangles, _) = mesh.indices.as_chunks::<3>();
        for &[a, b, c] in triangles {
            for other in [b, c] {
                let (a, b) = (
                    root(&mut parent, a as usize),
                    root(&mut parent, other as usize),
                );
                parent[a.max(b)] = a.min(b);
            }
        }
        let mut first: Vec<usize> = triangles
            .iter()
            .map(|t| root(&mut parent, t[0] as usize))
            .collect();
        first.sort_unstable();
        first.dedup();
        let shells: Vec<Point3> = first.iter().map(|&k| mesh.positions[k]).collect();
        let at = |t: &[u32; 3]| t.map(|k| mesh.positions[k as usize]);
        // Behind or on the plane of each triangle, and in one shell.
        let noise = noise(mesh);
        let behind = |t: &[u32; 3]| {
            let [a, b, c] = at(t);
            let mut own = triangles
                .iter()
                .flatten()
                .map(|&k| mesh.positions[k as usize]);
            own.all(|p| {
                orient3d(a, b, c, p).sign() == Some(Sign::Positive) || level([a, b, c], p, noise)
            })
        };
        let convex = shells.len() == 1 && triangles.iter().all(behind);
        let parts = if convex {
            let mut used: Vec<u32> = mesh.indices.clone();
            used.sort_unstable();
            used.dedup();
            vec![used.iter().map(|&k| mesh.positions[k as usize]).collect()]
        } else {
            faces(mesh)
        };
        Self {
            parts,
            convex,
            shells,
        }
    }
}

/// How far the corners of a solid that was turned or moved lie off the planes they had. Sums are
/// rounded by as much, so taking what is level to this for level costs nothing more; without it, a
/// turned box would be twelve triangles and no box.
fn noise(mesh: &TriMesh) -> f64 {
    let size = mesh.positions.iter().map(|p| p.abs().max_element());
    8.0 * f64::EPSILON * size.fold(0.0, f64::max)
}

/// Whether `p` is in the plane of a triangle, to within `noise`.
fn level([a, b, c]: [Point3; 3], p: Point3, noise: f64) -> bool {
    let normal = (b - a).cross(c - a);
    (p - a).dot(normal).abs() <= noise * normal.length()
        || orient3d(a, b, c, p).sign() == Some(Sign::Zero)
}

/// The surface as convex faces: triangles of one plane joined while they stay convex.
fn faces(mesh: &TriMesh) -> Vec<Vec<Point3>> {
    let (triangles, _) = mesh.indices.as_chunks::<3>();
    let at = |k: u32| mesh.positions[k as usize];
    let owner_of: HashMap<(u32, u32), usize> = triangles
        .iter()
        .enumerate()
        .flat_map(|(k, &[a, b, c])| [((a, b), k), ((b, c), k), ((c, a), k)])
        .collect();
    let noise = noise(mesh);
    let mut owner = owner_of.clone();
    let mut faces: Vec<Option<Vec<u32>>> = triangles.iter().map(|t| Some(t.to_vec())).collect();
    for &t in triangles {
        let [a, b, c] = t.map(at);
        let normal = (b - a).cross(c - a);
        for i in 0..3 {
            let (u, v) = (t[i], t[(i + 1) % 3]);
            let Some(&beside) = owner_of.get(&(v, u)) else {
                continue;
            };
            let apart = triangles[beside].map(at);
            let [d, e, f] = apart;
            if !apart.iter().all(|&p| level([a, b, c], p, noise))
                || normal.dot((e - d).cross(f - d)) <= 0.0
            {
                continue;
            }
            let (p, q) = (owner[&(u, v)], owner[&(v, u)]);
            if p == q {
                continue;
            }
            let (Some(left), Some(right)) = (&faces[p], &faces[q]) else {
                continue;
            };
            let Some(joined) = join(left, right, (u, v), |a, b, c| {
                turns(at(a), at(b), at(c), normal, noise)
            }) else {
                continue;
            };
            // Of many triangles each level with the next, the first and the last need not be.
            if !joined.iter().all(|&k| level([a, b, c], at(k), noise)) {
                continue;
            }
            let kept = p.min(q);
            for (i, &from) in joined.iter().enumerate() {
                owner.insert((from, joined[(i + 1) % joined.len()]), kept);
            }
            faces[p.max(q)] = None;
            faces[kept] = Some(joined);
        }
    }
    let whole = faces.into_iter().flatten();
    whole
        .map(|face| face.into_iter().map(at).collect())
        .collect()
}

/// Whether `a b c`, in a plane with this normal, do not turn right by more than `noise`.
fn turns(a: Point3, b: Point3, c: Point3, normal: Vec3, noise: f64) -> bool {
    let axis = normal.abs().to_array();
    let axis = (0..3)
        .max_by(|&i, &j| axis[i].total_cmp(&axis[j]))
        .unwrap_or(2);
    let seen = |p: Point3| Point2::new(p[(axis + 1) % 3], p[(axis + 2) % 3]);
    let sign = orient2d(seen(a), seen(b), seen(c)).sign();
    let right = if normal[axis] > 0.0 {
        Sign::Negative
    } else {
        Sign::Positive
    };
    let straight = (b - a).cross(c - a).length() <= noise * (c - a).length();
    straight || sign.is_some_and(|sign| sign != right)
}

/// Two convex rings joined over the edge `u v` of the first, if that is convex.
fn join(
    left: &[u32],
    right: &[u32],
    (u, v): (u32, u32),
    turns: impl Fn(u32, u32, u32) -> bool,
) -> Option<Vec<u32>> {
    let (i, j) = (
        left.iter().position(|&k| k == v)?,
        right.iter().position(|&k| k == u)?,
    );
    if left[(i + left.len() - 1) % left.len()] != u
        || right[(j + right.len() - 1) % right.len()] != v
    {
        return None;
    }
    // All of the first from `v` to `u`, then the second after `u` to before `v`.
    let mut ring: Vec<u32> = (0..left.len())
        .map(|k| left[(i + k) % left.len()])
        .collect();
    ring.extend((1..right.len() - 1).map(|k| right[(j + k) % right.len()]));
    // Where they share more than that edge, the ring runs there and back.
    let mut k = 0;
    while ring.len() > 2 && k < ring.len() {
        let n = ring.len();
        if ring[(k + n - 1) % n] == ring[(k + 1) % n] {
            let (first, second) = (k.max((k + 1) % n), k.min((k + 1) % n));
            ring.remove(first);
            ring.remove(second);
            k = 0;
        } else {
            k += 1;
        }
    }
    let n = ring.len();
    let convex = n > 2 && (0..n).all(|k| turns(ring[k], ring[(k + 1) % n], ring[(k + 2) % n]));
    convex.then_some(ring)
}

/// Put `part` into `whole`.
fn append(whole: &mut TriMesh, part: &TriMesh) {
    let from = whole.positions.len() as u32;
    whole.positions.extend_from_slice(&part.positions);
    whole.indices.extend(part.indices.iter().map(|k| k + from));
}

/// The sums of the parts of two operands that have an inside.
fn sums(
    a: &Operand,
    b: &Operand,
    options: &ExecutionOptions,
) -> Result<Vec<TriMesh>, MinkowskiError> {
    let mut all = Vec::new();
    for s in &a.parts {
        options.check_cancelled().map_err(arranging)?;
        for t in &b.parts {
            let sums: Vec<Point3> = s
                .iter()
                .flat_map(|&p| t.iter().map(move |&q| p + q))
                .collect();
            if flat(&sums) {
                continue;
            }
            all.push(
                axiolid_construct::hull::convex_hull(&sums)
                    .map_err(|error| MinkowskiError::HullFailed(error.to_string()))?,
            );
        }
    }
    Ok(all)
}

/// How many bodies are united at once. What few cover together is less than what each has inside
/// the others, so it goes in steps.
const TOGETHER: usize = 8;

/// The surface of all that `bodies` cover.
fn united(
    mut bodies: Vec<TriMesh>,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> Result<TriMesh, MinkowskiError> {
    while bodies.len() > 1 {
        let next = bodies.chunks(TOGETHER).map(|some| {
            let mut soup = TriMesh::new(Vec::new(), Vec::new());
            for body in some {
                append(&mut soup, body);
            }
            Ok(arranged(&[&soup], budget, options)?
                .solid(|w| w[0] > 0)
                .mesh)
        });
        bodies = next.collect::<Result<_, MinkowskiError>>()?;
    }
    Ok(bodies
        .pop()
        .unwrap_or_else(|| TriMesh::new(Vec::new(), Vec::new())))
}

/// Whether points lie in one plane, exactly.
fn flat(points: &[Point3]) -> bool {
    let a = points[0];
    let Some(&b) = points.iter().find(|&&p| p != a) else {
        return true;
    };
    // The one farthest from the line spans the plane, and is on it only if all are.
    let off = |p: &Point3| (b - a).cross(*p - a).length_squared();
    let Some(&c) = points.iter().max_by(|p, q| off(p).total_cmp(&off(q))) else {
        return true;
    };
    points
        .iter()
        .all(|&d| orient3d(a, b, c, d).sign() == Some(Sign::Zero))
}

fn arranging(error: GeomError) -> MinkowskiError {
    MinkowskiError::ArrangementFailed(error.to_string())
}

fn mirrored(mesh: &TriMesh) -> TriMesh {
    let indices = mesh.indices.as_chunks::<3>().0.iter();
    TriMesh::new(
        mesh.positions.iter().map(|&p| -p).collect(),
        indices.flat_map(|&[a, b, c]| [a, c, b]).collect(),
    )
}

fn arranged(
    meshes: &[&TriMesh],
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> Result<MeshArrangement, MinkowskiError> {
    MeshArrangement::new(meshes, budget, options).map_err(arranging)
}

/// The Minkowski sum of two solids of planar faces, of any shape: with holes, cavities or several
/// parts, neither needs to be convex.
///
/// Work grows with the product of the triangles of the solids that are not convex, and with how
/// many of their sums overlap; `budget` counts the pairs of triangles compared. Sums of corners are
/// rounded once, and so are the corners where sums cross.
///
/// ```
/// use axiolid_contracts::ExecutionOptions;
/// use axiolid_core::{Point3, Tolerance};
/// use axiolid_exact_arrangement::PairBudget;
/// use axiolid_mesh::TriMesh;
/// use axiolid_minkowski::sum_of_solids;
///
/// let corner = |size: f64| {
///     let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z) * size;
///     let points = vec![at(0.0, 0.0, 0.0), at(1.0, 0.0, 0.0), at(0.0, 1.0, 0.0), at(0.0, 0.0, 1.0)];
///     TriMesh::new(points, vec![0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3])
/// };
/// let options = ExecutionOptions::new(Tolerance::METRE);
/// let mut budget = PairBudget::new(100_000, "triangle pairs");
/// let sum = sum_of_solids(&corner(1.0), &corner(2.0), &mut budget, &options)?;
/// assert!(sum.positions.iter().all(|p| p.element_sum() <= 3.0));
/// assert!(sum.positions.contains(&Point3::new(3.0, 0.0, 0.0)));
/// # Ok::<(), axiolid_minkowski::MinkowskiError>(())
/// ```
///
/// # Errors
///
/// Refuses an operand that is empty or no closed two-manifold, and what the arrangement refuses:
/// coordinates that overflow and an exceeded budget.
pub fn sum_of_solids(
    subject: &TriMesh,
    tool: &TriMesh,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> Result<TriMesh, MinkowskiError> {
    check(subject, tool, options.tolerance())?;
    let (a, b) = (Operand::new(subject), Operand::new(tool));
    let mut all = sums(&a, &b, options)?;
    // Neither moves the other's inside into a convex body that has all of it already.
    if !a.convex {
        for &corner in &b.shells {
            all.push(translated(subject, corner));
        }
    }
    if !b.convex {
        for &corner in &a.shells {
            all.push(translated(tool, corner));
        }
    }
    united(all, budget, options)
}

/// The Minkowski difference of two solids of planar faces, of any shape: the closure of the
/// translations that keep `tool` inside `subject`. It is empty where the tool never fits with room
/// to move in every direction.
///
/// Cost and rounding are those of [`sum_of_solids`].
///
/// # Errors
///
/// As [`sum_of_solids`].
pub fn difference_of_solids(
    subject: &TriMesh,
    tool: &TriMesh,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> Result<TriMesh, MinkowskiError> {
    check(subject, tool, options.tolerance())?;
    let tool = mirrored(tool);
    // The surface of the subject counts, not its inside, so it is never taken as convex.
    let mut a = Operand::new(subject);
    if a.convex {
        a.parts = faces(subject);
    }
    let b = Operand::new(&tool);
    let mut out = sums(&a, &b, options)?;
    if !b.convex {
        for &corner in &a.shells {
            out.push(translated(&tool, corner));
        }
    }
    let out = united(out, budget, options)?;
    let held: Vec<TriMesh> = b.shells.iter().map(|&c| translated(subject, c)).collect();
    let meshes: Vec<&TriMesh> = std::iter::once(&out).chain(&held).collect();
    let found = arranged(&meshes, budget, options)?;
    let Extracted { mesh, .. } = found.solid(|w| w[0] <= 0 && w[1..].iter().all(|&held| held > 0));
    Ok(mesh)
}

fn check(subject: &TriMesh, tool: &TriMesh, tolerance: Tolerance) -> Result<(), MinkowskiError> {
    require_solid(subject, "subject", tolerance)?;
    require_solid(tool, "tool", tolerance)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_plane_is_flat_and_a_corner_off_it_is_not() {
        let mut points = vec![Point3::ZERO; 2];
        assert!(flat(&points));
        points.extend([Point3::new(1.0, 1.0, 1.0), Point3::new(2.0, 2.0, 2.0)]);
        assert!(flat(&points));
        points.push(Point3::new(0.3, 0.3, 0.7));
        assert!(flat(&points));
        points.push(Point3::new(0.5, 0.5 + f64::EPSILON, 0.1));
        assert!(!flat(&points));
    }
}
