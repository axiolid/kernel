//! Deformation of a triangle mesh by a few of its vertices (#132), as rigid as possible.
//!
//! Some vertices are moved or held, and the others follow so that every neighbourhood is turned rather
//! than stretched: Sorkine and Alexa, "As-rigid-as-possible surface modeling" (2007), with the energy
//! over whole triangles of Chao, Pinkall, Sanan and Schröder, "A simple geometric model for elastic
//! deformation" (2010). That one is never less than nothing, whatever the triangles, so that every step
//! has one answer; over edges alone it can be where angles are wide.
//!
//! The energy is the sum over triangles of
//! `cot(e) / 2 |d'(e) - R(v) d(e)|^2` for each edge `e` and each corner `v`, `d` an edge before and `d'`
//! after, `R(v)` a rotation for each vertex. The best rotations for given places are read from a
//! four by four matrix, the best places for given rotations solve one sparse linear system. The two take
//! turns, and the energy goes down with each.

use axiolid_core::{Mat3, Point3, Scalar, Vec3};
use axiolid_mesh::TriMesh;
use axiolid_numeric::{conjugate_gradient, ConjugateGradientOptions, NumericError, SparseMatrix};

/// When a deformation is done.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DeformOptions {
    /// Stop when a turn takes less than this share off the energy.
    pub tolerance: Scalar,
    /// The most turns.
    pub max_turns: usize,
}

impl Default for DeformOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-6,
            max_turns: 200,
        }
    }
}

/// What came of a deformation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DeformReport {
    /// Turns of finding rotations and places.
    pub turns: usize,
    /// The energy left: nothing where all that hangs together was moved rigidly.
    pub energy: Scalar,
    /// Whether the last turn took less off the energy than the tolerance asks for. Otherwise the turns
    /// ran out, and more would still change the mesh.
    pub settled: bool,
    /// Vertices that hang together with none that was held, and stayed where they were.
    pub untouched: usize,
}

/// Why a mesh was not deformed.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum DeformError {
    /// No vertex was given a place.
    #[error("a deformation needs a vertex that is moved or held")]
    NoHandle,
    /// A handle's vertex is not in the mesh.
    #[error("vertex {vertex} is not in the mesh")]
    UnknownVertex {
        /// The vertex.
        vertex: u32,
    },
    /// A vertex was given two places.
    #[error("vertex {vertex} is given two places")]
    HandleTwice {
        /// The vertex.
        vertex: u32,
    },
    /// A position or place is not finite, or the options are no numbers to go by.
    #[error("positions, places and the tolerance must be finite")]
    NonFinite,
    /// A triangle has a corner that is not in the mesh, or no area to take its angles from.
    #[error("triangle {triangle} has no angles")]
    DegenerateTriangle {
        /// Its place in the index buffer.
        triangle: usize,
    },
    /// The linear system was not solved.
    #[error("the places could not be solved for: {0}")]
    Numeric(NumericError),
}

/// Move some vertices to places and let the rest follow as rigidly as possible.
///
/// `handles` gives a place to each vertex that is moved, and to each that is to stay. They are there to
/// the last bit after it. Triangles, and vertices that hang together with no handle, stay as they are;
/// normals and attributes are not carried, for the normals would be wrong.
///
/// ```
/// use axiolid_core::{Point3, Vec3};
/// use axiolid_mesh::TriMesh;
/// use axiolid_refine::deform::{deform, DeformOptions};
///
/// let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
/// let square = corners.map(|(x, y)| Point3::new(x, y, 0.0));
/// let mesh = TriMesh::new(square.to_vec(), vec![0, 1, 2, 0, 2, 3]);
/// // Three corners lifted: the fourth goes with them.
/// let handles: Vec<_> = (0..3).map(|k| (k, square[k as usize] + Vec3::Z)).collect();
/// let (lifted, report) = deform(&mesh, &handles, DeformOptions::default())?;
/// assert!(lifted.positions[3].distance(Point3::new(0.0, 1.0, 1.0)) < 1e-9 && report.settled);
/// # Ok::<(), axiolid_refine::deform::DeformError>(())
/// ```
///
/// # Errors
///
/// [`DeformError`]: no handle, one that is not in the mesh or given twice, numbers that are not finite,
/// a triangle without an area.
pub fn deform(
    mesh: &TriMesh,
    handles: &[(u32, Point3)],
    options: DeformOptions,
) -> Result<(TriMesh, DeformReport), DeformError> {
    let count = mesh.positions.len();
    if handles.is_empty() {
        return Err(DeformError::NoHandle);
    }
    let places_finite = handles.iter().all(|h| h.1.is_finite());
    let finite = places_finite && mesh.positions.iter().all(|p| p.is_finite());
    if !finite || !options.tolerance.is_finite() {
        return Err(DeformError::NonFinite);
    }
    let mut held: Vec<Option<Point3>> = vec![None; count];
    for &(vertex, place) in handles {
        let slot = held
            .get_mut(vertex as usize)
            .ok_or(DeformError::UnknownVertex { vertex })?;
        if slot.replace(place).is_some() {
            return Err(DeformError::HandleTwice { vertex });
        }
    }
    let sides = sides(mesh)?;
    // What hangs together with a handle.
    let mut group: Vec<usize> = (0..count).collect();
    fn first(group: &mut [usize], mut v: usize) -> usize {
        while group[v] != v {
            group[v] = group[group[v]];
            v = group[v];
        }
        v
    }
    for side in &sides {
        let (a, b) = (first(&mut group, side.from), first(&mut group, side.to));
        group[a.max(b)] = a.min(b);
    }
    let mut moves = vec![false; count];
    for v in (0..count).filter(|&v| held[v].is_some()) {
        moves[first(&mut group, v)] = true;
    }
    let moves: Vec<bool> = (0..count).map(|v| moves[first(&mut group, v)]).collect();
    let free: Vec<usize> = (0..count)
        .filter(|&v| moves[v] && held[v].is_none())
        .collect();
    let mut row = vec![usize::MAX; count];
    free.iter().enumerate().for_each(|(k, &v)| row[v] = k);

    // By the handles' middle, so that places far out keep their digits.
    let middle = handles.iter().map(|h| h.1).sum::<Vec3>() / handles.len() as Scalar;
    let held: Vec<Option<Point3>> = held.into_iter().map(|p| p.map(|p| p - middle)).collect();
    let mut triplets = Vec::with_capacity(4 * sides.len());
    for side in &sides {
        let weight = 3.0 * side.weight;
        for (one, other) in [(side.from, side.to), (side.to, side.from)] {
            if row[one] != usize::MAX {
                triplets.push((row[one], row[one], weight));
                if row[other] != usize::MAX {
                    triplets.push((row[one], row[other], -weight));
                }
            }
        }
    }
    let system = SparseMatrix::from_triplets(free.len(), free.len(), &triplets)
        .map_err(DeformError::Numeric)?;

    // Held vertices at their places, the others moved as all the held ones on the whole.
    let start = fitted(&mesh.positions, &held);
    let mut places: Vec<Point3> = (0..count)
        .map(|v| held[v].unwrap_or_else(|| start(mesh.positions[v])))
        .collect();
    let mut turns = 0;
    let mut settled = free.is_empty();
    let (mut rotations, mut energy) = turned(&sides, &places);
    while !settled && turns < options.max_turns {
        turns += 1;
        solve(&system, &sides, &rotations, &row, &free, &mut places)
            .map_err(DeformError::Numeric)?;
        let before = energy;
        (rotations, energy) = turned(&sides, &places);
        // Rounding is as good as nothing.
        let nothing = 1e-24
            * sides
                .iter()
                .map(|s| s.weight.abs() * s.way.length_squared())
                .sum::<Scalar>();
        settled = before - energy <= options.tolerance * before || energy <= nothing;
    }
    let mut out = TriMesh::new(mesh.positions.clone(), mesh.indices.clone());
    for &v in &free {
        out.positions[v] = places[v] + middle;
    }
    for &(vertex, place) in handles {
        out.positions[vertex as usize] = place;
    }
    let untouched = moves.iter().filter(|m| !**m).count();
    Ok((
        out,
        DeformReport {
            turns,
            energy,
            settled,
            untouched,
        },
    ))
}

/// One side of one triangle.
struct SideOf {
    from: usize,
    to: usize,
    /// The third corner.
    apex: usize,
    /// From one end to the other, as the mesh was.
    way: Vec3,
    /// Half the cotangent of the angle across.
    weight: Scalar,
}

fn sides(mesh: &TriMesh) -> Result<Vec<SideOf>, DeformError> {
    let mut out = Vec::with_capacity(mesh.indices.len());
    for (triangle, corners) in mesh.indices.chunks(3).enumerate() {
        let bad = DeformError::DegenerateTriangle { triangle };
        let at = |k: usize| {
            corners
                .get(k)
                .and_then(|&v| Some((v as usize, *mesh.positions.get(v as usize)?)))
        };
        let (Some(a), Some(b), Some(c)) = (at(0), at(1), at(2)) else {
            return Err(bad);
        };
        let doubled = (b.1 - a.1).cross(c.1 - a.1).length();
        let long = (b.1 - a.1)
            .length_squared()
            .max((c.1 - b.1).length_squared())
            .max((a.1 - c.1).length_squared());
        if doubled.is_nan() || doubled <= 1e-12 * long {
            return Err(bad);
        }
        for (from, to, apex) in [(a, b, c), (b, c, a), (c, a, b)] {
            let weight = 0.5 * (from.1 - apex.1).dot(to.1 - apex.1) / doubled;
            out.push(SideOf {
                from: from.0,
                to: to.0,
                apex: apex.0,
                way: to.1 - from.1,
                weight,
            });
        }
    }
    Ok(out)
}

/// The best rotation for each vertex, and the energy with them.
fn turned(sides: &[SideOf], places: &[Point3]) -> (Vec<Mat3>, Scalar) {
    let mut spread = vec![Mat3::ZERO; places.len()];
    for side in sides {
        let now = places[side.to] - places[side.from];
        // Row by the way before, column by the way after.
        let by = side.way * side.weight;
        let outer = Mat3::from_cols(by * now.x, by * now.y, by * now.z);
        for v in [side.from, side.to, side.apex] {
            spread[v] += outer;
        }
    }
    let rotations: Vec<Mat3> = spread.iter().map(nearest_rotation).collect();
    let mut energy = 0.0;
    for side in sides {
        let now = places[side.to] - places[side.from];
        for v in [side.from, side.to, side.apex] {
            energy += side.weight * (now - rotations[v] * side.way).length_squared();
        }
    }
    (rotations, energy.max(0.0))
}

/// The rotation that brings ways nearest to what they became, from the sum of their products (Horn 1987):
/// the unit quaternion for which a symmetric form is greatest.
fn nearest_rotation(spread: &Mat3) -> Mat3 {
    let s = |i: usize, j: usize| spread.col(j)[i];
    let (x, y, z) = (s(0, 0), s(1, 1), s(2, 2));
    let turn = [s(1, 2) - s(2, 1), s(2, 0) - s(0, 2), s(0, 1) - s(1, 0)];
    let (xy, yz, zx) = (s(0, 1) + s(1, 0), s(1, 2) + s(2, 1), s(2, 0) + s(0, 2));
    let mut form = [
        [x + y + z, turn[0], turn[1], turn[2]],
        [turn[0], x - y - z, xy, zx],
        [turn[1], xy, y - x - z, yz],
        [turn[2], zx, yz, z - x - y],
    ];
    let mut axes = [[0.0; 4]; 4];
    (0..4).for_each(|k| axes[k][k] = 1.0);
    let size: Scalar = form
        .iter()
        .flatten()
        .map(|v| v.abs())
        .fold(0.0, Scalar::max);
    // Jacobi's rotations, which take four or five rounds.
    for _ in 0..30 {
        let mut off: Scalar = 0.0;
        for i in 0..4 {
            for j in i + 1..4 {
                off = off.max(form[i][j].abs());
                if form[i][j].abs() <= 1e-300 {
                    continue;
                }
                let theta = (form[j][j] - form[i][i]) / (2.0 * form[i][j]);
                let t = theta.signum() / (theta.abs() + theta.hypot(1.0));
                let c = 1.0 / t.hypot(1.0);
                let s = t * c;
                for row in &mut form {
                    let (a, b) = (row[i], row[j]);
                    (row[i], row[j]) = (c * a - s * b, s * a + c * b);
                }
                let (upper, lower) = form.split_at_mut(j);
                for (a, b) in upper[i].iter_mut().zip(&mut lower[0]) {
                    (*a, *b) = (c * *a - s * *b, s * *a + c * *b);
                }
                for axis in &mut axes {
                    let (a, b) = (axis[i], axis[j]);
                    (axis[i], axis[j]) = (c * a - s * b, s * a + c * b);
                }
            }
        }
        if off <= 1e-16 * size {
            break;
        }
    }
    let best = (1..4).fold(0, |b, k| if form[k][k] > form[b][b] { k } else { b });
    let [w, x, y, z] = [0, 1, 2, 3].map(|k| axes[k][best]);
    if size == 0.0 {
        return Mat3::IDENTITY;
    }
    // The rotation of a unit quaternion.
    Mat3::from_cols(
        Vec3::new(
            1.0 - 2.0 * (y * y + z * z),
            2.0 * (x * y + w * z),
            2.0 * (x * z - w * y),
        ),
        Vec3::new(
            2.0 * (x * y - w * z),
            1.0 - 2.0 * (x * x + z * z),
            2.0 * (y * z + w * x),
        ),
        Vec3::new(
            2.0 * (x * z + w * y),
            2.0 * (y * z - w * x),
            1.0 - 2.0 * (x * x + y * y),
        ),
    )
}

/// The rigid motion that brings the held vertices nearest to their places.
fn fitted(positions: &[Point3], held: &[Option<Point3>]) -> impl Fn(Point3) -> Point3 {
    let pairs = || {
        positions
            .iter()
            .zip(held)
            .filter_map(|(p, h)| Some((*p, (*h)?)))
    };
    let count = pairs().count() as Scalar;
    let from = pairs().map(|p| p.0).sum::<Vec3>() / count;
    let to = pairs().map(|p| p.1).sum::<Vec3>() / count;
    let mut spread = Mat3::ZERO;
    for (p, q) in pairs() {
        let (p, q) = (p - from, q - to);
        spread += Mat3::from_cols(p * q.x, p * q.y, p * q.z);
    }
    let turn = nearest_rotation(&spread);
    move |p| to + turn * (p - from)
}

/// The best places of the free vertices for given rotations.
fn solve(
    system: &SparseMatrix,
    sides: &[SideOf],
    rotations: &[Mat3],
    row: &[usize],
    free: &[usize],
    places: &mut [Point3],
) -> Result<(), NumericError> {
    let mut right = vec![Vec3::ZERO; free.len()];
    for side in sides {
        let ways: Vec3 = [side.from, side.to, side.apex]
            .iter()
            .map(|&v| rotations[v] * side.way)
            .sum();
        for (one, other, way) in [(side.to, side.from, ways), (side.from, side.to, -ways)] {
            if row[one] == usize::MAX {
                continue;
            }
            right[row[one]] += way * side.weight;
            if row[other] == usize::MAX {
                right[row[one]] += places[other] * (3.0 * side.weight);
            }
        }
    }
    let options = ConjugateGradientOptions {
        relative_tolerance: 1e-13,
        max_iterations: None,
    };
    let mut solved = Vec::with_capacity(3);
    for axis in 0..3 {
        let side: Vec<Scalar> = right.iter().map(|r| r[axis]).collect();
        let from: Vec<Scalar> = free.iter().map(|&v| places[v][axis]).collect();
        let solution = conjugate_gradient(system, &side, Some(&from), options)?;
        // Near its rounding it stops gaining: what it has is good to far more than a turn changes.
        let near = solution.relative_residual <= 1e-9;
        solved.push(if near {
            solution.x
        } else {
            solution.converged()?.x
        });
    }
    for (k, &v) in free.iter().enumerate() {
        places[v] = Point3::new(solved[0][k], solved[1][k], solved[2][k]);
    }
    Ok(())
}
