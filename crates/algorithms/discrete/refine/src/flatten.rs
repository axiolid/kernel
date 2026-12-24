//! A piece of mesh laid flat, for texture coordinates and patterns (#130).
//!
//! Two ways, for a piece that is a disc: one component with one boundary and no handles.
//!
//! - [`Flattening::Onto`] puts the boundary on a circle and every other vertex at the mean of its
//!   neighbours (Tutte, "How to draw a graph", 1963). No triangle then turns over or lies on another,
//!   whatever the mesh; angles and sizes are not kept.
//! - [`Flattening::Rigid`] lets the boundary go and keeps triangles as near to their shape as it can,
//!   each turned and no more (Liu, Zhang, Xu, Gotsman and Gortler, "A local/global approach to mesh
//!   parameterization", 2008), from the first as its start. A surface that can be laid flat, is. Of
//!   others triangles may turn over, and the report counts them.

use std::collections::HashMap;

use axiolid_core::{Point2, Scalar, Vec2};
use axiolid_mesh::TriMesh;
use axiolid_numeric::{conjugate_gradient, ConjugateGradientOptions, NumericError, SparseMatrix};

/// How a mesh is laid flat; see the [module](self).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum Flattening {
    /// Onto a disc of the mesh's area, one to one.
    Onto,
    /// With triangles of the shape and size they have, as near as can be.
    #[default]
    Rigid,
}

/// A mesh laid flat.
#[derive(Debug, Clone, PartialEq)]
pub struct Flat {
    /// The place of each vertex; the origin for one that no triangle has.
    pub places: Vec<Point2>,
    /// How many triangles are turned over, or are left without an area.
    pub turned_over: usize,
    /// The largest share by which a triangle is stretched or squeezed along some way: one for none, two
    /// for twice as long or half.
    pub stretch: Scalar,
    /// The rounds of turning triangles and placing vertices.
    pub rounds: usize,
    /// Whether the last round changed the places by less than a millionth. Always so for
    /// [`Flattening::Onto`].
    pub settled: bool,
}

/// Why a mesh was not laid flat.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum FlattenError {
    /// There is nothing to lay flat.
    #[error("the mesh has no triangles")]
    Empty,
    /// A position is not finite.
    #[error("the mesh's positions must be finite")]
    NonFinite,
    /// A triangle has a corner that is not in the mesh, or no area.
    #[error("triangle {triangle} has no area")]
    DegenerateTriangle {
        /// Its place in the index buffer.
        triangle: usize,
    },
    /// An edge has more than two triangles, or two that run along it the same way.
    #[error("an edge of triangle {triangle} is not between two alike")]
    NotManifold {
        /// One of its triangles.
        triangle: usize,
    },
    /// The mesh is no disc: cut it into pieces that are.
    #[error("the mesh is no disc: {pieces} pieces with {boundaries} boundaries and Euler number {euler}")]
    NotADisc {
        /// Its pieces.
        pieces: usize,
        /// Its boundaries.
        boundaries: usize,
        /// Vertices less edges and triangles; one for a disc.
        euler: i64,
    },
    /// The linear system was not solved.
    #[error("the places could not be solved for: {0}")]
    Numeric(NumericError),
}

/// Lay a disc of triangles flat.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_mesh::TriMesh;
/// use axiolid_refine::flatten::{flatten, Flattening};
///
/// // Two walls at a right angle, folded flat at their edge.
/// let corners = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 0.0, 2.0), (1.0, 3.0, 0.0)];
/// let corners = corners.map(|(x, y, z)| Point3::new(x, y, z)).to_vec();
/// let flat = flatten(&TriMesh::new(corners, vec![0, 1, 2, 1, 3, 2]), Flattening::Rigid)?;
/// assert!((flat.places[0].distance(flat.places[3]) - 4.0).abs() < 1e-6);
/// assert!(flat.stretch < 1.0 + 1e-6 && flat.turned_over == 0);
/// # Ok::<(), axiolid_refine::flatten::FlattenError>(())
/// ```
///
/// # Errors
///
/// [`FlattenError`]: a mesh that is no disc of triangles with an area.
pub fn flatten(mesh: &TriMesh, how: Flattening) -> Result<Flat, FlattenError> {
    let disc = Disc::new(mesh)?;
    let mut places = disc.onto()?;
    let (mut rounds, mut settled) = (0, true);
    if how == Flattening::Rigid {
        (rounds, settled) = disc.rigid(&mut places)?;
    }
    let (mut turned_over, mut stretch): (usize, Scalar) = (0, 1.0);
    for shape in &disc.shapes {
        let [a, b, c] = shape.corners.map(|v| places[v]);
        if (b - a).perp_dot(c - a) <= 0.0 {
            turned_over += 1;
        }
        // How far the map from its shape to its place stretches at most and least.
        let form = shape.turned(&places);
        let (near, far) = (
            (form[0] + form[3]).hypot(form[2] - form[1]),
            (form[0] - form[3]).hypot(form[2] + form[1]),
        );
        let (most, least) = (0.5 * (near + far), 0.5 * (near - far).abs());
        stretch = stretch.max(most).max(1.0 / least);
    }
    Ok(Flat {
        places,
        turned_over,
        stretch,
        rounds,
        settled,
    })
}

/// A triangle as it is, laid in the plane: its first corner at the origin, its second along `x`.
struct Shape {
    corners: [usize; 3],
    at: [Point2; 3],
    /// Half the cotangent of the angle across from each side; side `k` goes from corner `k`.
    weights: [Scalar; 3],
}

impl Shape {
    /// The matrix, by rows, that takes the shape to its place.
    fn turned(&self, places: &[Point2]) -> [Scalar; 4] {
        let [a, b, c] = self.corners.map(|v| places[v]);
        let (u, v) = (b - a, c - a);
        let (long, corner) = (self.at[1].x, self.at[2]);
        let first = u / long;
        let second = (v - first * corner.x) / corner.y;
        [first.x, second.x, first.y, second.y]
    }
}

struct Disc {
    count: usize,
    shapes: Vec<Shape>,
    /// The boundary's vertices, round against the triangles' way.
    rim: Vec<usize>,
    /// The boundary's length up to each of them, and all of it.
    along: Vec<Scalar>,
    area: Scalar,
    used: Vec<bool>,
}

impl Disc {
    fn new(mesh: &TriMesh) -> Result<Self, FlattenError> {
        let count = mesh.positions.len();
        if mesh.indices.is_empty() {
            return Err(FlattenError::Empty);
        }
        let mut shapes = Vec::with_capacity(mesh.indices.len() / 3);
        let mut sides: HashMap<(usize, usize), usize> = HashMap::with_capacity(mesh.indices.len());
        let mut group: Vec<usize> = (0..count).collect();
        fn first(group: &mut [usize], mut v: usize) -> usize {
            while group[v] != v {
                group[v] = group[group[v]];
                v = group[v];
            }
            v
        }
        let mut area = 0.0;
        for (triangle, three) in mesh.indices.chunks(3).enumerate() {
            let bad = FlattenError::DegenerateTriangle { triangle };
            if three.len() < 3 || three.iter().any(|&v| v as usize >= count) {
                return Err(bad);
            }
            let corners = [0, 1, 2].map(|k| three[k] as usize);
            let [a, b, c] = corners.map(|v| mesh.positions[v]);
            if !(a.is_finite() && b.is_finite() && c.is_finite()) {
                return Err(FlattenError::NonFinite);
            }
            let long = a.distance(b);
            let doubled = (b - a).cross(c - a).length();
            let most = long.max(b.distance(c)).max(c.distance(a));
            if doubled <= 1e-14 * most * most {
                return Err(bad);
            }
            area += 0.5 * doubled;
            let at = [
                Point2::ZERO,
                Point2::new(long, 0.0),
                Point2::new((c - a).dot(b - a) / long, doubled / long),
            ];
            let weights = [0, 1, 2].map(|k| {
                let across = at[(k + 2) % 3];
                0.5 * (at[k] - across).dot(at[(k + 1) % 3] - across) / doubled
            });
            for k in 0..3 {
                let (from, to) = (corners[k], corners[(k + 1) % 3]);
                if sides.insert((from, to), triangle).is_some() {
                    return Err(FlattenError::NotManifold { triangle });
                }
                let (one, two) = (first(&mut group, from), first(&mut group, to));
                group[one.max(two)] = one.min(two);
            }
            shapes.push(Shape {
                corners,
                at,
                weights,
            });
        }
        let mut used = vec![false; count];
        shapes
            .iter()
            .flat_map(|s| s.corners)
            .for_each(|v| used[v] = true);
        let pieces = (0..count)
            .filter(|&v| used[v] && first(&mut group, v) == v)
            .count();
        // The boundary runs against its triangles, from vertex to vertex.
        let mut open: Vec<(usize, usize)> = sides
            .keys()
            .filter(|(a, b)| !sides.contains_key(&(*b, *a)))
            .map(|&(a, b)| (b, a))
            .collect();
        open.sort_unstable();
        let edges = (sides.len() + open.len()) / 2;
        let vertices = used.iter().filter(|u| **u).count();
        let euler = vertices as i64 - edges as i64 + shapes.len() as i64;
        let on: HashMap<usize, usize> = open.iter().copied().collect();
        let (mut boundaries, mut seen, mut rim) = (0, vec![false; count], Vec::new());
        for &(start, _) in &open {
            if seen[start] {
                continue;
            }
            boundaries += 1;
            let mut at = start;
            while !seen[at] {
                seen[at] = true;
                rim.push(at);
                at = on.get(&at).copied().unwrap_or(start);
            }
        }
        // A vertex the boundary passes twice is left out of `on` once.
        if pieces != 1 || boundaries != 1 || euler != 1 || on.len() != open.len() {
            return Err(FlattenError::NotADisc {
                pieces,
                boundaries,
                euler,
            });
        }
        // The way of the triangles, so that they come out facing up.
        rim.reverse();
        let mut along = vec![0.0];
        for k in 0..rim.len() {
            let step = mesh.positions[rim[k]].distance(mesh.positions[rim[(k + 1) % rim.len()]]);
            along.push(along[k] + step);
        }
        Ok(Self {
            count,
            shapes,
            rim,
            along,
            area,
            used,
        })
    }

    /// The boundary on a circle, by its lengths, and each vertex within at the mean of those beside it.
    fn onto(&self) -> Result<Vec<Point2>, FlattenError> {
        let radius = (self.area / core::f64::consts::PI).sqrt();
        let mut places = vec![Point2::ZERO; self.count];
        let mut row = vec![usize::MAX; self.count];
        let whole = self.along[self.rim.len()];
        for (&v, along) in self.rim.iter().zip(&self.along) {
            places[v] = Vec2::from_angle(core::f64::consts::TAU * along / whole) * radius;
            row[v] = usize::MAX - 1;
        }
        let within: Vec<usize> = (0..self.count)
            .filter(|&v| self.used[v] && row[v] == usize::MAX)
            .collect();
        within.iter().enumerate().for_each(|(k, &v)| row[v] = k);
        if within.is_empty() {
            return Ok(places);
        }
        let mut triplets = Vec::new();
        let mut right = vec![Vec2::ZERO; within.len()];
        // Every edge within has two triangles and is met from both its ends.
        for shape in &self.shapes {
            for k in 0..3 {
                let (from, to) = (shape.corners[k], shape.corners[(k + 1) % 3]);
                if row[from] < within.len() {
                    triplets.push((row[from], row[from], 1.0));
                    if row[to] < within.len() {
                        triplets.push((row[from], row[to], -1.0));
                    } else {
                        right[row[from]] += places[to];
                    }
                }
            }
        }
        let system = SparseMatrix::from_triplets(within.len(), within.len(), &triplets)
            .map_err(FlattenError::Numeric)?;
        let solved = solved(&system, &right, None)?;
        for (&v, p) in within.iter().zip(solved) {
            places[v] = p;
        }
        Ok(places)
    }

    /// Turn each triangle to its place and put the vertices to all of them, by turns, until it settles.
    fn rigid(&self, places: &mut [Point2]) -> Result<(usize, bool), FlattenError> {
        // One vertex stays: the others are told by it.
        let stays = self.rim[0];
        let mut row = vec![usize::MAX; self.count];
        let free: Vec<usize> = (0..self.count)
            .filter(|&v| self.used[v] && v != stays)
            .collect();
        free.iter().enumerate().for_each(|(k, &v)| row[v] = k);
        let mut triplets = Vec::with_capacity(12 * self.shapes.len());
        for shape in &self.shapes {
            for k in 0..3 {
                let (a, b, w) = (
                    row[shape.corners[k]],
                    row[shape.corners[(k + 1) % 3]],
                    shape.weights[k],
                );
                for (one, other) in [(a, b), (b, a)] {
                    if one != usize::MAX {
                        triplets.push((one, one, w));
                        if other != usize::MAX {
                            triplets.push((one, other, -w));
                        }
                    }
                }
            }
        }
        let system = SparseMatrix::from_triplets(free.len(), free.len(), &triplets)
            .map_err(FlattenError::Numeric)?;
        let size = self.area.sqrt();
        let origin = places[stays];
        places.iter_mut().for_each(|p| *p -= origin);
        for round in 1..=500 {
            let mut right = vec![Vec2::ZERO; free.len()];
            for shape in &self.shapes {
                // The rotation nearest to the map: the part of it that keeps the plane's sense.
                let form = shape.turned(places);
                let turn = Vec2::new(form[0] + form[3], form[2] - form[1]).normalize_or(Vec2::X);
                for k in 0..3 {
                    let (from, to) = (shape.corners[k], shape.corners[(k + 1) % 3]);
                    let way = turn.rotate(shape.at[(k + 1) % 3] - shape.at[k]) * shape.weights[k];
                    if row[from] != usize::MAX {
                        right[row[from]] -= way;
                    }
                    if row[to] != usize::MAX {
                        right[row[to]] += way;
                    }
                }
            }
            let from: Vec<Point2> = free.iter().map(|&v| places[v]).collect();
            let solved = solved(&system, &right, Some(&from))?;
            let mut moved: Scalar = 0.0;
            for ((&v, was), now) in free.iter().zip(from).zip(solved) {
                moved = moved.max(was.distance(now));
                places[v] = now;
            }
            if moved <= 1e-6 * size {
                return Ok((round, true));
            }
        }
        Ok((500, false))
    }
}

fn solved(
    system: &SparseMatrix,
    right: &[Vec2],
    from: Option<&[Point2]>,
) -> Result<Vec<Point2>, FlattenError> {
    let options = ConjugateGradientOptions {
        relative_tolerance: 1e-12,
        max_iterations: None,
    };
    let mut axes = Vec::with_capacity(2);
    for axis in 0..2 {
        let side: Vec<Scalar> = right.iter().map(|r| r[axis]).collect();
        let start: Option<Vec<Scalar>> = from.map(|f| f.iter().map(|p| p[axis]).collect());
        let solution = conjugate_gradient(system, &side, start.as_deref(), options)
            .map_err(FlattenError::Numeric)?;
        let near = solution.relative_residual <= 1e-9;
        axes.push(if near {
            solution.x
        } else {
            solution.converged().map_err(FlattenError::Numeric)?.x
        });
    }
    Ok(axes[0]
        .iter()
        .zip(&axes[1])
        .map(|(x, y)| Point2::new(*x, *y))
        .collect())
}
