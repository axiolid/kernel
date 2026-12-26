//! Level-set extraction: a closed manifold mesh from a scalar field.
//!
//! # Why tetrahedra rather than cubes
//!
//! Classic marching cubes is not manifold. Its 256-entry table has
//! genuinely ambiguous face configurations: two diagonally opposite
//! corners inside the level, and the other two outside, can be joined in
//! two different ways. Neighbouring cells that resolve the same shared
//! face differently leave a hole, and the result is neither closed nor
//! two-manifold. Fixing that needs the disambiguated MC33 table plus a
//! consistent face-resolution rule.
//!
//! This module decomposes each cell into six tetrahedra instead. A
//! tetrahedron has four corners and therefore sixteen sign patterns, none
//! of which is ambiguous: the surface crosses either three edges (one
//! triangle) or four (two triangles), and the decomposition is forced.
//!
//! The decomposition used is Kuhn's: six tetrahedra sharing the cell's
//! main diagonal, one per permutation of the three axes. Each cell face is
//! then split along the diagonal joining the two corners that differ in
//! both of that face's coordinates -- and because that choice depends only
//! on the global grid indices, the cell on the other side of the face
//! splits it exactly the same way. Watertightness is therefore structural
//! rather than a property of a table that must be kept correct.
//!
//! The cost is more triangles than marching cubes for the same grid, and a
//! slight directional bias from the diagonal. That is the price of the
//! guarantee, and the guarantee is what this contract is for.
//!
//! # What this is not
//!
//! Extraction is an approximation. The mesh interpolates the field
//! linearly along each edge, so a curved surface is faceted and the error
//! shrinks with the grid, it does not vanish. This is not a certified
//! path and does not claim to be.
//!
//! # Exact tangency
//!
//! A level set can pass exactly through a grid sample -- a unit sphere in a
//! half-extent of 1.4 does it at several edge lengths. Every edge meeting
//! that sample then crosses at the same point, the triangles between those
//! crossings collapse, and the surface tears.
//!
//! This is resolved by simulation of simplicity rather than by special
//! cases: symbolically each sample carries its own positive infinitesimal,
//! so no sample sits exactly at the level and every crossing is strictly
//! interior to its edge. See `SOS_DELTA` for the numeric stand-in and why
//! its magnitude matters.

use ahash::AHashMap;

use axiolid_core::{Aabb, Point3, Scalar, Vec3};
use axiolid_mesh::TriMesh;
use axiolid_spatial::{Octree, OctreeRefine};

/// Why a level set could not be extracted.
#[derive(Debug, thiserror::Error, PartialEq)]
#[non_exhaustive]
pub enum LevelSetError {
    /// The requested edge length is not a usable spacing.
    #[error("edge length {0} is not a positive finite length")]
    InvalidEdgeLength(Scalar),
    /// The bounds are empty or not finite.
    #[error("bounds are empty or non-finite along at least one axis")]
    InvalidBounds,
    /// The level itself is not a finite value.
    #[error("level {0} is not finite")]
    InvalidLevel(Scalar),
    /// The field never crosses the level inside the bounds.
    ///
    /// Reported rather than answered with an empty mesh: a caller asking
    /// for a surface that is not there has a bug upstream, and a
    /// zero-triangle result looks like a successful extraction of nothing.
    #[error("the field does not cross level {level} anywhere in the bounds")]
    NoCrossing {
        /// The level that was searched for.
        level: Scalar,
    },
    /// The field returned a non-finite sample.
    #[error("the field returned a non-finite value at {point:?}")]
    NonFiniteSample {
        /// Where the field misbehaved.
        point: Point3,
    },
    /// The requested grid exceeds the sample budget.
    #[error("the requested grid needs {requested} samples, over the {limit} budget")]
    BudgetExceeded {
        /// Samples the request would have taken.
        requested: usize,
        /// The cap that was not raised.
        limit: usize,
    },
    /// The stated bound on how fast the field changes is no such bound.
    #[error("steepness {0} is not a non-negative finite number")]
    InvalidSteepness(Scalar),
}

/// Numeric stand-in for the infinitesimal in the simulation-of-simplicity
/// rule: how far a crossing is held clear of either end of its edge.
///
/// The magnitude is bounded from both sides, and both bounds were found by
/// measurement rather than chosen:
///
/// - Too small and the fix does nothing useful. At `1e-6` the triangles it
///   creates have a doubled area around `1e-27`, below the audit's
///   `tolerance^4` degeneracy threshold, so they are still counted as
///   degenerate and the mesh still reads as open. The perturbation has to
///   clear modelling tolerance to be a feature rather than dust.
/// - Too large and it stops being an infinitesimal: it would move vertices
///   far enough to compete with the tessellation error itself.
///
/// `1e-3` of an edge sits between those: a shift of at most
/// `1e-3 * edge_length`, which is smaller than the `edge^2/8` chord error
/// by orders of magnitude at every usable resolution, and large enough that
/// two crossings never round together.
const SOS_DELTA: Scalar = 1.0e-3;

/// Upper bound on samples taken, so a fine edge length on large bounds is
/// refused instead of exhausting memory.
const MAX_SAMPLES: usize = 64_000_000;

/// The six Kuhn tetrahedra of a unit cell, as corner indices.
///
/// Corner `i` has bits `(x, y, z)` with x least significant, so corner 0 is
/// the minimum and corner 7 the maximum. Every tetrahedron runs from 0 to 7
/// along a different axis order, which is what makes the shared faces agree
/// between neighbouring cells.
const KUHN_TETRAHEDRA: [[usize; 4]; 6] = [
    [0, 1, 3, 7],
    [0, 1, 5, 7],
    [0, 2, 3, 7],
    [0, 2, 6, 7],
    [0, 4, 5, 7],
    [0, 4, 6, 7],
];

/// Extract the level set of a scalar field as a closed manifold mesh.
///
/// `field` is sampled on a regular grid spanning `bounds`. The surface is
/// where `field` equals `level`; the convention is that lower values are
/// inside, so triangle winding puts the outward normal toward higher
/// values.
///
/// The bounds are padded by one cell on every side and the field is forced
/// to read as outside on that shell. Without it a surface reaching the edge
/// of the bounds would be cut, leaving an open border -- and the closedness
/// guarantee would be false exactly when the caller's bounds were tight.
///
/// # Errors
///
/// Refuses a non-positive edge length, empty or non-finite bounds, a
/// non-finite level, a field that returns a non-finite sample, a grid over
/// the sample budget, and a field that never crosses the level.
pub fn level_set<F>(
    field: F,
    bounds: Aabb,
    edge_length: Scalar,
    level: Scalar,
) -> Result<TriMesh, LevelSetError>
where
    F: Fn(Point3) -> Scalar,
{
    let grid = Grid::new(bounds, edge_length, level)?;
    let requested = grid
        .node_count()
        .filter(|&count| count <= MAX_SAMPLES)
        .ok_or(LevelSetError::BudgetExceeded {
            requested: grid.node_count().unwrap_or(usize::MAX),
            limit: MAX_SAMPLES,
        })?;
    // Sample once. The field is a caller closure and may be expensive, so
    // it is never evaluated twice for the same grid point.
    let mut samples = vec![0.0 as Scalar; requested];
    for (node, sample) in samples.iter_mut().enumerate() {
        *sample = grid.sample(&field, level, node)?;
    }
    let [nx, ny, nz] = grid.counts.map(|count| count - 1);
    let cells = (0..nz).flat_map(|k| (0..ny).flat_map(move |j| (0..nx).map(move |i| [i, j, k])));
    grid.mesh(cells, |node| samples[node], level)
}

/// [`level_set`] of a field known to change by no more than `steepness` per unit
/// of length, by asking it only near the surface (#206).
///
/// The mesh is the one [`level_set`] gives, to the last bit. A value at the middle of
/// a block of cells that is farther from the level than the field can come within
/// the block rules the whole block out, so the samples taken go with the surface and
/// not with the volume: a sphere on a grid of 150 cells a side takes an eighteenth of
/// them. Grids too large for [`level_set`] work too, the limit being on the samples
/// taken.
///
/// A distance, signed or not, has a steepness of 1; so has the smaller or the larger
/// of several distances. A field steeper than stated gives a mesh with holes in it or
/// parts missing, and nothing here can tell: where no bound is known, use [`level_set`].
///
/// # Errors
///
/// Those of [`level_set`], a non-finite sample only where one is taken, and
/// [`LevelSetError::InvalidSteepness`].
pub fn level_set_bounded<F>(
    field: F,
    steepness: Scalar,
    bounds: Aabb,
    edge_length: Scalar,
    level: Scalar,
) -> Result<TriMesh, LevelSetError>
where
    F: Fn(Point3) -> Scalar,
{
    if !steepness.is_finite() || steepness < 0.0 {
        return Err(LevelSetError::InvalidSteepness(steepness));
    }
    let grid = Grid::new(bounds, edge_length, level)?;
    if grid.node_count().is_none() {
        return Err(LevelSetError::BudgetExceeded {
            requested: usize::MAX,
            limit: MAX_SAMPLES,
        });
    }
    let mut taken = 0usize;
    let mut spend = || {
        taken += 1;
        if taken > MAX_SAMPLES {
            Err(LevelSetError::BudgetExceeded {
                requested: taken,
                limit: MAX_SAMPLES,
            })
        } else {
            Ok(())
        }
    };
    let cells = grid.counts.map(|count| count - 1);
    let tree = Octree::try_refine(cells, |block| {
        // Eight corners decide a single cell as cheaply as one middle does.
        if block.size == 1 {
            return Ok(OctreeRefine::Full);
        }
        spend()?;
        let half = 0.5 * block.size as Scalar;
        let middle =
            grid.origin + Vec3::from(block.corner.map(|c| c as Scalar + half)) * edge_length;
        let value = field(middle) - level;
        // The farthest corner, and more than the arithmetic here and in a field's
        // own distance can be off by.
        let reach = steepness * edge_length * half * 3.0f64.sqrt();
        let size = middle.abs().max_element().max(level.abs()) + reach;
        let clear = value.abs() > reach + 1e-9 * reach + 1e-12 * size * steepness.max(1.0);
        // The outermost nodes read as outside whatever the field says there, so a
        // block that reaches them has the surface in it where the field is inside.
        let shell =
            (0..3).any(|k| block.corner[k] == 0 || block.corner[k] + block.size >= cells[k]);
        Ok(if clear && (value > 0.0 || !shell) {
            OctreeRefine::Empty
        } else {
            OctreeRefine::Split
        })
    })?;
    // In the order of the plain grid, which numbers the vertices.
    let mut near: Vec<[usize; 3]> = tree.blocks().map(|block| block.corner).collect();
    near.sort_unstable_by_key(|&[i, j, k]| (k, j, i));
    let mut samples: AHashMap<usize, Scalar> = AHashMap::new();
    for &cell in &near {
        for node in grid.corners(cell) {
            if let std::collections::hash_map::Entry::Vacant(place) = samples.entry(node) {
                spend()?;
                place.insert(grid.sample(&field, level, node)?);
            }
        }
    }
    grid.mesh(near.into_iter(), |node| samples[&node], level)
}

/// The nodes the field is asked at, one cell more on every side than the bounds.
struct Grid {
    /// Nodes along each axis.
    counts: [usize; 3],
    origin: Point3,
    edge_length: Scalar,
}

impl Grid {
    fn new(bounds: Aabb, edge_length: Scalar, level: Scalar) -> Result<Self, LevelSetError> {
        if !edge_length.is_finite() || edge_length <= 0.0 {
            return Err(LevelSetError::InvalidEdgeLength(edge_length));
        }
        if !level.is_finite() {
            return Err(LevelSetError::InvalidLevel(level));
        }
        let (min, max) = (bounds.min, bounds.max);
        if !min.is_finite()
            || !max.is_finite()
            || max.x <= min.x
            || max.y <= min.y
            || max.z <= min.z
        {
            return Err(LevelSetError::InvalidBounds);
        }
        // One padding cell each side, so a surface touching the bounds still
        // closes instead of being clipped into an open sheet.
        let count = |span: Scalar| ((span / edge_length).ceil() as usize).saturating_add(3);
        Ok(Self {
            counts: [
                count(max.x - min.x),
                count(max.y - min.y),
                count(max.z - min.z),
            ],
            origin: min - Vec3::splat(edge_length),
            edge_length,
        })
    }

    /// `None` where they are more than can be counted.
    fn node_count(&self) -> Option<usize> {
        let [x, y, z] = self.counts;
        x.checked_mul(y)?.checked_mul(z)
    }

    /// The nodes at a cell's corners, bit 0 of a corner's number along x.
    fn corners(&self, [i, j, k]: [usize; 3]) -> [usize; 8] {
        core::array::from_fn(|bit| {
            let (dx, dy, dz) = (bit & 1, (bit >> 1) & 1, (bit >> 2) & 1);
            ((k + dz) * self.counts[1] + j + dy) * self.counts[0] + i + dx
        })
    }

    /// The field at a node, less the level.
    fn sample(
        &self,
        field: &impl Fn(Point3) -> Scalar,
        level: Scalar,
        node: usize,
    ) -> Result<Scalar, LevelSetError> {
        let [nx, ny, nz] = self.counts;
        let at = [node % nx, (node / nx) % ny, node / (nx * ny)];
        if (0..3).any(|k| at[k] == 0 || at[k] == [nx, ny, nz][k] - 1) {
            // Forced outside: this is what closes a surface that would
            // otherwise run off the edge of the grid.
            return Ok(1.0);
        }
        let point = grid_point(node, &self.counts, self.origin, self.edge_length);
        let raw = field(point);
        if raw.is_finite() {
            Ok(raw - level)
        } else {
            Err(LevelSetError::NonFiniteSample { point })
        }
    }

    /// The triangles in `cells`, which must come in the grid's order.
    fn mesh(
        &self,
        cells: impl Iterator<Item = [usize; 3]>,
        sample: impl Fn(usize) -> Scalar,
        level: Scalar,
    ) -> Result<TriMesh, LevelSetError> {
        let mut positions: Vec<Point3> = Vec::new();
        let mut indices: Vec<u32> = Vec::new();
        // Keyed by the two grid samples an intersection lies between, so both
        // tetrahedra sharing that edge reuse one vertex. This welding is what
        // makes the result closed rather than a soup of disconnected triangles.
        let mut vertices: AHashMap<(usize, usize), u32> = AHashMap::new();
        // A second index, keyed by exact position bits. Two DIFFERENT edges can
        // cross at the same point -- when a crossing lands on a shared grid
        // corner, for instance -- and giving that point two vertex ids collapses
        // the incident triangles to zero area. Dropping those then tears a hole,
        // which is how this first showed up: 36 exactly-zero-area faces and 48
        // unmatched boundary edges. Welding by position removes the cause.
        let mut welded: AHashMap<[u64; 3], u32> = AHashMap::new();
        for cell in cells {
            let corners = self.corners(cell);
            let values = corners.map(&sample);
            for tetrahedron in KUHN_TETRAHEDRA {
                emit_tetrahedron(
                    tetrahedron.map(|corner| corners[corner]),
                    tetrahedron.map(|corner| values[corner]),
                    &self.counts,
                    self.origin,
                    self.edge_length,
                    &mut positions,
                    &mut indices,
                    &mut vertices,
                    &mut welded,
                );
            }
        }
        if indices.is_empty() {
            return Err(LevelSetError::NoCrossing { level });
        }
        Ok(TriMesh::new(positions, indices))
    }
}

/// Emit the triangles of one tetrahedron.
#[allow(clippy::too_many_arguments)]
fn emit_tetrahedron(
    nodes: [usize; 4],
    values: [Scalar; 4],
    counts: &[usize; 3],
    origin: Point3,
    edge_length: Scalar,
    positions: &mut Vec<Point3>,
    indices: &mut Vec<u32>,
    vertices: &mut AHashMap<(usize, usize), u32>,
    welded: &mut AHashMap<[u64; 3], u32>,
) {
    // A sample exactly at the level would make an edge both crossing and
    // not crossing depending on which side asks, so the rule has to be
    // global rather than per-tetrahedron. Strictly-negative is inside:
    // a grid point sitting exactly ON the surface then reads as outside
    // from every tetrahedron that touches it, and the surface passes
    // between grid points instead of through one. That keeps every
    // crossing strictly interior to its edge, which is what stops two
    // edges of one tetrahedron interpolating to the same position.
    let inside = values.map(|value| value < 0.0);
    let value_at = |node: usize| {
        let slot = nodes.iter().position(|&n| n == node);
        values[slot.unwrap_or_default()]
    };
    let count = inside.iter().filter(|&&flag| flag).count();
    if count == 0 || count == 4 {
        return;
    }

    let mut interpolate = |a: usize, b: usize, positions: &mut Vec<Point3>| -> u32 {
        let key = if a < b { (a, b) } else { (b, a) };
        if let Some(&existing) = vertices.get(&key) {
            return existing;
        }
        let (va, vb) = (value_at(key.0), value_at(key.1));
        let (pa, pb) = (
            grid_point(key.0, counts, origin, edge_length),
            grid_point(key.1, counts, origin, edge_length),
        );
        // Guard the coincident-value case: without it a flat region of the
        // field divides by zero and produces a non-finite vertex.
        let span = vb - va;
        let raw = if span.abs() > Scalar::EPSILON {
            (-va / span).clamp(0.0, 1.0)
        } else {
            0.5
        };
        // Simulation of simplicity, applied to the crossing parameter.
        //
        // Symbolically every sample carries its own positive infinitesimal,
        // `v_i + e^i`, so no sample is ever exactly at the level. A sample
        // that reads as an exact zero therefore yields a crossing that is
        // infinitesimally along its edge rather than exactly at its
        // endpoint, and `t` is never exactly 0 or 1.
        //
        // This matters because a crossing AT a grid point is shared by every
        // edge meeting there: distinct edges produce one coincident vertex,
        // the triangles between them collapse to zero area, and the surface
        // is left with unmatched edges. Keeping the crossing strictly
        // interior to its edge gives each edge its own vertex and keeps the
        // result closed.
        //
        // `SOS_DELTA` is the numeric stand-in for the infinitesimal: small
        // enough that it moves a vertex by at most `SOS_DELTA * edge_length`
        // (well under any usable tolerance), large enough that two crossings
        // on different edges cannot round to the same position -- the defect
        // that a `Scalar::MIN_POSITIVE` offset produced, where the two points
        // differed in bits but not in geometry.
        //
        // The edge key is index-ordered, so both tetrahedra sharing an edge
        // compute the same `t` from the same pair and agree on the vertex.
        // The perturbation is a function of the edge alone, which is what
        // keeps it consistent across the whole grid.
        let t = raw.clamp(SOS_DELTA, 1.0 - SOS_DELTA);
        let point = pa + (pb - pa) * t;
        let bits = [point.x.to_bits(), point.y.to_bits(), point.z.to_bits()];
        let index = match welded.get(&bits) {
            Some(&existing) => existing,
            None => {
                let fresh = positions.len() as u32;
                positions.push(point);
                welded.insert(bits, fresh);
                fresh
            }
        };
        vertices.insert(key, index);
        index
    };

    // Order the corners so the inside ones come first. The crossing pattern
    // then depends only on how many are inside.
    let mut ordered = [0usize; 4];
    let (mut head, mut tail) = (0, 3);
    for (slot, &node) in nodes.iter().enumerate() {
        if inside[slot] {
            ordered[head] = node;
            head += 1;
        } else {
            ordered[tail] = node;
            tail = tail.wrapping_sub(1);
        }
    }

    // Orient from the field, not from one corner. The direction from the
    // inside corners' centroid to the outside corners' centroid is the
    // local outward direction, and unlike a single corner it stays well
    // conditioned when the tetrahedron is thin.
    let centroid = |nodes: &[usize]| {
        let mut sum = Point3::ZERO;
        for &node in nodes {
            sum += grid_point(node, counts, origin, edge_length);
        }
        sum / (nodes.len() as Scalar)
    };
    let outward = centroid(&ordered[count..]) - centroid(&ordered[..count]);

    match count {
        // One corner inside: a triangle separating it from the other three.
        1 => {
            let a = interpolate(ordered[0], ordered[1], positions);
            let b = interpolate(ordered[0], ordered[2], positions);
            let c = interpolate(ordered[0], ordered[3], positions);
            push_oriented(indices, positions, [a, b, c], outward);
        }
        // Three inside is the mirror image: one corner outside.
        3 => {
            let a = interpolate(ordered[3], ordered[0], positions);
            let b = interpolate(ordered[3], ordered[1], positions);
            let c = interpolate(ordered[3], ordered[2], positions);
            push_oriented(indices, positions, [a, b, c], outward);
        }
        // Two inside, two outside: the surface cuts four edges, giving a
        // quadrilateral split into two triangles.
        _ => {
            let a = interpolate(ordered[0], ordered[2], positions);
            let b = interpolate(ordered[0], ordered[3], positions);
            let c = interpolate(ordered[1], ordered[3], positions);
            let d = interpolate(ordered[1], ordered[2], positions);
            push_oriented(indices, positions, [a, b, c], outward);
            push_oriented(indices, positions, [a, c, d], outward);
        }
    }
}

/// Append a triangle wound so its normal follows `outward`.
///
/// `outward` runs from the inside corners toward the outside ones, so it is
/// the field's own local direction of increase. Deciding orientation from
/// that rather than from a single corner keeps neighbouring tetrahedra
/// agreeing even when one of them is thin.
fn push_oriented(indices: &mut Vec<u32>, positions: &[Point3], triangle: [u32; 3], outward: Vec3) {
    let [a, b, c] = triangle;
    // A degenerate triangle has no orientation to fix and would only add a
    // zero-area face, so it is dropped rather than emitted.
    if a == b || b == c || a == c {
        return;
    }
    let (pa, pb, pc) = (
        positions[a as usize],
        positions[b as usize],
        positions[c as usize],
    );
    let normal = (pb - pa).cross(pc - pa);
    if normal.dot(outward) >= 0.0 {
        indices.extend_from_slice(&[a, b, c]);
    } else {
        indices.extend_from_slice(&[a, c, b]);
    }
}

/// Recover a grid point from its flat sample index.
fn grid_point(index: usize, counts: &[usize; 3], origin: Point3, edge_length: Scalar) -> Point3 {
    let i = index % counts[0];
    let j = (index / counts[0]) % counts[1];
    let k = index / (counts[0] * counts[1]);
    Point3::new(
        origin.x + (i as Scalar) * edge_length,
        origin.y + (j as Scalar) * edge_length,
        origin.z + (k as Scalar) * edge_length,
    )
}
