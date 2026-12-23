//! Triangle meshes cut where they meet, exactly (ADR 0117).
//!
//! [`MeshArrangement`] takes any number of triangle meshes, open or closed, that may cross
//! themselves and each other, overlap in a plane or touch, and cuts their triangles into *cells*:
//! triangles that meet in whole edges and corners only. A cell where triangles overlap is one cell
//! that lists them all. For each cell it knows how often each mesh winds round the points on either
//! side. What is wanted is then read off:
//!
//! - [`MeshArrangement::pieces`]: a mesh taken apart along the others;
//! - [`MeshArrangement::part`]: the part of a mesh, open or closed, inside, outside or on the others;
//! - [`MeshArrangement::solid`]: the closed surface about the points a rule on the winding numbers
//!   picks: unions, intersections and differences of any number of solids, and a solid that crosses
//!   itself made one that does not.
//!
//! [`split`], [`clip`] and [`resolve`] are these for the usual cases.
//!
//! ```
//! use axiolid_contracts::ExecutionOptions;
//! use axiolid_core::{Point3, Tolerance};
//! use axiolid_exact_arrangement::PairBudget;
//! use axiolid_mesh::TriMesh;
//! use axiolid_mesh_arrangement::MeshArrangement;
//!
//! let corner = |at: f64| {
//!     let p = |x: f64, y: f64, z: f64| Point3::new(at + x, at + y, at + z);
//!     let points = vec![p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), p(0.0, 4.0, 0.0), p(0.0, 0.0, 4.0)];
//!     TriMesh::new(points, vec![0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3])
//! };
//! let solids = [corner(0.0), corner(1.0), corner(-1.0)];
//! let mut budget = PairBudget::new(10_000, "triangle pairs");
//! let options = ExecutionOptions::new(Tolerance::METRE);
//! let all = MeshArrangement::new(&solids.each_ref(), &mut budget, &options)?;
//! // The points in the first, in the second and not in the third, which the second's corner is past.
//! let some = all.solid(|w| w[0] > 0 && w[1] > 0 && w[2] <= 0);
//! // It has the second one's corner and the first one's slope.
//! assert!(some.mesh.positions.contains(&Point3::ONE));
//! assert_eq!(some.mesh.positions.len(), 4);
//! # Ok::<(), axiolid_contracts::GeomError>(())
//! ```
//!
//! # What is exact
//!
//! Which triangles meet, in what order the points lie along a cut, which points are one, and every
//! winding number are decided on exact coordinates. A corner of the input keeps its coordinates bit
//! for bit; one that is made is rounded once, each coordinate to the nearest `f64`. Corners that
//! round to one place become one, and cells they leave without three corners are dropped and
//! counted. Rounding can fold a cell narrower than a few units in the last place: a result is closed
//! where it should be, but may cross itself within that distance.

mod build;
mod extract;
mod pairs;
mod planar;
mod pool;
mod winding;

use axiolid_contracts::{ExecutionOptions, GeomResult};
use axiolid_core::Point3;
use axiolid_exact_arrangement::PairBudget;
use axiolid_mesh::TriMesh;

pub use extract::{clip, half_space, resolve, split, Extracted, Place, Side};

/// A triangle of the input, with an inside.
#[derive(Debug, Clone)]
pub(crate) struct Triangle {
    corners: [Point3; 3],
    ids: [u32; 3],
    /// The axis it is seen along.
    axis: usize,
    mesh: u32,
    index: u32,
}

/// A triangle of the input over a cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Cover {
    /// Its mesh, in the order given.
    pub mesh: u32,
    /// Its number in that mesh.
    pub triangle: u32,
    /// Whether its corners turn as the cell's.
    pub up: bool,
}

/// A triangle no other cuts.
#[derive(Debug, Clone)]
struct Cell {
    /// Its corners in [`MeshArrangement::points`], counter-clockwise from above.
    corners: [u32; 3],
    /// The axis that points up from it.
    axis: u8,
    /// The triangles over it, among those that have an inside.
    over: Vec<u32>,
    covers: Vec<Cover>,
}

/// What an arrangement says of one cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CellView<'a> {
    /// Its corners in [`MeshArrangement::points`]. They turn counter-clockwise seen from above.
    pub corners: [u32; 3],
    /// The triangles over it, at least one.
    pub covers: &'a [Cover],
    /// How often each mesh winds round the points just above it.
    pub above: &'a [i32],
    /// How often each mesh winds round the points just below it.
    pub below: &'a [i32],
}

/// Meshes cut where they meet.
#[derive(Debug, Clone)]
pub struct MeshArrangement {
    meshes: usize,
    points: Vec<Point3>,
    cells: Vec<Cell>,
    above: Vec<i32>,
    below: Vec<i32>,
    flat: usize,
}

impl MeshArrangement {
    /// Cut `meshes` where they meet themselves and each other.
    ///
    /// Winding numbers are those of closed meshes: one for a point inside a solid whose triangles
    /// turn counter-clockwise from outside. For a mesh with a boundary they mean nothing.
    ///
    /// Each pair of triangles whose boxes meet counts against `budget`, and each pair of cuts in one
    /// plane. Triangles whose corners lie in a line are left out ([`Self::flat_triangles`]).
    ///
    /// # Errors
    ///
    /// Refuses corners that are missing or not finite, coordinates so large that a cut overflows,
    /// what exceeds the budget, and stops when cancelled.
    pub fn new(
        meshes: &[&TriMesh],
        budget: &mut PairBudget,
        options: &ExecutionOptions,
    ) -> GeomResult<Self> {
        build::build(meshes, budget, options)
    }

    /// The corners of the cells, each coordinate rounded once. Two may round to one place.
    #[must_use]
    pub fn points(&self) -> &[Point3] {
        &self.points
    }

    /// How many triangles of the input had their corners in a line.
    #[must_use]
    pub const fn flat_triangles(&self) -> usize {
        self.flat
    }

    /// The number of cells.
    #[must_use]
    pub const fn cell_count(&self) -> usize {
        self.cells.len()
    }

    /// The cells.
    pub fn cells(&self) -> impl ExactSizeIterator<Item = CellView<'_>> {
        let n = self.meshes;
        self.cells
            .iter()
            .enumerate()
            .map(move |(k, cell)| CellView {
                corners: cell.corners,
                covers: &cell.covers,
                above: &self.above[k * n..][..n],
                below: &self.below[k * n..][..n],
            })
    }
}
