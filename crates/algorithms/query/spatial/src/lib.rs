#![forbid(unsafe_code)]

//! Spatial acceleration contracts.
//!
//! # What this crate provides
//!
//! Three indices, all deterministic:
//!
//! - [`Bvh`] over bounded *objects* -- triangles, solids, anything with an
//!   AABB. Adapts to how geometry is distributed, so empty space costs
//!   nothing. This is what clash, ray casting, and healing use.
//! - [`PointIndex`] over *points*, on a uniform grid. Exact KNN and radius
//!   search for scattered samples, where every query has the same radius and
//!   cell arithmetic beats tree descent.
//!
//! - [`Octree`] over the *cells* of a grid, most of them empty. A caller that
//!   can rule out whole blocks never visits the cells in them, as the
//!   adaptive extraction of `axiolid-levelset` does (#206).
//!
//! A k-d tree, GPU broad phase, or foreign index can implement the same
//! [`SpatialIndex`] callback API as the BVH. None is provided here: another
//! structure should arrive with a measured workload that needs it, not before.
//!
//! Narrow-phase geometry remains outside the index: these answer *which
//! candidates*, never *what the intersection is*.
//!
//! Beside the indices, [`barycentric`] locates a point in a triangle,
//! tetrahedron or polygon by weights of its corners, for interpolating
//! values given there. Of a point set, [`thin_points`] keeps one point for each
//! cell of a grid, [`mod@principal`] finds the principal axes and the nearest plane and
//! line, and [`scan`] the normals, outliers and noise of a scanned surface.

pub mod barycentric;
pub mod bvh;
pub mod index;
pub mod octree;
pub mod points;
pub mod principal;
pub mod scan;
pub mod thin;

pub use barycentric::{
    discrete_harmonic_coordinates2, mean_value_coordinates2, mean_value_coordinates3,
    tetrahedron_barycentric, triangle_barycentric2, triangle_barycentric3, wachspress_coordinates2,
    BarycentricError,
};
pub use bvh::{Bvh, CandidatePair, FromTop, NearestCandidate, PairCandidates, SpatialQueryStats};
pub use index::{RayHit, SpatialIndex, SpatialItem};
pub use octree::{Octree, OctreeBlock, OctreeRefine};
pub use points::{PointHit, PointIndex, PointQueryError};
pub use principal::{fit_line, fit_plane, principal_axes, Fit, PrincipalAxes, PrincipalError};
pub use scan::{estimate_normals, orient_normals, outliers, smooth_points, ScanError, ScanNormal};
pub use thin::{thin_points, ThinError, ThinGrid, Thinned};
