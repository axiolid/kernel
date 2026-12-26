# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.3.11] - 2026-12-26

### Added

- `Octree`: the cells of a grid that hold something, found by asking about blocks of cells and stored as blocks, with
  lookup by cell and coarser levels of detail (#206).

## [0.3.10] - 2026-12-25

### Changed

- `Bvh::visit_ray` asks once whether the ray is finite, not at every box: about a third less time over 50,000 boxes (#205).

## [0.3.9] - 2026-12-24

### Added

- `principal_axes`, `fit_plane` and `fit_line`: the principal axes of a point set, and the plane and
  line of least squared distance to it (#133).
- `estimate_normals`, `orient_normals`, `outliers` and `smooth_points`: normals of a scanned surface
  and which way they face, points that belong to nothing, and noise (#133).

### Fixed

- `PointIndex::nearest` and `nearest_into` find points for a query farther from the set than the
  set is across. They returned none, or too few.

## [0.3.8] - 2026-12-23

### Added

- `thin_points`: one point for each occupied cell of a plan or space grid, the one
  nearest its centre, within a count the grid widens for (#495, ADR 0114).

## [0.3.7] - 2026-12-22

### Added

- `Bvh::query_aabb_from_top` yields the items that overlap a box one by one,
  highest first, and works only for the items taken (#489, #494).

## [0.3.6] - 2026-11-07

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

## [0.3.5] - 2026-10-28

### Changed

- The package metadata names rheonda UG (haftungsbeschränkt) as author, and commercial
  licences are available from rheonda UG (haftungsbeschränkt) (`LICENSE-COMMERCIAL`, ADR 0089).

## [0.3.4] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.3.3] - 2026-09-30

### Added

- Wachspress and discrete harmonic coordinates (#143, ledger row H5):
  `wachspress_coordinates2` and `discrete_harmonic_coordinates2`, both for a
  strictly convex polygon (refused by name otherwise, `BarycentricError::NotConvex`),
  positive and smooth inside, boundary-linear on the edges, and refused as
  `BarycentricError::Undefined` at a pole (a denominator vanishing on the
  line through a non-adjacent edge, or discrete harmonic's own collinear
  fan angle). And `mean_value_coordinates3` (Floater, Kos and Reimers 2005),
  extending mean-value coordinates to a closed triangle mesh in space, one
  weight per vertex, exact at vertices and on a face's own plane inside its
  triangle.

## [0.3.2] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

## [0.3.1] - 2026-09-27

### Added

- Barycentric coordinates (#143): `triangle_barycentric2`,
  `triangle_barycentric3` (for the point's projection onto the triangle's
  plane) and `tetrahedron_barycentric`, exact at corners; and
  `mean_value_coordinates2` for simple polygons, convex or not, which
  interpolate the boundary linearly and reproduce points inside. Shapes
  thinner than the linear tolerance, non-simple polygons and points where
  mean-value weights cancel are refused with `BarycentricError`.
