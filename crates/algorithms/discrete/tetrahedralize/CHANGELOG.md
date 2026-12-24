# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.1.5] - 2026-12-24

### Added

- `surface_mesh`: the surface where a function is zero as a closed mesh, its triangles bounded in
  size, angle and deviation from the surface (#153).

## [0.1.4] - 2026-12-24

### Added

- `alpha_wrap`: a closed two-manifold round any triangles, however broken, at an offset from them and
  closed over holes narrower than a ball of a radius given (#128).
- `tetrahedral_mesh`: the inside of a closed surface as tetrahedra of bounded size, evenness and
  angle, with those over a bound listed (#127, ADR 0118).

## [0.1.3] - 2026-12-24

### Added

- `conforming_delaunay`: a Delaunay tetrahedralization with a given surface among its faces, with
  points added where it needs them, and how often the surface winds round each tetrahedron (#126).
- `Regular3`: the regular triangulation of points with weights, exact, with the hidden points
  named (#126).
- `PowerDiagram3` and `PowerDiagram2`: Voronoi and power diagrams in space and in the plane, cell by
  cell in a box (#128).
- `alpha_shape3`: the alpha shape of points in space, with its closed surface (#128).

## [0.1.2] - 2026-11-07

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

## [0.1.1] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.1.0] - 2026-10-02

### Added

- `Delaunay3` (#126): exact incremental 3D Delaunay tetrahedralization.
  Bowyer-Watson insertion in Hilbert-curve order, located by a stochastic
  visibility walk, with an infinite vertex for the convex hull.
  `from_points`, `insert`, `tetrahedra` (positively oriented, with
  adjacency), `hull_triangles` (outward), `vertex_of`, `dimension`.
  `orient3d` and `insphere` decide every step exactly; cospherical points,
  points in the plane of a hull face (decided by `in_diametral_sphere`) and
  other ties are broken by a symbolic perturbation of the lifted points,
  so the result is unique for a point set whatever the insertion order.
  Exact duplicates are merged (`Insertion::Duplicate`). Refused by name
  (`Delaunay3Error`): fewer than three dimensions, non-finite coordinates,
  and non-zero coordinates outside `[2^-100, 2^100]`.
