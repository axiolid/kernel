# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.3.6] - 2026-12-24

### Added

- `FairingOrder::Triharmonic`: fairing that continues the curvature of the surroundings. A cap cut from a
  ball comes out 4 to 26 times nearer to the ball than by the biharmonic order (#129).
- `HoleFillError::Crossing`, `WHOLE_LOOP`.
- `RemeshOptions::with_curvature_sizing`: edges shorter where the surface bends more, by the deviation
  aimed at (#149).
- `RemeshOptions::with_relaxed_features`: vertices of curved feature lines, such as the rim of a cylinder,
  slide and merge along them (#149).

### Changed

- `fill_hole` checks its patch, exactly, against itself and the mesh around it, and refuses one that
  crosses; before, it was returned (#129).
- `fill_hole` fills loops that overlap themselves seen along their mean normal, such as a slot round most
  of a cylinder. `SelfIntersectingBoundary` now says that the patch of such a loop crosses.
- `fill_hole` takes loops of up to 5000 boundary vertices by default, 200 before; those over 200 are
  divided first.
- `fair` stops where rounding of the system's own terms leaves more than the tolerance asked for, and
  reports the residual; fine patches were refused as not converged.
- Needs `axiolid-heal`.

## [0.3.5] - 2026-12-24

### Added

- `deform`: moves some vertices of a triangle mesh to places and lets the others follow as rigidly as
  possible, with a report of the energy left and whether it settled (#132).
- `flatten`: lays a disc of triangles in the plane, one to one onto a disc (Tutte) or with triangles as
  near to their shape as can be, and tells the stretch and triangles turned over (#130).

## [0.3.4] - 2026-11-07

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

## [0.3.3] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.3.2] - 2026-10-02

### Added

- `remesh::remesh` (#149): isotropic remeshing towards a target edge length `L` in the Botsch–Kobbelt scheme CGAL's `isotropic_remeshing` follows. Each iteration splits edges longer than `4/3 L`, collapses edges shorter than `4/5 L` where no edge longer than `4/3 L` results, flips edges to bring valences towards 6 (4 on a boundary), and moves free vertices towards the area-weighted centroid of their triangles in the tangent plane before projecting them onto the input. Works on a `HalfedgeMesh`; deterministic.
- Boundary edges and, by default, edges sharper than 60 degrees (`RemeshOptions::feature_angle`) are protected: never flipped, split on their own segment, collapsed only where their line runs straight, so feature corners stay bit-identical and the Euler characteristic, boundary loops and orientation are kept. Free vertices are projected only onto their own patch of the input (the pieces between protected edges), with a bounding-volume hierarchy per patch.
- A collapse, flip or move that would turn a triangle's normal by a right angle or more, or leave it flatter than a height-to-longest-edge ratio of `1e-3`, is skipped, never forced; so is a collapse or flip that would lower the smallest angle of the triangles it rewrites below 15 degrees.
- `RemeshReport` measures the result: edits made, the fraction of edges within `[4/5 L, 4/3 L]`, mean valence deviation before and after, the smallest angle, and the largest distance of an output vertex from the input.
- `RemeshError` refuses non-manifold, inconsistently wound, ragged or out-of-range input (wrapping `HalfedgeBuildError`), non-finite positions, degenerate input triangles, a non-positive target, a feature angle outside `[0, pi]` and an output over the triangle budget.
- `fill_hole` (#129): closes one hole of a `HalfedgeMesh` by Liepa's
  method: a triangulation of the boundary loop whose largest dihedral
  angle is the exact minimum (Liepa's and CGAL's recurrence only
  approximates it; the state here also names the triangle above each
  diagonal, at `O(n^4)` time), area breaking ties; then centroid
  refinement to the density of the surrounding edges with Delaunay edge
  flips, and biharmonic fairing of the new vertices. The patch is wound like its surroundings and shares
  the hole's edges. Refused by name, with the mesh unchanged: a halfedge
  that bounds no hole, a loop over `max_boundary_vertices`, a loop with no
  area or one whose projection onto its mean plane is not simple, a hole
  every triangulation of which needs a degenerate triangle or an existing
  edge, a refinement over `max_new_vertices`, and a fairing that does not
  converge.
- `fair`: places chosen vertices where the harmonic or biharmonic
  Laplacian vanishes with every other vertex fixed, with cotangent or
  uniform weights, solved by conjugate gradients from `axiolid-numeric`.
  Affine functions are reproduced, so a planar border keeps the faired
  vertices in its plane.
- `subdivide` and `limit_positions`: Loop subdivision of triangle meshes
  and Catmull-Clark subdivision of polygon meshes, with cubic B-spline
  rules on boundaries, a face budget, and the limit position of every
  vertex from the schemes' limit masks.
- New dependencies on `axiolid-numeric` (the sparse solve) and
  `axiolid-predicates` (exact orientation in the boundary-loop check).

## [0.3.1] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

## [0.3.0] - 2026-09-23

### Fixed

- A refinement that creates no vertex returns the input's channels and normals. It previously reported them `Preserved` and returned a mesh without them.
