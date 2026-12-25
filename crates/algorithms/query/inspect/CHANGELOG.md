# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.3.17] - 2026-12-25

### Changed

- `boolean_agreement` takes a box where the result has an operand's own triangles, and no other operand matters, as
  settled by one point. Away from the cut that is nearly all of it: a block less a sphere takes 0.3 s instead of 3.9 s, and
  a slab less a torus of 72,000 triangles, which ran out of work, 1.8 s (#563). Where a result has an operand's triangles
  it is no longer looked at whether that operand winds round its points once.

## [0.3.16] - 2026-12-24

### Changed

- `boolean_agreement` tells pieces beyond a prism before cutting them, for the same results in less time (#563).

## [0.3.15] - 2026-12-23

### Added

- `PathHomotopy::freely_homotopic`: whether two closed paths deform into each other with nothing
  held, and `PathHomotopy::homotopic_to_simple`: whether one deforms into a cycle that does not
  cross itself, exactly, on every two-manifold triangle mesh (#530).

## [0.3.14] - 2026-12-23

### Added

- `PathHomotopy`: whether a closed path of mesh edges shrinks to a point, and whether two paths
  with the same ends deform into each other, exactly, on every two-manifold triangle mesh, with
  or without boundary and orientable or not (#144).
- `PreparedSolid`: a closed mesh checked once, with `intersection_volume` and
  `difference_volume` against others. One body against many no longer repeats the check for
  self-intersections, nearly all of a call's time: 200 small columns against one of 4,028
  triangles take 0.53 s instead of 7.9 s (#527).

## [0.3.13] - 2026-12-23

### Changed

- `boolean_agreement` takes about half the work it took, with the same results (#468).

## [0.3.12] - 2026-12-23

### Added

- `boolean_agreement`: shows that a mesh is the boolean of others, half-spaces
  included, except within a stated distance of their surfaces, or names a point
  where it is not (#513).

## [0.3.11] - 2026-12-22

### Changed

- `line_of_sight` decides a target hidden by several blockers together, such as
  two walls standing end to end, and finds a strip in view however thin. It cuts
  the shadow of every blocker triangle from the target exactly, where it halved
  the target until one blocker covered each cell and spent its whole budget at a
  seam. A target just grazed is hidden, as a ray touching a blocker's edge is
  blocked. `line_of_sight_within` counts the parts the target is cut into (#516).

### Fixed

- `line_of_sight` no longer takes a target standing before a convex solid for
  hidden by it. A point past the plane of one face turned to the eye counted as
  behind the solid, where it has to be past all of them; a part in view that the
  first rays missed could be called hidden (#518).

## [0.3.10] - 2026-11-13

### Added

- `thin_sheet` and `ThinSheet`: the first pair of triangles of one mesh that
  face each other within a linear distance on one plane and overlap in more
  than an edge. A boolean whose operand lands a rounding residue off the
  face it should meet leaves such a lid in a Solid (#400).

## [0.3.9] - 2026-11-04

### Added

- `near_coplanar` and `NearCoplanar`: the first pair of triangles of two
  meshes that nearly share a plane within a linear distance, not exactly
  coplanar. Placement leaves such a residue where faces meet in exact
  arithmetic; a boolean that decides on the raw values cannot settle it
  (#391).

- `certify_unit_winding` and `WindingError`: bracket the winding excess
  `E = integral of w(w-1)/2 = (integral of w^2 - integral of w) / 2` of a
  closed oriented cycle, an upper bound on the volume where its winding
  number is neither 0 nor 1 (equal to it where `w` is in {-1..2}), and
  accept it within a positive budget.
  Edge-touching shells and cavities pass; duplicated, overlapping and
  inverted shells are refused, so `cycle_volume_properties` can be trusted
  as the enclosed volume (#420).

## [0.3.8] - 2026-11-03

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

- `surface_gap`: the distance between two meshes' surfaces with no
  containment test, so a mesh in another's cavity is as far from it as the
  surfaces are. `min_gap` delegates to it after its containment check
  (#356, #357).

### Fixed

- `min_gap` and clearance reported a positive gap for meshes that cross with
  no vertex inside the other (a bar through a box, a pipe through a wall).
  An edge crossing a face is now a certified `orient3d` test and reads as
  `Some(0.0)` (#390).

## [0.3.7] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.3.6] - 2026-10-14

### Fixed

- `intersection_volume` and `difference_volume` (#313) no longer collapse
  to the trivial `[0, V]` for bodies that touch flush within rounding. A
  face that is vertical but for a rounding residue casts a sliver of
  shadow whose plane has a slope near `1e30`, and its term's enclosure
  spanned more than either solid. Each term is now also intersected with
  the a priori bound `[0, min(area f', area g') * (min(zmax_f, zmax_g) -
  base)]`, which holds however the arithmetic is conditioned. On a sink
  cabinet standing in its room, from the public buildingSMART IFC4
  building-architecture sample, the shared volume goes from
  `[0, 0.8008000000000190]` to a bracket `5.9e-14` wide, and the
  difference from `[0, 0.8008]` to `[0, 5.9e-14]`.

## [0.3.5] - 2026-09-30

### Added

- `topology` (#144): `ComponentTopology::homology_basis` now also covers a
  closed non-orientable component and any component with boundary,
  orientable or not, not only the closed orientable case -- `k` generators
  for `k` crosscaps, and `2g + (b - 1)` or `k + (b - 1)` with `b >= 1`
  boundary loops, all with `Z2` (GF(2)) coefficients. Built by the same
  tree-cotree construction, generalised: it never needed orientability,
  and boundary edges now attach to a virtual dual node per boundary loop
  so every edge has a well-defined dual side. Still not provided: homotopy
  questions.

## [0.3.4] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

## [0.3.3] - 2026-09-27

### Added

- `topology` (#144): every connected component of a two-manifold triangle
  mesh, classified exactly from its connectivity -- counts, Euler
  characteristic, boundary loops, orientability and consistent winding, and
  the surface (`SurfaceKind::Orientable { genus }` or
  `NonOrientable { crosscaps }`). A closed orientable component also gets a
  basis of its first homology: `2g` simple closed edge loops, by the
  tree-cotree construction. Meshes with an edge on three or more triangles,
  or a vertex whose triangles form several fans, are refused
  (`TopologyError::NonManifold`). `genus` is unchanged.

## [0.3.2] - 2026-09-27

### Added

- `detect_planes` (#131): the planar regions of a triangle mesh, grown
  over shared edges within an angle and a distance (`PlaneTolerance`) and
  then certified. Each `DetectedPlane` gives its triangles, a point and
  unit normal, a `deviation` that is a proven upper bound on every member
  corner's distance from that plane (regions are peeled until it is
  within the requested distance), whether the region is exactly coplanar
  (by `orient3d`), and its area. Largest first; deterministic.

## [0.3.1] - 2026-09-27

### Added

- `intersection_volume`, `difference_volume` and `enclosed_volume` (#183):
  the volume two closed triangle meshes share, the volume of the first
  outside the second, and a mesh's own volume, each as a `VolumeInterval`
  certified to contain the true value and never negative. No boolean is
  built: every face pair whose shadows overlap contributes the integral of
  the lower of the two planes over the overlap, with sides of lines and
  the lower plane decided exactly and the arithmetic rounded outward.
  Coplanar faces and touching bodies are exact cases. Open, non-manifold,
  self-intersecting or non-finite meshes are refused with the operand
  named (`OverlapError`); either winding is accepted.
