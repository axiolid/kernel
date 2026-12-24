# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.1.5] - 2026-12-24

### Added

- `snap_to_pixels`: snap rounding of straight segments that may cross to pixels of a size given,
  decided on exact points (#135).

## [0.1.4] - 2026-12-23

### Added

- `Snapped::route_vertices` and `Snapped::ring_boundaries`: the vertices an edge was routed through
  and the net boundary of each ring of a class. `rounding_displacement`: how far rounding to a
  point moves one (#435).

### Changed

- `round_ratio` divides once where it divided twice.
- `trace` splits a boundary where it comes back to a vertex, so no ring visits one twice: a hole
  that touches its outer ring is a hole that touches it. The rings are in the order of their
  smallest half-edge, which each starts with (#478).

### Fixed

- A ring whose every vertex lies on another is nested by the middle of one of its edges, where
  `trace` and `check_winding` refused it (#478).

## [0.1.3] - 2026-12-22

### Added

- `Beside` and `Affine` decide the sign of an affine form at the points just
  beside a piece, exactly and for both sides at once (#493, #494).
- `PairBudget::charge` counts several pairs found at once (#489).

### Changed

- The box of a point (`ExactPoints::bounds`) depends only on its position, not
  on the homogeneous coordinates it was pushed with, and every position that is
  a binary64 number is stored as one. The pairs `arrange` counts no longer
  change with the order a point was constructed in (#482).
- `ExactPoints::locate` skips the edges whose boxes lie above or below the
  point, so nesting many small holes in a large ring no longer costs an exact
  orientation per edge (#494).

## [0.1.2] - 2026-11-14

### Added

- `faces`, `Faces` and `FaceId` (#490, ADR 0109): the face on each side of every piece of
  an arrangement, nested components included, numbered from the unbounded face 0; with `V`
  vertices, `E` pieces and `C` components the count satisfies `V - E + F = 1 + C`.
- `Nearest` and, on `ExactPoints`, `nearest_on_segment`, `foot`, `compare_distance` and
  `compare_line_distance`: exact distance predicates with no square root, decided through
  the interval tier and `Dyadic`.

## [0.1.1] - 2026-11-07

### Added

- `snap_round`, `Snapped`, `ClassBoundary`, `HOT_POINT_SCRATCH_BYTES` and
  `FRAGMENT_SCRATCH_BYTES` (ADR 0100, #410): snap rounding of straight,
  pairwise interior-disjoint edges to the binary64 tensor grid. Each edge is
  routed through the centre of every hot cell it meets, in order, decided
  exactly (half-open cells, ties to even); the fragments are arranged and a
  crossing left among them is refused. `Snapped` carries the displacement
  bound in the maximum norm and the number of rerouted edges, and
  `Snapped::class_boundary` nets a class's chain per fragment so that parts
  of zero width cancel.
- `check_winding`, which refuses a traced class that winds more than once
  at some point, and `ExactPoints::frame_sign`.

## [0.1.0] - 2026-11-03

### Added

- The exact point store, segment arrangement and ring tracing that the plane
  section of `axiolid-reference` used (ADR 0093, #366), as a crate of their
  own, so that the visible faces of `axiolid-hidden-lines` decide on the same
  exact signs (ADR 0094, #383).
