# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.3.9] - 2026-12-24

### Added

- `ExactBRep::with_shells_forward`: the same B-rep with no face used reversed by a shell (#137).

## [0.3.8] - 2026-12-24

### Added

- `ExactBRep::solids`: each solid by itself, with the faces it had (#152).

## [0.3.7] - 2026-11-13

### Added

- `ExactBRep::translated_exactly` (#418): a translation that is `None`
  unless every vertex, frame origin, curve origin and control point moves
  with no rounding, so the copy is the exact translate and translating
  back returns the coordinates.

## [0.3.6] - 2026-11-07

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

## [0.3.5] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.3.4] - 2026-10-03

### Changed

- `ExactBRep::transformed` refuses a banked alignment curve
  (`Curve3::Banked`, #240) by name, as it does an elevated one: its cant is
  measured against `+Z`, which a motion would tilt.

## [0.3.3] - 2026-10-02

### Added

- `ExactBRep::transformed`: place an exact B-rep under a rigid motion
  (#223). Every vertex, curve and surface maps onto the same family --
  planes, cylinders, elliptical cylinders, cones, spheres, tori, circles,
  ellipses, B-splines and the section curves that carry their surface --
  with the topology, structural names and intervals kept; nothing is
  tessellated or refitted. A reflection keeps every frame right-handed
  (curved surfaces then read their angle backwards, `u -> 2 pi - u`, and
  their pcurves are reflected to match) and flips every face, so a solid
  stays outward oriented. Refused with the new `TransformError`: a
  non-finite transform, a linear part not orthonormal within
  `RIGID_TOLERANCE` (a scale or shear), an elevated alignment curve, and
  under a reflection the pcurve and carrier families with no closed-form
  reflection here (quadric and torus section graphs, traced, lifted and
  intrinsic curves on curved faces).

## [0.3.2] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

## [0.3.1] - 2026-09-27

### Added

- `ExactBRepBuilder::append`: copy another exact B-rep's vertices, edges,
  loops, faces and shells, with their curves, surfaces, intervals and
  names, and return the new shell handles; optionally with every face used
  reversed, which turns an outer shell into a void (#111).
