# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.4.1] - 2026-12-24

### Fixed

- A mesh with triangles narrower than the tolerance in the plane, such as a round bar of 24 sides, is projected instead
  of refused with `RepeatedVertex` (#564).
- Triangles smaller than the tolerance squared are no longer left out: a finely divided body lost its projection, or
  parts of it, without an error.

## [0.4.0] - 2026-11-13

### Changed

- **Breaking:** requires `axiolid-overlay` 0.4, whose `OverlayError` is
  `#[non_exhaustive]` with the new `HolesOverlap` and `PolygonsOverlap`, and
  whose `Region::new` refuses rings that cross into each other. `ProjectionError::Planar` carries that `OverlayError`, so a `match` on it needs a wildcard arm
  (#448, ADR 0104).

## [0.3.3] - 2026-11-07

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

## [0.3.2] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.3.1] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

