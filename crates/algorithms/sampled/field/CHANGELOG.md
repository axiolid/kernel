# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.3.7] - 2026-12-26

### Changed

- Sampling is up to four times as fast: 2.6 million cells under 32 triangles take 0.24 s, from 0.94 s, under 320,000
  triangles 0.76 s, from 1.18 s (#21).
- `PlanarMask::dilate` and `erode` take time for the height of the disc and not for its area: by 16 cells 30 ms, from 240 ms
  and 530 ms, on 2.6 million cells (#21).

## [0.3.6] - 2026-12-26

### Changed

- Sampling and `PlanarMask::from_field` take memory and time for the cells that hold a layer. A building of ten floors on
  a site of 1 km at cells of 0.25 m takes 0.12 s and 36 MB, from 2.0 s and 1.5 GB (#576).

## [0.3.5] - 2026-12-25

### Added

- `sample_triangles_linear`: the former sampler, which asks every triangle at every cell, as the reference (#210).
- Feature `parallel`: the rows are shared out to the cores. The field is the same to the last bit (#210).

### Changed

- `sample_triangles_cpu` asks a triangle only at the cells its plan reaches, so the time goes with the triangles' sizes and not
  with their number times the cells. The field is unchanged to the last bit (#210).

### Fixed

- `FieldEvidence::out_of_bounds_hits` counts where a triangle itself is crossed beyond the bounds, as documented. It counted
  every cell at which the plane of any triangle was, however far from the triangle (#210).

## [0.3.4] - 2026-11-07

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

## [0.3.3] - 2026-10-28

### Changed

- The package metadata names rheonda UG (haftungsbeschränkt) as author, and commercial
  licences are available from rheonda UG (haftungsbeschränkt) (`LICENSE-COMMERCIAL`, ADR 0089).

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

