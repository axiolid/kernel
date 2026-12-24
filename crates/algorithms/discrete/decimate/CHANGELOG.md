# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.3.5] - 2026-12-23

### Added

- `simplify`: edge collapse ordered and placed by quadric error, to a deviation between the two
  surfaces that is certified on the result, and optionally a triangle budget
  (#207). `SimplifyOptions` pins an open boundary where it is and keeps edges sharper than an angle
  on their lines and their corners in place (#208).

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

## [0.3.2] - 2026-09-30

### Added

- A test whose collapse passes the link condition and is refused by the
  normal-inversion guard, with `scripts/probe_decimate_mutants.py` showing
  that dropping either guard turns the suite red (#201).

## [0.3.1] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

