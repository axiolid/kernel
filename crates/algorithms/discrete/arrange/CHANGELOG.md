# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.1.0] - 2026-12-23

### Added

- `MeshArrangement` cuts any number of triangle meshes where they meet
  themselves and each other, exactly, with the winding numbers on either side
  of each triangle. `split` takes a mesh apart along an open or closed cutter,
  `clip` keeps the part of a mesh inside or outside a solid, `half_space` makes
  a plane a cutter, `MeshArrangement::solid` closes any boolean combination of
  solids, and `resolve` removes a solid's self-intersections (#156, #204,
  ADR 0117).
