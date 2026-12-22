# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.1.0] - 2026-12-22

### Added

- `HeightArrangement` overlays piecewise-linear height fields (triangulated
  surfaces, or planes over convex plan regions) exactly over the plan and
  returns their lower or upper envelope as one surface whose triangles name
  their source, the curves where the source changes, and the closed solids
  between two fields where one lies below the other, with their plan outlines
  and volumes (#493, ADR 0113).
