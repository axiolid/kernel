# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.1.0] - 2026-12-25

### Added

- `hidden_lines`: the edges of exact B-reps and the smooth contours of their
  faces on planes, cylinders, elliptical cylinders, cones, spheres and tori,
  under a parallel view, as curves cut where their visibility changes (#475,
  ADR 0123).
- `ExactView::perspective`, near and far depths, clip planes with caps that
  hide, and an image region, meaning what they mean in the mesh drawings. Cuts
  and the edges between caps are drawn as `PieceKind::Cut` (#570).
- Faces on B-spline surfaces, whose contours are traced (#569).
- `ExactDrawingOptions::with_crossings` draws the lines in which bodies cross
  (#570).
