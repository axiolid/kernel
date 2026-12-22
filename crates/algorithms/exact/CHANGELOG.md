# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.1.5] - 2026-12-22

### Added

- `Enclosed`, a `Dyadic` with its enclosure kept beside it, and
  `Arith::from_enclosed`, which lets the interval tier read that enclosure
  instead of computing it at every decision (#494).

### Changed

- `Dyadic::enclosure` reads the mantissa's limbs instead of shifting a big
  integer, so it allocates nothing. Its result is bit for bit the same (#494).

## [0.1.4] - 2026-11-07

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

## [0.1.3] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.1.2] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

## [0.1.1] - 2026-09-28

### Added

- `FixedInterval`: a real number between two big-integer bounds at a
  chosen number of fractional bits, every operation rounded outward, and
  `FixedInterval::sin_cos`, certified `sin` and `cos` of a dyadic angle
  (Taylor series with the Lagrange remainder, after halving the angle).
  For signs of values no finite arithmetic holds exactly, asked again at
  a higher precision until they show (#181).

## [0.1.0] - 2026-09-24

### Added

- First release (ADR 0068, #154). Filtered exact arithmetic for
  constructions: `Interval` (outward-rounded `f64`, the fast tier),
  `Dyadic` (big-integer mantissa times a power of two, the exact tier),
  and `certify`, which runs one `SignExpr` in the first and falls back to
  the second only when the interval cannot decide.
- `Root2`, `sign_root`, `sign_two_roots`: signs and comparisons of
  `(a + b*sqrt(c)) / d`, including across different radicands, by squaring
  with case analysis. Exact zeros are reported as zeros.
- Constructions: `crossing_orientation` (which side of a line two lines
  cross), `line_circle_hits` (missed, tangent or two hits, with tangency
  decided exactly), `LineHit::{cmp_param, orientation}` and
  `compare_along`.
- `Tower` and `Nested`: values with any number of nested square roots
  (capped at depth 6), with exact signs by recursive case analysis and an
  interval filter through `Arith::sqrt_enclosure`.
- `IntPoly` and `RealRoot`: exact real roots of integer polynomials by
  square-free reduction and Sturm sequences, isolated in dyadic intervals.
- Conics: `Conic`, exact line/conic and conic/conic intersection points
  with multiplicity, and the side of a line a conic point lies on.
- `Arith::from_dyadic`, `Dyadic::enclosure` (a sound `f64` interval; a point
  for values a double holds exactly), `Dyadic::approx_parts`,
  `Interval::{quotient, disjoint}`.

