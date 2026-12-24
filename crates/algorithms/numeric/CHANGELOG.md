# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.1.5] - 2026-12-24

### Added

- `SymmetricEigen` and `Svd`: eigenvalues of symmetric matrices, singular values, rank and least
  squares of least length, by Jacobi rotations, with the residual measured (#136).
- `quadratic_program` and `linear_program`: a strictly convex quadratic or a linear function under
  linear equalities and inequalities, with multipliers, the constraints' violation and the
  optimality conditions' measured, and `NumericError::Infeasible` and `Unbounded` (#136).
- `minimize`: a minimum of a smooth function of several variables from its gradient (BFGS) (#136).
- `integrate_to_ends`: the double exponential rule, for an integrand singular at an end (#136).

## [0.1.4] - 2026-11-07

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

## [0.1.3] - 2026-10-28

### Changed

- The package metadata names rheonda UG (haftungsbeschränkt) as author, and commercial
  licences are available from rheonda UG (haftungsbeschränkt) (`LICENSE-COMMERCIAL`, ADR 0089).

## [0.1.2] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.1.1] - 2026-10-02

### Added

- `SparseMatrix`: compressed sparse rows assembled from triplets, with
  duplicates summed in input order so storage and products do not depend
  on triplet order.
- `conjugate_gradient`: Jacobi-preconditioned conjugate gradients for a
  sparse symmetric positive definite system (#129). Convergence is judged
  on the recomputed true residual, a spent budget is reported as
  `Status::BudgetExhausted` and refused by `converged()`, and an
  asymmetric matrix, a non-positive diagonal or a direction of
  non-positive curvature is refused by name.

## [0.1.0] - 2026-10-02

### Added

- New crate (#136): a shared numeric substrate with no dependencies.
- `find_root`: Brent's method on a sign-change bracket, with a forced
  bisection whenever three steps fail to halve the bracket; returns the
  final bracket as a proven error bound.
- `Polynomial::real_roots`: every real root in an interval, isolated by
  derivative roots, with rigorous rounding bounds on each evaluation.
  Multiple roots and unseparable clusters come back as `Unresolved`
  regions with the most roots they can hold.
- `integrate`: adaptive Gauss-Kronrod (G7/K15) with QUADPACK's error
  estimate and a panel budget; `GaussLegendre` fixed rules up to 512
  points.
- `Matrix`, `Lu`, `Cholesky` and column-pivoted `Qr`, with Hager-Higham
  condition estimates and forward error estimates; `least_squares` and
  `constrained_least_squares` (null-space method).
- `levenberg_marquardt` over a `Residuals` trait (analytic or
  forward-difference Jacobian), and `minimize_scalar` (Brent's localmin).
  Both report a `Status`; `converged()` turns a missed tolerance into an
  error.
- Non-finite input, singular, rank-deficient, asymmetric and indefinite
  matrices, and unbracketed roots are refused by name.
