//! Eigenvalues of symmetric matrices and singular values, by Jacobi rotations.
//!
//! - [`SymmetricEigen`]: `A = V diag(values) V^T` (OCCT `math_Jacobi`).
//! - [`Svd`]: `A = U diag(singular) V^T` by rotating the columns of `A` until they are
//!   orthogonal (Hestenes), for rank, the nearest matrix of a rank and least squares of least
//!   length (OCCT `math_SVD`).
//!
//! Rotations are slower than a reduction to three diagonals on large matrices, and never less
//! accurate: a rotation is orthogonal to rounding, so the values found are those of a matrix
//! within a few `n` roundings of the one given (Demmel and Veselic 1992). [`SymmetricEigen::residual`]
//! and [`Svd::residual`] measure how far.

// The rotations read clearest with the textbook indices.
#![allow(clippy::needless_range_loop)]

use crate::error::{all_finite, NumericError, NumericResult};
use crate::linalg::{LeastSquaresSolution, Matrix};

/// Sweeps over all pairs before a matrix is given up. Convergence is quadratic; ten are many.
const SWEEPS: usize = 60;

/// The rotation `(c, s)` that makes `[[p, q], [q, r]]` diagonal, the smaller of the two.
fn rotation(p: f64, q: f64, r: f64) -> (f64, f64, f64) {
    // `t = tan` solves `t^2 + 2 theta t - 1 = 0`; written so that nothing cancels.
    let theta = (r - p) / (2.0 * q);
    let t = theta.signum() / (theta.abs() + theta.hypot(1.0));
    let c = 1.0 / t.hypot(1.0);
    (c, t * c, t)
}

/// The eigenvalues of a symmetric matrix and an orthonormal basis of its eigenvectors.
///
/// ```
/// use axiolid_numeric::{Matrix, SymmetricEigen};
///
/// let a = Matrix::from_rows(&[&[2.0, 1.0], &[1.0, 2.0]])?;
/// let eigen = SymmetricEigen::new(&a)?;
/// assert!((eigen.values()[0] - 3.0).abs() < 1e-15 && (eigen.values()[1] - 1.0).abs() < 1e-15);
/// let v = eigen.vector(0);
/// assert!((v[0] - v[1]).abs() < 1e-15);
/// # Ok::<(), axiolid_numeric::NumericError>(())
/// ```
#[derive(Debug, Clone)]
pub struct SymmetricEigen {
    values: Vec<f64>,
    /// One eigenvector per column.
    vectors: Matrix,
    residual: f64,
}

impl SymmetricEigen {
    /// The eigenvalues, largest first, and eigenvectors of `a`.
    ///
    /// # Errors
    ///
    /// Refuses a matrix that is not square, not symmetric to rounding, or not finite.
    pub fn new(a: &Matrix) -> NumericResult<Self> {
        let n = crate::linalg::symmetric_order(a)?;
        // Symmetric to the last bit, so both halves see one rotation.
        let mut m = Matrix::from_fn(n, n, |i, j| 0.5 * a[(i, j)] + 0.5 * a[(j, i)]);
        let mut v = Matrix::identity(n);
        let largest = (0..n)
            .flat_map(|i| m.row(i))
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        let mut turned = true;
        for _ in 0..SWEEPS {
            if !turned {
                break;
            }
            turned = false;
            for p in 0..n {
                for q in p + 1..n {
                    let off = m[(p, q)];
                    // It moves neither diagonal entry, or none by a part of the rounding there
                    // is anyway: a singular matrix never gets smaller than that.
                    let smaller = m[(p, p)].abs().min(m[(q, q)].abs());
                    if off.abs() <= f64::EPSILON * (0.5 * smaller).max(1e-3 * largest) {
                        continue;
                    }
                    turned = true;
                    let (c, s, t) = rotation(m[(p, p)], off, m[(q, q)]);
                    m[(p, p)] -= t * off;
                    m[(q, q)] += t * off;
                    m[(p, q)] = 0.0;
                    m[(q, p)] = 0.0;
                    for k in (0..n).filter(|&k| k != p && k != q) {
                        let (x, y) = (m[(k, p)], m[(k, q)]);
                        let (x, y) = (c * x - s * y, s * x + c * y);
                        m[(k, p)] = x;
                        m[(p, k)] = x;
                        m[(k, q)] = y;
                        m[(q, k)] = y;
                    }
                    turn_columns(&mut v, (p, q), (c, s));
                }
            }
        }
        if turned {
            return Err(NumericError::NotConverged {
                name: "symmetric eigenvalues",
                error_estimate: largest,
            });
        }
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&i, &j| m[(j, j)].total_cmp(&m[(i, i)]));
        let values: Vec<f64> = order.iter().map(|&i| m[(i, i)]).collect();
        let vectors = Matrix::from_fn(n, n, |i, j| v[(i, order[j])]);
        let mut worst = 0.0_f64;
        for j in 0..n {
            for i in 0..n {
                let image: f64 = (0..n).map(|k| a[(i, k)] * vectors[(k, j)]).sum();
                worst = worst.max((image - values[j] * vectors[(i, j)]).abs());
            }
        }
        Ok(Self {
            values,
            vectors,
            residual: worst,
        })
    }

    /// The eigenvalues, largest first.
    #[must_use]
    pub fn values(&self) -> &[f64] {
        &self.values
    }

    /// The unit eigenvector of the `k`-th value.
    ///
    /// # Panics
    ///
    /// Panics if `k` is not below the order of the matrix.
    #[must_use]
    pub fn vector(&self, k: usize) -> Vec<f64> {
        (0..self.values.len())
            .map(|i| self.vectors[(i, k)])
            .collect()
    }

    /// The eigenvectors as columns, in the order of the values.
    #[must_use]
    pub fn vectors(&self) -> &Matrix {
        &self.vectors
    }

    /// The largest entry of `A V - V diag(values)`, measured. Every value is within its norm of
    /// one of the matrix's.
    #[must_use]
    pub fn residual(&self) -> f64 {
        self.residual
    }
}

/// Turn two columns: `(x, y) -> (c x - s y, s x + c y)`.
fn turn_columns(m: &mut Matrix, (p, q): (usize, usize), (c, s): (f64, f64)) {
    for k in 0..m.rows() {
        let (x, y) = (m[(k, p)], m[(k, q)]);
        m[(k, p)] = c * x - s * y;
        m[(k, q)] = s * x + c * y;
    }
}

/// The singular value decomposition of a matrix: `A = U diag(singular) V^T`.
///
/// ```
/// use axiolid_numeric::{Matrix, Svd};
///
/// // Two rows in one direction: rank one.
/// let a = Matrix::from_rows(&[&[3.0, 4.0], &[6.0, 8.0]])?;
/// let svd = Svd::new(&a)?;
/// assert_eq!(svd.rank(1e-12), 1);
/// assert!((svd.singular()[0] - 125f64.sqrt()).abs() < 1e-14);
/// // Of all solutions the shortest.
/// let x = svd.solve_least_squares(&[5.0, 10.0], 1e-12)?.x;
/// assert!((x[0] - 0.6).abs() < 1e-14 && (x[1] - 0.8).abs() < 1e-14);
/// # Ok::<(), axiolid_numeric::NumericError>(())
/// ```
#[derive(Debug, Clone)]
pub struct Svd {
    u: Matrix,
    singular: Vec<f64>,
    v: Matrix,
    residual: f64,
}

impl Svd {
    /// Decompose `a`, of any shape.
    ///
    /// # Errors
    ///
    /// Refuses an empty matrix and one that is not finite.
    pub fn new(a: &Matrix) -> NumericResult<Self> {
        let (rows, cols) = (a.rows(), a.cols());
        if rows == 0 || cols == 0 {
            return Err(NumericError::DimensionMismatch {
                name: "matrix",
                expected: 1,
                found: 0,
            });
        }
        for i in 0..rows {
            all_finite(a.row(i), "matrix")?;
        }
        if rows < cols {
            let Self {
                u,
                singular,
                v,
                residual,
            } = Self::new(&a.transpose())?;
            return Ok(Self {
                u: v,
                singular,
                v: u,
                residual,
            });
        }
        // A power of two, so that the squares below stay in range and nothing rounds.
        let largest = (0..rows)
            .flat_map(|i| a.row(i))
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        let scale = if largest > 0.0 {
            2f64.powi(-(largest.log2().floor() as i32).clamp(-1000, 1000))
        } else {
            1.0
        };
        let mut w = Matrix::from_fn(rows, cols, |i, j| a[(i, j)] * scale);
        let mut v = Matrix::identity(cols);
        let column = |w: &Matrix, p: usize, q: usize| -> f64 {
            (0..rows).map(|i| w[(i, p)] * w[(i, q)]).sum()
        };
        let mut turned = true;
        for _ in 0..SWEEPS {
            if !turned {
                break;
            }
            turned = false;
            for p in 0..cols {
                for q in p + 1..cols {
                    let (pp, qq, pq) = (column(&w, p, p), column(&w, q, q), column(&w, p, q));
                    let gone = 1e-20 * largest * scale;
                    if pq.abs() <= rows as f64 * f64::EPSILON * (pp * qq).sqrt()
                        || pp.min(qq) <= gone * gone
                    {
                        continue;
                    }
                    turned = true;
                    let (c, s, _) = rotation(pp, pq, qq);
                    turn_columns(&mut w, (p, q), (c, s));
                    turn_columns(&mut v, (p, q), (c, s));
                }
            }
        }
        if turned {
            return Err(NumericError::NotConverged {
                name: "singular values",
                error_estimate: largest,
            });
        }
        let lengths: Vec<f64> = (0..cols).map(|j| column(&w, j, j).sqrt()).collect();
        let mut order: Vec<usize> = (0..cols).collect();
        order.sort_by(|&i, &j| lengths[j].total_cmp(&lengths[i]));
        let singular: Vec<f64> = order.iter().map(|&j| lengths[j] / scale).collect();
        let v = Matrix::from_fn(cols, cols, |i, j| v[(i, order[j])]);
        let mut u = Matrix::from_fn(rows, cols, |i, j| {
            let length = lengths[order[j]];
            if length > 0.0 {
                w[(i, order[j])] / length
            } else {
                0.0
            }
        });
        complete(&mut u, singular.iter().take_while(|&&s| s > 0.0).count());
        let mut worst = 0.0_f64;
        for i in 0..rows {
            for j in 0..cols {
                let back: f64 = (0..cols).map(|k| u[(i, k)] * singular[k] * v[(j, k)]).sum();
                worst = worst.max((back - a[(i, j)]).abs());
            }
        }
        Ok(Self {
            u,
            singular,
            v,
            residual: worst,
        })
    }

    /// The singular values, largest first: as many as the smaller side has entries.
    #[must_use]
    pub fn singular(&self) -> &[f64] {
        &self.singular
    }

    /// The left singular vectors as columns, orthonormal.
    #[must_use]
    pub fn u(&self) -> &Matrix {
        &self.u
    }

    /// The right singular vectors as columns, orthonormal.
    #[must_use]
    pub fn v(&self) -> &Matrix {
        &self.v
    }

    /// The largest entry of `U diag(singular) V^T - A`, measured.
    #[must_use]
    pub fn residual(&self) -> f64 {
        self.residual
    }

    /// How many singular values exceed `relative` times the largest.
    #[must_use]
    pub fn rank(&self, relative: f64) -> usize {
        let floor = self.singular[0] * relative;
        self.singular.iter().filter(|&&s| s > floor).count()
    }

    /// The largest singular value over the smallest: infinite where that is zero.
    #[must_use]
    pub fn condition(&self) -> f64 {
        self.singular[0] / self.singular[self.singular.len() - 1]
    }

    /// The shortest `x` among those that make `|A x - b|` least, singular values up to
    /// `relative` times the largest taken for zero.
    ///
    /// # Errors
    ///
    /// Refuses `b` of another length than the rows, or not finite.
    pub fn solve_least_squares(
        &self,
        b: &[f64],
        relative: f64,
    ) -> NumericResult<LeastSquaresSolution> {
        if b.len() != self.u.rows() {
            return Err(NumericError::DimensionMismatch {
                name: "right-hand side",
                expected: self.u.rows(),
                found: b.len(),
            });
        }
        all_finite(b, "right-hand side")?;
        let rank = self.rank(relative);
        let mut x = vec![0.0; self.v.rows()];
        let mut left = b.to_vec();
        for k in 0..rank {
            let along: f64 = (0..b.len()).map(|i| self.u[(i, k)] * b[i]).sum();
            for (i, x) in x.iter_mut().enumerate() {
                *x += self.v[(i, k)] * along / self.singular[k];
            }
            for (i, r) in left.iter_mut().enumerate() {
                *r -= self.u[(i, k)] * along;
            }
        }
        let norm = |v: &[f64]| v.iter().fold(0.0_f64, |m, x| m.hypot(*x));
        let residual_norm = norm(&left);
        // Of the kept part (Bjoerck, *Numerical Methods for Least Squares Problems*, 1.4).
        let condition = rank
            .checked_sub(1)
            .map_or(1.0, |k| self.singular[0] / self.singular[k]);
        let reach = self.singular[0] * norm(&x);
        let bend = if reach > 0.0 {
            residual_norm / reach
        } else {
            0.0
        };
        let n = self.singular.len() as f64;
        Ok(LeastSquaresSolution {
            x,
            residual_norm,
            relative_error_estimate: n * f64::EPSILON * condition * (1.0 + condition * bend),
        })
    }
}

/// Fill the columns of `u` from `known` on with unit vectors across all before them.
fn complete(u: &mut Matrix, known: usize) {
    let rows = u.rows();
    for j in known..u.cols() {
        // The axis with most left of it beside the columns there are; twice is enough.
        let mut best: (f64, Vec<f64>) = (0.0, vec![]);
        for axis in 0..rows {
            let mut e = vec![0.0; rows];
            e[axis] = 1.0;
            for _ in 0..2 {
                for k in 0..j {
                    let along: f64 = (0..rows).map(|i| u[(i, k)] * e[i]).sum();
                    for (i, e) in e.iter_mut().enumerate() {
                        *e -= along * u[(i, k)];
                    }
                }
            }
            let length = e.iter().fold(0.0_f64, |m, x| m.hypot(*x));
            if length > best.0 {
                best = (length, e);
            }
        }
        for i in 0..rows {
            u[(i, j)] = best.1[i] / best.0;
        }
    }
}
