//! Minimisation of quadratic and linear functions under linear constraints.
//!
//! - [`quadratic_program`]: a strictly convex quadratic, by the dual active-set method of
//!   Goldfarb and Idnani (*Mathematical Programming* 27, 1983). It starts at the free minimum and
//!   takes in one violated constraint after the other, so it needs no feasible start and ends
//!   where no constraint is violated.
//! - [`linear_program`]: a linear function, by the simplex method with Bland's rule, which does
//!   not cycle.
//!
//! CGAL's `QP_solver` answers both exactly over its number types. These work in `f64`, and say
//! how near an answer is: the largest violation of a constraint and of the optimality conditions,
//! measured on the answer against the input, not on the solver's own state.

// The tableau reads clearest with the textbook indices.
#![allow(clippy::needless_range_loop)]

use crate::error::{all_finite, NumericError, NumericResult};
use crate::linalg::{Cholesky, Matrix};

/// How far, for its terms, a constraint may be violated by the point the others fix before no
/// point is said to satisfy them all. [`ProgramMinimum::violation`] tells what it was.
const CORNER: f64 = 1e-10;

/// Linear constraints on `x`: `rows * x = right` for the first `equalities` rows, and
/// `rows * x >= right` for the others.
#[derive(Debug, Clone, PartialEq)]
pub struct LinearConstraints {
    /// One row of coefficients per constraint.
    pub rows: Matrix,
    /// The right-hand sides.
    pub right: Vec<f64>,
    /// How many of the rows, from the first, hold with equality.
    pub equalities: usize,
}

impl LinearConstraints {
    /// No constraint on `n` unknowns.
    #[must_use]
    pub fn none(n: usize) -> Self {
        Self {
            rows: Matrix::zeros(0, n),
            right: Vec::new(),
            equalities: 0,
        }
    }

    fn check(&self, n: usize) -> NumericResult<()> {
        let count = self.rows.rows();
        let mismatch = |name, expected, found| {
            Err(NumericError::DimensionMismatch {
                name,
                expected,
                found,
            })
        };
        if count > 0 && self.rows.cols() != n {
            return mismatch("constraint rows", n, self.rows.cols());
        }
        if self.right.len() != count {
            return mismatch("constraint right-hand sides", count, self.right.len());
        }
        if self.equalities > count {
            return Err(NumericError::InvalidArgument {
                name: "equalities",
                reason: "must not exceed the number of constraints",
            });
        }
        for i in 0..count {
            all_finite(self.rows.row(i), "constraint rows")?;
        }
        all_finite(&self.right, "constraint right-hand sides")
    }

    /// `rows[i] * x - right[i]`, and the size of the terms it is the sum of.
    fn slack(&self, i: usize, x: &[f64]) -> (f64, f64) {
        let terms = self.rows.row(i).iter().zip(x).map(|(a, x)| a * x);
        terms.fold((-self.right[i], self.right[i].abs()), |(s, m), t| {
            (s + t, m.max(t.abs()))
        })
    }
}

/// The minimum of a program.
#[derive(Debug, Clone, PartialEq)]
pub struct ProgramMinimum {
    /// Where it is.
    pub x: Vec<f64>,
    /// The function's value there.
    pub value: f64,
    /// Per constraint, how much the minimum rises for a rise of its right-hand side: zero where the
    /// constraint does not hold it, and not negative for an inequality.
    pub multipliers: Vec<f64>,
    /// The largest violation of a constraint, measured.
    pub violation: f64,
    /// The largest entry of the function's gradient less the constraints' rows times their
    /// multipliers, measured. With `violation` and the multipliers' signs it shows the minimum.
    pub stationarity: f64,
    /// Constraints taken in and let go.
    pub iterations: usize,
}

fn minimum(
    x: Vec<f64>,
    multipliers: Vec<f64>,
    constraints: &LinearConstraints,
    iterations: usize,
    (value, gradient): (f64, Vec<f64>),
) -> ProgramMinimum {
    let mut violation = 0.0_f64;
    let mut left = gradient;
    for (i, &m) in multipliers.iter().enumerate() {
        let (slack, _) = constraints.slack(i, &x);
        violation = violation.max(if i < constraints.equalities {
            slack.abs()
        } else {
            -slack
        });
        for (g, a) in left.iter_mut().zip(constraints.rows.row(i)) {
            *g -= m * a;
        }
    }
    ProgramMinimum {
        x,
        value,
        multipliers,
        violation,
        stationarity: left.iter().fold(0.0, |m, g| g.abs().max(m)),
        iterations,
    }
}

/// Minimise `x^T G x / 2 + c^T x` under linear constraints, `G` symmetric positive definite.
///
/// ```
/// use axiolid_numeric::{quadratic_program, LinearConstraints, Matrix};
///
/// // The point of `x + y >= 2`, `y <= 0.5` nearest the origin.
/// let constraints = LinearConstraints {
///     rows: Matrix::from_rows(&[&[1.0, 1.0], &[0.0, -1.0]])?,
///     right: vec![2.0, -0.5],
///     equalities: 0,
/// };
/// let found = quadratic_program(&Matrix::identity(2), &[0.0, 0.0], &constraints)?;
/// assert!((found.x[0] - 1.5).abs() < 1e-15 && (found.x[1] - 0.5).abs() < 1e-15);
/// assert!(found.multipliers.iter().all(|&m| m > 0.0));
/// # Ok::<(), axiolid_numeric::NumericError>(())
/// ```
///
/// # Errors
///
/// Refuses a `G` that is not symmetric positive definite, sizes that disagree, values that are
/// not finite, and constraints that no point satisfies ([`NumericError::Infeasible`]).
pub fn quadratic_program(
    g: &Matrix,
    c: &[f64],
    constraints: &LinearConstraints,
) -> NumericResult<ProgramMinimum> {
    let factor = Cholesky::new(g)?;
    let n = g.rows();
    if c.len() != n {
        return Err(NumericError::DimensionMismatch {
            name: "linear term",
            expected: n,
            found: c.len(),
        });
    }
    all_finite(c, "linear term")?;
    constraints.check(n)?;
    let count = constraints.rows.rows();
    let opposite: Vec<f64> = c.iter().map(|c| -c).collect();
    let mut x = factor.solve(&opposite)?.x;
    // The constraints that hold with equality, the sign their rows are read with, and their
    // multipliers so read.
    let mut active: Vec<(usize, f64)> = Vec::new();
    let mut held: Vec<f64> = Vec::new();
    // Rows that hold but for rounding, at a corner more than enough of them run through.
    let mut close = vec![false; count];
    let mut iterations = 0;
    // The farthest it has been from the origin: what `x` is rounded by.
    let farthest = |x: &[f64], m: f64| x.iter().fold(m, |m, x| m.max(x.abs()));
    let mut reach = farthest(&x, 0.0);
    // Each full step raises the minimum, so no set of active constraints comes twice.
    let most = 50 * (n + count) + 50;
    loop {
        // The most violated constraint, for its length; equalities first.
        let violated = (0..count).filter(|&i| !close[i] && !active.iter().any(|a| a.0 == i));
        let violated = violated.filter_map(|i| {
            let (slack, terms) = constraints.slack(i, &x);
            let equal = i < constraints.equalities;
            let sign = if equal && slack > 0.0 { -1.0 } else { 1.0 };
            let length = constraints
                .rows
                .row(i)
                .iter()
                .fold(0.0_f64, |m, a| m.hypot(*a));
            let off = -sign * slack;
            let rounding = 8.0 * n as f64 * f64::EPSILON * terms.max(length * reach);
            (off > rounding).then(|| (i, sign, off / length, equal))
        });
        let worst = violated.max_by(|a, b| (a.3, a.2).partial_cmp(&(b.3, b.2)).expect("finite"));
        let Some((entering, sign, ..)) = worst else {
            break;
        };
        let row: Vec<f64> = constraints
            .rows
            .row(entering)
            .iter()
            .map(|a| sign * a)
            .collect();
        let mut taken = 0.0;
        loop {
            iterations += 1;
            if iterations > most {
                return Err(NumericError::NotConverged {
                    name: "quadratic program",
                    error_estimate: constraints.slack(entering, &x).0.abs(),
                });
            }
            // The step that takes the row in: `z` moves `x` along the active constraints, `r` the
            // multipliers they lose.
            let (z, r, free) = direction(&factor, constraints, &active, &row)?;
            let gain: f64 = z.iter().zip(&row).map(|(z, a)| z * a).sum();
            // Of the row's own bend nothing is left where the active rows hold it already.
            let moves = active.len() < n && gain > 1e-10 * free;
            // How far before an inequality's multiplier is gone.
            let mut partial = (f64::INFINITY, usize::MAX);
            for (k, (&(i, _), &r)) in active.iter().zip(&r).enumerate() {
                if i >= constraints.equalities && r > 0.0 && held[k] / r < partial.0 {
                    partial = (held[k] / r, k);
                }
            }
            let (slack, _) = constraints.slack(entering, &x);
            let full = if moves {
                -sign * slack / gain
            } else {
                f64::INFINITY
            };
            let step = partial.0.min(full);
            if step.is_infinite() {
                let (slack, terms) = constraints.slack(entering, &x);
                let length = row.iter().fold(0.0_f64, |m, a| m.hypot(*a));
                if slack.abs() <= CORNER * terms.max(length * reach) {
                    close[entering] = true;
                    break;
                }
                return Err(NumericError::Infeasible {
                    constraint: entering,
                });
            }
            if moves {
                for (x, z) in x.iter_mut().zip(&z) {
                    *x += step * z;
                }
                reach = farthest(&x, reach);
            }
            for (held, r) in held.iter_mut().zip(&r) {
                *held -= step * r;
            }
            taken += step;
            if step == full {
                active.push((entering, sign));
                held.push(taken);
                break;
            }
            active.remove(partial.1);
            held.remove(partial.1);
        }
    }
    let mut multipliers = vec![0.0; count];
    for (&(i, sign), &m) in active.iter().zip(&held) {
        multipliers[i] = sign * m;
    }
    let gradient: Vec<f64> = g.mul_vec(&x)?.iter().zip(c).map(|(g, c)| g + c).collect();
    let both = gradient
        .iter()
        .zip(c)
        .zip(&x)
        .map(|((g, c), x)| 0.5 * (g + c) * x);
    let value = both.sum();
    Ok(minimum(
        x,
        multipliers,
        constraints,
        iterations,
        (value, gradient),
    ))
}

/// With `N` the active rows and `a` the entering one: `r` solving `N G^-1 N^T r = N G^-1 a` and
/// `z = G^-1 (a - N^T r)`, and `a G^-1 a`, what `a z` would be without `N`.
fn direction(
    factor: &Cholesky,
    constraints: &LinearConstraints,
    active: &[(usize, f64)],
    row: &[f64],
) -> NumericResult<(Vec<f64>, Vec<f64>, f64)> {
    let dot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(a, b)| a * b).sum() };
    let bent = factor.solve(row)?.x;
    let free = dot(&bent, row);
    if active.is_empty() {
        return Ok((bent, Vec::new(), free));
    }
    let rows: Vec<Vec<f64>> = active
        .iter()
        .map(|&(i, sign)| constraints.rows.row(i).iter().map(|a| sign * a).collect())
        .collect();
    let bends: Vec<Vec<f64>> = rows
        .iter()
        .map(|r| Ok(factor.solve(r)?.x))
        .collect::<NumericResult<_>>()?;
    let k = rows.len();
    let gram = Matrix::from_fn(k, k, |i, j| {
        0.5 * (dot(&rows[i], &bends[j]) + dot(&rows[j], &bends[i]))
    });
    let along: Vec<f64> = bends.iter().map(|b| dot(b, row)).collect();
    let r = Cholesky::new(&gram)?.solve(&along)?.x;
    let mut z = bent;
    for (r, bend) in r.iter().zip(&bends) {
        for (z, b) in z.iter_mut().zip(bend) {
            *z -= r * b;
        }
    }
    Ok((z, r, free))
}

/// Minimise `c^T x` under linear constraints; `x` may have either sign.
///
/// ```
/// use axiolid_numeric::{linear_program, LinearConstraints, Matrix};
///
/// // The lowest point of `y >= x` and `y >= 1 - x`.
/// let constraints = LinearConstraints {
///     rows: Matrix::from_rows(&[&[-1.0, 1.0], &[1.0, 1.0]])?,
///     right: vec![0.0, 1.0],
///     equalities: 0,
/// };
/// let found = linear_program(&[0.0, 1.0], &constraints)?;
/// assert_eq!((found.x, found.value), (vec![0.5, 0.5], 0.5));
/// # Ok::<(), axiolid_numeric::NumericError>(())
/// ```
///
/// # Errors
///
/// Refuses sizes that disagree, values that are not finite, constraints that no point satisfies
/// ([`NumericError::Infeasible`]) and a function that falls without end
/// ([`NumericError::Unbounded`]).
pub fn linear_program(c: &[f64], constraints: &LinearConstraints) -> NumericResult<ProgramMinimum> {
    let n = c.len();
    all_finite(c, "linear term")?;
    constraints.check(n)?;
    let count = constraints.rows.rows();
    let mut table = Tableau::new(constraints, n);
    // First the artificial unknowns to nothing, then the function.
    let mut cost = vec![0.0; table.columns];
    cost[table.artificial..].fill(1.0);
    table.minimise(&cost, table.columns)?;
    let scale = constraints
        .right
        .iter()
        .fold(1.0_f64, |m, r| m.max(r.abs()));
    if let Some(row) =
        (0..count).find(|&i| table.basis[i] >= table.artificial && table.value(i) > 1e-10 * scale)
    {
        return Err(NumericError::Infeasible {
            constraint: table.basis[row] - table.artificial,
        });
    }
    let mut cost = vec![0.0; table.columns];
    for (j, c) in c.iter().enumerate() {
        (cost[j], cost[n + j]) = (*c, -c);
    }
    table.minimise(&cost, table.artificial)?;
    let mut x = vec![0.0; n];
    for i in 0..count {
        let j = table.basis[i];
        if j < 2 * n {
            x[j % n] += if j < n {
                table.value(i)
            } else {
                -table.value(i)
            };
        }
    }
    // An artificial unknown's cost is less what a unit of its row is worth.
    let reduced = table.reduced(&cost);
    let multipliers: Vec<f64> = (0..count)
        .map(|i| {
            let worth = -table.signs[i] * reduced[table.artificial + i];
            if i < constraints.equalities {
                worth
            } else {
                worth.max(0.0)
            }
        })
        .collect();
    let value = c.iter().zip(&x).map(|(c, x)| c * x).sum();
    let iterations = table.pivots;
    Ok(minimum(
        x,
        multipliers,
        constraints,
        iterations,
        (value, c.to_vec()),
    ))
}

/// Constraints as `A y = b` with `y >= 0` and `b >= 0`: the unknowns' positive and negative parts,
/// one more unknown per inequality for how far it is over, and an artificial one per row, which
/// the basis starts from.
struct Tableau {
    /// Per row its coefficients and, last, its right-hand side.
    rows: Vec<Vec<f64>>,
    /// Per row the unknown it gives the value of.
    basis: Vec<usize>,
    /// Per row, whether it was turned round to make its right-hand side positive.
    signs: Vec<f64>,
    artificial: usize,
    columns: usize,
    pivots: usize,
}

impl Tableau {
    fn new(constraints: &LinearConstraints, n: usize) -> Self {
        let count = constraints.rows.rows();
        let over = count - constraints.equalities;
        let artificial = 2 * n + over;
        let columns = artificial + count;
        let mut signs = Vec::with_capacity(count);
        let rows = (0..count)
            .map(|i| {
                let sign = if constraints.right[i] < 0.0 {
                    -1.0
                } else {
                    1.0
                };
                signs.push(sign);
                let mut row = vec![0.0; columns + 1];
                for (j, a) in constraints.rows.row(i).iter().enumerate() {
                    (row[j], row[n + j]) = (sign * a, -sign * a);
                }
                if i >= constraints.equalities {
                    row[2 * n + i - constraints.equalities] = -sign;
                }
                row[artificial + i] = 1.0;
                row[columns] = sign * constraints.right[i];
                row
            })
            .collect();
        Self {
            rows,
            basis: (artificial..columns).collect(),
            signs,
            artificial,
            columns,
            pivots: 0,
        }
    }

    fn value(&self, row: usize) -> f64 {
        self.rows[row][self.columns]
    }

    /// The cost of a unit of each unknown, the basis following it.
    fn reduced(&self, cost: &[f64]) -> Vec<f64> {
        (0..self.columns)
            .map(|j| {
                let follows = self.basis.iter().zip(&self.rows);
                follows.fold(cost[j], |sum, (&b, row)| sum - cost[b] * row[j])
            })
            .collect()
    }

    /// Bring the cost to its least over the unknowns before `allowed`.
    fn minimise(&mut self, cost: &[f64], allowed: usize) -> NumericResult<()> {
        let size = cost.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
        loop {
            let reduced = self.reduced(cost);
            // The first that lowers the cost, not the steepest: so no basis comes twice.
            let Some(entering) = (0..allowed).find(|&j| reduced[j] < -1e-11 * size) else {
                return Ok(());
            };
            let mut leaving: Option<(usize, f64)> = None;
            for (i, row) in self.rows.iter().enumerate() {
                // An artificial unknown at nothing leaves for any coefficient, to stay there.
                let gone = self.basis[i] >= self.artificial && allowed <= self.artificial;
                let a = row[entering];
                if a > 1e-11 || (gone && a < -1e-11) {
                    let ratio = if gone { 0.0 } else { row[self.columns] / a };
                    let better = leaving.is_none_or(|(k, best)| {
                        ratio < best || (ratio == best && self.basis[i] < self.basis[k])
                    });
                    if better {
                        leaving = Some((i, ratio));
                    }
                }
            }
            let Some((row, _)) = leaving else {
                return Err(NumericError::Unbounded);
            };
            self.pivots += 1;
            if self.pivots > 5_000 + 200 * self.columns {
                return Err(NumericError::NotConverged {
                    name: "linear program",
                    error_estimate: -reduced[entering],
                });
            }
            self.pivot(row, entering);
        }
    }

    fn pivot(&mut self, row: usize, column: usize) {
        let by = self.rows[row][column];
        for a in &mut self.rows[row] {
            *a /= by;
        }
        let pivot = self.rows[row].clone();
        for (i, other) in self.rows.iter_mut().enumerate() {
            let times = other[column];
            if i != row && times != 0.0 {
                for (a, p) in other.iter_mut().zip(&pivot) {
                    *a -= times * p;
                }
                other[column] = 0.0;
                // Rounding must not leave a basic unknown below nothing.
                let last = other.len() - 1;
                if other[last] < 0.0 && other[last] > -1e-12 * (1.0 + times.abs()) {
                    other[last] = 0.0;
                }
            }
        }
        self.basis[row] = column;
    }
}
