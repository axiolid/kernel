//! The derivative tower of a second field along an implicit curve (#427,
//! ADR 0077), for the Rolle chain of [`crate::root_chain`].
//!
//! With `F` the field whose zero set is the curve and `H` the other, put
//! `H_0 = H` and `H_{j+1} = det(grad F, grad H_j) = F_u ∂_v H_j - F_v ∂_u H_j`.
//! Along the curve `d(G|C)/ds = ±det(grad F, grad G) / |grad F|`, so
//! `H_{j+1}|C` is `H_j|C`'s derivative up to a factor that never vanishes,
//! with a sign that is constant along a regular stretch. These values do
//! not depend on which parameter a cell leaves free, so a stretch can cross
//! a cell join.
//!
//! In a cell the curve is `(f, w(f))` with `f` free and `w` solved, and
//! `H_{j+1}|C = σ F_w|C d/df (H_j|C)` with `σ = -1` for `Axis::U` and `+1`
//! for `Axis::V`. So the tower follows from univariate Taylor coefficients
//! alone. Those of `w` come from the implicit equation, and the coefficient
//! of order `n` of a composite is a polynomial of the partials of the
//! fields up to order `n` and of the coefficients of `w`. Each partial is
//! enclosed over one box certain to hold the stretch's points, so the
//! results enclose every point of the stretch at once.
//!
//! Such an enclosure is off by the stretch's width, and where the second field
//! is flat along the curve its values are far smaller than that. So the
//! coefficients at the middle of the stretch, enclosed tightly, are read as a
//! polynomial whose remainder is the enclosure over the stretch
//! ([`centred`], #451).

use std::cell::OnceCell;

use axiolid_core::{Point2, Scalar};
use axiolid_curve::implicit::{bound_simple, partial, Cell};
use axiolid_curve::{Axis, Field2, ImplicitCurve2};

use crate::interval::I;
use crate::root_chain::{centred, Tower, MAX_CONTACT_ORDER};

/// Orders past the last asked for that the Taylor form of a stretch reads: the last
/// of them its remainder.
const BEYOND: usize = 1;
/// The same at the cap. The highest order has to be signed over a stretch wide enough
/// for the value to be told from rounding at its ends, `width^8` of it, so its own
/// enclosure must stay sharp there (#451).
const BEYOND_CAP: usize = 3;
/// Partials stored per field: `(i, j)` with `i + j < STRIDE`.
const STRIDE: usize = MAX_CONTACT_ORDER + BEYOND_CAP + 1;

/// The last order a stretch is read to for the orders up to `order`.
fn last_order(order: usize) -> usize {
    order
        + if order == MAX_CONTACT_ORDER {
            BEYOND_CAP
        } else {
            BEYOND
        }
}

/// A curve's field and a second field, with their partials built on demand.
pub(crate) struct CurveTower<'a> {
    curve: &'a ImplicitCurve2,
    other: &'a Field2,
    /// `∂_v^j ∂_u^i` of the curve's field at `i * STRIDE + j`.
    own: Vec<OnceCell<Field2>>,
    /// The same for the second field.
    second: Vec<OnceCell<Field2>>,
}

fn part<'f>(root: &'f Field2, cells: &'f [OnceCell<Field2>], i: usize, j: usize) -> &'f Field2 {
    if i == 0 && j == 0 {
        return root;
    }
    cells[i * STRIDE + j].get_or_init(|| {
        if j > 0 {
            partial(part(root, cells, i, j - 1), false)
        } else {
            partial(part(root, cells, i - 1, 0), true)
        }
    })
}

fn factorial(n: usize) -> Scalar {
    (1..=n).map(|k| k as Scalar).product()
}

impl<'a> CurveTower<'a> {
    pub(crate) fn new(curve: &'a ImplicitCurve2, other: &'a Field2) -> Self {
        let empty = || (0..STRIDE * STRIDE).map(|_| OnceCell::new()).collect();
        Self {
            curve,
            other,
            own: empty(),
            second: empty(),
        }
    }

    fn own_part(&self, i: usize, j: usize) -> &Field2 {
        part(&self.curve.field, &self.own, i, j)
    }

    fn other_part(&self, i: usize, j: usize) -> &Field2 {
        part(self.other, &self.second, i, j)
    }

    /// The tower over local parameters `[s0, s1]` of one cell: enclosures of
    /// `H_0..=H_order`. `None` for a bridge (see [`BridgeTower`]), or where
    /// the solved parameter's partial is not bounded away from zero.
    ///
    /// Over a stretch each is also read by its Taylor form about the middle in the
    /// free parameter ([`centred`]), and the two enclosures are met.
    fn cell_enclose(&self, index: usize, s0: Scalar, s1: Scalar, order: usize) -> Option<Vec<I>> {
        if s0 == s1 {
            let levels = self.cell_levels(index, s0, s0, order)?;
            return Some(levels.iter().map(|level| level[0]).collect());
        }
        let cell = &self.curve.cells[index];
        let free = |s: Scalar| {
            let (from, to) = (I::point(cell.from), I::point(cell.to));
            from.add(to.sub(from).mul(I::point(s)))
        };
        let middle = 0.5 * (s0 + s1);
        let last = last_order(order);
        let over = self.cell_levels(index, s0, s1, last)?;
        let at = self.cell_levels(index, middle, middle, last)?;
        let reach = free(s0).hull(free(s1)).sub(free(middle));
        Some(centred(&at[..=order], &over[..=order], reach))
    }

    /// The Taylor coefficients, in the cell's free parameter, of `H_0..=H_n` along the
    /// curve: `[j][m]` of order `m` of `H_j`, to order `n - j`, each enclosed over
    /// all of `[s0, s1]`.
    fn cell_levels(&self, index: usize, s0: Scalar, s1: Scalar, n: usize) -> Option<Vec<Vec<I>>> {
        let cell = &self.curve.cells[index];
        if cell.bridge.is_some() {
            return None;
        }
        let axis = cell.axis;
        let free = |s: Scalar| cell.from + (cell.to - cell.from) * s;
        let place = |f: Scalar, w: Scalar| match axis {
            Axis::U => Point2::new(f, w),
            Axis::V => Point2::new(w, f),
        };
        let boxed = |f: (Scalar, Scalar), w: (Scalar, Scalar)| {
            let (a, b) = (place(f.0, w.0), place(f.1, w.1));
            Cell {
                lo: a.min(b),
                hi: a.max(b),
            }
        };
        let (f0, f1) = (free(s0), free(s1));
        let (f_lo, f_hi) = (f0.min(f1), f0.max(f1));
        let w0 = self.curve.solve_cell(cell, f0)?;
        // The partial along the free parameter and along the solved one.
        let (d_free, d_solved) = match axis {
            Axis::U => (self.own_part(1, 0), self.own_part(0, 1)),
            Axis::V => (self.own_part(0, 1), self.own_part(1, 0)),
        };
        let whole = boxed((f_lo, f_hi), (cell.low, cell.high));
        let solved = bound_simple(d_solved, &whole);
        if solved.lo <= 0.0 && solved.hi >= 0.0 {
            return None;
        }
        let mut floor = solved.lo.abs().min(solved.hi.abs());
        let mut big = {
            let r = bound_simple(d_free, &whole);
            r.lo.abs().max(r.hi.abs())
        };
        // The solved value itself is a rounded root, and one that snapped
        // to the end of its bracket may be just outside it: its residual
        // bounds its distance from the true one, so the hull is the reach
        // inside the bracket, widened by that distance past it.
        let residual = bound_simple(&self.curve.field, &boxed((f0, f0), (w0, w0)));
        let size = residual.lo.abs().max(residual.hi.abs());
        let mut tries = 0;
        let hull = loop {
            let reach = big / floor * (f_hi - f_lo);
            let slack = size / floor;
            let span = I::new(
                (w0 - reach).max(cell.low) - slack,
                (w0 + reach).min(cell.high) + slack,
            );
            let hull = boxed((f_lo, f_hi), (span.lo, span.hi));
            let along = bound_simple(d_solved, &hull);
            if along.lo <= 0.0 && along.hi >= 0.0 {
                return None;
            }
            let (floor_hull, big_hull) = {
                let r = bound_simple(d_free, &hull);
                (
                    along.lo.abs().min(along.hi.abs()),
                    r.lo.abs().max(r.hi.abs()),
                )
            };
            // Past the bracket the partials may be worse than assumed.
            if floor_hull >= floor && big_hull <= big {
                break hull;
            }
            tries += 1;
            if tries > 4 {
                return None;
            }
            floor = floor.min(floor_hull);
            big = big.max(big_hull);
        };
        let mut p = vec![vec![I::point(0.0); n + 1]; n + 1];
        let mut q = vec![vec![I::point(0.0); n + 1]; n + 1];
        for a in 0..=n {
            for b in 0..=n - a {
                p[a][b] = self.taylor(true, axis, &hull, a, b)?;
                q[a][b] = self.taylor(false, axis, &hull, a, b)?;
            }
        }
        // D[b][m]: the coefficient of order m of (w - w0)^b.
        let mut d = vec![vec![I::point(0.0); n + 1]; n + 1];
        d[0][0] = I::point(1.0);
        let mut w = vec![I::point(0.0); n + 1];
        for m in 1..=n {
            for b in 2..=m {
                let mut acc = I::point(0.0);
                for i in 1..=m + 1 - b {
                    acc = acc.add(w[i].mul(d[b - 1][m - i]));
                }
                d[b][m] = acc;
            }
            let mut acc = I::point(0.0);
            for a in 0..=m {
                for b in 0..=m - a {
                    if (a, b) == (0, 1) {
                        continue;
                    }
                    acc = acc.add(p[a][b].mul(d[b][m - a]));
                }
            }
            let zero = I::point(0.0);
            w[m] = zero.sub(acc).div(p[0][1])?;
            d[1][m] = w[m];
        }
        let sum = |c: &dyn Fn(usize, usize) -> I, m: usize| {
            let mut acc = I::point(0.0);
            for a in 0..=m {
                for (b, row) in d.iter().enumerate().take(m - a + 1) {
                    let x = row[m - a];
                    if x.lo == 0.0 && x.hi == 0.0 {
                        continue;
                    }
                    acc = acc.add(c(a, b).mul(x));
                }
            }
            acc
        };
        let h: Vec<I> = (0..=n).map(|m| sum(&|a, b| q[a][b], m)).collect();
        // F_w along the curve.
        let g: Vec<I> = (0..n)
            .map(|m| sum(&|a, b| p[a][b + 1].scale((b + 1) as Scalar), m))
            .collect();
        let sigma: Scalar = match axis {
            Axis::U => -1.0,
            Axis::V => 1.0,
        };
        let mut out = vec![h];
        for j in 0..n {
            let level = &out[j];
            let mut next = Vec::with_capacity(n - j);
            for m in 0..n - j {
                let mut acc = I::point(0.0);
                for i in 0..=m {
                    let derived = level[m - i + 1].scale((m - i + 1) as Scalar);
                    acc = acc.add(g[i].mul(derived));
                }
                next.push(acc.scale(sigma));
            }
            out.push(next);
        }
        let mut all = out.iter().flatten();
        all.all(|x| x.is_finite()).then_some(out)
    }

    /// The Taylor coefficient `∂_f^a ∂_w^b / (a! b!)` of the curve's field
    /// (`own`) or of the second one, enclosed over `hull`.
    fn taylor(&self, own: bool, axis: Axis, hull: &Cell, a: usize, b: usize) -> Option<I> {
        let (i, j) = match axis {
            Axis::U => (a, b),
            Axis::V => (b, a),
        };
        let field = if own {
            self.own_part(i, j)
        } else {
            self.other_part(i, j)
        };
        I::from_range(bound_simple(field, hull)).div(I::point(factorial(a) * factorial(b)))
    }

    fn cell_of(&self, t: Scalar) -> usize {
        (t.floor().max(0.0) as usize).min(self.curve.cells.len() - 1)
    }
}

impl Tower for CurveTower<'_> {
    fn enclose(&self, t0: Scalar, t1: Scalar, order: usize) -> Option<Vec<I>> {
        let n = self.curve.cells.len();
        if order > MAX_CONTACT_ORDER
            || n == 0
            || t0.is_nan()
            || t1.is_nan()
            || t0 > t1
            || t0 < 0.0
            || t1 > n as Scalar
        {
            return None;
        }
        if t0 == t1 {
            // A join belongs to the cell on its right, or to the one on its
            // left when that is a bridge.
            let c = self.cell_of(t0);
            let s = |c: usize| (t0 - c as Scalar).clamp(0.0, 1.0);
            return self.cell_enclose(c, s(c), s(c), order).or_else(|| {
                (c > 0 && t0 == c as Scalar)
                    .then(|| self.cell_enclose(c - 1, 1.0, 1.0, order))
                    .flatten()
            });
        }
        let first = self.cell_of(t0);
        let last = ((t1.ceil() as usize).max(1) - 1).min(n - 1);
        let mut out: Option<Vec<I>> = None;
        for c in first..=last {
            let (a, b) = (
                (t0 - c as Scalar).clamp(0.0, 1.0),
                (t1 - c as Scalar).clamp(0.0, 1.0),
            );
            let e = self.cell_enclose(c, a, b, order)?;
            out = Some(match out {
                None => e,
                Some(o) => o.iter().zip(&e).map(|(x, y)| x.hull(*y)).collect(),
            });
        }
        out
    }

    fn joins(&self, t0: Scalar, t1: Scalar) -> Vec<Scalar> {
        let n = self.curve.cells.len();
        let first = t0.floor() as i64 + 1;
        let last = (t1.ceil() as i64 - 1).min(n as i64 - 1);
        (first..=last)
            .map(|k| k as Scalar)
            .filter(|&k| k > t0 && k < t1)
            .collect()
    }
}

/// The tower along one bridge cell (#441).
///
/// There the curve is no zero of its field but the cell's own cubic, so
/// nothing is solved: with `s` the cell's parameter both coordinates are
/// polynomials of it, and `H_j` is the second field's Taylor coefficient of
/// order `j` along them, its `j`-th derivative by `s` over `j!`. Its values are not those of [`CurveTower`] beyond `H_0`,
/// so a bridge is isolated by itself and not joined to its neighbours.
pub(crate) struct BridgeTower<'a> {
    tower: &'a CurveTower<'a>,
    index: usize,
    axis: Axis,
    /// The free parameter at `s = 0` and its rate.
    free: [I; 2],
    /// The cubic of the solved parameter, in powers of `s`.
    solved: [I; 4],
}

impl<'a> BridgeTower<'a> {
    /// The tower of cell `index`, or `None` when it is no bridge.
    pub(crate) fn new(tower: &'a CurveTower<'a>, index: usize) -> Option<Self> {
        let cell = &tower.curve.cells[index];
        let (m0, m1) = cell.bridge?;
        let p = I::point;
        let span = p(cell.to).sub(p(cell.from));
        let (w0, w1) = (p(cell.low), p(cell.high));
        let (a, b) = (p(m0).mul(span), p(m1).mul(span));
        let rise = w1.sub(w0);
        Some(Self {
            tower,
            index,
            axis: cell.axis,
            free: [p(cell.from), span],
            solved: [
                w0,
                a,
                rise.scale(3.0).sub(a.scale(2.0)).sub(b),
                a.add(b).sub(rise.scale(2.0)),
            ],
        })
    }
}

/// The Taylor coefficients of a polynomial enclosed over `[s0, s1]`, centred.
fn taylor_over(c: &[I], s0: Scalar, s1: Scalar) -> Vec<I> {
    let middle = I::point(0.5 * (s0 + s1));
    let reach = I::point(s0).sub(middle).hull(I::point(s1).sub(middle));
    let shifted = |c: &[I], by: I| -> Vec<I> {
        let mut c = c.to_vec();
        for low in 0..c.len() {
            for k in (low..c.len() - 1).rev() {
                c[k] = c[k].add(c[k + 1].mul(by));
            }
        }
        c
    };
    shifted(&shifted(c, middle), reach)
}

impl Tower for BridgeTower<'_> {
    fn enclose(&self, t0: Scalar, t1: Scalar, order: usize) -> Option<Vec<I>> {
        let start = self.index as Scalar;
        if order > MAX_CONTACT_ORDER || !(start <= t0 && t0 <= t1 && t1 <= start + 1.0) {
            return None;
        }
        let (s0, s1) = (t0 - start, t1 - start);
        if s0 == s1 {
            return self.coefficients(s0, s0, order);
        }
        // `H_j` is the coefficient of order `j`, and that of order `m` of `H_j` is
        // `C(j + m, m)` times the one of order `j + m`.
        let last = last_order(order);
        let levels = |c: Vec<I>| -> Vec<Vec<I>> {
            let binomial =
                |j: usize, m: usize| (1..=m).fold(1.0, |b, k| b * (j + k) as Scalar / k as Scalar);
            let level = |j: usize| {
                (0..=last - j)
                    .map(|m| c[j + m].scale(binomial(j, m)))
                    .collect()
            };
            (0..=order).map(level).collect()
        };
        let middle = 0.5 * (s0 + s1);
        let over = levels(self.coefficients(s0, s1, last)?);
        let at = levels(self.coefficients(middle, middle, last)?);
        Some(centred(&at, &over, I::new(s0 - middle, s1 - middle)))
    }

    fn joins(&self, _: Scalar, _: Scalar) -> Vec<Scalar> {
        Vec::new()
    }
}

impl BridgeTower<'_> {
    /// The Taylor coefficients of the second field along the cell, of orders `0..=order`,
    /// each enclosed over all of `[s0, s1]`.
    fn coefficients(&self, s0: Scalar, s1: Scalar, order: usize) -> Option<Vec<I>> {
        let free = taylor_over(&self.free, s0, s1);
        let solved = taylor_over(&self.solved, s0, s1);
        let (u, v) = match self.axis {
            Axis::U => (free[0], solved[0]),
            Axis::V => (solved[0], free[0]),
        };
        let hull = Cell {
            lo: Point2::new(u.lo, v.lo),
            hi: Point2::new(u.hi, v.hi),
        };
        // The coefficients of `h` in `(rate h)^a (w1 h + w2 h^2 + w3 h^3)^b`,
        // against the field's own.
        let zero = I::point(0.0);
        let mut out = vec![zero; order + 1];
        let mut power = vec![zero; order + 1];
        power[0] = I::point(1.0);
        for b in 0..=order {
            let mut term = power.clone();
            for a in 0..=order - b {
                let c = self.tower.taylor(false, self.axis, &hull, a, b)?;
                for (sum, x) in out.iter_mut().zip(&term) {
                    *sum = sum.add(c.mul(*x));
                }
                // One more factor of `rate h`.
                for k in (0..=order).rev() {
                    term[k] = if k == 0 {
                        zero
                    } else {
                        term[k - 1].mul(free[1])
                    };
                }
            }
            let mut next = vec![zero; order + 1];
            for (k, slot) in next.iter_mut().enumerate() {
                for (i, w) in solved.iter().enumerate().skip(1) {
                    if i <= k {
                        *slot = slot.add(w.mul(power[k - i]));
                    }
                }
            }
            power = next;
        }
        out.iter().all(|x| x.is_finite()).then_some(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::implicit_trace::{trace_within, Periodic};
    use axiolid_curve::implicit::{Basis, SeriesField2};
    use axiolid_curve::ImplicitCell;

    fn power(terms: &[(usize, usize, Scalar)]) -> Field2 {
        let mut c = vec![vec![0.0; 5]; 5];
        for &(i, j, x) in terms {
            c[i][j] += x;
        }
        Field2::Series(SeriesField2 {
            u: Basis::Power,
            v: Basis::Power,
            coefficients: c,
        })
    }

    fn traced(field: &Field2) -> ImplicitCurve2 {
        let window = Cell {
            lo: Point2::new(-1.0, -1.0),
            hi: Point2::new(1.0, 1.0),
        };
        let mut curves = trace_within(field, window, Periodic { u: false, v: false }, 1 << 20)
            .expect("a traced curve");
        assert_eq!(curves.len(), 1);
        curves.remove(0)
    }

    fn contains(e: I, x: Scalar) -> bool {
        e.lo <= x && x <= e.hi
    }

    #[test]
    fn the_tower_of_a_graph_is_the_signed_derivatives() {
        // F = v - 0.3 u^2, H = F + u^4 + 0.5 u: on the curve H is
        // h(u) = u^4 + 0.5 u, and H_j|C = (-1)^j h^(j)(u).
        let f = power(&[(0, 1, 1.0), (2, 0, -0.3)]);
        let h = power(&[(0, 1, 1.0), (2, 0, -0.3), (4, 0, 1.0), (1, 0, 0.5)]);
        let curve = traced(&f);
        let tower = CurveTower::new(&curve, &h);
        for i in 0..=40 {
            let t = curve.end() * i as Scalar / 40.0;
            let u = curve.point(t).unwrap().x;
            let derivatives = [
                u.powi(4) + 0.5 * u,
                -(4.0 * u.powi(3) + 0.5),
                12.0 * u * u,
                -24.0 * u,
                24.0,
            ];
            let e = tower.enclose(t, t, 4).expect("an enclosure");
            for (j, x) in derivatives.iter().enumerate() {
                assert!(contains(e[j], *x), "H_{j} at t = {t}: {:?} vs {x}", e[j]);
                assert!(e[j].hi - e[j].lo < 1e-9, "H_{j} at t = {t}: {:?}", e[j]);
            }
        }
    }

    #[test]
    fn the_first_level_is_the_determinant_of_the_gradients_on_both_axes() {
        let f = power(&[(2, 0, 1.0), (0, 2, 1.0), (0, 0, -0.25)]);
        let h = power(&[(1, 0, 1.0), (0, 1, 2.0), (0, 0, 0.1)]);
        let curve = traced(&f);
        assert!(curve.cells.iter().any(|c| c.axis == Axis::U));
        assert!(curve.cells.iter().any(|c| c.axis == Axis::V));
        let tower = CurveTower::new(&curve, &h);
        for i in 0..=64 {
            let t = curve.end() * i as Scalar / 64.0;
            let p = curve.point(t).unwrap();
            let (jf, jh) = (f.jet(p), h.jet(p));
            let det = jf.gradient.x * jh.gradient.y - jf.gradient.y * jh.gradient.x;
            let e = tower.enclose(t, t, 1).expect("an enclosure");
            assert!(contains(e[1], det), "t = {t}: {:?} vs {det}", e[1]);
        }
    }

    #[test]
    fn a_stretch_across_joins_holds_the_values_inside_it() {
        let f = power(&[(2, 0, 1.0), (0, 2, 1.0), (0, 0, -0.25)]);
        let curve = traced(&f);
        assert!(curve.cells.len() >= 3);
        // The second field climbs along one half of the loop and falls along
        // the other (`v`), or follows `u + 2 v` with a cubic.
        for h in [
            power(&[(0, 1, 1.0)]),
            power(&[(1, 0, 1.0), (0, 1, 2.0), (0, 0, 0.1), (3, 0, 0.5)]),
        ] {
            let tower = CurveTower::new(&curve, &h);
            let (t0, t1) = (0.4, curve.end() - 0.4);
            assert!(!tower.joins(t0, t1).is_empty());
            let range = tower.enclose(t0, t1, 3).expect("a range enclosure");
            for i in 0..=50 {
                let t = t0 + (t1 - t0) * i as Scalar / 50.0;
                let point = tower.enclose(t, t, 3).expect("a point enclosure");
                for j in 0..=3 {
                    let mid = point[j].mid();
                    assert!(contains(range[j], mid), "H_{j} at t = {t}");
                }
            }
        }
    }

    /// Over stretches of every width, the Taylor form holds the value of every order at
    /// their points, and where the field is flat it is as small as the values are (#451).
    #[test]
    fn a_stretch_is_enclosed_at_every_order_and_sharply_where_it_is_flat() {
        let f = power(&[(0, 1, 1.0), (2, 0, -0.3)]);
        // Along the curve `(u - 1/4)^4 + u^3 v`.
        let flat = [
            (4, 1.0),
            (3, -1.0),
            (2, 0.375),
            (1, -0.0625),
            (0, 1.0 / 256.0),
        ];
        let mut h: Vec<_> = flat.map(|(k, c)| (k, 0, c)).to_vec();
        h.extend([(0, 1, 1.0), (2, 0, -0.3)]);
        let line = power(&h);
        h.push((3, 1, 1.0));
        let (curve, bent) = (traced(&f), power(&h));
        let cell = ImplicitCell {
            axis: Axis::V,
            from: -0.5,
            to: 0.5,
            low: 0.1,
            high: 0.6,
            bridge: Some((1.5, -0.25)),
        };
        let bridged = ImplicitCurve2 {
            field: f.clone(),
            cells: vec![cell],
        };
        let along = CurveTower::new(&curve, &bent);
        let over = CurveTower::new(&bridged, &bent);
        let bridge = BridgeTower::new(&over, 0).expect("a bridge");
        let towers: [(&dyn Tower, Scalar); 2] = [(&along, curve.end()), (&bridge, 1.0)];
        for (tower, end) in towers {
            for k in 0..60 {
                let width = end * 0.7f64.powi(k % 20);
                let from = (end - width) * f64::from(k * 7 % 13) / 13.0;
                let to = (from + width).min(end);
                let range = tower.enclose(from, to, 8).expect("a range");
                for i in 0..=16 {
                    let t = from + (to - from) * f64::from(i) / 16.0;
                    let point = tower.enclose(t, t, 8).expect("a point");
                    for (order, (over, at)) in range.iter().zip(&point).enumerate() {
                        let mid = at.mid();
                        assert!(contains(*over, mid), "H_{order} at {t} of {from}..{to}");
                    }
                }
            }
        }
        // `(u - 1/4)^4` within 1/20 of 1/4 is at most 6.3e-6.
        let tower = CurveTower::new(&curve, &line);
        let at = |u: Scalar| {
            let (mut lo, mut hi) = (0.0, curve.end());
            for _ in 0..60 {
                let m = 0.5 * (lo + hi);
                if (curve.point(m).unwrap().x < u) == (curve.point(0.0).unwrap().x < u) {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            lo
        };
        let (a, b) = (at(0.2), at(0.3));
        let range = tower.enclose(a.min(b), a.max(b), 4).expect("a range")[0];
        assert!(range.hi < 1e-4 && range.lo > -1e-4, "{range:?}");
    }

    #[test]
    fn a_root_snapped_to_the_end_of_its_bracket_is_still_held() {
        // The bracket's lower end is 1e-13 above the curve's point at
        // u = 0.5: the solved value snaps to it, within the rounding scale
        // of the field, and the true point lies just outside the bracket.
        let f = power(&[(0, 1, 1.0), (2, 0, -0.3)]);
        let curve = ImplicitCurve2 {
            field: f,
            cells: vec![ImplicitCell {
                axis: Axis::U,
                from: 0.5,
                to: 0.6,
                low: 0.075 + 1e-13,
                high: 0.4,
                bridge: None,
            }],
        };
        let h = power(&[(0, 1, 1.0)]);
        let tower = CurveTower::new(&curve, &h);
        let e = tower.enclose(0.0, 0.0, 1).expect("an enclosure");
        assert!(contains(e[0], 0.075), "{:?}", e[0]);
        assert!(contains(e[1], -0.3), "{:?}", e[1]);
    }
}
