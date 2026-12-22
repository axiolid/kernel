//! The points just beside a piece, and signs of affine forms at them.
//!
//! For a piece from `A` to `B` the point on its left is
//! `P(ε) = A + ε·d + ε²·n`, with `d` along the piece and `n` its left normal;
//! the point on its right uses `-n`. For an infinitesimal `ε` it lies inside
//! the open arrangement face beside the piece near `A`. An affine form
//! `f(P) = α·x + β·y + γ` then has the sign of the first nonzero of
//!
//! ```text
//! α·x₁ + β·y₁ + γ·w₁      (the value at A, times w₁ > 0)
//! α·d_x + β·d_y           (the slope along the piece)
//! α·n_x + β·n_y           (the slope across it)
//! ```
//!
//! and is `Equal` only when `f` vanishes identically on the path. The first
//! two terms are the same on both sides and the last changes its sign, so one
//! evaluation answers for both. Each term is decided by the interval filter
//! and then exactly.
//!
//! Left and right are those of the stored `(x, y)`; for a store with a
//! negative frame sign ([`ExactPoints::with_frame_sign`]) they trade places
//! in the frame.

use std::cmp::Ordering;

use axiolid_contracts::{GeomResult, Sign};
use axiolid_exact::{Arith, Dyadic, Enclosed, Interval, SignExpr};

use crate::points::{ordering, undecided, ExactPoints, PointId};

/// An affine form `α·x + β·y + γ`, evaluated in either tier. A form made of
/// others is evaluated in the filter first, so it costs exact products only
/// where that fails.
pub trait Affine {
    /// `[α, β, γ]`.
    fn coeffs<T: Arith>(&self) -> [T; 3];
}

/// The two points beside one piece.
#[derive(Debug, Clone)]
pub struct Beside {
    a: [Enclosed; 3],
    d: [Enclosed; 2],
    n: [Enclosed; 2],
}

/// One term of the lexicographic sign.
struct Term<'a, F> {
    beside: &'a Beside,
    form: &'a F,
    order: usize,
}

impl<F: Affine> SignExpr for Term<'_, F> {
    fn sign_in<T: Arith>(&self) -> Option<Sign> {
        let [alpha, beta, gamma] = self.form.coeffs::<T>();
        let value = |x: &Enclosed, y: &Enclosed| {
            alpha
                .mul(&T::from_enclosed(x))
                .add(&beta.mul(&T::from_enclosed(y)))
        };
        match self.order {
            0 => value(&self.beside.a[0], &self.beside.a[1])
                .add(&gamma.mul(&T::from_enclosed(&self.beside.a[2])))
                .sign(),
            1 => value(&self.beside.d[0], &self.beside.d[1]).sign(),
            _ => value(&self.beside.n[0], &self.beside.n[1]).sign(),
        }
    }
}

impl Beside {
    /// The points beside the piece `from -> to`.
    pub fn new(points: &ExactPoints, from: PointId, to: PointId) -> Self {
        let (a, b) = (points.exact(from), points.exact(to));
        let d = [0, 1].map(|axis| b[axis].mul(&a[2]).sub(&a[axis].mul(&b[2])));
        let n = [d[1].neg(), d[0].clone()];
        Self {
            a: a.clone().map(Enclosed::new),
            d: d.map(Enclosed::new),
            n: n.map(Enclosed::new),
        }
    }

    /// The signs of `form` at the left and the right point, as orderings
    /// against zero.
    ///
    /// `known_zero` is the number of leading terms the caller knows to be zero
    /// by identity: 1 when the form vanishes at `from`, 2 when it vanishes at
    /// `to` as well. `escalations` counts the terms the filter could not
    /// decide.
    pub fn signs(
        &self,
        form: &impl Affine,
        known_zero: usize,
        escalations: &mut usize,
    ) -> GeomResult<[Ordering; 2]> {
        for order in known_zero..3 {
            let term = Term {
                beside: self,
                form,
                order,
            };
            let sign = match term.sign_in::<Interval>() {
                Some(sign) => sign,
                None => {
                    *escalations += 1;
                    term.sign_in::<Dyadic>().ok_or_else(undecided)?
                }
            };
            let sign = ordering(sign);
            if sign != Ordering::Equal {
                let right = if order == 2 { sign.reverse() } else { sign };
                return Ok([sign, right]);
            }
        }
        Ok([Ordering::Equal; 2])
    }
}

#[cfg(test)]
mod tests {
    use axiolid_core::Point2;

    use super::*;

    struct Flat([f64; 3]);

    impl Affine for Flat {
        fn coeffs<T: Arith>(&self) -> [T; 3] {
            self.0.map(T::from_f64)
        }
    }

    #[test]
    fn a_form_is_read_at_the_start_then_along_then_across() {
        let mut points = ExactPoints::new();
        let a = points.push_flat(Point2::new(1.0, 1.0)).unwrap();
        let b = points.push_flat(Point2::new(3.0, 1.0)).unwrap();
        let beside = Beside::new(&points, a, b);
        let mut escalations = 0;
        let mut signs = |form| beside.signs(&Flat(form), 0, &mut escalations).unwrap();
        // x - 0: positive at A on both sides.
        assert_eq!(signs([1.0, 0.0, 0.0]), [Ordering::Greater; 2]);
        // 1 - x: zero at A, falling along the piece.
        assert_eq!(signs([-1.0, 0.0, 1.0]), [Ordering::Less; 2]);
        // y - 1: zero along the piece, left is above.
        assert_eq!(signs([0.0, 1.0, -1.0]), [Ordering::Greater, Ordering::Less]);
        assert_eq!(signs([0.0; 3]), [Ordering::Equal; 2]);
        // The known zeros are skipped, not assumed about the rest.
        let known = beside.signs(&Flat([0.0, 1.0, -1.0]), 2, &mut 0).unwrap();
        assert_eq!(known, [Ordering::Greater, Ordering::Less]);
    }
}
