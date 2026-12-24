//! The in-sphere test for points with weights, exactly.
//!
//! A point `p` of weight `w` stands for the sphere of squared radius `w` about it, and the *power* of
//! `x` to it is `|x - p|^2 - w`. Four such points have one sphere to which each has power zero, and a
//! fifth is in conflict with them when it lies inside that by more than its weight allows: the same
//! determinant as the in-sphere test, with `|p|^2 - w` for `|p|^2`.

use axiolid_core::Point3;
use axiolid_exact::{certify, Arith, SignExpr};
use axiolid_guarantees::Sign;

/// A point and its weight.
pub(crate) type Weighted = (Point3, f64);

/// `p - e` and the difference of the lifted coordinates, taken from `e`.
fn row<T: Arith>((p, w): Weighted, (e, v): Weighted) -> [T; 4] {
    let less = |a: f64, b: f64| T::from_f64(a).sub(&T::from_f64(b));
    let [x, y, z] = [less(p.x, e.x), less(p.y, e.y), less(p.z, e.z)];
    let lift = x.mul(&x).add(&y.mul(&y)).add(&z.mul(&z)).sub(&less(w, v));
    [x, y, z, lift]
}

/// The determinant of four rows.
fn determinant<T: Arith>([a, b, c, d]: &[[T; 4]; 4]) -> T {
    let two = |p: &[T; 4], q: &[T; 4], i: usize, j: usize| p[i].mul(&q[j]).sub(&p[j].mul(&q[i]));
    // By the first two rows' and the last two rows' minors (Laplace).
    let pair = |i, j, k, l| two(a, b, i, j).mul(&two(c, d, k, l));
    pair(0, 1, 2, 3)
        .sub(&pair(0, 2, 1, 3))
        .add(&pair(0, 3, 1, 2))
        .add(&pair(1, 2, 0, 3))
        .sub(&pair(1, 3, 0, 2))
        .add(&pair(2, 3, 0, 1))
}

struct Sphere([Weighted; 4], Weighted);

impl SignExpr for Sphere {
    fn sign_in<T: Arith>(&self) -> Option<Sign> {
        determinant(&self.0.map(|p| row::<T>(p, self.1)))
            .neg()
            .sign()
    }
}

struct Circle([Weighted; 3], Weighted);

impl SignExpr for Circle {
    fn sign_in<T: Arith>(&self) -> Option<Sign> {
        let [a, b, c] = self.0.map(|p| row::<T>(p, self.1));
        // Square to the plane, whatever its lift: the four points in it leave that no say.
        let (u, v) = (from(&b, &a), from(&c, &a));
        let minor = |i: usize, j: usize| u[i].mul(&v[j]).sub(&u[j].mul(&v[i]));
        let up = [minor(1, 2), minor(2, 0), minor(0, 1), T::from_f64(0.0)];
        // `a + up` for the fourth point.
        let mut fourth = a.clone();
        for k in 0..3 {
            fourth[k] = fourth[k].add(&up[k]);
        }
        determinant(&[a, b, c, fourth]).neg().sign()
    }
}

fn from<T: Arith>(p: &[T; 4], q: &[T; 4]) -> [T; 3] {
    [0, 1, 2].map(|k| p[k].sub(&q[k]))
}

/// Positive where `e` is in conflict with four points of positive orientation (as
/// [`crate::sos::orientation`]), zero on a tie.
pub(crate) fn in_power_sphere(t: [Weighted; 4], e: Weighted) -> Sign {
    certify(&Sphere(t, e)).unwrap_or(Sign::Zero)
}

/// The same for three points and a fourth in their plane.
pub(crate) fn in_power_circle(t: [Weighted; 3], e: Weighted) -> Sign {
    certify(&Circle(t, e)).unwrap_or(Sign::Zero)
}

#[cfg(test)]
mod tests {
    use super::*;
    use axiolid_predicates::{in_diametral_sphere, insphere};

    #[test]
    fn without_weights_the_signs_are_those_of_the_spheres() {
        let mut state = 5_u64;
        let mut next = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((state >> 40) % 5) as f64
        };
        let mut seen = [0; 3];
        for _ in 0..4000 {
            let mut p = [(); 5].map(|()| Point3::new(next(), next(), next()));
            let volume = (p[1] - p[0]).cross(p[2] - p[0]).dot(p[3] - p[0]);
            if volume == 0.0 {
                continue;
            }
            if volume < 0.0 {
                p.swap(2, 3);
            }
            let [a, b, c, d, e] = p;
            let sign = in_power_sphere([a, b, c, d].map(|p| (p, 0.75)), (e, 0.75));
            assert_eq!(Some(sign), insphere(a, b, d, c, e).sign());
            seen[(sign == Sign::Positive) as usize + 2 * usize::from(sign == Sign::Zero)] += 1;
            // Flat: the third coordinate is one combination of the others.
            let [a, b, c, _, e] = p.map(|p| Point3::new(p.x, p.y, p.x - 2.0 * p.y));
            if (b - a).cross(c - a).length_squared() > 0.0 {
                let sign = in_power_circle([a, b, c].map(|p| (p, -2.0)), (e, -2.0));
                assert_eq!(Some(sign), in_diametral_sphere(a, b, c, e).sign());
            }
        }
        assert!(seen.iter().all(|&n| n > 50), "{seen:?}");
    }
}
