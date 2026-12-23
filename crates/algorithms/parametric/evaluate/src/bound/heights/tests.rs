//! Certified heights against profiles integrated and inverted independently,
//! and against the circle a constant curvature draws.

use super::*;
use axiolid_curve::{CurvatureLaw, Harmonic};

/// The height, grade and second derivative at `d` of the profile that starts at
/// `height` and `grade` with curvature `k`, whose turning over `[0, s]` is
/// `turn`: compensated Simpson over the exact heading, the arc length by
/// bisection.
fn reference(
    (height, grade): (Scalar, Scalar),
    k: &dyn Fn(Scalar) -> Scalar,
    turn: &dyn Fn(Scalar) -> Scalar,
    d: Scalar,
) -> Vertical {
    let start = grade.atan();
    let at = |s: Scalar| {
        let n = 4000;
        let h = s / Scalar::from(n);
        let (mut sum, mut lost) = ([0.0; 2], [0.0; 2]);
        for i in 0..=n {
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            let theta = start + turn(h * Scalar::from(i));
            for (axis, value) in [theta.cos(), theta.sin()].into_iter().enumerate() {
                let add = weight * value * h / 3.0 - lost[axis];
                let next = sum[axis] + add;
                lost[axis] = (next - sum[axis]) - add;
                sum[axis] = next;
            }
        }
        sum
    };
    let (mut lo, mut hi) = (0.0, 4.0 * d + 1.0);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if at(mid)[0] < d {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let s = 0.5 * (lo + hi);
    let theta = start + turn(s);
    [height + at(s)[1], theta.tan(), k(s) / theta.cos().powi(3)]
}

fn holds(table: &HeightTable, d: Scalar, want: Vertical, what: &str) {
    let got = table
        .read(d)
        .unwrap_or_else(|| panic!("{what}: no read at {d}"));
    let errors = table.errors();
    for (k, name) in ["height", "grade", "bend"].into_iter().enumerate() {
        let off = (got[k] - want[k]).abs();
        // The reference itself is good to a few parts in 1e13.
        assert!(
            off <= errors[k] + 1e-12 * (1.0 + want[k].abs()),
            "{what}: {name} at {d} off by {off:e}, bound {:e}",
            errors[k]
        );
    }
}

#[test]
fn a_vertical_clothoid_is_within_its_certified_errors() {
    let (from, to, length) = (0.0, 1.0 / 300.0, 60.0);
    let rate = (to - from) / length;
    for (start, error) in [
        ((0.0, 0.01), 1e-6),
        ((50.0, -0.03), 1e-9),
        ((-7.5, 0.4), 1e-4),
    ] {
        let law =
            ElevationLaw::intrinsic(start.0, start.1, CurvatureLaw::clothoid(from, to, length));
        let table = HeightTable::new(&law, error, length).expect("certified");
        let errors = table.errors();
        assert!(errors[0] <= 1.1 * error + 1e-10, "{errors:?} for {error:e}");
        assert!(errors[1] < 1e-6 && errors[2] < 1e-7, "{errors:?}");
        for d in [0.0, 1e-3, 7.0, 33.3, 59.9, 60.0] {
            let want = reference(
                start,
                &|s| from + rate * s,
                &|s| from * s + 0.5 * rate * s * s,
                d,
            );
            holds(&table, d, want, "clothoid");
        }
        assert!(table.read(60.1).is_none() && table.read(-0.1).is_none());
    }
}

#[test]
fn a_profile_of_constant_curvature_is_the_circular_arc() {
    for (radius, end) in [(500.0, 80.0), (-300.0, 60.0), (40.0, 30.0)] {
        let law = ElevationLaw::intrinsic(12.0, 0.05, CurvatureLaw::circular(1.0 / radius));
        let arc = ElevationLaw::CircularArc {
            height: 12.0,
            grade: 0.05,
            radius,
        };
        let table = HeightTable::new(&law, 1e-8, end).expect("certified");
        for i in 0..=20 {
            let d = end * Scalar::from(i) / 20.0;
            let want = [
                arc.height_at(d).unwrap(),
                arc.grade_at(d).unwrap(),
                elevation::elevation_second(&arc, d).unwrap(),
            ];
            holds(&table, d, want, "arc");
        }
    }
}

/// A ripple the law's turning hides, and a curvature that jumps: the heights
/// and grades are bounded, and the second derivative is not across the jump.
#[test]
fn a_rippling_and_a_jumping_curvature_are_bounded_as_far_as_they_can_be() {
    let (a, w) = (0.01, 50.0);
    let law = ElevationLaw::intrinsic(
        3.0,
        0.02,
        CurvatureLaw::Composite {
            polynomial: vec![1e-3],
            harmonics: vec![Harmonic {
                amplitude: a,
                angular_frequency: w,
                phase: 0.0,
            }],
        },
    );
    let table = HeightTable::new(&law, 1e-6, 5.0).expect("certified");
    for d in [0.4, 2.2, 5.0] {
        let want = reference(
            (3.0, 0.02),
            &|s| 1e-3 + a * (w * s).sin(),
            &|s| 1e-3 * s + a / w * (1.0 - (w * s).cos()),
            d,
        );
        holds(&table, d, want, "ripple");
    }
    let jump = ElevationLaw::intrinsic(
        3.0,
        0.02,
        CurvatureLaw::piecewise(
            vec![20.0],
            vec![CurvatureLaw::circular(0.0), CurvatureLaw::circular(0.005)],
        ),
    );
    let table = HeightTable::new(&jump, 1e-6, 50.0).expect("certified");
    assert!(table.errors()[2].is_infinite());
    assert!(table.errors()[1] < 1e-7);
    // The straight start in closed form.
    holds(&table, 12.0, [3.24, 0.02, 0.0], "before the jump");
}

/// A piecewise profile: closed forms as they are, the clothoid certified, each
/// in its own distance, the piece after a seam read at the seam.
#[test]
fn a_piecewise_profile_reads_each_piece_in_its_own_distance() {
    let clothoid = ElevationLaw::intrinsic(10.4, 0.02, CurvatureLaw::clothoid(0.0, 0.002, 40.0));
    let law = ElevationLaw::Piecewise {
        breaks: vec![20.0, 60.0],
        laws: vec![
            ElevationLaw::Polynomial {
                coefficients: vec![10.0, 0.02],
            },
            clothoid.clone(),
            ElevationLaw::Polynomial {
                coefficients: vec![11.7, 0.06],
            },
        ],
    };
    let table = HeightTable::new(&law, 1e-7, 100.0).expect("certified");
    let alone = HeightTable::new(&clothoid, 1e-7, 40.0).expect("certified");
    assert_eq!(table.read(5.0), Some([10.1, 0.02, 0.0]));
    assert_eq!(table.read(33.25), alone.read(13.25));
    assert_eq!(table.read(20.0), alone.read(0.0));
    assert_eq!(table.read(60.0), Some([11.7, 0.06, 0.0]));
    assert_eq!(table.errors(), alone.errors());
    // Up to a seam the piece that starts there is held too.
    let short = HeightTable::new(&law, 1e-7, 60.0).expect("certified");
    assert_eq!(short.read(60.0), Some([11.7, 0.06, 0.0]));
}

#[test]
fn a_profile_that_turns_vertical_or_is_malformed_has_no_table() {
    // A radius of 10 turns vertical at 10.
    let steep = ElevationLaw::intrinsic(0.0, 0.0, CurvatureLaw::circular(0.1));
    assert!(HeightTable::new(&steep, 1e-6, 9.0).is_some());
    assert!(HeightTable::new(&steep, 1e-6, 10.5).is_none());
    let malformed = ElevationLaw::Piecewise {
        breaks: vec![1.0, 2.0],
        laws: vec![steep],
    };
    assert!(HeightTable::new(&malformed, 1e-6, 0.5).is_none());
}

/// Over any span the bounds hold the exact derivatives, and stay close to the
/// ones an inversion gives.
#[test]
fn the_bounds_over_a_span_hold_the_derivatives() {
    let law = ElevationLaw::intrinsic(5.0, -0.02, CurvatureLaw::clothoid(-0.002, 0.004, 60.0));
    let table = HeightTable::new(&law, 1e-6, 55.0).expect("certified");
    for (lo, hi) in [
        (0.0, 55.0),
        (0.0, 0.1),
        (12.3, 12.31),
        (30.0, 41.0),
        (54.9, 55.0),
    ] {
        let bounds = table.bounds(lo, hi).expect("bounded");
        let mut most = [0.0_f64; 2];
        for i in 0..=200 {
            let d = lo + (hi - lo) * Scalar::from(i) / 200.0;
            let [_, grade, bend] = table.read(d).expect("read");
            most = [most[0].max(grade.abs()), most[1].max(bend.abs())];
        }
        assert!(most[0] <= bounds[0] + 1e-9 && most[1] <= bounds[1] + 1e-9);
        let inverted = elevation::profile_bounds(&law, lo, hi).expect("bounded");
        for (wide, tight) in bounds.into_iter().zip(inverted) {
            assert!(
                wide >= tight * (1.0 - 1e-9) && wide <= 1.05 * tight + 1e-4,
                "{wide} {tight}"
            );
        }
    }
    assert!(table.bounds(50.0, 56.0).is_none());
}
