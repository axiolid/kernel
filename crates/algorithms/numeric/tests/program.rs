//! Quadratic and linear programs: closed forms, and random ones against a search of every set of
//! active constraints, which for small programs is the definition.

use axiolid_numeric::{
    linear_program, quadratic_program, LinearConstraints, Lu, Matrix, NumericError,
};

struct Lcg(u64);

impl Lcg {
    fn whole(&mut self, low: i64, high: i64) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (((self.0 >> 33) % (high - low + 1) as u64) as i64 + low) as f64
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn feasible(c: &LinearConstraints, x: &[f64]) -> bool {
    (0..c.right.len()).all(|i| {
        let slack = dot(c.rows.row(i), x) - c.right[i];
        slack > -1e-9 && (i >= c.equalities || slack < 1e-9)
    })
}

/// Random constraints on `n` unknowns, in small whole numbers so that ties are common.
fn constraints(rng: &mut Lcg, n: usize) -> LinearConstraints {
    let count = rng.whole(1, 6) as usize;
    let equalities = usize::from(rng.whole(0, 3) == 0.0);
    let rows = Matrix::from_fn(count, n, |_, _| rng.whole(-3, 3));
    let right = (0..count).map(|_| rng.whole(-4, 4)).collect();
    LinearConstraints {
        rows,
        right,
        equalities,
    }
}

/// Every set of rows, to be held with equality. One without a row that must be is good where that
/// holds anyway.
fn active_sets(c: &LinearConstraints) -> Vec<Vec<usize>> {
    let count = c.right.len();
    let of = |set: usize| (0..count).filter(|i| set >> i & 1 == 1).collect();
    (0..1usize << count).map(of).collect()
}

#[test]
fn a_quadratic_program_is_the_best_of_all_active_sets() {
    let mut rng = Lcg(0x0136_0001);
    let (mut solved, mut empty) = (0, 0);
    for case in 0..3000 {
        let n = 1 + case % 3;
        let b = Matrix::from_fn(n, n, |_, _| rng.whole(-2, 2));
        let g = Matrix::from_fn(n, n, |i, j| {
            let square: f64 = (0..n).map(|k| b[(k, i)] * b[(k, j)]).sum();
            square + f64::from(u8::from(i == j))
        });
        let c: Vec<f64> = (0..n).map(|_| rng.whole(-5, 5)).collect();
        let program = constraints(&mut rng, n);
        let value = |x: &[f64]| 0.5 * dot(&g.mul_vec(x).unwrap(), x) + dot(&c, x);
        // On each set the free minimum of the equalities, by its linear system.
        let mut best = f64::INFINITY;
        for set in active_sets(&program) {
            let k = set.len();
            let system = Matrix::from_fn(n + k, n + k, |i, j| match (i < n, j < n) {
                (true, true) => g[(i, j)],
                (true, false) => program.rows[(set[j - n], i)],
                (false, true) => program.rows[(set[i - n], j)],
                _ => 0.0,
            });
            let mut right: Vec<f64> = c.iter().map(|c| -c).collect();
            right.extend(set.iter().map(|&i| program.right[i]));
            if let Ok(found) = Lu::new(&system).and_then(|lu| lu.solve(&right)) {
                if feasible(&program, &found.x[..n]) {
                    best = best.min(value(&found.x[..n]));
                }
            }
        }
        match quadratic_program(&g, &c, &program) {
            Ok(found) => {
                assert!(
                    (found.value - best).abs() < 1e-12 * (1.0 + best.abs()),
                    "{case}: {found:?} {best}"
                );
                assert!((value(&found.x) - found.value).abs() < 1e-12 * (1.0 + best.abs()));
                assert!(
                    found.violation < 1e-11 && found.stationarity < 1e-9,
                    "{found:?}"
                );
                for (i, &m) in found.multipliers.iter().enumerate() {
                    let slack = dot(program.rows.row(i), &found.x) - program.right[i];
                    assert!(i < program.equalities || m >= 0.0, "{case}: {found:?}");
                    assert!(
                        (m * slack).abs() < 1e-11 * (1.0 + m.abs()),
                        "{case}: {found:?}"
                    );
                }
                solved += 1;
            }
            Err(NumericError::Infeasible { constraint }) => {
                assert!(best.is_infinite(), "{case}: {best}, against {constraint}");
                empty += 1;
            }
            Err(other) => panic!("{case}: {other}"),
        }
    }
    assert!(solved > 1500 && empty > 300, "{solved} {empty}");
}

#[test]
fn a_linear_program_is_the_best_of_its_corners() {
    let mut rng = Lcg(0x0136_0002);
    let (mut solved, mut empty, mut endless) = (0, 0, 0);
    for case in 0..3000 {
        let n = 1 + case % 3;
        let mut program = constraints(&mut rng, n);
        // Half the time in a box, so that there is a minimum.
        if rng.whole(0, 1) == 1.0 {
            let old = program.clone();
            let count = old.right.len();
            program.rows = Matrix::from_fn(count + 2 * n, n, |i, j| match i.checked_sub(count) {
                None => old.rows[(i, j)],
                Some(k) if k / 2 == j => [1.0, -1.0][k % 2],
                _ => 0.0,
            });
            program.right.extend(std::iter::repeat_n(-5.0, 2 * n));
        }
        let c: Vec<f64> = (0..n).map(|_| rng.whole(-3, 3)).collect();
        let mut best = f64::INFINITY;
        for set in active_sets(&program).iter().filter(|s| s.len() == n) {
            let system = Matrix::from_fn(n, n, |i, j| program.rows[(set[i], j)]);
            let right: Vec<f64> = set.iter().map(|&i| program.right[i]).collect();
            if let Ok(corner) = Lu::new(&system).and_then(|lu| lu.solve(&right)) {
                if feasible(&program, &corner.x) {
                    best = best.min(dot(&c, &corner.x));
                }
            }
        }
        match linear_program(&c, &program) {
            Ok(found) => {
                // The multipliers show the minimum by themselves, corners or not.
                assert!(
                    found.violation < 1e-10 && found.stationarity < 1e-10,
                    "{case}: {found:?}"
                );
                let dual = dot(&found.multipliers, &program.right);
                assert!(
                    (dual - found.value).abs() < 1e-9,
                    "{case}: {found:?} {dual}"
                );
                for (i, &m) in found.multipliers.iter().enumerate() {
                    assert!(i < program.equalities || m >= 0.0);
                }
                if best.is_finite() {
                    assert!(
                        (found.value - best).abs() < 1e-9,
                        "{case}: {found:?} {best}"
                    );
                }
                solved += 1;
            }
            Err(NumericError::Infeasible { .. }) => {
                assert!(best.is_infinite(), "{case}: {best}");
                // Neither has the nearest point to the origin.
                let nearest = quadratic_program(&Matrix::identity(n), &vec![0.0; n], &program);
                assert!(
                    matches!(nearest, Err(NumericError::Infeasible { .. })),
                    "{case}"
                );
                empty += 1;
            }
            Err(NumericError::Unbounded) => {
                // It falls below any floor: with one there is a minimum, on the floor.
                let count = program.right.len();
                let floor = LinearConstraints {
                    rows: Matrix::from_fn(count + 1, n, |i, j| {
                        if i < count {
                            program.rows[(i, j)]
                        } else {
                            c[j]
                        }
                    }),
                    right: [&program.right[..], &[-1000.0]].concat(),
                    equalities: program.equalities,
                };
                let found = linear_program(&c, &floor).unwrap();
                assert!((found.value + 1000.0).abs() < 1e-7, "{case}: {found:?}");
                endless += 1;
            }
            Err(other) => panic!("{case}: {other}"),
        }
    }
    assert!(
        solved > 1000 && empty > 300 && endless > 200,
        "{solved} {empty} {endless}"
    );
}

#[test]
fn the_free_minimum_and_the_refusals() {
    let g = Matrix::from_rows(&[&[2.0, 0.0], &[0.0, 4.0]]).unwrap();
    let found = quadratic_program(&g, &[-2.0, 4.0], &LinearConstraints::none(2)).unwrap();
    assert!((found.x[0] - 1.0).abs() < 1e-15 && (found.x[1] + 1.0).abs() < 1e-15);
    assert!((found.value + 3.0).abs() < 1e-15 && found.iterations == 0);
    let flat = Matrix::from_rows(&[&[1.0, 1.0], &[1.0, 1.0]]).unwrap();
    assert!(matches!(
        quadratic_program(&flat, &[0.0, 0.0], &LinearConstraints::none(2)),
        Err(NumericError::NotPositiveDefinite { .. } | NumericError::Singular { .. })
    ));
    assert_eq!(
        linear_program(&[1.0], &LinearConstraints::none(1)),
        Err(NumericError::Unbounded)
    );
    let short = LinearConstraints {
        rows: Matrix::zeros(1, 2),
        right: vec![],
        equalities: 0,
    };
    assert!(matches!(
        linear_program(&[1.0, 1.0], &short),
        Err(NumericError::DimensionMismatch { .. })
    ));
    let many = LinearConstraints {
        equalities: 1,
        ..LinearConstraints::none(2)
    };
    assert!(matches!(
        quadratic_program(&g, &[0.0, 0.0], &many),
        Err(NumericError::InvalidArgument { .. })
    ));
}
