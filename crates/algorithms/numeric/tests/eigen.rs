//! Eigenvalues and singular values: closed forms, the definitions held on random matrices, and
//! values a method that squares the matrix would lose.

use axiolid_numeric::{least_squares, Matrix, NumericError, Svd, SymmetricEigen};

struct Lcg(u64);

impl Lcg {
    /// In `-1..1`.
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }

    fn matrix(&mut self, rows: usize, cols: usize) -> Matrix {
        Matrix::from_fn(rows, cols, |_, _| self.unit())
    }
}

/// The largest entry of `Q^T Q - 1`.
fn off_orthonormal(q: &Matrix) -> f64 {
    let mut worst = 0.0_f64;
    for i in 0..q.cols() {
        for j in 0..q.cols() {
            let dot: f64 = (0..q.rows()).map(|k| q[(k, i)] * q[(k, j)]).sum();
            worst = worst.max((dot - f64::from(u8::from(i == j))).abs());
        }
    }
    worst
}

#[test]
fn the_eigenvalues_of_a_vibrating_string_are_the_closed_form() {
    // 2 on the diagonal, -1 beside it: 2 - 2 cos(k pi / (n + 1)).
    let n = 40;
    let a = Matrix::from_fn(n, n, |i, j| match i.abs_diff(j) {
        0 => 2.0,
        1 => -1.0,
        _ => 0.0,
    });
    let eigen = SymmetricEigen::new(&a).unwrap();
    for (k, value) in eigen.values().iter().rev().enumerate() {
        let angle = (k + 1) as f64 * std::f64::consts::PI / (n + 1) as f64;
        let want = 4.0 * (0.5 * angle).sin().powi(2);
        assert!((value - want).abs() <= 4e-15, "{k}: {value} {want}");
    }
    assert!(off_orthonormal(eigen.vectors()) < 1e-14);
    assert!(eigen.residual() < 1e-14);
}

#[test]
fn random_symmetric_matrices_are_what_their_parts_make() {
    let mut rng = Lcg(0x136);
    for n in 1..24 {
        let b = rng.matrix(n, n);
        let a = Matrix::from_fn(n, n, |i, j| b[(i, j)] + b[(j, i)]);
        let eigen = SymmetricEigen::new(&a).unwrap();
        assert!(eigen.values().windows(2).all(|w| w[0] >= w[1]));
        assert!(off_orthonormal(eigen.vectors()) < 1e-14 * n as f64);
        assert!(eigen.residual() < 1e-14 * n as f64);
        let v = eigen.vectors();
        for i in 0..n {
            for j in 0..n {
                let back: f64 = (0..n)
                    .map(|k| v[(i, k)] * eigen.values()[k] * v[(j, k)])
                    .sum();
                assert!((back - a[(i, j)]).abs() < 1e-14 * n as f64);
            }
        }
        let trace: f64 = (0..n).map(|i| a[(i, i)]).sum();
        assert!((eigen.values().iter().sum::<f64>() - trace).abs() < 1e-13);
    }
    // One of rank one, all of whose other values are zero.
    let ones = Matrix::from_fn(6, 6, |_, _| 1.0);
    let eigen = SymmetricEigen::new(&ones).unwrap();
    assert!((eigen.values()[0] - 6.0).abs() < 1e-14);
    assert!(eigen.values()[1..].iter().all(|v| v.abs() < 1e-14));
}

#[test]
fn the_smallest_singular_value_of_a_hilbert_matrix_keeps_its_digits() {
    // For n = 6: condition 1.495105864e7 (Todd 1954), whose square is past what f64 holds in the
    // eigenvalues of A^T A to three digits.
    let hilbert = Matrix::from_fn(6, 6, |i, j| 1.0 / (i + j + 1) as f64);
    let svd = Svd::new(&hilbert).unwrap();
    assert!(
        (svd.condition() / 1.495_105_864_013e7 - 1.0).abs() < 1e-8,
        "{}",
        svd.condition()
    );
    assert!((svd.singular()[0] - 1.618_899_858_924_34).abs() < 1e-13);
}

#[test]
fn random_matrices_of_every_shape_are_what_their_parts_make() {
    let mut rng = Lcg(0x5BD);
    for (rows, cols) in [(1, 1), (1, 5), (5, 1), (4, 9), (9, 4), (12, 12), (30, 7)] {
        for scale in [1.0, 1e-160, 1e160] {
            let b = rng.matrix(rows, cols);
            let a = Matrix::from_fn(rows, cols, |i, j| b[(i, j)] * scale);
            let svd = Svd::new(&a).unwrap();
            let k = rows.min(cols);
            assert_eq!(svd.singular().len(), k);
            assert_eq!((svd.u().rows(), svd.u().cols()), (rows, k));
            assert_eq!((svd.v().rows(), svd.v().cols()), (cols, k));
            assert!(svd
                .singular()
                .windows(2)
                .all(|w| w[0] >= w[1] && w[1] >= 0.0));
            assert!(off_orthonormal(svd.u()) < 1e-13 && off_orthonormal(svd.v()) < 1e-13);
            assert!(svd.residual() < 1e-14 * scale * (rows + cols) as f64);
        }
    }
}

#[test]
fn a_matrix_of_lower_rank_is_solved_by_its_shortest_solution() {
    // The third column is the sum of the others.
    let mut rng = Lcg(0xDEF);
    for _ in 0..20 {
        let b = rng.matrix(8, 2);
        let a = Matrix::from_fn(8, 3, |i, j| {
            if j < 2 {
                b[(i, j)]
            } else {
                b[(i, 0)] + b[(i, 1)]
            }
        });
        let svd = Svd::new(&a).unwrap();
        assert_eq!(svd.rank(1e-12), 2);
        assert!(off_orthonormal(svd.u()) < 1e-13, "with its missing vector");
        let rhs: Vec<f64> = (0..8).map(|_| rng.unit()).collect();
        let x = svd.solve_least_squares(&rhs, 1e-12).unwrap();
        // Shortest: across the direction (1, 1, -1) that changes nothing.
        assert!((x.x[0] + x.x[1] - x.x[2]).abs() < 1e-13);
        // Least: as good as the full-rank fit on two columns.
        let two = least_squares(&b, &rhs).unwrap();
        assert!((x.residual_norm - two.residual_norm).abs() < 1e-13);
        assert!(matches!(
            least_squares(&a, &rhs),
            Err(NumericError::RankDeficient { .. })
        ));
    }
    let zero = Svd::new(&Matrix::zeros(3, 2)).unwrap();
    assert_eq!((zero.rank(1e-12), zero.singular()), (0, &[0.0, 0.0][..]));
    assert!(off_orthonormal(zero.u()) < 1e-15);
    assert_eq!(
        zero.solve_least_squares(&[1.0, 2.0, 2.0], 0.0).unwrap().x,
        [0.0, 0.0]
    );
}

#[test]
fn what_has_no_decomposition_is_refused() {
    let skew = Matrix::from_rows(&[&[1.0, 2.0], &[2.5, 1.0]]).unwrap();
    assert_eq!(
        SymmetricEigen::new(&skew).unwrap_err(),
        NumericError::NotSymmetric { row: 1, column: 0 }
    );
    let nan = Matrix::from_rows(&[&[f64::NAN]]).unwrap();
    assert!(matches!(
        SymmetricEigen::new(&nan),
        Err(NumericError::NonFiniteInput { .. })
    ));
    assert!(matches!(
        Svd::new(&nan),
        Err(NumericError::NonFiniteInput { .. })
    ));
    assert!(SymmetricEigen::new(&Matrix::zeros(2, 3)).is_err());
    assert!(Svd::new(&Matrix::zeros(0, 3)).is_err());
    let svd = Svd::new(&skew).unwrap();
    assert!(svd.solve_least_squares(&[1.0], 0.0).is_err());
}
