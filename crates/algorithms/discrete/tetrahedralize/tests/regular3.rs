//! `Regular3` against the definition, in whole numbers.

use std::collections::{BTreeSet, HashMap};

use axiolid_core::Point3;
use axiolid_tetrahedralize::{Delaunay3, Delaunay3Error, Regular3, Regular3Error};

struct Lcg(u64);

impl Lcg {
    fn below(&mut self, n: u64) -> i64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 33) % n) as i64
    }
}

type Row = [i128; 4];

fn determinant(m: &[Row]) -> i128 {
    let three = |r: [usize; 3], c: [usize; 3]| {
        let x = |i: usize, j: usize| m[r[i]][c[j]];
        x(0, 0) * (x(1, 1) * x(2, 2) - x(1, 2) * x(2, 1))
            - x(0, 1) * (x(1, 0) * x(2, 2) - x(1, 2) * x(2, 0))
            + x(0, 2) * (x(1, 0) * x(2, 1) - x(1, 1) * x(2, 0))
    };
    let r = [1, 2, 3];
    m[0][0] * three(r, [1, 2, 3]) - m[0][1] * three(r, [0, 2, 3]) + m[0][2] * three(r, [0, 1, 3])
        - m[0][3] * three(r, [0, 1, 2])
}

/// Every tetrahedron stands up, none is in conflict with any point, hidden ones too, and together
/// they fill the hull once.
fn check(points: &[Point3], weights: &[f64], all: &Regular3) {
    let tetrahedra = all.tetrahedra();
    let whole = |p: Point3| [p.x as i128, p.y as i128, p.z as i128];
    let row = |k: usize, e: usize| -> Row {
        let (p, q) = (whole(points[k]), whole(points[e]));
        let [x, y, z] = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
        [
            x,
            y,
            z,
            x * x + y * y + z * z - weights[k] as i128 + weights[e] as i128,
        ]
    };
    let mut sum = 0;
    for t in &tetrahedra.tetrahedra {
        let [a, b, c, d] = t.map(|k| row(k, t[0]));
        let _ = a;
        let volume = b[0] * (c[1] * d[2] - c[2] * d[1]) - b[1] * (c[0] * d[2] - c[2] * d[0])
            + b[2] * (c[0] * d[1] - c[1] * d[0]);
        assert!(volume > 0);
        sum += volume;
        for e in 0..points.len() {
            assert!(determinant(&t.map(|k| row(k, e))) >= 0, "{t:?} {e}");
        }
    }
    let mut hull = 0;
    for t in all.hull_triangles() {
        let [a, b, c] = t.map(|k| whole(points[k]));
        hull += a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]);
    }
    assert_eq!(sum, hull);
    let used: BTreeSet<usize> = tetrahedra.tetrahedra.iter().flatten().copied().collect();
    let shown: BTreeSet<usize> = (0..points.len())
        .filter(|k| !all.hidden().contains(k))
        .collect();
    assert_eq!(used, shown);
    // Neighbours share a face, both ways.
    for (k, beside) in tetrahedra.neighbors.iter().enumerate() {
        for next in beside.iter().flatten() {
            assert!(tetrahedra.neighbors[*next].contains(&Some(k)));
        }
    }
}

fn sets(all: &Regular3, name: impl Fn(usize) -> usize) -> BTreeSet<Vec<usize>> {
    let sorted = |t: &[usize; 4]| {
        let mut t = t.map(&name).to_vec();
        t.sort_unstable();
        t
    };
    all.tetrahedra().tetrahedra.iter().map(sorted).collect()
}

/// Points on small grids, so that ties, points in faces and points at one place are common.
#[test]
fn random_weights_give_the_regular_triangulation_whatever_the_order() {
    let mut rng = Lcg(126);
    let (mut hidden, mut on_hull) = (0, 0);
    for case in 0..160 {
        let (size, most) = ([3, 5, 12][case % 3], [1, 4, 30][case / 3 % 3]);
        let count = 12 + rng.below(40) as usize;
        let points: Vec<Point3> = (0..count)
            .map(|_| {
                Point3::new(
                    rng.below(size) as f64,
                    rng.below(size) as f64,
                    rng.below(size) as f64,
                )
            })
            .collect();
        let weights: Vec<f64> = (0..count)
            .map(|_| (rng.below(2 * most + 1) - most as i64) as f64)
            .collect();
        let all = Regular3::from_points(&points, &weights).expect("they span space");
        check(&points, &weights, &all);
        hidden += all.hidden().len();
        let lo = all
            .hidden()
            .iter()
            .filter(|&&k| points[k].min_element() == 0.0);
        on_hull += lo.count();
        // Backwards, and all weights raised alike.
        let turned: Vec<Point3> = points.iter().rev().copied().collect();
        let raised: Vec<f64> = weights.iter().rev().map(|w| w + 7.0).collect();
        let again = Regular3::from_points(&turned, &raised).expect("they span space");
        let place = |p: Point3| points.iter().position(|&q| q == p).unwrap();
        assert_eq!(
            sets(&all, |k| place(points[k])),
            sets(&again, |k| place(turned[k])),
            "{case}"
        );
    }
    assert!(hidden > 500 && on_hull > 100, "{hidden} {on_hull}");
}

#[test]
fn equal_weights_give_the_delaunay_triangulation() {
    let mut rng = Lcg(3);
    for weight in [0.0, -2.5, 1e6] {
        let points: Vec<Point3> = (0..120)
            .map(|_| {
                Point3::new(
                    rng.below(9) as f64,
                    rng.below(9) as f64,
                    rng.below(900) as f64 / 7.0,
                )
            })
            .collect();
        let regular = Regular3::from_points(&points, &[weight; 120]).unwrap();
        let delaunay = Delaunay3::from_points(&points).unwrap();
        let mut of: HashMap<Vec<usize>, i32> = HashMap::new();
        for (all, by) in [(regular.tetrahedra(), 1), (delaunay.tetrahedra(), -1)] {
            for t in all.tetrahedra {
                let mut t = t.map(|k| delaunay.vertex_of(k)).to_vec();
                t.sort_unstable();
                *of.entry(t).or_default() += by;
            }
        }
        assert!(of.values().all(|&n| n == 0));
    }
}

#[test]
fn weights_that_are_no_numbers_and_too_few_points_are_refused() {
    let points = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(Point3::from);
    let refused = |points: &[Point3], weights: &[f64]| {
        Regular3::from_points(points, weights).expect_err("refused")
    };
    assert_eq!(
        refused(&points, &[0.0; 3]),
        Regular3Error::WeightCount { weights: 3 }
    );
    let bad = [0.0, 0.0, f64::INFINITY, 0.0];
    assert_eq!(
        refused(&points, &bad),
        Regular3Error::NonFiniteWeight { index: 2 }
    );
    let flat = Delaunay3Error::NotFullDimensional { dimension: Some(2) };
    assert_eq!(
        refused(&points[..3], &[0.0; 3]),
        Regular3Error::Points(flat)
    );
    let all = Regular3::from_points(&points, &[1.0, 2.0, -3.0, 1e300]).unwrap();
    assert_eq!(
        (all.points().len(), all.weights()[3], all.hidden().len()),
        (4, 1e300, 0)
    );
}
