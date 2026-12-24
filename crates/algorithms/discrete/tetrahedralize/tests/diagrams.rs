//! Diagrams and alpha shapes against their definitions.

use std::collections::HashMap;

use axiolid_core::{Aabb, Point2, Point3, Vec3};
use axiolid_tetrahedralize::{
    alpha_shape3, AlphaShape3Error, Delaunay3, Delaunay3Error, PowerCell, PowerDiagram2,
    PowerDiagram3, Regular3Error,
};

struct Lcg(u64);

impl Lcg {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 40) as f64 / 16_777_216.0
    }

    /// In a box of side ten, on whole numbers if `whole`.
    fn point(&mut self, whole: bool) -> Point3 {
        let mut one = || {
            let x = 10.0 * self.unit();
            if whole {
                (x / 2.0).floor() * 2.0
            } else {
                x
            }
        };
        Point3::new(one(), one(), one())
    }
}

fn face_area(cell: &PowerCell, ring: &[usize]) -> f64 {
    let at = |k: usize| cell.points()[ring[k]];
    let sum = (1..ring.len() - 1).map(|k| (at(k) - at(0)).cross(at(k + 1) - at(0)));
    sum.sum::<Vec3>().length() / 2.0
}

#[test]
fn cells_in_space_fill_the_box_and_hold_what_is_nearest() {
    let mut rng = Lcg(128);
    let within = Aabb {
        min: Point3::new(-1.0, 0.0, 1.0),
        max: Point3::new(10.0, 11.0, 9.0),
    };
    let mut without = 0;
    for case in 0..24 {
        let (whole, weighted) = (case % 2 == 0, case % 4 > 1);
        let sites: Vec<Point3> = (0..60).map(|_| rng.point(whole)).collect();
        let weights: Vec<f64> = (0..60)
            .map(|_| {
                if weighted {
                    20.0 * rng.unit() - 5.0
                } else {
                    0.0
                }
            })
            .collect();
        let all = if weighted {
            PowerDiagram3::new(&sites, &weights).unwrap()
        } else {
            PowerDiagram3::voronoi(&sites).unwrap()
        };
        let cells: Vec<Option<PowerCell>> = (0..60).map(|k| all.cell(k, &within)).collect();
        without += cells.iter().filter(|c| c.is_none()).count();
        let volume: f64 = cells.iter().flatten().map(PowerCell::volume).sum();
        assert!(
            (volume - 11.0 * 11.0 * 8.0).abs() < 1e-9,
            "{case}: {volume}"
        );
        let power = |k: usize, x: Point3| x.distance_squared(sites[k]) - weights[k];
        let mut shared: HashMap<[usize; 2], f64> = HashMap::new();
        for (site, cell) in cells.iter().enumerate() {
            let Some(cell) = cell else { continue };
            let mut sides: HashMap<[usize; 2], i32> = HashMap::new();
            for &p in cell.points() {
                let least = (0..60).map(|k| power(k, p)).fold(f64::INFINITY, f64::min);
                assert!(power(site, p) - least < 1e-9, "{case}");
            }
            for face in cell.faces() {
                for (i, &a) in face.ring.iter().enumerate() {
                    let b = face.ring[(i + 1) % face.ring.len()];
                    *sides.entry([a.min(b), a.max(b)]).or_default() += if a < b { 1 } else { -1 };
                }
                if let Some(other) = face.neighbour {
                    assert!(all.neighbours(site).contains(&other));
                    let by = if site < other { 1.0 } else { -1.0 };
                    *shared
                        .entry([site.min(other), site.max(other)])
                        .or_default() += by * face_area(cell, &face.ring);
                }
            }
            assert!(sides.values().all(|&n| n == 0), "{case}: a cell is closed");
        }
        // What one cell has of a face, the other has.
        assert!(shared.values().all(|area| area.abs() < 1e-7), "{case}");
    }
    assert!(without > 50, "{without}");
}

#[test]
fn cells_in_the_plane_fill_the_box_and_hold_what_is_nearest() {
    let mut rng = Lcg(2);
    let within = [Point2::new(-3.0, 1.0), Point2::new(12.0, 8.0)];
    let mut without = 0;
    for case in 0..60 {
        let count = [1, 2, 5, 80][case % 4];
        let in_line = case % 5 == 0;
        let sites: Vec<Point2> = (0..count)
            .map(|_| {
                let p = rng.point(case % 3 == 0);
                Point2::new(p.x, if in_line { 2.0 * p.x + 1.0 } else { p.y })
            })
            .collect();
        let weights: Vec<f64> = (0..count)
            .map(|_| if case % 2 == 0 { 0.0 } else { 9.0 * rng.unit() })
            .collect();
        let all = PowerDiagram2::new(&sites, &weights, within).unwrap();
        let cells: Vec<_> = (0..count).map(|k| all.cell(k)).collect();
        without += cells.iter().filter(|c| c.is_none()).count();
        let area: f64 = cells.iter().flatten().map(|c| c.area()).sum();
        assert!((area - 15.0 * 7.0).abs() < 1e-9, "{case}: {area}");
        let power = |k: usize, x: Point2| x.distance_squared(sites[k]) - weights[k];
        for (site, cell) in cells.iter().enumerate() {
            let Some(cell) = cell else { continue };
            for (i, (&p, side)) in cell.points.iter().zip(&cell.neighbours).enumerate() {
                let least = (0..count)
                    .map(|k| power(k, p))
                    .fold(f64::INFINITY, f64::min);
                assert!(power(site, p) - least < 1e-9, "{case}");
                // The site named is as near as this one along the side.
                let next = cell.points[(i + 1) % cell.points.len()];
                if let Some(other) = side {
                    for x in [p, next] {
                        assert!((power(*other, x) - power(site, x)).abs() < 1e-8, "{case}");
                    }
                }
            }
        }
    }
    assert!(without > 20, "{without}");
}

/// Points on a hollow ball and in a bar: a radius that bridges their spacing and not the hole.
#[test]
fn an_alpha_shape_keeps_holes_and_gaps_wider_than_its_ball() {
    let mut points = Vec::new();
    let at = |k: i32| f64::from(k) * 0.5;
    for x in -6..=6 {
        for y in -6..=6 {
            for z in -6..=6 {
                let p = Point3::new(at(x), at(y), at(z));
                if (1.9..=3.0).contains(&p.length()) {
                    points.push(p);
                }
            }
        }
    }
    let ball = points.len();
    for k in 0..40 {
        points.push(Point3::new(8.0 + at(k / 4), at(k % 2), at(k / 2 % 2)));
    }
    points.push(Point3::new(30.0, 0.0, 0.0));
    let shape = alpha_shape3(&points, 0.6).unwrap();
    assert_eq!(shape.isolated, [ball + 40]);
    // Closed, and its volume that of its tetrahedra.
    let mut sides: HashMap<[usize; 2], i32> = HashMap::new();
    let mut enclosed = 0.0;
    for t in &shape.triangles {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *sides.entry([a.min(b), a.max(b)]).or_default() += if a < b { 1 } else { -1 };
        }
        let [a, b, c] = t.map(|k| points[k]);
        enclosed += a.dot(b.cross(c)) / 6.0;
    }
    assert!(sides.values().all(|&n| n == 0));
    let volume = |t: &[usize; 4]| {
        let [a, b, c, d] = t.map(|k| points[k]);
        (b - a).cross(c - a).dot(d - a) / 6.0
    };
    let filled: f64 = shape.tetrahedra.iter().map(volume).sum();
    assert!((filled - enclosed).abs() < 1e-10);
    // The bar is whole: 9 cells along of a quarter square.
    let bar = shape
        .tetrahedra
        .iter()
        .filter(|t| t[0] >= ball)
        .map(volume)
        .sum::<f64>();
    assert!((bar - 9.0 * 0.125).abs() < 1e-12, "{bar}");
    // The hole in the ball stays, and goes when the ball that carves cannot get in.
    let inside = |shape: &[[usize; 4]]| {
        shape.iter().any(|t| {
            let p = t.map(|k| points[k]);
            let v = |q: [Point3; 4]| (q[1] - q[0]).cross(q[2] - q[0]).dot(q[3] - q[0]);
            let o = Point3::new(0.1, 0.05, 0.02);
            v([o, p[1], p[2], p[3]]) >= 0.0
                && v([p[0], o, p[2], p[3]]) >= 0.0
                && v([p[0], p[1], o, p[3]]) >= 0.0
                && v([p[0], p[1], p[2], o]) >= 0.0
        })
    };
    assert!(!inside(&shape.tetrahedra));
    let whole = alpha_shape3(&points, 1e9).unwrap();
    assert!(inside(&whole.tetrahedra));
    let hull = Delaunay3::from_points(&points)
        .unwrap()
        .tetrahedra()
        .tetrahedra
        .len();
    assert_eq!(whole.tetrahedra.len(), hull);
}

/// The sphere about the corners of a box has half its diagonal for its radius: a tie, and the numbers
/// either side of it.
#[test]
fn a_sphere_as_large_as_the_radius_is_kept() {
    // 2, 3 and 6 across: 7 from corner to corner.
    let at = |k: usize| {
        Point3::new(
            (2 * (k & 1)) as f64,
            (3 * (k >> 1 & 1)) as f64,
            (6 * (k >> 2)) as f64,
        )
    };
    let points: Vec<Point3> = (0..8).map(at).collect();
    assert_eq!(alpha_shape3(&points, 3.5).unwrap().triangles.len(), 12);
    assert_eq!(
        alpha_shape3(&points, 3.5_f64.next_down())
            .unwrap()
            .triangles
            .len(),
        0
    );
}

#[test]
fn what_has_no_diagram_or_shape_is_refused() {
    let points = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]].map(Point3::from);
    let flat = Delaunay3Error::NotFullDimensional { dimension: Some(2) };
    assert_eq!(
        PowerDiagram3::voronoi(&points).unwrap_err(),
        Regular3Error::Points(flat)
    );
    assert_eq!(
        alpha_shape3(&points, 1.0),
        Err(AlphaShape3Error::Points(flat))
    );
    for radius in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            alpha_shape3(&points, radius),
            Err(AlphaShape3Error::InvalidRadius)
        );
    }
    let within = [Point2::ZERO, Point2::ONE];
    assert!(PowerDiagram2::voronoi(&[], within).is_err());
    let refused = PowerDiagram2::new(&[Point2::ONE], &[1.0, 2.0], within).unwrap_err();
    assert_eq!(refused, Regular3Error::WeightCount { weights: 2 });
}
