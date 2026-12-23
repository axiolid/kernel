//! Principal axes, and what is read off scanned points: closed forms, the definitions held against
//! other candidates, and surfaces whose normals are known.

use axiolid_core::{Point3, Vec3};
use axiolid_spatial::{
    estimate_normals, fit_line, fit_plane, orient_normals, outliers, principal_axes, smooth_points,
    PrincipalError, ScanError, ScanNormal,
};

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

    fn within(&mut self, size: Vec3) -> Vec3 {
        Vec3::new(self.unit(), self.unit(), self.unit()) * size
    }
}

/// Points on a sphere of radius `r`, evenly spread along a spiral.
fn sphere(count: usize, r: f64) -> Vec<Point3> {
    let turn = std::f64::consts::PI * (3.0 - 5f64.sqrt());
    (0..count)
        .map(|k| {
            let z = 1.0 - (2 * k + 1) as f64 / count as f64;
            let (s, c) = (k as f64 * turn).sin_cos();
            Point3::new(c, s, 0.0) * (r * (1.0 - z * z).sqrt()) + Point3::Z * (r * z)
        })
        .collect()
}

#[test]
fn the_axes_diagonalise_the_moments_wherever_the_set_is() {
    let mut rng = Lcg(0x133);
    for (centre, size) in [
        (Point3::ZERO, 1.0),
        (Point3::new(5e6, -4e6, 120.0), 1.0),
        (Point3::ZERO, 1e-150),
        (Point3::ZERO, 1e150),
    ] {
        for _ in 0..50 {
            let box_ = Vec3::new(3.0, 1.0, 0.2) * size;
            let (a, b) = (rng.within(Vec3::ONE).normalize(), rng.within(Vec3::ONE));
            let b = (b - a * a.dot(b)).normalize();
            let c = a.cross(b);
            let points: Vec<Point3> = (0..40)
                .map(|_| {
                    let p = rng.within(box_);
                    centre + a * p.x + b * p.y + c * p.z
                })
                .collect();
            let found = principal_axes(&points).unwrap();
            let slack = (centre.abs().max_element() * f64::EPSILON).max(1e-14 * size) * 8.0;
            let moment = |u: Vec3, v: Vec3| -> f64 {
                let d = |p: &Point3| (*p - found.centre) / size;
                points
                    .iter()
                    .map(|p| d(p).dot(u) * d(p).dot(v))
                    .sum::<f64>()
                    / 40.0
            };
            for i in 0..3 {
                for j in 0..3 {
                    let want = if i == j {
                        found.variances[i] / size / size
                    } else {
                        0.0
                    };
                    let got = moment(found.axes[i], found.axes[j]);
                    assert!(
                        (got - want).abs() < 20.0 * slack / size,
                        "{i} {j}: {got} {want}"
                    );
                    let unit = f64::from(u8::from(i == j));
                    assert!((found.axes[i].dot(found.axes[j]) - unit).abs() < 1e-14);
                }
            }
            let [x, y, z] = found.axes;
            assert!(x.cross(y).dot(z) > 0.0);
            assert!(found.variances[0] >= found.variances[1]);
            assert!(found.variances[1] >= found.variances[2]);
        }
    }
}

#[test]
fn no_other_plane_or_line_is_nearer() {
    let mut rng = Lcg(0xF17);
    for _ in 0..40 {
        let points: Vec<Point3> = (0..25)
            .map(|_| Point3::new(7.0, 1.0, -3.0) + rng.within(Vec3::new(2.0, 1.0, 0.4)))
            .collect();
        let rms = |off: &dyn Fn(Point3) -> f64| -> f64 {
            (points.iter().map(|&p| off(p).powi(2)).sum::<f64>() / 25.0).sqrt()
        };
        let plane = fit_plane(&points).unwrap();
        let line = fit_line(&points).unwrap();
        for _ in 0..60 {
            let nudge = rng.within(Vec3::splat(0.05));
            let shift = rng.within(Vec3::splat(0.05));
            let normal = (plane.nearest.normal + nudge).normalize();
            let origin = plane.nearest.origin + shift;
            assert!(rms(&|p| (p - origin).dot(normal)) >= plane.rms - 1e-12);
            let along = (line.nearest.direction + nudge).normalize();
            let origin = line.nearest.origin + shift;
            assert!(rms(&|p| (p - origin).cross(along).length()) >= line.rms - 1e-12);
        }
        let (n, o) = (plane.nearest.normal, plane.nearest.origin);
        assert!((rms(&|p| (p - o).dot(n)) - plane.rms).abs() < 1e-14);
        let most = points
            .iter()
            .map(|&p| (p - o).dot(n).abs())
            .fold(0.0, f64::max);
        assert_eq!(plane.farthest, most);
        assert!(
            n.abs().max_element() == n.max_element(),
            "its largest part is positive: {n}"
        );
    }
}

#[test]
fn sets_that_single_out_nothing_are_refused() {
    let line: Vec<Point3> = (0..5)
        .map(|k| Point3::new(1.0, 2.0, 0.5) * f64::from(k))
        .collect();
    assert_eq!(fit_plane(&line), Err(PrincipalError::Ambiguous));
    assert!(fit_line(&line).unwrap().farthest < 1e-15);
    let cube: Vec<Point3> = (0..8)
        .map(|k| Point3::new(f64::from(k & 1), f64::from(k >> 1 & 1), f64::from(k >> 2)))
        .collect();
    assert_eq!(fit_plane(&cube), Err(PrincipalError::Ambiguous));
    assert_eq!(fit_line(&cube), Err(PrincipalError::Ambiguous));
    assert_eq!(fit_line(&[Point3::ONE; 4]), Err(PrincipalError::Ambiguous));
    assert_eq!(
        fit_plane(&line[..2]),
        Err(PrincipalError::TooFewPoints { needed: 3 })
    );
    assert_eq!(
        principal_axes(&[]),
        Err(PrincipalError::TooFewPoints { needed: 1 })
    );
    let one = principal_axes(&[Point3::ONE]).unwrap();
    assert_eq!((one.centre, one.variances), (Point3::ONE, [0.0; 3]));
    let bad = [Point3::ZERO, Point3::new(0.0, f64::NAN, 0.0)];
    assert_eq!(
        principal_axes(&bad),
        Err(PrincipalError::NonFinitePoint { index: 1 })
    );
}

#[test]
fn the_normals_of_two_spheres_are_found_and_turned_out() {
    let mut points = sphere(2000, 1.0);
    points.extend(
        sphere(1500, 0.8)
            .iter()
            .map(|&p| p + Vec3::new(9.0, 0.0, -4.0)),
    );
    let mut normals = estimate_normals(&points, 12).unwrap();
    // Which way each lies is arbitrary: make sure of it.
    for (k, normal) in normals.iter_mut().enumerate() {
        let normal = normal.as_mut().expect("a sphere is no line");
        assert!(normal.variation < 0.01);
        if k % 3 == 0 {
            normal.direction = -normal.direction;
        }
    }
    let before = normals.clone();
    assert_eq!(orient_normals(&points, &mut normals, 12), Ok(2));
    for (k, normal) in normals.iter().enumerate() {
        let centre = if k < 2000 {
            Point3::ZERO
        } else {
            Point3::new(9.0, 0.0, -4.0)
        };
        let out = (points[k] - centre).normalize();
        let found = normal.unwrap().direction;
        assert!(out.dot(found) > 0.998, "{k}: {out} {found}");
        let was = before[k].unwrap().direction;
        assert!(found == was || found == -was);
    }
}

/// Over the edge of a box the pairs that differ least go first, so that both sides of a thin plate
/// face away from each other.
/// Round a bend, a point and the next but one face more than a right angle apart, and only the way
/// over the point between them, which is more alike to both, turns them right.
#[test]
fn the_likest_neighbours_are_joined_first() {
    let out = [0.0, 50.0, 100.0, 150.0_f64].map(|angle| {
        let (z, x) = angle.to_radians().sin_cos();
        Vec3::new(x, 0.0, z)
    });
    let points = out.map(Point3::from);
    let mut normals = [1.0, -1.0, -1.0, 1.0]
        .into_iter()
        .zip(out)
        .map(|(sign, out)| ScanNormal {
            direction: out * sign,
            variation: 0.0,
        })
        .map(Some)
        .collect::<Vec<_>>();
    assert_eq!(orient_normals(&points, &mut normals, 3), Ok(1));
    for (normal, out) in normals.iter().zip(out) {
        assert!(normal.expect("kept").direction.dot(out) > 0.99);
    }
}

#[test]
fn a_thin_box_is_turned_out_on_all_sides() {
    let size = Vec3::new(2.0, 1.5, 0.3);
    let step = 0.05;
    let mut points = Vec::new();
    let mut outward = Vec::new();
    let count = |x: f64| (x / step).round() as i32;
    for axis in 0..3 {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        for i in 0..count(size[u]) {
            for j in 0..count(size[v]) {
                for side in [0.0, 1.0] {
                    let mut p = Point3::ZERO;
                    p[axis] = side * size[axis];
                    p[u] = (f64::from(i) + 0.5) * step;
                    p[v] = (f64::from(j) + 0.5) * step;
                    points.push(p);
                    let mut n = Vec3::ZERO;
                    n[axis] = 2.0 * side - 1.0;
                    outward.push(n);
                }
            }
        }
    }
    let mut normals = estimate_normals(&points, 9).unwrap();
    assert_eq!(orient_normals(&points, &mut normals, 9), Ok(1));
    for (normal, out) in normals.iter().zip(&outward) {
        assert!(normal.unwrap().direction.dot(*out) > 0.0);
    }
}

#[test]
fn points_apart_from_the_rest_are_outliers() {
    let mut points: Vec<Point3> = (0..900)
        .map(|k| Point3::new(f64::from(k % 30), f64::from(k / 30), 0.0) * 0.1)
        .collect();
    let strays = [(100, 0.7), (450, -1.0), (899, 2.0)];
    for (k, up) in strays {
        points[k].z += up;
    }
    assert_eq!(outliers(&points, 8, 4.0), Ok(vec![100, 450, 899]));
    // None on an even set, its rim among it, however few deviations are allowed for.
    let even: Vec<Point3> = sphere(500, 1.0);
    assert_eq!(outliers(&even, 8, 6.0), Ok(vec![]));
}

#[test]
fn smoothing_takes_noise_and_says_how_far_it_went() {
    let mut rng = Lcg(0x5300);
    let flat = |noise: f64, rng: &mut Lcg| -> Vec<Point3> {
        (0..2500)
            .map(|k| Point3::new(f64::from(k % 50), f64::from(k / 50), noise * rng.unit()))
            .collect()
    };
    let rough = |p: &[Point3]| (p.iter().map(|p| p.z * p.z).sum::<f64>() / p.len() as f64).sqrt();
    let points = flat(0.1, &mut rng);
    let (smooth, farthest) = smooth_points(&points, 25).unwrap();
    assert!(rough(&smooth) < 0.35 * rough(&points), "{}", rough(&smooth));
    let most = points
        .iter()
        .zip(&smooth)
        .map(|(a, b)| a.distance(*b))
        .fold(0.0, f64::max);
    assert!((most - farthest).abs() < 1e-15 && farthest <= 0.2);
    // Flat already: nothing moves by more than rounding.
    let (_, farthest) = smooth_points(&flat(0.0, &mut rng), 9).unwrap();
    assert_eq!(farthest, 0.0);
    // Points on a line have no plane, and stay.
    let line: Vec<Point3> = (0..20).map(|k| Point3::X * f64::from(k)).collect();
    assert_eq!(smooth_points(&line, 5).unwrap(), (line.clone(), 0.0));
    assert!(estimate_normals(&line, 5)
        .unwrap()
        .iter()
        .all(Option::is_none));
    assert_eq!(orient_normals(&line, &mut vec![None; 20], 5), Ok(0));
}

#[test]
fn a_scan_that_cannot_be_read_is_refused_by_name() {
    let points = sphere(10, 1.0);
    assert_eq!(
        estimate_normals(&points, 2),
        Err(ScanError::TooFewNeighbours { needed: 3 })
    );
    assert_eq!(
        estimate_normals(&points, 11),
        Err(ScanError::TooFewPoints { points: 10 })
    );
    assert_eq!(
        outliers(&points, 1, 1.0),
        Err(ScanError::TooFewNeighbours { needed: 2 })
    );
    assert_eq!(
        outliers(&points, 3, f64::NAN),
        Err(ScanError::InvalidDeviations)
    );
    assert_eq!(
        outliers(&points, 3, -1.0),
        Err(ScanError::InvalidDeviations)
    );
    let mut bad = points.clone();
    bad[4].y = f64::INFINITY;
    assert_eq!(
        smooth_points(&bad, 5),
        Err(ScanError::NonFinitePoint { index: 4 })
    );
    let mut few: Vec<Option<ScanNormal>> = vec![None; 9];
    let refused = orient_normals(&points, &mut few, 5);
    assert_eq!(refused, Err(ScanError::NormalCount { normals: 9 }));
}
