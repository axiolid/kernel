//! Smooth surfaces as triangles: every bound asked for is checked on every triangle, and the shape by
//! areas and volumes known.

use std::collections::HashMap;
use std::f64::consts::PI;

use axiolid_core::{Aabb, Point3, Vec3};
use axiolid_tetrahedralize::{
    surface_mesh, tetrahedral_mesh, SurfaceError, SurfaceMesh, SurfaceSize, TetrahedraSize,
};

const SIZE: SurfaceSize = SurfaceSize {
    radius: 0.25,
    deviation: 0.02,
    angle: 0.5,
    most: 60_000,
};

fn cube(half: f64) -> Aabb {
    Aabb {
        min: Point3::splat(-half),
        max: Point3::splat(half),
    }
}

/// Checks a mesh against its function, whose slope is near one at its surface, and gives its Euler
/// characteristic, area and volume.
fn check(value: impl Fn(Point3) -> f64, mesh: &SurfaceMesh, size: SurfaceSize) -> (i64, f64, f64) {
    let mut sides: HashMap<[usize; 2], [i32; 2]> = HashMap::new();
    let mut fans: HashMap<usize, HashMap<usize, usize>> = HashMap::new();
    let (mut area, mut volume) = (0.0, 0.0);
    for &[a, b, c] in &mesh.triangles {
        for [p, q, r] in [[a, b, c], [b, c, a], [c, a, b]] {
            sides.entry([p.min(q), p.max(q)]).or_default()[usize::from(p < q)] += 1;
            assert!(fans.entry(p).or_default().insert(q, r).is_none());
        }
        let [a, b, c] = [a, b, c].map(|k| mesh.points[k]);
        let normal = (b - a).cross(c - a);
        area += normal.length() / 2.0;
        volume += a.dot(b.cross(c)) / 6.0;
        for [p, q, r] in [[a, b, c], [b, c, a], [c, a, b]] {
            let angle = (q - p).angle_between(r - p);
            assert!(angle > size.angle - 1e-9, "{}", angle.to_degrees());
        }
        let sides = [(b - a).length(), (c - b).length(), (a - c).length()];
        let circle = sides[0] * sides[1] * sides[2] / (2.0 * normal.length());
        assert!(circle < size.radius * (1.0 + 1e-9));
        // The middle of the circle lies as near to the surface as asked.
        let (u, v) = (b - a, c - a);
        let to = (normal.cross(u) * v.length_squared() + v.cross(normal) * u.length_squared())
            / (2.0 * normal.length_squared());
        assert!(
            value(a + to).abs() < 1.2 * size.deviation,
            "{}",
            value(a + to)
        );
        // And it faces out.
        let middle = (a + b + c) / 3.0;
        let step = normal.normalize() * 1e-3;
        assert!(value(middle + step) > value(middle - step));
    }
    assert!(sides.values().all(|n| *n == [1, 1]));
    for fan in fans.values() {
        let start = *fan.keys().next().unwrap();
        let (mut at, mut steps) = (fan[&start], 1);
        while at != start {
            at = fan[&at];
            steps += 1;
        }
        assert_eq!(steps, fan.len());
    }
    assert!(mesh.points.iter().all(|&p| value(p).abs() < 1e-12));
    let euler = mesh.points.len() as i64 - sides.len() as i64 + mesh.triangles.len() as i64;
    (euler, area, volume)
}

#[test]
fn balls_come_nearer_to_the_ball_as_asked() {
    let middle = Vec3::new(0.3, -0.2, 0.1);
    let ball = |p: Point3| (p - middle).length() - 1.0;
    let mut before = f64::INFINITY;
    for (radius, deviation) in [(0.8, f64::INFINITY), (0.4, 0.05), (0.4, 0.01), (0.1, 0.01)] {
        let size = SurfaceSize {
            radius,
            deviation,
            ..SIZE
        };
        let mesh = surface_mesh(ball, cube(2.0), size).expect("a ball");
        let (euler, area, volume) = check(
            ball,
            &mesh,
            SurfaceSize {
                deviation: deviation.min(1.0),
                ..size
            },
        );
        assert_eq!(euler, 2);
        // Inside the ball it is cut from.
        let short = 4.0 * PI / 3.0 - volume;
        assert!(short > 0.0 && short < before, "{short}");
        assert!(area < 4.0 * PI);
        before = short;
    }
    assert!(before < 0.03, "{before}");
}

/// About the origin the first points lie as evenly as the grid they are found on, with corners on
/// circles and cells next to flat between them.
#[test]
fn evenly_spread_points_are_no_trouble() {
    let ball = |p: Point3| p.length() - 1.0;
    for half in [1.2, 1.5, 2.0] {
        for radius in [0.6, 0.3, 0.2, 0.125] {
            for deviation in [0.05, 0.02, 0.005] {
                let size = SurfaceSize {
                    radius,
                    deviation,
                    ..SIZE
                };
                let mesh = surface_mesh(ball, cube(half), size)
                    .unwrap_or_else(|e| panic!("{half} {radius} {deviation}: {e}"));
                assert_eq!(check(ball, &mesh, size).0, 2);
            }
        }
    }
}

/// A ring, whose hole must stay, and three balls that melt into one body.
#[test]
fn holes_and_joints_come_out_right() {
    let ring = |p: Point3| Vec3::new(p.truncate().length() - 1.0, p.z, 0.0).length() - 0.35;
    let mesh = surface_mesh(ring, cube(1.6), SIZE).expect("a ring");
    let (euler, area, volume) = check(ring, &mesh, SIZE);
    assert_eq!(euler, 0);
    assert!(
        (volume / (2.0 * PI * PI * 0.35 * 0.35) - 1.0).abs() < 0.04,
        "{volume}"
    );
    assert!((area / (4.0 * PI * PI * 0.35) - 1.0).abs() < 0.03, "{area}");

    let centres = [
        Vec3::new(-0.8, 0.0, 0.0),
        Vec3::new(0.8, 0.1, 0.0),
        Vec3::new(0.0, 0.9, 0.3),
    ];
    let melted = |p: Point3| {
        -(centres
            .iter()
            .map(|c| (-4.0 * p.distance(*c)).exp())
            .sum::<f64>()
            / (-2.4_f64).exp())
        .ln()
            / 4.0
    };
    let mesh = surface_mesh(melted, cube(2.5), SIZE).expect("one body");
    assert_eq!(check(melted, &mesh, SIZE).0, 2);
}

/// Bodies of random balls melted together, and the inside of each filled with tetrahedra.
#[test]
fn random_bodies_are_meshed_to_every_bound() {
    let mut state = 153_u64;
    let mut unit = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 40) as f64 / 16_777_216.0
    };
    for case in 0..12 {
        let balls: Vec<(Point3, f64)> = (0..6)
            .map(|_| {
                (
                    (Point3::new(unit(), unit(), unit()) - Vec3::splat(0.5)) * 3.0,
                    0.4 + 0.5 * unit(),
                )
            })
            .collect();
        let sharp = 3.0 + 3.0 * unit();
        let body = |p: Point3| {
            -balls
                .iter()
                .map(|(c, r)| (sharp * (r - p.distance(*c))).exp())
                .sum::<f64>()
                .ln()
                / sharp
        };
        let size = SurfaceSize {
            angle: [0.5, 0.4][case % 2],
            deviation: 0.03,
            ..SIZE
        };
        let mesh =
            surface_mesh(body, cube(4.0), size).unwrap_or_else(|error| panic!("{case}: {error}"));
        let (euler, _, volume) = check(body, &mesh, size);
        assert_eq!(euler % 2, 0);
        let fill = TetrahedraSize {
            radius: 0.4,
            ratio: 2.0,
            angle: 0.1,
            least: 1e-3,
            most: 60_000,
        };
        let filled = tetrahedral_mesh(&mesh.points, &mesh.triangles, fill).expect("a filled body");
        let inside: f64 = filled
            .tetrahedra
            .tetrahedra
            .iter()
            .map(|t| {
                let [a, b, c, d] = t.map(|k| filled.points[k]);
                (b - a).cross(c - a).dot(d - a) / 6.0
            })
            .sum();
        assert!((inside - volume).abs() < 1e-9, "{case}: {inside} {volume}");
    }
}

/// The edges of a cube are cut off, by no more for a smaller deviation and with no fewer points.
#[test]
fn sharp_edges_are_cut_off_within_the_deviation() {
    let way = Vec3::new(1.0, 2.0, 0.5).normalize();
    for turn in [0.0, 0.7] {
        let by = axiolid_core::Transform3::from_axis_angle(way, turn);
        let cubic = |p: Point3| by.transform_point3(p).abs().max_element() - 1.0;
        let (mut short, mut count) = (f64::INFINITY, 0);
        for deviation in [0.1, 0.03, 0.01] {
            let size = SurfaceSize { deviation, ..SIZE };
            let mesh = surface_mesh(cubic, cube(2.0), size).expect("a cube");
            let volume = check(cubic, &mesh, size).2;
            assert!(8.0 - volume > 0.0 && 8.0 - volume <= short);
            assert!(mesh.points.len() >= count);
            (short, count) = (8.0 - volume, mesh.points.len());
        }
        assert!(short < 0.02, "{short}");
    }
}

/// Two shells, one in the other, and a ball beside them: all found, and the inner one turned inward.
#[test]
fn every_part_as_wide_as_the_radius_is_found() {
    let shells = |p: Point3| {
        let r = p.length();
        let hollow = (r - 1.0).max(0.5 - r);
        hollow.min(p.distance(Point3::new(1.6, 1.6, 1.6)) - 0.3)
    };
    let mesh = surface_mesh(
        shells,
        cube(2.2),
        SurfaceSize {
            radius: 0.2,
            ..SIZE
        },
    )
    .expect("three parts");
    let (euler, _, volume) = check(shells, &mesh, SIZE);
    assert_eq!(euler, 6);
    let whole = 4.0 * PI / 3.0 * (1.0 - 0.125 + 0.027);
    assert!((volume / whole - 1.0).abs() < 0.05, "{volume} {whole}");
}

/// Far from the origin the corners lie on the surface as nearly as coordinates there can.
#[test]
fn a_surface_far_off_keeps_its_bounds() {
    let at = Vec3::new(4.5e6, 5.3e6, 100.0);
    let ball = |p: Point3| (p - at).length() - 1.0;
    let bounds = Aabb {
        min: at - Vec3::splat(1.5),
        max: at + Vec3::splat(1.5),
    };
    let mesh = surface_mesh(ball, bounds, SIZE).expect("a ball");
    assert!(mesh.points.iter().all(|&p| ball(p).abs() < 1e-8));
    let volume: f64 = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|k| mesh.points[k] - at);
            a.dot(b.cross(c)) / 6.0
        })
        .sum();
    assert!(volume > 3.9 && volume < 4.19, "{volume}");
}

#[test]
fn what_has_no_mesh_is_named() {
    let ball = |p: Point3| p.length() - 1.0;
    let refused =
        |bounds: Aabb, size: SurfaceSize| surface_mesh(ball, bounds, size).expect_err("refused");
    for size in [
        SurfaceSize {
            radius: 0.0,
            ..SIZE
        },
        SurfaceSize {
            radius: f64::INFINITY,
            ..SIZE
        },
        SurfaceSize {
            deviation: -1.0,
            ..SIZE
        },
        SurfaceSize { angle: 0.6, ..SIZE },
        SurfaceSize {
            angle: f64::NAN,
            ..SIZE
        },
    ] {
        assert_eq!(refused(cube(2.0), size), SurfaceError::InvalidSize);
    }
    assert_eq!(refused(cube(-1.0), SIZE), SurfaceError::InvalidBounds);
    assert_eq!(refused(cube(1e5), SIZE), SurfaceError::InvalidBounds);
    assert!(matches!(
        refused(cube(0.9), SIZE),
        SurfaceError::LeavesBounds { .. }
    ));
    let beside = Aabb {
        min: Point3::splat(1.1),
        max: Point3::splat(3.0),
    };
    assert_eq!(refused(beside, SIZE), SurfaceError::NoSurface);
    assert_eq!(
        refused(cube(2.0), SurfaceSize { most: 50, ..SIZE }),
        SurfaceError::TooManyPoints { most: 50 }
    );
    let broken = |p: Point3| {
        if p.x > 0.5 {
            f64::NAN
        } else {
            p.length() - 1.0
        }
    };
    assert!(matches!(
        surface_mesh(broken, cube(2.0), SIZE),
        Err(SurfaceError::NonFinite { .. })
    ));
}
