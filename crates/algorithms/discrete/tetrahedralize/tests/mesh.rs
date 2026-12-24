//! Solids filled with tetrahedra: every bound asked for is checked on every tetrahedron.

use std::collections::HashMap;

use axiolid_core::{Point3, Transform3, Vec3};
use axiolid_tetrahedralize::{
    tetrahedral_mesh, ConformError, MeshError, TetrahedraSize, TetrahedralMesh,
};

type Soup = (Vec<Point3>, Vec<[usize; 3]>);

const SIZE: TetrahedraSize = TetrahedraSize {
    radius: f64::INFINITY,
    ratio: 2.0,
    angle: 0.2,
    least: 1e-3,
    most: 100_000,
};

fn cuboid(lo: Point3, hi: Point3) -> Soup {
    let at = |k: usize| {
        let pick = |axis: usize| {
            if k >> axis & 1 == 1 {
                hi[axis]
            } else {
                lo[axis]
            }
        };
        Point3::new(pick(0), pick(1), pick(2))
    };
    let faces = [
        [0, 2, 1],
        [1, 2, 3],
        [4, 5, 6],
        [5, 7, 6],
        [0, 1, 4],
        [1, 5, 4],
        [2, 6, 3],
        [3, 6, 7],
        [0, 4, 2],
        [2, 4, 6],
        [1, 3, 5],
        [3, 7, 5],
    ];
    ((0..8).map(at).collect(), faces.to_vec())
}

fn turned((points, triangles): Soup) -> Soup {
    let by = Transform3::from_axis_angle(Vec3::new(1.0, 2.0, 0.5).normalize(), 0.8);
    (
        points.into_iter().map(|p| by.transform_point3(p)).collect(),
        triangles,
    )
}

/// The least angle between two faces, about their common edge.
fn least_angle(p: [Point3; 4]) -> f64 {
    let mut least = f64::INFINITY;
    for i in 0..4 {
        for j in 0..i {
            let way = (p[j] - p[i]).normalize();
            let off = |k: usize| {
                let to = p[k] - p[i];
                (to - way * to.dot(way)).normalize()
            };
            let others: Vec<usize> = (0..4).filter(|k| *k != i && *k != j).collect();
            let cosine = off(others[0]).dot(off(others[1]));
            least = least.min(cosine.clamp(-1.0, 1.0).acos());
        }
    }
    least
}

/// Checks a mesh and gives its volume.
fn check(soup: &Soup, mesh: &TetrahedralMesh, size: TetrahedraSize) -> f64 {
    assert_eq!(mesh.points[..soup.0.len()], soup.0[..]);
    let mut sides: HashMap<Vec<usize>, i32> = HashMap::new();
    let mut volume = 0.0;
    let mut over = Vec::new();
    for (k, t) in mesh.tetrahedra.tetrahedra.iter().enumerate() {
        let p = t.map(|v| mesh.points[v]);
        let six = (p[1] - p[0]).cross(p[2] - p[0]).dot(p[3] - p[0]);
        assert!(six > 0.0);
        volume += six / 6.0;
        // By Cramer's rule the middle is as far from all four.
        let (u, v, w) = (p[1] - p[0], p[2] - p[0], p[3] - p[0]);
        let sum = v.cross(w) * u.length_squared()
            + w.cross(u) * v.length_squared()
            + u.cross(v) * w.length_squared();
        let radius = (sum / (2.0 * six)).length();
        let mut short = f64::INFINITY;
        for i in 0..4 {
            for j in 0..i {
                short = short.min(p[i].distance(p[j]));
            }
        }
        let bound = 1.0 + 1e-6;
        if radius > size.radius * bound
            || radius > size.ratio * short * bound
            || least_angle(p) * bound < size.angle
        {
            over.push(k);
        }
        for (i, next) in mesh.tetrahedra.neighbors[k].iter().enumerate() {
            let mut face: Vec<usize> = (0..4).filter(|&j| j != i).map(|j| t[j]).collect();
            face.sort_unstable();
            if let Some(next) = next {
                assert!(mesh.tetrahedra.neighbors[*next].contains(&Some(k)));
            }
            *sides.entry(face).or_default() += 1;
        }
    }
    assert!(
        over.iter().all(|k| mesh.over.contains(k)),
        "{} not named",
        over.len()
    );
    // What one tetrahedron alone has for a face is the surface.
    let mut outline: Vec<Vec<usize>> = sides
        .into_iter()
        .filter(|(_, n)| *n == 1)
        .map(|(f, _)| f)
        .collect();
    let mut faces: Vec<Vec<usize>> = mesh
        .faces
        .iter()
        .map(|f| {
            let mut f = f.to_vec();
            f.sort_unstable();
            f
        })
        .collect();
    outline.sort();
    faces.sort();
    assert_eq!(outline, faces);
    volume
}

#[test]
fn boxes_are_filled_to_every_bound() {
    let plate = cuboid(Point3::ZERO, Point3::new(10.0, 4.0, 0.2));
    let block = cuboid(Point3::ZERO, Point3::new(3.0, 2.0, 1.0));
    let mut before = 0;
    for (soup, radius, angle, volume) in [
        (cuboid(Point3::ZERO, Point3::ONE), f64::INFINITY, 0.0, 1.0),
        (cuboid(Point3::ZERO, Point3::ONE), 0.15, 0.26, 1.0),
        (plate.clone(), f64::INFINITY, 0.2, 8.0),
        (turned(plate), f64::INFINITY, 0.26, 8.0),
        (turned(block.clone()), 0.3, 0.3, 6.0),
        (turned(block), 0.15, 0.2, 6.0),
    ] {
        let size = TetrahedraSize {
            radius,
            angle,
            ..SIZE
        };
        let mesh = tetrahedral_mesh(&soup.0, &soup.1, size).expect("a mesh");
        assert!(mesh.over.is_empty());
        assert!((check(&soup, &mesh, size) - volume).abs() < 1e-12);
        before = before.max(mesh.points.len());
    }
    assert!(before > 1500, "{before}");
}

/// Turned faces have corners on circles and off their planes by rounding: tetrahedra without height
/// lie in the surface and inside, at any angle asked for and at none.
#[test]
fn no_tetrahedron_is_without_height() {
    for size in [
        [1.0, 1.0, 1.0],
        [3.0, 2.0, 1.0],
        [4.0, 4.0, 0.5],
        [2.0, 2.0, 2.0],
    ] {
        for (radius, angle) in [(f64::INFINITY, 0.0), (0.4, 0.0), (0.2, 0.0), (0.4, 0.2)] {
            let soup = turned(cuboid(Point3::ZERO, Point3::from(size)));
            let bounds = TetrahedraSize {
                radius,
                angle,
                most: 20_000,
                ..SIZE
            };
            let mesh = tetrahedral_mesh(&soup.0, &soup.1, bounds).expect("a mesh");
            assert!(mesh.over.is_empty(), "{size:?} {radius} {angle}");
            let volume: f64 = size.iter().product();
            assert!((check(&soup, &mesh, bounds) - volume).abs() < 1e-11);
            for t in &mesh.tetrahedra.tetrahedra {
                assert!(
                    least_angle(t.map(|v| mesh.points[v])) > 1e-3,
                    "{size:?} {radius}"
                );
            }
        }
    }
}

/// A box with a cavity and an L of two boxes' outline: edges that turn inward.
#[test]
fn cavities_and_inward_edges_are_kept() {
    let big = cuboid(Point3::ZERO, Point3::splat(4.0));
    let (points, triangles) = cuboid(Point3::splat(1.0), Point3::splat(2.0));
    let mut hollow = big;
    let from = hollow.0.len();
    hollow.0.extend(points);
    hollow.1.extend(
        triangles
            .iter()
            .map(|&[a, b, c]| [a + from, c + from, b + from]),
    );
    let mesh = tetrahedral_mesh(&hollow.0, &hollow.1, SIZE).expect("a mesh");
    assert!(mesh.over.is_empty());
    assert!((check(&hollow, &mesh, SIZE) - 63.0).abs() < 1e-11);

    let plan = [
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 1.0),
        (1.0, 1.0),
        (1.0, 3.0),
        (0.0, 3.0),
    ];
    let level = |z: f64| plan.iter().map(move |&(x, y)| Point3::new(x, y, z));
    let mut ell: Soup = (level(0.0).chain(level(2.0)).collect(), Vec::new());
    for t in [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5]] {
        ell.1.extend([[t[0], t[2], t[1]], t.map(|k| k + 6)]);
    }
    for k in 0..6 {
        let next = (k + 1) % 6;
        ell.1.extend([[k, next, next + 6], [k, next + 6, k + 6]]);
    }
    let ell = turned(ell);
    let size = TetrahedraSize {
        radius: 0.5,
        ..SIZE
    };
    let mesh = tetrahedral_mesh(&ell.0, &ell.1, size).expect("a mesh");
    assert!(mesh.over.is_empty());
    assert!((check(&ell, &mesh, size) - 12.0).abs() < 1e-11);
}

/// A flat pyramid: at its sharp edges nothing is even, and what is left is named and near them.
#[test]
fn sharp_edges_are_left_at_the_least_size() {
    let points = [[0.0; 3], [4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.5, 0.5, 0.6]].map(Point3::from);
    let soup = (
        points.to_vec(),
        vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]],
    );
    let size = TetrahedraSize {
        radius: 1.0,
        least: 0.05,
        ..SIZE
    };
    let mesh = tetrahedral_mesh(&soup.0, &soup.1, size).expect("a mesh");
    assert!((check(&soup, &mesh, size) - 1.6).abs() < 1e-12);
    assert!(!mesh.over.is_empty());
    // None for a tetrahedron under the least size, though the surface about it stays as it is.
    assert!(mesh.points.len() < 740, "{}", mesh.points.len());
    let away = mesh.over.iter().filter(|&&k| {
        let t = mesh.tetrahedra.tetrahedra[k];
        let middle = t.iter().map(|&v| mesh.points[v]).sum::<Point3>() / 4.0;
        let line = |a: Point3, b: Point3| {
            let s = ((middle - a).dot(b - a) / a.distance_squared(b)).clamp(0.0, 1.0);
            middle.distance(a + (b - a) * s)
        };
        let nearest = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3)]
            .map(|(a, b)| line(points[a], points[b]))
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        nearest > 0.5
    });
    assert_eq!(away.count(), 0);
}

#[test]
fn what_cannot_be_filled_is_named() {
    let (points, mut triangles) = cuboid(Point3::ZERO, Point3::ONE);
    let refused = |triangles: &[[usize; 3]], size| {
        tetrahedral_mesh(&points, triangles, size).expect_err("refused")
    };
    for size in [
        TetrahedraSize {
            radius: 0.0,
            ..SIZE
        },
        TetrahedraSize {
            ratio: f64::NAN,
            ..SIZE
        },
        TetrahedraSize {
            angle: -0.1,
            ..SIZE
        },
        TetrahedraSize {
            least: f64::INFINITY,
            ..SIZE
        },
    ] {
        assert_eq!(refused(&triangles, size), MeshError::InvalidSize);
    }
    let small = TetrahedraSize {
        radius: 0.05,
        most: 500,
        ..SIZE
    };
    assert_eq!(
        refused(&triangles, small),
        MeshError::TooManyPoints { most: 500 }
    );
    triangles[3] = [0, 1, 1];
    let flat = MeshError::Surface(ConformError::FlatTriangle { triangle: 3 });
    assert_eq!(refused(&triangles, SIZE), flat);
    triangles.remove(3);
    assert_eq!(refused(&triangles, SIZE), MeshError::NotClosed);
}
