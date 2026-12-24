//! Surfaces as faces of a Delaunay triangulation: every property is checked from scratch.

use std::collections::{HashMap, HashSet};

use axiolid_core::{Point3, Transform3, Vec3};
use axiolid_guarantees::Sign;
use axiolid_predicates::{insphere, orient3d};
use axiolid_tetrahedralize::{conforming_delaunay, ConformError, Conforming, Delaunay3Error};

type Soup = (Vec<Point3>, Vec<[usize; 3]>);

fn volume([a, b, c, d]: [Point3; 4]) -> f64 {
    (b - a).cross(c - a).dot(d - a) / 6.0
}

fn area([a, b, c]: [Point3; 3]) -> f64 {
    (b - a).cross(c - a).length() / 2.0
}

/// Checks a result against its input, and gives the volume with each winding number.
fn check((points, triangles): &Soup, all: &Conforming) -> HashMap<i32, f64> {
    let at = |k: usize| all.points[k];
    assert_eq!(all.points[..all.given], points[..]);
    let tetrahedra = &all.tetrahedra.tetrahedra;
    let mut faces = HashSet::new();
    for t in tetrahedra {
        let [a, b, c, d] = t.map(at);
        assert_eq!(orient3d(a, b, d, c).sign(), Some(Sign::Positive));
        for skip in 0..4 {
            let mut face: Vec<usize> = (0..4).filter(|&k| k != skip).map(|k| t[k]).collect();
            face.sort_unstable();
            faces.insert(face);
        }
    }
    if tetrahedra.len() * all.points.len() < 400_000 {
        for t in tetrahedra {
            let [a, b, c, d] = t.map(at);
            for &p in &all.points {
                assert_ne!(insphere(a, b, d, c, p).sign(), Some(Sign::Positive));
            }
        }
    }
    // Each face of the surface is one of a tetrahedron, in the plane of its patch, and each patch is
    // covered as much as before.
    let mut patches: HashMap<usize, f64> = HashMap::new();
    for (face, &patch) in all.faces.iter().zip(&all.patches) {
        let mut key = face.to_vec();
        key.sort_unstable();
        assert!(faces.contains(&key));
        *patches.entry(patch).or_default() += area(face.map(at));
        let [a, b, c] = triangles[patch].map(|k| points[k]);
        let normal = (b - a).cross(c - a).normalize();
        assert!(face.iter().all(|&k| (at(k) - a).dot(normal).abs() < 1e-12));
        let [d, e, f] = face.map(at);
        assert!((e - d).cross(f - d).dot(normal) > 0.0);
    }
    let whole: f64 = triangles.iter().map(|t| area(t.map(|k| points[k]))).sum();
    assert!((patches.values().sum::<f64>() - whole).abs() < 1e-11 * whole.max(1.0));
    let mut out = HashMap::new();
    if let Some(winding) = &all.winding {
        for (t, &w) in tetrahedra.iter().zip(winding) {
            *out.entry(w).or_default() += volume(t.map(at));
        }
    }
    out
}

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

fn joined(parts: &[Soup]) -> Soup {
    let mut all = Soup::default();
    for (points, triangles) in parts {
        let from = all.0.len();
        all.0.extend(points);
        all.1.extend(triangles.iter().map(|t| t.map(|k| k + from)));
    }
    all
}

/// A prism over a polygon given counter-clockwise with its triangles.
fn prism(plan: &[(f64, f64)], cut: &[[usize; 3]], height: f64) -> Soup {
    let n = plan.len();
    let level = |z: f64| plan.iter().map(move |&(x, y)| Point3::new(x, y, z));
    let points = level(0.0).chain(level(height));
    let mut triangles: Vec<[usize; 3]> = cut.iter().map(|&[a, b, c]| [a, c, b]).collect();
    triangles.extend(cut.iter().map(|t| t.map(|k| k + n)));
    for k in 0..n {
        let next = (k + 1) % n;
        triangles.extend([[k, next, next + n], [k, next + n, k + n]]);
    }
    (points.collect(), triangles)
}

#[test]
fn a_box_needs_no_point_but_its_corners() {
    for hi in [Point3::ONE, Point3::new(3.0, 1.0, 0.2)] {
        let soup = cuboid(Point3::ZERO, hi);
        // Either diagonal of each side does.
        let mut other = soup.1.clone();
        for two in other.as_chunks_mut::<2>().0 {
            let [[a, b, c], t] = *two;
            let lone = t.into_iter().find(|k| ![a, b, c].contains(k)).unwrap();
            // The corner of the first that the second has not.
            let mut first = [a, b, c];
            let turn = first.iter().position(|k| !t.contains(k)).unwrap();
            first.rotate_left(turn);
            *two = [[first[0], first[1], lone], [first[0], lone, first[2]]];
        }
        assert!(conforming_delaunay(&soup.0, &other, 8).is_ok());
        let all = conforming_delaunay(&soup.0, &soup.1, 8).expect("its diagonals are turned over");
        assert_eq!(all.points.len(), 8);
        let found = check(&soup, &all);
        assert!((found[&1] - hi.x * hi.y * hi.z).abs() < 1e-15);
        assert_eq!(found.len(), 1);
    }
}

#[test]
fn solids_that_are_not_convex_are_cut_out_of_their_hull() {
    // An L and a comb of thin teeth, straight and turned.
    let ell = prism(
        &[
            (0.0, 0.0),
            (4.0, 0.0),
            (4.0, 1.0),
            (1.0, 1.0),
            (1.0, 3.0),
            (0.0, 3.0),
        ],
        &[[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5]],
        2.0,
    );
    let mut plan = vec![(0.0, 0.0), (5.0, 0.0)];
    let mut cut = Vec::new();
    for k in (0..5).rev() {
        let x = f64::from(k);
        plan.extend([(x + 0.6, 4.0), (x + 0.3, 1.0)]);
    }
    // A fan from the origin's side: each tooth is a triangle on a base line of notches.
    let n = plan.len();
    for k in 0..5 {
        let (tip, notch) = (2 + 2 * k, 3 + 2 * k);
        let before = if k == 0 { 1 } else { tip - 1 };
        cut.push([before, tip, notch]);
        cut.push([0, before, notch]);
    }
    assert_eq!(n, 12);
    let comb = prism(&plan, &cut, 0.7);
    for soup in [ell, comb] {
        let expected: f64 = soup
            .1
            .iter()
            .map(|t| volume([Point3::ZERO, soup.0[t[0]], soup.0[t[1]], soup.0[t[2]]]))
            .sum();
        for turn in [0.0, 0.7] {
            let by = Transform3::from_axis_angle(Vec3::new(1.0, 2.0, 0.5).normalize(), turn);
            let points: Vec<Point3> = soup.0.iter().map(|&p| by.transform_point3(p)).collect();
            let soup = (points, soup.1.clone());
            let all = conforming_delaunay(&soup.0, &soup.1, 5000).expect("recovered");
            let found = check(&soup, &all);
            assert!((found[&1] - expected).abs() < 1e-12, "{found:?} {expected}");
            assert!(found[&0] > 0.0);
        }
    }
}

#[test]
fn cavities_nested_solids_and_sheets_are_told_apart() {
    let big = cuboid(Point3::ZERO, Point3::splat(4.0));
    let small = cuboid(Point3::splat(1.0), Point3::splat(2.0));
    let turned = (
        small.0.clone(),
        small.1.iter().map(|&[a, b, c]| [a, c, b]).collect(),
    );
    let hollow = joined(&[big.clone(), turned]);
    let found = check(
        &hollow,
        &conforming_delaunay(&hollow.0, &hollow.1, 5000).unwrap(),
    );
    assert!((found[&1] - 63.0).abs() < 1e-12 && (found[&0] - 1.0).abs() < 1e-12);
    let nested = joined(&[big.clone(), small]);
    let found = check(
        &nested,
        &conforming_delaunay(&nested.0, &nested.1, 5000).unwrap(),
    );
    assert!((found[&1] - 63.0).abs() < 1e-12 && (found[&2] - 1.0).abs() < 1e-12);

    // A sheet inside a box, off its middle: there are three sides to it, so no winding.
    let mut parted = big.clone();
    parted.0.extend(
        [
            [1.0, 1.0, 1.3],
            [3.0, 1.0, 1.3],
            [3.0, 3.0, 1.3],
            [1.0, 3.0, 1.3],
        ]
        .map(Point3::from),
    );
    parted.1.extend([[8, 9, 10], [8, 10, 11]]);
    let all = conforming_delaunay(&parted.0, &parted.1, 5000).unwrap();
    check(&parted, &all);
    assert_eq!(all.winding, None);
    let total: f64 = all
        .tetrahedra
        .tetrahedra
        .iter()
        .map(|t| volume(t.map(|k| all.points[k])))
        .sum();
    assert!((total - 64.0).abs() < 1e-12);
}

/// Fins that meet along one edge at ever smaller angles.
#[test]
fn faces_at_small_angles_come_to_an_end() {
    let mut points = vec![Point3::ZERO, Point3::new(0.0, 0.0, 3.0)];
    let mut triangles = Vec::new();
    for angle in [0.0, 0.05, 0.15, 0.4, 1.0, 2.5] {
        let (s, c) = f64::sin_cos(angle);
        let k = points.len();
        points.extend([
            Point3::new(2.0 * c, 2.0 * s, 0.5),
            Point3::new(1.5 * c, 1.5 * s, 2.7),
        ]);
        triangles.extend([[0, k, 1], [k, k + 1, 1]]);
    }
    let fins = (points, triangles);
    let all = conforming_delaunay(&fins.0, &fins.1, 20_000).expect("recovered");
    assert!(all.points.len() < 30, "{}", all.points.len());
    check(&fins, &all);
    // Any number of them at any angles, and all of one shape or none alike.
    let mut state = 1_u64;
    let mut unit = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 40) as f64 / 16_777_216.0
    };
    for case in 0..60 {
        let mut fins = (vec![Point3::ZERO, Point3::new(0.0, 0.0, 3.0)], Vec::new());
        let mut angle = 0.0;
        for _ in 0..3 + case % 5 {
            angle += 0.02 + unit() * [0.1, 1.0][case % 2];
            let (s, c) = f64::sin_cos(angle);
            let off = if case % 3 == 0 { 0.0 } else { unit() };
            let k = fins.0.len();
            fins.0
                .push(Point3::new((2.0 - off) * c, (2.0 - off) * s, 0.5 + off));
            fins.0.push(Point3::new(
                (1.5 + off) * c,
                (1.5 + off) * s,
                2.7 - 0.2 * off,
            ));
            fins.1.extend([[0, k, 1], [k, k + 1, 1]]);
        }
        let all =
            conforming_delaunay(&fins.0, &fins.1, 20_000).unwrap_or_else(|e| panic!("{case}: {e}"));
        check(&fins, &all);
    }
}

/// Spikes from one point, no two of one length, at angles of a few hundredths.
#[test]
fn spikes_from_one_corner_do_not_cut_each_other_for_ever() {
    let mut points = vec![Point3::ZERO];
    let mut triangles = Vec::new();
    for k in 0..12 {
        let (row, column) = (f64::from(k / 4), f64::from(k % 4));
        let long = 1.0 + 0.137 * f64::from(k * 7 % 12);
        let way = Vec3::new(0.05 * column, 0.04 * row, 1.0);
        let n = points.len();
        points.extend([
            Point3::from(way * long),
            Point3::from((way + Vec3::new(0.015, 0.0, 0.0)) * (long + 0.3)),
        ]);
        triangles.push([0, n, n + 1]);
    }
    let spikes = (points, triangles);
    let all = conforming_delaunay(&spikes.0, &spikes.1, 20_000).expect("recovered");
    println!("{} points for the spikes", all.points.len());
    check(&spikes, &all);
}

#[test]
fn a_point_near_a_face_and_one_given_twice() {
    let mut soup = cuboid(Point3::ZERO, Point3::splat(1.0));
    soup.0.extend([
        Point3::new(0.4, 0.3, 0.001),
        Point3::new(0.4, 0.3, -0.002),
        Point3::ONE,
    ]);
    soup.1[3] = [5, 10, 6];
    let all = conforming_delaunay(&soup.0, &soup.1, 5000).unwrap();
    assert!(all.points.len() < 60, "{}", all.points.len());
    let found = check(&soup, &all);
    assert!((found[&1] - 1.0).abs() < 1e-12);
    assert!(all.faces.iter().flatten().all(|&k| k != 10));
}

#[test]
fn what_cannot_be_recovered_is_named() {
    let (points, mut triangles) = cuboid(Point3::ZERO, Point3::ONE);
    let refused = |points: &[Point3], triangles: &[[usize; 3]], most| {
        conforming_delaunay(points, triangles, most).expect_err("refused")
    };
    triangles[4] = [0, 1, 8];
    assert_eq!(
        refused(&points, &triangles, 99),
        ConformError::MissingCorner { triangle: 4 }
    );
    triangles[4] = [0, 1, 1];
    assert_eq!(
        refused(&points, &triangles, 99),
        ConformError::FlatTriangle { triangle: 4 }
    );
    let flat = ConformError::Points(Delaunay3Error::NotFullDimensional { dimension: Some(2) });
    assert_eq!(refused(&points[..4], &[[0, 1, 2]], 99), flat);
    // Two triangles through each other are never both there.
    let crossed = [
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 2.0, 0.0],
        [0.5, 0.5, -1.0],
        [0.5, 0.6, 1.0],
        [0.6, 0.5, 1.0],
    ]
    .map(Point3::from);
    let error = refused(&crossed, &[[0, 1, 2], [3, 4, 5]], 300);
    assert!(
        matches!(error, ConformError::Unrecovered { points: 300, .. }),
        "{error}"
    );
}
