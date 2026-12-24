//! Closed surfaces round broken input: closed, a manifold, round all of it and near it.

use std::collections::HashMap;

use axiolid_core::{Point3, Vec3};
use axiolid_tetrahedralize::{alpha_wrap, AlphaWrap, Delaunay3Error, WrapError};

type Soup = (Vec<Point3>, Vec<[usize; 3]>);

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

fn segment(p: Point3, a: Point3, b: Point3) -> f64 {
    let t = ((p - a).dot(b - a) / a.distance_squared(b).max(1e-300)).clamp(0.0, 1.0);
    p.distance(a + (b - a) * t)
}

fn distance(p: Point3, (points, triangles): &Soup) -> f64 {
    let one = |t: &[usize; 3]| {
        let [a, b, c] = t.map(|k| points[k]);
        let normal = (b - a).cross(c - a);
        let sides = [(a, b), (b, c), (c, a)];
        if normal.length() > 1e-12
            && sides
                .iter()
                .all(|(u, v)| (*v - *u).cross(p - *u).dot(normal) >= 0.0)
        {
            return ((p - a).dot(normal) / normal.length()).abs();
        }
        sides
            .map(|(u, v)| segment(p, u, v))
            .into_iter()
            .fold(f64::INFINITY, f64::min)
    };
    triangles.iter().map(one).fold(f64::INFINITY, f64::min)
}

/// How often the surface winds round a point, by solid angles.
fn winding(p: Point3, skin: &AlphaWrap) -> f64 {
    let angle = |t: &[usize; 3]| {
        let [a, b, c] = t.map(|k| (skin.points[k] - p).normalize());
        2.0 * a
            .dot(b.cross(c))
            .atan2(1.0 + a.dot(b) + b.dot(c) + c.dot(a))
    };
    skin.triangles.iter().map(angle).sum::<f64>() / (4.0 * std::f64::consts::PI)
}

fn volume(skin: &AlphaWrap) -> f64 {
    let one = |t: &[usize; 3]| {
        let [a, b, c] = t.map(|k| skin.points[k]);
        a.dot(b.cross(c)) / 6.0
    };
    skin.triangles.iter().map(one).sum()
}

/// Checks a skin against its input and gives its Euler characteristic.
fn check(soup: &Soup, skin: &AlphaWrap, offset: f64) -> i64 {
    let mut sides: HashMap<[usize; 2], [i32; 2]> = HashMap::new();
    let mut fans: HashMap<usize, HashMap<usize, usize>> = HashMap::new();
    for &[a, b, c] in &skin.triangles {
        for [p, q, r] in [[a, b, c], [b, c, a], [c, a, b]] {
            sides.entry([p.min(q), p.max(q)]).or_default()[usize::from(p < q)] += 1;
            assert!(fans.entry(p).or_default().insert(q, r).is_none());
        }
    }
    assert!(
        sides.values().all(|n| *n == [1, 1]),
        "each edge is one of two triangles"
    );
    for fan in fans.values() {
        let start = *fan.keys().next().unwrap();
        let (mut at, mut steps) = (fan[&start], 1);
        while at != start {
            at = fan[&at];
            steps += 1;
        }
        assert_eq!(steps, fan.len(), "one fan at each corner");
    }
    for &p in &skin.points {
        let off = distance(p, soup);
        assert!(off > 0.998 * offset && off < 1.003 * offset, "{off}");
    }
    for t in &soup.1 {
        let [a, b, c] = t.map(|k| soup.0[k]);
        for p in [a, b, c, (a + b + c) / 3.0] {
            assert!((winding(p, skin) - 1.0).abs() < 1e-6, "{p} is inside");
        }
    }
    skin.points.len() as i64 - sides.len() as i64 + skin.triangles.len() as i64
}

fn wrap(soup: &Soup, alpha: f64, offset: f64) -> AlphaWrap {
    alpha_wrap(&soup.0, &soup.1, alpha, offset, 200_000).expect("a skin")
}

#[test]
fn a_box_is_wrapped_as_closely_as_asked() {
    let soup = cuboid(Point3::ZERO, Point3::new(3.0, 2.0, 1.0));
    let mut before = f64::INFINITY;
    for (alpha, offset) in [(0.8, 0.1), (0.4, 0.05), (0.15, 0.02)] {
        let skin = wrap(&soup, alpha, offset);
        assert_eq!(check(&soup, &skin, offset), 2);
        // No more than the box grown by the offset, no less than the box.
        let found = volume(&skin);
        let most = (3.0 + 2.0 * offset) * (2.0 + 2.0 * offset) * (1.0 + 2.0 * offset);
        assert!(found > 6.0 && found < most, "{found} {most}");
        assert!(found < before);
        before = found;
    }
}

/// The way in meets the offset well before the box, and points put at the box's cells instead would
/// never end.
#[test]
fn an_offset_as_wide_as_the_ball_comes_to_an_end() {
    let soup = cuboid(Point3::ZERO, Point3::new(3.0, 2.0, 1.0));
    let skin =
        alpha_wrap(&soup.0, &soup.1, 0.2, 0.2, 2000).expect("a skin of a few hundred points");
    assert_eq!(check(&soup, &skin, 0.2), 2);
}

/// Walls missing, turned about, doubled, crossing and without area.
#[test]
fn broken_input_gets_a_skin_all_the_same() {
    let (mut points, mut triangles) = joined(&[
        cuboid(Point3::ZERO, Point3::splat(2.0)),
        cuboid(Point3::new(1.0, 1.2, 0.7), Point3::new(3.0, 1.9, 1.5)),
    ]);
    triangles[5].swap(0, 1);
    triangles[9].swap(1, 2);
    triangles.push(triangles[3]);
    triangles.push([4, 4, 6]);
    triangles.push([0, 1, 0]);
    // A gap of 0.1 along an edge, and a wire.
    points.push(Point3::new(0.0, 0.1, 2.0));
    let gap = points.len() - 1;
    triangles[2] = [gap, 5, 6];
    points.extend([Point3::new(2.0, 0.0, 0.0), Point3::new(3.5, -0.5, 0.0)]);
    triangles.push([gap + 1, gap + 2, gap + 2]);
    let soup = (points, triangles);
    let skin = wrap(&soup, 0.25, 0.03);
    check(&soup, &skin, 0.03);
    // The boxes are filled though they leak: eight, and what sticks out of them.
    let solid = 8.0 + 1.0 * 0.7 * 0.8;
    let found = volume(&skin);
    assert!(found > solid && found < solid + 1.6, "{found}");
}

/// A frame: a square ring of four bars about a hole one wide.
#[test]
fn a_hole_stays_where_the_ball_fits_and_closes_where_not() {
    let bar = |lo: [f64; 3], hi: [f64; 3]| cuboid(lo.into(), hi.into());
    let frame = joined(&[
        bar([0.0, 0.0, 0.0], [3.0, 1.0, 0.5]),
        bar([0.0, 2.0, 0.0], [3.0, 3.0, 0.5]),
        bar([0.0, 0.9, 0.0], [1.0, 2.1, 0.5]),
        bar([2.0, 0.9, 0.0], [3.0, 2.1, 0.5]),
    ]);
    let open = wrap(&frame, 0.2, 0.04);
    assert_eq!(check(&frame, &open, 0.04), 0, "a ring");
    let middle = Point3::new(1.5, 1.5, 0.25);
    assert!(winding(middle, &open).abs() < 1e-6);
    let shut = wrap(&frame, 1.5, 0.04);
    assert_eq!(check(&frame, &shut, 0.04), 2, "a disc");
    assert!((winding(middle, &shut) - 1.0).abs() < 1e-6);
}

#[test]
fn sheets_and_scattered_triangles_get_skins_of_their_own() {
    let mut state = 77_u64;
    let mut unit = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 40) as f64 / 16_777_216.0
    };
    for case in 0..12 {
        let mut soup = Soup::default();
        for k in 0..30 {
            let at = Point3::new(unit(), unit(), unit()) * 4.0;
            for _ in 0..3 {
                soup.0
                    .push(at + (Vec3::new(unit(), unit(), unit()) - Vec3::splat(0.5)) * 1.5);
            }
            soup.1.push([3 * k, 3 * k + 1, 3 * k + 2]);
        }
        let (alpha, offset) = ([0.3, 0.6][case % 2], [0.05, 0.02, 0.2][case % 3]);
        let skin = wrap(&soup, alpha, offset);
        check(&soup, &skin, offset);
    }
}

#[test]
fn what_cannot_be_wrapped_is_named() {
    let (points, triangles) = cuboid(Point3::ZERO, Point3::ONE);
    let refused = |points: &[Point3], triangles: &[[usize; 3]], alpha, offset, most| {
        alpha_wrap(points, triangles, alpha, offset, most).expect_err("refused")
    };
    for (alpha, offset) in [
        (0.0, 0.1),
        (0.1, -1.0),
        (f64::NAN, 0.1),
        (0.1, f64::INFINITY),
    ] {
        assert_eq!(
            refused(&points, &triangles, alpha, offset, 99),
            WrapError::InvalidSize
        );
    }
    assert_eq!(refused(&points, &[], 0.1, 0.1, 99), WrapError::Empty);
    assert_eq!(
        refused(&points, &[[0, 1, 8]], 0.1, 0.1, 99),
        WrapError::MissingCorner { triangle: 0 }
    );
    assert_eq!(
        refused(&points, &triangles, 0.05, 0.01, 99),
        WrapError::TooManyPoints { most: 99 }
    );
    let mut wild = points.clone();
    wild[3].x = f64::NAN;
    let error = WrapError::Points(Delaunay3Error::NonFinite { index: 3 });
    assert_eq!(refused(&wild, &triangles, 0.1, 0.1, 99), error);
}
