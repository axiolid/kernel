//! Points in polygons, against a count of windings in whole numbers.

use axiolid_core::Point2;
use axiolid_triangulate::{points_in_polygon, PolygonError};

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

type At = [i64; 2];

fn flat(p: At) -> Point2 {
    Point2::new(p[0] as f64, p[1] as f64)
}

fn turn(a: At, b: At, p: At) -> i64 {
    (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
}

/// On a ring, or wound round an odd number of times in all.
fn expected(p: At, rings: &[Vec<At>]) -> bool {
    let mut wound = 0;
    for ring in rings {
        for (k, &a) in ring.iter().enumerate() {
            let b = ring[(k + 1) % ring.len()];
            let t = turn(a, b, p);
            let within =
                |axis: usize| a[axis].min(b[axis]) <= p[axis] && p[axis] <= a[axis].max(b[axis]);
            if t == 0 && within(0) && within(1) {
                return true;
            }
            wound += i64::from(a[1] <= p[1] && b[1] > p[1] && t > 0);
            wound -= i64::from(b[1] <= p[1] && a[1] > p[1] && t < 0);
        }
    }
    wound % 2 != 0
}

/// A ring round a middle, farther and nearer in turn: simple by its angles.
fn star(rng: &mut Lcg, middle: At, far: i64) -> Vec<At> {
    let ways: [At; 16] = [
        [4, 0],
        [4, 1],
        [3, 2],
        [2, 3],
        [1, 4],
        [0, 4],
        [-1, 3],
        [-2, 2],
        [-4, 1],
        [-3, 0],
        [-3, -1],
        [-2, -2],
        [-1, -4],
        [0, -3],
        [1, -3],
        [3, -3],
    ];
    let mut ring: Vec<At> = Vec::new();
    for way in ways {
        if rng.below(4) > 0 {
            let by = 1 + rng.below(far as u64);
            ring.push([middle[0] + way[0] * by, middle[1] + way[1] * by]);
        }
    }
    ring
}

/// Small whole numbers, so that points on corners, on edges and level with corners are common.
#[test]
fn random_polygons_hold_what_they_wind_round() {
    let mut rng = Lcg(548);
    let (mut checked, mut on, mut refused) = (0, 0, 0);
    while checked < 600 {
        let middle = [rng.below(9), rng.below(9)];
        let mut rings = vec![star(&mut rng, middle, 5)];
        if rng.below(2) == 0 {
            rings.push(star(&mut rng, middle, 1));
        }
        if rng.below(3) == 0 {
            let beside = [middle[0] + 40, middle[1] - 3];
            rings.push(star(&mut rng, beside, 3));
        }
        let mut points: Vec<At> = (0..150)
            .map(|_| [rng.below(70) - 25, rng.below(50) - 22])
            .collect();
        points.extend(rings.iter().flatten());
        let flat_points: Vec<Point2> = points.iter().map(|&p| flat(p)).collect();
        let corners: Vec<Vec<Point2>> = rings
            .iter()
            .enumerate()
            .map(|(k, ring)| {
                let mut ring: Vec<Point2> = ring.iter().map(|&p| flat(p)).collect();
                // Turning either way, and closed by its first corner or not.
                if (k + checked) % 2 == 0 {
                    ring.reverse();
                }
                if checked % 3 == 0 {
                    ring.push(ring[0]);
                }
                ring
            })
            .collect();
        let slices: Vec<&[Point2]> = corners.iter().map(Vec::as_slice).collect();
        let Ok(found) = points_in_polygon(&flat_points, &slices) else {
            refused += 1;
            assert!(refused < 400, "most rings are simple");
            continue;
        };
        let wanted: Vec<usize> = (0..points.len())
            .filter(|&k| expected(points[k], &rings))
            .collect();
        assert_eq!(found, wanted, "{rings:?}");
        on += rings.iter().map(Vec::len).sum::<usize>();
        checked += 1;
    }
    assert!(on > 6000, "{on}");
}

/// Points a rounding error off an edge, far from the origin, are told apart from those on it.
#[test]
fn an_edge_is_decided_to_the_last_place() {
    let ring = [[0.1, 0.1], [1e6 + 0.3, 7.7], [5.5, 1e6]].map(Point2::from);
    let middle = Point2::new(0.5, 0.5 * 7.7 + 0.2);
    let mut points = vec![middle];
    let mut state = Lcg(3);
    for _ in 0..2000 {
        let t = state.below(1 << 30) as f64 / f64::from(1 << 30);
        let p = ring[0].lerp(ring[1], t);
        points.extend([
            p,
            Point2::new(p.x, p.y.next_up()),
            Point2::new(p.x, p.y.next_down()),
        ]);
    }
    let found = points_in_polygon(&points, &[&ring]).expect("a triangle");
    let exact = |p: Point2| {
        use axiolid_guarantees::Sign;
        axiolid_predicates::orient2d(ring[0], ring[1], p).sign() != Some(Sign::Negative)
    };
    for (k, &p) in points.iter().enumerate().skip(1) {
        assert_eq!(found.binary_search(&k).is_ok(), exact(p), "{p}");
    }
}

#[test]
fn what_is_no_polygon_is_named() {
    let at =
        |ring: &[[f64; 2]]| -> Vec<Point2> { ring.iter().copied().map(Point2::from).collect() };
    let square = at(&[[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]);
    let refused =
        |rings: &[&[Point2]]| points_in_polygon(&[Point2::ONE], rings).expect_err("refused");
    let bow = at(&[[0.0, 0.0], [4.0, 4.0], [4.0, 0.0], [0.0, 4.0]]);
    assert_eq!(
        refused(&[&bow]),
        PolygonError::Crossing {
            first: (0, 0),
            second: (0, 2)
        }
    );
    // Back along itself, touching itself in a corner and in the middle of an edge.
    for ring in [
        at(&[[0.0, 0.0], [4.0, 0.0], [2.0, 0.0], [2.0, 3.0]]),
        at(&[
            [0.0, 0.0],
            [2.0, 2.0],
            [4.0, 0.0],
            [4.0, 4.0],
            [2.0, 2.0],
            [0.0, 4.0],
        ]),
        at(&[[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [2.0, 0.0], [0.0, 4.0]]),
    ] {
        assert!(
            matches!(refused(&[&ring]), PolygonError::Crossing { .. }),
            "{ring:?}"
        );
    }
    let beside = at(&[[3.0, 1.0], [6.0, 1.0], [6.0, 2.0], [3.0, 2.0]]);
    assert!(matches!(
        refused(&[&square, &beside]),
        PolygonError::Crossing {
            first: (0, _),
            second: (1, _)
        }
    ));
    let along = at(&[[4.0, 1.0], [6.0, 1.0], [6.0, 2.0], [4.0, 2.0]]);
    assert!(matches!(
        refused(&[&square, &along]),
        PolygonError::Crossing { .. }
    ));
    let two = at(&[[0.0, 0.0], [1.0, 0.0], [1.0, 0.0], [0.0, 0.0]]);
    assert_eq!(
        refused(&[&square, &two]),
        PolygonError::TooFewCorners { ring: 1 }
    );
    let wild = at(&[[0.0, 0.0], [f64::NAN, 0.0], [1.0, 1.0]]);
    assert_eq!(
        refused(&[&wild]),
        PolygonError::NonFiniteCorner { ring: 0, corner: 1 }
    );
    let points = [Point2::ONE, Point2::new(0.0, f64::INFINITY)];
    let error = points_in_polygon(&points, &[&square]).expect_err("refused");
    assert_eq!(error, PolygonError::NonFinitePoint { index: 1 });
    // Another ring may touch in a point: a hole's corner on the outline.
    let hole = at(&[[0.0, 2.0], [2.0, 1.0], [2.0, 3.0]]);
    let points = at(&[[1.5, 2.0], [0.0, 2.0], [3.0, 2.0], [2.0, 2.0]]);
    assert_eq!(
        points_in_polygon(&points, &[&square, &hole]),
        Ok(vec![1, 2, 3])
    );
    assert_eq!(points_in_polygon(&points, &[]), Ok(vec![]));
}
