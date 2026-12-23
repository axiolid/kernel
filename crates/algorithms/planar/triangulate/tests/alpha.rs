// SPDX-License-Identifier: MPL-2.0

//! The alpha shape of point sets with known outlines, its exactness, and its
//! simplification (#495).

use axiolid_core::{Point2, Scalar};
use axiolid_triangulate::{
    alpha_shape, simplify_rings, AlphaShape, AlphaShapeError, SimplifyError, TriangulationError,
};

fn p(x: Scalar, y: Scalar) -> Point2 {
    Point2::new(x, y)
}

/// The grid points `(i, j) * step` of `[0, n) x [0, m)` that `keep` keeps.
fn grid(n: i32, m: i32, step: Scalar, keep: impl Fn(i32, i32) -> bool) -> Vec<Point2> {
    (0..m)
        .flat_map(|j| (0..n).map(move |i| (i, j)))
        .filter(|&(i, j)| keep(i, j))
        .map(|(i, j)| p(Scalar::from(i) * step, Scalar::from(j) * step))
        .collect()
}

fn area(ring: &[u32], points: &[Point2]) -> Scalar {
    // About a point of it, so that a site's coordinates do not round it away.
    let about = points[ring[0] as usize];
    let at = |i: usize| points[ring[i % ring.len()] as usize] - about;
    0.5 * (0..ring.len())
        .map(|i| at(i).perp_dot(at(i + 1)))
        .sum::<Scalar>()
}

fn total(shape: &AlphaShape, points: &[Point2]) -> Scalar {
    shape
        .regions()
        .iter()
        .flat_map(|r| core::iter::once(&r.outer).chain(&r.holes))
        .map(|ring| area(ring, points))
        .sum()
}

struct Random(u64);

impl Random {
    fn next(&mut self) -> Scalar {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as Scalar / (1_u64 << 53) as Scalar
    }
}

/// A unit cell's four points lie on one circle of radius `sqrt(1/2)`: at that
/// radius a grid is covered whole, one unit in the last place below it not at
/// all.
#[test]
fn a_grid_is_covered_from_exactly_half_its_diagonal() {
    let points = grid(6, 5, 2.0, |_, _| true);
    let r = 2.0_f64.sqrt();
    // sqrt(2) rounds up: its square is above 2.
    assert!(r * r > 2.0);
    let shape = alpha_shape(&points, r).expect("covered");
    assert_eq!(shape.regions().len(), 1);
    assert_eq!(total(&shape, &points), 10.0 * 8.0);
    assert!(shape.isolated().is_empty());
    assert_eq!(shape.triangles().len(), 3 * 2 * 5 * 4);
    assert_eq!(
        alpha_shape(&points, r.next_down()),
        Err(AlphaShapeError::NoRegion)
    );
}

/// A courtyard building with a separate shed and a stray point: an outline with
/// a hole, a second region, and the stray named.
#[test]
fn a_courtyard_a_shed_and_a_stray_point_come_apart() {
    let mut points = grid(21, 16, 0.5, |i, j| {
        !((6..15).contains(&i) && (5..11).contains(&j))
    });
    let yard = points.len();
    points.extend(
        grid(7, 7, 0.5, |_, _| true)
            .into_iter()
            .map(|q| q + p(14.0, 0.0)),
    );
    let stray = points.len() as u32;
    points.push(p(5.0, 3.75));
    let shape = alpha_shape(&points, 0.4).expect("two regions");
    let [house, shed] = shape.regions() else {
        panic!("{:?}", shape.regions());
    };
    assert_eq!(area(&house.outer, &points), 10.0 * 7.5);
    assert_eq!(house.holes.len(), 1);
    // The hole runs through the points beside the ones left out, clockwise. The
    // half cell across each of its corners has a cell's circle and fits.
    assert_eq!(area(&house.holes[0], &points), -5.0 * 3.5 + 4.0 * 0.125);
    assert_eq!(area(&shed.outer, &points), 9.0);
    assert!(shed.holes.is_empty() && shed.outer.iter().all(|&i| i as usize >= yard));
    assert_eq!(shape.isolated(), &[stray]);
    assert_eq!(house.outer[0], 0, "from its smallest index");
}

/// Two triangles that share a point only are two regions, joined where the flat
/// ones between them fit too.
#[test]
fn regions_that_meet_at_a_point_are_split_there() {
    let points = [
        p(0.0, 0.0),
        p(1.0, -0.3),
        p(1.0, 0.3),
        p(-1.0, 0.3),
        p(-1.0, -0.3),
    ];
    let shape = alpha_shape(&points, 0.6).expect("two triangles");
    assert_eq!(
        shape
            .regions()
            .iter()
            .map(|r| r.outer.clone())
            .collect::<Vec<_>>(),
        [vec![0, 1, 2], vec![0, 3, 4]]
    );
    assert!(shape.regions().iter().all(|r| r.holes.is_empty()));
    let shape = alpha_shape(&points, 2.0).expect("one bow tie filled");
    assert_eq!(shape.regions().len(), 1);
    assert_eq!(shape.regions()[0].outer, [1, 2, 3, 4]);
}

/// Whatever the order, the position or the turn of the points, the rings bound
/// exactly the triangles kept, whose circles all fit, and no point lies inside a
/// circle of a triangle left at the outline.
#[test]
fn random_sets_have_consistent_outlines() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let mut touching = 0;
    for case in 0..60 {
        let n = 40 + case * 7;
        let offset = if case % 3 == 0 { 5.6e6 } else { 0.0 };
        let points: Vec<Point2> = (0..n)
            .map(|_| {
                // Coarse positions repeat, and line up.
                let snap = |x: Scalar| {
                    if case % 2 == 0 {
                        (x * 32.0).floor() / 8.0
                    } else {
                        4.0 * x
                    }
                };
                p(offset + snap(random.next()), offset + snap(random.next()))
            })
            .collect();
        for radius in [0.13, 0.3, 0.6, 10.0] {
            let shape = match alpha_shape(&points, radius) {
                Ok(shape) => shape,
                Err(AlphaShapeError::NoRegion) => continue,
                Err(error) => panic!("case {case}: {error}"),
            };
            let covered: Scalar = shape
                .triangles()
                .as_chunks::<3>()
                .0
                .iter()
                .map(|t| area(t, &points))
                .sum();
            assert!(
                (covered - total(&shape, &points)).abs() <= 1e-6,
                "case {case}, radius {radius}"
            );
            for t in shape.triangles().as_chunks::<3>().0 {
                let [a, b, c] = t.map(|i| points[i as usize]);
                let r =
                    a.distance(b) * b.distance(c) * c.distance(a) / (2.0 * (b - a).perp_dot(c - a));
                assert!(r <= radius * (1.0 + 1e-6), "case {case}: {r} over {radius}");
            }
            for region in shape.regions() {
                assert!(area(&region.outer, &points) > 0.0);
                assert!(region.holes.iter().all(|h| area(h, &points) < 0.0));
                let mut all = Vec::new();
                for ring in core::iter::once(&region.outer).chain(&region.holes) {
                    let mut own = ring.clone();
                    own.sort_unstable();
                    own.dedup();
                    assert_eq!(own.len(), ring.len(), "a ring visits a point twice");
                    all.extend(own);
                }
                let points = all.len();
                all.sort_unstable();
                all.dedup();
                touching += usize::from(all.len() < points);
            }
            if radius == 10.0 {
                // The whole hull but slivers of a flatter circle.
                assert_eq!(shape.regions().len(), 1);
            }
        }
    }
    assert!(
        touching > 20,
        "{touching} regions whose rings touch at a point"
    );
}

#[test]
fn degenerate_input_is_refused_by_name() {
    let points = grid(3, 3, 1.0, |_, _| true);
    for radius in [0.0, -1.0, Scalar::NAN, Scalar::INFINITY] {
        assert_eq!(
            alpha_shape(&points, radius),
            Err(AlphaShapeError::InvalidRadius)
        );
    }
    assert_eq!(
        alpha_shape(&points[..2], 1.0),
        Err(AlphaShapeError::Triangulation(
            TriangulationError::TooFewPoints
        ))
    );
    assert_eq!(
        alpha_shape(&points[..3], 1.0),
        Err(AlphaShapeError::Triangulation(
            TriangulationError::AllPointsCollinear
        ))
    );
    let mut broken = points.clone();
    broken[4].y = Scalar::NAN;
    assert_eq!(
        alpha_shape(&broken, 1.0),
        Err(AlphaShapeError::Triangulation(
            TriangulationError::NonFinitePoint { index: 4 }
        ))
    );
    assert_eq!(alpha_shape(&points, 0.5), Err(AlphaShapeError::NoRegion));
}

/// The distance between two closed rings, both ways, by dense samples.
fn apart(a: &[Point2], b: &[Point2]) -> Scalar {
    let to = |q: Point2, ring: &[Point2]| {
        (0..ring.len())
            .map(|i| {
                let (s, t) = (ring[i], ring[(i + 1) % ring.len()]);
                let st = t - s;
                let u = ((q - s).dot(st) / st.length_squared()).clamp(0.0, 1.0);
                q.distance(s + st * u)
            })
            .fold(Scalar::INFINITY, Scalar::min)
    };
    let one = |from: &[Point2], onto: &[Point2]| {
        (0..from.len())
            .flat_map(|i| {
                let (s, t) = (from[i], from[(i + 1) % from.len()]);
                (0..12).map(move |k| s.lerp(t, Scalar::from(k) / 12.0))
            })
            .map(|q| to(q, onto))
            .fold(0.0, Scalar::max)
    };
    one(a, b).max(one(b, a))
}

fn crosses(a: (Point2, Point2), b: (Point2, Point2)) -> bool {
    let side = |p: Point2, q: Point2, r: Point2| (q - p).perp_dot(r - p);
    side(a.0, a.1, b.0) * side(a.0, a.1, b.1) < -1e-18
        && side(b.0, b.1, a.0) * side(b.0, b.1, a.1) < -1e-18
}

fn assert_no_crossing(rings: &[Vec<Point2>], what: &str) {
    let edges: Vec<(Point2, Point2)> = rings
        .iter()
        .flat_map(|r| (0..r.len()).map(move |i| (r[i], r[(i + 1) % r.len()])))
        .collect();
    for (i, a) in edges.iter().enumerate() {
        for b in &edges[i + 1..] {
            assert!(!crosses(*a, *b), "{what}: {a:?} crosses {b:?}");
        }
    }
}

/// Noisy scans of a courtyard house: the simplified outline has a fraction of
/// the points, stays within the tolerance both ways, keeps its hole, and crosses
/// nothing.
#[test]
fn an_outline_is_simplified_within_its_tolerance() {
    let mut random = Random(0x2545_f491_4f6c_dd1d);
    for case in 0..12 {
        let noise = 0.02 + 0.01 * Scalar::from(case % 4);
        let (sin, cos) = (0.37 * Scalar::from(case)).sin_cos();
        let points: Vec<Point2> = grid(61, 41, 0.2, |i, j| {
            !((15..46).contains(&i) && (12..29).contains(&j))
        })
        .into_iter()
        .map(|q| {
            let q = q + p(noise * (random.next() - 0.5), noise * (random.next() - 0.5));
            p(q.x * cos - q.y * sin, q.x * sin + q.y * cos)
        })
        .collect();
        let shape = alpha_shape(&points, 0.25).expect("a house");
        for tolerance in [0.05, 0.3] {
            let simple = shape.simplified(&points, tolerance).expect("simplified");
            assert_eq!(simple.regions().len(), shape.regions().len());
            assert_eq!(simple.triangles(), shape.triangles());
            let mut rings = Vec::new();
            for (given, kept) in shape.regions().iter().zip(simple.regions()) {
                assert_eq!(given.holes.len(), kept.holes.len());
                for (given, kept) in core::iter::once((&given.outer, &kept.outer))
                    .chain(given.holes.iter().zip(&kept.holes))
                {
                    let at = |r: &[u32]| r.iter().map(|&i| points[i as usize]).collect::<Vec<_>>();
                    assert!(kept.iter().all(|i| given.contains(i)));
                    let off = apart(&at(given), &at(kept));
                    assert!(off <= tolerance + 1e-12, "{off} over {tolerance}");
                    rings.push(at(kept));
                }
            }
            assert_no_crossing(&rings, "simplified");
            let count: usize = rings.iter().map(Vec::len).sum();
            assert!(
                count <= if tolerance > 0.1 { 12 } else { 60 },
                "{count} points"
            );
        }
    }
}

/// At a tolerance of zero only points on a straight line go; and a ring does not
/// give up a point another ring stands on, nor one whose triangle holds a hole.
#[test]
fn simplification_keeps_what_it_may_not_move() {
    let square: Vec<Point2> = [
        (0.0, 0.0),
        (1.0, 0.0),
        (3.0, 0.0),
        (4.0, 0.0),
        (4.0, 4.0),
        (2.0, 4.0),
        (0.0, 4.0),
        (0.0, 1.0),
        // A hole standing on (2, 4) and one near the corner (4, 0).
        (1.0, 2.0),
        (3.0, 2.0),
        (3.5, 0.2),
        (3.8, 0.2),
        (3.8, 0.5),
    ]
    .map(|(x, y)| p(x, y))
    .to_vec();
    let rings = || {
        vec![
            vec![0, 1, 2, 3, 4, 5, 6, 7],
            vec![5, 9, 8],
            vec![10, 12, 11],
        ]
    };
    let mut exact = rings();
    simplify_rings(&square, &mut exact, 0.0).expect("simplified");
    assert_eq!(
        exact,
        [vec![0, 3, 4, 5, 6], vec![5, 9, 8], vec![10, 12, 11]]
    );
    // However large the tolerance, the corners round the holes stay.
    let mut coarse = rings();
    simplify_rings(&square, &mut coarse, 100.0).expect("simplified");
    assert!(coarse[0].contains(&5), "{coarse:?}");
    assert_eq!(coarse[1..], rings()[1..]);
    let all: Vec<Vec<Point2>> = coarse
        .iter()
        .map(|r| r.iter().map(|&i| square[i as usize]).collect())
        .collect();
    assert_no_crossing(&all, "coarse");

    // A stretch is judged by every point it had: (1, 0) lies on the line of
    // (0, 0) and (2, 0), and (3, 1) off the one of (0, 0) and (4, 0).
    let bent = [
        (0.0, 0.0),
        (1.0, 0.0),
        (2.0, 0.0),
        (3.0, 1.0),
        (4.0, 0.0),
        (2.0, 9.0),
    ]
    .map(|(x, y)| p(x, y));
    let mut ring = [vec![0, 1, 2, 3, 4, 5]];
    simplify_rings(&bent, &mut ring, 0.0).expect("simplified");
    assert_eq!(ring[0], [0, 2, 3, 4, 5]);
    simplify_rings(&bent, &mut ring, 1e-17).expect("simplified");
    assert_eq!(ring[0], [0, 2, 3, 4, 5]);

    // Three points are left of any ring, however much may go.
    let mut last = [vec![0, 3, 4, 6]];
    simplify_rings(&square, &mut last, 100.0).expect("simplified");
    assert_eq!(last[0].len(), 3);

    // A long straight wall goes in one pass, whatever its coordinates round to.
    let mut wall: Vec<Point2> = (0..5000).map(|k| p(Scalar::from(k) * 1e-3, 0.25)).collect();
    wall.push(p(2.0, 3.0));
    let mut ring = [(0..=5000).collect::<Vec<u32>>()];
    simplify_rings(&wall, &mut ring, 0.0).expect("simplified");
    assert_eq!(ring[0], [0, 4999, 5000]);

    let mut unchanged = rings();
    assert_eq!(
        simplify_rings(&square, &mut unchanged, Scalar::NAN),
        Err(SimplifyError::InvalidTolerance)
    );
    assert_eq!(
        simplify_rings(&square[..9], &mut unchanged, 1.0),
        Err(SimplifyError::PointOutOfRange { index: 9 })
    );
    assert_eq!(unchanged, rings());
}
