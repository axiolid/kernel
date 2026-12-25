//! Straight skeletons of edges with speeds of their own (#572), each checked as a roof: every face lies in
//! the plane over its edge, the faces cover the polygon once, and a gable stands upright on its edge.

use axiolid_core::{Point2, Vec2};
use axiolid_overlay::{straight_skeleton, weighted_straight_skeleton, Skeleton, SkeletonError};

fn points(all: &[(f64, f64)]) -> Vec<Point2> {
    all.iter().map(|&(x, y)| Point2::new(x, y)).collect()
}

fn area(ring: &[Point2]) -> f64 {
    0.5 * (0..ring.len())
        .map(|k| (ring[k] - ring[0]).perp_dot(ring[(k + 1) % ring.len()] - ring[0]))
        .sum::<f64>()
}

/// Each edge's first corner, its direction the way round what is inside, and its length.
fn edges(outer: &[Point2], holes: &[Vec<Point2>]) -> Vec<(Point2, Vec2, f64)> {
    let mut out = Vec::new();
    let rings = std::iter::once(outer).chain(holes.iter().map(Vec::as_slice));
    for (k, ring) in rings.enumerate() {
        let forward = (area(ring) > 0.0) == (k == 0);
        for i in 0..ring.len() {
            let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
            let (a, b) = if forward { (a, b) } else { (b, a) };
            out.push((a, (b - a).normalize(), a.distance(b)));
        }
    }
    out
}

fn check(what: &str, outer: &[Point2], holes: &[Vec<Point2>], speeds: &[f64], roof: &Skeleton) {
    let size = outer
        .iter()
        .map(|p| p.distance(outer[0]))
        .fold(0.0, f64::max);
    let whole = area(outer).abs() - holes.iter().map(|h| area(h).abs()).sum::<f64>();
    let edges = edges(outer, holes);
    assert_eq!(roof.faces.len(), edges.len(), "{what}");
    let fastest = speeds.iter().copied().fold(0.0, f64::max);
    let mut covered = 0.0;
    for ((face, &(a, along, long)), &speed) in roof.faces.iter().zip(&edges).zip(speeds) {
        assert!(face.len() >= 3, "{what}: {face:?}");
        let flat: Vec<Point2> = face.iter().map(|&n| roof.nodes[n].0).collect();
        for &n in face {
            let (p, height) = roof.nodes[n];
            let off = (p - a).dot(along.perp()) - speed * height;
            assert!(off.abs() < 1e-7 * size, "{what}: {p} {height} is {off} off");
            assert!(
                (0.0..=size / fastest * 1e4).contains(&height),
                "{what}: {height}"
            );
        }
        if speed > 0.0 {
            let own = area(&flat);
            assert!(own > 0.0, "{what}: {own}");
            covered += own;
        } else {
            // Upright: along the edge, and up.
            let gable: Vec<Point2> = face
                .iter()
                .map(|&n| Point2::new((roof.nodes[n].0 - a).dot(along), roof.nodes[n].1 * fastest))
                .collect();
            assert!(area(&gable) > 0.0, "{what}: {gable:?}");
            assert!((gable[0].x.min(gable[1].x)).abs() < 1e-9 * size, "{what}");
            assert!(
                (gable[0].x.max(gable[1].x) - long).abs() < 1e-9 * size,
                "{what}"
            );
        }
    }
    assert!(
        (covered - whole).abs() < 1e-7 * whole,
        "{what}: {covered} {whole}"
    );
    let sides: usize = roof.faces.iter().map(Vec::len).sum();
    assert_eq!(sides, edges.len() + 2 * roof.arcs.len(), "{what}");
}

fn draw(what: &str, outer: &[Point2], holes: &[Vec<Point2>], speeds: &[f64]) -> Skeleton {
    let roof = weighted_straight_skeleton(outer, holes, speeds);
    let roof = roof.unwrap_or_else(|e| panic!("{what}: {e}"));
    check(what, outer, holes, speeds, &roof);
    roof
}

/// The nodes above the outline, as (x, y, height) in order.
fn above(roof: &Skeleton) -> Vec<(f64, f64, f64)> {
    let round = |v: f64| (v * 1e9).round() / 1e9 + 0.0;
    let high = roof.nodes.iter().filter(|n| n.1 > 1e-12);
    let mut all: Vec<_> = high
        .map(|(p, h)| (round(p.x), round(p.y), round(*h)))
        .collect();
    all.sort_by(|a, b| a.partial_cmp(b).unwrap());
    all
}

fn rectangle() -> Vec<Point2> {
    points(&[(0.0, 0.0), (10.0, 0.0), (10.0, 8.0), (0.0, 8.0)])
}

fn angle() -> Vec<Point2> {
    points(&[
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 4.0),
        (4.0, 4.0),
        (4.0, 9.0),
        (0.0, 9.0),
    ])
}

#[test]
fn house_roofs_are_those_drawn_by_hand() {
    let house = rectangle();
    let roof = draw("hipped", &house, &[], &[1.0; 4]);
    assert_eq!(above(&roof), [(4.0, 4.0, 4.0), (6.0, 4.0, 4.0)]);
    let slope = 4.0 / 3.0;
    let roof = draw("gables", &house, &[], &[slope, 0.0, slope, 0.0]);
    assert_eq!(above(&roof), [(0.0, 4.0, 3.0), (10.0, 4.0, 3.0)]);
    for side in [0, 2] {
        let face: Vec<Point2> = roof.faces[side].iter().map(|&n| roof.nodes[n].0).collect();
        assert!((area(&face) - 40.0).abs() < 1e-9);
    }
    // A gable is the triangle over its edge.
    assert_eq!(roof.faces[1].len(), 3);
    let roof = draw("one gable", &house, &[], &[1.0, 0.0, 1.0, 1.0]);
    assert_eq!(above(&roof), [(4.0, 4.0, 4.0), (10.0, 4.0, 4.0)]);
    let roof = draw("two pitches", &house, &[], &[1.0, 0.0, 2.0, 0.0]);
    let third = (8.0 / 3.0 * 1e9f64).round() / 1e9;
    assert_eq!(above(&roof), [(0.0, third, third), (10.0, third, third)]);
    // One slope from side to side: a lean-to, upright at its high side.
    let roof = draw("lean-to", &house, &[], &[2.0, 0.0, 0.0, 0.0]);
    assert_eq!(above(&roof), [(0.0, 8.0, 4.0), (10.0, 8.0, 4.0)]);
    let roof = draw("wings", &angle(), &[], &[1.0, 0.0, 1.0, 1.0, 0.0, 1.0]);
    assert_eq!(
        above(&roof),
        [(2.0, 2.0, 2.0), (2.0, 9.0, 2.0), (10.0, 2.0, 2.0)]
    );
    // The valley and the hip, besides both ridges and the rakes of the gables.
    let line = |a: (f64, f64), b: (f64, f64)| {
        roof.arcs.iter().any(|arc| {
            let [p, q] = arc.nodes.map(|n| roof.nodes[n].0);
            p.distance(a.into()) < 1e-9 && q.distance(b.into()) < 1e-9
        })
    };
    assert!(line((4.0, 4.0), (2.0, 2.0)) && line((0.0, 0.0), (2.0, 2.0)));
}

#[test]
fn a_wall_goes_on_into_the_house_from_a_hollow_corner() {
    // The wing's end is a gable, and so is the wall beside the hollow corner: it goes on upright.
    let roof = draw("cross wall", &angle(), &[], &[1.0, 0.0, 1.0, 0.0, 1.0, 1.0]);
    let wall = &roof.faces[3];
    assert!(wall.iter().any(|&n| roof.nodes[n].0.y < 4.0 - 1e-9));
    assert!(wall.iter().all(|&n| (roof.nodes[n].0.x - 4.0).abs() < 1e-9));
}

#[test]
fn all_edges_alike_give_the_straight_skeleton() {
    let yard = vec![points(&[(3.0, 2.5), (6.0, 3.0), (5.0, 5.5)])];
    for (outer, holes) in [(rectangle(), yard), (angle(), Vec::new())] {
        let count = outer.len() + holes.iter().map(Vec::len).sum::<usize>();
        let plain = straight_skeleton(&outer, &holes).unwrap();
        assert_eq!(
            weighted_straight_skeleton(&outer, &holes, &vec![1.0; count]).unwrap(),
            plain
        );
        // Twice as fast is half as high.
        let fast = draw("fast", &outer, &holes, &vec![2.0; count]);
        assert_eq!((&fast.arcs, &fast.faces), (&plain.arcs, &plain.faces));
        for (a, b) in fast.nodes.iter().zip(&plain.nodes) {
            assert_eq!((a.0, 2.0 * a.1), *b);
        }
    }
}

struct Numbers(u64);

impl Numbers {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 40) as f64 / 16_777_216.0
    }

    /// Now and then none.
    fn speed(&mut self, still: f64) -> f64 {
        if self.unit() < still {
            0.0
        } else {
            0.3 + 2.0 * self.unit()
        }
    }

    fn star(&mut self, count: usize, least: f64) -> Vec<Point2> {
        let turn = std::f64::consts::TAU / count as f64;
        (0..count)
            .map(|k| {
                Vec2::from_angle((k as f64 + 0.7 * self.unit()) * turn)
                    * 5.0
                    * (least + self.unit())
            })
            .collect()
    }
}

/// Over a convex outline the roof is the lowest of the planes, whatever the speeds.
#[test]
fn a_convex_outline_is_covered_by_its_lowest_planes() {
    let mut numbers = Numbers(572);
    let mut gables = 0;
    for case in 0..300 {
        // Corners on a circle, in order.
        let count = 3 + (numbers.unit() * 8.0) as usize;
        let turn = std::f64::consts::TAU / count as f64;
        let ring: Vec<Point2> = (0..count)
            .map(|k| Vec2::from_angle((k as f64 + 0.8 * numbers.unit()) * turn) * 5.0)
            .collect();
        let mut speeds: Vec<f64> = ring.iter().map(|_| numbers.speed(0.2)).collect();
        speeds[0] = speeds[0].max(0.4);
        gables += speeds.iter().filter(|s| **s == 0.0).count();
        let roof = draw(&format!("round {case}"), &ring, &[], &speeds);
        let edges = edges(&ring, &[]);
        for (p, height) in &roof.nodes {
            let planes = edges.iter().zip(&speeds).filter(|(_, s)| **s > 0.0);
            let lowest = planes
                .map(|((a, along, _), s)| (*p - *a).dot(along.perp()) / s)
                .fold(f64::INFINITY, f64::min);
            // The corner between two gables starts at the foot of the wall.
            let foot = *height == 0.0 && *height <= lowest + 1e-9;
            assert!(
                foot || (lowest - height).abs() < 1e-7,
                "{case}: {p} {height} {lowest}"
            );
        }
    }
    assert!(gables > 200);
}

#[test]
fn random_outlines_get_roofs_or_a_reason() {
    let mut numbers = Numbers(5720);
    let mut told = [0; 5];
    let mut tell = |what: &str, ring: &[Point2], holes: &[Vec<Point2>], speeds: &[f64]| {
        let k = match weighted_straight_skeleton(ring, holes, speeds) {
            Ok(roof) => {
                check(what, ring, holes, speeds, &roof);
                0
            }
            Err(SkeletonError::Unlike { edges: [a, b] }) => {
                let all = edges(ring, holes);
                assert!(all[a].1.perp_dot(all[b].1).abs() < 1e-9, "{what}");
                assert!(speeds[a] != speeds[b], "{what}");
                1
            }
            Err(SkeletonError::Divided { .. }) => 2,
            Err(SkeletonError::Open { edge }) => {
                assert_eq!(speeds[edge], 0.0, "{what}");
                3
            }
            Err(SkeletonError::Undecided) => 4,
            Err(e) => panic!("{what}: {e}"),
        };
        told[k] += 1;
    };
    for case in 0..600 {
        let count = 5 + (numbers.unit() * 20.0) as usize;
        let ring = numbers.star(count, 0.4);
        let still = if case % 2 == 0 { 0.0 } else { 0.15 };
        let mut speeds: Vec<f64> = ring.iter().map(|_| numbers.speed(still)).collect();
        speeds[0] = speeds[0].max(0.4);
        tell(&format!("star {case}"), &ring, &[], &speeds);
    }
    // Footprints on a grid, with pitches out of three and gables.
    for case in 0..600 {
        let wide = 2 + (numbers.unit() * 4.0) as i32;
        let mut ring = Vec::new();
        for (from, to, sign) in [(0, wide, -1.0), (wide, 0, 1.0)] {
            let mut x = from;
            while x != to {
                let next = x + (to - from).signum();
                let y = f64::from(1 + (numbers.unit() * 4.0) as i32) * sign;
                for at in [x, next] {
                    let p = Point2::new(2.0 * f64::from(at), y);
                    if ring.last() != Some(&p) {
                        ring.push(p);
                    }
                }
                x = next;
            }
        }
        // Corners on a side would ask for unlike speeds on one line.
        let corners: Vec<Point2> = (0..ring.len())
            .filter(|&k| {
                let (a, b, c) = (
                    ring[(k + ring.len() - 1) % ring.len()],
                    ring[k],
                    ring[(k + 1) % ring.len()],
                );
                (b - a).perp_dot(c - b) != 0.0
            })
            .map(|k| ring[k])
            .collect();
        let speeds: Vec<f64> = corners
            .iter()
            .map(|_| [1.0, 1.0, 1.0, 0.5, 2.0, 0.0][(numbers.unit() * 6.0) as usize])
            .collect();
        if speeds.iter().any(|s| *s > 0.0) {
            tell(&format!("steps {case}"), &corners, &[], &speeds);
            // Turned and far out it is the same roof, or the same reason.
            let by = Vec2::from_angle(0.7 * f64::from(case));
            let away = |p: &Point2| by.rotate(*p) + Vec2::new(3.0e3, -2.0e3);
            let other: Vec<Point2> = corners.iter().map(away).collect();
            let top = |ring: &[Point2]| -> Result<f64, SkeletonError> {
                let roof = weighted_straight_skeleton(ring, &[], &speeds)?;
                Ok(roof.nodes.iter().map(|n| n.1).fold(0.0, f64::max))
            };
            match (top(&corners), top(&other)) {
                (Ok(a), Ok(b)) => assert!((a - b).abs() < 1e-7, "steps {case}: {a} {b}"),
                (a, b) => assert_eq!(a, b, "steps {case}"),
            }
        }
    }
    println!("{told:?}");
    assert!(told[0] > 900, "{told:?}");
    assert!(told[4] < 12, "{told:?}");
}

#[test]
fn courtyards_have_pitches_too() {
    let outer = points(&[(0.0, 0.0), (12.0, 0.0), (12.0, 10.0), (0.0, 10.0)]);
    let yard = points(&[(3.0, 3.0), (9.0, 3.0), (9.0, 7.0), (3.0, 7.0)]);
    let speeds = [1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
    // The ridge lies where both planes are one high: 1 from the street, 2 from the yard.
    for turned in [false, true] {
        let mut yard = yard.clone();
        if turned {
            yard.reverse();
        }
        let roof = draw("yard", &outer, &[yard], &speeds);
        assert!(above(&roof).iter().all(|n| (n.2 - 1.0).abs() < 1e-9));
    }
}

#[test]
fn speeds_that_mean_nothing_are_refused() {
    let house = rectangle();
    let refused = |speeds: &[f64]| weighted_straight_skeleton(&house, &[], speeds).unwrap_err();
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            refused(&[1.0, 1.0, bad, 1.0]),
            SkeletonError::InvalidSpeed { edge: 2 }
        );
    }
    assert_eq!(refused(&[1.0; 3]), SkeletonError::InvalidSpeed { edge: 3 });
    assert_eq!(refused(&[1.0; 5]), SkeletonError::InvalidSpeed { edge: 4 });
    assert_eq!(refused(&[0.0; 4]), SkeletonError::Still);
    // A corner on a side between unlike speeds; with like ones it is none.
    let side = points(&[(0.0, 0.0), (5.0, 0.0), (10.0, 0.0), (10.0, 6.0), (0.0, 6.0)]);
    let speeds = |b| [1.0, b, 1.0, 1.0, 1.0];
    assert_eq!(
        weighted_straight_skeleton(&side, &[], &speeds(2.0)).unwrap_err(),
        SkeletonError::Unlike { edges: [0, 1] }
    );
    draw("side", &side, &[], &speeds(1.0));
    // The polygon itself is judged as for all edges alike.
    let flat = points(&[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]);
    assert_eq!(
        weighted_straight_skeleton(&flat, &[], &[1.0; 3]).unwrap_err(),
        SkeletonError::InvalidRing { ring: 0 }
    );
}

#[test]
fn what_no_single_faces_cover_is_refused() {
    // A tooth's tip moves on between two gables till they meet; the rest stands still.
    let tooth = points(&[
        (0.0, 0.0),
        (4.0, 0.0),
        (4.5, 2.0),
        (5.5, 2.0),
        (6.0, 0.0),
        (10.0, 0.0),
        (10.0, 10.0),
        (0.0, 10.0),
    ]);
    let mut speeds = [0.0; 8];
    speeds[2] = 1.0;
    let e = weighted_straight_skeleton(&tooth, &[], &speeds).unwrap_err();
    assert!(
        matches!(e, SkeletonError::Open { edge } if edge != 2),
        "{e}"
    );
    // One slope goes round a yard with upright walls and is one again behind it.
    let house = points(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
    let yard = points(&[(4.0, 3.0), (6.0, 3.0), (5.0, 5.0)]);
    let mut speeds = [0.0; 7];
    speeds[0] = 1.0;
    assert_eq!(
        weighted_straight_skeleton(&house, &[yard], &speeds).unwrap_err(),
        SkeletonError::Divided { edge: 0 }
    );
}
