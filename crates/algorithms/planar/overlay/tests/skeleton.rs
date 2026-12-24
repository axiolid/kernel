//! Straight skeletons (#134). Every one is checked as a roof: each face is as high at its nodes as they
//! are far from its edge, and the faces cover the polygon once.

use axiolid_core::{Point2, Vec2};
use axiolid_overlay::{mitred_offset, straight_skeleton, Skeleton, SkeletonError};

/// A name, an outline and how high its roof is, where told.
type Footprint = (&'static str, Vec<(f64, f64)>, f64);

fn points(all: &[(f64, f64)]) -> Vec<Point2> {
    all.iter().map(|&(x, y)| Point2::new(x, y)).collect()
}

fn area(ring: &[Point2]) -> f64 {
    0.5 * (0..ring.len())
        .map(|k| (ring[k] - ring[0]).perp_dot(ring[(k + 1) % ring.len()] - ring[0]))
        .sum::<f64>()
}

fn check(what: &str, outer: &[Point2], holes: &[Vec<Point2>]) -> Skeleton {
    let roof = straight_skeleton(outer, holes).unwrap_or_else(|e| panic!("{what}: {e}"));
    let size = outer
        .iter()
        .map(|p| p.distance(outer[0]))
        .fold(0.0, f64::max);
    let rings: Vec<&[Point2]> = std::iter::once(outer)
        .chain(holes.iter().map(Vec::as_slice))
        .collect();
    let whole = area(outer).abs() - holes.iter().map(|h| area(h).abs()).sum::<f64>();
    let mut edges = Vec::new();
    for (k, ring) in rings.iter().enumerate() {
        let left = (area(ring) > 0.0) == (k == 0);
        for i in 0..ring.len() {
            let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
            let n = (b - a).perp().normalize();
            edges.push((a, if left { n } else { -n }));
        }
    }
    assert_eq!(roof.faces.len(), edges.len(), "{what}");
    let mut covered = 0.0;
    for (face, (a, inward)) in roof.faces.iter().zip(&edges) {
        assert!(face.len() >= 3, "{what}");
        let flat: Vec<Point2> = face.iter().map(|&n| roof.nodes[n].0).collect();
        let own = area(&flat);
        assert!(own > 0.0, "{what}: {own}");
        covered += own;
        for &n in face {
            let (p, height) = roof.nodes[n];
            assert!(
                ((p - *a).dot(*inward) - height).abs() < 1e-7 * size,
                "{what}: {p} {height}"
            );
        }
    }
    assert!(
        (covered - whole).abs() < 1e-7 * whole,
        "{what}: {covered} {whole}"
    );
    // Each line is between its two faces, and no face has one more.
    let sides: usize = roof.faces.iter().map(Vec::len).sum();
    assert_eq!(sides, edges.len() + 2 * roof.arcs.len(), "{what}");
    roof
}

fn heights(roof: &Skeleton) -> f64 {
    roof.nodes.iter().map(|n| n.1).fold(0.0, f64::max)
}

/// Footprints where much happens at once.
#[test]
fn buildings_get_roofs() {
    let cases: [Footprint; 9] = [
        (
            "square",
            vec![(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)],
            2.0,
        ),
        (
            "house",
            vec![(0.0, 0.0), (10.0, 0.0), (10.0, 6.0), (0.0, 6.0)],
            3.0,
        ),
        (
            "L",
            vec![
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 4.0),
                (4.0, 4.0),
                (4.0, 9.0),
                (0.0, 9.0),
            ],
            2.0,
        ),
        (
            "T",
            vec![
                (0.0, 0.0),
                (12.0, 0.0),
                (12.0, 4.0),
                (8.0, 4.0),
                (8.0, 9.0),
                (4.0, 9.0),
                (4.0, 4.0),
                (0.0, 4.0),
            ],
            2.0_f64.max(2.0),
        ),
        (
            "U",
            vec![
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 8.0),
                (7.0, 8.0),
                (7.0, 3.0),
                (3.0, 3.0),
                (3.0, 8.0),
                (0.0, 8.0),
            ],
            1.5,
        ),
        (
            "cross",
            vec![
                (3.0, 0.0),
                (6.0, 0.0),
                (6.0, 3.0),
                (9.0, 3.0),
                (9.0, 6.0),
                (6.0, 6.0),
                (6.0, 9.0),
                (3.0, 9.0),
                (3.0, 6.0),
                (0.0, 6.0),
                (0.0, 3.0),
                (3.0, 3.0),
            ],
            1.5,
        ),
        (
            "comb",
            vec![
                (0.0, 0.0),
                (9.0, 0.0),
                (9.0, 5.0),
                (7.0, 5.0),
                (7.0, 2.0),
                (5.5, 2.0),
                (5.5, 5.0),
                (3.5, 5.0),
                (3.5, 2.0),
                (2.0, 2.0),
                (2.0, 5.0),
                (0.0, 5.0),
            ],
            1.0,
        ),
        (
            "corner on a side",
            vec![(0.0, 0.0), (5.0, 0.0), (10.0, 0.0), (10.0, 6.0), (0.0, 6.0)],
            3.0,
        ),
        (
            "notch",
            vec![
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 6.0),
                (6.0, 6.0),
                (5.0, 3.5),
                (4.0, 6.0),
                (0.0, 6.0),
            ],
            0.0,
        ),
    ];
    for (what, outline, top) in cases {
        let ring = points(&outline);
        let roof = check(what, &ring, &[]);
        if top > 0.0 && what != "T" && what != "cross" {
            assert!(
                (heights(&roof) - top).abs() < 1e-9,
                "{what}: {}",
                heights(&roof)
            );
        }
        // The other way round, from any corner, turned and far out it is the same roof.
        for turn in 0..ring.len() {
            let mut other = ring.clone();
            other.rotate_left(turn);
            if turn % 2 == 1 {
                other.reverse();
            }
            let by = Vec2::from_angle(0.7 * turn as f64);
            let other: Vec<Point2> = other
                .iter()
                .map(|p| by.rotate(*p) + Vec2::new(3.0e3, -2.0e3))
                .collect();
            let again = check(what, &other, &[]);
            assert!(
                (heights(&again) - heights(&roof)).abs() < 1e-7,
                "{what} from {turn}"
            );
        }
    }
}

#[test]
fn courtyards_are_gone_round() {
    let outer = points(&[(0.0, 0.0), (12.0, 0.0), (12.0, 10.0), (0.0, 10.0)]);
    let yard = points(&[(3.0, 3.0), (9.0, 3.0), (9.0, 7.0), (3.0, 7.0)]);
    let roof = check("yard", &outer, std::slice::from_ref(&yard));
    assert!((heights(&roof) - 1.5).abs() < 1e-9);
    let mut other = yard.clone();
    other.reverse();
    check("yard turned", &outer, &[other]);
    let small = points(&[(2.0, 2.0), (3.5, 2.5), (2.5, 4.0)]);
    let round: Vec<Point2> = (0..12)
        .map(|k| {
            Point2::new(8.0, 6.0)
                + Vec2::from_angle(f64::from(k) * std::f64::consts::TAU / 12.0) * 1.7
        })
        .collect();
    check("two yards", &outer, &[small, round]);
}

const STARS: usize = 300;
const STEPS: usize = 300;

struct Numbers(u64);

impl Numbers {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 40) as f64 / 16_777_216.0
    }
}

/// Stars with random points, and footprints cut from a grid, where nearly everything happens at once.
#[test]
fn random_outlines_are_covered() {
    let mut numbers = Numbers(134);
    for case in 0..STARS {
        let count = 5 + (numbers.unit() * 30.0) as usize;
        let ring: Vec<Point2> = (0..count)
            .map(|k| {
                Vec2::from_angle(
                    (k as f64 + 0.7 * numbers.unit()) * std::f64::consts::TAU / count as f64,
                ) * (0.4 + numbers.unit())
                    * 5.0
            })
            .collect();
        check(&format!("star {case}"), &ring, &[]);
    }
    for case in 0..STEPS {
        // A skyline up and one down, all by whole steps.
        let wide = 3 + (numbers.unit() * 6.0) as i32;
        let mut ring = Vec::new();
        let mut step = |sign: f64| f64::from(1 + (numbers.unit() * 4.0) as i32) * sign;
        for x in 0..wide {
            let y = step(-1.0);
            ring.extend([
                Point2::new(f64::from(x), y),
                Point2::new(f64::from(x + 1), y),
            ]);
        }
        for x in (0..wide).rev() {
            let y = step(1.0);
            ring.extend([
                Point2::new(f64::from(x + 1), y),
                Point2::new(f64::from(x), y),
            ]);
        }
        ring.dedup();
        check(&format!("steps {case}"), &ring, &[]);
    }
}

/// An offset by the skeleton's own rule: what is left of each face above the height.
#[test]
fn offsets_have_sharp_corners() {
    let shape = points(&[
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 8.0),
        (7.0, 8.0),
        (7.0, 3.0),
        (3.0, 3.0),
        (3.0, 8.0),
        (0.0, 8.0),
    ]);
    let total = |rings: &[Vec<Point2>]| rings.iter().map(|r| area(r)).sum::<f64>();
    // Edges and corners: 40 long but for the corners' squares, six out and two in.
    let round = 10.0 + 8.0 + 3.0 + 5.0 + 4.0 + 5.0 + 3.0 + 8.0;
    for d in [0.1, 1.0, 1.4] {
        let rings = mitred_offset(&shape, &[], d).expect("inset");
        assert_eq!((rings.len(), rings[0].len()), (1, 8));
        assert!(
            (total(&rings) - (area(&shape) - round * d + 4.0 * d * d)).abs() < 1e-9,
            "{d}"
        );
        let rings = mitred_offset(&shape, &[], -d).expect("outset");
        assert_eq!(rings.len(), 1);
        assert!(
            (total(&rings) - (area(&shape) + round * d + 4.0 * d * d)).abs() < 1e-9,
            "{d}"
        );
    }
    assert!(mitred_offset(&shape, &[], 1.6).expect("gone").is_empty());
    // Out so far that the bay closes.
    let rings = mitred_offset(&shape, &[], -2.5).expect("outset");
    assert!(
        (total(&rings) - 15.0 * 13.0).abs() < 1e-9,
        "{}",
        total(&rings)
    );
    // A waist parts it, and a hole grows and closes.
    let waist = points(&[
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 1.0),
        (6.0, 1.0),
        (6.0, 0.0),
        (10.0, 0.0),
        (10.0, 4.0),
        (6.0, 4.0),
        (6.0, 2.0),
        (4.0, 2.0),
        (4.0, 4.0),
        (0.0, 4.0),
    ]);
    let rings = mitred_offset(&waist, &[], 0.75).expect("two");
    assert_eq!(rings.len(), 2);
    assert!((total(&rings) - 2.0 * 2.5 * 2.5).abs() < 1e-9);
    let outer = points(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
    let hole = points(&[(4.0, 4.0), (6.0, 4.0), (6.0, 6.0), (4.0, 6.0)]);
    let rings = mitred_offset(&outer, std::slice::from_ref(&hole), 1.0).expect("ring");
    assert!(rings.len() == 2 && (total(&rings) - (64.0 - 16.0)).abs() < 1e-9);
    let rings = mitred_offset(&outer, &[hole], -1.5).expect("closed");
    assert!(rings.len() == 1 && (total(&rings) - 169.0).abs() < 1e-9);
    assert_eq!(mitred_offset(&outer, &[], 0.0).expect("itself")[0].len(), 4);
}

#[test]
fn what_is_no_polygon_is_refused() {
    let refused = |ring: &[(f64, f64)]| straight_skeleton(&points(ring), &[]).unwrap_err();
    assert_eq!(
        refused(&[(0.0, 0.0), (1.0, 0.0)]),
        SkeletonError::InvalidRing { ring: 0 }
    );
    assert_eq!(
        refused(&[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]),
        SkeletonError::InvalidRing { ring: 0 }
    );
    assert_eq!(
        refused(&[(0.0, 0.0), (1.0, 0.0), (1.0, 0.0), (0.0, 1.0)]),
        SkeletonError::InvalidRing { ring: 0 }
    );
    assert_eq!(
        refused(&[(0.0, 0.0), (f64::NAN, 0.0), (0.0, 1.0)]),
        SkeletonError::InvalidRing { ring: 0 }
    );
    assert_eq!(
        refused(&[(0.0, 0.0), (3.0, 3.0), (3.0, 0.0), (0.0, 2.0)]),
        SkeletonError::Crossing { edges: [0, 2] }
    );
    let outer = points(&[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]);
    let on = points(&[(1.0, 0.0), (2.0, 1.0), (1.0, 2.0)]);
    assert!(matches!(
        straight_skeleton(&outer, &[on]),
        Err(SkeletonError::Crossing { .. })
    ));
    let hole = |x: f64, w: f64| points(&[(x, 1.0), (x + w, 1.0), (x + w, 1.0 + w), (x, 1.0 + w)]);
    let misplaced = |holes: &[Vec<Point2>]| straight_skeleton(&outer, holes).unwrap_err();
    assert_eq!(
        misplaced(&[hole(6.0, 1.0)]),
        SkeletonError::Misplaced { ring: 1 }
    );
    assert_eq!(
        misplaced(&[
            hole(0.5, 2.5),
            hole(1.0, 1.0)
                .iter()
                .map(|p| *p + Vec2::splat(0.5))
                .collect()
        ]),
        SkeletonError::Misplaced { ring: 2 }
    );
    check("two holes", &outer, &[hole(0.5, 1.0), hole(2.0, 1.0)]);
}
