//! Polylines simplified beside each other and beside rings.

use axiolid_core::{Point2, Scalar};
use axiolid_guarantees::Sign;
use axiolid_predicates::orient2d;
use axiolid_triangulate::{simplify_chains, simplify_rings, Chain, SimplifyError};

struct Lcg(u64);

impl Lcg {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn edges(chain: &Chain) -> Vec<[u32; 2]> {
    let n = chain.points.len();
    let count = if chain.closed { n } else { n - 1 };
    (0..count)
        .map(|k| [chain.points[k], chain.points[(k + 1) % n]])
        .collect()
}

fn crosses(p: &[Point2], a: [u32; 2], b: [u32; 2]) -> bool {
    let at = |i: u32| p[i as usize];
    let turn = |x: u32, y: u32, z: u32| orient2d(at(x), at(y), at(z)).sign().expect("decided");
    let apart = |s: Sign, t: Sign| s != Sign::Zero && t != Sign::Zero && s != t;
    apart(turn(a[0], a[1], b[0]), turn(a[0], a[1], b[1]))
        && apart(turn(b[0], b[1], a[0]), turn(b[0], b[1], a[1]))
}

fn off(p: &[Point2], q: Point2, chain: &Chain) -> Scalar {
    let one = |[a, b]: [u32; 2]| {
        let (a, b) = (p[a as usize], p[b as usize]);
        let t = ((q - a).dot(b - a) / (b - a).length_squared()).clamp(0.0, 1.0);
        q.distance(a + (b - a) * t)
    };
    edges(chain)
        .into_iter()
        .map(one)
        .fold(Scalar::INFINITY, Scalar::min)
}

/// Contour lines a little apart, which a line simplified by itself would run into its neighbours, with
/// a loop among them and two that share an end.
fn contours(rng: &mut Lcg) -> (Vec<Point2>, Vec<Chain>) {
    let (mut points, mut chains) = (Vec::new(), Vec::new());
    let count = 60u32;
    let phase = rng.unit() * 6.0;
    for level in 0..8u32 {
        let first = points.len() as u32;
        for k in 0..count {
            let x = f64::from(k) / 10.0;
            let wave = (x * 2.0 + phase).sin() + 0.02 * rng.unit();
            points.push(Point2::new(x, wave + 0.05 * f64::from(level)));
        }
        chains.push(Chain::line((first..first + count).collect()));
    }
    // From the end of the last one down past them all, and a loop above.
    let first = points.len() as u32;
    points.extend((1..20).map(|k| Point2::new(5.9 + 0.1 * rng.unit(), 3.0 + f64::from(k))));
    let mut down = vec![count * 8 - 1];
    down.extend(first..first + 19);
    chains.push(Chain::line(down));
    let first = points.len() as u32;
    points.extend((0..40).map(|k| {
        let (s, c) = (std::f64::consts::TAU * f64::from(k) / 40.0).sin_cos();
        Point2::new(2.0 + c, 5.0 + s)
    }));
    chains.push(Chain::ring((first..first + 40).collect()));
    (points, chains)
}

#[test]
fn contours_stay_apart_and_near() {
    let mut rng = Lcg(0x135);
    for tolerance in [0.01, 0.1, 0.5, 5.0] {
        for _ in 0..6 {
            let (points, given) = contours(&mut rng);
            let mut chains = given.clone();
            let left = simplify_chains(&points, &mut chains, tolerance, 0).unwrap();
            assert_eq!(left, chains.iter().map(|c| c.points.len()).sum::<usize>());
            assert!(left < given.iter().map(|c| c.points.len()).sum());
            let all: Vec<[u32; 2]> = chains.iter().flat_map(edges).collect();
            for (i, &a) in all.iter().enumerate() {
                assert!(
                    all[..i].iter().all(|&b| !crosses(&points, a, b)),
                    "{tolerance}: {a:?}"
                );
            }
            for (old, new) in given.iter().zip(&chains) {
                if !old.closed {
                    let ends = |c: &Chain| (c.points[0], c.points[c.points.len() - 1]);
                    assert_eq!(ends(old), ends(new));
                }
                assert!(new.points.len() >= if old.closed { 3 } else { 2 });
                for &p in &old.points {
                    assert!(off(&points, points[p as usize], new) <= tolerance);
                }
                for [a, b] in edges(new) {
                    for t in [0.25, 0.5, 0.75] {
                        let q = points[a as usize].lerp(points[b as usize], t);
                        assert!(off(&points, q, old) <= tolerance);
                    }
                }
            }
        }
    }
}

#[test]
fn a_count_is_met_by_the_points_that_say_least() {
    let mut rng = Lcg(0x10);
    let (points, given) = contours(&mut rng);
    let total: usize = given.iter().map(|c| c.points.len()).sum();
    let mut before = Scalar::INFINITY;
    for fewest in [150, 200, 300, 400] {
        let mut chains = given.clone();
        assert_eq!(
            simplify_chains(&points, &mut chains, 100.0, fewest),
            Ok(fewest)
        );
        let worst = given
            .iter()
            .zip(&chains)
            .flat_map(|(old, new)| {
                old.points
                    .iter()
                    .map(|&p| off(&points, points[p as usize], new))
            })
            .fold(0.0, Scalar::max);
        assert!(worst < before, "{fewest}: {worst} {before}");
        before = worst;
    }
    // Beside each other they cannot all go to their ends.
    let mut packed = given.clone();
    let left = simplify_chains(&points, &mut packed, 100.0, 20).unwrap();
    assert!(left > 20 && left < 150, "{left}");
    let mut all = given.clone();
    assert_eq!(simplify_chains(&points, &mut all, 100.0, total), Ok(total));
    assert_eq!(all, given);
}

#[test]
fn rings_are_as_they_were_and_refusals_change_nothing() {
    let mut rng = Lcg(0x20);
    let (points, given) = contours(&mut rng);
    let ring = given[given.len() - 1].clone();
    let mut alone = vec![ring.points.clone()];
    simplify_rings(&points, &mut alone, 0.05).unwrap();
    let mut chain = [ring.clone()];
    simplify_chains(&points, &mut chain, 0.05, 0).unwrap();
    assert_eq!(chain[0].points, alone[0]);
    let mut kept = [ring.clone(), Chain::line(vec![0, 9999])];
    assert_eq!(
        simplify_chains(&points, &mut kept, 0.05, 0),
        Err(SimplifyError::PointOutOfRange { index: 9999 })
    );
    assert_eq!(kept[0], ring);
    // Lines of two points, one, and none stay what they are.
    let mut short = [
        Chain::line(vec![3, 9]),
        Chain::line(vec![4]),
        Chain::line(vec![]),
    ];
    assert_eq!(simplify_chains(&points, &mut short, 9.0, 0), Ok(3));
    assert_eq!(short[0].points, [3, 9]);
}
