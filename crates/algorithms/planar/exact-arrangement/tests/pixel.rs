//! Snap rounding to pixels, against its three promises, held in whole numbers.

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Point2, Tolerance};
use axiolid_exact_arrangement::{snap_to_pixels, PairBudget, PixelSnapped};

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

fn snapped(segments: &[[Point2; 2]], pixel: f64) -> PixelSnapped {
    let options = ExecutionOptions::new(Tolerance::METRE);
    let mut budget = PairBudget::new(10_000_000, "pairs");
    snap_to_pixels(segments, pixel, &mut budget, &options).expect("within the budget")
}

type At = [i64; 2];

fn turn(a: At, b: At, c: At) -> i64 {
    ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).signum()
}

/// Whether `p`, on the line of `a b`, lies strictly inside it.
fn inside(a: At, b: At, p: At) -> bool {
    turn(a, b, p) == 0 && (p != a && p != b) && {
        let dot = (p[0] - a[0]) * (p[0] - b[0]) + (p[1] - a[1]) * (p[1] - b[1]);
        dot < 0
    }
}

/// Random segments on quarters of a pixel, so that everything is exact, and ties, ends inside other
/// segments and crossings on pixels' sides are common.
#[test]
fn random_segments_keep_all_three_promises() {
    let mut rng = Lcg(0x135);
    let (mut bent, mut merged) = (0, 0);
    for case in 0..400 {
        let size = [12, 30, 60][case % 3];
        let count = 3 + rng.below(12) as usize;
        let segments: Vec<[Point2; 2]> = (0..count)
            .map(|_| {
                [(); 2].map(|()| {
                    Point2::new(
                        rng.below(size) as f64 / 4.0 - 2.0,
                        rng.below(size) as f64 / 4.0,
                    )
                })
            })
            .collect();
        let found = snapped(&segments, 1.0);
        let edges: Vec<[At; 2]> = found
            .polylines
            .iter()
            .flat_map(|line| line.windows(2).map(|w| [w[0], w[1]]))
            .collect();
        // Ends in the pixel that holds them, its left and bottom side with it.
        for (line, segment) in found.polylines.iter().zip(&segments) {
            for (at, end) in [(line[0], segment[0]), (line[line.len() - 1], segment[1])] {
                let held = |k: i64, x: f64| k as f64 - 0.5 <= x && x < k as f64 + 0.5;
                assert!(held(at[0], end.x) && held(at[1], end.y), "{at:?} {end}");
            }
            // Within half a pixel of the segment: each vertex's pixel meets it, and the pixels
            // about two in turn hold the stretch between, as a box about both is convex.
            let [a, b] = segment;
            for at in line {
                let centre = Point2::new(at[0] as f64, at[1] as f64);
                let ab = *b - *a;
                let t = if ab == Point2::ZERO {
                    0.0
                } else {
                    // The nearest by the greater of the two coordinates, found by trying all.
                    (0..=4000)
                        .map(|k| f64::from(k) / 4000.0)
                        .min_by(|s, t| {
                            let off = |t: &f64| (*a + ab * *t - centre).abs().max_element();
                            off(s).total_cmp(&off(t))
                        })
                        .unwrap()
                };
                let off = (*a + ab * t - centre).abs().max_element();
                assert!(off <= 0.5 + 0.01, "{at:?} is {off} from {a}-{b}");
            }
            bent += usize::from(line.len() > 2);
        }
        // They meet only in vertices of both.
        for (i, &[a, b]) in edges.iter().enumerate() {
            for &[c, d] in &edges[i + 1..] {
                for (p, [x, y]) in [(a, [c, d]), (b, [c, d]), (c, [a, b]), (d, [a, b])] {
                    assert!(!inside(x, y, p), "{case}: {p:?} inside {x:?}-{y:?}");
                }
                let cross = turn(a, b, c) * turn(a, b, d) < 0 && turn(c, d, a) * turn(c, d, b) < 0;
                assert!(!cross, "{case}: {a:?}-{b:?} crosses {c:?}-{d:?}");
                merged += usize::from([a, b] == [c, d] || [a, b] == [d, c]);
            }
        }
        // A crossing is a hot pixel of both polylines.
        for (i, line) in found.polylines.iter().enumerate() {
            for (j, other) in found.polylines.iter().enumerate().skip(i + 1) {
                let [[a, b], [c, d]] = [segments[i], segments[j]];
                let side = |p: Point2, q: Point2, r: Point2| (q - p).perp_dot(r - p);
                let across =
                    side(a, b, c) * side(a, b, d) < 0.0 && side(c, d, a) * side(c, d, b) < 0.0;
                if across {
                    assert!(line.iter().any(|p| other.contains(p)), "{case}: {i} {j}");
                }
            }
        }
        assert!(found.hot.windows(2).all(|w| w[0] < w[1]));
    }
    assert!(bent > 500 && merged > 100, "{bent} {merged}");
}

/// The pixels are multiples of the size, whatever that is, and the scene's scale is no matter.
#[test]
fn the_size_scales_the_answer() {
    let mut rng = Lcg(0x136);
    let segments: Vec<[Point2; 2]> = (0..20)
        .map(|_| [(); 2].map(|()| Point2::new(rng.below(900) as f64, rng.below(900) as f64) / 8.0))
        .collect();
    let whole = snapped(&segments, 4.0);
    for scale in [2f64.powi(-60), 2f64.powi(70)] {
        let scaled: Vec<[Point2; 2]> = segments.iter().map(|s| s.map(|p| p * scale)).collect();
        assert_eq!(snapped(&scaled, 4.0 * scale), whole);
    }
    // A tenth is no binary number: its multiples are, exactly, where a pixel's side lies.
    let tenth = snapped(&[[Point2::new(0.05, 0.0), Point2::new(0.25, 0.0)]], 0.1);
    let at = |x: f64| {
        // `x` is at or past `(k - 1/2)` times the number nearest a tenth.
        (0..5)
            .rev()
            .find(|&k| 2.0 * x >= (2.0 * k as f64 - 1.0) * 0.1)
            .unwrap()
    };
    assert_eq!(tenth.polylines[0].first(), Some(&[at(0.05), 0]));
}

#[test]
fn what_cannot_be_rounded_is_refused() {
    let options = ExecutionOptions::new(Tolerance::METRE);
    let one = [[Point2::ZERO, Point2::ONE]];
    let mut budget = PairBudget::new(100, "pairs");
    for pixel in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let refused = snap_to_pixels(&one, pixel, &mut budget, &options);
        assert!(
            matches!(refused, Err(GeomError::InvalidInput(_))),
            "{pixel}"
        );
    }
    for bad in [Point2::new(f64::NAN, 0.0), Point2::new(0.0, 1e18)] {
        let refused = snap_to_pixels(&[[Point2::ZERO, bad]], 1.0, &mut budget, &options);
        assert!(matches!(refused, Err(GeomError::InvalidInput(_))), "{bad}");
    }
    let mut none = PairBudget::new(0, "pairs");
    let cross = [one[0], [Point2::X, Point2::Y]];
    let refused = snap_to_pixels(&cross, 1.0, &mut none, &options);
    assert!(matches!(refused, Err(GeomError::BudgetExceeded { .. })));
    let mut budget = PairBudget::new(100, "pairs");
    let dot = snap_to_pixels(&[[Point2::ONE; 2]], 1.0, &mut budget, &options).unwrap();
    assert_eq!((dot.polylines, dot.hot), (vec![vec![[1, 1]]], vec![[1, 1]]));
}
