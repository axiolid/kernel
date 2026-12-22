//! Wall-clock time of validating a large ring, and of booleans on regions
//! built from one, against corner count (#341).
//!
//! The ring is a floor of 40 m by 30 m whose two long walls carry teeth
//! 0.5 mm deep, as overlay output along tessellated bodies does: valid,
//! with most edges near collinear neighbours. Cases:
//!
//! - `new`: `Region::new` of the floor, which validates its ring.
//! - `holes`: `Region::new` of the floor with 200 holes, which also checks
//!   that the holes lie inside the floor and apart (#448).
//! - `overlay`: `overlay` of the floor's polygon with a 1 m square inside
//!   it (`Difference`), which validates both operands every call.
//! - `region`: `Region::difference` of the floor region and the square's,
//!   five times in a row on each result, as a disc search subtracts one
//!   obstacle after another. Validated regions are not validated again.
//!
//! - `corridor`, `bays`: `Region::new` of `k` rectangles standing on one long
//!   edge, as rooms stand on a corridor (`k` polygons share the corridor's
//!   top edge), and of one rectangle with `k` holes standing on its bottom
//!   edge (#448). Both share one long edge with `k` others.
//!   `RING_VALIDATION_SHARED` sets the `k` (default 1000,4000).
//! - `combs`: `Region::difference` of a square and two strips along opposite
//!   walls, each with about `k` tooth tips standing exactly on the wall
//!   (#512). The last column is a hash of the result's coordinates.
//!
//! Before #341 a ring's validation compared every pair of its edges: at
//! 50,000 corners about 4 s per validation, at 100,000 about 16 s.
//!
//! Each figure is the median of `RUNS` timed runs
//! (`RING_VALIDATION_RUNS` overrides the count). Set
//! `RING_VALIDATION_CORNERS` (for example `50000`) to run other sizes.
//!
//! ```bash
//! cargo bench -p axiolid-overlay --bench ring_validation
//! ```

use std::hint::black_box;
use std::time::Instant;

use axiolid_core::{Frame2, Point2, Tolerance};
use axiolid_overlay::{overlay, FillRule, OverlayInput, OverlayOperation, Polygon, Region, Ring};

/// Corner counts measured.
const CORNERS: [usize; 3] = [10_000, 50_000, 100_000];
/// Timed runs per case; the median is reported.
const RUNS: usize = 3;
/// The floor's size.
const FLOOR: (f64, f64) = (40.0, 30.0);

/// The floor with about `corners` corners: teeth along both long walls.
fn floor(corners: usize) -> Vec<Point2> {
    let teeth = (corners - 4) / 4;
    let (w, h) = FLOOR;
    let step = w / (teeth as f64 + 1.0);
    let depth = 5.0e-4;
    let mut points = vec![Point2::new(0.0, 0.0)];
    for k in 0..teeth {
        let x = step * (k as f64 + 1.0);
        points.push(Point2::new(x - 0.25 * step, 0.0));
        points.push(Point2::new(x, depth));
    }
    points.push(Point2::new(w, 0.0));
    points.push(Point2::new(w, h));
    for k in 0..teeth {
        let x = w - step * (k as f64 + 1.0);
        points.push(Point2::new(x + 0.25 * step, h));
        points.push(Point2::new(x, h - depth));
    }
    points.push(Point2::new(0.0, h));
    points
}

fn polygon(points: Vec<Point2>) -> Polygon {
    Polygon {
        outer: Ring { points },
        holes: Vec::new(),
    }
}

fn square(x: f64, y: f64, side: f64) -> Polygon {
    polygon(vec![
        Point2::new(x, y),
        Point2::new(x + side, y),
        Point2::new(x + side, y + side),
        Point2::new(x, y + side),
    ])
}

fn input(polygons: Vec<Polygon>) -> OverlayInput {
    OverlayInput {
        frame: Frame2 {
            origin: Point2::ZERO,
            x: Point2::X,
            y: Point2::Y,
        },
        polygons,
    }
}

/// A corridor of `k` by 1 with `k` rooms standing on its top edge.
fn corridor(k: usize) -> Vec<Polygon> {
    let rect = |x0: f64, y0: f64, x1: f64, y1: f64| {
        polygon(vec![
            Point2::new(x0, y0),
            Point2::new(x1, y0),
            Point2::new(x1, y1),
            Point2::new(x0, y1),
        ])
    };
    let mut polygons = vec![rect(0.0, 0.0, k as f64, 1.0)];
    polygons.extend((0..k).map(|i| rect(i as f64, 1.0, i as f64 + 1.0, 5.0)));
    polygons
}

/// A rectangle of `k` by 2 with `k` holes standing on its bottom edge.
fn bays(k: usize) -> Vec<Polygon> {
    let mut outer = polygon(vec![
        Point2::new(0.0, 0.0),
        Point2::new(k as f64, 0.0),
        Point2::new(k as f64, 2.0),
        Point2::new(0.0, 2.0),
    ]);
    outer.holes = (0..k)
        .map(|i| {
            let x = i as f64;
            Ring {
                points: vec![
                    Point2::new(x + 0.25, 0.0),
                    Point2::new(x + 0.25, 0.5),
                    Point2::new(x + 0.75, 0.5),
                    Point2::new(x + 0.75, 0.0),
                ],
            }
        })
        .collect();
    vec![outer]
}

/// A square of 3 by 3 and two strips 0.1 wide along its lower and upper wall,
/// each with `k` teeth 0.5 mm deep whose tips stand on that wall.
fn combs(k: usize) -> (Vec<Polygon>, Vec<Polygon>) {
    let step = 3.0 / (k as f64 + 1.0);
    let mut lower = Vec::with_capacity(2 * k + 2);
    for i in 0..k {
        let x = step * (i as f64 + 1.0);
        lower.push(Point2::new(x - 0.5 * step, 5.0e-4));
        lower.push(Point2::new(x, 0.0));
    }
    lower.push(Point2::new(3.0 - 0.25 * step, 0.1));
    lower.push(Point2::new(0.25 * step, 0.1));
    let mut upper: Vec<Point2> = lower.iter().map(|p| Point2::new(p.x, 3.0 - p.y)).collect();
    upper.reverse();
    (
        vec![square(0.0, 0.0, 3.0)],
        vec![polygon(lower), polygon(upper)],
    )
}

/// FNV-1a over the bits of every coordinate.
fn fingerprint(polygons: &[Polygon]) -> u64 {
    polygons
        .iter()
        .flat_map(|p| std::iter::once(&p.outer).chain(&p.holes))
        .flat_map(|ring| &ring.points)
        .flat_map(|p| [p.x.to_bits(), p.y.to_bits()])
        .fold(0xcbf2_9ce4_8422_2325, |hash, bits| {
            (hash ^ bits).wrapping_mul(0x0100_0000_01b3)
        })
}

fn median(runs: usize, mut run: impl FnMut()) -> f64 {
    let mut times: Vec<f64> = (0..runs)
        .map(|_| {
            let start = Instant::now();
            run();
            start.elapsed().as_secs_f64()
        })
        .collect();
    times.sort_by(f64::total_cmp);
    times[(runs - 1) / 2]
}

fn main() {
    let runs: usize = std::env::var("RING_VALIDATION_RUNS")
        .ok()
        .and_then(|r| r.parse().ok())
        .unwrap_or(RUNS);
    let corners: Vec<usize> = std::env::var("RING_VALIDATION_CORNERS")
        .ok()
        .map(|list| {
            list.split(',')
                .filter(|n| !n.trim().is_empty())
                .map(|n| n.trim().parse().expect("a corner count"))
                .collect()
        })
        .unwrap_or_else(|| CORNERS.to_vec());
    let t = Tolerance::new(1.0e-9, 1.0e-9).expect("a tolerance");
    println!(
        "{:<8} {:>8} {:>10} {:>10} {:>12}",
        "case", "corners", "median_s", "per_call_s", "result"
    );
    for n in corners {
        let points = floor(n);
        let count = points.len();
        let obstacles: Vec<Polygon> = (0..5)
            .map(|k| square(5.0 + 6.0 * k as f64, 10.0, 1.0))
            .collect();

        let new = median(runs, || {
            black_box(Region::new(vec![polygon(points.clone())], t).expect("a valid floor"));
        });
        println!(
            "{:<8} {:>8} {:>10.3} {:>10.3} {:>12}",
            "new", count, new, new, "valid"
        );

        let holed = Polygon {
            outer: Ring {
                points: points.clone(),
            },
            holes: (0..200)
                .map(|k| {
                    let x = 1.0 + 1.9 * (k / 10) as f64;
                    let y = 1.0 + 2.8 * (k % 10) as f64;
                    let mut ring = square(x, y, 0.5).outer;
                    ring.points.reverse();
                    ring
                })
                .collect(),
        };
        let with_holes = median(runs, || {
            black_box(Region::new(vec![holed.clone()], t).expect("a valid floor with holes"));
        });
        println!(
            "{:<8} {:>8} {:>10.3} {:>10.3} {:>12}",
            "holes",
            count + 800,
            with_holes,
            with_holes,
            "valid"
        );

        let (subject, clip) = (
            input(vec![polygon(points.clone())]),
            input(vec![obstacles[0].clone()]),
        );
        let mut corners_out = 0;
        let raw = median(runs, || {
            let out = overlay(
                &subject,
                &clip,
                OverlayOperation::Difference,
                FillRule::NonZero,
                t,
            )
            .expect("the difference");
            corners_out = out.polygons.iter().map(|p| p.outer.points.len()).sum();
            black_box(out);
        });
        println!(
            "{:<8} {:>8} {:>10.3} {:>10.3} {:>12}",
            "overlay", count, raw, raw, corners_out
        );

        let room = Region::new(vec![polygon(points.clone())], t).expect("a valid floor");
        let cuts: Vec<Region> = obstacles
            .iter()
            .map(|o| Region::new(vec![o.clone()], t).expect("a valid square"))
            .collect();
        let mut holes = 0;
        let chain = median(runs, || {
            let mut free = room.clone();
            for cut in &cuts {
                free = free.difference(cut, t).expect("the difference");
            }
            holes = free.evidence().holes;
            black_box(free);
        });
        println!(
            "{:<8} {:>8} {:>10.3} {:>10.3} {:>12}",
            "region",
            count,
            chain,
            chain / cuts.len() as f64,
            format!("{holes} holes")
        );
    }
    let shared: Vec<usize> = std::env::var("RING_VALIDATION_SHARED")
        .ok()
        .map(|list| {
            list.split(',')
                .filter(|n| !n.trim().is_empty())
                .map(|n| n.trim().parse().expect("a count"))
                .collect()
        })
        .unwrap_or_else(|| vec![1_000, 4_000]);
    for k in shared {
        for (name, polygons) in [("corridor", corridor(k)), ("bays", bays(k))] {
            let seconds = median(runs, || {
                black_box(Region::new(polygons.clone(), t).expect("a valid region"));
            });
            println!(
                "{:<8} {:>8} {:>10.3} {:>10.3} {:>12}",
                name, k, seconds, seconds, "valid"
            );
        }
        let (room, strips) = combs(k);
        let room = Region::new(room, t).expect("a square");
        let strips = Region::new(strips, t).expect("two combs");
        let mut hash = 0;
        let seconds = median(runs, || {
            let left = room.difference(&strips, t).expect("the difference");
            hash = fingerprint(left.polygons());
            black_box(left);
        });
        println!(
            "{:<8} {:>8} {:>10.3} {:>10.3} {:>12x}",
            "combs", k, seconds, seconds, hash
        );
    }
}
