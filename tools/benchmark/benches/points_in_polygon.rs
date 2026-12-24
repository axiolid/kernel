//! Wall-clock cost of telling the points in a polygon from those outside (#548).
//!
//! Five million points over a square, against a turned rectangle and against a ring of 1,024 corners
//! whose edge goes in and out. The count found is checked against the area before anything is timed.
//!
//! ```bash
//! cargo bench -p axiolid-benchmark --bench points_in_polygon
//! ```

use std::hint::black_box;

use axiolid_core::Point2;
use axiolid_triangulate::points_in_polygon;
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};

const POINTS: usize = 5_000_000;

fn ring(corners: u32, radius: impl Fn(u32) -> f64) -> Vec<Point2> {
    (0..corners)
        .map(|k| {
            let (s, c) =
                (std::f64::consts::TAU * f64::from(k) / f64::from(corners) + 0.3).sin_cos();
            Point2::new(50.0 + radius(k) * c, 50.0 + radius(k) * s)
        })
        .collect()
}

fn area(ring: &[Point2]) -> f64 {
    let next = ring.iter().cycle().skip(1);
    ring.iter()
        .zip(next)
        .map(|(a, b)| a.perp_dot(*b))
        .sum::<f64>()
        / 2.0
}

fn points_in_polygons(c: &mut Criterion) {
    let mut state = 548_u64;
    let mut unit = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let points: Vec<Point2> = (0..POINTS)
        .map(|_| Point2::new(unit(), unit()) * 100.0)
        .collect();
    let mut group = c.benchmark_group("points_in_polygon");
    group.sample_size(10);
    for (name, ring) in [
        ("rectangle", ring(4, |_| 40.0)),
        (
            "1024 corners",
            ring(1024, |k| if k % 2 == 0 { 45.0 } else { 30.0 }),
        ),
    ] {
        let found = points_in_polygon(&points, &[&ring])
            .expect("a simple ring")
            .len();
        let part = area(&ring) / 1e4;
        assert!(
            (found as f64 / POINTS as f64 - part).abs() < 2e-3,
            "{found} {part}"
        );
        group.bench_with_input(BenchmarkId::from_parameter(name), &ring, |b, ring| {
            b.iter(|| black_box(points_in_polygon(&points, &[ring])));
        });
    }
    group.finish();
}

criterion_group!(benches, points_in_polygons);
criterion_main!(benches);
