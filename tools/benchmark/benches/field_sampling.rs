//! Sampling a layered field over a large mesh (#210): a hall of 200 m by 200 m with rolling ground and
//! 2,500 boxes standing on it, at cells of 0.25 m.
//!
//! The row sampler is timed on grounds of 20,000 to 1,000,000 triangles, and beside the reference that asks
//! every triangle at every cell on the smallest, at cells of 5 m, where both have to give the same field first.
//! With `--features field-parallel` the rows are shared out to the cores.
//!
//! ```bash
//! cargo bench -p axiolid-benchmark --bench field_sampling
//! ```

use std::hint::black_box;

use axiolid_core::{Frame3, Point3, Tolerance, Vec3};
use axiolid_field_ops::{
    sample_triangles_cpu, sample_triangles_linear, FieldBounds, FieldConfig, FieldResourceBudget,
    LayeredField, Triangle3,
};
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};

const SIDE: f64 = 200.0;

fn hall(ground: usize) -> Vec<Triangle3> {
    let n = ((ground / 2) as f64).sqrt().round() as usize;
    let at = |i: usize, j: usize| {
        let (x, y) = (SIDE * i as f64 / n as f64, SIDE * j as f64 / n as f64);
        Point3::new(x, y, (0.05 * x).sin() * (0.07 * y).cos())
    };
    let mut out = Vec::new();
    let mut quad = |a: Point3, b: Point3, c: Point3, d: Point3| {
        out.push(Triangle3 { a, b, c });
        out.push(Triangle3 { a, b: c, c: d });
    };
    for i in 0..n {
        for j in 0..n {
            quad(at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
        }
    }
    for k in 0..2_500 {
        let corner = Vec3::new(
            4.0 * f64::from(k % 50) + 1.1,
            4.0 * f64::from(k / 50) + 0.7,
            1.5,
        );
        let p =
            |x: f64, y: f64, z: f64| Point3::from(corner + Vec3::new(1.3 * x, 0.9 * y, 2.0 * z));
        quad(
            p(0.0, 0.0, 0.0),
            p(0.0, 1.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(1.0, 0.0, 0.0),
        );
        quad(
            p(0.0, 0.0, 1.0),
            p(1.0, 0.0, 1.0),
            p(1.0, 1.0, 1.0),
            p(0.0, 1.0, 1.0),
        );
        quad(
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 0.0, 1.0),
            p(0.0, 0.0, 1.0),
        );
        quad(
            p(1.0, 1.0, 0.0),
            p(0.0, 1.0, 0.0),
            p(0.0, 1.0, 1.0),
            p(1.0, 1.0, 1.0),
        );
        quad(
            p(1.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(1.0, 1.0, 1.0),
            p(1.0, 0.0, 1.0),
        );
        quad(
            p(0.0, 1.0, 0.0),
            p(0.0, 0.0, 0.0),
            p(0.0, 0.0, 1.0),
            p(0.0, 1.0, 1.0),
        );
    }
    out
}

fn config(cell: f64) -> FieldConfig {
    config_over(SIDE, 10.0, cell)
}

fn config_over(side: f64, top: f64, cell: f64) -> FieldConfig {
    let frame = Frame3 {
        origin: Point3::ZERO,
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    };
    let bounds = FieldBounds::new(Point3::new(0.0, 0.0, -5.0), Point3::new(side, side, top));
    let budget = FieldResourceBudget::new(1 << 24, 1 << 26);
    FieldConfig::new(frame, bounds.unwrap(), cell, Tolerance::MILLIMETRE, budget).unwrap()
}

fn sampling(c: &mut Criterion) {
    let mut group = c.benchmark_group("field_sampling");
    group.sample_size(10);
    let (small, coarse) = (hall(20_000), config(5.0));
    let (fast, slow) = (
        sample_triangles_cpu(&coarse, &small).expect("a field"),
        sample_triangles_linear(&coarse, &small).expect("a field"),
    );
    assert!(fast == slow, "both samplers give one field");
    group.bench_function("rows, 5 m cells", |b| {
        b.iter(|| black_box(sample_triangles_cpu(&coarse, &small)));
    });
    group.bench_function("every triangle at every cell, 5 m cells", |b| {
        b.iter(|| black_box(sample_triangles_linear(&coarse, &small)));
    });
    let fine = config(0.25);
    for ground in [20_000, 200_000, 1_000_000] {
        let hall = hall(ground);
        let field = sample_triangles_cpu(&fine, &hall).expect("a field");
        // The ground lies under every cell.
        assert_eq!(field.evidence().empty_cells, 0);
        group.bench_with_input(BenchmarkId::new("rows", hall.len()), &hall, |b, hall| {
            b.iter(|| black_box(sample_triangles_cpu(&fine, hall)));
        });
    }
    // Ten floors of 60 m by 40 m on a site of 1 km: one cell in 400 is filled (#576).
    let mut floors = Vec::new();
    for level in 0..10 {
        for k in 0..2_400 {
            let at = |x: i32, y: i32| {
                let (x, y) = (f64::from(k % 60 + x), f64::from(k / 60 + y));
                Point3::new(400.0 + x, 480.0 + y, 3.5 * f64::from(level))
            };
            let (a, b, c, d) = (at(0, 0), at(1, 0), at(1, 1), at(0, 1));
            floors.push(Triangle3 { a, b, c });
            floors.push(Triangle3 { a, b: c, c: d });
        }
    }
    let site = config_over(1_000.0, 40.0, 0.25);
    let filled = |f: &LayeredField| f.filled().count();
    assert_eq!(
        sample_triangles_cpu(&site, &floors).map(|f| filled(&f)),
        Ok(38_400)
    );
    group.bench_function("a building on a site of 1 km", |b| {
        b.iter(|| black_box(sample_triangles_cpu(&site, &floors)));
    });
    group.finish();
}

criterion_group!(benches, sampling);
criterion_main!(benches);
