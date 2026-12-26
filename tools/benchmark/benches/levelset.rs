//! Extracting a level set from few samples (#206): a room of 60 balls, on the plain grid, by an octree over
//! the grid, and by the BVH over the balls' boxes.
//!
//! The octree rules out whole blocks of cells by one value of the field. The BVH, which holds objects, can only
//! make each value cheaper: every node of the grid is still asked. All three give one mesh, checked first.
//!
//! ```bash
//! cargo bench -p axiolid-benchmark --bench levelset
//! ```

use std::hint::black_box;

use axiolid_core::{Aabb, Point3, Vec3};
use axiolid_levelset::{level_set, level_set_bounded};
use axiolid_spatial::{Bvh, SpatialItem};
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};

fn balls() -> Vec<(Point3, f64)> {
    let mut state = 206u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..60)
        .map(|_| {
            let centre = Point3::new(8.0 * next() + 1.0, 8.0 * next() + 1.0, 8.0 * next() + 1.0);
            (centre, 0.2 + 0.5 * next())
        })
        .collect()
}

fn extraction(c: &mut Criterion) {
    let balls = balls();
    let room = Aabb {
        min: Point3::ZERO,
        max: Point3::splat(10.0),
    };
    let field = |p: Point3| {
        let to = |&(centre, radius): &(Point3, f64)| (p - centre).length() - radius;
        balls.iter().map(to).fold(f64::INFINITY, f64::min)
    };
    let boxes = balls.iter().map(|&(centre, radius)| Aabb {
        min: centre - Vec3::splat(radius),
        max: centre + Vec3::splat(radius),
    });
    let bvh = Bvh::build(
        boxes
            .enumerate()
            .map(|(key, bounds)| SpatialItem { key, bounds }),
    );
    let mut group = c.benchmark_group("levelset");
    group.sample_size(10);
    for edge in [0.2, 0.1, 0.05] {
        // A node beside one inside a ball lies within 1.74 edges of that ball. Farther
        // from every ball the field is above zero, and how far makes no difference.
        let reach = Vec3::splat(1.8 * edge);
        let mut near = Vec::new();
        let near = std::cell::RefCell::new(&mut near);
        let by_bvh = |p: Point3| {
            let mut value = 1.0f64;
            let around = Aabb {
                min: p - reach,
                max: p + reach,
            };
            let mut near = near.borrow_mut();
            near.clear();
            bvh.query_aabb(&around, &mut near);
            for &item in near.iter() {
                let (centre, radius) = balls[bvh.item(item).expect("an item").key];
                value = value.min((p - centre).length() - radius);
            }
            value
        };
        let mesh = level_set(field, room, edge, 0.0).expect("a mesh");
        for other in [
            level_set_bounded(field, 1.0, room, edge, 0.0).expect("a mesh"),
            level_set(by_bvh, room, edge, 0.0).expect("a mesh"),
        ] {
            assert!(other.positions == mesh.positions && other.indices == mesh.indices);
        }
        group.bench_with_input(BenchmarkId::new("grid", edge), &edge, |b, &edge| {
            b.iter(|| black_box(level_set(field, room, edge, 0.0)));
        });
        group.bench_with_input(BenchmarkId::new("grid and bvh", edge), &edge, |b, &edge| {
            b.iter(|| black_box(level_set(by_bvh, room, edge, 0.0)));
        });
        group.bench_with_input(BenchmarkId::new("octree", edge), &edge, |b, &edge| {
            b.iter(|| black_box(level_set_bounded(field, 1.0, room, edge, 0.0)));
        });
    }
    group.finish();
}

criterion_group!(benches, extraction);
criterion_main!(benches);
