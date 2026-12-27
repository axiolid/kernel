//! Many sections of one mesh (#214): the contours of a rolling ground of 200,000 triangles, 0.1 m apart, one by
//! one and in one batch, through the registry an application uses.
//!
//! ```bash
//! cargo bench -p axiolid-benchmark --bench section_batch
//! ```

use std::hint::black_box;

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{Frame3, Point3, Tolerance, Vec3};
use axiolid_dispatch::MeshPlaneSectionRegistry;
use axiolid_mesh::TriMesh;
use axiolid_mesh_section_contract::{RegionLimits, SectionLimits, SectionRequest, SectionRole};
use axiolid_reference::ScalarSection;
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};

fn ground(n: u32) -> TriMesh {
    let side = n + 1;
    let positions = (0..side * side)
        .map(|k| {
            let (x, y) = (f64::from(k % side), f64::from(k / side));
            let height = 4.0 * (0.03 * x).sin() * (0.041 * y).cos()
                + 0.02 * x
                + 0.3 * (0.7 * x + 0.9 * y).sin();
            Point3::new(x, y, height)
        })
        .collect();
    let corners = |k: u32| {
        let at = k / n * side + k % n;
        [at, at + 1, at + side + 1, at, at + side + 1, at + side]
    };
    TriMesh::new(positions, (0..n * n).flat_map(corners).collect())
}

fn sections(c: &mut Criterion) {
    let mesh = ground(316);
    let options = ExecutionOptions::new(Tolerance::MILLIMETRE);
    let mut registry = MeshPlaneSectionRegistry::new();
    registry.register(0, ScalarSection::new());
    let limits = SectionLimits::new(1 << 20, 1 << 20, 1 << 20, 1 << 16);
    let regions = RegionLimits::new(1 << 10, 1 << 16, 1 << 20);
    let level = |k: usize| {
        let frame = Frame3 {
            origin: Point3::new(0.0, 0.0, 0.1 * k as f64 - 2.9503),
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        SectionRequest::new(frame, limits, regions).with_role(SectionRole::Sheet)
    };
    let mut group = c.benchmark_group("section_batch");
    group.sample_size(10);
    for count in [1, 10, 100] {
        let requests: Vec<SectionRequest> = (0..count).map(|k| level(k * 100 / count)).collect();
        let one_by_one = || -> Vec<_> {
            let one = |request| registry.section_request(&mesh, request, &options);
            requests.iter().map(one).collect()
        };
        let batch = || registry.section_batch(&mesh, &requests, &options);
        assert_eq!(one_by_one(), batch());
        for (k, section) in batch().iter().enumerate() {
            let section = section.as_ref().expect("a section");
            assert!(!section.chains.is_empty(), "level {k} misses the ground");
        }
        group.bench_function(BenchmarkId::new("one by one", count), |b| {
            b.iter(|| black_box(one_by_one()));
        });
        group.bench_function(BenchmarkId::new("batch", count), |b| {
            b.iter(|| black_box(batch()));
        });
    }
    group.finish();
}

criterion_group!(benches, sections);
criterion_main!(benches);
