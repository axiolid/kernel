//! Wall-clock cost of an excavation (#493): a pit with a berm, cut from a
//! terrain of 5 000 to 45 000 triangles.
//!
//! `overlay` builds the exact arrangement of the two fields, `envelope` the
//! ground after excavation, and `soil` the solid between them. Each terrain
//! is validated before it is timed: the ground after excavation covers the
//! plan, it lies below the terrain by exactly the soil's volume, and the pit
//! has one closed top edge.
//!
//! ```bash
//! cargo bench -p axiolid-benchmark --bench height_field
//! ```

use std::hint::black_box;

use axiolid_benchmark::workload::site_scene;
use axiolid_contracts::ExecutionOptions;
use axiolid_core::{Point2, Point3, Tolerance, Vec2};
use axiolid_height_field::{
    CurveKind, Envelope, HeightArrangement, HeightField, HeightLimits, PlanePatch,
};
use axiolid_mesh::TriMesh;
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};

/// A square pit about `centre`: a 16 m bottom at height `z`, sides rising one
/// in one with a 2 m berm 4 m up, far above any terrain at the outside.
fn pit(centre: f64, z: f64) -> Vec<PlanePatch> {
    let ring = |r: f64| {
        [(-r, -r), (r, -r), (r, r), (-r, r)].map(|(x, y)| Point2::new(centre + x, centre + y))
    };
    let mut patches = vec![PlanePatch {
        origin: Point3::new(centre, centre, z),
        gradient: Vec2::ZERO,
        region: ring(8.0).to_vec(),
    }];
    // (inner radius, outer radius, height at the inner one, slope).
    for (inner, outer, height, slope) in [
        (8.0, 12.0, 0.0, 1.0),
        (12.0, 14.0, 4.0, 0.0),
        (14.0, 24.0, 4.0, 1.0),
    ] {
        let (a, b) = (ring(inner), ring(outer));
        for (k, (nx, ny)) in [(0.0, -1.0), (1.0, 0.0), (0.0, 1.0), (-1.0, 0.0)]
            .into_iter()
            .enumerate()
        {
            let next = (k + 1) % 4;
            patches.push(PlanePatch {
                origin: Point3::new(a[k].x, a[k].y, z + height),
                gradient: Vec2::new(nx, ny) * slope,
                region: vec![a[k], b[k], b[next], a[next]],
            });
        }
    }
    patches
}

/// The integral of the height over the plan of an upward mesh.
fn column(mesh: &TriMesh) -> f64 {
    mesh.indices
        .as_chunks::<3>()
        .0
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|k| mesh.positions[k as usize]);
            let area = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
            area * (a.z + b.z + c.z) / 6.0
        })
        .sum()
}

fn height_field(criterion: &mut Criterion) {
    let options = ExecutionOptions::new(Tolerance::new(1e-6, 1e-9).expect("a tolerance"));
    let limits = HeightLimits::new(1 << 20, 1 << 30);
    let mut group = criterion.benchmark_group("height-field");
    group.sample_size(10);
    for cells in [50_usize, 100, 150] {
        let terrain = site_scene(cells).swap_remove(0);
        let triangles = terrain.triangle_count();
        let pit = pit(0.5 * cells as f64, -8.0);
        let fields = [HeightField::Surface(&terrain), HeightField::Planes(&pit)];
        let build = || {
            HeightArrangement::build(black_box(&fields), None, limits, &options)
                .expect("an overlay")
        };
        let overlay = build();
        let ground = overlay
            .envelope(Envelope::Lower, &options)
            .expect("the ground");
        let soil = overlay.between(1, 0, &options).expect("the soil");
        assert_eq!(soil.solids.len(), 1);
        let volume = soil.solids[0].volume;
        let missing = column(&terrain) - column(&ground.mesh);
        assert!(
            (missing - volume).abs() < 1e-6 * volume,
            "{missing} {volume}"
        );
        let edges: Vec<_> = ground
            .curves
            .iter()
            .filter(|curve| curve.kind == CurveKind::Crossing)
            .collect();
        assert!(edges.len() == 1 && edges[0].closed);
        eprintln!(
            "height-field {triangles}: {volume:.3} m3, {:?}",
            overlay.evidence()
        );

        group.bench_function(BenchmarkId::new("overlay", triangles), |bencher| {
            bencher.iter(build);
        });
        group.bench_function(BenchmarkId::new("envelope", triangles), |bencher| {
            bencher.iter(|| {
                overlay
                    .envelope(Envelope::Lower, &options)
                    .expect("the ground")
            });
        });
        group.bench_function(BenchmarkId::new("soil", triangles), |bencher| {
            bencher.iter(|| overlay.between(1, 0, &options).expect("the soil"));
        });
    }
    group.finish();
}

criterion_group!(benches, height_field);
criterion_main!(benches);
