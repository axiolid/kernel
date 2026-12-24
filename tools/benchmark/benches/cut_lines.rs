//! Wall-clock cost of looking for the lines where meshes cross (#546).
//!
//! `tubes` is a plan of vertical tubes, 168.3 by 8, on a grid of two metres, 256 triangles each and
//! none near another: a drawing without a crossing. `any` asks for crossings within each tube too,
//! `declared` says that no tube crosses itself. The lines are checked to be none before anything is
//! timed, and the pairs examined are printed.
//!
//! ```bash
//! cargo bench -p axiolid-benchmark --bench cut_lines
//! ```

use std::hint::black_box;

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{Frame3, Point3, Tolerance, Vec3};
use axiolid_hidden_lines::ScalarHiddenLines;
use axiolid_mesh::TriMesh;
use axiolid_mesh_hidden_lines_contract::{
    CutLineOutcome, CutLineSelection, EdgeSelection, HiddenLineLimits, HiddenLineMesh,
    HiddenLineRequest, MeshHiddenLines, MeshId, MeshRole, View,
};
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};

/// A vertical tube of 32 sides, open to neither end: 256 triangles.
fn tube(x: f64, y: f64) -> TriMesh {
    const SIDES: u32 = 32;
    let mut positions = Vec::new();
    for (radius, z) in [
        (0.084_15, 0.0),
        (0.084_15, 3.0),
        (0.076_15, 3.0),
        (0.076_15, 0.0),
    ] {
        for k in 0..SIDES {
            let (s, c) = (std::f64::consts::TAU * f64::from(k) / f64::from(SIDES)).sin_cos();
            positions.push(Point3::new(x + radius * c, y + radius * s, z));
        }
    }
    let mut indices = Vec::new();
    for ring in 0..4 {
        for k in 0..SIDES {
            let at = |ring: u32, k: u32| (ring % 4) * SIDES + k % SIDES;
            let [a, b, c, d] = [
                at(ring, k),
                at(ring, k + 1),
                at(ring + 1, k + 1),
                at(ring + 1, k),
            ];
            indices.extend([a, b, c, a, c, d]);
        }
    }
    TriMesh::new(positions, indices)
}

fn lines(meshes: &[HiddenLineMesh<'_>]) -> CutLineOutcome {
    let view = View::new(Frame3 {
        origin: Point3::ZERO,
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    });
    let limits = HiddenLineLimits::new(1 << 20, 1 << 24, 1 << 24, usize::MAX, 1 << 24);
    let request = HiddenLineRequest::new(meshes, view, EdgeSelection::new(None), limits);
    let options = ExecutionOptions::new(Tolerance::MILLIMETRE);
    let selection = CutLineSelection::all().with_caps(false);
    ScalarHiddenLines::new()
        .cut_lines(&request, selection, &options)
        .expect("a drawing")
}

fn cut_lines(c: &mut Criterion) {
    let mut group = c.benchmark_group("cut_lines");
    group.sample_size(10);
    for count in [390_u32, 742] {
        let tubes: Vec<TriMesh> = (0..count)
            .map(|k| tube(f64::from(k % 28) * 2.0, f64::from(k / 28) * 2.0))
            .collect();
        let any: Vec<HiddenLineMesh<'_>> = tubes
            .iter()
            .enumerate()
            .map(|(k, mesh)| HiddenLineMesh::new(MeshId(k as u64), MeshRole::Solid, mesh))
            .collect();
        let declared: Vec<_> = any.iter().map(|mesh| mesh.not_crossing_itself()).collect();
        for (name, meshes) in [("any", &any), ("declared", &declared)] {
            let found = lines(meshes);
            assert!(found.lines.is_empty());
            println!(
                "{name} {count} tubes: {} pairs",
                found.evidence.candidate_pairs
            );
            group.bench_with_input(BenchmarkId::new(name, count), meshes, |b, meshes| {
                b.iter(|| black_box(lines(meshes)));
            });
        }
    }
    group.finish();
}

criterion_group!(benches, cut_lines);
criterion_main!(benches);
