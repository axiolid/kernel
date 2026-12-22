//! Wall-clock cost of a shaded site view (#494).
//!
//! `site` is the visible face regions of a construction site in an
//! axonometric view: a terrain under a tower crane and containers, little
//! depth complexity. The target is about 60 000 triangles within ten
//! seconds. `stack` is the opposite: 2-triangle sheets on one footprint seen
//! straight on, where every edge has every sheet as a candidate; its time
//! follows the pairs the request's budget counts (#489).
//!
//! Each case is validated before it is timed: the terrain shows, and only
//! the top sheet of the stack does. The counters are printed, so two
//! commits can be compared by their work.
//!
//! ```bash
//! cargo bench -p axiolid-benchmark --bench visible_site
//! ```

use std::hint::black_box;
use std::time::Instant;

use axiolid_benchmark::workload::site_scene;
use axiolid_contracts::ExecutionOptions;
use axiolid_core::{Frame3, Point3, Tolerance, Vec3};
use axiolid_hidden_lines::ScalarVisibleFaces;
use axiolid_mesh::TriMesh;
use axiolid_mesh_hidden_lines_contract::{
    HiddenLineMesh, MeshId, MeshRole, MeshVisibleFaces, View, VisibleFaceLimits,
    VisibleFaceOutcome, VisibleFaceRequest,
};
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};

fn stack(sheets: usize) -> Vec<TriMesh> {
    (0..sheets)
        .map(|k| {
            let z = k as f64 * 0.01;
            TriMesh::new(
                vec![
                    Point3::new(0.0, 0.0, z),
                    Point3::new(4.0, 0.0, z),
                    Point3::new(4.0, 3.0, z),
                    Point3::new(0.0, 3.0, z),
                ],
                vec![0, 1, 2, 0, 2, 3],
            )
        })
        .collect()
}

fn regions(meshes: &[TriMesh], view: View) -> VisibleFaceOutcome {
    let entries: Vec<HiddenLineMesh<'_>> = meshes
        .iter()
        .enumerate()
        .map(|(i, mesh)| {
            let role = if mesh.triangle_count() == 12 {
                MeshRole::Solid
            } else {
                MeshRole::Sheet
            };
            HiddenLineMesh::new(MeshId(i as u64 + 1), role, mesh)
        })
        .collect();
    let limits =
        VisibleFaceLimits::new(1 << 20, 1 << 24, 1 << 24, usize::MAX >> 1, 1 << 24, 1 << 26);
    let request = VisibleFaceRequest::new(&entries, view, limits);
    let options = ExecutionOptions::new(Tolerance::new(1e-6, 1e-9).expect("a tolerance"));
    ScalarVisibleFaces::new()
        .visible_faces(&request, &options)
        .expect("the scene has regions")
}

fn visible_site(criterion: &mut Criterion) {
    let (s2, s6, s3) = (
        std::f64::consts::FRAC_1_SQRT_2,
        1.0 / 6.0_f64.sqrt(),
        1.0 / 3.0_f64.sqrt(),
    );
    let axonometric = View::new(Frame3 {
        origin: Point3::ZERO,
        x: Vec3::new(-s2, s2, 0.0),
        y: Vec3::new(-s6, -s6, 2.0 * s6),
        z: Vec3::new(s3, s3, s3),
    });
    let plan = View::new(Frame3 {
        origin: Point3::ZERO,
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    });
    let mut group = criterion.benchmark_group("visible-site");
    group.sample_size(10);
    for cells in [50_usize, 100, 160] {
        let scene = site_scene(cells);
        let triangles: usize = scene.iter().map(TriMesh::triangle_count).sum();
        let start = Instant::now();
        let outcome = regions(&scene, axonometric);
        let seconds = start.elapsed().as_secs_f64();
        assert!(outcome.regions.iter().any(|r| r.mesh == MeshId(1)));
        eprintln!("site {triangles}: {seconds:.2} s, {:?}", outcome.evidence);
        group.bench_with_input(
            BenchmarkId::new("site", triangles),
            &scene,
            |bencher, scene| bencher.iter(|| regions(black_box(scene), axonometric)),
        );
    }
    for sheets in [500_usize, 1000, 2000] {
        let scene = stack(sheets);
        let start = Instant::now();
        let outcome = regions(&scene, plan);
        let seconds = start.elapsed().as_secs_f64();
        assert_eq!(outcome.regions.len(), 1);
        eprintln!(
            "stack {}: {seconds:.2} s, {:?}",
            2 * sheets,
            outcome.evidence
        );
        group.bench_with_input(
            BenchmarkId::new("stack", 2 * sheets),
            &scene,
            |bencher, scene| bencher.iter(|| regions(black_box(scene), plan)),
        );
    }
    group.finish();
}

criterion_group!(benches, visible_site);
criterion_main!(benches);
