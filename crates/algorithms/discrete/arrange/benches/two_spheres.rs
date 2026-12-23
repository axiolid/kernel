//! Two spheres that cross, cut and united:
//! `cargo bench -p axiolid-mesh-arrangement --bench two_spheres`.

use std::time::Instant;

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{Point3, Tolerance, Vec3};
use axiolid_exact_arrangement::PairBudget;
use axiolid_mesh::TriMesh;
use axiolid_mesh_arrangement::MeshArrangement;

fn sphere(n: u32, middle: Point3) -> TriMesh {
    let mut positions = vec![middle + Vec3::Z, middle - Vec3::Z];
    let m = 2 * n;
    for j in 1..n {
        let (sj, cj) = (std::f64::consts::PI * f64::from(j) / f64::from(n)).sin_cos();
        for i in 0..m {
            let (s, c) = (std::f64::consts::TAU * f64::from(i) / f64::from(m)).sin_cos();
            positions.push(middle + Vec3::new(c * sj, s * sj, cj));
        }
    }
    let at = |j: u32, i: u32| 2 + (j - 1) * m + i % m;
    let mut indices = Vec::new();
    for i in 0..m {
        indices.extend([0, at(1, i), at(1, i + 1), 1, at(n - 1, i + 1), at(n - 1, i)]);
        for j in 1..n - 1 {
            indices.extend([at(j, i), at(j + 1, i), at(j + 1, i + 1)]);
            indices.extend([at(j, i), at(j + 1, i + 1), at(j, i + 1)]);
        }
    }
    TriMesh::new(positions, indices)
}

fn main() {
    for n in [20, 50, 100, 200] {
        let (a, b) = (
            sphere(n, Point3::ZERO),
            sphere(n, Point3::new(0.5, 0.3, 0.2)),
        );
        let start = Instant::now();
        let options = ExecutionOptions::new(Tolerance::METRE);
        let mut budget = PairBudget::new(usize::MAX, "pairs");
        let all = MeshArrangement::new(&[&a, &b], &mut budget, &options).unwrap();
        let out = all.solid(|w| w[0] > 0 || w[1] > 0);
        println!(
            "{} triangles, {} cells, {} out, {} collapsed: {:?}",
            a.indices.len() / 3 * 2,
            all.cell_count(),
            out.sources.len(),
            out.collapsed,
            start.elapsed()
        );
    }
}
