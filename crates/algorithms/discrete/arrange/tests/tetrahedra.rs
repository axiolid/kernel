//! Results of the arrangement as faces of a tetrahedralization: corners rounded off their planes,
//! thin triangles and sharp edges, as solids that were cut have them.

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{Point3, Tolerance, Transform3, Vec3};
use axiolid_exact_arrangement::PairBudget;
use axiolid_mesh::TriMesh;
use axiolid_mesh_arrangement::MeshArrangement;
use axiolid_tetrahedralize::conforming_delaunay;

struct Lcg(u64);

impl Lcg {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 40) as f64 / 16_777_216.0
    }

    fn point(&mut self, z: f64) -> Point3 {
        Point3::new(self.unit() * 4.0, self.unit() * 4.0, self.unit() * z)
    }
}

fn tetrahedron(rng: &mut Lcg, z: f64) -> TriMesh {
    loop {
        let p = [(); 4].map(|()| rng.point(z));
        let volume = (p[1] - p[0]).cross(p[2] - p[0]).dot(p[3] - p[0]);
        if volume.abs() > 0.3 {
            let mut indices = vec![0, 2, 1, 0, 1, 3, 1, 2, 3, 0, 3, 2];
            if volume < 0.0 {
                for t in indices.as_chunks_mut::<3>().0 {
                    t.swap(1, 2);
                }
            }
            return TriMesh::new(p.to_vec(), indices);
        }
    }
}

fn cuboid(rng: &mut Lcg, turned: bool) -> TriMesh {
    let lo = rng.point(4.0).floor();
    let hi = lo + Vec3::ONE + rng.point(4.0).floor() * 0.75;
    let by = if turned {
        let axis = rng.point(4.0) - Point3::splat(2.0);
        Transform3::from_axis_angle(axis.normalize(), 3.0 * rng.unit())
    } else {
        Transform3::IDENTITY
    };
    let at = |k: usize| {
        let pick = |axis: usize| {
            if k >> axis & 1 == 1 {
                hi[axis]
            } else {
                lo[axis]
            }
        };
        by.transform_point3(Point3::new(pick(0), pick(1), pick(2)))
    };
    let faces = [
        [0, 2, 1],
        [1, 2, 3],
        [4, 5, 6],
        [5, 7, 6],
        [0, 1, 4],
        [1, 5, 4],
        [2, 6, 3],
        [3, 6, 7],
        [0, 4, 2],
        [2, 4, 6],
        [1, 3, 5],
        [3, 7, 5],
    ];
    TriMesh::new((0..8).map(at).collect(), faces.concat())
}

#[test]
fn solids_that_were_cut_are_filled_with_tetrahedra() {
    let options = ExecutionOptions::new(Tolerance::METRE);
    let mut added = 0;
    for case in 0..240 {
        let mut rng = Lcg(9 + 1000 * case);
        let parts = [(); 4].map(|()| match case % 3 {
            0 => tetrahedron(&mut rng, if case % 2 == 0 { 4.0 } else { 1.0 }),
            kind => cuboid(&mut rng, kind == 2),
        });
        let mut budget = PairBudget::new(usize::MAX, "pairs");
        let all = MeshArrangement::new(&parts.each_ref(), &mut budget, &options).unwrap();
        let mesh = all
            .solid(|w| (w[0] > 0 || w[1] > 0 || w[2] > 0) && w[3] <= 0)
            .mesh;
        let triangles: Vec<[usize; 3]> = mesh
            .indices
            .as_chunks::<3>()
            .0
            .iter()
            .map(|t| t.map(|k| k as usize))
            .collect();
        let expected: f64 = triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|k| mesh.positions[k]);
                a.dot(b.cross(c)) / 6.0
            })
            .sum();
        let filled = conforming_delaunay(&mesh.positions, &triangles, 20_000)
            .unwrap_or_else(|error| panic!("{case}: {error}"));
        let winding = filled.winding.expect("a closed surface");
        let volume: f64 = filled
            .tetrahedra
            .tetrahedra
            .iter()
            .zip(&winding)
            .filter(|(_, winding)| **winding > 0)
            .map(|(t, _)| {
                let [a, b, c, d] = t.map(|k| filled.points[k]);
                (b - a).cross(c - a).dot(d - a) / 6.0
            })
            .sum();
        assert!(
            (volume - expected).abs() < 1e-11,
            "{case}: {volume} {expected}"
        );
        added += filled.points.len() - filled.given;
    }
    // About as many as the corners there are, and most of them where edges are sharp.
    assert!(added < 240 * 80, "{added}");
}
