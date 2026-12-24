//! Mesh topology per component, and homology bases (#144).
//!
//! Oracles are the classification of surfaces: every fixture is built so
//! its genus, crosscaps and boundary loops are known by construction.

use std::collections::{BTreeMap, BTreeSet};

use axiolid_core::Point3;
use axiolid_inspect::{topology, ComponentTopology, SurfaceKind, TopologyError};
use axiolid_mesh::TriMesh;

mod surfaces;
use surfaces::{glued_grid, pixels, projective_plane, slab_with_holes, voxels};

fn only(mesh: &TriMesh) -> ComponentTopology {
    let report = topology(mesh).expect("a two-manifold");
    assert_eq!(report.components.len(), 1, "one component");
    report.components.into_iter().next().unwrap()
}

/// Checks a claimed homology basis (`Z2` coefficients) of a component,
/// closed or with boundary, orientable or not: `expected_rank` simple
/// closed edge loops, independent as edge chains mod 2, whose union does
/// not separate the surface. A sum of loops bounding a set of triangles
/// `S` would cut `S` off from the rest, so together these make the loops
/// independent in homology, and `expected_rank` of them a basis.
fn assert_basis(mesh: &TriMesh, component: &ComponentTopology, expected_rank: usize) {
    let loops = component.homology_basis.as_ref().expect("a basis");
    assert_eq!(loops.len(), expected_rank);
    let mut edges: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (t, tri) in mesh.indices.as_chunks::<3>().0.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            edges.entry((a.min(b), a.max(b))).or_default().push(t);
        }
    }
    let ids: BTreeMap<(u32, u32), usize> = edges.keys().enumerate().map(|(i, &e)| (e, i)).collect();
    let mut rows: Vec<Vec<bool>> = Vec::new();
    let mut cut = BTreeSet::new();
    for l in loops {
        assert!(l.len() >= 3, "a loop has at least three edges: {l:?}");
        let distinct: BTreeSet<u32> = l.iter().copied().collect();
        assert_eq!(distinct.len(), l.len(), "a simple loop: {l:?}");
        let mut row = vec![false; ids.len()];
        for k in 0..l.len() {
            let (a, b) = (l[k], l[(k + 1) % l.len()]);
            let edge = ids
                .get(&(a.min(b), a.max(b)))
                .unwrap_or_else(|| panic!("{a}-{b} is not a mesh edge"));
            row[*edge] ^= true;
            cut.insert((a.min(b), a.max(b)));
        }
        rows.push(row);
    }
    // Independent over GF(2).
    let mut rank = 0;
    let columns = ids.len();
    for col in 0..columns {
        if let Some(pivot) = (rank..rows.len()).find(|&r| rows[r][col]) {
            rows.swap(rank, pivot);
            for r in 0..rows.len() {
                if r != rank && rows[r][col] {
                    let pivot_row = rows[rank].clone();
                    for (x, y) in rows[r].iter_mut().zip(pivot_row) {
                        *x ^= y;
                    }
                }
            }
            rank += 1;
        }
    }
    assert_eq!(rank, loops.len(), "loops independent as chains");
    // Non-separating: triangles stay connected across uncut edges.
    let triangles = mesh.indices.len() / 3;
    let mut seen = vec![false; triangles];
    let mut stack = vec![0];
    seen[0] = true;
    while let Some(t) = stack.pop() {
        for (edge, uses) in &edges {
            if uses.contains(&t) && !cut.contains(edge) {
                for &n in uses {
                    if !seen[n] {
                        seen[n] = true;
                        stack.push(n);
                    }
                }
            }
        }
    }
    assert!(seen.iter().all(|&s| s), "the loops separate the surface");
}

#[test]
fn a_cube_is_a_sphere_with_an_empty_basis() {
    let mesh = voxels(&[[0, 0, 0]]);
    let c = only(&mesh);
    assert_eq!((c.vertices, c.edges, c.triangles.len()), (8, 18, 12));
    assert_eq!(c.euler_characteristic, 2);
    assert_eq!(c.boundary_loops, 0);
    assert!(c.orientable && c.consistently_oriented);
    assert_eq!(c.surface, SurfaceKind::Orientable { genus: 0 });
    assert_basis(&mesh, &c, 0);
}

#[test]
fn a_ring_of_voxels_is_a_torus_with_two_generators() {
    let mesh = slab_with_holes(3, &[1]);
    let c = only(&mesh);
    assert_eq!(c.euler_characteristic, 0);
    assert_eq!(c.surface, SurfaceKind::Orientable { genus: 1 });
    assert_basis(&mesh, &c, 2);
}

#[test]
fn a_slab_with_two_holes_is_a_double_torus_with_four_generators() {
    let mesh = slab_with_holes(5, &[1, 3]);
    let c = only(&mesh);
    assert_eq!(c.euler_characteristic, -2);
    assert_eq!(c.surface, SurfaceKind::Orientable { genus: 2 });
    assert_basis(&mesh, &c, 4);
    let mesh = slab_with_holes(7, &[1, 3, 5]);
    let c = only(&mesh);
    assert_eq!(c.surface, SurfaceKind::Orientable { genus: 3 });
    assert_basis(&mesh, &c, 6);
}

#[test]
fn a_triangle_is_a_disc() {
    let mesh = TriMesh::new(
        vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        vec![0, 1, 2],
    );
    let c = only(&mesh);
    assert_eq!((c.euler_characteristic, c.boundary_loops), (1, 1));
    assert_eq!(c.surface, SurfaceKind::Orientable { genus: 0 });
    assert_basis(&mesh, &c, 0);
}

#[test]
fn a_square_ring_is_an_annulus() {
    let cells: Vec<[i64; 2]> = (0..3)
        .flat_map(|x| (0..3).map(move |y| [x, y]))
        .filter(|&c| c != [1, 1])
        .collect();
    let mesh = pixels(&cells);
    let c = only(&mesh);
    assert_eq!((c.euler_characteristic, c.boundary_loops), (0, 2));
    assert_eq!(c.surface, SurfaceKind::Orientable { genus: 0 });
    // One core loop: the annulus's two boundary circles are homologous, so
    // one of them (dropping the other) is the whole basis.
    assert_basis(&mesh, &c, 1);
}

#[test]
fn a_twisted_strip_is_a_mobius_band() {
    let mesh = glued_grid(6, 1, true, false);
    let c = only(&mesh);
    assert_eq!((c.euler_characteristic, c.boundary_loops), (0, 1));
    assert!(!c.orientable && !c.consistently_oriented);
    assert_eq!(c.surface, SurfaceKind::NonOrientable { crosscaps: 1 });
    // One crosscap generator; its single boundary loop contributes none.
    assert_basis(&mesh, &c, 1);
    // The same strip untwisted is an annulus.
    let mesh = glued_grid(6, 1, false, false);
    let c = only(&mesh);
    assert_eq!(c.boundary_loops, 2);
    assert_eq!(c.surface, SurfaceKind::Orientable { genus: 0 });
    assert_basis(&mesh, &c, 1);
}

#[test]
fn a_twisted_torus_is_a_klein_bottle() {
    let mesh = glued_grid(6, 6, true, true);
    let c = only(&mesh);
    assert_eq!((c.euler_characteristic, c.boundary_loops), (0, 0));
    assert_eq!(c.surface, SurfaceKind::NonOrientable { crosscaps: 2 });
    assert_basis(&mesh, &c, 2);
    let mesh = glued_grid(6, 6, false, true);
    let c = only(&mesh);
    assert_eq!(c.surface, SurfaceKind::Orientable { genus: 1 });
    assert_basis(&mesh, &c, 2);
}

#[test]
fn a_hemi_icosahedron_is_a_projective_plane() {
    let mesh = projective_plane();
    let c = only(&mesh);
    assert_eq!((c.vertices, c.edges, c.triangles.len()), (6, 15, 10));
    assert_eq!(c.euler_characteristic, 1);
    assert_eq!(c.boundary_loops, 0);
    assert!(!c.orientable);
    assert_eq!(c.surface, SurfaceKind::NonOrientable { crosscaps: 1 });
    assert_basis(&mesh, &c, 1);
}

/// Removes `count` triangles with pairwise disjoint vertex sets from
/// `mesh`, each opening one boundary loop without changing genus: every
/// edge of a removed triangle was shared with exactly one other triangle
/// (the mesh was closed), so it becomes a boundary edge instead.
fn punch_holes(mesh: &mut TriMesh, count: usize) {
    let mut used_vertices: BTreeSet<u32> = BTreeSet::new();
    let mut victims = Vec::new();
    for t in 0..mesh.indices.len() / 3 {
        if victims.len() == count {
            break;
        }
        let tri = &mesh.indices[t * 3..t * 3 + 3];
        if tri.iter().all(|v| !used_vertices.contains(v)) {
            used_vertices.extend(tri.iter().copied());
            victims.push(t);
        }
    }
    assert_eq!(
        victims.len(),
        count,
        "not enough disjoint triangles to remove"
    );
    for t in victims.into_iter().rev() {
        mesh.indices.drain(t * 3..t * 3 + 3);
    }
}

#[test]
fn a_triple_holed_double_torus_has_six_generators() {
    let mut mesh = slab_with_holes(5, &[1, 3]);
    punch_holes(&mut mesh, 3);
    let c = only(&mesh);
    assert_eq!(c.boundary_loops, 3);
    assert_eq!(c.surface, SurfaceKind::Orientable { genus: 2 });
    // 2g + (b - 1) = 4 + 2.
    assert_basis(&mesh, &c, 6);
}

#[test]
fn an_inconsistently_wound_cube_is_still_orientable() {
    let mut mesh = voxels(&[[0, 0, 0]]);
    mesh.indices.swap(0, 1);
    let c = only(&mesh);
    assert!(c.orientable);
    assert!(!c.consistently_oriented);
    assert_eq!(c.surface, SurfaceKind::Orientable { genus: 0 });
}

#[test]
fn components_are_reported_separately() {
    // A cube, a torus and a triangle, with an unused position between.
    let mut mesh = voxels(&[[0, 0, 0]]);
    let torus = slab_with_holes(3, &[1]);
    mesh.positions.push(Point3::new(9.0, 9.0, 9.0));
    let base = mesh.positions.len() as u32;
    mesh.positions.extend(torus.positions.iter().copied());
    mesh.indices.extend(torus.indices.iter().map(|i| i + base));
    let base = mesh.positions.len() as u32;
    mesh.positions.extend([
        Point3::new(20.0, 0.0, 0.0),
        Point3::new(21.0, 0.0, 0.0),
        Point3::new(20.0, 1.0, 0.0),
    ]);
    mesh.indices.extend([base, base + 1, base + 2]);
    let report = topology(&mesh).unwrap();
    let kinds: Vec<(SurfaceKind, usize)> = report
        .components
        .iter()
        .map(|c| (c.surface, c.boundary_loops))
        .collect();
    assert_eq!(
        kinds,
        [
            (SurfaceKind::Orientable { genus: 0 }, 0),
            (SurfaceKind::Orientable { genus: 1 }, 0),
            (SurfaceKind::Orientable { genus: 0 }, 1),
        ]
    );
    let total: usize = report.components.iter().map(|c| c.triangles.len()).sum();
    assert_eq!(total, mesh.indices.len() / 3);
}

#[test]
fn non_manifold_meshes_are_refused() {
    // Two voxels sharing only an edge: that edge is on four triangles.
    assert!(matches!(
        topology(&voxels(&[[0, 0, 0], [1, 1, 0]])),
        Err(TopologyError::NonManifold { edges: 1, .. })
    ));
    // Two voxels sharing only a corner: the corner has two fans.
    assert_eq!(
        topology(&voxels(&[[0, 0, 0], [1, 1, 1]])),
        Err(TopologyError::NonManifold {
            edges: 0,
            vertices: 1
        })
    );
    // Three triangles on one edge.
    let fin = TriMesh::new(
        vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
        ],
        vec![0, 1, 2, 1, 0, 3, 0, 1, 4],
    );
    assert!(matches!(
        topology(&fin),
        Err(TopologyError::NonManifold { edges: 1, .. })
    ));
}

#[test]
fn malformed_triangles_are_refused() {
    let p = vec![Point3::new(0.0, 0.0, 0.0); 3];
    assert_eq!(
        topology(&TriMesh::new(p.clone(), vec![0, 1, 1])),
        Err(TopologyError::DegenerateTriangle { triangle: 0 })
    );
    assert!(matches!(
        topology(&TriMesh::new(p, vec![0, 1, 3])),
        Err(TopologyError::IndexOutOfRange { vertex: 3, .. })
    ));
}
