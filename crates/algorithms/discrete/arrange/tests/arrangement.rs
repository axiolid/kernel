//! Meshes cut where they meet, against volumes known in closed form and winding numbers summed up
//! by hand.

use std::collections::HashMap;

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Aabb, Point3, Tolerance, Vec3};
use axiolid_exact_arrangement::PairBudget;
use axiolid_mesh::TriMesh;
use axiolid_mesh_arrangement::{clip, half_space, resolve, split, MeshArrangement, Place, Side};

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::METRE)
}

fn budget() -> PairBudget {
    PairBudget::new(10_000_000, "pairs")
}

fn arranged(meshes: &[&TriMesh]) -> MeshArrangement {
    MeshArrangement::new(meshes, &mut budget(), &options()).expect("an arrangement")
}

fn cuboid(lo: Point3, hi: Point3) -> TriMesh {
    let at = |k: usize| {
        let pick = |bit: usize, axis: usize| {
            if k >> bit & 1 == 1 {
                hi[axis]
            } else {
                lo[axis]
            }
        };
        Point3::new(pick(0, 0), pick(1, 1), pick(2, 2))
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
    TriMesh::new(
        (0..8).map(at).collect(),
        faces.into_iter().flatten().collect(),
    )
}

fn turned(mesh: &TriMesh, axis: Vec3, angle: f64) -> TriMesh {
    let by = axiolid_core::Transform3::from_axis_angle(axis.normalize(), angle);
    let positions = mesh
        .positions
        .iter()
        .map(|&p| by.transform_point3(p))
        .collect();
    TriMesh::new(positions, mesh.indices.clone())
}

fn corners(mesh: &TriMesh) -> impl Iterator<Item = [Point3; 3]> + '_ {
    mesh.indices
        .as_chunks::<3>()
        .0
        .iter()
        .map(|t| [0, 1, 2].map(|k| mesh.positions[t[k] as usize]))
}

fn volume(mesh: &TriMesh) -> f64 {
    corners(mesh).map(|[a, b, c]| a.dot(b.cross(c)) / 6.0).sum()
}

fn area(mesh: &TriMesh) -> f64 {
    corners(mesh)
        .map(|[a, b, c]| (b - a).cross(c - a).length() / 2.0)
        .sum()
}

/// Every side of a triangle runs as often one way as the other.
fn closed(mesh: &TriMesh) -> bool {
    let mut sides: HashMap<[u32; 2], i32> = HashMap::new();
    for t in mesh.indices.as_chunks::<3>().0.iter() {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *sides.entry([a.min(b), a.max(b)]).or_default() += if a < b { 1 } else { -1 };
        }
    }
    sides.values().all(|&n| n == 0)
}

const UNION: fn(&[i32]) -> bool = |w| w[0] > 0 || w[1] > 0;
const BOTH: fn(&[i32]) -> bool = |w| w[0] > 0 && w[1] > 0;
const LESS: fn(&[i32]) -> bool = |w| w[0] > 0 && w[1] <= 0;

/// Boxes on a grid, so that faces, edges and corners fall on each other in every way.
#[test]
fn boxes_on_a_grid_combine_to_the_volumes_they_have() {
    let mut state = 7u64;
    let mut below = |n: u64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((state >> 33) % n) as f64
    };
    let mut touching = 0;
    for case in 0..300 {
        let mut place = || {
            let lo = Point3::new(below(4), below(4), below(4));
            (
                lo,
                lo + Vec3::new(1.0 + below(3), 1.0 + below(3), 1.0 + below(3)),
            )
        };
        let ((a_lo, a_hi), (b_lo, b_hi)) = (place(), place());
        let (a, b) = (cuboid(a_lo, a_hi), cuboid(b_lo, b_hi));
        let shared = (a_hi.min(b_hi) - a_lo.max(b_lo)).max(Vec3::ZERO);
        let both = shared.x * shared.y * shared.z;
        let (va, vb) = (volume(&a), volume(&b));
        let all = arranged(&[&a, &b]);
        touching += usize::from(all.cells().any(|cell| cell.covers.len() > 1));
        for (rule, expected) in [(UNION, va + vb - both), (BOTH, both), (LESS, va - both)] {
            let out = all.solid(rule);
            assert!(closed(&out.mesh), "{case}");
            assert_eq!(out.collapsed, 0);
            assert!(
                (volume(&out.mesh) - expected).abs() < 1e-12,
                "{case}: {expected}"
            );
        }
        // Whole edges and corners only: no corner of one cell lies inside a side of another.
        let at = |k: u32| all.points()[k as usize];
        let used: Vec<u32> = all.cells().flat_map(|cell| cell.corners).collect();
        for cell in all.cells() {
            for i in 0..3 {
                let (from, to) = (at(cell.corners[i]), at(cell.corners[(i + 1) % 3]));
                assert!(
                    !used.iter().any(|&k| {
                        let p = at(k);
                        p != from
                            && p != to
                            && (p - from).length() + (to - p).length() - (to - from).length()
                                < 1e-12
                    }),
                    "{case}"
                );
            }
        }
        // What is in and out of the other box, and on it, is all of the first.
        let mut parts = 0.0;
        for place in [Place::Inside, Place::Outside, Place::With, Place::Against] {
            parts += area(
                &all.part(0, |cell, cover| cell.place(cover, 1) == place)
                    .mesh,
            );
        }
        assert!((parts - area(&a)).abs() < 1e-12);
    }
    assert!(touching > 60, "{touching}");
}

/// A cube turned about its middle: what it and the unit cube share is symmetric, so the volumes add
/// up, and so do those of the two differences.
#[test]
fn turned_cubes_cut_each_other_and_fit_together_again() {
    let cube = cuboid(Point3::splat(-1.0), Point3::splat(1.0));
    let mut cells = 0;
    for step in 1..40 {
        let axis = Vec3::new(1.0, 0.3 * f64::from(step % 5), 0.2 * f64::from(step % 3));
        let other = turned(&cube, axis, 0.04 * f64::from(step));
        let all = arranged(&[&cube, &other]);
        cells += all.cell_count();
        let [both, less, more, union] = [
            all.solid(BOTH),
            all.solid(LESS),
            all.solid(|w| w[1] > 0 && w[0] <= 0),
            all.solid(UNION),
        ];
        for one in [&both, &less, &more, &union] {
            assert!(closed(&one.mesh), "{step}");
        }
        let [both, less, more, union] = [both, less, more, union].map(|one| volume(&one.mesh));
        assert!((both + less - 8.0).abs() < 1e-12, "{step}: {both} {less}");
        assert!((less - more).abs() < 1e-12, "{step}: {less} {more}");
        assert!((union - both - less - more).abs() < 1e-12);
        assert!(both > 4.0 && both < 8.0 - 1e-6);
    }
    assert!(cells > 39 * 24);
}

#[test]
fn a_surface_on_another_says_which_way_it_faces() {
    // One zero written both ways is one place.
    let mut cube = cuboid(Point3::ZERO, Point3::ONE);
    for p in cube.positions.iter_mut().skip(3) {
        *p = Point3::from(p.to_array().map(|v| if v == 0.0 { -0.0 } else { v }));
    }
    let same = cuboid(Point3::ZERO, Point3::ONE);
    let mut turned = same.clone();
    for t in turned.indices.as_chunks_mut::<3>().0 {
        t.swap(0, 1);
    }
    let all = arranged(&[&cube, &same]);
    assert_eq!(all.cell_count(), 12);
    assert_eq!(
        all.part(0, |cell, cover| cell.place(cover, 1) == Place::With)
            .sources
            .len(),
        12
    );
    let all = arranged(&[&turned, &cube]);
    assert_eq!(
        all.part(0, |cell, cover| cell.place(cover, 1) == Place::Against)
            .sources
            .len(),
        12
    );
}

/// Two sheets in one plane, side by side and not sharing a corner.
#[test]
fn a_sheet_beside_another_is_cut_at_its_corners() {
    let sheet = |x: [f64; 2], y: [f64; 2]| {
        let at = |i: usize, j: usize| Point3::new(x[i], y[j], 1.0);
        TriMesh::new(
            vec![at(0, 0), at(1, 0), at(1, 1), at(0, 1)],
            vec![0, 1, 2, 0, 2, 3],
        )
    };
    let all = arranged(&[
        &sheet([0.0, 2.0], [0.0, 1.0]),
        &sheet([2.0, 4.0], [0.25, 0.75]),
    ]);
    let wide = all.part(0, |_, _| true);
    for y in [0.25, 0.75] {
        assert!(wide.mesh.positions.contains(&Point3::new(2.0, y, 1.0)));
    }
    assert_eq!(area(&wide.mesh), 2.0);
}

/// Many solids at once, and rules no pair of operations gives in one step.
#[test]
fn a_rule_takes_any_number_of_solids() {
    let bars: Vec<TriMesh> = (0..3)
        .map(|axis| {
            let mut hi = Point3::splat(0.5);
            hi[axis] = 2.0;
            cuboid(-hi, hi)
        })
        .collect();
    let all = arranged(&[&bars[0], &bars[1], &bars[2]]);
    let of = |rule: &dyn Fn(&[i32]) -> bool| volume(&all.solid(rule).mesh);
    assert!((of(&|w| w.iter().any(|&w| w > 0)) - 10.0).abs() < 1e-12);
    assert!((of(&|w| w.iter().sum::<i32>() >= 2) - 1.0).abs() < 1e-12);
    assert!((of(&|w| w.iter().sum::<i32>() == 1) - 9.0).abs() < 1e-12);
}

/// A sheet wider than the box it goes through.
fn sheet(z: f64, tilt: f64) -> TriMesh {
    let n = 7;
    let at = |i: u32| -4.0 + 8.0 * f64::from(i) / f64::from(n);
    let positions = (0..=n).flat_map(|j| {
        (0..=n).map(move |i| Point3::new(at(i), at(j), z + tilt * at(i) + 0.1 * (at(j)).sin()))
    });
    let quad = |i: u32, j: u32| {
        let k = j * (n + 1) + i;
        [k, k + 1, k + n + 2, k, k + n + 2, k + n + 1]
    };
    let indices = (0..n).flat_map(|j| (0..n).flat_map(move |i| quad(i, j)));
    TriMesh::new(positions.collect(), indices.collect())
}

#[test]
fn an_open_sheet_splits_a_box_and_a_box_clips_a_sheet() {
    let cube = cuboid(Point3::splat(-1.0), Point3::splat(1.0));
    let cutter = sheet(0.123, 0.2);
    let pieces = split(&cube, &cutter, &mut budget(), &options()).unwrap();
    assert_eq!(pieces.len(), 2);
    let total: f64 = pieces.iter().map(|p| area(&p.mesh)).sum();
    assert!((total - 24.0).abs() < 1e-12);
    assert!(pieces
        .iter()
        .all(|p| p.sources.iter().all(|s| s[0] == 0 && s[1] < 12)));

    let inside = clip(&cutter, &cube, Side::Inside, &mut budget(), &options()).unwrap();
    let outside = clip(&cutter, &cube, Side::Outside, &mut budget(), &options()).unwrap();
    assert!((area(&inside.mesh) + area(&outside.mesh) - area(&cutter)).abs() < 1e-12);
    let within = |p: &Point3| p.abs().max_element() <= 1.0 + 1e-15;
    assert!(inside.mesh.positions.iter().all(within));
    assert!(inside.mesh.positions.iter().any(|p| p.x == 1.0));
    // The hole in the outer part is the inner part's outline: with it, the sheet is whole.
    assert_eq!(
        split(&cutter, &cube, &mut budget(), &options())
            .unwrap()
            .len(),
        2
    );

    // One that ends inside cuts a slit and leaves one piece.
    let half = cuboid(
        Point3::new(0.0, -2.0, 0.1),
        Point3::new(3.0, 2.0, 0.1000001),
    );
    let slit = TriMesh::new(half.positions.clone(), half.indices[..6].to_vec());
    let one = split(&cube, &slit, &mut budget(), &options()).unwrap();
    assert_eq!(one.len(), 1);
    assert!((area(&one[0].mesh) - 24.0).abs() < 1e-12);
    // A boundary is no surface of a solid.
    let refused = clip(&cube, &cutter, Side::Inside, &mut budget(), &options());
    assert!(matches!(refused, Err(GeomError::NotManifold(_))));
}

#[test]
fn a_half_space_takes_what_is_behind_its_plane() {
    let cube = cuboid(Point3::splat(-1.0), Point3::splat(1.0));
    let about = Aabb {
        min: Point3::splat(-1.0),
        max: Point3::splat(1.0),
    };
    for (through, normal, behind) in [
        (Point3::new(0.0, 0.0, 0.25), Vec3::Z, 5.0),
        (Point3::new(0.5, 7.0, -3.0), -Vec3::X, 2.0),
        // A corner off: its three edges are cut 0.5 from it.
        (Point3::new(1.0, 1.0, 0.5), Vec3::ONE, 8.0 - 0.125 / 6.0),
    ] {
        let half = half_space(through, normal, &about).unwrap();
        let all = arranged(&[&cube, &half]);
        let [kept, gone] = [all.solid(BOTH), all.solid(LESS)];
        assert!(closed(&kept.mesh) && closed(&gone.mesh));
        assert!((volume(&kept.mesh) - behind).abs() < 1e-12, "{normal}");
        assert!(
            (volume(&gone.mesh) - 8.0 + behind).abs() < 1e-12,
            "{normal}"
        );
        let skin = clip(&cube, &half, Side::Inside, &mut budget(), &options()).unwrap();
        assert!(area(&skin.mesh) < area(&kept.mesh));
    }
    assert!(half_space(Point3::ZERO, Vec3::ZERO, &about).is_err());
}

/// Two boxes in one mesh that overlap, one within them, and one turned inside out.
#[test]
fn a_solid_that_crosses_itself_is_made_one_that_does_not() {
    let boxes = [
        cuboid(Point3::ZERO, Point3::splat(2.0)),
        cuboid(Point3::splat(1.0), Point3::splat(3.0)),
        cuboid(Point3::splat(0.5), Point3::splat(1.5)),
    ];
    let mut one = TriMesh::new(Vec::new(), Vec::new());
    for part in &boxes {
        let from = one.positions.len() as u32;
        one.positions.extend(&part.positions);
        one.indices.extend(part.indices.iter().map(|k| k + from));
    }
    let out = resolve(&one, &mut budget(), &options()).unwrap();
    assert!(closed(&out.mesh));
    assert!((volume(&out.mesh) - 15.0).abs() < 1e-12);
    let again = resolve(&out.mesh, &mut budget(), &options()).unwrap();
    assert_eq!(volume(&again.mesh), volume(&out.mesh));
    // What faces inward winds the other way round and has no inside.
    for t in one.indices.as_chunks_mut::<3>().0 {
        t.swap(1, 2);
    }
    assert!(resolve(&one, &mut budget(), &options())
        .unwrap()
        .mesh
        .indices
        .is_empty());
}

/// Every winding number against the sum of the solid angles, beside every cell.
#[test]
fn winding_numbers_are_those_the_solid_angles_give() {
    let cube = cuboid(Point3::splat(-1.0), Point3::splat(1.0));
    let mut twice = turned(&cube, Vec3::new(1.0, 2.0, 0.5), 0.7);
    let from = twice.positions.len() as u32;
    twice
        .positions
        .extend(cube.positions.iter().map(|&p| p * 0.9 + Vec3::splat(0.35)));
    twice.indices.extend(cube.indices.iter().map(|k| k + from));
    let meshes = [&cube, &twice];
    let all = arranged(&meshes);
    let mut most = 0;
    for cell in all.cells() {
        let [a, b, c] = cell.corners.map(|k| all.points()[k as usize]);
        let up = (b - a).cross(c - a);
        if up.length() < 1e-4 {
            continue;
        }
        let middle = (a + b + c) / 3.0;
        for (at, found) in [(1e-7, cell.above), (-1e-7, cell.below)] {
            let at = middle + up.normalize() * at;
            for (mesh, &found) in meshes.iter().zip(found) {
                let angle: f64 = corners(mesh)
                    .map(|t| {
                        let [p, q, r] = t.map(|p| (p - at).normalize());
                        let bottom = 1.0 + p.dot(q) + q.dot(r) + r.dot(p);
                        2.0 * p.dot(q.cross(r)).atan2(bottom)
                    })
                    .sum();
                let wound = angle / (4.0 * std::f64::consts::PI);
                assert!(
                    (wound - f64::from(found)).abs() < 1e-3,
                    "{wound} {found} at {at}"
                );
                most = most.max(found);
            }
        }
    }
    assert_eq!(most, 2);
}

#[test]
fn what_cannot_be_cut_is_refused_and_flat_triangles_are_named() {
    let cube = cuboid(Point3::ZERO, Point3::ONE);
    let mut lost = cube.clone();
    lost.indices[4] = 99;
    let mut wild = cube.clone();
    wild.positions[3].y = f64::NAN;
    let mut ragged = cube.clone();
    ragged.indices.pop();
    for bad in [&lost, &wild, &ragged] {
        let refused = MeshArrangement::new(&[&cube, bad], &mut budget(), &options());
        assert!(matches!(refused, Err(GeomError::InvalidInput(_))));
    }
    let mut none = PairBudget::new(5, "pairs");
    let refused = MeshArrangement::new(&[&cube], &mut none, &options());
    assert!(matches!(refused, Err(GeomError::BudgetExceeded { .. })));

    // A side with a corner in it on one side only, closed by a triangle in a line.
    let mut cracked = cube.clone();
    cracked.positions.push(Point3::new(0.5, 0.0, 0.0));
    cracked.indices.splice(12..15, [0, 8, 4, 8, 1, 4, 0, 1, 8]);
    let all = arranged(&[&cracked]);
    assert_eq!(all.flat_triangles(), 1);
    let out = all.solid(|w| w[0] > 0);
    assert!(closed(&out.mesh));
    assert!((volume(&out.mesh) - 1.0).abs() < 1e-15);
    assert_eq!(arranged(&[]).cell_count(), 0);
}
