//! Deformation by handles (#132): rigid motions go through, bends keep lengths, and what is held stays.

use std::f64::consts::PI;

use axiolid_core::{Mat3, Point3, Vec3};
use axiolid_mesh::TriMesh;
use axiolid_refine::deform::{deform, DeformError, DeformOptions};

/// A bar along `x` with a square section, open at neither end.
fn bar(long: usize, wide: usize, step: f64) -> TriMesh {
    let mut positions: Vec<Point3> = Vec::new();
    let mut indices = Vec::new();
    let mut at = std::collections::HashMap::new();
    let mut vertex = |i: usize, j: usize, k: usize| {
        *at.entry((i, j, k)).or_insert_with(|| {
            positions.push(Vec3::new(i as f64, j as f64, k as f64) * step);
            (positions.len() - 1) as u32
        })
    };
    let mut quad = |a: u32, b: u32, c: u32, d: u32| indices.extend([a, b, c, a, c, d]);
    for i in 0..long {
        for j in 0..wide {
            let w = wide;
            quad(
                vertex(i, j, 0),
                vertex(i, j + 1, 0),
                vertex(i + 1, j + 1, 0),
                vertex(i + 1, j, 0),
            );
            quad(
                vertex(i, j, w),
                vertex(i + 1, j, w),
                vertex(i + 1, j + 1, w),
                vertex(i, j + 1, w),
            );
            quad(
                vertex(i, 0, j),
                vertex(i + 1, 0, j),
                vertex(i + 1, 0, j + 1),
                vertex(i, 0, j + 1),
            );
            quad(
                vertex(i, w, j),
                vertex(i, w, j + 1),
                vertex(i + 1, w, j + 1),
                vertex(i + 1, w, j),
            );
        }
    }
    for j in 0..wide {
        for k in 0..wide {
            let l = long;
            quad(
                vertex(0, j, k),
                vertex(0, j, k + 1),
                vertex(0, j + 1, k + 1),
                vertex(0, j + 1, k),
            );
            quad(
                vertex(l, j, k),
                vertex(l, j + 1, k),
                vertex(l, j + 1, k + 1),
                vertex(l, j, k + 1),
            );
        }
    }
    TriMesh::new(positions, indices)
}

fn volume(mesh: &TriMesh) -> f64 {
    let at = |v: u32| mesh.positions[v as usize];
    mesh.indices
        .chunks(3)
        .map(|t| at(t[0]).dot(at(t[1]).cross(at(t[2]))) / 6.0)
        .sum()
}

fn ends(
    mesh: &TriMesh,
    pick: impl Fn(Point3) -> bool,
    to: impl Fn(Point3) -> Point3,
) -> Vec<(u32, Point3)> {
    let all = mesh.positions.iter().enumerate().filter(|(_, p)| pick(**p));
    all.map(|(k, p)| (k as u32, to(*p))).collect()
}

/// Three vertices moved rigidly take all the others with them, however far and however turned.
#[test]
fn a_rigid_motion_moves_all_of_it() {
    let mesh = bar(12, 3, 0.25);
    for (angle, by) in [
        (0.4, Vec3::X),
        (3.0, Vec3::new(4.0e5, -5.0e6, 100.0)),
        (PI, Vec3::ZERO),
    ] {
        let turn = Mat3::from_axis_angle(Vec3::new(1.0, -2.0, 0.7).normalize(), angle);
        let to = |p: Point3| turn * p + by;
        let handles: Vec<(u32, Point3)> = [0, 17, 90]
            .map(|k: u32| (k, to(mesh.positions[k as usize])))
            .to_vec();
        let (made, report) = deform(&mesh, &handles, DeformOptions::default()).expect("moved");
        let near = 1e-9 * (1.0 + by.length());
        for (p, q) in mesh.positions.iter().zip(&made.positions) {
            assert!(q.distance(to(*p)) < near, "{angle}: {}", q.distance(to(*p)));
        }
        assert!(
            report.settled && report.energy < 1e-9 * near.max(1.0),
            "{report:?}"
        );
        assert_eq!(made.indices, mesh.indices);
    }
}

/// One end held and the other turned by a quarter or a half: the bar bends or twists, its edges as long
/// as they were but for a few parts in a hundred, and its volume with them.
#[test]
fn a_bent_bar_keeps_its_lengths() {
    let mesh = bar(40, 4, 0.1);
    let long = 4.0;
    let last = |p: Point3| p.x < 0.15 || p.x > long - 0.15;
    // Bent to an arc whose middle line keeps its length, and twisted about it.
    let bent = |angle: f64| {
        move |p: Point3| {
            if p.x < 0.15 {
                return p;
            }
            let r = long / angle;
            let end = Vec3::new(r * angle.sin(), 0.0, r * (1.0 - angle.cos()));
            let turn = Mat3::from_rotation_y(-angle);
            end + turn * (p - Vec3::new(long, 0.0, 0.2)) + Vec3::Z * 0.2
        }
    };
    let twisted = |p: Point3| {
        let axis = Vec3::new(p.x, 0.2, 0.2);
        if p.x < 0.15 {
            p
        } else {
            axis + Mat3::from_rotation_x(1.5) * (p - axis)
        }
    };
    let cases: [(&str, Vec<(u32, Point3)>); 3] = [
        ("quarter", ends(&mesh, last, bent(PI / 2.0))),
        ("half", ends(&mesh, last, bent(PI))),
        ("twist", ends(&mesh, last, twisted)),
    ];
    for (what, handles) in cases {
        let (made, report) = deform(
            &mesh,
            &handles,
            DeformOptions {
                max_turns: 2000,
                ..DeformOptions::default()
            },
        )
        .expect("bent");
        assert!(report.settled, "{what}: {report:?}");
        for &(v, place) in &handles {
            assert_eq!(made.positions[v as usize], place);
        }
        let mut worst: f64 = 0.0;
        for t in mesh.indices.chunks(3) {
            for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                let long = |m: &TriMesh| m.positions[a as usize].distance(m.positions[b as usize]);
                worst = worst.max((long(&made) / long(&mesh) - 1.0).abs());
            }
        }
        assert!(worst < 0.25, "{what}: {worst}");
        assert!(
            (volume(&made) / volume(&mesh) - 1.0).abs() < 0.05,
            "{what}: {}",
            volume(&made)
        );
        // Fewer turns leave more energy.
        let few = DeformOptions {
            max_turns: 2,
            ..DeformOptions::default()
        };
        let (_, early) = deform(&mesh, &handles, few).expect("bent");
        assert!(
            !early.settled && early.turns == 2 && early.energy > report.energy,
            "{what}"
        );
        // And the same again, to the last bit.
        let again = deform(
            &mesh,
            &handles,
            DeformOptions {
                max_turns: 2000,
                ..DeformOptions::default()
            },
        )
        .expect("bent");
        assert_eq!(again.0.positions, made.positions);
    }
}

/// The places found are those of least energy: moving any vertex, however the rotations then turn, costs.
#[test]
fn no_place_nearby_is_better() {
    let mesh = bar(10, 2, 0.25);
    let handles = ends(
        &mesh,
        |p| p.x < 0.1 || p.x > 2.4,
        |p| {
            if p.x < 0.1 {
                p
            } else {
                p + Vec3::new(-0.6, 0.3, 0.5)
            }
        },
    );
    let options = DeformOptions {
        tolerance: 1e-13,
        max_turns: 20_000,
    };
    let (made, report) = deform(&mesh, &handles, options).expect("pulled");
    let free = (0..mesh.positions.len() as u32).filter(|v| handles.iter().all(|h| h.0 != *v));
    for v in free.step_by(7) {
        for by in [Vec3::X, Vec3::Y, Vec3::Z] {
            for step in [1e-3, -1e-3] {
                // All but the one held where they came to: what is left to turn is the rotations.
                let all: Vec<(u32, Point3)> = (0..mesh.positions.len() as u32)
                    .map(|w| {
                        (
                            w,
                            made.positions[w as usize]
                                + if w == v { by * step } else { Vec3::ZERO },
                        )
                    })
                    .collect();
                let (_, other) = deform(&mesh, &all, options).expect("measured");
                assert!(
                    other.energy > report.energy,
                    "{v}: {} {}",
                    other.energy,
                    report.energy
                );
            }
        }
    }
}

/// A second piece without a handle stays where it is, to the last bit, and is counted.
#[test]
fn pieces_apart_stay() {
    let one = bar(6, 2, 0.5);
    let count = one.positions.len();
    let mut both = one.clone();
    both.positions
        .extend(one.positions.iter().map(|p| *p + Vec3::Y * 9.0));
    both.indices
        .extend(one.indices.iter().map(|i| i + count as u32));
    let handles: Vec<(u32, Point3)> = (0..4)
        .map(|k| (k, one.positions[k as usize] + Vec3::Z))
        .collect();
    let (made, report) = deform(&both, &handles, DeformOptions::default()).expect("moved");
    assert_eq!(report.untouched, count);
    assert_eq!(made.positions[count..], both.positions[count..]);
    assert!(made.positions[..count]
        .iter()
        .zip(&one.positions)
        .all(|(q, p)| q.distance(*p + Vec3::Z) < 1e-9));
}

#[test]
fn what_cannot_be_deformed_is_refused() {
    let mesh = bar(3, 1, 1.0);
    let refused = |mesh: &TriMesh, handles: &[(u32, Point3)]| {
        deform(mesh, handles, DeformOptions::default()).unwrap_err()
    };
    assert_eq!(refused(&mesh, &[]), DeformError::NoHandle);
    assert_eq!(
        refused(&mesh, &[(999, Point3::ZERO)]),
        DeformError::UnknownVertex { vertex: 999 }
    );
    assert_eq!(
        refused(&mesh, &[(1, Point3::ZERO), (1, Point3::ZERO)]),
        DeformError::HandleTwice { vertex: 1 }
    );
    assert_eq!(
        refused(&mesh, &[(1, Point3::splat(f64::NAN))]),
        DeformError::NonFinite
    );
    let flat = TriMesh::new(
        vec![Point3::ZERO, Point3::X, Point3::X * 2.0],
        vec![0, 1, 2],
    );
    assert_eq!(
        refused(&flat, &[(0, Point3::ZERO)]),
        DeformError::DegenerateTriangle { triangle: 0 }
    );
    let astray = TriMesh::new(vec![Point3::ZERO, Point3::X], vec![0, 1, 2]);
    assert_eq!(
        refused(&astray, &[(0, Point3::ZERO)]),
        DeformError::DegenerateTriangle { triangle: 0 }
    );
}
