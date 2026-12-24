//! Quadric simplification (#207, #208).
//!
//! The deviation is held against the mesh by the kernel's certified Hausdorff distance, asked
//! again here, and topology and volume by its audits. What stays and what goes is written from
//! the shapes: the corners of a box, the ridge of a roof, the rim of a patch.

use axiolid_core::{Point3, Scalar, Tolerance};
use axiolid_decimate::{decimate, simplify, DecimateTarget, SimplifyError, SimplifyOptions};
use axiolid_measure::{hausdorff_distance, volume_properties};
use axiolid_mesh::{audit_mesh, HalfedgeMesh, TriMesh};

/// A grid of `n x m` cells, its vertices where `at` puts them.
fn patch(n: u32, m: u32, at: impl Fn(Scalar, Scalar) -> Point3) -> TriMesh {
    let positions = (0..=m)
        .flat_map(|j| (0..=n).map(move |i| (i, j)))
        .map(|(i, j)| at(f64::from(i) / f64::from(n), f64::from(j) / f64::from(m)))
        .collect();
    let mut indices = Vec::new();
    for j in 0..m {
        for i in 0..n {
            let a = j * (n + 1) + i;
            let (b, c, d) = (a + 1, a + n + 2, a + n + 1);
            indices.extend([a, b, c, a, c, d]);
        }
    }
    TriMesh::new(positions, indices)
}

/// A closed surface of `n x m` cells round and along, `at` an angle and a height in `0..=1`,
/// with a fan at either end.
fn turned(n: u32, m: u32, at: impl Fn(Scalar, Scalar) -> Point3) -> TriMesh {
    let mut positions: Vec<Point3> = (0..=m)
        .flat_map(|j| (0..n).map(move |i| (i, j)))
        .map(|(i, j)| {
            at(
                core::f64::consts::TAU * f64::from(i) / f64::from(n),
                f64::from(j) / f64::from(m),
            )
        })
        .collect();
    let mut indices = Vec::new();
    for j in 0..m {
        for i in 0..n {
            let next = (i + 1) % n;
            let (a, b, c, d) = (j * n + i, j * n + next, (j + 1) * n + next, (j + 1) * n + i);
            indices.extend([a, b, c, a, c, d]);
        }
    }
    let (low, high) = (positions.len() as u32, positions.len() as u32 + 1);
    let centre = |ring: u32, positions: &[Point3]| -> Point3 {
        (0..n)
            .map(|i| positions[(ring * n + i) as usize])
            .sum::<Point3>()
            / f64::from(n)
    };
    let ends = [centre(0, &positions), centre(m, &positions)];
    positions.extend(ends);
    for i in 0..n {
        let next = (i + 1) % n;
        indices.extend([next, i, low, m * n + i, m * n + next, high]);
    }
    TriMesh::new(positions, indices)
}

/// A box from `low` to `high`, each face `n x n` cells, welded.
fn divided_box(low: Point3, high: Point3, n: u32) -> TriMesh {
    let mut positions: Vec<Point3> = Vec::new();
    let mut indices = Vec::new();
    for axis in 0..3 {
        let (u, w) = ((axis + 1) % 3, (axis + 2) % 3);
        for far in [false, true] {
            let face = patch(n, n, |s, t| {
                let mut p = if far { high } else { low };
                p[u] = low[u] + (high[u] - low[u]) * s;
                p[w] = low[w] + (high[w] - low[w]) * t;
                p
            });
            for t in face.triangles() {
                let mut t = t.map(|i| {
                    let p = face.positions[i as usize];
                    let known = positions.iter().position(|q| q.distance(p) < 1e-6);
                    known.unwrap_or_else(|| {
                        positions.push(p);
                        positions.len() - 1
                    }) as u32
                });
                if !far {
                    t.swap(1, 2);
                }
                indices.extend(t);
            }
        }
    }
    TriMesh::new(positions, indices)
}

/// Simplify, and check all that is promised whatever the mesh.
fn checked(mesh: &TriMesh, options: SimplifyOptions) -> TriMesh {
    let (out, report) = simplify(mesh, &options).unwrap();
    eprintln!(
        "N {} -> {}",
        report.input_triangles, report.output_triangles
    );
    assert_eq!(report.input_triangles, mesh.triangle_count());
    assert_eq!(report.output_triangles, out.triangle_count());
    assert!(report.deviation <= options.max_deviation, "{report:?}");
    let apart = hausdorff_distance(mesh, &out, 1e-3 * options.max_deviation).unwrap();
    assert!(
        apart.distance.lower <= report.deviation,
        "{apart:?} {report:?}"
    );
    // The same surface: as many holes, and of the same Euler characteristic.
    let [before, after] = [mesh, &out].map(|m| HalfedgeMesh::from_tri_mesh(m).unwrap());
    assert_eq!(before.boundary_loops().len(), after.boundary_loops().len());
    assert_eq!(before.euler_characteristic(), after.euler_characteristic());
    assert_eq!(
        after.vertices().filter(|&v| after.is_isolated(v)).count(),
        0
    );
    let again = simplify(mesh, &options).unwrap();
    assert_eq!((out.clone(), report), again);
    out
}

fn volume(mesh: &TriMesh) -> Scalar {
    volume_properties(mesh, Tolerance::METRE)
        .unwrap()
        .signed_volume
}

#[test]
fn a_divided_box_comes_down_to_its_corners() {
    for middle in [Point3::ZERO, Point3::new(450_012.0, 5_599_993.0, 120.0)] {
        let half = Point3::new(3.0, 0.15, 1.35);
        let mesh = divided_box(middle - half, middle + half, 9);
        assert_eq!(mesh.triangle_count(), 972);
        let out = checked(&mesh, SimplifyOptions::new(1e-4));
        assert_eq!((out.positions.len(), out.triangle_count()), (8, 12));
        assert!(audit_mesh(&out, Tolerance::METRE).is_closed_two_manifold());
        assert!((volume(&out) - 6.0 * 0.3 * 2.7).abs() < 1e-6);
    }
}

/// On a curved surface the triangles left are few for the deviation, and less of it is spent at
/// the same number of triangles than by collapsing short edges to their middles.
#[test]
fn quadrics_spend_less_deviation_than_middles_at_the_same_budget() {
    let pear = turned(48, 40, |angle, t| {
        let bend = core::f64::consts::PI * (0.04 + 0.92 * t);
        let radius = bend.sin() * (1.0 - 0.35 * bend.cos());
        Point3::new(
            radius * angle.cos(),
            radius * angle.sin(),
            -1.4 * bend.cos(),
        )
    });
    let mesh = &pear;
    assert!(audit_mesh(mesh, Tolerance::METRE).is_closed_two_manifold());
    for budget in [2000, 1200, 700] {
        let (middles, _) = decimate(
            mesh,
            DecimateTarget::TriangleBudget(budget),
            Tolerance::new(0.5, 1e-9).unwrap(),
        )
        .unwrap();
        let out = checked(
            mesh,
            SimplifyOptions::new(0.5).with_triangle_budget(middles.triangle_count()),
        );
        assert!(out.triangle_count() <= middles.triangle_count());
        assert!(
            out.triangle_count() + 2 > middles.triangle_count(),
            "no fewer than asked"
        );
        let off = |m: &TriMesh| hausdorff_distance(mesh, m, 1e-5).unwrap().distance.upper;
        assert!(
            off(&out) < 0.7 * off(&middles),
            "{budget}: {} {}",
            off(&out),
            off(&middles)
        );
    }
    // A hundredth of the pear's size is a tenth of its triangles.
    let out = checked(mesh, SimplifyOptions::new(0.02));
    assert!(out.triangle_count() < 400, "{}", out.triangle_count());
    assert!((volume(&out) / volume(mesh) - 1.0).abs() < 0.02);
}

fn wavy(s: Scalar, t: Scalar) -> Point3 {
    Point3::new(6.0 * s, 4.0 * t, 0.3 * (4.0 * s).sin() * (3.0 * t).cos())
}

/// The rim stays bit for bit where it is pinned, and to within the deviation where it is not.
#[test]
fn a_pinned_boundary_does_not_move() {
    let mesh = patch(24, 16, wavy);
    let rim = |m: &TriMesh| -> Vec<[u64; 3]> {
        let mesh = HalfedgeMesh::from_tri_mesh(m).unwrap();
        let start = mesh.boundary_loops()[0];
        let mut rim: Vec<[u64; 3]> = mesh
            .loop_halfedges(start)
            .map(|h| mesh.position(mesh.source(h)).to_array().map(f64::to_bits))
            .collect();
        let first = (0..rim.len()).min_by_key(|&k| rim[k]).unwrap();
        rim.rotate_left(first);
        rim
    };
    let pinned = checked(&mesh, SimplifyOptions::new(0.05).with_pinned_boundary());
    assert_eq!(rim(&pinned), rim(&mesh));
    assert_eq!(rim(&mesh).len(), 80);
    assert!(pinned.triangle_count() < 250, "{}", pinned.triangle_count());
    let free = checked(&mesh, SimplifyOptions::new(0.05));
    assert!(rim(&free).len() < 30);
    assert!(free.triangle_count() < pinned.triangle_count());
    // It still runs through the patch's four corners.
    for (s, t) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)] {
        assert!(free.positions.contains(&wavy(s, t)));
    }
}

/// On flat ground a triangle turned over lies on the others and no distance shows it: the
/// triangles left cover what they did, once, round a bay and a hole.
#[test]
fn no_triangle_is_turned_over() {
    let mut mesh = patch(20, 14, |s, t| {
        // Unevenly divided, so that no diagonal is as good as the next.
        let bent = |x: Scalar| x + 0.02 * (9.0 * x).sin();
        Point3::new(10.0 * bent(s), 7.0 * bent(t), 0.0)
    });
    let out_of = |c: usize| {
        let (i, j) = (c % 20, c / 20);
        let bay = (8..13).contains(&i) && j >= 6;
        let hole = (2..5).contains(&i) && (3..11).contains(&j);
        bay || hole
    };
    let kept: Vec<u32> = mesh
        .indices
        .chunks(6)
        .enumerate()
        .filter(|&(c, _)| !out_of(c))
        .flat_map(|(_, cell)| cell.to_vec())
        .collect();
    mesh = TriMesh::new(mesh.positions, kept);
    // Drop the positions nothing uses.
    mesh = HalfedgeMesh::from_tri_mesh(&mesh)
        .map(|mut m| {
            let bare: Vec<_> = m.vertices().filter(|&v| m.is_isolated(v)).collect();
            for v in bare {
                m.remove_vertex(v).unwrap();
            }
            m.to_tri_mesh().unwrap()
        })
        .unwrap();
    let areas = |m: &TriMesh| -> Vec<Scalar> {
        m.triangles()
            .map(|t| {
                let [a, b, c] = t.map(|i| m.positions[i as usize]);
                0.5 * (b - a).cross(c - a).z
            })
            .collect()
    };
    let mut few = Vec::new();
    for options in [
        SimplifyOptions::new(1e-6),
        SimplifyOptions::new(1e-6).with_pinned_boundary(),
        SimplifyOptions::new(0.3),
    ] {
        let out = checked(&mesh, options);
        assert!(areas(&out).iter().all(|&a| a > 0.0));
        let [before, after] = [&mesh, &out].map(|m| areas(m).iter().sum::<Scalar>());
        let rim = 60.0 * options.max_deviation;
        assert!((after - before).abs() <= rim, "{before} {after}");
        few.push(out.triangle_count());
    }
    // A rim of twelve corners with a bay, and of four round the hole: 4 + 8 + 2 - 2 triangles.
    assert_eq!(few[0], 12);
    // Every vertex of the two rims is a corner: 84 + 22 + 2 - 2.
    assert_eq!(few[1], 106);
    // Ragged inside a straight rim, where the next vertex often lies across another's edge.
    let mut state = 0x0207_u64;
    let mut random = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as Scalar / (1_u64 << 53) as Scalar - 0.5
    };
    let mut tried = 0;
    for _ in 0..40 {
        let mut ragged = patch(12, 12, |s, t| Point3::new(12.0 * s, 12.0 * t, 0.0));
        for p in &mut ragged.positions {
            if [p.x, p.y].iter().all(|&c| c > 0.0 && c < 12.0) {
                *p += Point3::new(random(), random(), 0.0) * 0.6;
            }
        }
        if areas(&ragged).iter().any(|&a| a <= 0.0) {
            continue;
        }
        tried += 1;
        let (out, report) = simplify(&ragged, &SimplifyOptions::new(1e-6)).unwrap();
        assert!(report.deviation < 1e-10);
        assert_eq!(out.triangle_count(), 2);
        assert!((areas(&out).iter().sum::<Scalar>() - 144.0).abs() < 1e-9);
    }
    assert!(tried > 8, "{tried}");
}

/// A roof of two slopes and a chimney's shaft: with a feature angle its ridge and edges stay on
/// their lines though the deviation would let them go, and without one they do.
#[test]
fn a_feature_edge_stays_on_its_line() {
    // A ridge a tenth high over a width of eight.
    let roof = patch(16, 12, |s, t| {
        Point3::new(8.0 * s, 5.0 * t, 0.1 * (1.0 - (2.0 * s - 1.0).abs()))
    });
    let ridge = |m: &TriMesh| -> Scalar {
        // How far the ridge's line is from the mesh at its middle.
        let top = Point3::new(4.0, 2.5, 0.1);
        let point = TriMesh::new(vec![top, top, top], vec![0, 1, 2]);
        axiolid_measure::one_sided_hausdorff(&point, m, 1e-9)
            .unwrap()
            .upper
    };
    let loose = checked(&roof, SimplifyOptions::new(0.2));
    assert!(ridge(&loose) > 0.05, "{}", ridge(&loose));
    let angle = 0.5 * (0.1_f64 / 4.0).atan();
    let kept = checked(&roof, SimplifyOptions::new(0.2).with_feature_angle(angle));
    assert!(ridge(&kept) < 1e-9, "{}", ridge(&kept));
    // Two rectangles.
    assert_eq!((kept.positions.len(), kept.triangle_count()), (6, 4));
}

/// A corner where feature lines meet, or one turns, stays; a collapse that would carry it off is
/// not made whatever the deviation.
#[test]
fn a_feature_corner_stays_where_it_is() {
    let mesh = divided_box(Point3::ZERO, Point3::new(2.0, 1.0, 1.0), 6);
    let out = checked(&mesh, SimplifyOptions::new(1.5).with_feature_angle(0.5));
    assert_eq!((out.positions.len(), out.triangle_count()), (8, 12));
    for k in 0..8 {
        let corner = Point3::new(
            f64::from(k & 1) * 2.0,
            f64::from(k >> 1 & 1),
            f64::from(k >> 2 & 1),
        );
        assert!(out.positions.contains(&corner), "{corner}");
    }
}

/// The deviation holds where a quadric alone would not see it: a thin fin whose planes all pass
/// near its foot, and a budget that asks for more than the deviation allows.
#[test]
fn the_deviation_is_measured_and_not_guessed() {
    let spiky = patch(20, 20, |s, t| {
        let spike = (-((s - 0.5).powi(2) + (t - 0.5).powi(2)) * 900.0).exp();
        Point3::new(4.0 * s, 4.0 * t, 1.5 * spike)
    });
    for bound in [1.0, 0.3, 0.05, 1e-3] {
        let out = checked(&spiky, SimplifyOptions::new(bound).with_triangle_budget(2));
        let high = out.positions.iter().map(|p| p.z).fold(0.0, Scalar::max);
        assert!(high >= 1.5 - 1.05 * bound, "{bound}: {high}");
    }
}

/// The steps alone show how far a gently bent patch is off, whatever the search for its distance
/// makes of it, and never less than it is: the report is at least the distance at the vertices.
#[test]
fn a_deviation_shown_by_steps_is_no_less_than_the_distance() {
    let mesh = patch(12, 8, |s, t| {
        Point3::new(
            30.0 * s,
            20.0 * t,
            0.02 * (5.0 * s).sin() + 0.01 * (4.0 * t).cos(),
        )
    });
    for bound in [1e-5, 1e-3, 1e-2, 0.03, 0.1] {
        for options in [
            SimplifyOptions::new(bound),
            SimplifyOptions::new(bound).with_pinned_boundary(),
        ] {
            let (out, report) = simplify(&mesh, &options).unwrap();
            for (from, to) in [(&mesh, &out), (&out, &mesh)] {
                // Each vertex on its own, for which the distance is no search.
                for &p in &from.positions {
                    let point = TriMesh::new(vec![p; 3], vec![0, 1, 2]);
                    let off = axiolid_measure::one_sided_hausdorff(&point, to, 0.0).unwrap();
                    assert!(off.lower <= report.deviation, "{bound}: {off:?} {report:?}");
                }
            }
        }
    }
}

#[test]
fn a_budget_already_met_changes_nothing() {
    let mesh = patch(4, 4, wavy);
    let (out, report) =
        simplify(&mesh, &SimplifyOptions::new(0.1).with_triangle_budget(32)).unwrap();
    assert_eq!((out, report.collapses, report.deviation), (mesh, 0, 0.0));
}

#[test]
fn what_cannot_be_simplified_is_refused_by_name() {
    let mesh = patch(2, 2, wavy);
    for bad in [0.0, -1.0, Scalar::NAN, Scalar::INFINITY] {
        assert!(matches!(
            simplify(&mesh, &SimplifyOptions::new(bad)),
            Err(SimplifyError::InvalidDeviation(_))
        ));
    }
    for bad in [-0.1, 4.0, Scalar::NAN] {
        assert!(matches!(
            simplify(&mesh, &SimplifyOptions::new(0.1).with_feature_angle(bad)),
            Err(SimplifyError::InvalidFeatureAngle(_))
        ));
    }
    let mut torn = mesh.clone();
    torn.indices.extend([0, 1, 8, 0, 1, 7]);
    assert!(matches!(
        simplify(&torn, &SimplifyOptions::new(0.1)),
        Err(SimplifyError::NotManifold(_))
    ));
    let empty = TriMesh::new(vec![], vec![]);
    assert_eq!(
        simplify(&empty, &SimplifyOptions::new(0.1)).unwrap().0,
        empty
    );
}
