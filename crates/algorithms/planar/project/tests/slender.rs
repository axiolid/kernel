//! Triangles narrower or smaller than the tolerance still cover their part of
//! the plane (#564): a round bar, however finely divided, projects to its
//! rectangle.

use std::f64::consts::TAU;

use axiolid_core::{Point3, Tolerance, Vec3};
use axiolid_mesh::TriMesh;
use axiolid_overlay::total_area;
use axiolid_project::{project_mesh, Plane};

/// A closed bar along x: `n` sides round, `steps` pieces along.
fn bar(length: f64, r: f64, n: u32, steps: u32) -> TriMesh {
    let mut mesh = TriMesh::default();
    for step in 0..=steps {
        let x = length * f64::from(step) / f64::from(steps);
        for k in 0..n {
            let t = TAU * f64::from(k) / f64::from(n);
            mesh.positions
                .push(Point3::new(x, -r * t.cos(), -r * t.sin()));
        }
    }
    for step in 0..steps {
        let base = step * n;
        for k in 0..n {
            let (k, j) = (base + k, base + (k + 1) % n);
            mesh.indices.extend([k, j, j + n, k, j + n, k + n]);
        }
    }
    let last = steps * n;
    for k in 1..n - 1 {
        mesh.indices
            .extend([0, k + 1, k, last, last + k, last + k + 1]);
    }
    mesh
}

fn plan() -> Plane {
    Plane::new(Point3::ZERO, Vec3::X, Vec3::Y, Tolerance::MILLIMETRE).expect("a plane")
}

/// A bar 50 mm thick covers its rectangle.
fn assert_covered(mesh: &TriMesh, length: f64, name: &str) {
    let result = project_mesh(mesh, plan(), Tolerance::MILLIMETRE)
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
    let area = total_area(&result.polygons);
    println!(
        "{name}: {area} in {} polygons, {:?}",
        result.polygons.len(),
        result.evidence
    );
    // Whole: its outline has no short edge to clean.
    assert!((area - 0.05 * length).abs() <= 1e-12, "{name}: {area}");
    assert_eq!(result.polygons.len(), 1, "{name}");
    assert!(result.polygons[0].holes.is_empty(), "{name}");
}

#[test]
fn a_bar_of_any_number_of_sides_covers_its_rectangle() {
    for n in [4, 6, 8, 12, 16, 24, 32, 48, 64, 128, 360, 1000] {
        assert_covered(&bar(2.0, 0.025, n, 1), 2.0, &format!("{n} sides"));
    }
}

/// Of triangles that are all smaller than the tolerance squared.
#[test]
fn a_bar_of_tiny_triangles_covers_its_rectangle() {
    assert_covered(&bar(0.02, 0.025, 200, 40), 0.02, "short");
}

/// Turned about z and tilted, near the origin and as far off as a site's
/// coordinates. Its sides seen edge-on are flat but for rounding there.
#[test]
fn a_turned_bar_far_off_covers_its_outline() {
    for offset in [0.0, 5e6] {
        for (turn, tilt) in [(0.3_f64, 0.0_f64), (1.1, 0.4), (2.0, 1.2)] {
            for n in [4, 24, 200] {
                let mut mesh = bar(2.0, 0.025, n, 3);
                for p in &mut mesh.positions {
                    let tilted = Vec3::new(
                        p.x * tilt.cos() - p.z * tilt.sin(),
                        p.y,
                        p.x * tilt.sin() + p.z * tilt.cos(),
                    );
                    *p = Vec3::new(
                        tilted.x * turn.cos() - tilted.y * turn.sin() + offset,
                        tilted.x * turn.sin() + tilted.y * turn.cos() + offset / 3.0,
                        tilted.z,
                    );
                }
                let name = format!("{n} sides at {offset}, turned {turn}, tilted {tilt}");
                let result = project_mesh(&mesh, plan(), Tolerance::MILLIMETRE)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}"));
                let area = total_area(&result.polygons);
                // The outline is the middle's rectangle and half a flattened
                // end on either side: together one end, seen at the tilt.
                let end = 0.5 * f64::from(n) * 0.025_f64.powi(2) * (TAU / f64::from(n)).sin();
                let expected = 0.05 * 2.0 * tilt.cos() + end * tilt.sin();
                // Tilted, its ends are round: 0.16 m of short edges to clean, by
                // no more than the tolerance.
                let slack = if tilt > 0.0 { 1.6e-4 } else { 1e-7 };
                assert!(
                    (area - expected).abs() <= slack,
                    "{name}: {area} {expected}"
                );
                if tilt == 0.0 {
                    // Both ends are seen edge-on.
                    let ends = 2 * (n as usize - 2);
                    assert!(result.evidence.degenerate_triangles >= ends, "{name}");
                }
                assert_eq!(result.polygons.len(), 1, "{name}");
                assert!(result.polygons[0].holes.is_empty(), "{name}");
            }
        }
    }
}

/// Two bodies a rounding apart are one shape, as before; two further apart
/// than the tolerance are two.
#[test]
fn a_gap_within_the_tolerance_is_closed() {
    for (gap, parts) in [(1e-15, 1), (5e-4, 1), (3e-3, 2)] {
        let mut mesh = bar(2.0, 0.025, 24, 1);
        let other = bar(2.0, 0.025, 24, 1);
        let base = mesh.positions.len() as u32;
        let along = Vec3::new(2.0 + gap, 0.0, 0.3);
        mesh.positions
            .extend(other.positions.iter().map(|&p| p + along));
        mesh.indices.extend(other.indices.iter().map(|i| i + base));
        let result = project_mesh(&mesh, plan(), Tolerance::MILLIMETRE).expect("a projection");
        assert_eq!(result.polygons.len(), parts, "{gap}");
        let area = total_area(&result.polygons);
        assert!((area - 0.2).abs() <= 0.05 * 1e-3, "{gap}: {area}");
    }
}

/// A disc so far off that each corner of its outline is on the line between
/// its neighbours but for rounding: together they are still round.
#[test]
fn a_fine_disc_far_off_stays_round() {
    let n = 20_000;
    let centre = Point3::new(5e6, 0.0, 0.0);
    let mut mesh = TriMesh::default();
    mesh.positions.push(centre);
    for k in 0..n {
        let t = TAU * f64::from(k) / f64::from(n);
        let corner = centre + Vec3::new(t.cos(), t.sin(), 0.0);
        mesh.positions.push(corner);
        mesh.indices.extend([0, k + 1, (k + 1) % n + 1]);
    }
    let result = project_mesh(&mesh, plan(), Tolerance::MILLIMETRE).expect("a projection");
    let area = total_area(&result.polygons);
    assert!((area - 0.5 * TAU).abs() <= TAU * 1e-3, "{area}");
}

/// A cap of 8 mm, 60 triangles round its centre, each smaller than the
/// tolerance squared; and with one more that is half a micrometre wide. Both
/// are from a building model.
#[test]
fn a_small_cap_with_a_sliver_covers_its_disc() {
    let (n, r) = (60_u32, 0.004);
    let mut cap = TriMesh::default();
    cap.positions.push(Point3::ZERO);
    for k in 0..n {
        let t = TAU * f64::from(k) / f64::from(n);
        cap.positions
            .push(Point3::new(r * t.cos(), r * t.sin(), 0.0));
        cap.indices.extend([0, k + 1, (k + 1) % n + 1]);
    }
    let mut with_sliver = cap.clone();
    let corner = cap.positions[8];
    for (direction, name) in [
        (Vec3::X, "along x"),
        (Vec3::Y, "along y"),
        (corner.normalize(), "outward"),
    ] {
        let at = with_sliver.positions.len() as u32;
        with_sliver.positions.push(corner + direction * 5e-7);
        with_sliver.indices.extend([0, 8, at]);
        let expected = 0.5 * f64::from(n) * r * r * (TAU / f64::from(n)).sin();
        for finer in [1.0, 1e-1, 1e-3, 1e-6] {
            let tolerance = Tolerance::new(1e-3 * finer, 1e-9).expect("a tolerance");
            for (mesh, what) in [(&cap, "cap"), (&with_sliver, name)] {
                let result = project_mesh(mesh, plan(), tolerance)
                    .unwrap_or_else(|error| panic!("{what} at {finer}: {error:?}"));
                let area = total_area(&result.polygons);
                println!(
                    "{what} at {finer}: {:.6} of the area, {:?}",
                    area / expected,
                    result.evidence
                );
                // The outline is cleaned to the tolerance; the slivers add less
                // than their own area.
                let slack = TAU * r * tolerance.linear() + 3.0 * 0.5 * r * 5e-7;
                assert!(
                    (area - expected).abs() <= slack,
                    "{what} at {finer}: {area} {expected}"
                );
            }
        }
    }
}
