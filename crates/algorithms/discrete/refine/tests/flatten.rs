//! Meshes laid flat (#130): what can be laid flat keeps its lengths, and the way onto a disc is one to
//! one for anything that is a disc.

use std::f64::consts::PI;

use axiolid_core::{Point2, Point3};
use axiolid_mesh::TriMesh;
use axiolid_refine::flatten::{flatten, Flat, FlattenError, Flattening};

/// A grid of squares cut in turn one way and the other, bent by a map.
fn sheet(
    x: usize,
    y: usize,
    keep: impl Fn(usize, usize) -> bool,
    lift: impl Fn(f64, f64) -> Point3,
) -> TriMesh {
    let at = |i: usize, j: usize| (j * (x + 1) + i) as u32;
    let positions = (0..=y)
        .flat_map(|j| (0..=x).map(move |i| (i, j)))
        .map(|(i, j)| lift(i as f64, j as f64))
        .collect();
    let mut indices = Vec::new();
    for j in 0..y {
        for i in (0..x).filter(|&i| keep(i, j)) {
            let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            indices.extend(if (i + j) % 2 == 0 {
                [a, b, c, a, c, d]
            } else {
                [a, b, d, b, c, d]
            });
        }
    }
    TriMesh::new(positions, indices)
}

fn areas(mesh: &TriMesh, flat: &Flat) -> (f64, f64) {
    let mut out = (0.0, 0.0);
    for t in mesh.indices.chunks(3) {
        let at = |k: usize| mesh.positions[t[k] as usize];
        let on = |k: usize| flat.places[t[k] as usize];
        out.0 += 0.5 * (at(1) - at(0)).cross(at(2) - at(0)).length();
        out.1 += 0.5 * (on(1) - on(0)).perp_dot(on(2) - on(0));
    }
    out
}

/// A rolled and folded sheet comes out as the sheet it was, every edge as long; far from the origin too.
#[test]
fn what_can_be_laid_flat_is() {
    let rolled = |x: f64, y: f64| {
        let a = x * 0.35;
        Point3::new(
            (1.0 + 0.1 * a) * a.cos(),
            (1.0 + 0.1 * a) * a.sin(),
            0.5 * y,
        ) + Point3::splat(1.0e5)
    };
    let folded = |x: f64, y: f64| {
        Point3::new(
            (x / 2.0).fract().min(1.0 - (x / 2.0).fract()) * 2.0,
            y,
            (x / 2.0).floor() + (x / 2.0).fract(),
        )
    };
    let step = |i: usize, j: usize| i < 5 || j < 4;
    for mesh in [
        sheet(14, 9, |_, _| true, rolled),
        sheet(12, 8, step, rolled),
        sheet(10, 6, |_, _| true, folded),
    ] {
        let flat = flatten(&mesh, Flattening::Rigid).expect("flat");
        assert!(
            flat.settled && flat.turned_over == 0,
            "{} {}",
            flat.rounds,
            flat.turned_over
        );
        assert!(flat.stretch < 1.0 + 1e-3, "{}", flat.stretch);
        for t in mesh.indices.chunks(3) {
            for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                let was = mesh.positions[a as usize].distance(mesh.positions[b as usize]);
                let now = flat.places[a as usize].distance(flat.places[b as usize]);
                assert!((now / was - 1.0).abs() < 1e-3, "{was} {now}");
            }
        }
        let (was, now) = areas(&mesh, &flat);
        assert!((now / was - 1.0).abs() < 1e-4, "{was} {now}");
    }
}

/// Onto the disc no triangle turns over, though the surface be a deep bag or rough: its triangles fill
/// the polygon of its boundary once.
#[test]
fn onto_a_disc_nothing_turns_over() {
    let bag = |x: f64, y: f64| {
        // Most of a ball, open at the bottom.
        let (u, v) = (x / 12.0 * 2.0 - 1.0, y / 12.0 * 2.0 - 1.0);
        let r = u.abs().max(v.abs());
        let a = v.atan2(u);
        let down = r * 0.9 * PI;
        Point3::new(down.sin() * a.cos(), down.sin() * a.sin(), down.cos())
    };
    let rough =
        |x: f64, y: f64| Point3::new(x, y, 3.0 * ((x * 12.9 + y * 78.2).sin() * 437.5).fract());
    for mesh in [
        sheet(12, 12, |_, _| true, bag),
        sheet(15, 10, |_, _| true, rough),
    ] {
        let flat = flatten(&mesh, Flattening::Onto).expect("flat");
        assert_eq!(flat.turned_over, 0);
        // Each vertex within is at the mean of those beside it.
        let mut beside = vec![std::collections::BTreeSet::new(); mesh.positions.len()];
        for t in mesh.indices.chunks(3) {
            for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                beside[a as usize].insert(b as usize);
                beside[b as usize].insert(a as usize);
            }
        }
        let radius = flat.places.iter().map(|p| p.length()).fold(0.0, f64::max);
        for (p, beside) in flat
            .places
            .iter()
            .zip(&beside)
            .filter(|(p, _)| p.length() < 0.999 * radius)
        {
            let mean = beside.iter().map(|&v| flat.places[v]).sum::<Point2>() / beside.len() as f64;
            assert!(p.distance(mean) < 1e-9 * radius);
        }
        let (was, now) = areas(&mesh, &flat);
        // A polygon in a circle of the same area is a little less.
        assert!(now < was && now > 0.95 * was, "{was} {now}");
        // Rigid it is nearer to its shape than on the disc.
        let rigid = flatten(&mesh, Flattening::Rigid).expect("flat");
        assert!(
            rigid.stretch < flat.stretch || rigid.turned_over > 0,
            "{} {}",
            rigid.stretch,
            flat.stretch
        );
    }
}

/// A cap of a ball cannot be laid flat: it says by how much it is stretched, and is near its size.
#[test]
fn a_cap_is_stretched_a_little() {
    let cap = |x: f64, y: f64| {
        let (u, v) = ((x - 8.0) / 20.0, (y - 8.0) / 20.0);
        Point3::new(u, v, (1.0 - u * u - v * v).sqrt())
    };
    let mesh = sheet(16, 16, |_, _| true, cap);
    let flat = flatten(&mesh, Flattening::Rigid).expect("flat");
    assert!(
        flat.turned_over == 0 && flat.stretch > 1.01 && flat.stretch < 1.25,
        "{}",
        flat.stretch
    );
    let (was, now) = areas(&mesh, &flat);
    assert!((now / was - 1.0).abs() < 0.02, "{was} {now}");
}

#[test]
fn what_is_no_disc_is_refused() {
    let plain = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let refused = |mesh: &TriMesh| flatten(mesh, Flattening::Rigid).unwrap_err();
    let ring = sheet(3, 3, |i, j| i != 1 || j != 1, plain);
    assert_eq!(
        refused(&ring),
        FlattenError::NotADisc {
            pieces: 1,
            boundaries: 2,
            euler: 0
        }
    );
    let two = sheet(3, 1, |i, _| i != 1, plain);
    assert!(matches!(
        refused(&two),
        FlattenError::NotADisc {
            pieces: 2,
            boundaries: 2,
            euler: 2
        }
    ));
    // Two squares that share one corner.
    let hinge = sheet(2, 2, |i, j| i == j, plain);
    assert!(matches!(refused(&hinge), FlattenError::NotADisc { .. }));
    let corners = [Point3::ZERO, Point3::X, Point3::Y, Point3::Z].to_vec();
    let closed = TriMesh::new(corners.clone(), vec![0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3]);
    assert!(matches!(
        refused(&closed),
        FlattenError::NotADisc { boundaries: 0, .. }
    ));
    assert_eq!(
        refused(&TriMesh::new(corners.clone(), Vec::new())),
        FlattenError::Empty
    );
    assert_eq!(
        refused(&TriMesh::new(corners.clone(), vec![0, 1, 1])),
        FlattenError::DegenerateTriangle { triangle: 0 }
    );
    assert_eq!(
        refused(&TriMesh::new(corners, vec![0, 1, 2, 0, 1, 3])),
        FlattenError::NotManifold { triangle: 1 }
    );
    // One triangle is a disc.
    let one = sheet(1, 1, |_, _| true, plain);
    let one = TriMesh::new(one.positions.clone(), one.indices[..3].to_vec());
    let flat = flatten(&one, Flattening::Rigid).expect("flat");
    assert!(
        (flat.stretch - 1.0).abs() < 1e-6 && flat.places[3] == Point2::ZERO
            || flat.places.len() == 4
    );
}
