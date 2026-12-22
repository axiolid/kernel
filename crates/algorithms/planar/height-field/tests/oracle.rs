//! Seeded terrains against an independent reading in `f64`: over random plan
//! points the envelope has the least or the greatest height and names its
//! triangle, the solids hold exactly the points where one field is below the
//! other, and the volumes add up to the integral of the gap.

mod common;

use axiolid_contracts::Sign;
use axiolid_core::Point2;
use axiolid_height_field::{CurveKind, Envelope, HeightField, HeightSolid};
use axiolid_mesh::{EdgeAdjacency, TriMesh};
use axiolid_predicates::orient2d;
use common::{build, options, read, terrain, Lcg};

const MARGIN: f64 = 1e-9;

/// Whether `p` is in the plan of a solid; `None` on its boundary.
fn in_plan(solid: &HeightSolid, p: Point2) -> Option<bool> {
    let mut winding = 0;
    for ring in solid
        .plan
        .iter()
        .flat_map(|region| std::iter::once(&region.outer).chain(&region.holes))
    {
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            let side = orient2d(a, b, p).sign().unwrap();
            if a.y <= p.y && b.y > p.y && side == Sign::Positive {
                winding += 1;
            } else if a.y > p.y && b.y <= p.y && side == Sign::Negative {
                winding -= 1;
            }
        }
    }
    match winding {
        0 => Some(false),
        1 => Some(true),
        _ => None,
    }
}

/// The integral of `z` over the plan of an upward mesh.
fn column(mesh: &TriMesh) -> f64 {
    mesh.indices
        .chunks(3)
        .map(|t| {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
            let area = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
            area * (a.z + b.z + c.z) / 6.0
        })
        .sum()
}

#[test]
fn envelopes_and_solids_agree_with_an_independent_reading() {
    let mut rng = Lcg(0x493);
    let (mut compared, mut solids, mut crossings) = (0, 0, 0);
    for round in 0..24 {
        let cells = 3 + round % 5;
        let count = 2 + round % 2;
        let meshes: Vec<TriMesh> = (0..count)
            .map(|k| {
                let shift = 0.37 * k as f64 * f64::from(u8::from(round % 3 == 0));
                terrain(&mut rng, cells, (shift, -shift), 2.0)
            })
            .collect();
        let fields: Vec<_> = meshes.iter().map(HeightField::Surface).collect();
        let overlay = build(&fields).expect("an overlay");
        let lower = overlay.envelope(Envelope::Lower, &options()).unwrap();
        let upper = overlay.envelope(Envelope::Upper, &options()).unwrap();
        let below = overlay.between(0, 1, &options()).unwrap();
        let above = overlay.between(1, 0, &options()).unwrap();
        solids += below.solids.len() + above.solids.len();
        crossings += lower
            .curves
            .iter()
            .filter(|curve| curve.kind == CurveKind::Crossing)
            .count();
        for solid in below.solids.iter().chain(&above.solids) {
            assert!(EdgeAdjacency::build(&solid.mesh).is_closed_two_manifold());
            assert!(solid.volume > 0.0, "inside out: {}", solid.volume);
        }
        for _ in 0..400 {
            let span = cells as f64 + 2.0;
            let p = Point2::new(span * rng.unit() - 1.0, span * rng.unit() - 1.0);
            let Some(heights) = meshes
                .iter()
                .map(|mesh| read(mesh, p.x, p.y, MARGIN))
                .collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            assert!(heights.iter().all(|found| found.len() <= 1));
            let all: Vec<(usize, usize, f64)> = heights
                .iter()
                .enumerate()
                .flat_map(|(field, found)| found.iter().map(move |&(t, z)| (field, t, z)))
                .collect();
            for (surface, sign) in [(&lower, 1.0), (&upper, -1.0)] {
                let Some(found) = read(&surface.mesh, p.x, p.y, MARGIN) else {
                    continue;
                };
                let best = all
                    .iter()
                    .copied()
                    .min_by(|a, b| (sign * a.2).total_cmp(&(sign * b.2)));
                match (best, &found[..]) {
                    (None, []) => {}
                    (Some((field, triangle, z)), &[(t, height)]) => {
                        assert!((height - z).abs() < 1e-9, "round {round}: {height} {z}");
                        let near = all.iter().filter(|a| (a.2 - z).abs() < 1e-9).count();
                        if near == 1 {
                            let source = surface.sources[t];
                            assert_eq!((source.field, source.piece as usize), (field, triangle));
                        }
                        compared += 1;
                    }
                    other => panic!("round {round} at {p:?}: {other:?}"),
                }
            }
            if let ([(_, a)], [(_, b)]) = (&heights[0][..], &heights[1][..]) {
                if (a - b).abs() < 1e-9 {
                    continue;
                }
                for (part, holds) in [(&below, a < b), (&above, b < a)] {
                    let inside: Option<Vec<bool>> =
                        part.solids.iter().map(|solid| in_plan(solid, p)).collect();
                    let inside = inside.expect("the plan winds once");
                    let count = inside.iter().filter(|&&i| i).count();
                    assert_eq!(count, usize::from(holds), "round {round} at {p:?}");
                }
            }
        }
        // Over a common support, the solids are the gap between the
        // envelopes.
        if count == 2 && round % 3 != 0 {
            let gap = column(&upper.mesh) - column(&lower.mesh);
            let both: f64 = below
                .solids
                .iter()
                .chain(&above.solids)
                .map(|s| s.volume)
                .sum();
            assert!((gap - both).abs() < 1e-9 * gap.max(1.0), "{gap} {both}");
        }
    }
    assert!(compared > 5000, "{compared} points compared");
    assert!(
        solids > 100 && crossings > 50,
        "{solids} solids, {crossings} crossings"
    );
}

/// The result does not depend on which way the triangles are given, and is
/// bit for bit the same on a second call.
#[test]
fn the_output_ignores_the_winding_and_is_deterministic() {
    let mut rng = Lcg(7);
    let (a, b) = (
        terrain(&mut rng, 6, (0.0, 0.0), 1.0),
        terrain(&mut rng, 6, (0.0, 0.0), 1.0),
    );
    let mut flipped = a.clone();
    for corners in flipped.indices.as_chunks_mut::<3>().0 {
        corners.swap(1, 2);
    }
    let run = |a: &TriMesh| {
        let overlay = build(&[HeightField::Surface(a), HeightField::Surface(&b)]).unwrap();
        (
            overlay.envelope(Envelope::Lower, &options()).unwrap(),
            overlay.between(0, 1, &options()).unwrap(),
        )
    };
    let first = run(&a);
    assert_eq!(first, run(&a));
    let other = run(&flipped);
    assert_eq!(first.0.curves, other.0.curves);
    let volumes = |solids: &[HeightSolid]| solids.iter().map(|s| s.volume).collect::<Vec<_>>();
    assert_eq!(volumes(&first.1.solids), volumes(&other.1.solids));
}

/// Far from the origin the decisions are as exact, and the positions round to
/// the grid there.
#[test]
fn a_georeferenced_scene_closes() {
    let mut rng = Lcg(99);
    let origin = (3.6e5, 5.8e6);
    let (a, b) = (
        terrain(&mut rng, 8, origin, 1.0),
        terrain(&mut rng, 8, origin, 1.0),
    );
    let overlay = build(&[HeightField::Surface(&a), HeightField::Surface(&b)]).unwrap();
    assert!(overlay.evidence().crossing_segments > 10);
    let (below, above) = (
        overlay.between(0, 1, &options()).unwrap(),
        overlay.between(1, 0, &options()).unwrap(),
    );
    assert!(below.solids.len() + above.solids.len() > 10);
}
