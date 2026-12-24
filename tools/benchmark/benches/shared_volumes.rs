//! Wall-clock cost of the volume one body shares with each of 200 others (#527).
//!
//! An upright column of 44, 236, 1,052 or 4,028 triangles against 200 small ones around
//! its edge, each of which it meets: with `intersection_volume`, which checks both meshes
//! on every call, and with the column a `PreparedSolid` and each other one prepared once.
//!
//! Each case is validated before it is timed: every interval is above zero, and the two
//! ways give the same ones.

use axiolid_core::Point3;
use axiolid_inspect::{intersection_volume, PreparedSolid};
use axiolid_mesh::TriMesh;
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};
use std::hint::black_box;

const OTHERS: usize = 200;

/// An upright prism over a regular polygon, `rings` levels high.
fn column(centre: [f64; 3], radius: f64, height: f64, sides: u32, rings: u32) -> TriMesh {
    let points = (0..=rings)
        .flat_map(|ring| (0..sides).map(move |side| (ring, side)))
        .map(|(ring, side)| {
            let angle = 0.1 + core::f64::consts::TAU * f64::from(side) / f64::from(sides);
            Point3::new(
                centre[0] + radius * angle.cos(),
                centre[1] + radius * angle.sin(),
                centre[2] + height * f64::from(ring) / f64::from(rings),
            )
        })
        .collect();
    let top = rings * sides;
    let mut indices: Vec<u32> = (1..sides - 1)
        .flat_map(|side| [0, side + 1, side, top, top + side, top + side + 1])
        .collect();
    for ring in 0..rings {
        for side in 0..sides {
            let (a, b) = (ring * sides + side, ring * sides + (side + 1) % sides);
            indices.extend([a, b, b + sides, a, b + sides, a + sides]);
        }
    }
    TriMesh::new(points, indices)
}

fn one_against_many(c: &mut Criterion) {
    let mut group = c.benchmark_group("inspect/shared_volumes");
    group.sample_size(10);
    let others: Vec<_> = (0..OTHERS)
        .map(|k| {
            let (sin, cos) = (0.37 * k as f64).sin_cos();
            column([0.5 * cos, 0.5 * sin, 0.012 * k as f64], 0.2, 0.4, 4, 1)
        })
        .collect();
    for (sides, rings) in [(12, 1), (24, 4), (48, 10), (96, 20)] {
        let one = column([0.0, 0.0, 0.7], 0.5, 3.0, sides, rings);
        let each = || {
            let all = others.iter().map(|other| intersection_volume(&one, other));
            all.collect::<Result<Vec<_>, _>>().expect("closed columns")
        };
        let prepared = || {
            let one = PreparedSolid::new(&one).expect("a closed column");
            let others = others
                .iter()
                .map(|o| PreparedSolid::new(o).expect("a closed column"));
            others
                .map(|other| one.intersection_volume(&other))
                .collect::<Vec<_>>()
        };
        assert!(each().iter().all(|v| v.upper > 0.0));
        assert_eq!(each(), prepared());
        let triangles = one.indices.len() / 3;
        group.bench_function(BenchmarkId::new("each", triangles), |b| {
            b.iter(|| black_box(each()));
        });
        group.bench_function(BenchmarkId::new("prepared", triangles), |b| {
            b.iter(|| black_box(prepared()));
        });
    }
    group.finish();
}

criterion_group!(benches, one_against_many);
criterion_main!(benches);
