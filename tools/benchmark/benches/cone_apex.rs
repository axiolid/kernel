//! Wall-clock cost of a block cut from a cone past its axis (#521).
//!
//! A cone of radius 1.5 and height 2 loses the block `[d, 6] x [1, 6] x [d, 6]`, whose edge
//! passes the axis at `sqrt 2 d`. The block's sides cut the cone in hyperbolas that turn
//! within about `d`, and each is met with every other plane near it.
//!
//! Each case is validated before it is timed: the volume left is the cone's less a quarter
//! of its tip, but for two slabs `d` thick over the tip's half profile. A nanometre past
//! the axis the boolean is refused, as before #521, and the time is that of the refusal.

use axiolid_brep::ExactBRep;
use axiolid_brep_boolean::boolean;
use axiolid_construct::boolean_exact::{boolean_arc_prisms_exact, ArcPrism};
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_core::{BooleanOperator, Interval, Point2, Point3, Tolerance, Vec3};
use axiolid_curve::{Curve2, Line2};
use axiolid_measure::exact_properties;
use axiolid_overlay::ArcRing;
use axiolid_profile::{Contour, ContourProfile, Profile, ProfileSegment};
use core::f64::consts::PI;
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};
use std::hint::black_box;

const TOLERANCE: Tolerance = Tolerance::METRE;

fn cone() -> ExactBRep {
    let corners = [(0.0, 0.0), (1.5, 0.0), (0.0, 2.0)].map(Point2::from);
    let half = Profile::Contour(ContourProfile {
        outer: Contour::new(
            (0..3)
                .map(|k| ProfileSegment {
                    curve: Curve2::Line(Line2 {
                        origin: corners[k],
                        direction: corners[(k + 1) % 3] - corners[k],
                    }),
                    domain: Interval::new(0.0, 1.0),
                    same_sense: true,
                })
                .collect(),
        ),
        holes: Vec::new(),
    });
    revolve_profile_exact(&half, Point3::ZERO, Vec3::Y, 2.0 * PI, TOLERANCE).expect("a cone")
}

fn block(d: f64) -> ExactBRep {
    let corners = [(d, 1.0), (6.0, 1.0), (6.0, 6.0), (d, 6.0)].map(Point2::from);
    let prism = ArcPrism {
        section: ArcRing::from_points(&corners),
        bottom: d,
        top: 6.0,
    };
    boolean_arc_prisms_exact(&prism, &prism, BooleanOperator::Intersection, TOLERANCE)
        .expect("a block")
}

fn past_the_axis(c: &mut Criterion) {
    let mut group = c.benchmark_group("brep_boolean/cone_apex");
    group.sample_size(10);
    let cone = cone();
    for d in [1e-3, 1e-5, 1e-6, 1e-9] {
        let block = block(d);
        match boolean(&cone, &block, BooleanOperator::Difference, TOLERANCE) {
            Ok(solid) => {
                let volume = exact_properties(&solid, TOLERANCE)
                    .expect("a measurable solid")
                    .signed_volume;
                let quarter = PI * 0.75 * 0.75 / 12.0;
                let off = volume - (1.5 * PI - quarter) - 0.75 * d;
                assert!(off.abs() <= 0.02 * d + 1e-10, "{d}: {off:e}");
            }
            Err(error) => assert!(d < 1e-8, "{d}: {error}"),
        }
        group.bench_with_input(BenchmarkId::from_parameter(d), &d, |b, _| {
            b.iter(|| {
                black_box(boolean(
                    black_box(&cone),
                    &block,
                    BooleanOperator::Difference,
                    TOLERANCE,
                ))
            });
        });
    }
    group.finish();
}

criterion_group!(benches, past_the_axis);
criterion_main!(benches);
