//! A block whose edge passes a pole within microns to nanometres of it (#528).
//!
//! A cone of radius 1.5 and height 2 about `y`, or a ball, loses the block `[d, 6] x [1, 6] x
//! [d, 6]`, whose edge passes the axis at `sqrt 2 d`. Its sides cut the cone in hyperbolas that
//! turn within about `d` of the apex, on fields whose coefficients are a metre in size.

use axiolid_brep::ExactBRep;
use axiolid_brep_audit::geometric_audit;
use axiolid_brep_boolean::{boolean_with_report, BooleanReport, ToleranceDecisionKind};
use axiolid_construct::boolean_exact::{boolean_arc_prisms_exact, ArcPrism};
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_core::{BooleanOperator, Interval, Point2, Point3, Tolerance, Vec3};
use axiolid_curve::{Circle2, Curve2, Line2};
use axiolid_measure::exact_properties;
use axiolid_overlay::ArcRing;
use axiolid_profile::{Contour, ContourProfile, Profile, ProfileSegment};
use core::f64::consts::{FRAC_PI_2, PI, TAU};

const TOLERANCE: Tolerance = Tolerance::METRE;

fn line(from: Point2, to: Point2) -> ProfileSegment {
    ProfileSegment {
        curve: Curve2::Line(Line2 {
            origin: from,
            direction: to - from,
        }),
        domain: Interval::new(0.0, 1.0),
        same_sense: true,
    }
}

fn revolved(outline: Vec<ProfileSegment>) -> ExactBRep {
    let half = Profile::Contour(ContourProfile {
        outer: Contour::new(outline),
        holes: Vec::new(),
    });
    revolve_profile_exact(&half, Point3::ZERO, Vec3::Y, TAU, TOLERANCE).expect("a solid")
}

fn cone() -> ExactBRep {
    let [a, b, c] = [(0.0, 0.0), (1.5, 0.0), (0.0, 2.0)].map(Point2::from);
    revolved(vec![line(a, b), line(b, c), line(c, a)])
}

/// The block in the quadrant of the cone's seam, or in the one across the axis from it.
fn block(d: f64, floor: f64, by_the_seam: bool) -> ExactBRep {
    let (corners, bottom, top) = if by_the_seam {
        ([(d, floor), (6.0, floor), (6.0, 6.0), (d, 6.0)], d, 6.0)
    } else {
        (
            [(-6.0, floor), (-d, floor), (-d, 6.0), (-6.0, 6.0)],
            -6.0,
            -d,
        )
    };
    let prism = ArcPrism {
        section: ArcRing::from_points(&corners.map(Point2::from)),
        bottom,
        top,
    };
    boolean_arc_prisms_exact(&prism, &prism, BooleanOperator::Intersection, TOLERANCE)
        .expect("a block")
}

fn sound(solid: &ExactBRep, what: &str) {
    let health = geometric_audit(solid, TOLERANCE);
    assert!(health.is_consistent(), "{what}: {:?}", health.defects());
    let topology = axiolid_topology::audit_brep(solid.topology());
    assert!(topology.is_closed_manifold(), "{what}: {topology:?}");
}

/// The block's share of the cone, and the rest: each within `off` of its closed form, on a report
/// that stays within the tolerance.
fn cut(cone: &ExactBRep, d: f64, by_the_seam: bool) -> Vec<BooleanReport> {
    // A quarter of the tip, less two slabs `d` thick under its half profile, which share the
    // column `d` by `d`; what the slabs' rounded ends add is of the third order.
    let share = PI * 0.75 * 0.75 / 12.0 - 0.75 * d + d * d;
    let block = block(d, 1.0, by_the_seam);
    [
        (BooleanOperator::Intersection, share),
        (BooleanOperator::Difference, 1.5 * PI - share),
    ]
    .into_iter()
    .map(|(operator, expected)| {
        let (solid, report) = boolean_with_report(cone, &block, operator, TOLERANCE)
            .unwrap_or_else(|e| panic!("{operator:?} at {d:e}: {e}"));
        sound(
            &solid,
            &format!("{operator:?} at {d:e}, by the seam {by_the_seam}"),
        );
        let properties = exact_properties(&solid, TOLERANCE)
            .unwrap_or_else(|e| panic!("{operator:?} at {d:e}: {e}"));
        // What the readings moved the faces by takes no more than that off every face.
        let off = 1e-12 + 8.0 * d.powi(3) + report.linear() * properties.area;
        assert!(
            (properties.signed_volume - expected).abs() <= off,
            "{operator:?} at {d:e}: off by {:e}",
            properties.signed_volume - expected
        );
        assert!(report.linear() <= TOLERANCE.linear() && report.angular() <= TOLERANCE.angular());
        report
    })
    .collect()
}

#[test]
fn a_block_past_a_cones_axis_cuts_it_at_every_depth() {
    let cone = cone();
    let across = [1e-4, 3.3e-5, 1e-6, 1e-8, 1e-10];
    let by_the_seam = [
        1e-3, 1e-4, 3.3e-5, 7.7e-6, 2.1e-6, 1e-6, 1e-7, 2.6e-8, 1e-8, 3.3e-9, 1e-9, 1e-10, 1e-12,
    ];
    for (by_the_seam, depths) in [(true, &by_the_seam[..]), (false, &across[..])] {
        for &d in depths {
            cut(&cone, d, by_the_seam);
        }
    }
}

/// At 33 microns the sections are known to 3e-11, over the rounding floor of an exact report:
/// the vertices are read as lying on them, and the report says so.
#[test]
fn a_vertex_off_its_section_by_more_than_rounding_is_reported() {
    for report in cut(&cone(), 3.3e-5, true) {
        assert!(report.contains(ToleranceDecisionKind::IncidentPoint));
        assert!(!report.finer());
        assert!((1e-12..1e-9).contains(&report.linear()), "{report:?}");
    }
    // At a tolerance finer than that it is refused, as nothing admits it.
    let fine = Tolerance::new(1e-11, 1e-9).unwrap();
    let refused = boolean_with_report(
        &cone(),
        &block(3.3e-5, 1.0, true),
        BooleanOperator::Difference,
        fine,
    );
    assert!(refused.is_err());
    // And where the sections are known well enough nothing is read.
    for report in cut(&cone(), 3.3e-4, false) {
        assert!(report.is_exact(), "{report:?}");
    }
}

/// A nanometre from the apex two sections end radians apart round it: one point, and said so.
/// Ten nanometres from it the finer cut tells them apart (#461).
#[test]
fn ends_a_turn_apart_beside_a_pole_are_one_vertex() {
    for report in cut(&cone(), 1e-9, true) {
        assert!(report.contains(ToleranceDecisionKind::MergedPoints));
        assert!(report.linear() < 1e-8, "{report:?}");
    }
    for report in cut(&cone(), 1e-8, true) {
        assert!(report.is_exact() && report.finer(), "{report:?}");
    }
}

/// The same past a ball's pole, whose sections are circles.
#[test]
fn a_block_past_a_balls_axis_cuts_it_at_every_depth() {
    let half = |r: f64| ProfileSegment {
        curve: Curve2::Circle(Circle2 {
            frame: axiolid_core::Frame2 {
                origin: Point2::ZERO,
                x: Point2::X,
                y: Point2::Y,
            },
            radius: r,
        }),
        domain: Interval::new(-FRAC_PI_2, FRAC_PI_2),
        same_sense: true,
    };
    let (bottom, top) = (Point2::new(0.0, -2.0), Point2::new(0.0, 2.0));
    let ball = revolved(vec![half(2.0), line(top, bottom)]);
    for d in [
        1e-3, 3.3e-5, 5e-6, 2.1e-6, 1e-6, 7.7e-7, 5e-7, 3e-7, 1e-7, 5e-8, 2.6e-8, 1e-8, 1e-9, 1e-10,
    ] {
        for by_the_seam in [true, false] {
            let block = block(d, 1.0, by_the_seam);
            // The cap above y = 1 is 5 pi / 3; each slab takes `d` times half its profile, a
            // segment of the circle of radius 2.
            let profile = 4.0 * PI / 3.0 - 3.0_f64.sqrt();
            let share = 5.0 * PI / 12.0 - d * profile + d * d;
            let (solid, report) =
                boolean_with_report(&ball, &block, BooleanOperator::Intersection, TOLERANCE)
                    .unwrap_or_else(|e| panic!("{d:e}: {e}"));
            sound(&solid, &format!("ball {d:e}, by the seam {by_the_seam}"));
            let properties = exact_properties(&solid, TOLERANCE).unwrap();
            // What the readings moved the faces by takes no more than that off every face.
            let off = 1e-12 + d.powi(3) + report.linear() * properties.area;
            assert!(
                (properties.signed_volume - share).abs() <= off,
                "{d:e}: off by {:e} on {report:?}",
                properties.signed_volume - share
            );
            assert!(report.linear() <= TOLERANCE.linear());
        }
    }
}
