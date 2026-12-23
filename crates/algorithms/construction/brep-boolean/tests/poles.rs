//! Booleans on faces that reach a pole or apex (#379).
//!
//! A cone's apex and a sphere's pole are single vertices whose wall loop
//! runs `seam, [rim], seam reversed`: in parameters it leaves a gap along the
//! pole line, and the loop's u jumps by an arbitrary amount there. That jump
//! is not a turn round the surface, so the boolean must not give the face a
//! second seam for it. Each volume is a closed form from the inputs.

mod common;

use axiolid_brep::ExactBRep;
use axiolid_brep_audit::geometric_audit;
use axiolid_brep_boolean::{boolean, BooleanError};
use axiolid_construct::boolean_exact::{boolean_arc_prisms_exact, ArcPrism};
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_core::{BooleanOperator, Frame2, Interval, Point2, Point3, Tolerance, Vec2, Vec3};
use axiolid_curve::{Circle2, Curve2, Line2};
use axiolid_measure::exact_properties;
use axiolid_overlay::ArcRing;
use axiolid_profile::{Contour, ContourProfile, Profile, ProfileSegment};

const PI: f64 = std::f64::consts::PI;

fn tol() -> Tolerance {
    Tolerance::METRE
}

fn volume(brep: &ExactBRep) -> f64 {
    exact_properties(brep, tol())
        .expect("measurable")
        .signed_volume
}

fn audited(brep: &ExactBRep, what: &str) {
    let health = geometric_audit(brep, tol());
    assert!(health.is_consistent(), "{what}: {:?}", health.defects());
    let topology = axiolid_topology::audit_brep(brep.topology());
    assert!(topology.is_closed_manifold(), "{what}: {topology:?}");
}

fn block(x: (f64, f64), y: (f64, f64), z: (f64, f64)) -> ExactBRep {
    let p = ArcPrism {
        section: ArcRing::from_points(&[
            Point2::new(x.0, y.0),
            Point2::new(x.1, y.0),
            Point2::new(x.1, y.1),
            Point2::new(x.0, y.1),
        ]),
        bottom: z.0,
        top: z.1,
    };
    boolean_arc_prisms_exact(&p, &p, BooleanOperator::Intersection, tol()).expect("a box")
}

fn polygon(points: &[(f64, f64)]) -> Profile {
    let points: Vec<Point2> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segments = (0..points.len())
        .map(|i| {
            let (from, to) = (points[i], points[(i + 1) % points.len()]);
            ProfileSegment {
                curve: Curve2::Line(Line2 {
                    origin: from,
                    direction: to - from,
                }),
                domain: Interval::UNIT,
                same_sense: true,
            }
        })
        .collect();
    Profile::Contour(ContourProfile {
        outer: Contour::new(segments),
        holes: Vec::new(),
    })
}

fn line_segment(from: Point2, to: Point2) -> ProfileSegment {
    ProfileSegment {
        curve: Curve2::Line(Line2 {
            origin: from,
            direction: to - from,
        }),
        domain: Interval::UNIT,
        same_sense: true,
    }
}

fn arc_segment(centre: Point2, radius: f64, from: f64, to: f64) -> ProfileSegment {
    ProfileSegment {
        curve: Curve2::Circle(Circle2 {
            frame: Frame2 {
                origin: centre,
                x: Vec2::X,
                y: Vec2::Y,
            },
            radius,
        }),
        domain: Interval::new(from, to),
        same_sense: true,
    }
}

fn contour_of(segments: Vec<ProfileSegment>) -> Profile {
    Profile::Contour(ContourProfile {
        outer: Contour::new(segments),
        holes: Vec::new(),
    })
}

fn revolved(profile: &Profile, angle: f64) -> ExactBRep {
    let solid = revolve_profile_exact(profile, Point3::ZERO, Vec3::Y, angle, tol())
        .expect("a revolution touching the axis");
    audited(&solid, "operand");
    solid
}

fn close(what: &str, got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-10 * want.abs(),
        "{what}: expected {want}, got {got}"
    );
}

fn cut(a: &ExactBRep, b: &ExactBRep, want: f64, what: &str) {
    let result =
        boolean(a, b, BooleanOperator::Difference, tol()).unwrap_or_else(|e| panic!("{what}: {e}"));
    audited(&result, what);
    close(what, volume(&result), want);
}

/// The slab `y >= 1` and an off-axis block, cut from a three-quarter cone.
#[test]
fn a_three_quarter_cone_loses_a_slab_and_a_block() {
    let cone = revolved(&polygon(&[(0.0, 0.0), (1.5, 0.0), (0.0, 2.0)]), 1.5 * PI);
    close("operand", volume(&cone), 0.75 * PI * 1.5 * 1.5 * 2.0 / 3.0);
    cut(
        &cone,
        &block((-6.0, 6.0), (1.0, 6.0), (-6.0, 6.0)),
        3.0925052683774528,
        "slab",
    );
    cut(
        &cone,
        &block((0.2, 0.7), (0.1, 0.6), (-0.25, 0.3)),
        3.4717917352885173,
        "block",
    );
}

/// A whole revolved cone: a half, a slab and an off-axis block cut away.
#[test]
fn a_whole_cone_loses_a_half_a_slab_and_a_block() {
    let cone = revolved(&polygon(&[(0.0, 0.0), (1.5, 0.0), (0.0, 2.0)]), 2.0 * PI);
    close("operand", volume(&cone), 1.5 * PI);
    cut(
        &cone,
        &block((0.0, 6.0), (-6.0, 6.0), (-6.0, 6.0)),
        2.356194490192345,
        "half",
    );
    cut(
        &cone,
        &block((-6.0, 6.0), (1.0, 6.0), (-6.0, 6.0)),
        4.123340357836604,
        "slab",
    );
    cut(
        &cone,
        &block((0.2, 0.7), (0.1, 0.6), (-0.25, 0.3)),
        4.5748889803846895,
        "block",
    );
}

/// A bolt's conical point and a slot through its flat head.
#[test]
fn a_bolt_loses_a_slot() {
    let bolt = revolved(
        &polygon(&[(0.0, -0.4), (0.5, 0.0), (0.5, 3.0), (0.0, 3.0)]),
        2.0 * PI,
    );
    cut(
        &bolt,
        &block((-0.1, 0.1), (2.5, 3.5), (-1.0, 1.0)),
        2.3615849702587584,
        "slot",
    );
}

/// A ball of radius 1 (a half disc revolved) loses a half, a cap and a cube
/// round its centre: its two poles meet the cut or stay clear of it.
#[test]
fn a_ball_loses_a_half_a_cap_and_a_cube() {
    let half_disc = contour_of(vec![
        arc_segment(Point2::ZERO, 1.0, -PI / 2.0, PI / 2.0),
        line_segment(Point2::new(0.0, 1.0), Point2::new(0.0, -1.0)),
    ]);
    let ball = revolved(&half_disc, 2.0 * PI);
    close("operand", volume(&ball), 4.0 / 3.0 * PI);
    cut(
        &ball,
        &block((0.0, 6.0), (-6.0, 6.0), (-6.0, 6.0)),
        2.0943951023931953,
        "half",
    );
    cut(
        &ball,
        &block((-6.0, 6.0), (0.5, 6.0), (-6.0, 6.0)),
        3.5342917352885173,
        "cap",
    );
    cut(
        &ball,
        &block((-0.3, 0.3), (-0.3, 0.3), (-0.3, 0.3)),
        3.9727902047863903,
        "cube",
    );
}

/// A hemisphere on a cylinder: the pole is the column's top.
#[test]
fn a_domed_column_loses_a_half() {
    let (r, h) = (0.3, 1.2);
    let column = contour_of(vec![
        line_segment(Point2::new(0.0, 0.0), Point2::new(r, 0.0)),
        line_segment(Point2::new(r, 0.0), Point2::new(r, h)),
        arc_segment(Point2::new(0.0, h), r, 0.0, PI / 2.0),
        line_segment(Point2::new(0.0, h + r), Point2::new(0.0, 0.0)),
    ]);
    let column = revolved(&column, 2.0 * PI);
    cut(
        &column,
        &block((0.0, 6.0), (-6.0, 6.0), (-6.0, 6.0)),
        0.19792033717615695,
        "half",
    );
}

/// A block takes the tip of a cone but for a sliver `d` past its axis (#472).
/// Its faces meet both nappes of the cone, a hair apart from a micrometre down,
/// and the branch past the apex is no part of the wall: the cut was refused as
/// a surface that could not be evaluated. It is decided, to `O(d)` of the
/// quarter tip, or refused by the name of what is left undecided.
#[test]
fn a_cone_loses_a_quarter_of_its_tip_to_a_block_grazing_its_axis() {
    let cone = revolved(&polygon(&[(0.0, 0.0), (1.5, 0.0), (0.0, 2.0)]), 2.0 * PI);
    let quarter = PI * 0.75 * 0.75 / 12.0;
    let grazed = |d: f64| {
        let result = boolean(
            &cone,
            &block((d, 6.0), (1.0, 6.0), (d, 6.0)),
            BooleanOperator::Difference,
            tol(),
        );
        match result {
            Ok(solid) => {
                audited(&solid, "a grazed cone");
                let left = volume(&solid) - (1.5 * PI - quarter);
                // Two slabs d thick over the tip's half profile, 0.375 each.
                assert!(
                    (left - 0.75 * d).abs() <= 0.02 * d + 1e-10,
                    "{d:e}: {left:e}"
                );
                true
            }
            Err(error) => {
                assert_ne!(error, BooleanError::Evaluation, "{d:e}");
                false
            }
        }
    };
    let decided = std::thread::scope(|scope| {
        [1e-3, 3.3e-5, 1e-6, 1e-7, 3.3e-8, 1e-9, 1e-10]
            .map(|d| scope.spawn(move || (d, grazed(d))))
            .map(|thread| thread.join().expect("no panic"))
    });
    let left: Vec<f64> = decided.iter().filter(|r| !r.1).map(|r| r.0).collect();
    assert!(left.len() <= 2, "refused at {left:?}");
    assert!(decided[0].1 && decided[2].1 && decided[3].1 && decided[6].1);
}

/// A drill parallel to the axis, its wall `d` past it: a curved cutter's section
/// has a branch on the other nappe too, and points of it are no part of the
/// wall (#472).
#[test]
fn a_cone_loses_its_flank_to_a_drill_grazing_its_axis() {
    let cone = revolved(&polygon(&[(0.0, 0.0), (1.5, 0.0), (0.0, 2.0)]), 2.0 * PI);
    let radius = 0.3;
    for d in [1e-2, 1e-6, 1e-7] {
        let centre = d + radius;
        let drill = revolve_profile_exact(
            &polygon(&[
                (centre, 1.0),
                (centre + radius, 1.0),
                (centre + radius, 6.0),
                (centre, 6.0),
            ]),
            Point3::new(centre, 0.0, 0.0),
            Vec3::Y,
            2.0 * PI,
            tol(),
        )
        .expect("a drill");
        // The cone's height over y = 1, integrated over the drill's disc in
        // polar coordinates about its axis by the midpoint rule.
        let n = 1500;
        let mut removed = 0.0;
        for i in 0..n {
            let r = radius * (f64::from(i) + 0.5) / f64::from(n);
            for k in 0..n {
                let angle = 2.0 * PI * (f64::from(k) + 0.5) / f64::from(n);
                let out = (centre + r * angle.cos()).hypot(r * angle.sin());
                removed += (1.0 - out * 4.0 / 3.0).max(0.0) * r;
            }
        }
        removed *= radius * 2.0 * PI / f64::from(n).powi(2);
        match boolean(&cone, &drill, BooleanOperator::Difference, tol()) {
            Ok(solid) => {
                audited(&solid, "a drilled cone");
                let got = volume(&solid);
                let want = 1.5 * PI - removed;
                assert!((got - want).abs() < 1e-6, "{d:e}: {got} vs {want}");
            }
            // Refused by the name of what is undecided, never as a wall that
            // cannot be evaluated.
            Err(error) => {
                assert_ne!(error, BooleanError::Evaluation, "{d:e}");
                assert!(d < 1e-3, "{d:e}: {error}");
            }
        }
    }
}
