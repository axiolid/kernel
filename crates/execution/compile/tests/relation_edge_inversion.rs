//! Edges without pcurves on B-rep faces over surface relations (#454, ADR
//! 0110).
//!
//! Every face here has edges with their 3D curves only, inverted onto the
//! relation by the certified search along its swept parameter. Each case
//! reads the mesh back as `relation_faces.rs` does: a dense sample of the
//! exact surface within the reported bound, and closure, watertightness
//! and volume for a closed wall. Where the relation's derivative bounds are
//! an atomic surface's (a cylinder's), so is its bound. The adversarial
//! cases at the end each end in a named refusal or in a report whose bound
//! holds: never in a certified bound below the deviation measured.

mod common;

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use axiolid_contracts::GeomResult;
use axiolid_core::{Frame3, Interval, Point3, Scalar, Vec3};
use axiolid_curve::{BSplineCurve3, Curve3, KnotSpec};
use axiolid_mesh_compile::DeviationBound;
use axiolid_model::{GeometryGraphBuilder, GeometryNode, NodeId, RuledSide, SurfaceRelation};
use axiolid_surface::{Cylinder, Surface, Torus};
use axiolid_topology::{
    BRep, Edge, EdgeUse, Face, FaceBound, Loop, Orientation, Shell, Solid, Vertex,
};

use common::*;

/// The lens's report where the surface cannot be shown invertible.
const LENS: &str = "the surface is not certifiably invertible along an edge without a pcurve";

/// The refusals of the inverter, as their text begins or reads.
const AXIS: &str = "runs into the axis of its surface of revolution";
const APEX: &str = "runs into the apex of its ruled surface";
const COLLAPSED: &str = "runs into a collapsed ruling of its ruled surface";
const NOT_UNIQUE: &str = "has no unique parameters on its";
const OVER_BUDGET: &str = "certified inversion of an edge sample onto a surface relation";

/// An inverted edge's span term, `d + e` plus the lens, is sampled to the
/// budget, and the face adds its triangles' term on top: on an atomic
/// surface too the bound lands a little above the budget (a cylinder sheet
/// without pcurves reports 1.09e-3 at 1e-3, on its atomic cylinder as on
/// its revolution). The cases here check that the bound holds, and that it
/// stays within this many budgets.
const INVERTED_CEILING: Scalar = 2.0;

fn without_pcurves(sheet: Sheet<'_>) -> Sheet<'_> {
    Sheet {
        pcurves: [false; 4],
        ..sheet
    }
}

/// `check_sheet` without the budget, within [`INVERTED_CEILING`] of it;
/// the bound.
fn assert_inverted(name: &str, support: Support<'_>, sheet: &Sheet<'_>, family: &str) -> Scalar {
    let (_, _, report) = check_sheet(name, support, sheet, family, false);
    let bound = report.bound.unwrap();
    assert!(
        bound <= INVERTED_CEILING * BUDGET,
        "{name}: bound {bound:e} beyond {INVERTED_CEILING} budgets"
    );
    bound
}

/// `check_closed_wall` without the budget, within [`INVERTED_CEILING`] of
/// it; the bound.
fn assert_inverted_wall(name: &str, wall: &Wall<'_>, expect: &Solid3<'_>) -> Scalar {
    let bound = check_closed_wall(name, wall, expect, false);
    assert!(
        bound <= INVERTED_CEILING * BUDGET,
        "{name}: bound {bound:e} beyond {INVERTED_CEILING} budgets"
    );
    bound
}

/// The relation's bound is the atomic surface's, to rounding.
fn assert_same_bound(name: &str, relation: Scalar, atomic: Scalar) {
    assert!(
        (relation - atomic).abs() <= 1e-9 * atomic,
        "{name}: {relation:e} on the relation against {atomic:e} on the atomic surface"
    );
}

fn cylinder_control(b: &mut GeometryGraphBuilder) -> NodeId {
    atomic(
        b,
        Surface::Cylinder(Cylinder {
            frame: frame_at(0.0),
            radius: RADIUS,
        }),
    )
}

fn extrusion(b: &mut GeometryGraphBuilder, curve: Curve3, direction: Vec3) -> NodeId {
    let swept_curve = push_curve3(b, curve);
    b.push(GeometryNode::SurfaceRelation(
        SurfaceRelation::LinearExtrusion {
            swept_curve,
            direction,
        },
    ))
    .unwrap()
}

/// The cylinder patch over `u` with its arcs and straight rulings.
fn cylinder_patch<'a>(u: (Scalar, Scalar)) -> Sheet<'a> {
    Sheet {
        u,
        ..cylinder_sheet(false, None)
    }
}

// --- linear extrusion ---------------------------------------------------------------

#[test]
fn an_extruded_cylinder_patch_without_pcurves_meshes_as_the_atomic_one() {
    let support = |b: &mut GeometryGraphBuilder| extruded_circle(b, Vec3::Z);
    // The second runs across the circle's seam at u = 0, which the cover
    // joins.
    for (name, u) in [("patch", (0.3, 2.0)), ("patch across u = 0", (-0.8, 0.9))] {
        let sheet = cylinder_patch(u);
        let relation = assert_inverted(&format!("extruded {name}"), &support, &sheet, EXTRUSION);
        let atomic = assert_inverted(
            &format!("cylinder {name}"),
            &cylinder_control,
            &sheet,
            "cylinder",
        );
        assert_same_bound(name, relation, atomic);
    }
}

#[test]
fn an_extruded_cylinder_wall_without_pcurves_is_a_watertight_solid() {
    let support = |b: &mut GeometryGraphBuilder| extruded_circle(b, Vec3::Z);
    let wall = |support| Wall {
        pcurves: false,
        ..cylinder_wall(support)
    };
    let relation = assert_inverted_wall(
        "extruded wall",
        &wall(&support),
        &Solid3 {
            family: EXTRUSION,
            ..cylinder_solid()
        },
    );
    let atomic = assert_inverted_wall(
        "cylinder wall",
        &wall(&cylinder_control),
        &Solid3 {
            family: "cylinder",
            ..cylinder_solid()
        },
    );
    assert_same_bound("extruded wall", relation, atomic);
}

/// A wall of one face bounded by its two rims, with no seam edge.
fn ring_wall(support: Support<'_>) -> GeomResult<Compiled> {
    let mut builder = GeometryGraphBuilder::new();
    let mut brep: BRep<NodeId> = BRep::default();
    let support = support(&mut builder);
    let low = brep.add_vertex(Vertex {
        position: Point3::new(RADIUS, 0.0, 0.0),
    });
    let high = brep.add_vertex(Vertex {
        position: Point3::new(RADIUS, 0.0, HEIGHT),
    });
    let mut rim = |vertex, z| {
        let curve = push_curve3(&mut builder, horizontal_circle(0.0, 0.0, z, RADIUS));
        brep.add_edge(Edge {
            start: vertex,
            end: vertex,
            curve: Some(curve),
        })
    };
    let (bottom, top) = (rim(low, 0.0), rim(high, HEIGHT));
    let ring = |edge, orientation| Loop {
        edges: vec![EdgeUse {
            edge,
            orientation,
            pcurve: None,
        }],
    };
    let bottom = brep.add_loop(ring(bottom, Orientation::Forward));
    let top = brep.add_loop(ring(top, Orientation::Reversed));
    let face = brep.add_face(Face {
        surface: Some(support),
        bounds: vec![
            FaceBound {
                loop_id: bottom,
                orientation: Orientation::Forward,
                outer: true,
            },
            FaceBound {
                loop_id: top,
                orientation: Orientation::Forward,
                outer: false,
            },
        ],
        orientation: Orientation::Forward,
    });
    brep.add_shell(Shell {
        faces: vec![(face, Orientation::Forward)],
        closed: false,
    });
    compile(builder, brep)
}

/// A full turn bounded by two rims and no seam edge is not triangulated
/// on an atomic cylinder either: its rings do not close in the parameter
/// plane. The relation comes to the same refusal, not to another one.
#[test]
fn a_full_turn_wall_bounded_by_its_two_rims_is_refused_as_the_atomic_one_is() {
    let support = |b: &mut GeometryGraphBuilder| extruded_circle(b, Vec3::Z);
    let refusal = |support| match ring_wall(support) {
        Ok((_, _, report)) => panic!("expected a refusal, got {report:?}"),
        Err(error) => error.to_string(),
    };
    let (relation, atomic) = (refusal(&support), refusal(&cylinder_control));
    assert!(atomic.contains("cannot be triangulated"), "{atomic}");
    assert_eq!(relation, atomic);
}

#[test]
fn an_obliquely_extruded_circle_without_pcurves_meshes_within_its_bound() {
    let direction = Vec3::new(0.4, 0.0, 2.0);
    let support = |b: &mut GeometryGraphBuilder| extruded_circle(b, direction);
    let point = |u: Scalar, v: Scalar| cylinder_sheet_point(u, 0.0) + direction * v;
    let sheet = Sheet {
        u: (0.2, 2.9),
        v: (0.0, 0.25),
        point: &point,
        curves: [
            Some(horizontal_circle(0.0, 0.0, 0.0, RADIUS)),
            None,
            Some(horizontal_circle(0.1, 0.0, HEIGHT, RADIUS)),
            None,
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    };
    assert_inverted("oblique extrusion", &support, &sheet, EXTRUSION);
}

/// The cubic Bezier profile at `u`, by de Casteljau.
fn casteljau(points: &[Point3], u: Scalar) -> Point3 {
    let mut p = points.to_vec();
    while p.len() > 1 {
        p = p.windows(2).map(|w| w[0].lerp(w[1], u)).collect();
    }
    p[0]
}

/// The control points of a cubic Bezier's piece over `a..b`.
fn bezier_piece(points: [Point3; 4], a: Scalar, b: Scalar) -> [Point3; 4] {
    let split = |p: [Point3; 4], t: Scalar| {
        let l1 = [p[0].lerp(p[1], t), p[1].lerp(p[2], t), p[2].lerp(p[3], t)];
        let l2 = [l1[0].lerp(l1[1], t), l1[1].lerp(l1[2], t)];
        let m = l2[0].lerp(l2[1], t);
        ([p[0], l1[0], l2[0], m], [m, l2[1], l1[2], p[3]])
    };
    split(split(points, b).0, a / b).1
}

#[test]
fn an_extruded_cubic_profile_without_pcurves_meshes_within_its_bound() {
    let direction = Vec3::new(0.1, 0.8, 0.0);
    let support = |b: &mut GeometryGraphBuilder| extrusion(b, bezier(bezier_points()), direction);
    let point = |u: Scalar, v: Scalar| casteljau(&bezier_points(), u) + direction * v;
    let lifted = bezier_points().map(|p| p + direction * 0.5);
    let sheet = Sheet {
        u: (0.0, 1.0),
        v: (0.0, 0.5),
        point: &point,
        curves: [
            Some(bezier(bezier_points())),
            None,
            Some(bezier(lifted)),
            None,
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    };
    assert_inverted("extruded cubic", &support, &sheet, EXTRUSION);
}

// --- revolution ---------------------------------------------------------------------

fn frustum_revolution(b: &mut GeometryGraphBuilder) -> NodeId {
    revolution(
        b,
        line3(Point3::new(0.2, 0.0, 0.0), Vec3::new(0.2, 0.0, 1.0)),
        Point3::ZERO,
        Vec3::Z,
    )
}

fn frustum_sheet_point(u: Scalar, v: Scalar) -> Point3 {
    let r = 0.2 + 0.2 * v;
    Point3::new(r * u.cos(), r * u.sin(), v)
}

fn frustum_patch<'a>(u: (Scalar, Scalar)) -> Sheet<'a> {
    Sheet {
        u,
        v: (0.0, HEIGHT),
        point: &frustum_sheet_point,
        curves: [
            Some(horizontal_circle(0.0, 0.0, 0.0, 0.2)),
            None,
            Some(horizontal_circle(0.0, 0.0, HEIGHT, 0.3)),
            None,
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    }
}

#[test]
fn a_revolved_slanted_line_without_pcurves_meshes_as_its_frustum() {
    let family = "surface of revolution";
    assert_inverted(
        "frustum patch",
        &frustum_revolution,
        &frustum_patch((0.4, 2.2)),
        family,
    );
    // Across u = pi, where the angle read back wraps.
    assert_inverted(
        "frustum patch across u = pi",
        &frustum_revolution,
        &frustum_patch((2.5, 3.9)),
        family,
    );
    let wall = Wall {
        pcurves: false,
        ..frustum_wall(&frustum_revolution)
    };
    assert_inverted_wall("frustum wall", &wall, &frustum_solid());
}

/// The revolved wall shares each rim with its planar cap: neither use has
/// a pcurve, both invert the rim's one set of samples.
#[test]
fn a_revolved_line_wall_and_its_caps_share_their_rims_without_pcurves() {
    let wall = |support| Wall {
        pcurves: false,
        ..cylinder_wall(support)
    };
    let relation = assert_inverted_wall(
        "revolved line wall",
        &wall(&cylinder_revolution),
        &cylinder_solid(),
    );
    let atomic = assert_inverted_wall(
        "cylinder wall",
        &wall(&cylinder_control),
        &Solid3 {
            family: "cylinder",
            ..cylinder_solid()
        },
    );
    assert_same_bound("revolved line wall", relation, atomic);
}

fn meridian(u: Scalar) -> Curve3 {
    circle_in(
        Point3::new(1.0 + 0.4 * u.cos(), 2.0 + 0.4 * u.sin(), 0.1),
        Vec3::new(u.cos(), u.sin(), 0.0),
        Vec3::Z,
        0.1,
    )
}

/// The torus patch over `u` by `v`, its rims at constant `v` and its
/// meridians at constant `u`.
fn torus_sheet<'a>(u: (Scalar, Scalar), v: (Scalar, Scalar)) -> Sheet<'a> {
    let rim = |v: Scalar| horizontal_circle(1.0, 2.0, 0.1 + 0.1 * v.sin(), 0.4 + 0.1 * v.cos());
    Sheet {
        u,
        v,
        point: &torus_point,
        curves: [
            Some(rim(v.0)),
            Some(meridian(u.1)),
            Some(rim(v.1)),
            Some(meridian(u.0)),
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    }
}

fn torus_revolution(b: &mut GeometryGraphBuilder) -> NodeId {
    revolution(b, torus_profile(), Point3::new(1.0, 2.0, 0.0), Vec3::Z)
}

fn torus_control(b: &mut GeometryGraphBuilder) -> NodeId {
    atomic(
        b,
        Surface::Torus(Torus {
            frame: Frame3 {
                origin: Point3::new(1.0, 2.0, 0.1),
                ..frame_at(0.0)
            },
            major_radius: 0.4,
            minor_radius: 0.1,
        }),
    )
}

#[test]
fn a_revolved_circle_patch_without_pcurves_meshes_as_its_torus() {
    let family = "surface of revolution";
    // The second runs across both seams: the turn's at u = pi and the
    // profile's at v = 0.
    for (name, sheet) in [
        ("torus patch", without_pcurves(torus_patch(&torus_point))),
        (
            "torus patch across both seams",
            torus_sheet((2.6, 3.7), (-0.6, 0.5)),
        ),
    ] {
        // The relation's derivative bounds are not the torus's own, so
        // neither is its bound; the atomic control checks the fixture.
        assert_inverted(name, &torus_revolution, &sheet, family);
        assert_inverted(name, &torus_control, &sheet, "torus");
    }
}

#[test]
fn a_revolved_cubic_profile_without_pcurves_meshes_within_its_bound() {
    let support = |b: &mut GeometryGraphBuilder| {
        revolution(b, bezier(bezier_points()), Point3::ZERO, Vec3::Z)
    };
    let turned = bezier_points().map(|p| Point3::new(-p.x, -p.y, p.z));
    let sheet = Sheet {
        u: (0.0, PI),
        v: (0.0, 1.0),
        point: &bezier_point,
        curves: [
            Some(horizontal_circle(0.0, 0.0, 0.0, 0.3)),
            Some(bezier(turned)),
            Some(horizontal_circle(0.0, 0.0, 0.3, 0.3)),
            Some(bezier(bezier_points())),
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    };
    assert_inverted("revolved cubic", &support, &sheet, "surface of revolution");
}

#[test]
fn a_revolved_sheet_with_a_window_without_pcurves_meshes_round_it() {
    let sheet = Sheet {
        window: Some(Window {
            u: (1.2, 1.9),
            v: (0.15, 0.35),
            curves: [
                Some(horizontal_circle(0.0, 0.0, 0.15, RADIUS)),
                None,
                Some(horizontal_circle(0.0, 0.0, 0.35, RADIUS)),
                None,
            ],
        }),
        ..cylinder_sheet(false, None)
    };
    let (mesh, _, _) = check_sheet(
        "revolved sheet with a window",
        &cylinder_revolution,
        &sheet,
        "surface of revolution",
        false,
    );
    for t in mesh.indices.as_chunks::<3>().0 {
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        let m = (a + b + c) / 3.0;
        let (u, z) = (m.y.atan2(m.x), m.z);
        let inside = u > 1.2 + 0.01 && u < 1.9 - 0.01 && z > 0.15 + 0.01 && z < 0.35 - 0.01;
        assert!(!inside, "a triangle centred in the window at ({u}, {z})");
    }
}

#[test]
fn a_ring_mixing_uses_with_and_without_pcurves_meshes_within_its_bound() {
    for pcurves in [[true, false, true, false], [false, true, false, true]] {
        let sheet = Sheet {
            pcurves,
            ..cylinder_sheet(true, None)
        };
        assert_inverted(
            &format!("mixed ring {pcurves:?}"),
            &cylinder_revolution,
            &sheet,
            "surface of revolution",
        );
    }
}

#[test]
fn the_same_face_with_and_without_pcurves_is_certified_both_ways() {
    let family = "surface of revolution";
    assert_sheet(
        "with pcurves",
        &cylinder_revolution,
        &cylinder_sheet(true, None),
        family,
    );
    let sheet = cylinder_sheet(false, None);
    let relation = assert_inverted("without pcurves", &cylinder_revolution, &sheet, family);
    let atomic = assert_inverted("atomic without", &cylinder_control, &sheet, "cylinder");
    assert_same_bound("without pcurves", relation, atomic);
}

#[test]
fn the_same_face_meshes_the_same_on_every_call() {
    let sheet = without_pcurves(torus_patch(&torus_point));
    let (first, _, first_report) = open_sheet(&torus_revolution, &sheet).unwrap();
    for _ in 0..2 {
        let (again, _, report) = open_sheet(&torus_revolution, &sheet).unwrap();
        assert_eq!(first.positions, again.positions);
        assert_eq!(first.indices, again.indices);
        assert_eq!(first_report.bound, report.bound);
    }
}

// --- ruled surfaces -------------------------------------------------------------------

fn saddle_point(u: Scalar, v: Scalar) -> Point3 {
    Point3::new(u * (1.0 - v), v, u * v)
}

#[test]
fn a_ruled_saddle_with_a_window_without_pcurves_meshes_within_its_bound() {
    let support = |b: &mut GeometryGraphBuilder| {
        ruled(
            b,
            [
                (line3(Point3::ZERO, Vec3::X), 0.0, 1.0),
                (line3(Point3::new(0.0, 1.0, 0.0), Vec3::Z), 0.0, 1.0),
            ],
        )
    };
    let sheet = Sheet {
        u: (0.0, 1.0),
        v: (0.0, 1.0),
        point: &saddle_point,
        curves: [None, None, None, None],
        pcurves: [false; 4],
        hole: None,
        window: Some(Window {
            u: (0.3, 0.6),
            v: (0.3, 0.6),
            curves: [None, None, None, None],
        }),
    };
    assert_inverted("ruled saddle", &support, &sheet, RULED);
}

#[test]
fn an_arc_ruled_against_a_line_without_pcurves_meshes_within_its_bound() {
    let support = |b: &mut GeometryGraphBuilder| arc_line_support(b, false);
    let sheet = without_pcurves(unit_sheet(
        &arc_line_point,
        [
            Some(horizontal_circle(0.0, 0.0, 0.0, 1.0)),
            None,
            Some(line3(Point3::new(1.0, 0.0, 1.0), Vec3::new(-1.0, 1.0, 0.0))),
            None,
        ],
    ));
    assert_inverted("arc against a line", &support, &sheet, RULED);
}

// --- adversarial ----------------------------------------------------------------------

/// What an adversarial case may come to.
enum Outcome {
    /// A certified bound, which must hold.
    Certified,
    /// A report unbounded for this reason.
    Unbounded(&'static str),
    /// A refusal whose text holds this.
    Refused(&'static str),
}

/// The case comes to one of `allowed`; whatever it reports, a certified
/// bound is never below the deviation measured at `samples`.
fn honest(name: &str, result: GeomResult<Compiled>, samples: &[Point3], allowed: &[Outcome]) {
    match result {
        Err(error) => {
            let text = error.to_string();
            eprintln!("{name}: refused, {text}");
            assert!(
                allowed
                    .iter()
                    .any(|o| matches!(o, Outcome::Refused(s) if text.contains(s))),
                "{name}: refused by an outcome not listed: {error:?}"
            );
        }
        Ok((mesh, _, report)) => match report.bound {
            Some(bound) => {
                let worst = farthest(&mesh, samples);
                eprintln!(
                    "{name}: certified {bound:e}, measured {worst:e}, {} triangles",
                    mesh.indices.len() / 3
                );
                // The samples are rounded themselves: a bound of zero is met to that.
                assert!(
                    worst <= bound * (1.0 + 1e-9) + 1e-14,
                    "{name}: certified {bound:e} below the measured {worst:e}"
                );
                assert!(
                    allowed.iter().any(|o| matches!(o, Outcome::Certified)),
                    "{name}: certified {bound:e}, an outcome not listed"
                );
            }
            None => {
                let reasons: Vec<&str> = report
                    .contributions
                    .iter()
                    .filter_map(|c| match c.bound {
                        DeviationBound::Unbounded(reason) => Some(reason),
                        _ => None,
                    })
                    .collect();
                assert!(
                    allowed.iter().any(|o| matches!(
                        o,
                        Outcome::Unbounded(s) if reasons.iter().any(|r| r.contains(s))
                    )),
                    "{name}: unbounded for a reason not listed: {reasons:?}"
                );
            }
        },
    }
}

fn honest_sheet(name: &str, support: Support<'_>, sheet: &Sheet<'_>, allowed: &[Outcome]) {
    honest(
        name,
        open_sheet(support, sheet),
        &sheet_samples(sheet),
        allowed,
    );
}

#[test]
fn a_frustum_ten_tolerances_wide_at_its_end_is_certified_or_unbounded_by_name() {
    let tau = BUDGET;
    let support = |b: &mut GeometryGraphBuilder| {
        revolution(
            b,
            line3(Point3::new(10.0 * tau, 0.0, 0.0), Vec3::new(0.2, 0.0, 1.0)),
            Point3::ZERO,
            Vec3::Z,
        )
    };
    let point = |u: Scalar, v: Scalar| {
        let r = 10.0 * tau + 0.2 * v;
        Point3::new(r * u.cos(), r * u.sin(), v)
    };
    let sheet = Sheet {
        point: &point,
        curves: [
            Some(horizontal_circle(0.0, 0.0, 0.0, 10.0 * tau)),
            None,
            Some(horizontal_circle(0.0, 0.0, HEIGHT, 10.0 * tau + 0.1)),
            None,
        ],
        ..frustum_patch((0.4, 2.2))
    };
    honest_sheet(
        "narrow frustum",
        &support,
        &sheet,
        &[Outcome::Certified, Outcome::Unbounded(LENS)],
    );
}

#[test]
fn an_edge_through_the_apex_of_a_revolved_line_is_refused_at_the_axis() {
    let support = |b: &mut GeometryGraphBuilder| {
        revolution(
            b,
            line3(Point3::ZERO, Vec3::new(0.2, 0.0, 1.0)),
            Point3::ZERO,
            Vec3::Z,
        )
    };
    let point = |u: Scalar, v: Scalar| Point3::new(0.2 * v * u.cos(), 0.2 * v * u.sin(), v);
    let sheet = Sheet {
        u: (0.4, 2.2),
        v: (-0.5, 0.5),
        point: &point,
        curves: [
            Some(circle_in(
                Point3::new(0.0, 0.0, -0.5),
                -Vec3::X,
                -Vec3::Y,
                0.1,
            )),
            None,
            Some(horizontal_circle(0.0, 0.0, 0.5, 0.1)),
            None,
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    };
    honest_sheet(
        "through the apex",
        &support,
        &sheet,
        &[Outcome::Refused(AXIS)],
    );
}

/// `c(s) = (u^3, 0, u)` with `u = 2s - 1`, scaled by 0.3: its tangent runs
/// along `z` at `s = 1/2`.
fn cubic_fold() -> [Point3; 4] {
    [
        (-1.0, -1.0),
        (1.0, -1.0 / 3.0),
        (-1.0, 1.0 / 3.0),
        (1.0, 1.0),
    ]
    .map(|(x, z)| Point3::new(0.3 * x, 0.0, 0.3 * z))
}

#[test]
fn a_profile_tangent_to_the_direction_is_unbounded_or_refused_by_name() {
    let support = |b: &mut GeometryGraphBuilder| extrusion(b, bezier(cubic_fold()), Vec3::Z);
    let point = |u: Scalar, v: Scalar| casteljau(&cubic_fold(), u) + Vec3::Z * v;
    let (a, b) = (0.3, 0.7);
    let low = bezier_piece(cubic_fold(), a, b);
    let sheet = Sheet {
        u: (a, b),
        v: (0.0, HEIGHT),
        point: &point,
        curves: [
            Some(bezier(low)),
            None,
            Some(bezier(low.map(|p| p + Vec3::Z * HEIGHT))),
            None,
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    };
    honest_sheet(
        "tangent to the direction",
        &support,
        &sheet,
        &[
            Outcome::Unbounded(LENS),
            Outcome::Refused(NOT_UNIQUE),
            Outcome::Refused(OVER_BUDGET),
        ],
    );
}

#[test]
fn a_profile_extruded_in_its_own_plane_is_refused_as_not_unique() {
    let support = |b: &mut GeometryGraphBuilder| {
        extrusion(b, circle_in(Point3::ZERO, Vec3::X, Vec3::Z, 0.3), Vec3::X)
    };
    let point = |u: Scalar, v: Scalar| Point3::new(0.3 * u.cos() + v, 0.0, 0.3 * u.sin());
    let sheet = Sheet {
        u: (0.3, 1.2),
        v: (0.0, HEIGHT),
        point: &point,
        curves: [
            Some(circle_in(Point3::ZERO, Vec3::X, Vec3::Z, 0.3)),
            None,
            Some(circle_in(
                Point3::new(HEIGHT, 0.0, 0.0),
                Vec3::X,
                Vec3::Z,
                0.3,
            )),
            None,
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    };
    honest_sheet(
        "in its own plane",
        &support,
        &sheet,
        &[Outcome::Refused(NOT_UNIQUE)],
    );
}

#[test]
fn a_full_circle_revolved_about_its_diameter_is_refused_as_not_unique() {
    let support =
        |b: &mut GeometryGraphBuilder| revolution(b, zone_circle(), Point3::ZERO, Vec3::Z);
    let wall = Wall {
        pcurves: false,
        ..zone_wall(&support)
    };
    honest(
        "sphere covered twice",
        closed_wall(&wall),
        &[],
        &[Outcome::Refused(NOT_UNIQUE), Outcome::Refused(AXIS)],
    );
}

#[test]
fn a_line_perpendicular_to_the_axis_is_refused_as_not_unique() {
    let support = |b: &mut GeometryGraphBuilder| {
        revolution(
            b,
            line3(Point3::new(0.0, 0.0, 0.2), Vec3::X),
            Point3::ZERO,
            Vec3::Z,
        )
    };
    let point = |u: Scalar, v: Scalar| Point3::new(v * u.cos(), v * u.sin(), 0.2);
    let sheet = Sheet {
        u: (0.3, 1.2),
        v: (0.1, 0.3),
        point: &point,
        curves: [
            Some(horizontal_circle(0.0, 0.0, 0.2, 0.1)),
            None,
            Some(horizontal_circle(0.0, 0.0, 0.2, 0.3)),
            None,
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    };
    honest_sheet(
        "plane covered twice",
        &support,
        &sheet,
        &[Outcome::Refused(NOT_UNIQUE)],
    );
}

/// A cubic Bezier in the `xy` plane crossing itself on `x = 0`, symmetric
/// under `x -> -x` with `s -> 1 - s`.
fn figure_eight() -> [Point3; 4] {
    [(-1.0, 0.0), (2.0, 1.5), (-2.0, 1.5), (1.0, 0.0)].map(|(x, y)| Point3::new(x, y, 0.0))
}

#[test]
fn a_self_crossing_profile_is_refused_on_its_crossing_line() {
    // The crossing is at `s` and `1 - s` with `x(s) = 0`, `s` in (0, 1/4).
    let (mut lo, mut hi) = (0.0, 0.25);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if casteljau(&figure_eight(), mid).x < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let s = 0.5 * (lo + hi);
    let support = |b: &mut GeometryGraphBuilder| extrusion(b, bezier(figure_eight()), Vec3::Z);
    let point = |u: Scalar, v: Scalar| casteljau(&figure_eight(), u) + Vec3::Z * v;
    let low = bezier_piece(figure_eight(), s, s + 0.15);
    let sheet = Sheet {
        u: (s, s + 0.15),
        v: (0.0, HEIGHT),
        point: &point,
        curves: [
            Some(bezier(low)),
            None,
            Some(bezier(low.map(|p| p + Vec3::Z * HEIGHT))),
            None,
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    };
    honest_sheet(
        "figure eight",
        &support,
        &sheet,
        &[Outcome::Refused(NOT_UNIQUE)],
    );
}

#[test]
fn an_edge_ten_tolerances_off_its_surface_is_refused_with_a_floor() {
    let support = |b: &mut GeometryGraphBuilder| extruded_circle(b, Vec3::Z);
    let off = RADIUS + 10.0 * BUDGET;
    let point = |u: Scalar, v: Scalar| {
        let r = if v == HEIGHT { off } else { RADIUS };
        Point3::new(r * u.cos(), r * u.sin(), v)
    };
    let sheet = Sheet {
        point: &point,
        curves: [
            Some(horizontal_circle(0.0, 0.0, 0.0, RADIUS)),
            None,
            Some(horizontal_circle(0.0, 0.0, HEIGHT, off)),
            None,
        ],
        ..cylinder_patch((0.3, 2.0))
    };
    let text = refused(open_sheet(&support, &sheet)).to_string();
    let floor: Scalar = text
        .split("leaves its surface of linear extrusion by at least ")
        .nth(1)
        .and_then(|rest| rest.split(':').next())
        .unwrap_or_else(|| panic!("{text}"))
        .parse()
        .unwrap();
    assert!(floor > BUDGET && floor <= 10.0 * BUDGET, "{floor:e}");
}

/// A closed cubic B-spline circle of `RADIUS` in the `xy` plane, its seam at
/// `(RADIUS, 0, 0)` and its knots at the quarters.
fn closed_spline_circle() -> Curve3 {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let p = |x: Scalar, y: Scalar| Point3::new(x * RADIUS, y * RADIUS, 0.0);
    Curve3::BSpline(BSplineCurve3 {
        degree: 2,
        control_points: vec![
            p(1.0, 0.0),
            p(1.0, 1.0),
            p(0.0, 1.0),
            p(-1.0, 1.0),
            p(-1.0, 0.0),
            p(-1.0, -1.0),
            p(0.0, -1.0),
            p(1.0, -1.0),
            p(1.0, 0.0),
        ],
        knots: vec![0.0, 0.25, 0.5, 0.75, 1.0],
        multiplicities: vec![3, 2, 2, 2, 3],
        weights: Some(vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0]),
        closed: true,
        self_intersect: None,
        knot_spec: KnotSpec::Unspecified,
    })
}

#[test]
fn a_seam_edge_of_a_closed_spline_profile_is_refused_as_not_unique() {
    let support = |b: &mut GeometryGraphBuilder| extrusion(b, closed_spline_circle(), Vec3::Z);
    // Exact at the knots 0 and 1/4, the patch's corners.
    let point = |u: Scalar, v: Scalar| cylinder_sheet_point(TAU * u, v);
    let sheet = Sheet {
        u: (0.0, 0.25),
        point: &point,
        ..cylinder_patch((0.0, FRAC_PI_2))
    };
    honest_sheet(
        "closed spline seam",
        &support,
        &sheet,
        &[Outcome::Refused(NOT_UNIQUE)],
    );
}

/// One face over `support` bounded by `corners`, edge `i` running from
/// corner `i` to the next with 3D curve `curves[i]`, no pcurves.
fn polygon_face(
    support: Support<'_>,
    corners: &[Point3],
    curves: Vec<Option<Curve3>>,
) -> GeomResult<Compiled> {
    let edges = corners.iter().zip(curves);
    let edges = edges.map(|(&corner, curve)| (corner, curve, None));
    face_of(support, edges.collect(), Orientation::Forward)
}

/// A face of one loop, each edge given by its start, its curve and its pcurve.
fn face_of(
    support: Support<'_>,
    edges: Vec<(Point3, Option<Curve3>, Option<axiolid_curve::Curve2>)>,
    orientation: Orientation,
) -> GeomResult<Compiled> {
    let mut builder = GeometryGraphBuilder::new();
    let mut brep: BRep<NodeId> = BRep::default();
    let support = support(&mut builder);
    let vertices: Vec<_> = edges
        .iter()
        .map(|&(position, ..)| brep.add_vertex(Vertex { position }))
        .collect();
    let edges = edges
        .into_iter()
        .enumerate()
        .map(|(i, (_, curve, pcurve))| {
            let pcurve = pcurve.map(|c| builder.push(GeometryNode::Curve2(c)).unwrap());
            let curve = curve.map(|c| push_curve3(&mut builder, c));
            let edge = brep.add_edge(Edge {
                start: vertices[i],
                end: vertices[(i + 1) % vertices.len()],
                curve,
            });
            EdgeUse {
                edge,
                orientation: Orientation::Forward,
                pcurve,
            }
        })
        .collect();
    let loop_id = brep.add_loop(Loop { edges });
    let face = brep.add_face(Face {
        surface: Some(support),
        bounds: vec![FaceBound {
            loop_id,
            orientation: Orientation::Forward,
            outer: true,
        }],
        orientation,
    });
    let shell = brep.add_shell(Shell {
        faces: vec![(face, Orientation::Forward)],
        closed: false,
    });
    brep.add_solid(Solid {
        outer: shell,
        voids: Vec::new(),
    });
    compile(builder, brep)
}

/// Edges ending at a ruled surface's apex close the face there with a pole
/// row (#463, ADR 0112): the apex is not inverted, its `v` is the apex's
/// side and its `u` the neighbouring sample's.
#[test]
fn an_edge_into_a_ruled_apex_closes_at_the_apex() {
    let apex = Point3::new(0.0, 0.0, 1.0);
    let support = |b: &mut GeometryGraphBuilder| {
        let curve = push_curve3(b, horizontal_circle(0.0, 0.0, 0.0, 1.0));
        b.push(GeometryNode::SurfaceRelation(SurfaceRelation::Ruled {
            first: RuledSide::Curve {
                curve,
                interval: Interval {
                    start: 0.0,
                    end: FRAC_PI_2,
                },
            },
            second: RuledSide::Apex(apex),
        }))
        .unwrap()
    };
    let rim = |angle: Scalar| Point3::new(angle.cos(), angle.sin(), 0.0);
    let corners = [rim(0.2), rim(1.2), apex];
    let result = polygon_face(
        &support,
        &corners,
        vec![Some(horizontal_circle(0.0, 0.0, 0.0, 1.0)), None, None],
    );
    let mut samples = Vec::new();
    for i in 0..=60 {
        for j in 0..=30 {
            let (s, v) = (i as Scalar / 60.0, j as Scalar / 30.0);
            samples.push(rim(0.2 + s) * (1.0 - v) + apex * v);
        }
    }
    honest("into the apex", result, &samples, &[Outcome::Certified]);
    // An edge through the apex, a corner of its polyline there, still has
    // a sample at it that is no end of the edge: refused by name.
    let through = [rim(0.2), apex, rim(1.2)];
    let result = polygon_face(
        &support,
        &[rim(0.2), rim(1.2)],
        vec![
            Some(horizontal_circle(0.0, 0.0, 0.0, 1.0)),
            Some(Curve3::Polyline(axiolid_curve::Polyline3 {
                points: through.iter().rev().copied().collect(),
                closed: false,
            })),
        ],
    );
    honest("through the apex", result, &[], &[Outcome::Refused(APEX)]);
}

/// `cos(t) X + sin(t) y`, the side of a ruled surface that starts at `X`.
fn arc_from_x(y: Vec3) -> Curve3 {
    circle_in(Point3::ZERO, Vec3::X, y, 1.0)
}

/// Two arcs that leave `X` apart, ruled together as far as the angle `end`, and
/// the surface's point at `(u, v)`.
fn parting_arcs(b: &mut GeometryGraphBuilder, end: Scalar) -> NodeId {
    ruled(b, SLANTS.map(|y| (arc_from_x(y), 0.0, end)))
}

const SLANTS: [Vec3; 2] = [Vec3::Y, Vec3::new(0.0, 0.8, 0.6)];

fn parting_point(end: Scalar, u: Scalar, v: Scalar) -> Point3 {
    let [a, b] = SLANTS.map(|y| Vec3::X * (u * end).cos() + y * (u * end).sin());
    a * (1.0 - v) + b * v
}

/// The face the two arcs of [`parting_arcs`] and the ruling between their ends
/// bound, walked anticlockwise in `(u, v)`; at `end = pi` that ruling has no
/// length either and is no edge.
fn parting_face(end: Scalar, pcurves: bool, orientation: Orientation) -> GeomResult<Compiled> {
    let support = |b: &mut GeometryGraphBuilder| parting_arcs(b, end);
    let back = Some(arc_from_x(-SLANTS[1]));
    let line = |a: (Scalar, Scalar), b: (Scalar, Scalar)| pcurves.then(|| polyline(&[a, b]));
    let (first, last) = (line((0.0, 0.0), (1.0, 0.0)), line((1.0, 1.0), (0.0, 1.0)));
    let out = Some(arc_from_x(SLANTS[0]));
    let far = |v| parting_point(end, 1.0, v);
    let edges = if end < PI {
        let ruling = line((1.0, 0.0), (1.0, 1.0));
        vec![
            (Point3::X, out, first),
            (far(0.0), None, ruling),
            (far(1.0), back, last),
        ]
    } else {
        vec![(Point3::X, out, first), (-Point3::X, back, last)]
    };
    face_of(&support, edges, orientation)
}

/// A ruled surface whose sides meet at an end ends in a point there, a pole of the
/// surface read with its parameters exchanged (#502): the face closes at it with
/// or without pcurves, facing the side its flag says.
#[test]
fn a_face_reaching_a_collapsed_ruling_closes_there() {
    for (end, name) in [(1.0, "one end"), (PI, "both ends")] {
        for pcurves in [false, true] {
            for (orientation, side) in [(Orientation::Forward, 1.0), (Orientation::Reversed, -1.0)]
            {
                let name = format!("{name}, pcurves {pcurves}, {orientation:?}");
                let result = parting_face(end, pcurves, orientation);
                let (mesh, _, report) = result.clone().unwrap_or_else(|e| panic!("{name}: {e}"));
                let mut samples = Vec::new();
                for i in 0..=60 {
                    for j in 0..=30 {
                        let (u, v) = (i as Scalar / 60.0, j as Scalar / 30.0);
                        samples.push(parting_point(end, u, v));
                    }
                }
                honest(&name, result, &samples, &[Outcome::Certified]);
                assert!(report.bound.expect("certified") <= BUDGET, "{name}");
                for t in mesh.triangles() {
                    let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                    let normal = (b - a).cross(c - a);
                    let along = parting_normal(end, (a + b + c) / 3.0);
                    assert!(side * normal.dot(along) > 0.0, "{name}: {t:?}");
                }
            }
        }
    }
}

/// `S_u x S_v` of [`parting_arcs`] where it is nearest `p`, on a grid.
fn parting_normal(end: Scalar, p: Point3) -> Vec3 {
    let (mut best, mut at) = (Scalar::INFINITY, (0.5, 0.5));
    for i in 1..200 {
        for j in 0..=20 {
            let (u, v) = (i as Scalar / 200.0, j as Scalar / 20.0);
            let off = (parting_point(end, u, v) - p).length();
            if off < best {
                (best, at) = (off, (u, v));
            }
        }
    }
    let (u, v) = at;
    let h = 1e-6;
    let su = parting_point(end, u + h, v) - parting_point(end, u - h, v);
    su.cross(parting_point(end, u, 1.0) - parting_point(end, u, 0.0))
}

/// Straight sides that meet, a flat triangle.
#[test]
fn a_flat_face_reaching_a_collapsed_ruling_is_exact() {
    let support = |b: &mut GeometryGraphBuilder| {
        let down = line3(Point3::Z, Vec3::new(1.0, 0.0, -1.0));
        ruled(
            b,
            [(line3(Point3::ZERO, Vec3::X), 0.0, 1.0), (down, 0.0, 1.0)],
        )
    };
    let corners = [Point3::ZERO, Point3::X, Point3::Z];
    let result = polygon_face(&support, &corners, vec![None, None, None]);
    let samples = [Point3::new(0.25, 0.0, 0.25), Point3::new(0.9, 0.0, 0.05)];
    honest("flat", result, &samples, &[Outcome::Certified]);
}

/// A ruling of no length between the ends of the surface is no pole: its rulings go
/// on past it.
#[test]
fn an_edge_into_a_collapsed_ruling_between_the_ends_is_refused_there() {
    let support = |b: &mut GeometryGraphBuilder| {
        let up = line3(Point3::new(0.0, 0.0, -0.5), Vec3::new(1.0, 0.0, 1.0));
        ruled(
            b,
            [(line3(Point3::ZERO, Vec3::X), 0.0, 1.0), (up, 0.0, 1.0)],
        )
    };
    let corners = [
        Point3::new(0.5, 0.0, 0.0),
        Point3::X,
        Point3::new(1.0, 0.0, 0.5),
    ];
    let result = polygon_face(&support, &corners, vec![None, None, None]);
    honest("between", result, &[], &[Outcome::Refused(COLLAPSED)]);
}

/// An edge crossing the seam of a closed swept spline off a sample: the
/// spline has no period, so its samples' parameters jump by the domain
/// there and the edge is refused, not read by continuity.
#[test]
fn an_edge_across_a_closed_spline_s_seam_off_a_sample_is_refused_as_not_unique() {
    let support = |b: &mut GeometryGraphBuilder| extrusion(b, closed_spline_circle(), Vec3::Z);
    let sheet = cylinder_patch((-0.4, 0.7));
    honest_sheet(
        "across the closed spline's seam",
        &support,
        &sheet,
        &[Outcome::Refused(NOT_UNIQUE)],
    );
}

fn flat_ellipse(z: Scalar, a: Scalar, b: Scalar) -> Curve3 {
    Curve3::Ellipse(axiolid_curve::Ellipse3 {
        frame: frame_at(z),
        semi_axis_x: a,
        semi_axis_y: b,
    })
}

/// Over a flat ellipse's vertex the generators move at the short
/// semi-axis's speed, not the long one's: edges a fraction of the tolerance
/// off the surface are no fold, and the face is certified against the exact
/// surface.
#[test]
fn a_flat_ellipse_extruded_over_its_slow_vertex_is_no_fold() {
    for (a, b, off) in [(3.0, 0.1, 0.1), (1.2, 0.1, 0.7)] {
        let off = off * BUDGET;
        let support =
            move |bld: &mut GeometryGraphBuilder| extrusion(bld, flat_ellipse(0.0, a, b), Vec3::Z);
        let given =
            move |u: Scalar, v: Scalar| Point3::new((a + off) * u.cos(), (b + off) * u.sin(), v);
        let exact = move |u: Scalar, v: Scalar| Point3::new(a * u.cos(), b * u.sin(), v);
        let sheet = Sheet {
            point: &given,
            curves: [
                Some(flat_ellipse(0.0, a + off, b + off)),
                None,
                Some(flat_ellipse(HEIGHT, a + off, b + off)),
                None,
            ],
            ..cylinder_patch((-0.3, 0.3))
        };
        let inside = Sheet {
            point: &exact,
            ..cylinder_patch((-0.29, 0.29))
        };
        honest(
            &format!("ellipse {a} x {b}, edges {off:e} off"),
            open_sheet(&support, &sheet),
            &sheet_samples(&inside),
            &[Outcome::Certified],
        );
    }
}

/// Quarter arcs of radii 1 and 10 ruled to one of radius 0.03 a unit apart: near the small rim
/// the ruling pivots, and the edges' samples must be as close there as the lens needs. Only there
/// (#497): sampled so all along, the first took 49,000 triangles and the second ran out of
/// vertices after minutes. Both are certified within the budget, as with pcurves.
#[test]
fn a_ruling_pivoting_about_a_slow_rim_is_sampled_closely_only_there() {
    let small = 0.03;
    for (big, most) in [(1.0, 6), (10.0, 6)] {
        let support = move |bld: &mut GeometryGraphBuilder| {
            ruled(
                bld,
                [
                    (horizontal_circle(0.0, 0.0, 0.0, big), 0.0, FRAC_PI_2),
                    (horizontal_circle(0.0, 0.0, 1.0, small), 0.0, FRAC_PI_2),
                ],
            )
        };
        let exact = move |u: Scalar, v: Scalar| {
            let angle = FRAC_PI_2 * u;
            Point3::new(angle.cos(), angle.sin(), 0.0) * (big * (1.0 - v) + small * v)
                + Point3::new(0.0, 0.0, v)
        };
        let curves = || {
            [
                Some(horizontal_circle(0.0, 0.0, 0.0, big)),
                None,
                Some(horizontal_circle(0.0, 0.0, 1.0, small)),
                None,
            ]
        };
        let name = format!("ruling pivoting {big}:{small}");
        let with = check_sheet(
            &format!("{name}, pcurves"),
            &support,
            &unit_sheet(&exact, curves()),
            RULED,
            true,
        );
        let without = without_pcurves(unit_sheet(&exact, curves()));
        let (mesh, _, report) = check_sheet(&name, &support, &without, RULED, false);
        let bound = report.bound.unwrap();
        assert!(bound <= BUDGET, "{name}: {bound:e}");
        let (cheap, dear) = (with.0.indices.len() / 3, mesh.indices.len() / 3);
        assert!(
            dear < most * cheap,
            "{name}: {dear} triangles without pcurves against {cheap} with them"
        );
        // The small rim turns as far as the big one in a fraction of its length: the ruling
        // between them has more of its samples in the half beside it.
        let beside = |low: bool| {
            let on = |p: &&Point3| p.y.abs() < 1e-12 && p.z > 0.0 && p.z < 1.0;
            mesh.positions
                .iter()
                .filter(on)
                .filter(|p| (p.z < 0.5) == low)
                .count()
        };
        assert!(
            beside(false) > 2 * beside(true),
            "{name}: {} and {}",
            beside(true),
            beside(false)
        );
    }
}

/// Two straight pieces meeting at `knot` with a corner: `(0, 0)` to `(3, 0)`
/// at speed `3 / knot`, then `(3, 0)` to `(3, 0.07)` a hundred times
/// slower.
fn kinked(degree: u16, knot: Scalar) -> Curve3 {
    let p = |x: Scalar, y: Scalar| Point3::new(x, y, 0.0);
    let (control_points, multiplicities) = match degree {
        1 => (vec![p(0.0, 0.0), p(3.0, 0.0), p(3.0, 0.07)], vec![2, 1, 2]),
        _ => (
            vec![
                p(0.0, 0.0),
                p(1.5, 0.0),
                p(3.0, 0.0),
                p(3.0, 0.035),
                p(3.0, 0.07),
            ],
            vec![3, 2, 3],
        ),
    };
    Curve3::BSpline(BSplineCurve3 {
        degree,
        control_points,
        knots: vec![0.0, knot, 1.0],
        multiplicities,
        weights: None,
        closed: false,
        self_intersect: None,
        knot_spec: KnotSpec::Unspecified,
    })
}

/// A plane patch on the fast side of a profile's corner, its edge a
/// hundredth of the corner's piece from it: no cell of the cover spans the
/// corner, where the speed jumps, so the slow side's speed never stands for
/// the fast side's and the minimiser is never dropped.
#[test]
fn a_patch_beside_a_profile_s_corner_meshes_without_pcurves() {
    for degree in [1, 2] {
        for knot in [0.3, 0.5] {
            let speed = 3.0 / knot;
            let support =
                move |b: &mut GeometryGraphBuilder| extrusion(b, kinked(degree, knot), Vec3::Z);
            let point = move |u: Scalar, v: Scalar| Point3::new(speed * u, 0.0, v);
            for (x0, x1) in [(1.0, 2.0), (2.0, 2.985)] {
                let sheet = Sheet {
                    u: (x0 / speed, x1 / speed),
                    v: (0.0, HEIGHT),
                    point: &point,
                    curves: [None, None, None, None],
                    pcurves: [false; 4],
                    hole: None,
                    window: None,
                };
                honest(
                    &format!("degree {degree}, corner at {knot}, x in [{x0}, {x1}]"),
                    open_sheet(&support, &sheet),
                    &sheet_samples(&sheet),
                    &[Outcome::Certified],
                );
            }
        }
    }
}

/// The fast piece of the kinked profile at `u`, carried on past its corner
/// at `x = 3`.
fn kinked_point(u: Scalar, v: Scalar) -> Point3 {
    Point3::new(10.0 * u, 0.0, v)
}

/// A short patch whose edge stops just before the corner certifies, and so does
/// one whose far edge lies a tenth of the tolerance past it, beside the slow
/// piece: its box straddles the break, and is read on either side of it (#498).
/// The samples there match generators over a wide stretch of the slow piece:
/// their spread is bounded side by side of the break, the slow side at its own
/// speed, so they are not refused as not unique.
#[test]
fn a_patch_reaching_a_profile_s_corner_is_certified() {
    for degree in [1, 2] {
        let support =
            move |b: &mut GeometryGraphBuilder| extrusion(b, kinked(degree, 0.3), Vec3::Z);
        for x1 in [2.9995, 3.0, 3.0001] {
            let sheet = Sheet {
                u: (0.299, x1 / 10.0),
                v: (0.0, 0.02),
                point: &kinked_point,
                curves: [None, None, None, None],
                pcurves: [false; 4],
                hole: None,
                window: None,
            };
            honest(
                &format!("degree {degree}, x up to {x1}"),
                open_sheet(&support, &sheet),
                &sheet_samples(&sheet),
                &[Outcome::Certified],
            );
        }
    }
}

/// Where the corner of [`bent`] lies in its parameter.
const CORNER: Scalar = 0.4;

/// Two pieces, of length about 1 and 0.8, that meet at the origin with their
/// tangents turned by `turn`, each bulging by `bulge`: its control points.
fn bent(turn: Scalar, bulge: Scalar) -> [Point3; 5] {
    let (s, c) = turn.sin_cos();
    let along = Vec3::new(c, s, 0.0);
    // The outer controls stay on the tangents at the corner.
    [
        Point3::new(-1.0, bulge, 0.0),
        Point3::new(-0.5, 0.0, 0.0),
        Point3::ZERO,
        along * 0.4,
        along * 0.8 + Vec3::new(-s, c, 0.0) * bulge,
    ]
}

fn bent_curve(points: [Point3; 5]) -> Curve3 {
    Curve3::BSpline(BSplineCurve3 {
        degree: 2,
        control_points: points.to_vec(),
        knots: vec![0.0, CORNER, 1.0],
        multiplicities: vec![3, 2, 3],
        weights: None,
        closed: false,
        self_intersect: None,
        knot_spec: KnotSpec::Unspecified,
    })
}

fn bent_point(p: &[Point3; 5], u: Scalar) -> Point3 {
    let (t, [a, b, c]) = if u <= CORNER {
        (u / CORNER, [p[0], p[1], p[2]])
    } else {
        ((u - CORNER) / (1.0 - CORNER), [p[2], p[3], p[4]])
    };
    a * (1.0 - t) * (1.0 - t) + b * 2.0 * t * (1.0 - t) + c * t * t
}

/// The profile over `(u0, u1)` as an edge's curve of its own.
fn bent_edge(p: &[Point3; 5], (u0, u1): (Scalar, Scalar), lift: Vec3) -> Curve3 {
    let piece = |a: Scalar, b: Scalar| {
        let (pa, pb) = (bent_point(p, a), bent_point(p, b));
        // The control between two points of a parabola's piece.
        let m = bent_point(p, 0.5 * (a + b));
        [pa, m * 2.0 - (pa + pb) * 0.5, pb]
    };
    let mut points = Vec::new();
    let mut knots = vec![u0];
    if u0 < CORNER && CORNER < u1 {
        points.extend(piece(u0, CORNER));
        points.extend(&piece(CORNER, u1)[1..]);
        knots.push(CORNER);
    } else {
        points.extend(piece(u0, u1));
    }
    knots.push(u1);
    let mut multiplicities = vec![2; knots.len()];
    let last = multiplicities.len() - 1;
    (multiplicities[0], multiplicities[last]) = (3, 3);
    Curve3::BSpline(BSplineCurve3 {
        degree: 2,
        control_points: points.into_iter().map(|q| q + lift).collect(),
        knots,
        multiplicities,
        weights: None,
        closed: false,
        self_intersect: None,
        knot_spec: KnotSpec::Unspecified,
    })
}

/// Patches that end at a profile's corner, from either side, and that cross it
/// with the profile for an edge, flat and curved, at every turn from a smooth
/// joint to a sharp one, extruded straight and obliquely (#498). A patch across a
/// profile that folds back on itself is not certified.
#[test]
fn patches_at_and_across_a_corner_are_certified_without_pcurves() {
    for direction in [Vec3::Z, Vec3::new(0.2, 0.3, 1.0)] {
        for turn in [0.0, 0.4, FRAC_PI_2, 2.2] {
            for bulge in [0.0, 0.15] {
                let points = bent(turn, bulge);
                let support =
                    move |b: &mut GeometryGraphBuilder| extrusion(b, bent_curve(points), direction);
                let point = move |u: Scalar, v: Scalar| bent_point(&points, u) + direction * v;
                for u in [(0.1, CORNER), (CORNER, 0.9), (0.1, 0.9), (0.35, 0.45)] {
                    let top = 0.5;
                    let sheet = Sheet {
                        u,
                        v: (0.0, top),
                        point: &point,
                        curves: [
                            Some(bent_edge(&points, u, Vec3::ZERO)),
                            None,
                            Some(bent_edge(&points, u, direction * top)),
                            None,
                        ],
                        pcurves: [false; 4],
                        hole: None,
                        window: None,
                    };
                    let name = format!("turn {turn}, bulge {bulge}, u {u:?}, {direction:?}");
                    let result = open_sheet(&support, &sheet);
                    if let Ok((_, _, report)) = &result {
                        assert!(
                            report.bound.is_none_or(|b| b <= INVERTED_CEILING * BUDGET),
                            "{name}: {report:?}"
                        );
                    }
                    honest(&name, result, &sheet_samples(&sheet), &[Outcome::Certified]);
                }
            }
        }
    }
    let points = bent(PI, 0.0);
    let support = move |b: &mut GeometryGraphBuilder| extrusion(b, bent_curve(points), Vec3::Z);
    let point = move |u: Scalar, v: Scalar| bent_point(&points, u) + Vec3::Z * v;
    let u = (0.35, 0.45);
    let sheet = Sheet {
        u,
        v: (0.0, 0.5),
        point: &point,
        curves: [
            Some(bent_edge(&points, u, Vec3::ZERO)),
            None,
            Some(bent_edge(&points, u, Vec3::Z * 0.5)),
            None,
        ],
        pcurves: [false; 4],
        hole: None,
        window: None,
    };
    honest(
        "a fold",
        open_sheet(&support, &sheet),
        &sheet_samples(&sheet),
        &[Outcome::Unbounded(LENS), Outcome::Refused(NOT_UNIQUE)],
    );
}
