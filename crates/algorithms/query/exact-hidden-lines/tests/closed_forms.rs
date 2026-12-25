//! Drawings known in closed form, most along an axis, where images coincide.

mod common;

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use axiolid_brep::ExactBRepBuilder;
use axiolid_core::{Point3, Transform3, Vec3};
use axiolid_curve::KnotSpec;
use axiolid_exact_hidden_lines::{
    hidden_lines, BodyId, DrawnBody, DrawnCurve, ExactDrawing, ExactDrawingError,
    ExactDrawingOptions, ExactView, PieceKind, PieceSource,
};
use axiolid_surface::{BSplineSurface, Surface};
use common::{ball, block, cone, oval, pin, ring, rounded, turn, view_from, Solid};

fn options() -> ExactDrawingOptions {
    ExactDrawingOptions::new(1e-6)
}

fn bodies(solids: &[Solid]) -> Vec<DrawnBody<'_>> {
    let numbered = solids.iter().enumerate();
    numbered
        .map(|(k, s)| DrawnBody {
            id: BodyId(k as u64),
            brep: &s.brep,
        })
        .collect()
}

fn draw(solids: &[Solid], toward: Vec3) -> ExactDrawing {
    hidden_lines(&bodies(solids), &view_from(toward, 0.0), &options()).expect("a drawing")
}

/// Length in space of the pieces a filter takes.
fn length(d: &ExactDrawing, kind: PieceKind, visible: bool) -> f64 {
    let of = d
        .pieces
        .iter()
        .filter(|p| p.kind == kind && p.visible == visible);
    of.map(|p| {
        let n = 4000;
        let (a, b) = (p.interval.start, p.interval.end);
        let at = |k: i32| p.point(a + (b - a) * f64::from(k) / f64::from(n)).unwrap();
        (0..n).map(|k| (at(k + 1) - at(k)).length()).sum::<f64>()
    })
    .sum()
}

fn close(what: &str, got: f64, want: f64) {
    assert!(
        (got - want).abs() < 1e-4 * (1.0 + want),
        "{what}: {got}, not {want}"
    );
}

const SHARP: PieceKind = PieceKind::Sharp;
const OUTLINE: PieceKind = PieceKind::Outline;

#[test]
fn a_block_from_the_front_shows_its_front_and_hides_the_edges_behind() {
    for toward in [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y, Vec3::Z, -Vec3::Z] {
        let d = draw(&[block(2.0, 3.0, 4.0)], toward);
        let round = 18.0 - 2.0 * toward.abs().dot(Vec3::new(2.0, 3.0, 4.0));
        close("front", length(&d, SHARP, true), round);
        close("back", length(&d, SHARP, false), round);
        assert_eq!((d.pieces.len(), d.evidence.point_edges), (8, 4));
    }
}

#[test]
fn a_block_from_a_corner_hides_three_edges() {
    let d = draw(&[block(2.0, 3.0, 4.0)], Vec3::new(1.0, 0.8, 0.6));
    close("seen", length(&d, SHARP, true), 27.0);
    close("hidden", length(&d, SHARP, false), 9.0);
    assert_eq!(d.pieces.len(), 12);
}

#[test]
fn a_pin_from_the_side_shows_two_rulings_whatever_its_seam_does() {
    for k in 0..16 {
        let a = f64::from(k) * PI / 8.0;
        let d = draw(&[pin(1.0, 2.0)], Vec3::new(a.cos(), a.sin(), 0.0));
        close("rulings", length(&d, OUTLINE, true), 4.0);
        close("none hidden", length(&d, OUTLINE, false), 0.0);
        // Each rim's back half runs behind its front half.
        close("front halves", length(&d, SHARP, true), TAU);
        close("back halves", length(&d, SHARP, false), TAU);
    }
}

#[test]
fn a_pin_from_above_shows_its_top_rim_alone() {
    let d = draw(&[pin(1.0, 2.0)], Vec3::Z);
    close("top", length(&d, SHARP, true), TAU);
    close("bottom", length(&d, SHARP, false), TAU);
    close("no outline", length(&d, OUTLINE, true), 0.0);
}

#[test]
fn a_leaning_pin_hides_half_its_lower_rim() {
    let d = draw(&[pin(1.0, 2.0)], Vec3::new(1.0, 0.3, 0.5));
    close("rims", length(&d, SHARP, true), 1.5 * TAU);
    close("behind", length(&d, SHARP, false), 0.5 * TAU);
    close("rulings", length(&d, OUTLINE, true), 4.0);
    // The change lies on the contour to rounding, not to the tolerance.
    let hidden = d.pieces.iter().find(|p| !p.visible).unwrap();
    for t in [hidden.interval.start, hidden.interval.end] {
        let p = hidden.point(t).unwrap();
        assert!((p.x + 0.3 * p.y).abs() < 1e-12 || p.y.abs() < 1e-12, "{p}");
    }
}

#[test]
fn a_ball_shows_one_circle_from_anywhere() {
    for toward in [
        Vec3::X,
        Vec3::Y,
        Vec3::Z,
        Vec3::new(0.3, 0.2, -0.9),
        Vec3::new(1.0, 1.0, 0.0),
    ] {
        let d = draw(&[ball(1.5)], toward);
        close("circle", length(&d, OUTLINE, true), 3.0 * PI);
        assert!(
            d.pieces.iter().all(|p| p.kind == OUTLINE && p.visible),
            "{toward}"
        );
    }
}

#[test]
fn a_cone_shows_rulings_only_from_outside_its_mirror_cone() {
    let slant = 5f64.sqrt();
    let d = draw(&[cone(1.0, 2.0)], Vec3::X);
    close("two rulings", length(&d, OUTLINE, true), 2.0 * slant);
    let d = draw(&[cone(1.0, 2.0)], Vec3::new(0.1, 0.0, 1.0));
    close("none from above", length(&d, OUTLINE, true), 0.0);
    close("its rim", length(&d, SHARP, true), TAU);
}

#[test]
fn an_oval_pin_turns_away_where_its_normal_does() {
    let d = draw(&[oval(2.0, 1.0, 1.5)], Vec3::new(1.0, 1.0, 0.0));
    close("rulings", length(&d, OUTLINE, true), 3.0);
    for p in d.pieces.iter().filter(|p| p.kind == OUTLINE) {
        let q = p.point(p.interval.start).unwrap();
        // The normal (x / 4, y) is square to (1, 1).
        assert!((q.x / 4.0 + q.y).abs() < 1e-12, "{q}");
    }
}

#[test]
fn a_ring_from_the_side_and_from_above() {
    let d = draw(&[ring(2.0, 0.5)], Vec3::Z);
    close("two circles", length(&d, OUTLINE, true), TAU * 4.0);
    close("none hidden", length(&d, OUTLINE, false), 0.0);
    for toward in [Vec3::X, Vec3::Y, Vec3::new(1.0, 1.0, 0.0)] {
        let d = draw(&[ring(2.0, 0.5)], toward);
        // Front halves of the top and bottom circles, outer halves of the two
        // sections; the rest lies behind.
        close("seen", length(&d, OUTLINE, true), 4.0 * PI + PI);
        close("hidden", length(&d, OUTLINE, false), 4.0 * PI + PI);
    }
}

#[test]
fn a_smooth_edge_is_drawn_where_it_is_the_outline() {
    let solid = || [rounded(2.0, 1.5, 1.0, 0.25)];
    // From the front the rounded edges turn away just where they meet the
    // sides, which are seen edge-on.
    let d = draw(&solid(), Vec3::Y);
    close("sides", length(&d, OUTLINE, true), 2.0);
    // From a corner two corners turn away and no edge lies there.
    let d = draw(&solid(), Vec3::new(1.0, 1.0, 0.2));
    close("corners", length(&d, OUTLINE, true), 2.0);
    let source = |s: &PieceSource| matches!(s, PieceSource::Contour(_));
    assert!(d
        .pieces
        .iter()
        .filter(|p| p.kind == OUTLINE)
        .all(|p| source(&p.source)));
    // The eight edges the sides pass smoothly are drawn on request.
    assert_eq!(length(&d, PieceKind::Smooth, true), 0.0);
    let view = view_from(Vec3::new(1.0, 1.0, 0.2), 0.0);
    let all = hidden_lines(&bodies(&solid()), &view, &options().with_smooth(true)).unwrap();
    let seen = length(&all, PieceKind::Smooth, true);
    close("smooth", seen + length(&all, PieceKind::Smooth, false), 8.0);
}

#[test]
fn a_coarser_angle_makes_more_edges_smooth() {
    let view = view_from(Vec3::new(1.0, 0.8, 0.6), 0.0);
    let solid = [block(1.0, 1.0, 1.0)];
    let wide = options().with_smooth_angle(FRAC_PI_2 + 0.01);
    assert!(hidden_lines(&bodies(&solid), &view, &wide)
        .unwrap()
        .pieces
        .is_empty());
    let less = options().with_smooth_angle(FRAC_PI_2 - 0.01);
    assert_eq!(
        hidden_lines(&bodies(&solid), &view, &less)
            .unwrap()
            .pieces
            .len(),
        12
    );
}

#[test]
fn bodies_in_one_place_and_bodies_that_touch_hide_nothing_of_each_other() {
    let toward = Vec3::new(1.0, 0.8, 0.6);
    let one = draw(&[pin(1.0, 2.0)], toward);
    let two = draw(&[pin(1.0, 2.0), pin(1.0, 2.0)], toward);
    for visible in [true, false] {
        for kind in [SHARP, OUTLINE] {
            let want = 2.0 * length(&one, kind, visible);
            close("both", length(&two, kind, visible), want);
        }
    }
    // One on the other: their rulings go on, and the rims between coincide.
    let stack = draw(
        &[pin(1.0, 2.0), pin(1.0, 1.0).at(0.0, 0.0, 2.0)],
        Vec3::new(1.0, 0.0, 0.5),
    );
    close("rulings", length(&stack, OUTLINE, true), 6.0);
    close("rims", length(&stack, SHARP, true), 2.5 * TAU);
}

#[test]
fn a_drawing_is_the_same_far_from_the_origin() {
    let toward = Vec3::new(1.0, 0.7, 0.4);
    let near = [block(3.0, 2.0, 1.0).cut(pin(0.6, 3.0).at(0.4, 0.1, 0.4))];
    let far = [block(3.0, 2.0, 1.0)
        .cut(pin(0.6, 3.0).at(0.4, 0.1, 0.4))
        .at(450_000.0, 5_600_000.0, 120.0)];
    let (a, b) = (draw(&near, toward), draw(&far, toward));
    assert_eq!(a.pieces.len(), b.pieces.len());
    for (p, q) in a.pieces.iter().zip(&b.pieces) {
        assert_eq!((p.source, p.kind, p.visible), (q.source, q.kind, q.visible));
    }
    assert!(b.evidence.resolution < 2e-3, "{:?}", b.evidence);
    close("seen", length(&b, SHARP, true), length(&a, SHARP, true));
}

/// A contour grazes its own surface, and there rounding counts by its root.
#[test]
fn contours_far_from_the_origin_do_not_hide_themselves() {
    type Make = fn() -> Solid;
    let solids: [(&str, Make); 4] = [
        ("ball", || ball(1.5)),
        ("pin", || pin(1.0, 2.0)),
        ("ring", || ring(2.0, 0.5)),
        ("cone", || cone(1.0, 2.0)),
    ];
    for (name, make) in solids {
        for k in 0..12 {
            let a = 0.3 + f64::from(k);
            let toward = Vec3::new(a.cos(), a.sin(), 0.9);
            let near = draw(&[make()], toward);
            let far = draw(&[make().at(450_000.3, 5_600_000.7, 120.1)], toward);
            for (kind, visible) in [
                (SHARP, true),
                (SHARP, false),
                (OUTLINE, true),
                (OUTLINE, false),
            ] {
                let (got, want) = (length(&far, kind, visible), length(&near, kind, visible));
                assert!(
                    (got - want).abs() < 1e-2,
                    "{name} {k} {kind:?} {visible}: {got}, not {want}"
                );
            }
        }
    }
}

#[test]
fn how_faces_are_turned_does_not_matter() {
    let solid = pin(1.0, 2.0);
    let mut builder = ExactBRepBuilder::default();
    builder.append(&solid.brep, true);
    let turned = builder.finish().expect("turned over");
    let view = view_from(Vec3::new(1.0, 0.3, 0.5), 0.2);
    let of = |brep| {
        let body = DrawnBody {
            id: BodyId(0),
            brep,
        };
        hidden_lines(&[body], &view, &options()).unwrap().pieces
    };
    assert_eq!(of(&solid.brep), of(&turned));
}

#[test]
fn hidden_pieces_can_be_left_out() {
    let view = view_from(Vec3::new(1.0, 0.8, 0.6), 0.0);
    let solid = [block(2.0, 3.0, 4.0)];
    let all = hidden_lines(&bodies(&solid), &view, &options()).unwrap();
    let seen = hidden_lines(&bodies(&solid), &view, &options().with_hidden(false)).unwrap();
    let visible: Vec<_> = all.pieces.into_iter().filter(|p| p.visible).collect();
    assert_eq!(seen.pieces, visible);
}

#[test]
fn a_polyline_stays_within_its_tolerance() {
    let view = view_from(Vec3::new(0.4, 0.2, 1.0), 0.0);
    let d = draw(&[ring(2.0, 0.5)], Vec3::new(0.4, 0.2, 1.0));
    let piece = &d.pieces[0];
    assert!(matches!(piece.curve, DrawnCurve::Torus(_)));
    for tolerance in [1e-2, 1e-4] {
        let line = piece.polyline(&view, tolerance).unwrap();
        for k in 0..500 {
            let f = f64::from(k) / 499.0;
            let t = piece.interval.start + (piece.interval.end - piece.interval.start) * f;
            let q = view.map(piece.point(t).unwrap()).truncate();
            let off = line.windows(2).map(|w| {
                let d = w[1] - w[0];
                let f = ((q - w[0]).dot(d) / d.length_squared()).clamp(0.0, 1.0);
                (q - w[0] - d * f).length()
            });
            assert!(off.fold(f64::INFINITY, f64::min) <= tolerance);
        }
    }
    let none = piece.polyline(&view, 0.0);
    assert!(matches!(none, Err(ExactDrawingError::Invalid(_))));
}

#[test]
fn a_ring_leaning_little_has_cusps_and_hides_its_far_inner_side() {
    // Seen flat enough, the inner contour turns back in four cusps.
    let d = draw(&[ring(2.0, 0.5)], Vec3::new(1.0, 0.0, 0.15));
    let hidden = d.pieces.iter().filter(|p| !p.visible).count();
    assert!(hidden >= 2, "{:?}", d.pieces);
    // Seen steeply, nothing of the contour is hidden.
    let steep = Vec3::new(FRAC_1_SQRT_2, 0.0, 2.0);
    assert!(draw(&[ring(2.0, 0.5)], steep)
        .pieces
        .iter()
        .all(|p| p.visible));
}

#[test]
fn what_cannot_be_drawn_is_refused_by_name() {
    let solid = [block(1.0, 1.0, 1.0)];
    let view = view_from(Vec3::new(1.0, 0.8, 0.6), 0.0);
    let refused = |b: &[DrawnBody<'_>], v: &ExactView, o: ExactDrawingOptions| {
        hidden_lines(b, v, &o).expect_err("refused")
    };
    let b = bodies(&solid);
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = refused(&b, &view, ExactDrawingOptions::new(tolerance));
        assert!(matches!(e, ExactDrawingError::Invalid(_)), "{e}");
    }
    let e = refused(&b, &view, options().with_smooth_angle(-0.1));
    assert!(matches!(e, ExactDrawingError::Invalid(_)), "{e}");
    let e = refused(&[b[0], b[0]], &view, options());
    assert!(matches!(e, ExactDrawingError::Invalid(_)), "{e}");
    let mut skew = view.clone();
    skew.frame.x *= 1.1;
    assert!(matches!(
        refused(&b, &skew, options()),
        ExactDrawingError::Invalid(_)
    ));
    let mut mirrored = view.clone();
    mirrored.frame.x = -mirrored.frame.x;
    assert!(matches!(
        refused(&b, &mirrored, options()),
        ExactDrawingError::Invalid(_)
    ));
    let e = refused(&b, &view, options().with_max_steps(50));
    assert_eq!(e, ExactDrawingError::StepLimit);
    // Nothing to draw is a drawing.
    assert!(hidden_lines(&[], &view, &options())
        .unwrap()
        .pieces
        .is_empty());
}

#[test]
fn a_creased_free_form_face_is_refused_with_its_name() {
    let solid = block(1.0, 1.0, 1.0);
    let mut builder = ExactBRepBuilder::default();
    builder.append(&solid.brep, false);
    let corner = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let patch = builder.add_surface(Surface::BSpline(BSplineSurface {
        u_degree: 1,
        v_degree: 1,
        control_points: vec![
            vec![corner(-1.0, -1.0), corner(-1.0, 1.0)],
            vec![corner(0.0, -1.0) + Vec3::Z, corner(0.0, 1.0) + Vec3::Z],
            vec![corner(1.0, -1.0), corner(1.0, 1.0)],
        ],
        u_knots: vec![-1.0, 0.0, 1.0],
        u_multiplicities: vec![2, 1, 2],
        v_knots: vec![-1.0, 1.0],
        v_multiplicities: vec![2, 2],
        weights: None,
        u_closed: false,
        v_closed: false,
        knot_spec: KnotSpec::PiecewiseBezier,
        self_intersect: None,
    }));
    let mut sheet = solid.brep.topology().faces()[0].clone();
    sheet.surface = Some(patch);
    let added = builder.topology_mut().add_face(sheet);
    let vault = builder.finish().expect("a block and a sheet");
    let body = DrawnBody {
        id: BodyId(7),
        brep: &vault,
    };
    let e = hidden_lines(&[body], &view_from(Vec3::X, 0.0), &options()).expect_err("refused");
    let ExactDrawingError::Face { body, face, why } = e else {
        panic!("{e}");
    };
    assert_eq!(
        (body, face, why),
        (BodyId(7), added, "a B-spline surface with a crease")
    );
}

#[test]
fn a_view_from_anywhere_shows_the_same_turned_body() {
    // Turning the body and the view together changes nothing.
    let by: Transform3 = turn(Vec3::new(0.3, 1.0, -0.4), 1.1);
    let still = [block(3.0, 2.0, 1.0).cut(pin(0.6, 3.0).at(0.4, 0.1, -1.0))];
    let turned = [block(3.0, 2.0, 1.0)
        .cut(pin(0.6, 3.0).at(0.4, 0.1, -1.0))
        .placed(by)];
    let mut view = view_from(Vec3::X, 0.0);
    let a = hidden_lines(&bodies(&still), &view, &options()).unwrap();
    for axis in [&mut view.frame.x, &mut view.frame.y, &mut view.frame.z] {
        *axis = by.transform_vector3(*axis);
    }
    let b = hidden_lines(&bodies(&turned), &view, &options()).unwrap();
    for kind in [SHARP, OUTLINE] {
        for visible in [true, false] {
            close(
                "turned",
                length(&b, kind, visible),
                length(&a, kind, visible),
            );
        }
    }
}
