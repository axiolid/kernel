//! Drawings against ray marching through signed distances.

mod common;

use axiolid_core::{Aabb2, Point2, Point3, Vec3};
use axiolid_exact_hidden_lines::{
    hidden_lines, BodyId, DrawnBody, ExactDrawing, ExactDrawingOptions, ExactProjection, ExactView,
    PieceKind,
};
use common::roof::roofed;
use common::{
    ball, beyond, block, button, cone, front, least_ahead, oval, pin, ring, rounded, toward, turn,
    view_at, view_from, Solid,
};

fn draw(solids: &[Solid], view: &ExactView) -> ExactDrawing {
    let bodies: Vec<_> = solids
        .iter()
        .enumerate()
        .map(|(k, s)| DrawnBody {
            id: BodyId(k as u64),
            brep: &s.brep,
        })
        .collect();
    let options = ExactDrawingOptions::new(1e-6).with_crossings(true);
    hidden_lines(&bodies, view, &options).unwrap_or_else(|e| panic!("{e}"))
}

/// The solids as the planes of the view leave them, caps and all.
fn cut_field<'a>(solids: &'a [Solid], view: &'a ExactView) -> impl Fn(Vec3) -> f64 + 'a {
    move |p: Vec3| {
        let all = solids.iter().map(|s| (s.field)(p));
        all.fold(f64::INFINITY, f64::min).max(beyond(view, p))
    }
}

/// Points of pieces that agree with the rays, and those too near to call.
fn visibility(
    name: &str,
    solids: &[Solid],
    view: &ExactView,
    drawing: &ExactDrawing,
) -> [usize; 2] {
    let field = cut_field(solids, view);
    let mut count = [0, 0];
    for piece in &drawing.pieces {
        for k in 0..23 {
            let f = (k as f64 + 0.5) / 23.0;
            let t = piece.interval.start + (piece.interval.end - piece.interval.start) * f;
            let p = piece.point(t).expect("a point");
            // The body the piece is of has it on its boundary.
            let own = (solids[piece.body.0 as usize].field)(p);
            let own = own.max(beyond(view, p));
            assert!(own.abs() < 1e-7, "{name}: {piece:?} is {own} off its body");
            let least = least_ahead(&field, p, toward(view, p), 1e-5);
            let hidden = least < -1e-6;
            // A line leaves its own surface slowly, but does not go in.
            let clear = least > -1e-12 && least_ahead(&field, p, toward(view, p), 0.05) > 1e-4;
            if !hidden && !clear {
                count[1] += 1;
                continue;
            }
            assert_eq!(
                piece.visible, !hidden,
                "{name}: {:?} at {t} of {:?}, {p}: {least}",
                piece.source, piece.interval
            );
            count[0] += 1;
        }
    }
    count
}

/// Every jump of the front depth has a visible line at it.
fn completeness(name: &str, solids: &[Solid], view: &ExactView, drawing: &ExactDrawing) -> usize {
    if view.far.is_some() {
        // Faces end at the far depth without a line.
        return 0;
    }
    let field = cut_field(solids, view);
    let lines: Vec<Vec<Point2>> = drawing
        .pieces
        .iter()
        .filter(|p| p.visible)
        .map(|p| p.polyline(view, 1e-5).expect("a polyline"))
        .collect();
    let near = |q: Point2, h: f64| {
        lines.iter().any(|l| {
            l.windows(2).any(|w| {
                let d = w[1] - w[0];
                let f = ((q - w[0]).dot(d) / d.length_squared().max(1e-300)).clamp(0.0, 1.0);
                (q - w[0] - d * f).length() < 2.0 * h
            })
        })
    };
    // The image of a perspective view is taken at the distance one.
    let reach = match view.projection {
        ExactProjection::Perspective => 1.0,
        _ => 3.2,
    };
    let h = reach / 640.0;
    let mut jumps = 0;
    for row in 0..20 {
        let y = -reach + 2.0 * reach * (f64::from(row) + 0.37) / 20.0;
        let mut last = None;
        let mut fresh = true;
        let mut x = -reach;
        while x < reach {
            let out = |r: Aabb2| x - h < r.min.x || x > r.max.x || y < r.min.y || y > r.max.y;
            if view.region.is_some_and(out) {
                last = None;
                x += h;
                fresh = true;
                continue;
            }
            let now = front(&field, view, x, y);
            let jump = match (last, now) {
                (None, None) => false,
                (Some(a), Some(b)) => f64::abs(a - b) > 0.4,
                _ => true,
            };
            if jump && !fresh {
                let q = Point2::new(x - 0.5 * h, y);
                assert!(
                    near(q, h),
                    "{name}: no line at the jump at {q:?}: {last:?} {now:?}"
                );
                jumps += 1;
            }
            last = now;
            fresh = false;
            x += h;
        }
    }
    jumps
}

fn scenes() -> Vec<(&'static str, Vec<Solid>)> {
    let across = || turn(Vec3::X, std::f64::consts::FRAC_PI_2);
    vec![
        ("block", vec![block(2.0, 1.5, 1.0)]),
        ("ball", vec![ball(1.3)]),
        ("cone", vec![cone(1.0, 2.0)]),
        ("flat cone", vec![cone(2.0, 0.5)]),
        ("button", vec![button(1.2, 1.0, 0.3)]),
        ("rounded block", vec![rounded(2.0, 1.5, 1.0, 0.3)]),
        ("oval pin", vec![oval(1.5, 0.6, 1.0)]),
        (
            "bowl",
            vec![block(3.0, 3.0, 1.0).cut(ball(1.2).at(0.1, 0.05, 1.2))],
        ),
        (
            "countersink",
            vec![block(3.0, 3.0, 1.0).cut(
                cone(1.2, 2.0)
                    .placed(turn(Vec3::X, std::f64::consts::PI))
                    .at(0.1, 0.05, 1.2),
            )],
        ),
        (
            "ball on a cone",
            vec![
                cone(1.0, 2.0).at(0.0, 0.0, -1.0),
                ball(0.5).at(0.2, 0.0, 0.6),
            ],
        ),
        ("pin", vec![pin(1.0, 2.0)]),
        ("ring", vec![ring(1.7, 0.4)]),
        ("fat ring", vec![ring(1.0, 0.8)]),
        (
            "drilled block",
            vec![block(3.0, 2.0, 1.0).cut(pin(0.6, 3.0).at(0.4, 0.1, -1.0))],
        ),
        (
            "blind hole",
            vec![block(3.0, 2.0, 1.0).cut(pin(0.6, 3.0).at(0.4, 0.1, 0.4))],
        ),
        (
            "tee",
            vec![pin(0.8, 3.0)
                .at(0.0, 0.0, -1.5)
                .joined(pin(0.5, 2.5).placed(across()))],
        ),
        (
            "half ring",
            vec![ring(1.7, 0.4).cut(block(6.0, 6.0, 6.0).at(0.0, 3.1, -3.0))],
        ),
        (
            "ring about a pin",
            vec![ring(1.7, 0.4), pin(0.9, 3.0).at(0.0, 0.0, -1.5)],
        ),
        (
            "pin through a block",
            vec![
                block(2.0, 2.0, 1.0),
                pin(0.5, 3.0).placed(turn(Vec3::new(1.0, 2.0, 0.5), 0.7)),
            ],
        ),
        (
            "pin through a ring's tube",
            vec![ring(1.7, 0.4), pin(0.3, 3.0).at(1.6, 0.1, -1.5)],
        ),
    ]
}

/// Every scene in every view, checked both ways; gives the points that agree,
/// those too near to call, the jumps, and the pieces that are cuts.
fn check(scenes: Vec<(&'static str, Vec<Solid>)>, views: &[ExactView]) -> [usize; 4] {
    let mut total = [0; 4];
    for (name, solids) in scenes {
        for (k, view) in views.iter().enumerate() {
            let drawing = draw(&solids, view);
            let name = format!("{name}, view {k}");
            let evidence = drawing.evidence;
            // Every change has a cause that was found.
            assert_eq!(evidence.bisected, 0, "{name}: {evidence:?}");
            let [sure, close] = visibility(&name, &solids, view, &drawing);
            total[0] += sure;
            total[1] += close;
            total[2] += completeness(&name, &solids, view, &drawing);
            let cut = |p: &&axiolid_exact_hidden_lines::DrawnPiece| p.kind == PieceKind::Cut;
            total[3] += drawing.pieces.iter().filter(cut).count();
        }
    }
    println!("{total:?}");
    assert!(total[1] * 10 < total[0], "{total:?}");
    total
}

#[test]
fn drawings_agree_with_rays() {
    let views = [
        (Vec3::new(1.0, 0.7, 0.6), 0.3),
        (Vec3::new(-0.3, 1.0, 0.15), 1.1),
        (Vec3::new(0.2, -0.13, 1.0), 2.0),
        (Vec3::new(0.9, -0.8, -0.5), 0.0),
        (Vec3::new(-1.0, -0.21, 0.03), 0.7),
    ];
    let total = check(
        scenes(),
        &views.map(|(toward, roll)| view_from(toward, roll)),
    );
    assert!(total[0] > 25_000 && total[2] > 1_000, "{total:?}");
    assert_eq!(total[3], 0);
}

#[test]
fn drawings_from_an_eye_agree_with_rays() {
    let middle = Vec3::new(0.1, 0.05, 0.3);
    let views = [
        view_at(Vec3::new(5.0, 3.5, 3.0), middle, 0.3, -0.5),
        view_at(Vec3::new(-1.2, 4.0, 0.7), middle, 1.1, -0.5),
        // Above, and below at a height within the bodies.
        view_at(Vec3::new(0.4, -0.3, 6.0), middle, 2.0, -0.5),
        view_at(Vec3::new(3.0, -2.9, 0.21), middle, 0.0, -0.1),
        // Close by, so the near depth cuts some.
        view_at(Vec3::new(-2.6, 0.9, 0.9), middle, 0.7, -0.9),
    ];
    let total = check(scenes(), &views);
    assert!(total[0] > 25_000 && total[2] > 1_000, "{total:?}");
    assert!(total[3] > 10, "{total:?}");
}

#[test]
fn cut_drawings_agree_with_rays() {
    let at = Point3::new;
    let views = [
        view_from(Vec3::new(1.0, 0.7, 0.6), 0.3).with_clip(at(0.23, 0.0, 0.0), Vec3::X),
        // Seen from behind the cut, and from its side.
        view_from(Vec3::new(1.0, 0.7, 0.6), 0.0).with_clip(at(0.2, 0.1, 0.0), -Vec3::X),
        view_from(Vec3::new(0.03, -0.4, 1.0), 0.4).with_clip(at(0.31, 0.0, 0.0), Vec3::X),
        view_from(Vec3::new(-0.3, 1.0, 0.15), 1.1).with_clip(at(0.0, 0.0, 0.38), Vec3::Z),
        view_from(Vec3::new(0.2, -0.13, 1.0), 2.0).with_near(0.35),
        // Lying askew, and steep enough to cut cones in hyperbolas.
        view_from(Vec3::new(0.9, -0.8, 0.5), 0.0)
            .with_clip(at(0.15, -0.1, 0.4), Vec3::new(0.5, -0.4, 0.7)),
        view_from(Vec3::new(0.3, -1.0, 0.4), 0.2)
            .with_clip(at(0.0, -0.21, 0.0), Vec3::new(0.1, -1.0, 0.2)),
        // Several at once: a stepped notch's outside and a box.
        view_from(Vec3::new(1.0, 0.8, 0.7), 0.0)
            .with_clip(at(0.33, 0.0, 0.0), Vec3::new(1.0, 0.1, 0.0))
            .with_clip(at(0.0, 0.0, 0.45), Vec3::new(0.0, 0.2, 1.0)),
        view_from(Vec3::new(-1.0, 0.6, 0.5), 0.6)
            .with_clip(at(-0.8, 0.0, 0.0), -Vec3::X)
            .with_clip(at(0.0, 0.52, 0.0), Vec3::Y)
            .with_clip(at(0.0, 0.0, 0.37), Vec3::Z)
            .with_far(-0.9),
        view_from(Vec3::new(1.0, 0.7, 0.6), 0.0).with_region(Aabb2 {
            min: Point2::new(-0.4, -0.5),
            max: Point2::new(0.7, 0.45),
        }),
    ];
    let total = check(scenes(), &views);
    assert!(total[0] > 50_000 && total[2] > 1_000, "{total:?}");
    assert!(total[3] > 500, "{total:?}");
}

#[test]
fn cut_drawings_from_an_eye_agree_with_rays() {
    let at = Point3::new;
    let middle = Vec3::new(0.1, 0.05, 0.3);
    let views = [
        view_at(Vec3::new(5.0, 3.5, 3.0), middle, 0.3, -0.5)
            .with_clip(at(0.23, 0.0, 0.0), Vec3::X)
            .with_clip(at(0.0, 0.0, 0.52), Vec3::new(0.1, 0.0, 1.0)),
        view_at(Vec3::new(-1.2, 4.0, 0.7), middle, 1.1, -0.5)
            .with_clip(at(0.0, 0.17, 0.0), Vec3::new(-0.2, 1.0, 0.1)),
        view_at(Vec3::new(3.0, -2.9, 0.21), middle, 0.0, -0.1)
            .with_region(Aabb2 {
                min: Point2::new(-0.3, -0.2),
                max: Point2::new(0.25, 0.3),
            })
            .with_far(-4.4),
        // An eye among the bodies: in the hole of a ring, in a bowl.
        view_at(
            Vec3::new(0.1, 0.05, 0.95),
            Vec3::new(1.0, 0.3, 0.2),
            0.0,
            -0.05,
        )
        .with_region(Aabb2 {
            min: Point2::new(-1.0, -1.0),
            max: Point2::new(1.0, 1.0),
        }),
    ];
    let total = check(scenes(), &views);
    assert!(total[0] > 15_000 && total[2] > 500, "{total:?}");
    assert!(total[3] > 100, "{total:?}");
}

#[test]
fn free_form_roofs_agree_with_rays() {
    // One hill, waves, and a tent of straight lines across a curve.
    let hill: &[&[f64]] = &[
        &[0.4, 0.5, 0.5, 0.4],
        &[0.5, 2.9, 2.6, 0.6],
        &[0.4, 2.4, 2.8, 0.5],
        &[0.3, 0.6, 0.4, 0.5],
    ];
    let waves: &[&[f64]] = &[
        &[1.0, 0.2, 1.8, 0.3, 1.1],
        &[0.2, 2.6, -0.4, 2.4, 0.2],
        &[1.5, -0.3, 2.9, -0.2, 1.4],
        &[0.4, 2.0, 0.3, 1.8, 0.6],
    ];
    let vault: &[&[f64]] = &[&[0.4, 0.4], &[2.6, 2.6], &[0.9, 0.9]];
    let scenes = vec![
        ("hill", vec![roofed(hill)]),
        ("vault", vec![roofed(vault)]),
        (
            "ball behind a hill",
            vec![roofed(hill), ball(0.6).at(-1.9, -1.2, 1.2)],
        ),
        (
            "ball in a hill",
            vec![roofed(hill), ball(0.7).at(0.2, 0.3, 1.7)],
        ),
    ];
    let at = Point3::new;
    let middle = Vec3::new(0.0, 0.0, 0.6);
    let views = [
        view_from(Vec3::new(1.0, 0.7, 0.25), 0.3),
        view_from(Vec3::new(-0.4, 1.0, 0.1), 0.0),
        view_from(Vec3::new(0.2, -0.13, 1.0), 2.0),
        view_at(Vec3::new(4.5, 3.0, 1.6), middle, 0.2, -0.5),
        view_at(Vec3::new(-2.4, 0.4, 1.1), middle, 0.0, -0.4),
        view_from(Vec3::new(1.0, 0.7, 0.35), 0.3)
            .with_clip(at(0.23, 0.0, 0.0), Vec3::new(1.0, 0.1, 0.0)),
        view_from(Vec3::new(0.3, 0.2, 1.0), 0.0).with_clip(at(0.0, 0.0, 0.9), Vec3::Z),
    ];
    let mut total = check(scenes, &views);
    let waves = check(vec![("waves", vec![roofed(waves)])], &views[2..6]);
    total.iter_mut().zip(waves).for_each(|(a, b)| *a += b);
    assert!(total[0] > 5_000 && total[2] > 300, "{total:?}");
    assert!(total[3] > 20, "{total:?}");
}
