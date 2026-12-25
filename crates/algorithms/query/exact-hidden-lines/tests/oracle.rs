//! Drawings against ray marching through signed distances.

mod common;

use axiolid_core::{Point2, Vec3};
use axiolid_exact_hidden_lines::{
    hidden_lines, BodyId, DrawnBody, ExactDrawing, ExactDrawingOptions, ExactView,
};
use common::{
    ball, block, button, cone, front, least_ahead, oval, pin, ring, rounded, turn, view_from, Solid,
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
    hidden_lines(&bodies, view, &ExactDrawingOptions::new(1e-6)).expect("a drawing")
}

/// Points of pieces that agree with the rays, and those too near to call.
fn visibility(
    name: &str,
    solids: &[Solid],
    view: &ExactView,
    drawing: &ExactDrawing,
) -> [usize; 2] {
    let field = |p: Vec3| {
        solids
            .iter()
            .map(|s| (s.field)(p))
            .fold(f64::INFINITY, f64::min)
    };
    let toward = view.frame.z;
    let mut count = [0, 0];
    for piece in &drawing.pieces {
        for k in 0..23 {
            let f = (k as f64 + 0.5) / 23.0;
            let t = piece.interval.start + (piece.interval.end - piece.interval.start) * f;
            let p = piece.point(t).expect("a point");
            // The body the piece is of has it on its boundary.
            let own = (solids[piece.body.0 as usize].field)(p);
            assert!(own.abs() < 1e-7, "{name}: {piece:?} is {own} off its body");
            let least = least_ahead(&field, p, toward, 1e-5);
            let hidden = least < -1e-6;
            // A line leaves its own surface slowly, but does not go in.
            let clear = least > -1e-9 && least_ahead(&field, p, toward, 0.05) > 1e-4;
            if !hidden && !clear {
                count[1] += 1;
                continue;
            }
            assert_eq!(piece.visible, !hidden, "{name}: {piece:?} at {t}: {least}");
            count[0] += 1;
        }
    }
    count
}

/// Every jump of the front depth has a visible line at it.
fn completeness(name: &str, solids: &[Solid], view: &ExactView, drawing: &ExactDrawing) -> usize {
    let field = |p: Vec3| {
        solids
            .iter()
            .map(|s| (s.field)(p))
            .fold(f64::INFINITY, f64::min)
    };
    let lines: Vec<Vec<Point2>> = drawing
        .pieces
        .iter()
        .filter(|p| p.visible)
        .map(|p| p.polyline(view, 1e-4).expect("a polyline"))
        .collect();
    let near = |q: Point2| {
        lines.iter().any(|l| {
            l.windows(2).any(|w| {
                let d = w[1] - w[0];
                let f = ((q - w[0]).dot(d) / d.length_squared().max(1e-300)).clamp(0.0, 1.0);
                (q - w[0] - d * f).length() < 0.01
            })
        })
    };
    let (h, reach) = (0.005, 3.2);
    let mut jumps = 0;
    for row in 0..20 {
        let y = -reach + 2.0 * reach * (f64::from(row) + 0.37) / 20.0;
        let mut last = None;
        let mut x = -reach;
        while x < reach {
            let now = front(&field, view, x, y);
            let jump = match (last, now) {
                (None, None) => false,
                (Some(a), Some(b)) => f64::abs(a - b) > 0.4,
                _ => true,
            };
            if jump && x > -reach {
                let q = Point2::new(x - 0.5 * h, y);
                assert!(
                    near(q),
                    "{name}: no line at the jump at {q:?}: {last:?} {now:?}"
                );
                jumps += 1;
            }
            last = now;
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

#[test]
fn drawings_agree_with_rays() {
    let views = [
        (Vec3::new(1.0, 0.7, 0.6), 0.3),
        (Vec3::new(-0.3, 1.0, 0.15), 1.1),
        (Vec3::new(0.2, -0.13, 1.0), 2.0),
        (Vec3::new(0.9, -0.8, -0.5), 0.0),
        (Vec3::new(-1.0, -0.21, 0.03), 0.7),
    ];
    let mut total = [0, 0, 0];
    for (name, solids) in scenes() {
        for (k, (toward, roll)) in views.iter().enumerate() {
            let view = view_from(*toward, *roll);
            let drawing = draw(&solids, &view);
            let name = format!("{name}, view {k}");
            let evidence = drawing.evidence;
            // Only within the tolerance of a corner may a change be unnamed.
            assert!(
                evidence.bisected <= evidence.absorbed,
                "{name}: {evidence:?}"
            );
            let [sure, close] = visibility(&name, &solids, &view, &drawing);
            total[0] += sure;
            total[1] += close;
            total[2] += completeness(&name, &solids, &view, &drawing);
        }
    }
    println!("{total:?}");
    assert!(total[0] > 25_000, "{total:?}");
    assert!(total[1] * 20 < total[0], "{total:?}");
    assert!(total[2] > 1_000, "{total:?}");
}
