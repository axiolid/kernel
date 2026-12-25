//! Cut, crossing and perspective drawings against closed forms, and against
//! drawings of bodies cut or joined beforehand.

mod common;

use std::f64::consts::{PI, TAU};

use axiolid_core::{Aabb2, Point2, Point3, Vec3};
use axiolid_exact_hidden_lines::{
    hidden_lines, BodyId, CutBy, DrawnBody, DrawnCurve, DrawnPiece, ExactDrawing,
    ExactDrawingError, ExactDrawingOptions, ExactView, PieceKind, PieceSource,
};
use common::roof::roofed;
use common::{ball, block, cone, oval, pin, ring, turn, view_at, view_from, Solid};

const AT: fn(f64, f64, f64) -> Point3 = Point3::new;

fn draw_with(
    solids: &[Solid],
    view: &ExactView,
    crossings: bool,
) -> Result<ExactDrawing, ExactDrawingError> {
    let numbered = solids.iter().enumerate();
    let bodies: Vec<_> = numbered
        .map(|(k, s)| DrawnBody {
            id: BodyId(k as u64),
            brep: &s.brep,
        })
        .collect();
    let options = ExactDrawingOptions::new(1e-6).with_crossings(crossings);
    hidden_lines(&bodies, view, &options)
}

fn draw(solids: &[Solid], view: &ExactView) -> ExactDrawing {
    draw_with(solids, view, false).expect("a drawing")
}

/// Length in space of the pieces a filter takes.
fn length(d: &ExactDrawing, of: impl Fn(&DrawnPiece) -> bool) -> f64 {
    let taken = d.pieces.iter().filter(|p| of(p));
    taken
        .map(|p| {
            let n = 4000;
            let (a, b) = (p.interval.start, p.interval.end);
            let at = |k: i32| p.point(a + (b - a) * f64::from(k) / f64::from(n)).unwrap();
            (0..n).map(|k| (at(k + 1) - at(k)).length()).sum::<f64>()
        })
        .sum()
}

fn close(what: &str, got: f64, want: f64) {
    assert!(
        (got - want).abs() < 1e-3 * (1.0 + want),
        "{what}: {got}, not {want}"
    );
}

const CUT: PieceKind = PieceKind::Cut;

#[test]
fn a_cut_shows_the_outline_of_its_cap() {
    let from = Vec3::new(1.0, 0.7, 0.6);
    let cut = |solid: Solid, point, normal| {
        let d = draw(&[solid], &view_from(from, 0.0).with_clip(point, normal));
        assert!(d.pieces.iter().all(|p| p.kind != CUT || p.visible));
        length(&d, |p| p.kind == CUT)
    };
    let x = Vec3::X;
    close(
        "block",
        cut(block(2.0, 3.0, 1.0), AT(0.2, 0.0, 0.0), x),
        8.0,
    );
    close("ball", cut(ball(1.0), AT(0.6, 0.0, 0.0), x), TAU * 0.8);
    close(
        "pin across",
        cut(pin(1.0, 2.0), AT(0.0, 0.0, 0.7), Vec3::Z),
        TAU,
    );
    close(
        "pin along",
        cut(pin(1.0, 2.0), AT(0.6, 0.0, 0.7), x),
        4.0 + 3.2,
    );
    close(
        "oval along",
        cut(oval(2.0, 1.0, 1.5), AT(1.2, 0.0, 0.7), x),
        3.0 + 3.2,
    );
    close(
        "cone across",
        cut(cone(1.0, 2.0), AT(0.0, 0.0, 1.0), Vec3::Z),
        PI,
    );
    // Through the tip: the two slanted sides and the diameter.
    let sides = 2.0 * 5f64.sqrt() + 2.0;
    close(
        "cone along",
        cut(cone(1.0, 2.0), AT(0.0, 0.0, 0.0), x),
        sides,
    );
    // Square to the axis two circles, along it two meridians.
    let level = 0.3f64;
    let half = (0.25 - level * level).sqrt();
    let two = TAU * (2.0 + half) + TAU * (2.0 - half);
    close(
        "ring across",
        cut(ring(2.0, 0.5), AT(0.0, 0.0, level), Vec3::Z),
        two,
    );
    close("ring along", cut(ring(2.0, 0.5), AT(0.0, 0.0, 0.0), x), TAU);
    // A plane that touches the hole's side: a figure eight, not refused.
    assert!(cut(ring(2.0, 0.5), AT(1.5, 0.0, 0.0), x) > 4.0);
}

#[test]
fn conics_on_a_cone_are_named_and_lie_on_both() {
    let toward = Vec3::new(1.0, 0.7, 0.6);
    let slope: f64 = 2.0; // of the side, over the distance from the axis
    for (normal, conic) in [
        (Vec3::new(1.0, 0.2, 1.2), true),
        // Along a ruling, and steeper.
        (Vec3::new(slope, 0.0, 1.0), false),
        (Vec3::new(1.0, 0.1, 0.1), false),
    ] {
        let point = AT(0.3, 0.05, 0.6);
        let d = draw(
            &[cone(1.0, 2.0)],
            &view_from(toward, 0.0).with_clip(point, normal),
        );
        let on_side = |p: &&DrawnPiece| {
            p.kind == CUT && !matches!(p.curve, DrawnCurve::Curve(axiolid_curve::Curve3::Line(_)))
        };
        let sides: Vec<_> = d.pieces.iter().filter(on_side).collect();
        assert!(!sides.is_empty());
        for p in sides {
            let ellipse = matches!(
                p.curve,
                DrawnCurve::Curve(axiolid_curve::Curve3::Ellipse(_))
            );
            assert_eq!(ellipse, conic, "{:?}", p.curve);
            for k in 0..=50 {
                let t =
                    p.interval.start + (p.interval.end - p.interval.start) * f64::from(k) / 50.0;
                let q = p.point(t).unwrap();
                assert!((q - point).dot(normal).abs() < 1e-12, "{q}");
                assert!((q.x.hypot(q.y) - (1.0 - 0.5 * q.z)).abs() < 1e-12, "{q}");
            }
        }
    }
}

/// Edges and cuts by whether they are seen, and outlines.
fn lengths(d: &ExactDrawing) -> [f64; 4] {
    let edge = |p: &DrawnPiece| {
        matches!(
            p.kind,
            PieceKind::Sharp | PieceKind::Cut | PieceKind::Crossing
        )
    };
    [
        length(d, |p| edge(p) && p.visible),
        length(d, |p| edge(p) && !p.visible),
        length(d, |p| p.kind == PieceKind::Outline && p.visible),
        length(d, |p| p.kind == PieceKind::Outline && !p.visible),
    ]
}

#[test]
fn a_cut_view_shows_what_a_cut_body_shows() {
    type Make = fn() -> Solid;
    let solids: [(&str, Make); 5] = [
        ("drilled", || {
            block(3.0, 2.0, 1.0).cut(pin(0.6, 3.0).at(0.4, 0.1, -1.0))
        }),
        ("blind", || {
            block(3.0, 2.0, 1.0).cut(pin(0.6, 3.0).at(0.4, 0.1, 0.4))
        }),
        ("pin", || pin(1.0, 2.0)),
        ("ball", || ball(1.2)),
        ("cone", || cone(1.0, 2.0)),
    ];
    // What is taken away: beyond x = 0.3, and also above z = 0.55.
    let beyond = || block(8.0, 8.0, 8.0).at(4.3, 0.0, -4.0);
    let above = || block(8.0, 8.0, 8.0).at(0.0, 0.0, 0.55);
    let views = [
        view_from(Vec3::new(1.0, 0.7, 0.6), 0.3),
        view_from(Vec3::new(-0.5, 0.9, 0.4), 0.0),
        view_at(Vec3::new(5.0, 2.0, 3.0), Vec3::ZERO, 0.0, -0.5),
        view_at(Vec3::new(-2.0, 3.0, -3.0), Vec3::ZERO, 0.4, -0.5),
    ];
    for (name, solid) in solids {
        for (k, view) in views.iter().enumerate() {
            let one = view.clone().with_clip(AT(0.3, 0.0, 0.0), Vec3::X);
            let two = one.clone().with_clip(AT(0.0, 0.0, 0.55), Vec3::Z);
            for (view, cut, body) in [
                (one, "one", solid().cut(beyond())),
                (two, "two", solid().cut(beyond()).cut(above())),
            ] {
                let got = lengths(&draw(&[solid()], &view));
                let mut plain = view.clone();
                plain.clips.clear();
                let want = lengths(&draw(&[body], &plain));
                for (g, w) in got.into_iter().zip(want) {
                    close(&format!("{name}, view {k}, {cut}: {got:?} {want:?}"), g, w);
                }
            }
        }
    }
}

#[test]
fn crossings_complete_the_drawing_of_bodies_left_apart() {
    type Pair = fn() -> [Solid; 2];
    let pairs: [(&str, Pair); 4] = [
        ("blocks", || {
            [block(2.0, 2.0, 1.0), block(1.0, 1.0, 1.0).at(0.7, 0.8, 0.5)]
        }),
        ("tee", || {
            let across = pin(0.5, 2.5).placed(turn(Vec3::X, 0.5 * PI));
            [pin(0.8, 3.0).at(0.0, 0.0, -1.5), across]
        }),
        ("ball in a block", || {
            [block(2.0, 2.0, 1.0), ball(0.7).at(0.2, 0.1, 1.1)]
        }),
        ("pin in a block", || {
            [block(2.0, 2.0, 1.0), pin(0.4, 2.0).at(0.1, 0.2, 0.3)]
        }),
    ];
    let views = [
        view_from(Vec3::new(1.0, 0.7, 0.6), 0.3),
        view_at(Vec3::new(4.0, 3.0, 3.0), Vec3::ZERO, 0.0, -0.5),
        view_from(Vec3::new(1.0, 0.7, 0.6), 0.3).with_clip(AT(0.35, 0.0, 0.0), Vec3::X),
    ];
    for (name, solids) in pairs {
        for (k, view) in views.iter().enumerate() {
            let apart = draw_with(&solids(), view, true).expect("crossings");
            assert!(apart.evidence.crossings > 0);
            let [a, b] = solids();
            let joined = draw(&[a.joined(b)], view);
            // Inside the other body a line is hidden, but by a cap it is cut
            // through, where it is level with what would hide it.
            let level = |d: &ExactDrawing| length(d, |p| p.kind == CUT && p.visible);
            let seen = lengths(&apart)[0] - level(&apart);
            close(
                &format!("{name}, {k}: edges"),
                seen,
                lengths(&joined)[0] - level(&joined),
            );
            close(
                &format!("{name}, {k}: outline"),
                lengths(&apart)[2],
                lengths(&joined)[2],
            );
            assert!(level(&apart) >= level(&joined) - 1e-6);
            // Left out unless asked for.
            let without = draw(&solids(), view);
            assert!(without.pieces.iter().all(|p| p.kind != PieceKind::Crossing));
        }
    }
}

#[test]
fn contours_from_an_eye_are_where_the_sight_grazes() {
    // A ball of radius 1 from the distance 2: a circle of radius sqrt(3) / 2.
    let eye = Vec3::new(0.0, -2.0, 0.0);
    let d = draw(&[ball(1.0)], &view_at(eye, Vec3::ZERO, 0.0, -0.1));
    close("ball", length(&d, |p| p.visible), TAU * 0.75f64.sqrt());
    // A pin: the rulings at 60 degrees from the eye's direction.
    let d = draw(
        &[pin(1.0, 2.0).at(0.0, 0.0, -1.0)],
        &view_at(eye, Vec3::ZERO, 0.0, -0.1),
    );
    let outline: Vec<_> = d
        .pieces
        .iter()
        .filter(|p| p.kind == PieceKind::Outline)
        .collect();
    assert_eq!(outline.len(), 2);
    for p in outline {
        let q = p.point(p.interval.start).unwrap();
        assert!((q.y + 0.5).abs() < 1e-12, "{q}");
    }
    // A cone from above its tip on its axis, and from outside of its sides.
    let above = view_at(Vec3::new(0.0, 0.0, 5.0), Vec3::ZERO, 0.0, -0.1);
    let d = draw(&[cone(1.0, 2.0)], &above);
    assert!(d.pieces.iter().all(|p| p.kind != PieceKind::Outline));
    let d = draw(&[cone(1.0, 2.0)], &view_at(eye, Vec3::ZERO, 0.0, -0.1));
    close(
        "cone",
        length(&d, |p| p.kind == PieceKind::Outline),
        2.0 * 5f64.sqrt(),
    );
    // A ring from its axis: circles square to it.
    let d = draw(&[ring(2.0, 0.5)], &above);
    let circles =
        |p: &DrawnPiece| matches!(p.curve, DrawnCurve::Curve(axiolid_curve::Curve3::Circle(_)));
    let outline = |p: &&DrawnPiece| p.kind == PieceKind::Outline;
    assert_eq!(
        d.pieces
            .iter()
            .filter(outline)
            .filter(|p| circles(p))
            .count(),
        2
    );
    // Contours are where the normal is square to the line to the eye, also
    // level with the ring's top, where two of them cross.
    for up in [0.0, 0.2, 0.499_999, 0.5, 0.7, 3.0] {
        let eye = Vec3::new(-4.0, 1.0, up);
        let d = draw(&[ring(2.0, 0.5)], &view_at(eye, Vec3::ZERO, 0.0, -0.1));
        let mut count = 0;
        for p in d.pieces.iter().filter(outline) {
            for k in 0..=40 {
                let t =
                    p.interval.start + (p.interval.end - p.interval.start) * f64::from(k) / 40.0;
                let q = p.point(t).unwrap();
                let flat = Vec3::new(q.x, q.y, 0.0);
                let normal = (q - flat.normalize() * 2.0) * 2.0;
                let lean = normal.dot((eye - q).normalize());
                assert!(lean.abs() < 1e-7, "{up} {q}: {lean}");
                count += 1;
            }
        }
        assert!(count > 80, "{up}: {count}");
    }
}

#[test]
fn a_far_eye_sees_what_a_parallel_view_does() {
    let solids = [
        block(3.0, 2.0, 1.0).cut(pin(0.6, 3.0).at(0.4, 0.1, 0.4)),
        ball(0.5).at(1.0, 1.5, 0.2),
    ];
    let toward = Vec3::new(1.0, 0.8, 0.6).normalize();
    let near = lengths(&draw(&solids, &view_from(toward, 0.0)));
    let far = lengths(&draw(
        &solids,
        &view_at(toward * 1e4, Vec3::ZERO, 0.0, -1.0),
    ));
    for (a, b) in near.into_iter().zip(far) {
        close("far eye", b, a);
    }
}

#[test]
fn cuts_name_what_cuts_them() {
    let view = view_from(Vec3::new(1.0, 0.8, 0.6), 0.0)
        .with_near(0.9)
        .with_clip(AT(0.0, 5.0, 0.0), Vec3::Y)
        .with_clip(AT(0.4, 0.0, 0.0), Vec3::X);
    let d = draw(&[block(2.0, 2.0, 1.0)], &view);
    let mut by: Vec<CutBy> = Vec::new();
    let mut edges = 0;
    for p in &d.pieces {
        match p.source {
            PieceSource::Cut { by: b, .. } => {
                if !by.contains(&b) {
                    by.push(b);
                }
            }
            PieceSource::CapEdge { by, and } => {
                assert_eq!((by, and), (CutBy::Near, CutBy::Clip(1)));
                edges += 1;
            }
            _ => {}
        }
    }
    by.sort_by_key(|b| *b != CutBy::Near);
    // The plane beyond the block cuts nothing.
    assert_eq!(by, [CutBy::Near, CutBy::Clip(1)]);
    assert!(edges > 0);
    assert_eq!(
        d.evidence.cuts,
        d.pieces.iter().filter(|p| p.kind == CUT).count()
    );
}

#[test]
fn a_region_draws_its_part_of_the_whole() {
    let solids = [ring(1.5, 0.4), pin(0.5, 2.0).at(0.0, 0.0, -1.0)];
    let region = Aabb2 {
        min: Point2::new(-0.12, -0.1),
        max: Point2::new(0.05, 0.12),
    };
    let at = view_at(Vec3::new(6.0, 5.0, 4.0), Vec3::ZERO, 0.0, -0.5);
    let from = view_from(Vec3::new(1.0, 0.8, 0.6), 0.0);
    for (view, region) in [
        (at, region),
        (
            from,
            Aabb2 {
                min: region.min * 9.0,
                max: region.max * 9.0,
            },
        ),
    ] {
        // Lengths in the image, of the whole counted within the region.
        let sum = |d: &ExactDrawing, visible: bool| {
            let mut sum = 0.0;
            for p in d.pieces.iter().filter(|p| p.visible == visible) {
                for w in p.polyline(&view, 1e-6).unwrap().windows(2) {
                    let n = 40;
                    let step = (w[1] - w[0]) / f64::from(n);
                    for k in 0..n {
                        let q = w[0] + step * (f64::from(k) + 0.5);
                        let inside = q.cmpge(region.min).all() && q.cmple(region.max).all();
                        sum += if inside { step.length() } else { 0.0 };
                    }
                }
            }
            sum
        };
        let whole = draw(&solids, &view);
        let part = draw(&solids, &view.clone().with_region(region));
        assert!(part.pieces.len() < whole.pieces.len() + 8);
        for visible in [true, false] {
            let (got, want) = (sum(&part, visible), sum(&whole, visible));
            assert!(
                want > 0.1 && (got - want).abs() < 2e-3 * want,
                "{got}, not {want}"
            );
        }
        for p in &part.pieces {
            for t in [p.interval.start, p.interval.end] {
                let q = view.map(p.point(t).unwrap()).truncate();
                let slack = Point2::splat(2e-6);
                assert!(q.cmpge(region.min - slack).all() && q.cmple(region.max + slack).all());
            }
        }
    }
}

#[test]
fn a_plane_in_a_face_changes_nothing_seen_from_outside() {
    let view = view_from(Vec3::new(1.0, 0.7, 0.6), 0.0);
    let whole = lengths(&draw(&[block(2.0, 2.0, 1.0)], &view));
    // Off by less than the tolerance on either side, too.
    for off in [0.0, 1e-9, -1e-9, 1e-7, -1e-7] {
        let cut = view.clone().with_clip(AT(0.0, 0.0, 1.0 + off), Vec3::Z);
        let got = lengths(&draw(&[block(2.0, 2.0, 1.0)], &cut));
        for (g, w) in got.into_iter().zip(whole) {
            close(&format!("{off}"), g, w);
        }
    }
}

#[test]
fn an_open_body_gets_no_cap() {
    // A block without its top, seen from above through a cut: the inside
    // shows, and with it the floor's edges.
    let solid = block(2.0, 2.0, 1.0);
    let mut builder = axiolid_brep::ExactBRepBuilder::default();
    builder.append(&solid.brep, false);
    let whole = builder.finish().expect("a block");
    let top = |brep: &axiolid_brep::ExactBRep| {
        let topology = brep.topology();
        (0..topology.faces().len()).find(|&f| {
            let bounds = &topology.faces()[f].bounds;
            bounds.iter().all(|b| {
                let edges = &topology.loops()[b.loop_id.index()].edges;
                edges.iter().all(|e| {
                    let edge = &topology.edges()[e.edge.index()];
                    [edge.start, edge.end]
                        .iter()
                        .all(|v| topology.vertices()[v.index()].position.z > 0.9)
                })
            })
        })
    };
    let top = top(&whole).expect("a top");
    let open = without_face(&whole, top);
    let view = view_from(Vec3::new(0.1, 0.05, 1.0), 0.0).with_clip(AT(0.0, 0.0, 0.5), Vec3::Z);
    let floor = |brep| {
        let body = DrawnBody {
            id: BodyId(0),
            brep,
        };
        let d = hidden_lines(&[body], &view, &ExactDrawingOptions::new(1e-6)).expect("a drawing");
        length(&d, |p| {
            let at = |t| p.point(t).unwrap().z;
            p.visible && at(p.interval.start) < 0.1 && at(p.interval.end) < 0.1
        })
    };
    // Two edges of the floor show from outside.
    close("under a cap", floor(&whole), 4.0);
    assert!(floor(&open) > 7.0, "{}", floor(&open));
}

/// The same body with one face fewer.
fn without_face(brep: &axiolid_brep::ExactBRep, face: usize) -> axiolid_brep::ExactBRep {
    use axiolid_topology::BRep;
    let from = brep.topology();
    let mut builder = axiolid_brep::ExactBRepBuilder::default();
    builder.append(brep, false);
    let mut kept = BRep::default();
    for v in from.vertices() {
        kept.add_vertex(*v);
    }
    for e in from.edges() {
        kept.add_edge(e.clone());
    }
    for l in from.loops() {
        kept.add_loop(l.clone());
    }
    for (k, f) in from.faces().iter().enumerate() {
        if k != face {
            kept.add_face(f.clone());
        }
    }
    *builder.topology_mut() = kept;
    builder.finish().expect("an open body")
}

#[test]
fn a_view_that_means_nothing_is_refused() {
    let solid = [block(1.0, 1.0, 1.0)];
    let plain = || view_from(Vec3::new(1.0, 0.8, 0.6), 0.0);
    let eye = |near| view_at(Vec3::new(4.0, 3.0, 2.0), Vec3::ZERO, 0.0, near);
    let mut no_near = eye(-1.0);
    no_near.near = None;
    let boxed = |x: f64| {
        plain().with_region(Aabb2 {
            min: Point2::ZERO,
            max: Point2::new(x, 1.0),
        })
    };
    for (what, view) in [
        ("an eye without a near depth", no_near),
        ("a near depth at the eye", eye(0.0)),
        ("a near depth within the tolerance", eye(-1e-6)),
        (
            "a near depth that is no number",
            plain().with_near(f64::NAN),
        ),
        (
            "a far depth before the near one",
            plain().with_near(-1.0).with_far(0.0),
        ),
        (
            "a plane without a normal",
            plain().with_clip(Point3::ZERO, Vec3::ZERO),
        ),
        (
            "a plane nowhere",
            plain().with_clip(AT(f64::INFINITY, 0.0, 0.0), Vec3::X),
        ),
        ("an empty region", boxed(0.0)),
        ("a region without an end", boxed(f64::INFINITY)),
    ] {
        let e = draw_with(&solid, &view, false).expect_err(what);
        assert!(matches!(e, ExactDrawingError::Invalid(_)), "{what}: {e}");
    }
    // Nothing kept is a drawing of nothing.
    let away = plain().with_clip(AT(-9.0, 0.0, 0.0), Vec3::X);
    assert!(draw(&solid, &away).pieces.is_empty());
    assert!(draw(&solid, &eye(-50.0)).pieces.is_empty());
}

#[test]
fn a_free_form_roof_is_drawn_the_same_far_from_the_origin() {
    let roof: &[&[f64]] = &[&[0.4, 0.5, 0.4], &[0.6, 4.9, 0.5], &[0.3, 0.4, 0.5]];
    let view = view_from(Vec3::new(1.0, 0.7, 0.3), 0.0);
    let near = lengths(&draw(&[roofed(roof)], &view));
    let far = lengths(&draw(
        &[roofed(roof).at(450_000.0, 5_600_000.0, 120.0)],
        &view,
    ));
    assert!(near[2] > 1.0, "{near:?}");
    for (x, y) in near.into_iter().zip(far) {
        assert!((x - y).abs() < 0.02 * (1.0 + x), "{near:?} {far:?}");
    }
}

#[test]
fn a_cut_drawing_is_the_same_far_from_the_origin() {
    let by = (450_000.0, 5_600_000.0, 120.0);
    let shift = Vec3::new(by.0, by.1, by.2);
    let solids = |far: bool| {
        let body = block(3.0, 2.0, 1.0).cut(pin(0.6, 3.0).at(0.4, 0.1, 0.4));
        [if far { body.at(by.0, by.1, by.2) } else { body }]
    };
    let eye = Vec3::new(5.0, 3.0, 3.0);
    let near = view_at(eye, Vec3::ZERO, 0.0, -0.5).with_clip(AT(0.3, 0.0, 0.0), Vec3::X);
    let far = view_at(eye + shift, shift, 0.0, -0.5).with_clip(AT(0.3, 0.0, 0.0) + shift, Vec3::X);
    let (a, b) = (
        lengths(&draw(&solids(false), &near)),
        lengths(&draw(&solids(true), &far)),
    );
    for (x, y) in a.into_iter().zip(b) {
        assert!((x - y).abs() < 0.02 * (1.0 + x), "{a:?} {b:?}");
    }
}
