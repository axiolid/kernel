//! Arrangements of segments and arcs (#157): closed forms, and random ones
//! against Euler's formula, areas counted by points, and points beside each edge.

use axiolid_core::{Point2, Vec2};
use axiolid_overlay::{arrange_curves, ArrangedPlace, CurveArrangement, OverlayError, PlaneCurve};
use std::f64::consts::PI;

fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: (f64, f64), b: (f64, f64)) -> PlaneCurve {
    PlaneCurve::segment(a.into(), b.into())
}

fn circle(x: f64, y: f64, r: f64) -> [PlaneCurve; 2] {
    let (a, b) = (at(x - r, y), at(x + r, y));
    [PlaneCurve::arc(a, b, 1.0), PlaneCurve::arc(b, a, 1.0)]
}

fn square(x: f64, y: f64, half: f64) -> [PlaneCurve; 4] {
    let c = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
        .map(|(a, b)| (x + a * half, y + b * half));
    [0, 1, 2, 3].map(|k| line(c[k], c[(k + 1) % 4]))
}

fn counts(cut: &CurveArrangement) -> (usize, usize, usize) {
    (cut.vertices.len(), cut.edges.len(), cut.faces.len())
}

/// The points at a share of an edge and a little to its left and right.
fn beside(cut: &CurveArrangement, edge: usize, share: f64, off: f64) -> [Point2; 3] {
    let e = &cut.edges[edge];
    let [a, b] = e.vertices.map(|v| cut.vertices[v]);
    let (p, way) = if e.bulge == 0.0 {
        (a + (b - a) * share, (b - a).normalize())
    } else {
        let angle = 4.0 * e.bulge.atan();
        let chord = b - a;
        let height = 0.5 / (0.5 * angle).tan();
        let centre = a.midpoint(b) + chord.perp() * height;
        let turned = Vec2::from_angle(angle * share).rotate(a - centre);
        (
            centre + turned,
            (turned.perp() * angle.signum()).normalize(),
        )
    };
    [p, p + way.perp() * off, p - way.perp() * off]
}

/// What holds of every arrangement.
fn check(what: &str, curves: &[PlaneCurve], cut: &CurveArrangement) {
    // Every side of every edge is walked once, in the loop of the face there.
    let mut seen = vec![[0; 2]; cut.edges.len()];
    for (f, face) in cut.faces.iter().enumerate() {
        assert_eq!(face.outer.is_none(), f == 0, "{what}");
        for walk in face.outer.iter().chain(&face.inner) {
            for (k, &(e, along)) in walk.iter().enumerate() {
                let edge = &cut.edges[e];
                seen[e][usize::from(along)] += 1;
                assert_eq!(if along { edge.left } else { edge.right }, f, "{what}");
                let (next, on) = walk[(k + 1) % walk.len()];
                let end = edge.vertices[usize::from(along)];
                assert_eq!(cut.edges[next].vertices[usize::from(!on)], end, "{what}");
            }
        }
        if f > 0 {
            assert!(cut.area(f).unwrap() > -1e-12, "{what}: face {f}");
        }
    }
    assert!(seen.iter().all(|s| *s == [1, 1]), "{what}");
    // Euler: vertices and faces are edges, connected parts and one.
    let mut part: Vec<usize> = (0..cut.vertices.len()).collect();
    for e in cut
        .edges
        .iter()
        .cycle()
        .take(cut.edges.len() * cut.vertices.len().min(60))
    {
        let least = part[e.vertices[0]].min(part[e.vertices[1]]);
        for v in e.vertices {
            part[v] = least;
        }
    }
    part.sort_unstable();
    part.dedup();
    let (v, e, f) = counts(cut);
    assert_eq!(v + f, e + part.len() + 1, "{what}");
    let inner: usize = cut.faces.iter().map(|f| f.inner.len()).sum();
    assert_eq!(inner, part.len(), "{what}");
    // Each curve is covered by its edges, from end to end.
    for (k, curve) in curves.iter().enumerate() {
        let turned = |bulge: f64| 4.0 * bulge.atan();
        let mut sweep = 0.0;
        let mut ends = Vec2::ZERO;
        for e in &cut.edges {
            if let Some((_, same)) = e.sources.iter().find(|s| s.0 == k) {
                let sign = if *same { 1.0 } else { -1.0 };
                sweep += sign * turned(e.bulge);
                ends += (cut.vertices[e.vertices[1]] - cut.vertices[e.vertices[0]]) * sign;
            }
        }
        assert!(
            (sweep - turned(curve.bulge)).abs() < 1e-7,
            "{what}: curve {k}"
        );
        assert!(
            (ends - (curve.to - curve.from)).length() < 1e-9,
            "{what}: curve {k}"
        );
    }
}

fn arrange(what: &str, curves: &[PlaneCurve]) -> CurveArrangement {
    let cut = arrange_curves(curves).unwrap_or_else(|e| panic!("{what}: {e}"));
    check(what, curves, &cut);
    cut
}

fn face(cut: &CurveArrangement, x: f64, y: f64) -> usize {
    match cut.locate(at(x, y)).unwrap() {
        ArrangedPlace::Face(f) => f,
        other => panic!("({x}, {y}): {other:?}"),
    }
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-9, "{got}, not {want}");
}

#[test]
fn two_circles_that_cross_make_three_faces() {
    let curves = [circle(0.0, 0.0, 1.0), circle(1.0, 0.0, 1.0)].concat();
    let cut = arrange("crossing", &curves);
    // Both crossings, and the ends of the half circles.
    assert_eq!(counts(&cut), (6, 8, 4));
    let lens = 2.0 * PI / 3.0 - 0.5 * 3f64.sqrt();
    close(cut.area(face(&cut, 0.5, 0.0)).unwrap(), lens);
    close(cut.area(face(&cut, -0.5, 0.1)).unwrap(), PI - lens);
    close(cut.area(face(&cut, 1.5, 0.1)).unwrap(), PI - lens);
    assert_eq!(face(&cut, 5.0, 0.0), 0);
    assert_eq!(cut.area(0), None);
}

/// All four circles and the line leave one point the same way: which lies beside
/// which is told by how they bend.
#[test]
fn curves_that_touch_are_put_in_order_by_their_bend() {
    let curves = [
        &circle(1.0, 0.0, 1.0)[..],
        &circle(2.0, 0.0, 2.0)[..],
        &circle(3.0, 0.0, 3.0)[..],
        &circle(-1.0, 0.0, 1.0)[..],
        &circle(-0.5, 0.0, 0.5)[..],
        &[line((0.0, -4.0), (0.0, 4.0))],
    ]
    .concat();
    let cut = arrange("touching", &curves);
    let area = |x: f64| cut.area(face(&cut, x, 0.1)).unwrap();
    close(area(1.0), PI);
    close(area(3.0), 3.0 * PI);
    close(area(5.0), 5.0 * PI);
    close(area(-0.5), 0.25 * PI);
    close(area(-1.5), 0.75 * PI);
    assert_eq!(face(&cut, -3.0, 0.1), 0);
    assert_eq!(cut.faces.len(), 6);
    // Turned about, so that nothing leaves along an axis, and any way round.
    for turn in [0.3, 1.7, 4.0] {
        let by = Vec2::from_angle(turn);
        let turned: Vec<PlaneCurve> = curves
            .iter()
            .enumerate()
            .map(|(k, c)| {
                let (a, b) = (by.rotate(c.from), by.rotate(c.to));
                if k % 2 == 0 {
                    PlaneCurve::arc(a, b, c.bulge)
                } else {
                    PlaneCurve::arc(b, a, -c.bulge)
                }
            })
            .collect();
        arrange("turned", &turned);
    }
}

#[test]
fn rooms_between_wall_lines() {
    let mut curves = Vec::new();
    for k in 0..4 {
        let x = f64::from(k);
        // Each past the crossing ones, as drawn by hand.
        curves.push(line((x, -0.2), (x, 3.2)));
        curves.push(line((-0.2, x), (3.2, x)));
    }
    let cut = arrange("rooms", &curves);
    assert_eq!(counts(&cut), (16 + 16, 24 + 16, 10));
    for f in 1..10 {
        close(cut.area(f).unwrap(), 1.0);
    }
    // The free ends lie in the plane outside on both sides.
    let free = cut.edges.iter().filter(|e| e.left == e.right);
    assert_eq!(free.count(), 16);
}

#[test]
fn what_lies_on_each_other_is_one_edge() {
    let curves = [
        line((0.0, 0.0), (4.0, 0.0)),
        line((6.0, 0.0), (1.0, 0.0)),
        line((1.0, 0.0), (4.0, 0.0)),
    ];
    let cut = arrange("on a line", &curves);
    assert_eq!(counts(&cut), (4, 3, 1));
    let shared = cut.edges.iter().find(|e| e.sources.len() == 3).unwrap();
    assert_eq!(shared.sources, [(0, true), (1, false), (2, true)]);
    // A circle drawn twice, the second time the other way round.
    let mut twice = circle(0.0, 0.0, 2.0).to_vec();
    twice.extend([
        PlaneCurve::arc(at(0.0, 2.0), at(0.0, -2.0), -1.0),
        PlaneCurve::arc(at(0.0, -2.0), at(0.0, 2.0), -1.0),
    ]);
    let cut = arrange("a circle twice", &twice);
    assert_eq!(counts(&cut), (4, 4, 2));
    assert!(cut
        .edges
        .iter()
        .all(|e| e.sources.len() == 2 && !e.sources[1].1));
    // Both arcs between two points of one circle are two edges, the chord a third.
    let both = [
        PlaneCurve::arc(at(-1.0, 0.0), at(1.0, 0.0), 1.0),
        PlaneCurve::arc(at(-1.0, 0.0), at(1.0, 0.0), -1.0),
        line((-1.0, 0.0), (1.0, 0.0)),
    ];
    assert_eq!(counts(&arrange("a wheel", &both)), (2, 3, 3));
}

#[test]
fn parts_lie_in_the_innermost_face_round_them() {
    let mut curves = square(0.0, 0.0, 10.0).to_vec();
    curves.extend(circle(0.0, 0.0, 8.0));
    curves.extend(square(0.0, 0.0, 4.0));
    curves.extend(circle(0.0, 0.0, 1.0));
    // Beside the inmost, two that enclose nothing, and one outside of all.
    curves.push(line((2.0, 2.0), (3.0, 2.5)));
    curves.push(PlaneCurve::arc(at(-3.0, -3.0), at(-2.0, -3.0), 0.4));
    curves.push(line((20.0, 0.0), (21.0, 5.0)));
    let cut = arrange("nested", &curves);
    let holes = |x: f64| {
        let f = face(&cut, x, 0.1);
        (cut.faces[f].inner.len(), cut.area(f).unwrap_or(-1.0))
    };
    assert_eq!(holes(0.0).0, 0);
    close(holes(0.0).1, PI);
    assert_eq!(holes(2.0).0, 3);
    close(holes(2.0).1, 64.0 - PI);
    assert_eq!(holes(7.0).0, 1);
    close(holes(7.0).1, 64.0 * PI - 64.0);
    close(holes(9.0).1, 400.0 - 64.0 * PI);
    assert_eq!(cut.faces[0].inner.len(), 2);
}

#[test]
fn places_are_told_exactly() {
    let cut = arrange(
        "a wheel",
        &[&circle(0.0, 0.0, 5.0)[..], &[line((-5.0, 0.0), (0.0, 0.0))]].concat(),
    );
    // (3, 4) is on the circle; the next double is not.
    assert!(matches!(
        cut.locate(at(3.0, 4.0)),
        Ok(ArrangedPlace::Edge(_))
    ));
    assert_eq!(face(&cut, 3.0, 4f64.next_up()), 0);
    assert_ne!(face(&cut, 3.0, 4f64.next_down()), 0);
    assert!(matches!(
        cut.locate(at(-2.5, 0.0)),
        Ok(ArrangedPlace::Edge(_))
    ));
    assert!(matches!(
        cut.locate(at(5.0, 0.0)),
        Ok(ArrangedPlace::Vertex(_))
    ));
    assert!(matches!(
        cut.locate(at(0.0, 0.0)),
        Ok(ArrangedPlace::Vertex(_))
    ));
    // On the circle of an arc, on it and off it.
    let bow = arrange(
        "a bow",
        &[PlaneCurve::arc(at(5.0, 0.0), at(-5.0, 0.0), 1.0)],
    );
    assert_eq!(bow.locate(at(3.0, 4.0)), Ok(ArrangedPlace::Edge(0)));
    assert_eq!(bow.locate(at(3.0, -4.0)), Ok(ArrangedPlace::Face(0)));
    // Past the line's end, on its line.
    assert_ne!(face(&cut, 1.0, 0.0), 0);
    assert_eq!(
        cut.locate(at(f64::NAN, 0.0)),
        Err(OverlayError::NonFinitePoint)
    );
}

struct Numbers(u64);

impl Numbers {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 32) as f64 / 4_294_967_296.0
    }

    fn whole(&mut self, to: u32) -> f64 {
        (self.unit() * f64::from(to)).floor()
    }
}

/// Half of them on a coarse grid, where nearly everything meets, touches or lies
/// on something else.
#[test]
fn random_curves_cut_the_plane_as_points_say() {
    let mut numbers = Numbers(157);
    let (mut faces, mut shared, mut nested) = (0, 0, 0);
    for case in 0..240 {
        let grid = case % 2 == 0;
        let mut curves = Vec::new();
        for _ in 0..4 + case % 9 {
            let mut place = || {
                if grid {
                    at(numbers.whole(7), numbers.whole(7))
                } else {
                    at(6.0 * numbers.unit(), 6.0 * numbers.unit())
                }
            };
            let (a, b) = (place(), place());
            if a == b {
                continue;
            }
            match numbers.whole(4) as u32 {
                0 => {
                    let r = a.distance(b).min(3.0);
                    curves.extend(circle(a.x, a.y, if grid { r.ceil() } else { r }));
                }
                1 => curves.push(PlaneCurve::arc(a, b, 2.0 * numbers.unit() - 1.0)),
                2 if grid && a.x != b.x => curves.push(PlaneCurve::segment(a, at(b.x, a.y))),
                _ => curves.push(PlaneCurve::segment(a, b)),
            }
        }
        let what = format!("case {case}");
        let cut = arrange(&what, &curves);
        faces += cut.faces.len();
        shared += cut.edges.iter().filter(|e| e.sources.len() > 1).count();
        nested += cut.faces[1..]
            .iter()
            .filter(|f| !f.inner.is_empty())
            .count();
        // Beside the middle of each edge that is not tiny lie its faces.
        for (k, edge) in cut.edges.iter().enumerate() {
            let [a, b] = edge.vertices.map(|v| cut.vertices[v]);
            if a.distance(b) < 1e-3 {
                continue;
            }
            let [_, left, right] = beside(&cut, k, 0.5, 1e-9);
            assert_eq!(
                cut.locate(left),
                Ok(ArrangedPlace::Face(edge.left)),
                "{what}: {k}"
            );
            assert_eq!(
                cut.locate(right),
                Ok(ArrangedPlace::Face(edge.right)),
                "{what}: {k}"
            );
        }
        // Areas by counting points of a lattice.
        if case % 6 < 2 {
            let (n, from, wide) = (90, -4.0, 14.0);
            let step = wide / f64::from(n);
            let mut count = vec![0.0; cut.faces.len()];
            for i in 0..n {
                for j in 0..n {
                    let p = at(
                        from + step * (f64::from(i) + 0.4837),
                        from + step * (f64::from(j) + 0.5219),
                    );
                    if let ArrangedPlace::Face(f) = cut.locate(p).unwrap() {
                        count[f] += step * step;
                    }
                }
            }
            for (f, counted) in count.iter().enumerate().skip(1) {
                let area = cut.area(f).unwrap();
                assert!(
                    (area - counted).abs() < 0.12 * (1.0 + area),
                    "{what}: {f}: {area} {counted}"
                );
            }
        }
    }
    assert!(
        faces > 900 && shared > 30 && nested > 10,
        "{faces} {shared} {nested}"
    );
}

#[test]
fn what_is_no_curve_is_refused() {
    let bad = |c: PlaneCurve| arrange_curves(&[line((0.0, 0.0), (1.0, 0.0)), c]).unwrap_err();
    let (a, b) = (at(0.0, 0.0), at(1.0, 1.0));
    assert_eq!(bad(PlaneCurve::segment(a, a)), OverlayError::RepeatedVertex);
    assert_eq!(
        bad(PlaneCurve::arc(a, b, f64::INFINITY)),
        OverlayError::NonFinitePoint
    );
    assert_eq!(
        bad(PlaneCurve::segment(a, at(f64::NAN, 0.0))),
        OverlayError::NonFinitePoint
    );
    let none = arrange_curves(&[]).unwrap();
    assert_eq!(counts(&none), (0, 0, 1));
    assert_eq!(none.locate(a), Ok(ArrangedPlace::Face(0)));
}
