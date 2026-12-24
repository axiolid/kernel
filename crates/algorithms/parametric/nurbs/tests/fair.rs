//! Fair curves, checked on what a least energy means: the points are met, the curvature obeys the
//! equation of the batten, and no curve nearby has less.

use std::f64::consts::{PI, TAU};

use axiolid_contracts::GeomError;
use axiolid_core::{Point2, Vec2};
use axiolid_curve::CurvatureLaw;
use axiolid_evaluate::arc_length::{intrinsic_point, intrinsic_tangent};
use axiolid_nurbs::{FairCurve, FairCurveSolution, Fairness};

fn points<const N: usize>(all: [(f64, f64); N]) -> Vec<Point2> {
    all.iter().map(|&(x, y)| Point2::new(x, y)).collect()
}

/// The curvature at a length along the curve, read from its pieces.
fn bend_at(found: &FairCurveSolution, s: f64) -> f64 {
    let CurvatureLaw::Piecewise { breaks, laws } = &found.curve.curvature else {
        panic!("not in pieces");
    };
    let k = breaks.partition_point(|b| *b <= s);
    let CurvatureLaw::Polynomial { coefficients } = &laws[k] else {
        panic!("not a polynomial");
    };
    let within = s - if k == 0 { 0.0 } else { breaks[k - 1] };
    coefficients
        .iter()
        .rev()
        .fold(0.0, |sum, c| sum * within + c)
}

/// Every point is met at its station, and the curvature has no step.
fn check(through: &[Point2], found: &FairCurveSolution) {
    let size = through.iter().map(|p| p.length()).fold(1.0, f64::max);
    for (p, &s) in through.iter().zip(&found.stations) {
        let at = intrinsic_point(&found.curve, s).expect("a place");
        assert!(at.distance(*p) < 1e-9 * size, "{at} for {p}");
    }
    let bend = |s: f64| bend_at(found, s);
    let most = (0..=500)
        .map(|k| bend(found.curve.length * f64::from(k) / 500.0).abs())
        .fold(1e-9, f64::max);
    for &s in &found.stations[1..] {
        if s < found.curve.length {
            assert!((bend(s - 1e-9 * s) - bend(s + 1e-9 * s)).abs() < 1e-5 * most);
        }
    }
}

const WAVE: [(f64, f64); 6] = [
    (0.0, 0.0),
    (1.0, 1.5),
    (3.0, 1.0),
    (4.0, -1.0),
    (6.0, 0.5),
    (6.5, 2.0),
];

/// A free batten is a straight line's worth at its ends, and between points its curvature grows evenly
/// with the distance from a line: `k = 2 F . (p - q)` for the force `F` on it.
#[test]
fn a_batten_obeys_its_equation() {
    let through = points(WAVE);
    for tension in [0.0, 0.7] {
        let found = FairCurve::new(&through)
            .tension(tension)
            .solve()
            .expect("a batten");
        check(&through, &found);
        let bend = |s: f64| bend_at(&found, s);
        assert!(
            bend(0.0).abs() < 1e-3 && bend(found.curve.length).abs() < 1e-3,
            "{}",
            bend(0.0)
        );
        for span in found.stations.windows(2) {
            let at = |t: f64| span[0] + (span[1] - span[0]) * t;
            let place = |t: f64| intrinsic_point(&found.curve, at(t)).unwrap();
            // Solve k = a + b x + c y at three places, and find it hold at others.
            let [p, q, r] = [0.1, 0.5, 0.95].map(|t| (place(t), bend(at(t))));
            let (u, v) = (q.0 - p.0, r.0 - p.0);
            let (du, dv) = (q.1 - p.1, r.1 - p.1);
            let area = u.perp_dot(v);
            if area.abs() < 0.02 {
                continue;
            }
            let force = Vec2::new(du * v.y - dv * u.y, dv * u.x - du * v.x) / area;
            for t in [0.2, 0.3, 0.7, 0.8] {
                let should = p.1 + force.dot(place(t) - p.0);
                assert!(
                    (bend(at(t)) - should).abs() < 2e-3,
                    "{} {should}",
                    bend(at(t))
                );
            }
        }
    }
}

/// The energy of a curve measured from outside.
fn energy(found: &FairCurveSolution, least: Fairness) -> f64 {
    let steps = 200_000;
    let h = found.curve.length / f64::from(steps);
    let bend = |s: f64| bend_at(found, s);
    (0..steps)
        .map(|k| (f64::from(k) + 0.5) * h)
        .map(|s| match least {
            Fairness::Bending => bend(s).powi(2) * h,
            _ => ((bend(s + 0.4 * h) - bend(s - 0.4 * h)) / (0.8 * h)).powi(2) * h,
        })
        .sum()
}

const PULL: f64 = 0.5;

/// Taking the curve through one more point, off it, costs energy; on it, none. That is what least means,
/// for any such point.
#[test]
fn any_other_way_costs_more() {
    let through = points(WAVE);
    for least in [Fairness::Bending, Fairness::Variation] {
        for closed in [false, true] {
            let by = |all: &[Point2]| {
                // Closed, a free batten through these has no rest.
                let by = FairCurve::new(all).least(least);
                let found = if closed {
                    by.closed().tension(PULL)
                } else {
                    by
                }
                .solve()
                .expect("a curve");
                check(all, &found);
                found
            };
            let found = by(&through);
            let measured = energy(&found, least)
                + if closed {
                    PULL * found.curve.length
                } else {
                    0.0
                };
            assert!(
                (measured / found.energy - 1.0).abs() < 1e-3,
                "{} {}",
                measured,
                found.energy
            );
            for k in 0..5 {
                let s = (found.stations[k] + found.stations[k + 1]) / 2.0;
                let on = intrinsic_point(&found.curve, s).unwrap();
                let off = intrinsic_tangent(&found.curve, s).unwrap().perp() * 0.02;
                let with = |p: Point2| {
                    let mut all = through.clone();
                    all.insert(k + 1, p);
                    by(&all).energy
                };
                assert!(
                    (with(on) / found.energy - 1.0).abs() < 1e-6,
                    "{} {}",
                    with(on),
                    found.energy
                );
                assert!(with(on + off) > found.energy * (1.0 + 1e-6));
                assert!(with(on - off) > found.energy * (1.0 + 1e-6));
            }
        }
    }
}

/// Points on a circle give the circle by least variation, open or closed, wherever and however large.
#[test]
fn a_circle_varies_least() {
    for (radius, middle) in [
        (1.0, Vec2::ZERO),
        (2500.0, Vec2::new(4.0e5, -7.0e5)),
        (1e-3, Vec2::new(0.1, 0.0)),
    ] {
        for closed in [false, true] {
            let through: Vec<Point2> = [0.1, 0.9, 2.5, 3.0, 4.4, 5.6]
                .map(|a: f64| middle + Vec2::from_angle(-a) * radius)
                .to_vec();
            let by = FairCurve::new(&through).least(Fairness::Variation);
            let found = if closed { by.closed() } else { by }
                .solve()
                .expect("a circle");
            check(&through, &found);
            for k in 0..=20 {
                let bend = bend_at(&found, found.curve.length * f64::from(k) / 20.0);
                assert!((bend * radius + 1.0).abs() < 1e-6, "{bend}");
            }
            let turned = if closed { TAU } else { 5.5 };
            assert!((found.curve.length / radius - turned).abs() < 1e-7);
        }
    }
}

/// Closed curves come back as they start, whichever way they go round, and also an eight, which turns
/// by nothing in all.
#[test]
fn closed_curves_close_as_smoothly_as_they_are() {
    let oval = points([(0.0, 0.0), (3.0, -1.0), (5.0, 1.0), (3.0, 2.5), (0.5, 2.0)]);
    let mut other = oval.clone();
    other.reverse();
    let eight = points([
        (0.0, 0.0),
        (2.0, 1.0),
        (3.0, 0.0),
        (2.0, -1.0),
        (0.0, 0.05),
        (-2.0, 1.0),
        (-3.0, 0.0),
        (-2.0, -1.0),
    ]);
    for (through, turn) in [(oval, TAU), (other, -TAU), (eight, 0.0)] {
        for least in [Fairness::Bending, Fairness::Variation] {
            let found = FairCurve::new(&through)
                .closed()
                .least(least)
                .solve()
                .expect("a loop");
            check(&through, &found);
            let end = found.curve.length;
            assert!(
                intrinsic_point(&found.curve, end)
                    .unwrap()
                    .distance(through[0])
                    < 1e-9
            );
            let along = |s| intrinsic_tangent(&found.curve, s).unwrap();
            assert!(along(0.0).distance(along(end)) < 1e-9);
            let bend = |s| bend_at(&found, s);
            assert!((bend(0.0) - bend(end)).abs() < 1e-9);
            assert!((found.curve.total_turning().unwrap() - turn).abs() < 1e-9);
        }
    }
}

/// Clamped ends keep their directions and curvatures; a lone batten clamped evenly is as its mirror.
#[test]
fn ends_are_held_as_asked() {
    let two = points([(0.0, 0.0), (4.0, 0.0)]);
    let (up, down) = (Vec2::from_angle(0.8), Vec2::from_angle(-0.8));
    for least in [Fairness::Bending, Fairness::Variation] {
        let found = FairCurve::new(&two)
            .least(least)
            .start_direction(up * 3.0)
            .end_direction(down)
            .solve()
            .expect("an arch");
        check(&two, &found);
        let at = |t: f64| intrinsic_point(&found.curve, found.curve.length * t).unwrap();
        for t in [0.1, 0.25, 0.4] {
            let (a, b) = (at(t), at(1.0 - t));
            assert!((a.x + b.x - 4.0).abs() < 1e-8 && (a.y - b.y).abs() < 1e-8);
        }
        assert!(intrinsic_tangent(&found.curve, 0.0).unwrap().distance(up) < 1e-12);
        assert!(
            intrinsic_tangent(&found.curve, found.curve.length)
                .unwrap()
                .distance(down)
                < 1e-9
        );
    }
    let through = points(WAVE);
    let held = FairCurve::new(&through)
        .least(Fairness::Variation)
        .start_curvature(0.3)
        .end_curvature(-0.2)
        .end_direction(Vec2::Y)
        .solve()
        .expect("a curve");
    check(&through, &held);
    let bend = |s: f64| bend_at(&held, s);
    assert!((bend(0.0) - 0.3).abs() < 1e-12 && (bend(held.curve.length) + 0.2).abs() < 1e-9);
    assert!(
        intrinsic_tangent(&held.curve, held.curve.length)
            .unwrap()
            .distance(Vec2::Y)
            < 1e-9
    );
}

/// Pulled hard, a batten goes straight from point to point.
#[test]
fn tension_shortens_a_batten() {
    let through = points(WAVE);
    let straight: f64 = through.windows(2).map(|w| w[0].distance(w[1])).sum();
    let long = |tension: f64| {
        FairCurve::new(&through)
            .tension(tension)
            .solve()
            .expect("a batten")
            .curve
            .length
            - straight
    };
    let (free, held, pulled) = (long(0.0), long(1.0), long(100.0));
    assert!(
        pulled > 0.0 && pulled < 0.3 * held && held < free,
        "{free} {held} {pulled}"
    );
}

/// Hundreds of points take a moment, and moving all of them moves the curve and no more.
#[test]
fn many_points_are_no_matter() {
    let mut state = 151_u64;
    let mut unit = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 40) as f64 / 16_777_216.0
    };
    let through: Vec<Point2> = (0..400)
        .map(|k| Point2::new(f64::from(k), 1.5 * unit()))
        .collect();
    let found = FairCurve::new(&through).solve().expect("a batten");
    check(&through, &found);
    let by = |p: &Point2| Vec2::from_angle(1.1).rotate(*p) * 30.0 + Vec2::new(500.0, -200.0);
    let moved: Vec<Point2> = through.iter().map(by).collect();
    let other = FairCurve::new(&moved).solve().expect("a batten");
    assert!((other.energy * 30.0 / found.energy - 1.0).abs() < 1e-8);
    assert!((other.curve.length / 30.0 / found.curve.length - 1.0).abs() < 1e-8);
}

#[test]
fn what_has_no_fair_curve_is_refused() {
    let line = points([(0.0, 0.0), (1.0, 0.0)]);
    for refused in [
        FairCurve::new(&line[..1]),
        FairCurve::new(&line).closed(),
        FairCurve::new(&points([(0.0, 0.0), (0.0, 0.0)])),
        FairCurve::new(&points([(0.0, 0.0), (f64::NAN, 0.0)])),
        FairCurve::new(&line).tension(-1.0),
        FairCurve::new(&line).least(Fairness::Variation),
        FairCurve::new(&line).start_direction(Vec2::ZERO),
        FairCurve::new(&line).end_curvature(f64::INFINITY),
        FairCurve::new(&points([(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)]))
            .closed()
            .start_direction(Vec2::X),
    ] {
        assert!(matches!(refused.solve(), Err(GeomError::InvalidInput(_))));
    }
    // A straight line has nothing to lose.
    let straight = FairCurve::new(&line).solve().expect("a line");
    assert!(straight.energy < 1e-20 && (straight.curve.length - 1.0).abs() < 1e-12);
    // Bent back at both ends a free batten grows for ever; pulled it does not.
    let back = FairCurve::new(&line)
        .start_direction(-Vec2::X)
        .end_direction(Vec2::from_angle(PI - 0.1));
    assert!(matches!(back.solve(), Err(GeomError::Degenerate(_))));
    let round = FairCurve::new(&points(WAVE)).closed();
    assert!(matches!(round.solve(), Err(GeomError::Degenerate(_))));
    let held = back.clone().tension(5.0).solve().expect("a held loop");
    check(&line, &held);
}
