//! Curves fitted closed, with weights and with knots where they are needed, and surfaces fitted to
//! points in no order (#150). Every distance is measured again by `axiolid_evaluate`.

use std::f64::consts::TAU;

use axiolid_contracts::GeomError;
use axiolid_core::{Point2, Point3, Vec3};
use axiolid_curve::BSplineCurve3;
use axiolid_evaluate::curve::bspline_jet3;
use axiolid_evaluate::surface::bspline_jet;
use axiolid_nurbs::{
    fit_curve3, fit_surface_grid, fit_surface_scattered, CurveFitOptions, CurveFitter,
    Parameterisation, ScatteredFit, SurfaceFitOptions,
};

fn at(curve: &BSplineCurve3, t: f64) -> Point3 {
    bspline_jet3(curve, t).expect("a place on the curve").point
}

/// How far a point is from a curve, by a search over it.
fn distance(curve: &BSplineCurve3, p: Point3) -> f64 {
    let steps = 2000;
    let off = |t: f64| at(curve, t.clamp(0.0, 1.0)).distance(p);
    let best = (0..=steps)
        .map(|k| f64::from(k) / f64::from(steps))
        .min_by(|a, b| off(*a).total_cmp(&off(*b)))
        .unwrap();
    let (mut lo, mut hi) = (best - 1.0 / f64::from(steps), best + 1.0 / f64::from(steps));
    for _ in 0..60 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if off(a) < off(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    off(lo.midpoint(hi))
}

fn loop_points(count: u32) -> Vec<Point3> {
    (0..count)
        .map(|k| f64::from(k) * TAU / f64::from(count))
        .map(|a| Point3::new(3.0 * a.cos(), 2.0 * a.sin(), 0.4 * (2.0 * a).sin()))
        .collect()
}

/// An open curve without more asked for is the one `fit_curve3` finds.
#[test]
fn an_open_curve_is_the_plain_least_squares_one() {
    let points: Vec<Point3> = (0..40)
        .map(|k| f64::from(k) / 13.0)
        .map(|x| Point3::new(x, x.sin(), (2.0 * x).cos()))
        .collect();
    for ends in [false, true] {
        let options = CurveFitOptions {
            control_point_count: 9,
            interpolate_endpoints: ends,
            ..CurveFitOptions::default()
        };
        let plain = fit_curve3(&points, &options).expect("a fit");
        let mut fitter = CurveFitter::new(3);
        if ends {
            fitter = fitter.through_ends();
        }
        let fit = fitter.fit(&points, 9).expect("a fit");
        assert_eq!(fit.curve.knots, plain.curve.knots);
        for (a, b) in fit
            .curve
            .control_points
            .iter()
            .zip(&plain.curve.control_points)
        {
            assert!(a.distance(*b) < 1e-9);
        }
        assert!((fit.max_deviation - plain.max_deviation).abs() < 1e-9);
        if ends {
            assert!(at(&fit.curve, 0.0).distance(points[0]) < 1e-12);
            assert!(at(&fit.curve, 1.0).distance(points[39]) < 1e-12);
        }
    }
}

/// A closed curve is as smooth where it closes as elsewhere, for every degree.
#[test]
fn a_closed_curve_closes_smoothly() {
    let points = loop_points(80);
    for degree in 1..=5 {
        let fit = CurveFitter::new(degree)
            .closed()
            .fit(&points, 14)
            .expect("a loop");
        assert!(fit.curve.closed);
        assert_eq!(fit.curve.control_points.len(), 14 + usize::from(degree));
        let (from, to) = (
            bspline_jet3(&fit.curve, 0.0).unwrap(),
            bspline_jet3(&fit.curve, 1.0).unwrap(),
        );
        assert!(from.point.distance(to.point) < 1e-12);
        if degree > 1 {
            assert!(
                from.first.distance(to.first) < 1e-8,
                "{degree}: {} {}",
                from.first,
                to.first
            );
        }
        if degree > 2 {
            assert!(
                from.second.distance(to.second) < 1e-6,
                "{degree}: {} {}",
                from.second,
                to.second
            );
        }
        for &p in &points {
            assert!(distance(&fit.curve, p) <= fit.max_deviation + 1e-9);
        }
        assert!(
            fit.max_deviation < [0.3, 0.05, 0.02, 0.02, 0.02][usize::from(degree) - 1],
            "{degree}: {}",
            fit.max_deviation
        );
    }
}

/// Where the points start makes no difference to a closed curve's nearness, and correcting the
/// parameters brings it nearer.
#[test]
fn a_closed_curve_gets_nearer_by_correction() {
    let points = loop_points(60);
    let rms = |corrections| {
        CurveFitter::new(3)
            .closed()
            .corrections(corrections)
            .fit(&points, 9)
            .expect("a loop")
            .rms_deviation
    };
    assert!(rms(5) < 0.8 * rms(0), "{} {}", rms(5), rms(0));
    let mut turned = points.clone();
    turned.rotate_left(17);
    let fit = CurveFitter::new(3)
        .closed()
        .fit(&turned, 12)
        .expect("a loop");
    let first = CurveFitter::new(3)
        .closed()
        .fit(&points, 12)
        .expect("a loop");
    assert!(
        fit.max_deviation < 3.0 * first.max_deviation
            && first.max_deviation < 3.0 * fit.max_deviation
    );
}

/// Weights: a stray point that weighs nothing changes nothing, and one that weighs much is met.
#[test]
fn weights_say_which_points_count() {
    let line = |k: i32| Point3::new(f64::from(k), 0.0, 0.0);
    let mut points: Vec<Point3> = (0..21).map(line).collect();
    points[10].y = 3.0;
    let by = CurveFitter::new(3).parameterisation(Parameterisation::Uniform);
    let mut weights = vec![1.0; 21];
    let pulled = by.clone().weights(&weights).fit(&points, 6).expect("a fit");
    let same = by.fit(&points, 6).expect("a fit");
    assert_eq!(pulled, same);
    assert!(at(&pulled.curve, 0.5).y > 0.2);
    weights[10] = 0.0;
    let straight = by.clone().weights(&weights).fit(&points, 6).expect("a fit");
    assert!(straight.max_deviation < 1e-10);
    assert!(at(&straight.curve, 0.5).y.abs() < 1e-10);
    weights[10] = 1e8;
    let met = by.clone().weights(&weights).fit(&points, 6).expect("a fit");
    assert!((at(&met.curve, 0.5).y - 3.0).abs() < 1e-4);
}

/// Smoothing takes noise out, and lets there be spans without points.
#[test]
fn smoothing_holds_the_control_points() {
    let points: Vec<Point3> = (0..50)
        .map(|k| {
            Point3::new(
                f64::from(k) / 49.0,
                if k % 2 == 0 { 0.01 } else { -0.01 },
                0.0,
            )
        })
        .collect();
    let bend = |smoothing: f64| {
        let by = CurveFitter::new(3)
            .parameterisation(Parameterisation::Uniform)
            .smoothing(smoothing);
        let fit = by.fit(&points, 30).expect("a fit");
        fit.curve
            .control_points
            .windows(3)
            .map(|w| (w[0] - w[1] * 2.0 + w[2]).length_squared())
            .sum::<f64>()
    };
    assert!(
        bend(10.0) < 0.01 * bend(0.0),
        "{} {}",
        bend(10.0),
        bend(0.0)
    );
    // Closed, it draws the loop together and leaves it round.
    let circle: Vec<Point3> = loop_points(40)
        .iter()
        .map(|p| Point3::new(p.x / 3.0, p.y / 2.0, 0.0))
        .collect();
    let fit = CurveFitter::new(3)
        .closed()
        .smoothing(0.5)
        .fit(&circle, 10)
        .expect("a loop");
    let radii: Vec<f64> = (0..100)
        .map(|k| at(&fit.curve, f64::from(k) / 100.0).length())
        .collect();
    let (lo, hi) = radii.iter().fold((f64::INFINITY, 0.0_f64), |(lo, hi), r| {
        (lo.min(*r), hi.max(*r))
    });
    assert!(hi < 1.0 && lo > 0.9 * hi, "{lo} {hi}");
}

/// Knots go where the curve bends: a long straight with one sharp bend needs few, all near it.
#[test]
fn knots_go_where_they_are_needed() {
    let points: Vec<Point3> = (0..400)
        .map(|k| f64::from(k) / 399.0 * 2.0 - 1.0)
        .map(|x| Point3::new(x, 0.3 * (40.0 * (x - 0.4)).tanh(), 0.0))
        .collect();
    let by = CurveFitter::new(3);
    let fit = by.fit_within(&points, 1e-3, 100).expect("a fit");
    assert!(fit.max_deviation <= 1e-3);
    for &p in points.iter().step_by(7) {
        assert!(distance(&fit.curve, p) <= 1e-3 + 1e-9);
    }
    let count = fit.curve.control_points.len();
    // As many knots spread evenly do much worse.
    let even = by.fit(&points, count).expect("a fit");
    assert!(
        even.max_deviation > 4.0 * fit.max_deviation,
        "{count}: {} {}",
        even.max_deviation,
        fit.max_deviation
    );
    let inner = &fit.curve.knots[1..fit.curve.knots.len() - 1];
    let near = inner
        .iter()
        .filter(|t| (at(&fit.curve, **t).x - 0.4).abs() < 0.25)
        .count();
    assert!(near * 3 > inner.len() * 2, "{near} of {}", inner.len());

    let square: Vec<Point3> = (0..200)
        .map(|k| f64::from(k) / 50.0)
        .map(|s| match s as u32 {
            0 => Point3::new(s, 0.0, 0.0),
            1 => Point3::new(1.0, s - 1.0, 0.0),
            2 => Point3::new(3.0 - s, 1.0, 0.0),
            _ => Point3::new(0.0, 4.0 - s, 0.0),
        })
        .collect();
    let fit = by
        .clone()
        .closed()
        .fit_within(&square, 5e-3, 150)
        .expect("a loop");
    assert!(square
        .iter()
        .step_by(3)
        .all(|p| distance(&fit.curve, *p) <= 5e-3 + 1e-9));
    assert_eq!(
        by.fit_within(&points, 1e-3, 8),
        Err(GeomError::BudgetExceeded {
            resource: "control points"
        })
    );
}

fn unit(state: &mut u64) -> f64 {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*state >> 40) as f64 / 16_777_216.0
}

fn bent(u: f64, v: f64) -> Point3 {
    Point3::new(4.0 * u, 2.0 * v + 0.3 * u * u, u * u * u - v * v + u * v)
}

const NET: SurfaceFitOptions = SurfaceFitOptions {
    u_degree: 3,
    v_degree: 2,
    u_control_count: 6,
    v_control_count: 5,
    parameterisation: Parameterisation::Uniform,
};

/// Points at random on a surface that a net can carry give it back.
#[test]
fn points_in_no_order_give_the_surface_back() {
    let mut state = 150;
    let places: Vec<Point2> = (0..300)
        .map(|_| Point2::new(unit(&mut state), unit(&mut state)))
        .collect();
    let points: Vec<Point3> = places.iter().map(|p| bent(p.x, p.y)).collect();
    let fit =
        fit_surface_scattered(&points, &places, &NET, &ScatteredFit::default()).expect("a surface");
    assert!(fit.max_deviation < 1e-10, "{}", fit.max_deviation);
    for k in 0..=10 {
        for j in 0..=10 {
            let (u, v) = (f64::from(k) / 10.0, f64::from(j) / 10.0);
            let found = bspline_jet(&fit.surface, u, v).expect("a place").point;
            assert!(found.distance(bent(u, v)) < 1e-9);
        }
    }
    // One stray point: counted it bends the surface, weighing nothing it does not.
    let mut stray = points.clone();
    stray[7].z += 5.0;
    let mut held = ScatteredFit::default();
    assert!(
        fit_surface_scattered(&stray, &places, &NET, &held)
            .expect("a surface")
            .max_deviation
            > 1.0
    );
    held.weights = vec![1.0; 300];
    held.weights[7] = 0.0;
    assert!(
        fit_surface_scattered(&stray, &places, &NET, &held)
            .expect("a surface")
            .max_deviation
            < 1e-10
    );
}

/// Over a full grid it is the surface found by rows and columns, whatever the grid's sides.
#[test]
fn a_grid_gives_the_same_surface_either_way() {
    let mut state = 151;
    for (rows, columns) in [(9, 9), (7, 12), (14, 6)] {
        let grid: Vec<Vec<Point3>> = (0..rows)
            .map(|i| {
                (0..columns)
                    .map(|j| {
                        bent(
                            i as f64 / (rows - 1) as f64,
                            j as f64 / (columns - 1) as f64,
                        ) + Vec3::splat(0.1 * unit(&mut state))
                    })
                    .collect()
            })
            .collect();
        let places: Vec<Point2> = (0..rows)
            .flat_map(|i| {
                (0..columns).map(move |j| {
                    Point2::new(
                        i as f64 / (rows - 1) as f64,
                        j as f64 / (columns - 1) as f64,
                    )
                })
            })
            .collect();
        let by_rows = fit_surface_grid(&grid, &NET).expect("a surface");
        let at_once =
            fit_surface_scattered(&grid.concat(), &places, &NET, &ScatteredFit::default())
                .expect("a surface");
        for (a, b) in by_rows
            .surface
            .control_points
            .concat()
            .iter()
            .zip(at_once.surface.control_points.concat())
        {
            assert!(a.distance(b) < 1e-8, "{rows} x {columns}: {a} {b}");
        }
        assert!((by_rows.rms_deviation - at_once.rms_deviation).abs() < 1e-9);
    }
}

/// A grid whose rows and columns are spaced unevenly, each in its own way: by chord lengths each point
/// gets its own place back.
#[test]
fn a_grid_takes_its_parameters_from_its_own_ways() {
    let us = [0.0, 0.05, 0.1, 0.2, 0.5, 0.9, 1.0];
    let vs = [0.0, 0.3, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0];
    let grid: Vec<Vec<Point3>> = us
        .iter()
        .map(|u| {
            vs.iter()
                .map(|v| Point3::new(4.0 * u, 2.0 * v, 0.0))
                .collect()
        })
        .collect();
    let options = SurfaceFitOptions {
        u_control_count: 4,
        v_control_count: 4,
        parameterisation: Parameterisation::ChordLength,
        ..NET
    };
    let fit = fit_surface_grid(&grid, &options).expect("a surface");
    assert!(fit.max_deviation < 1e-10, "{}", fit.max_deviation);
    let middle = bspline_jet(&fit.surface, 0.5, 0.75).expect("a place").point;
    assert!(
        middle.distance(Point3::new(2.0, 1.5, 0.0)) < 1e-10,
        "{middle}"
    );
}

/// With a hole in the points smoothing carries the surface over it; without, there is no answer.
#[test]
fn smoothing_carries_a_surface_over_a_hole() {
    let mut state = 152;
    let places: Vec<Point2> = (0..900)
        .map(|_| Point2::new(unit(&mut state), unit(&mut state)))
        .filter(|p| (p.x - 0.5).abs().max((p.y - 0.5).abs()) > 0.35)
        .collect();
    let points: Vec<Point3> = places
        .iter()
        .map(|p| Point3::new(4.0 * p.x, 2.0 * p.y, p.x - p.y))
        .collect();
    let options = SurfaceFitOptions {
        u_control_count: 20,
        v_control_count: 20,
        ..NET
    };
    let none = fit_surface_scattered(&points, &places, &options, &ScatteredFit::default());
    assert!(matches!(none, Err(GeomError::Degenerate(_))));
    let held = ScatteredFit {
        smoothing: 1e-6,
        weights: Vec::new(),
    };
    let fit = fit_surface_scattered(&points, &places, &options, &held).expect("a surface");
    let middle = bspline_jet(&fit.surface, 0.5, 0.5).expect("a place").point;
    assert!(
        fit.max_deviation < 0.01 && middle.z.abs() < 0.05,
        "{} {middle}",
        fit.max_deviation
    );
}

#[test]
fn what_cannot_be_fitted_is_refused() {
    let points = loop_points(20);
    let by = CurveFitter::new(3);
    let mut broken = points.clone();
    broken[3].y = f64::NAN;
    let mut twice = points.clone();
    twice[4] = twice[3];
    let mut few = vec![0.0; 20];
    few[..5].fill(1.0);
    for refused in [
        by.fit(&points, 3),
        by.fit(&points, 21),
        by.fit(&broken, 6),
        by.fit(&points[..1], 4),
        CurveFitter::new(0).fit(&points, 6),
        by.clone().smoothing(-1.0).fit(&points, 6),
        by.clone().weights(&[1.0; 19]).fit(&points, 6),
        by.clone().weights(&[-1.0; 20]).fit(&points, 6),
        by.clone().weights(&few).fit(&points, 6),
        by.clone().closed().through_ends().fit(&points, 6),
        by.fit_within(&points, f64::NAN, 10),
    ] {
        assert!(
            matches!(refused, Err(GeomError::InvalidInput(_))),
            "{refused:?}"
        );
    }
    assert!(matches!(by.fit(&twice, 6), Err(GeomError::Degenerate(_))));

    let places: Vec<Point2> = points
        .iter()
        .map(|p| Point2::new(p.x / 6.0 + 0.5, p.y / 4.0 + 0.5))
        .collect();
    let free = ScatteredFit::default();
    let refused =
        |points: &[Point3], places: &[Point2], options: &SurfaceFitOptions, held: &ScatteredFit| {
            assert!(matches!(
                fit_surface_scattered(points, places, options, held),
                Err(GeomError::InvalidInput(_))
            ));
        };
    refused(&points, &places[1..], &NET, &free);
    refused(&broken, &places, &NET, &free);
    let mut out = places.clone();
    out[2].x = 1.5;
    refused(&points, &out, &NET, &free);
    refused(
        &points,
        &places,
        &SurfaceFitOptions {
            v_control_count: 2,
            ..NET
        },
        &free,
    );
    refused(
        &points,
        &places,
        &NET,
        &ScatteredFit {
            smoothing: f64::NAN,
            ..free.clone()
        },
    );
    refused(
        &points,
        &places,
        &NET,
        &ScatteredFit {
            weights: vec![1.0],
            ..free.clone()
        },
    );
}
