//! Contours of B-spline surfaces (#569) against a dense scan of the normal the
//! evaluator gives: every point of a contour looks along the surface, and on
//! lines across the domain the contours cross as often as the sign changes.

use axiolid_core::{Point2, Point3, Vec3};
use axiolid_curve::{BSplineSurface, Curve3, KnotSpec};
use axiolid_evaluate::bound::chord_bound3;
use axiolid_nurbs::{surface_contours, ExactIntersectionRefusal, Viewer};

/// Clamped, over `[0, 4] x [0, 4]`, with even inner knots.
fn sheet(
    (p, q): (u8, u8),
    (rows, cols): (usize, usize),
    height: impl Fn(f64, f64) -> f64,
    weight: Option<fn(usize, usize) -> f64>,
) -> BSplineSurface {
    let knots = |degree: u8, count: usize| {
        let spans = count - usize::from(degree);
        let at = (0..=spans).map(|k| 4.0 * k as f64 / spans as f64).collect();
        let mut times = vec![1; spans + 1];
        times[0] = u32::from(degree) + 1;
        times[spans] = u32::from(degree) + 1;
        (at, times)
    };
    let (u_knots, u_multiplicities) = knots(p, rows);
    let (v_knots, v_multiplicities) = knots(q, cols);
    let place = |i: usize, n: usize| 4.0 * i as f64 / (n - 1) as f64;
    let net = |of: &dyn Fn(usize, usize) -> Point3| -> Vec<Vec<Point3>> {
        (0..rows)
            .map(|i| (0..cols).map(|j| of(i, j)).collect())
            .collect()
    };
    BSplineSurface {
        u_degree: p.into(),
        v_degree: q.into(),
        control_points: net(&|i, j| {
            let (x, y) = (place(i, rows), place(j, cols));
            Point3::new(x, y, height(x, y))
        }),
        u_knots,
        u_multiplicities,
        v_knots,
        v_multiplicities,
        weights: weight.map(|w| {
            (0..rows)
                .map(|i| (0..cols).map(|j| w(i, j)).collect())
                .collect()
        }),
        u_closed: false,
        v_closed: false,
        knot_spec: KnotSpec::Unspecified,
        self_intersect: None,
    }
}

/// The sine of the angle between the sight and the surface, signed.
fn lean(b: &BSplineSurface, viewer: Viewer, u: f64, v: f64) -> f64 {
    let jet = b.jet(u, v).unwrap();
    let toward = match viewer {
        Viewer::Direction(d) => d.normalize(),
        Viewer::Eye(e) => (e - jet.point).normalize(),
    };
    jet.u.cross(jet.v).normalize().dot(toward)
}

fn viewers() -> Vec<Viewer> {
    vec![
        Viewer::Direction(Vec3::new(1.0, 0.3, 0.4)),
        Viewer::Direction(Vec3::new(-0.2, 1.0, 0.1)),
        Viewer::Direction(Vec3::new(0.7, -0.6, 0.0)),
        Viewer::Eye(Point3::new(9.0, 3.0, 2.0)),
        Viewer::Eye(Point3::new(1.7, 2.1, 1.3)),
        Viewer::Eye(Point3::new(-3.0, -2.0, -1.0)),
    ]
}

#[test]
fn contours_are_where_the_sight_grazes_and_none_is_missing() {
    let bumps = |x: f64, y: f64| (1.7 * x).sin() * (1.3 * y).cos() + 0.1 * x * y;
    let dome = |x: f64, y: f64| 3.0 - 0.6 * ((x - 2.0).powi(2) + (y - 2.0).powi(2));
    let bell = |x: f64, y: f64| 2.0 * (-1.5 * ((x - 2.1).powi(2) + (y - 1.9).powi(2))).exp();
    let uneven = |i: usize, j: usize| 1.0 + 0.3 * ((i + 2 * j) % 3) as f64;
    let mut askew = sheet((3, 2), (8, 7), bumps, None);
    askew.u_knots = vec![0.0, 0.3, 1.9, 2.2, 3.5, 4.0];
    askew.v_knots = vec![0.0, 1.7, 2.1, 2.3, 3.9, 4.0];
    let sheets = [
        ("bumps with uneven knots", askew),
        ("bumps", sheet((3, 3), (8, 9), bumps, None)),
        ("bell", sheet((3, 3), (10, 10), bell, None)),
        ("quadratic bumps", sheet((2, 3), (7, 7), bumps, None)),
        ("weighted bumps", sheet((2, 2), (7, 6), bumps, Some(uneven))),
        ("dome", sheet((3, 2), (5, 5), dome, None)),
        ("weighted dome", sheet((2, 3), (5, 6), dome, Some(uneven))),
        (
            "vault",
            sheet((3, 1), (6, 2), |x, _| (0.8 * x).sin() * 2.0, None),
        ),
    ];
    let (mut found, mut crossings, mut loops) = (0, 0, 0);
    for (name, b) in &sheets {
        for (k, viewer) in viewers().into_iter().enumerate() {
            let what = format!("{name}, viewer {k}");
            let curves =
                surface_contours(b, viewer, None).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            found += curves.len();
            let mut traced = Vec::new();
            for c in &curves {
                let end = c.curve.end();
                let gap = c.point(0.0).unwrap() - c.point(end).unwrap();
                loops += usize::from(gap.length() < 1e-9);
                let mut last: Option<Point2> = None;
                for i in 0..=1500 {
                    let t = end * f64::from(i) / 1500.0;
                    let p = c.curve.point(t).unwrap();
                    let off = lean(b, viewer, p.x, p.y);
                    assert!(off.abs() < 1e-8, "{what}: {p} {off}");
                    if let Some(q) = last {
                        traced.push((q, p));
                    }
                    last = Some(p);
                }
                let whole = Curve3::ImplicitSection(c.clone());
                let (a, b) = (0.31 * end, 0.31 * end + 1e-4);
                assert!(
                    chord_bound3(&whole, a, b).is_some_and(|b| b < 1e-3),
                    "{what}"
                );
            }
            // Lines across the domain, at odd places.
            for i in 0..23 {
                let u = 4.0 * (f64::from(i) + 0.371) / 23.0;
                let mut signs = 0;
                let mut before = lean(b, viewer, u, 0.0);
                for j in 1..=1500 {
                    let now = lean(b, viewer, u, 4.0 * f64::from(j) / 1500.0);
                    signs += usize::from((now < 0.0) != (before < 0.0));
                    before = now;
                }
                let over = traced
                    .iter()
                    .filter(|(p, q)| (p.x < u) != (q.x < u))
                    .count();
                assert_eq!(over, signs, "{what} at u = {u}");
                crossings += signs;
            }
        }
    }
    println!("{found} curves, {loops} closed, {crossings} crossings");
    assert!(found > 60 && loops > 2 && crossings > 500);
}

#[test]
fn a_window_keeps_its_part() {
    let b = sheet(
        (3, 3),
        (8, 9),
        |x, y| (1.7 * x).sin() * (1.3 * y).cos(),
        None,
    );
    let viewer = viewers()[0];
    let (lo, hi) = (Point2::new(0.5, 0.7), Point2::new(2.2, 3.1));
    let part = surface_contours(&b, viewer, Some((lo, hi))).unwrap();
    assert!(!part.is_empty());
    for c in &part {
        for i in 0..=200 {
            let p = c.curve.point(c.curve.end() * f64::from(i) / 200.0).unwrap();
            assert!(p.cmpge(lo - 1e-9).all() && p.cmple(hi + 1e-9).all(), "{p}");
        }
    }
}

#[test]
fn a_flat_sheet_has_no_contour() {
    let flat = sheet((3, 2), (6, 5), |x, y| 0.2 * x - 0.1 * y, None);
    let normal = Vec3::new(-0.2, 0.1, 1.0);
    for viewer in [
        Viewer::Direction(Vec3::X),
        // Edge-on, from far and from a point of its plane.
        Viewer::Direction(normal.cross(Vec3::X)),
        Viewer::Eye(Point3::new(9.0, 8.0, 1.0)),
        Viewer::Eye(Point3::new(9.0, 8.0, 5.0)),
    ] {
        assert_eq!(
            surface_contours(&flat, viewer, None),
            Ok(Vec::new()),
            "{viewer:?}"
        );
    }
}

#[test]
fn a_crease_is_refused() {
    let mut roof = sheet((1, 1), (3, 2), |x, _| 2.0 - (x - 2.0).abs(), None);
    let viewer = Viewer::Direction(Vec3::X);
    let refused = Err(ExactIntersectionRefusal::UnsupportedPair);
    assert_eq!(surface_contours(&roof, viewer, None), refused);
    // Straight on over the ridge it is no crease.
    roof.control_points[1].iter_mut().for_each(|p| p.z = 0.0);
    assert_eq!(surface_contours(&roof, viewer, None), Ok(Vec::new()));
}
