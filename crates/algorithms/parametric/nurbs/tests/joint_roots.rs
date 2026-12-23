//! Roots where a curve has a corner or a surface a crease (#209).
//!
//! The scenes are piecewise linear, a folded strip and polylines on a coarse grid, so where they
//! meet is known from their segments and planes alone, in rational arithmetic that `f64` does
//! exactly. They are written with their joints as single knots, and as a composite profile
//! writes them: the point twice, at a knot of the degree and one more.

use axiolid_contracts::GeomError;
use axiolid_core::Point3;
use axiolid_curve::{BSplineCurve3, KnotSpec};
use axiolid_nurbs::{
    intersect_curve_surface_certified, CertifiedCurveSurfaceIntersection3,
    CertifiedCurveSurfaceIntersectionOptions, TransverseCurveSurfaceIntersection3,
};
use axiolid_surface::BSplineSurface;

/// A polyline, one parameter per segment; its inner points `twice` or once.
fn polyline(points: &[Point3], twice: bool) -> BSplineCurve3 {
    let last = points.len() - 1;
    let mut control_points = Vec::new();
    let mut multiplicities = Vec::new();
    for (k, &p) in points.iter().enumerate() {
        let inner = k > 0 && k < last;
        let times = if inner && twice { 2 } else { 1 };
        control_points.extend(std::iter::repeat_n(p, times));
        multiplicities.push(if inner { times as u32 } else { 2 });
    }
    BSplineCurve3 {
        degree: 1,
        control_points,
        knots: (0..points.len()).map(|k| k as f64).collect(),
        multiplicities,
        weights: None,
        knot_spec: KnotSpec::Unspecified,
        closed: false,
        self_intersect: None,
    }
}

/// A strip from `y = -2` to `2` over the profile points `(x, z)`, folded along its creases.
fn folded(profile: &[(f64, f64)], twice: bool) -> BSplineSurface {
    let points: Vec<Point3> = profile
        .iter()
        .map(|&(x, z)| Point3::new(x, 0.0, z))
        .collect();
    let along = polyline(&points, twice);
    let row = |p: &Point3| vec![Point3::new(p.x, -2.0, p.z), Point3::new(p.x, 2.0, p.z)];
    BSplineSurface {
        u_degree: 1,
        v_degree: 1,
        control_points: along.control_points.iter().map(row).collect(),
        u_knots: along.knots,
        u_multiplicities: along.multiplicities,
        v_knots: vec![0.0, 1.0],
        v_multiplicities: vec![2, 2],
        weights: None,
        u_closed: false,
        v_closed: false,
        knot_spec: KnotSpec::Unspecified,
        self_intersect: None,
    }
}

const TOLERANCE: f64 = 1e-9;

fn solve(
    curve: &BSplineCurve3,
    surface: &BSplineSurface,
) -> Result<CertifiedCurveSurfaceIntersection3, GeomError> {
    let options = CertifiedCurveSurfaceIntersectionOptions::new(TOLERANCE, 100_000, 64).unwrap();
    intersect_curve_surface_certified(curve, surface, options)
}

fn complete(
    curve: &BSplineCurve3,
    surface: &BSplineSurface,
) -> Vec<TransverseCurveSurfaceIntersection3> {
    match solve(curve, surface).expect("valid input") {
        CertifiedCurveSurfaceIntersection3::Complete { intersections, .. } => intersections,
        other => panic!("{other:?}"),
    }
}

const ROOF: [(f64, f64); 3] = [(-1.0, 0.0), (0.0, 1.0), (1.0, 0.0)];

#[test]
fn a_corner_on_a_smooth_stretch_is_one_root() {
    // Up through the left slope at (-0.5, 0.25, 0.5), where the curve bends.
    let through = Point3::new(-0.5, 0.25, 0.5);
    let points = [
        Point3::new(-0.75, 0.0, -1.0),
        through,
        Point3::new(-0.25, 0.75, 2.0),
    ];
    for twice in [false, true] {
        let roots = complete(&polyline(&points, twice), &folded(&ROOF, twice));
        assert_eq!(roots.len(), 1, "{roots:?}");
        let root = &roots[0];
        assert!(root.curve_parameter.start < 1.0 && root.curve_parameter.end > 1.0);
        assert!(root.curve_parameter.end - root.curve_parameter.start <= TOLERANCE);
        assert!(root.point.distance(through) <= 1e-8, "{:?}", root.point);
        assert!(root.residual_upper_bound < 1e-7);
        assert!(root.jacobian_determinant_lower_bound > 0.0);
    }
}

#[test]
fn a_line_over_a_crease_is_one_root() {
    let line = [Point3::new(0.0, 0.5, -1.0), Point3::new(0.0, 0.5, 2.0)];
    for twice in [false, true] {
        let roots = complete(&polyline(&line, twice), &folded(&ROOF, twice));
        assert_eq!(roots.len(), 1, "{roots:?}");
        let u = roots[0].surface_u_parameter;
        assert!(u.start < 1.0 && u.end > 1.0, "{u:?}");
        assert!(roots[0].point.distance(Point3::new(0.0, 0.5, 1.0)) <= 1e-8);
    }
}

#[test]
fn a_corner_on_a_crease_is_one_root() {
    let ridge = Point3::new(0.0, 0.5, 1.0);
    let points = [
        Point3::new(0.125, 0.0, -1.0),
        ridge,
        Point3::new(-0.25, 0.75, 3.0),
    ];
    for twice in [false, true] {
        let roots = complete(&polyline(&points, twice), &folded(&ROOF, twice));
        assert_eq!(roots.len(), 1, "{roots:?}");
        assert!(roots[0].point.distance(ridge) <= 1e-8);
    }
}

#[test]
fn a_crease_only_touched_is_left_unresolved() {
    // Level over the ridge, and a corner that comes down to it and goes up again.
    let level = [Point3::new(-1.0, 0.5, 1.0), Point3::new(1.0, 0.5, 1.0)];
    let dip = [
        Point3::new(-0.25, 0.0, 2.0),
        Point3::new(0.0, 0.5, 1.0),
        Point3::new(0.25, 1.0, 2.0),
    ];
    for points in [&level[..], &dip[..]] {
        let result = solve(&polyline(points, true), &folded(&ROOF, true)).unwrap();
        assert!(
            matches!(result, CertifiedCurveSurfaceIntersection3::Unresolved { ref intersections, .. } if intersections.is_empty()),
            "{result:?}"
        );
    }
}

#[test]
fn pieces_that_do_not_meet_are_refused_by_name() {
    let line = [Point3::new(0.0, 0.5, -1.0), Point3::new(0.0, 0.5, 2.0)];
    let mut gap = polyline(&[line[0], Point3::ZERO, line[1]], true);
    gap.control_points[2].x += 1e-12;
    let refused = |r: Result<CertifiedCurveSurfaceIntersection3, GeomError>| match r {
        Err(GeomError::InvalidInput(text)) => text,
        other => panic!("{other:?}"),
    };
    assert!(refused(solve(&gap, &folded(&ROOF, true))).contains("a curve without gaps"));
    // The points of a crease meet, and with other weights on one side its lines do not.
    let mut torn = folded(&ROOF, true);
    torn.weights = Some(vec![
        vec![1.0, 1.0],
        vec![1.0, 1.0],
        vec![1.0, 2.0],
        vec![1.0, 1.0],
    ]);
    let line = polyline(&line, true);
    assert!(refused(solve(&line, &torn)).contains("a surface without gaps"));
    // Weights in proportion are one line.
    torn.weights = Some(vec![
        vec![1.0, 1.0],
        vec![1.0, 3.0],
        vec![2.0, 6.0],
        vec![1.0, 1.0],
    ]);
    assert_eq!(complete(&line, &torn).len(), 1);
}

struct Lcg(u64);

impl Lcg {
    fn grid(&mut self, low: i64, high: i64, by: f64) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let n = ((self.0 >> 33) % (high - low + 1) as u64) as i64 + low;
        n as f64 * by
    }
}

/// Polylines against folded strips on a grid coarse enough that they meet at corners and creases
/// often. How far a point lies above the strip is linear on each segment between the creases, so
/// the crossings are its changes of sign.
#[test]
fn every_crossing_of_a_folded_strip_is_found_once() {
    let mut rng = Lcg(0x209);
    let (mut decided, mut unresolved, mut roots, mut at_joints) = (0, 0, 0, 0);
    for case in 0..400 {
        let folds = 3 + (case % 3);
        let profile: Vec<(f64, f64)> = (0..folds)
            .map(|k| (2.0 * k as f64 - folds as f64, rng.grid(-2, 2, 0.5)))
            .collect();
        let height = |x: f64| {
            let k = profile.windows(2).find(|w| w[0].0 <= x && x <= w[1].0);
            let [a, b] = k.expect("over the strip") else {
                unreachable!()
            };
            a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
        };
        let reach = folds as i64 * 2 - 3;
        let points: Vec<Point3> = (0..2 + case % 4)
            .map(|_| {
                Point3::new(
                    rng.grid(1, 2 * reach, 0.5) + profile[0].0,
                    rng.grid(-2, 2, 0.25),
                    rng.grid(-4, 4, 0.5),
                )
            })
            .collect();
        if points.windows(2).any(|w| w[0] == w[1]) {
            continue;
        }
        // The signs of the heights along the polyline, at its points and over the creases.
        let mut signs: Vec<(f64, f64)> = Vec::new();
        for (k, w) in points.windows(2).enumerate() {
            let mut stops = vec![0.0, 1.0];
            for &(x, _) in &profile {
                let s = (x - w[0].x) / (w[1].x - w[0].x);
                if s > 0.0 && s < 1.0 {
                    stops.push(s);
                }
            }
            stops.sort_by(f64::total_cmp);
            for s in stops {
                let p = w[0] + (w[1] - w[0]) * s;
                signs.push((k as f64 + s, p.z - height(p.x)));
            }
        }
        signs.dedup_by(|a, b| a.0 == b.0);
        let near = |h: f64| h.abs() < 1e-12;
        // One that starts, ends, runs or turns back on the strip has no transverse root there.
        let ends = near(signs[0].1) || near(signs[signs.len() - 1].1);
        let touches = signs
            .windows(3)
            .any(|w| near(w[1].1) && w[0].1 * w[2].1 >= -1e-12);
        let runs = signs.windows(2).any(|w| near(w[0].1) && near(w[1].1));
        if ends || touches || runs {
            continue;
        }
        let mut wanted: Vec<f64> = Vec::new();
        for w in signs.windows(2) {
            if near(w[1].1) {
                wanted.push(w[1].0);
            } else if !near(w[0].1) && w[0].1 * w[1].1 < 0.0 {
                wanted.push(w[0].0 + (w[1].0 - w[0].0) * w[0].1 / (w[0].1 - w[1].1));
            }
        }
        let twice = case % 2 == 0;
        let result = solve(&polyline(&points, twice), &folded(&profile, twice)).unwrap();
        let mut found = match result {
            CertifiedCurveSurfaceIntersection3::Complete { intersections, .. } => intersections,
            // Where the directions on two sides are far apart some mix of them runs along the
            // strip, and the root is left as a candidate, not dropped.
            CertifiedCurveSurfaceIntersection3::Unresolved {
                intersections,
                candidate_boxes,
                ..
            } => {
                let holds = |t: f64| {
                    let near = |c: f64, d: f64| c - 1e-6 <= t && t <= d + 1e-6;
                    let found = intersections.iter().map(|r| r.curve_parameter);
                    let left = candidate_boxes.iter().map(|b| b.curve);
                    found.chain(left).any(|r| near(r.start, r.end))
                };
                assert!(wanted.iter().all(|&t| holds(t)), "{points:?} {profile:?}");
                assert!(
                    intersections.len() < wanted.len(),
                    "{points:?} {profile:?}: {wanted:?} {:?} {candidate_boxes:?}",
                    intersections
                        .iter()
                        .map(|r| (r.curve_parameter, r.surface_u_parameter))
                        .collect::<Vec<_>>()
                );
                unresolved += 1;
                continue;
            }
            other => panic!("{other:?}"),
        };
        found.sort_by(|a, b| a.curve_parameter.start.total_cmp(&b.curve_parameter.start));
        assert_eq!(
            found.len(),
            wanted.len(),
            "{points:?} {profile:?}: {found:?}"
        );
        for (root, t) in found.iter().zip(&wanted) {
            let range = root.curve_parameter;
            assert!(
                range.start - 1e-12 <= *t && *t <= range.end + 1e-12,
                "{range:?} {t}"
            );
        }
        decided += 1;
        roots += wanted.len();
        at_joints += signs.iter().filter(|s| near(s.1)).count();
    }
    println!("{decided} decided, {unresolved} not, {roots} roots, {at_joints} at joints");
    assert!(
        decided > 100 && at_joints > 20,
        "{decided} {roots} {at_joints}"
    );
}
