//! Knot removal and degree change in homogeneous coordinates, and on curves
//! whose ends are not clamped (#202).
//!
//! The oracle is evaluation of the curve operated on.

use axiolid_contracts::GeomError;
use axiolid_core::{Point2, Point3, Scalar};
use axiolid_curve::{BSplineCurve, BSplineCurve2, BSplineCurve3, KnotSpec};
use axiolid_evaluate::curve::{bspline_jet2, bspline_jet3};
use axiolid_nurbs::{
    bezier_segments2, bezier_segments3, elevate_degree2, elevate_degree3, insert_knot2,
    insert_knot3, reduce_degree2, reduce_degree3, remove_knot2, remove_knot3,
};

fn curve<P>(
    degree: u16,
    control_points: Vec<P>,
    knots: &[(Scalar, u32)],
    weights: Option<Vec<Scalar>>,
) -> BSplineCurve<P> {
    BSplineCurve {
        degree,
        control_points,
        knots: knots.iter().map(|k| k.0).collect(),
        multiplicities: knots.iter().map(|k| k.1).collect(),
        weights,
        knot_spec: KnotSpec::Unspecified,
        closed: false,
        self_intersect: None,
    }
}

const SPATIAL: [Point3; 6] = [
    Point3::new(0.0, 0.0, 1.0),
    Point3::new(1.0, 3.0, -1.0),
    Point3::new(3.0, -2.0, 0.5),
    Point3::new(4.0, 1.0, 2.0),
    Point3::new(6.0, 0.0, -2.0),
    Point3::new(7.0, 2.0, 1.0),
];
const UNEVEN: [Scalar; 6] = [1.0, 0.4, 3.0, 0.7, 2.0, 1.5];

/// A rational cubic with two interior knots, one of them smooth to one order less.
fn rational() -> BSplineCurve3 {
    curve(
        3,
        SPATIAL.to_vec(),
        &[(0.0, 4), (0.3, 1), (0.6, 1), (1.0, 4)],
        Some(UNEVEN.to_vec()),
    )
}

fn flat(c: &BSplineCurve3) -> BSplineCurve2 {
    let points = c.control_points.iter().map(|p| Point2::new(p.x, p.y));
    let knots: Vec<_> = c
        .knots
        .iter()
        .copied()
        .zip(c.multiplicities.iter().copied())
        .collect();
    curve(c.degree, points.collect(), &knots, c.weights.clone())
}

/// The largest distance between two curves at one parameter, over `lo..=hi`.
fn gap3(a: &BSplineCurve3, b: &BSplineCurve3, lo: Scalar, hi: Scalar) -> Scalar {
    (0..=600)
        .map(|k| lo + (hi - lo) * Scalar::from(k) / 600.0)
        .map(|t| {
            let [p, q] = [a, b].map(|c| bspline_jet3(c, t).unwrap().point);
            p.distance(q)
        })
        .fold(0.0, Scalar::max)
}

fn gap2(a: &BSplineCurve2, b: &BSplineCurve2, lo: Scalar, hi: Scalar) -> Scalar {
    (0..=600)
        .map(|k| lo + (hi - lo) * Scalar::from(k) / 600.0)
        .map(|t| {
            let [p, q] = [a, b].map(|c| bspline_jet2(c, t).unwrap().point);
            p.distance(q)
        })
        .fold(0.0, Scalar::max)
}

#[test]
fn a_knot_inserted_into_a_rational_curve_comes_out_again() {
    let original = rational();
    let back = remove_knot3(&insert_knot3(&original, 0.45).unwrap(), 0.45, 1e-9).unwrap();
    assert!(back.deviation_upper_bound < 1e-13);
    assert_eq!(back.curve.knots, original.knots);
    for (a, b) in back
        .curve
        .control_points
        .iter()
        .zip(&original.control_points)
    {
        assert!(a.distance(*b) < 1e-13);
    }
    for (a, b) in back.curve.weights.unwrap().iter().zip(UNEVEN) {
        assert!((a - b).abs() < 1e-13);
    }

    let original = flat(&original);
    let twice = insert_knot2(&insert_knot2(&original, 0.6).unwrap(), 0.6).unwrap();
    let once = remove_knot2(&twice, 0.6, 1e-9).unwrap().curve;
    assert_eq!(once.multiplicities, vec![4, 1, 2, 4]);
    let back = remove_knot2(&once, 0.6, 1e-9).unwrap().curve;
    assert_eq!(back.multiplicities, vec![4, 1, 1, 4]);
    assert!(gap2(&original, &back, 0.0, 1.0) < 1e-13);
}

#[test]
fn a_knot_that_carries_a_rational_shape_is_refused_and_its_bound_covers_it() {
    let original = rational();
    assert!(matches!(
        remove_knot3(&original, 0.3, 1e-6),
        Err(GeomError::Degenerate(_))
    ));
    let loose = remove_knot3(&original, 0.6, 1e3).unwrap();
    let measured = gap3(&original, &loose.curve, 0.0, 1.0);
    assert!(
        measured > 0.01 && measured <= loose.deviation_upper_bound,
        "{measured} {}",
        loose.deviation_upper_bound
    );
}

/// A shape held by the weights alone: the points lie as they would without the knot.
#[test]
fn a_knot_that_carries_only_a_weight_is_refused() {
    let mut original = rational();
    original.weights = Some(vec![1.0; 6]);
    let mut knotted = insert_knot3(&original, 0.45).unwrap();
    assert!(remove_knot3(&knotted, 0.45, 1e-9).is_ok());
    knotted.weights.as_mut().unwrap()[3] = 1.2;
    let error = remove_knot3(&knotted, 0.45, 1e-9).unwrap_err();
    assert!(matches!(error, GeomError::Degenerate(_)), "{error}");
}

/// Without the knot the middle weight would be `(w - 0.5) / 0.5`, zero or less for a light point.
#[test]
fn a_removal_or_reduction_to_no_weight_is_refused_at_any_tolerance() {
    let light = |w: Scalar| {
        curve(
            2,
            SPATIAL[..4].to_vec(),
            &[(0.0, 3), (0.5, 1), (1.0, 3)],
            Some(vec![1.0, w, w, 1.0]),
        )
    };
    assert!(remove_knot3(&light(0.6), 0.5, 1e6).is_ok());
    for w in [0.5, 0.3] {
        let error = remove_knot3(&light(w), 0.5, 1e6).unwrap_err();
        assert!(matches!(error, GeomError::Degenerate(_)), "{error}");
    }
    let cubic = curve(
        3,
        SPATIAL[..4].to_vec(),
        &[(0.0, 4), (1.0, 4)],
        Some(vec![3.0, 0.1, 0.1, 3.0]),
    );
    let error = reduce_degree3(&cubic, 1e6).unwrap_err();
    assert!(matches!(error, GeomError::Degenerate(_)), "{error}");
}

#[test]
fn a_rational_curve_raised_a_degree_comes_down_again() {
    let original = rational();
    let raised = elevate_degree3(&original).unwrap();
    assert!(gap3(&original, &raised, 0.0, 1.0) < 1e-13);
    let back = reduce_degree3(&raised, 1e-9).unwrap();
    assert_eq!(back.curve.degree, 3);
    assert!(back.curve.weights.is_some());
    assert!(back.deviation_upper_bound < 1e-12);
    assert!(gap3(&original, &back.curve, 0.0, 1.0) < 1e-12);

    let original = flat(&original);
    let back = reduce_degree2(&elevate_degree2(&original).unwrap(), 1e-9).unwrap();
    assert!(gap2(&original, &back.curve, 0.0, 1.0) < 1e-12);

    // The cubic needs its degree, and what it loses for one less is covered.
    let mut original = rational();
    original.weights = Some(vec![1.0, 1.1, 0.9, 1.2, 0.8, 1.0]);
    assert!(matches!(
        reduce_degree3(&original, 1e-6),
        Err(GeomError::Degenerate(_))
    ));
    let loose = reduce_degree3(&original, 1e3).unwrap();
    let measured = gap3(&original, &loose.curve, 0.0, 1.0);
    assert!(
        measured > 0.01 && measured <= loose.deviation_upper_bound,
        "{measured} {}",
        loose.deviation_upper_bound
    );
}

/// A quarter circle is a rational quadratic; there is no straight line in it.
#[test]
fn a_quarter_circle_raised_and_reduced_is_round() {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let arc = curve(
        2,
        vec![
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
            Point2::new(0.0, 1.0),
        ],
        &[(0.0, 3), (1.0, 3)],
        Some(vec![1.0, half, 1.0]),
    );
    let twice = elevate_degree2(&elevate_degree2(&arc).unwrap()).unwrap();
    let once = reduce_degree2(&twice, 1e-12).unwrap().curve;
    let back = reduce_degree2(&once, 1e-12).unwrap().curve;
    assert_eq!(back.degree, 2);
    for k in 0..=50 {
        let p = bspline_jet2(&back, f64::from(k) / 50.0).unwrap().point;
        assert!((p.length() - 1.0).abs() < 1e-14);
    }
    assert!(reduce_degree2(&arc, 1e-3).is_err());
}

/// A curve on uniform knots, whose ends are not control points.
fn unclamped(degree: u16, weights: bool) -> BSplineCurve3 {
    let knots: Vec<_> = (0..7 + degree).map(|k| (Scalar::from(k), 1)).collect();
    let weights = weights.then(|| UNEVEN.to_vec());
    curve(degree, SPATIAL.to_vec(), &knots, weights)
}

#[test]
fn a_curve_with_ends_not_clamped_keeps_its_shape() {
    for degree in 1..=4_u16 {
        for weights in [false, true] {
            let original = unclamped(degree, weights);
            let (lo, hi) = (Scalar::from(degree), 6.0);
            let raised = elevate_degree3(&original).unwrap();
            assert_eq!((raised.knots[0], *raised.knots.last().unwrap()), (lo, hi));
            assert!(gap3(&original, &raised, lo, hi) < 1e-12, "degree {degree}");
            let back = reduce_degree3(&raised, 1e-9).unwrap().curve;
            assert!(gap3(&original, &back, lo, hi) < 1e-11, "degree {degree}");

            let segments = bezier_segments3(&original).unwrap();
            assert_eq!(segments.len(), usize::from(6 - degree));
            for (k, s) in segments.iter().enumerate() {
                let start = lo + k as Scalar;
                assert_eq!(s.control_points.len(), usize::from(degree) + 1);
                assert_eq!(s.knots, vec![start, start + 1.0]);
                assert_eq!(s.multiplicities, vec![u32::from(degree) + 1; 2]);
                assert!(gap3(&original, s, start, start + 1.0) < 1e-12);
            }
        }
    }
}

/// Ends clamped in part, on one side, or past the domain's end.
#[test]
fn a_curve_clamped_in_part_keeps_its_shape() {
    let layouts: [&[(Scalar, u32)]; 5] = [
        &[(0.0, 4), (1.0, 1), (2.0, 1), (3.0, 2), (4.0, 1), (5.0, 1)],
        &[(0.0, 2), (1.0, 2), (2.0, 1), (3.0, 1), (4.0, 4)],
        &[(0.0, 1), (1.0, 3), (2.0, 1), (3.0, 3), (4.0, 2)],
        &[(0.0, 1), (1.0, 4), (2.0, 1), (3.0, 4)],
        &[(0.0, 3), (1.0, 1), (2.0, 1), (3.0, 2), (4.0, 3)],
    ];
    for (k, layout) in layouts.into_iter().enumerate() {
        let expanded: Vec<_> = layout
            .iter()
            .flat_map(|&(t, m)| core::iter::repeat_n(t, m as usize))
            .collect();
        assert_eq!(
            expanded.len(),
            10 - usize::from(k == 0) + usize::from(k == 0)
        );
        let original = flat(&curve(3, SPATIAL.to_vec(), layout, Some(UNEVEN.to_vec())));
        let (lo, hi) = (expanded[3], expanded[6]);
        let raised = elevate_degree2(&original).unwrap();
        assert!(gap2(&original, &raised, lo, hi) < 1e-12, "layout {k}");
        for s in bezier_segments2(&original).unwrap() {
            assert!(gap2(&original, &s, s.knots[0], s.knots[1]) < 1e-12);
        }
    }
}

/// Only knots strictly inside the domain can go: those before and after it hold up its ends.
#[test]
fn a_knot_outside_the_domain_is_refused() {
    let original = unclamped(3, true);
    let refined = insert_knot3(&original, 4.5).unwrap();
    let back = remove_knot3(&refined, 4.5, 1e-9).unwrap().curve;
    assert_eq!(back.knots, original.knots);
    assert!(gap3(&original, &back, 3.0, 6.0) < 1e-12);
    for k in (0..=3).chain(6..=9) {
        let error = remove_knot3(&original, Scalar::from(k), 1e6).unwrap_err();
        assert!(matches!(error, GeomError::InvalidInput(_)), "{k}: {error}");
    }
    assert!(remove_knot3(&original, 4.0, 1e6).is_ok());
    let error = remove_knot3(&original, 4.25, 1e6).unwrap_err();
    assert!(matches!(error, GeomError::InvalidInput(_)));
    for tolerance in [-1.0, Scalar::NAN, Scalar::INFINITY] {
        assert!(remove_knot3(&refined, 4.5, tolerance).is_err());
        assert!(reduce_degree3(&original, tolerance).is_err());
    }
}

/// A break in the curve: knots of multiplicity `degree + 1`.
#[test]
fn a_broken_curve_is_refused() {
    let broken = curve(2, SPATIAL.to_vec(), &[(0.0, 3), (1.0, 3), (2.0, 3)], None);
    assert!(bspline_jet3(&broken, 0.5).is_ok());
    for error in [
        elevate_degree3(&broken).unwrap_err(),
        reduce_degree3(&broken, 1e6).unwrap_err(),
        bezier_segments3(&broken).unwrap_err(),
        remove_knot3(&broken, 1.0, 1e6).unwrap_err(),
    ] {
        assert!(matches!(error, GeomError::InvalidInput(_)), "{error}");
    }
}
