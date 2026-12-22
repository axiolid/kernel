use axiolid_core::{Point3, Vec3};
use axiolid_measure::{
    closest_point_on_triangle, closest_points_on_segments, closest_points_on_triangles,
    ProximityError,
};

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12,
        "expected {expected}, got {actual}"
    );
}

#[test]
fn parallel_segments_return_deterministic_endpoint_witnesses() {
    let pair = closest_points_on_segments(
        [point(0.0, 0.0, 0.0), point(2.0, 0.0, 0.0)],
        [point(0.0, 3.0, 0.0), point(2.0, 3.0, 0.0)],
    )
    .expect("finite segments");

    assert_eq!(pair.point_a, point(0.0, 0.0, 0.0));
    assert_eq!(pair.point_b, point(0.0, 3.0, 0.0));
    assert_close(pair.distance_squared, 9.0);
}

#[test]
fn zero_length_segment_is_treated_as_a_point() {
    let pair = closest_points_on_segments(
        [point(1.0, 2.0, 3.0), point(1.0, 2.0, 3.0)],
        [point(0.0, 0.0, 3.0), point(4.0, 0.0, 3.0)],
    )
    .expect("finite segments");

    assert_eq!(pair.point_a, point(1.0, 2.0, 3.0));
    assert_eq!(pair.point_b, point(1.0, 0.0, 3.0));
    assert_close(pair.distance_squared, 4.0);
}

#[test]
fn triangle_projection_and_degenerate_input_are_explicit() {
    let triangle = [
        point(0.0, 0.0, 0.0),
        point(2.0, 0.0, 0.0),
        point(0.0, 2.0, 0.0),
    ];
    assert_eq!(
        closest_point_on_triangle(point(0.5, 0.5, 3.0), triangle),
        Ok(point(0.5, 0.5, 0.0))
    );
    assert_eq!(
        closest_point_on_triangle(
            Point3::ZERO,
            [Point3::ZERO, point(1.0, 0.0, 0.0), point(2.0, 0.0, 0.0)],
        ),
        Err(ProximityError::DegenerateTriangle)
    );
}

#[test]
fn intersecting_triangles_have_zero_metric_separation() {
    let horizontal = [
        point(0.0, 0.0, 0.0),
        point(2.0, 0.0, 0.0),
        point(0.0, 2.0, 0.0),
    ];
    let vertical = [
        point(0.5, 0.5, -1.0),
        point(0.5, 0.5, 1.0),
        point(1.5, 0.5, 0.0),
    ];

    let pair = closest_points_on_triangles(horizontal, vertical).expect("valid triangles");
    assert_close(pair.distance_squared, 0.0);
    assert_eq!(pair.point_a, pair.point_b);
}

#[test]
fn non_finite_input_fails_explicitly() {
    assert_eq!(
        closest_points_on_segments(
            [point(f64::NAN, 0.0, 0.0), Point3::ZERO],
            [Point3::ZERO, Point3::X],
        ),
        Err(ProximityError::NonFiniteInput)
    );
}

#[test]
fn separated_triangles_return_symmetric_witnesses() {
    let a = [
        point(0.0, 0.0, 0.0),
        point(2.0, 0.0, 0.0),
        point(0.0, 2.0, 0.0),
    ];
    let b = [
        point(5.0, 0.0, 0.0),
        point(7.0, 0.0, 0.0),
        point(5.0, 2.0, 0.0),
    ];

    let ab = closest_points_on_triangles(a, b).expect("valid triangles");
    let ba = closest_points_on_triangles(b, a).expect("valid triangles");

    assert_close(ab.distance_squared, 9.0);
    assert_close(ab.distance_squared, ba.distance_squared);
    assert_eq!(ab.point_a, ba.point_b);
    assert_eq!(ab.point_b, ba.point_a);
}

/// Flush triangles apart are measured apart, however a turn has rounded their
/// corners off one plane (#517).
#[test]
fn nearly_coplanar_triangles_apart_do_not_cross() {
    let p = Point3::new;
    let a = [
        p(-1.0, -1.75, 0.0),
        p(1.4, 1.450_000_000_000_000_2, 0.0),
        p(1.4, 1.450_000_000_000_000_2, 3.0),
    ];
    let b = [
        p(1.492, 1.506_000_000_000_000_2, 1.0),
        p(1.46, 1.530_000_000_000_000_2, 1.0),
        p(1.819_999_999_999_999_8, 2.01, 1.0),
    ];
    for (a, b) in [(a, b), (b, a)] {
        let found = closest_points_on_triangles(a, b).expect("valid triangles");
        assert!(
            (found.distance_squared.sqrt() - 0.1).abs() < 1e-12,
            "{found:?}"
        );
    }
}

/// Pairs in one turned plane with a known gap, and pairs piercing each other,
/// over many turns: the first measure the gap, the second exactly zero with a
/// witness on both.
#[test]
fn turned_flush_pairs_keep_their_gap_and_piercing_pairs_measure_zero() {
    let mut gaps = 0;
    for step in 0..2000_u32 {
        let k = f64::from(step);
        let x = Vec3::new(
            (0.7 * k).cos(),
            (0.7 * k).sin() * 0.8,
            (0.7 * k).sin() * 0.6,
        );
        let helper = Vec3::new((1.3 * k).sin(), 0.3, (1.3 * k).cos());
        let z = x.cross(helper).normalize();
        let y = z.cross(x);
        let origin = Point3::new(12.5 * (0.1 * k).sin(), -4.0, 3.2);
        let at = |u: f64, v: f64, w: f64| origin + x * u + y * v + z * w;
        let gap = 0.001 * (1.0 + k % 97.0);
        // Both reach v = 0.4 on the sides facing each other.
        let left = [at(-1.3, -0.7, 0.0), at(0.0, 0.4, 0.0), at(-0.9, 1.9, 0.0)];
        let right = [at(gap, 0.4, 0.0), at(2.1, -1.1, 0.0), at(1.7, 2.3, 0.0)];
        for (a, b) in [(left, right), (right, left)] {
            let found = closest_points_on_triangles(a, b).expect("valid triangles");
            let distance = found.distance_squared.sqrt();
            assert!((distance - gap).abs() < 1e-12, "step {step}: {distance}");
            gaps += 1;
        }
        let through = [at(-0.7, 0.4, -0.5), at(-0.7, 0.5, 0.8), at(-0.6, 0.45, 0.9)];
        for (a, b) in [(left, through), (through, left)] {
            let found = closest_points_on_triangles(a, b).expect("valid triangles");
            assert_eq!(found.distance_squared, 0.0, "step {step}");
            for side in [a, b] {
                let on = closest_point_on_triangle(found.point_a, side).expect("valid");
                assert!((on - found.point_a).length() < 1e-12, "step {step}");
            }
        }
    }
    assert_eq!(gaps, 4000);
}

/// An edge that does cross the other's plane, by less than rounding: read off
/// its ends' heights in binary64 the crossing is the edge's far end, metres off
/// the triangle. The answer is zero with a witness on both within rounding.
#[test]
fn an_edge_within_rounding_of_the_plane_has_a_witness_on_both() {
    let p = Point3::new;
    let flat = [p(0.2, 0.2, -0.8), p(0.2, 0.6, 0.0), p(-0.2, 0.5, 0.6)];
    let tilted = [
        p(
            -0.079_999_999_999_999_96,
            -0.830_000_000_000_000_1,
            -2.300_000_000_000_000_3,
        ),
        p(0.12, 1.979_999_999_999_999_8, 2.919_999_999_999_999_5),
        p(3.0, 1.0, 0.0),
    ];
    for (a, b) in [(flat, tilted), (tilted, flat)] {
        let found = closest_points_on_triangles(a, b).expect("valid triangles");
        assert_eq!(found.distance_squared, 0.0);
        for side in [a, b] {
            let on = closest_point_on_triangle(found.point_a, side).expect("valid");
            assert!((on - found.point_a).length() < 1e-12, "{found:?}");
        }
    }
}
