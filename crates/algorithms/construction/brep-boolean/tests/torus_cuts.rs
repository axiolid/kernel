//! A torus cut square to its axis and along it, however it lies (#560). Turned, such planes are square
//! only but for rounding, and cut it just where its seams run.

use std::f64::consts::PI;

use axiolid_brep::ExactBRep;
use axiolid_brep_audit::geometric_audit;
use axiolid_brep_boolean::boolean;
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_core::{BooleanOperator, Mat3, Point3, Scalar, Tolerance, Transform3, Vec3};
use axiolid_measure::exact_properties;
use axiolid_profile::{CircleProfile, Profile, RectangleProfile};

const MAJOR: Scalar = 1.7;
const MINOR: Scalar = 0.4;
const TOL: Tolerance = Tolerance::METRE;

/// About z, its centre at the origin.
fn torus() -> ExactBRep {
    let tube = Profile::Circle(CircleProfile {
        radius: MINOR,
        thickness: None,
    });
    let axis = Point3::new(-MAJOR, 0.0, 0.0);
    let ring = revolve_profile_exact(&tube, axis, Vec3::Y, 2.0 * PI, TOL).expect("a torus");
    let up = Transform3::from_mat3(Mat3::from_cols(Vec3::X, Vec3::Z, -Vec3::Y));
    placed(&ring, up * Transform3::from_translation(Vec3::X * MAJOR))
}

fn placed(solid: &ExactBRep, by: Transform3) -> ExactBRep {
    solid.transformed(&by).expect("a rigid placement")
}

/// A cube of side 6 with its least corner at `at`.
fn cube(at: Vec3) -> ExactBRep {
    let square = Profile::Rectangle(RectangleProfile {
        x: 6.0,
        y: 6.0,
        thickness: None,
        outer_radius: None,
        inner_radius: None,
    });
    let cube = extrude_profile_exact(&square, Vec3::Z, 6.0, TOL).expect("a cube");
    placed(
        &cube,
        Transform3::from_translation(at + Vec3::new(3.0, 3.0, 0.0)),
    )
}

fn volume(solid: &ExactBRep) -> Scalar {
    exact_properties(solid, TOL)
        .expect("measured")
        .signed_volume
}

#[test]
fn a_torus_is_cut_square_to_its_axis_and_along_it() {
    let far = -3.0;
    // What of the tube lies above a height, swept round (Pappus).
    let above = |h: Scalar| {
        let part = MINOR * MINOR * (h / MINOR).acos() - h * (MINOR * MINOR - h * h).sqrt();
        2.0 * PI * MAJOR * part
    };
    let whole = 2.0 * PI * PI * MAJOR * MINOR * MINOR;
    assert!((above(0.0) - 0.5 * whole).abs() < 1e-12);
    let cases = [
        (Vec3::new(0.0, far, far), 0.5 * whole),
        (Vec3::new(far, far, 0.0), above(0.0)),
        (Vec3::new(far, far, 0.13), above(0.13)),
        (Vec3::new(far, far, -0.3), above(-0.3)),
        (Vec3::new(0.0, far, 0.0), 0.5 * above(0.0)),
        (Vec3::new(far, 0.0, 0.0), 0.5 * above(0.0)),
        (Vec3::new(0.0, far, 0.13), 0.5 * above(0.13)),
        (Vec3::ZERO, 0.25 * above(0.0)),
    ];
    let whole_torus = torus();
    for turn in 0..12 {
        // As made, near and far from the origin.
        let place = match turn {
            0 => Transform3::IDENTITY,
            _ => {
                let at = Vec3::new(4.0, -2.0, 7.0) * if turn % 3 == 0 { 100.0 } else { 1.0 };
                let axis = Vec3::new(1.0, 2.0, 3.0).normalize();
                Transform3::from_translation(at)
                    * Transform3::from_axis_angle(axis, 0.7 + 0.41 * f64::from(turn))
            }
        };
        let solid = placed(&whole_torus, place);
        for (at, want) in cases {
            let tool = placed(&cube(at), place);
            let what = format!("turn {turn} at {at}");
            let mut both = 0.0;
            for (operator, want) in [
                (BooleanOperator::Intersection, want),
                (BooleanOperator::Difference, whole - want),
            ] {
                let cut = boolean(&solid, &tool, operator, TOL)
                    .unwrap_or_else(|error| panic!("{what} {operator:?}: {error}"));
                assert!(geometric_audit(&cut, TOL).is_consistent(), "{what}");
                let got = volume(&cut);
                assert!(
                    (got - want).abs() < 1e-8,
                    "{what} {operator:?}: {got} {want}"
                );
                both += got;
            }
            assert!((both - whole).abs() < 1e-8, "{what}");
        }
    }
}

/// A cube stood on its head cuts off centre with a plane that faces down.
#[test]
fn a_plane_facing_down_cuts_as_high() {
    let over = Transform3::from_mat3(Mat3::from_cols(Vec3::X, -Vec3::Y, -Vec3::Z));
    let whole = 2.0 * PI * PI * MAJOR * MINOR * MINOR;
    let h: Scalar = 0.13;
    let part = MINOR * MINOR * (h / MINOR).acos() - h * (MINOR * MINOR - h * h).sqrt();
    let above = 2.0 * PI * MAJOR * part;
    // Below `h`, by a cube whose foot is turned up to there.
    let tool = placed(&cube(Vec3::new(-3.0, -3.0, -h)), over);
    let cut = boolean(&torus(), &tool, BooleanOperator::Intersection, TOL).expect("a cut");
    let got = volume(&cut);
    assert!(
        (got - (whole - above)).abs() < 1e-8,
        "{got} {}",
        whole - above
    );
}
