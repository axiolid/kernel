//! A section's parameter found beside a pole of its carrier (#528).

use axiolid_core::{Frame3, Point3, Tolerance, Vec3};
use axiolid_curve::{
    Axis, Basis, Carrier, Curve3, Field2, ImplicitCell, ImplicitCurve2, ImplicitSection3,
    RuledCarrier, SeriesField2,
};
use axiolid_evaluate::curve::{evaluate3, locate3};
use core::f64::consts::FRAC_PI_4;

/// The plane `x = d` on the cone `r = -0.75 v` about `z`, from its turn to an eighth of a turn on,
/// where it is `sqrt 2 d` from the axis.
fn section(d: f64) -> Curve3 {
    let cell = |from: f64, to: f64| ImplicitCell {
        axis: Axis::U,
        from,
        to,
        low: -1.0,
        high: 0.0,
        bridge: None,
    };
    Curve3::ImplicitSection(ImplicitSection3 {
        carrier: Carrier::Ruled(RuledCarrier {
            frame: Frame3 {
                origin: Point3::ZERO,
                x: Vec3::X,
                y: Vec3::Y,
                z: Vec3::Z,
            },
            x_radius: 0.0,
            y_radius: 0.0,
            slope: -0.75,
        }),
        curve: ImplicitCurve2 {
            field: Field2::Series(SeriesField2 {
                u: Basis::Fourier,
                v: Basis::Power,
                coefficients: vec![vec![-d, 0.0], vec![0.0, -0.75]],
            }),
            cells: vec![cell(0.0, 0.5 * FRAC_PI_4), cell(0.5 * FRAC_PI_4, FRAC_PI_4)],
        },
    })
}

#[test]
fn an_end_beside_a_pole_is_found_through_its_rounding() {
    let d = 1e-5;
    let curve = section(d);
    let within = Tolerance::METRE;
    let end = evaluate3(&curve, 2.0).unwrap();
    assert!((end - Point3::new(d, d, -d * 2.0_f64.sqrt() / 0.75)).length() < 1e-18);
    // Three hundred picometres on is 2e-5 of a turn, past the last cell.
    for off in [0.0, 3e-10, 1e-8] {
        for (at, t) in [
            (end + Vec3::Y * off, 2.0),
            (Point3::new(d, -off, -d / 0.75), 0.0),
        ] {
            let found = locate3(&curve, at, within).unwrap();
            assert!((found - t).abs() < 2e-3, "{off:e}: {found}");
        }
    }
    // Between the ends a point is found in its cell, not at the cell's end.
    let middle = evaluate3(&curve, 1.4).unwrap();
    assert!((locate3(&curve, middle, within).unwrap() - 1.4).abs() < 1e-9);
    // A point off the curve by more than the tolerance is on none of it.
    assert!(locate3(&curve, end + Vec3::Y * 3e-6, within).is_err());
    assert!(locate3(&curve, end, Tolerance::new(1e-12, 1e-9).unwrap()).is_ok());
}
