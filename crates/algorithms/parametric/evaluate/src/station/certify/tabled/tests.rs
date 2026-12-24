//! What the reader charges, seen where a table is coarse: its own errors are far
//! below what it states, so the integration tests alone would not miss a charge.

use super::*;
use crate::station::StationPiece;
use axiolid_core::{Point2, Vec2};
use axiolid_curve::{BankConvention, CantLaw, CantPiece, CurvatureLaw, ElevationLaw, Line2};

fn vertical() -> Elevated3 {
    Elevated3::new(
        Curve2::Line(Line2 {
            origin: Point2::new(2.0, 1.0),
            direction: Vec2::new(0.6, 0.8),
        }),
        ElevationLaw::intrinsic(3.0, 0.2, CurvatureLaw::clothoid(0.0, 1.0 / 30.0, 60.0)),
    )
}

fn banked(convention: BankConvention) -> Curve3 {
    Curve3::Banked(Banked3::new(
        vertical(),
        CantLaw::new(vec![CantPiece::linear(60.0, 0.0, 0.9)]),
        CantLaw::zero(60.0),
        1.5,
        convention,
    ))
}

/// The charge of the frame read at `u`, moved by `change`.
fn charge(
    curve: &Curve3,
    tolerance: Scalar,
    u: Scalar,
    change: impl Fn(&mut SectionFrame),
) -> [Scalar; 2] {
    let piece = StationPiece::between(StationCurve::Three(curve), 0.0, 30.0).unwrap();
    let reader = TabledReader::new(StationCurve::Three(curve), tolerance).unwrap();
    let side = SeamSide::Outgoing;
    let (m, mut frame) = piece.raw_section(u, side, None).unwrap();
    change(&mut frame);
    let table = reader.table(m).unwrap();
    reader.compare(&table, &frame, m, side).unwrap().unwrap()
}

/// A read off the exact frame by a known amount is charged at least that much, its
/// point and each of its axes.
#[test]
fn a_read_off_the_exact_frame_is_charged_its_distance() {
    let off = 1e-3;
    for curve in [
        Curve3::Elevated(vertical()),
        banked(BankConvention::TangentRotation),
        banked(BankConvention::VerticalRise),
    ] {
        let [point, axis] = charge(&curve, 1e-7, 21.0, |_| ());
        assert!(point <= 2e-7 && axis <= 1e-6, "{point} {axis}");
        assert!(charge(&curve, 1e-7, 21.0, |f| f.point.z += off)[0] >= off);
        assert!(charge(&curve, 1e-7, 21.0, |f| f.tangent.z += off)[1] >= off);
        assert!(charge(&curve, 1e-7, 21.0, |f| f.lateral.z += off)[1] >= off);
        assert!(charge(&curve, 1e-7, 21.0, |f| f.up.x += off)[1] >= off);
    }
}

/// The table's own errors are charged: its point's, its tangent's on every axis, and
/// on a banked curve the roll's, which grows with the cant.
#[test]
fn a_coarse_tables_errors_are_charged() {
    let curve = Curve3::Elevated(vertical());
    let tolerance = 1e-3;
    let reader = TabledReader::new(StationCurve::Three(&curve), tolerance).unwrap();
    let table = reader.table(21.0).unwrap();
    let [e0, e1, _] = table.jet_errors();
    assert!(e0 > 1e-5 && e1 > 1e-6, "{e0} {e1}");
    let size = table
        .jet3_on(21.0, bound::SeamSide::Outgoing)
        .unwrap()
        .1
        .length();
    let [point, axis] = charge(&curve, tolerance, 21.0, |_| ());
    assert!(point >= e0);
    // The up axis turns by the tangent and by the horizontal normal.
    let r_t = 2.0 * e1 / size;
    let plain = r_t + 2.0 * r_t * size;
    assert!(axis >= plain && axis <= 1.5 * plain, "{axis} {plain}");
    // Banked: more by the roll's own share, `tan(phi) e1`.
    let rolled = charge(
        &banked(BankConvention::VerticalRise),
        tolerance,
        29.0,
        |_| (),
    )[1];
    let (r_l, r_u) = {
        let first = table_first(&banked(BankConvention::VerticalRise), tolerance, 29.0);
        let r_t = 2.0 * first.1 / first.0.length();
        let axes = leaning_axes(first.0.normalize(), r_t, Some((0.0, 0.0))).unwrap();
        (axes.0 + 0.2 * first.1, axes.1)
    };
    assert!(rolled >= r_l && rolled >= r_u, "{rolled} {r_l} {r_u}");
}

fn table_first(curve: &Curve3, tolerance: Scalar, m: Scalar) -> (Vec3, Scalar) {
    TabledReader::new(StationCurve::Three(curve), tolerance)
        .unwrap()
        .derivative(m)
        .unwrap()
}

/// The ladder's rungs are at or past what is asked, less than a step past it, and
/// the same for every distance between two.
#[test]
fn a_rung_reaches_what_is_asked() {
    for steps in LADDERS {
        for i in 1..2000 {
            let end = 0.001 * 1.013_f64.powi(i);
            let at = rung(end, steps);
            assert!(end <= at && at <= end * (1.0 / steps).exp2() * (1.0 + 1e-12));
            assert_eq!(rung(at, steps), at, "{end}");
        }
    }
}

/// Which curves a reader is for: a closed-form profile over a line has its own path,
/// and a plan with a stretched frame none.
#[test]
fn a_reader_is_built_for_what_needs_a_table() {
    let reads = |curve: Elevated3| reads_tabled(StationCurve::Three(&Curve3::Elevated(curve)));
    assert!(reads(vertical()));
    assert!(!reads(Elevated3::new(
        vertical().plan.as_ref().clone(),
        ElevationLaw::constant_grade(0.0, 0.1),
    )));
    let circle = |stretch: Scalar| {
        Curve2::Circle(axiolid_curve::Circle2 {
            frame: axiolid_core::Frame2 {
                origin: Point2::ZERO,
                x: stretch * Vec2::X,
                y: Vec2::Y,
            },
            radius: 80.0,
        })
    };
    assert!(reads(Elevated3::new(circle(1.0), vertical().elevation)));
    assert!(!reads(Elevated3::new(circle(2.0), vertical().elevation)));
}

/// The rates of a law read through a coarse table carry its errors: the forward rate
/// the grade's, the bend the second derivative's, and the twist, where the roll
/// depends on the grade, both.
#[test]
fn the_rates_carry_a_coarse_tables_errors() {
    use crate::station::{FrameLaw, FrameReading};
    let law =
        |curve, tolerance| FrameLaw::atomic(StationCurve::Three(curve), None, tolerance).unwrap();
    let reading = FrameReading::Section;
    let rates = |curve, tolerance| law(curve, tolerance).rates(20.0, 28.0, reading).unwrap();
    let curve = banked(BankConvention::VerticalRise);
    let tolerance = 1e-3;
    let jet = TabledReader::new(StationCurve::Three(&curve), tolerance)
        .unwrap()
        .jet(24.0)
        .unwrap();
    assert!(jet.first_error > 1e-6 && jet.second_error > 1e-7);
    let coarse = rates(&curve, tolerance);
    // Beside what the read axes are off by.
    let axis = law(&curve, tolerance)
        .bounds(20.0, 28.0, reading)
        .unwrap()
        .axis_error;
    let speed = jet.first.length();
    assert!(coarse.forward.error >= 2.0 * axis * speed + jet.first_error);
    let bend = (3.0 * axis * jet.second.length() + jet.second_error) / speed;
    assert!(coarse.up.error >= bend, "{:?} {bend}", coarse.up);
    // The roll turns by its slope in the grade more than under the tangent rotation,
    // whose twist has the reference-up frame's share alone.
    let level = rates(&banked(BankConvention::TangentRotation), tolerance);
    let (cant, rate) = (0.9 * 24.0 / 60.0 / 1.5, 0.9 / 60.0 / 1.5);
    let share = jet.first_error * (rate * 0.2 + cant * jet.second.z.abs() * 0.5);
    assert!(
        coarse.twist.error >= level.twist.error + share,
        "{:?} {:?} {share}",
        coarse.twist,
        level.twist
    );
}
