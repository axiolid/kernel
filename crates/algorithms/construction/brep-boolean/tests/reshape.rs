//! Offsets, shells and drafts (#123), each solid closed, consistent and of the volume known.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use axiolid_brep::ExactBRep;
use axiolid_brep_audit::geometric_audit;
use axiolid_brep_boolean::blend::{blend_edges, Blend};
use axiolid_brep_boolean::boolean;
use axiolid_brep_boolean::form::{split, FormError};
use axiolid_brep_boolean::reshape::{draft, offset, shell};
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_core::{BooleanOperator, Mat3, Plane3, Point3, Tolerance, Transform3, Vec3};
use axiolid_measure::exact_properties;
use axiolid_profile::{CircleProfile, Profile, RectangleProfile};
use axiolid_topology::FaceId;

const TOL: Tolerance = Tolerance::METRE;

fn prism(profile: &Profile, height: f64) -> ExactBRep {
    extrude_profile_exact(profile, Vec3::Z, height, TOL).expect("a prism")
}

fn plate(x: f64, y: f64, corner: Option<f64>, height: f64) -> ExactBRep {
    let profile = RectangleProfile {
        x,
        y,
        thickness: None,
        outer_radius: corner,
        inner_radius: None,
    };
    prism(&Profile::Rectangle(profile), height)
}

fn round(radius: f64, height: f64) -> ExactBRep {
    prism(
        &Profile::Circle(CircleProfile {
            radius,
            thickness: None,
        }),
        height,
    )
}

fn moved(solid: &ExactBRep, by: Vec3) -> ExactBRep {
    solid
        .transformed(&Transform3::from_translation(by))
        .expect("moved")
}

fn both(a: &ExactBRep, b: &ExactBRep, operator: BooleanOperator) -> ExactBRep {
    boolean(a, b, operator, TOL).expect("a solid")
}

fn volume(solid: &ExactBRep) -> f64 {
    let health = geometric_audit(solid, TOL);
    assert!(health.is_consistent(), "{:?}", health.defects());
    assert!(axiolid_topology::audit_brep(solid.topology()).is_closed_manifold());
    exact_properties(solid, TOL)
        .expect("measurable")
        .signed_volume
}

fn check(what: &str, made: Result<ExactBRep, FormError>, want: f64) -> ExactBRep {
    let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
    let got = volume(&made);
    assert!(
        (got - want).abs() < 1e-9 * want.max(1.0),
        "{what}: {got} for {want}"
    );
    made
}

/// The faces whose corners' middle satisfies something.
fn faces(solid: &ExactBRep, pick: impl Fn(Point3) -> bool) -> Vec<FaceId> {
    let topology = solid.topology();
    let middle = |k: usize| {
        let ends: Vec<Point3> = topology.faces()[k]
            .bounds
            .iter()
            .flat_map(|b| &topology.loops()[b.loop_id.index()].edges)
            .flat_map(|u| {
                let edge = &topology.edges()[u.edge.index()];
                [edge.start, edge.end]
            })
            .map(|v| topology.vertices()[v.index()].position)
            .collect();
        ends.iter().sum::<Vec3>() / ends.len() as f64
    };
    (0..topology.faces().len())
        .filter(|&k| pick(middle(k)))
        .filter_map(|k| topology.face_id_at(k))
        .collect()
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

fn placing(case: u32) -> Transform3 {
    let part = |k: f64| ((f64::from(case) + 1.0) * k * 7.3).sin();
    let axis = Vec3::new(part(1.0), part(2.0), part(3.0) + 1.5).normalize();
    let by = Vec3::new(part(4.0), part(5.0), part(6.0)) * 20.0;
    Transform3::from_mat3_translation(Mat3::from_axis_angle(axis, 3.0 * part(7.0)), by)
}

/// A solid with a round and a flat hole, a step, and slanted and oblique faces, each with its volume
/// offset by a distance.
#[test]
fn offsets_have_the_volumes_they_should() {
    let block = plate(4.0, 3.0, None, 2.0);
    let grown = |d: f64| (4.0 + 2.0 * d) * (3.0 + 2.0 * d) * (2.0 + 2.0 * d);
    let smooth = plate(4.0, 3.0, Some(0.8), 1.0);
    let smooth_grown = |d: f64| {
        let r = 0.8 + d;
        ((4.0 + 2.0 * d) * (3.0 + 2.0 * d) - (4.0 - PI) * r * r) * (1.0 + 2.0 * d)
    };
    let holed = both(
        &block,
        &moved(&round(0.6, 4.0), Vec3::new(0.3, 0.2, -1.0)),
        BooleanOperator::Difference,
    );
    let holed_grown = |d: f64| grown(d) - PI * (0.6 - d) * (0.6 - d) * (2.0 + 2.0 * d);
    let step = both(
        &block,
        &moved(&plate(4.0, 3.0, None, 2.0), Vec3::new(2.0, 0.0, 1.0)),
        BooleanOperator::Difference,
    );
    // The step's inner walls go the other way.
    let step_grown = |d: f64| grown(d) - 2.0 * (3.0 + 2.0 * d) * 1.0;
    let (lean, high) = (0.4_f64, 2.0);
    let slant = split(
        &round(1.0, 6.0),
        &Plane3 {
            origin: Point3::new(0.0, 0.0, high),
            normal: Vec3::new(lean.sin(), 0.0, lean.cos()),
        },
        TOL,
    )
    .expect("cut")
    .below
    .remove(0);
    let slant_grown = |d: f64| PI * (1.0 + d) * (1.0 + d) * (high + d + d / lean.cos());
    type Case<'a> = (&'a str, &'a ExactBRep, &'a dyn Fn(f64) -> f64);
    let cases: [Case; 5] = [
        ("block", &block, &grown),
        ("rounded", &smooth, &smooth_grown),
        ("holed", &holed, &holed_grown),
        ("step", &step, &step_grown),
        ("slanted pin", &slant, &slant_grown),
    ];
    for (k, (what, solid, want)) in cases.into_iter().enumerate() {
        for d in [0.3, 0.05, -0.05, -0.3] {
            let what = format!("{what} by {d}");
            let made = check(&what, offset(solid, d, TOL), want(d));
            // And back again.
            check(&what, offset(&made, -d, TOL), want(0.0));
            let turned = solid.transformed(&placing(k as u32)).expect("turned");
            check(&format!("turned {what}"), offset(&turned, d, TOL), want(d));
        }
    }
}

/// A block rounded all over and moved out is one rounded by more: cylinders and balls grow with it.
#[test]
fn a_rounded_block_grows_rounder() {
    let block = plate(4.0, 3.0, None, 2.0);
    let all: Vec<_> = (0..12)
        .filter_map(|k| block.topology().edge_id_at(k))
        .collect();
    let r = 0.4;
    let rounded = blend_edges(&block, &all, Blend::Fillet(r), TOL)
        .expect("rounded")
        .solid;
    let [a, b, c] = [4.0 - 2.0 * r, 3.0 - 2.0 * r, 2.0 - 2.0 * r];
    let want = |r: f64| {
        a * b * c
            + 2.0 * r * (a * b + b * c + c * a)
            + PI * r * r * (a + b + c)
            + 4.0 / 3.0 * PI * r.powi(3)
    };
    for d in [0.35, -0.3] {
        check("rounded", offset(&rounded, d, TOL), want(r + d));
    }
    // Its cylinders and balls have no radius left.
    assert_eq!(
        offset(&rounded, -0.4, TOL).unwrap_err(),
        FormError::TooLarge
    );
}

#[test]
fn a_rim_grows_with_its_pin() {
    let pin = round(1.0, 2.0);
    let rims: Vec<_> = (0..pin.topology().edges().len())
        .filter(|&k| pin.topology().edges()[k].start == pin.topology().edges()[k].end)
        .filter_map(|k| pin.topology().edge_id_at(k))
        .collect();
    let r = 0.2;
    let rounded = blend_edges(&pin, &rims, Blend::Fillet(r), TOL)
        .expect("rounded")
        .solid;
    let want = |d: f64| {
        let (big, r) = (1.0 + d, r + d);
        let rim = TAU * (big * r * r * (1.0 - PI / 4.0) - r * r * r * (5.0 / 6.0 - PI / 4.0));
        PI * big * big * (2.0 + 2.0 * d) - 2.0 * rim
    };
    for d in [0.15, -0.1] {
        check("pin", offset(&rounded, d, TOL), want(d));
    }
}

/// What would lose a face or run through itself is refused.
#[test]
fn an_offset_without_room_is_refused() {
    let block = plate(4.0, 3.0, None, 2.0);
    let refused = |solid: &ExactBRep, d: f64| offset(solid, d, TOL).expect_err("refused");
    assert_eq!(refused(&block, -1.0), FormError::TooLarge);
    assert_eq!(refused(&block, -1.2), FormError::TooLarge);
    // Two of its sizes turned over: what is left would have a volume again.
    assert_eq!(refused(&block, -1.6), FormError::TooLarge);
    assert!(matches!(refused(&block, 0.0), FormError::Invalid(_)));
    assert!(matches!(refused(&block, f64::NAN), FormError::Invalid(_)));
    // A channel's flanges meet across it, though no face is lost.
    let channel = both(
        &block,
        &moved(&plate(1.0, 5.0, None, 2.0), Vec3::Z),
        BooleanOperator::Difference,
    );
    assert_eq!(refused(&channel, 0.5), FormError::TooLarge);
    assert_eq!(refused(&channel, 0.6), FormError::TooLarge);
    let d = 0.4;
    let want = (4.0 + 2.0 * d) * (3.0 + 2.0 * d) * (2.0 + 2.0 * d)
        - (1.0 - 2.0 * d) * (3.0 + 2.0 * d) * 1.0;
    check("channel", offset(&channel, d, TOL), want);
    // A hole near a side breaks through it.
    let holed = both(
        &block,
        &moved(&round(0.5, 4.0), Vec3::new(1.4, 0.0, -1.0)),
        BooleanOperator::Difference,
    );
    assert_eq!(refused(&holed, -0.06), FormError::TooLarge);
    let closed = both(
        &block,
        &moved(&round(0.5, 4.0), Vec3::new(0.0, 0.0, -1.0)),
        BooleanOperator::Difference,
    );
    assert_eq!(refused(&closed, 0.5), FormError::TooLarge);
}

#[test]
fn shells_are_open_where_asked() {
    let block = plate(4.0, 3.0, None, 2.0);
    let t = 0.2;
    let top = faces(&block, |p| near(p.z, 2.0));
    let made = shell(&block, &top, t, TOL).expect("a tray");
    let hollow = (4.0 - 2.0 * t) * (3.0 - 2.0 * t) * (2.0 - t);
    check("tray", Ok(made.solid), 24.0 - hollow);
    assert_eq!(made.faces.len(), 5);
    let ends = faces(&block, |p| near(p.z, 2.0) || near(p.z, 0.0));
    let made = shell(&block, &ends, t, TOL).expect("a tube");
    check(
        "tube",
        Ok(made.solid),
        24.0 - (4.0 - 2.0 * t) * (3.0 - 2.0 * t) * 2.0,
    );
    let made = shell(&block, &[], t, TOL).expect("a hollow");
    let inner = (4.0 - 2.0 * t) * (3.0 - 2.0 * t) * (2.0 - 2.0 * t);
    let made = check("hollow", Ok(made.solid), 24.0 - inner);
    assert_eq!(made.topology().solids()[0].voids.len(), 1);

    let smooth = plate(4.0, 3.0, Some(0.8), 1.0);
    let area = |d: f64| (4.0 - 2.0 * d) * (3.0 - 2.0 * d) - (4.0 - PI) * (0.8 - d) * (0.8 - d);
    for case in [None, Some(3)] {
        let to = case.map_or(Transform3::IDENTITY, placing);
        let solid = smooth.transformed(&to).expect("placed");
        let back = to.inverse();
        let top = faces(&solid, |p| near(back.transform_point3(p).z, 1.0));
        let made = shell(&solid, &top, t, TOL).expect("a dish");
        check("dish", Ok(made.solid), area(0.0) - area(t) * (1.0 - t));
        assert_eq!(made.faces.len(), 9);
    }
    assert_eq!(
        shell(&block, &top, 1.5, TOL).unwrap_err(),
        FormError::TooLarge
    );
    assert!(matches!(
        shell(&block, &top, -0.1, TOL),
        Err(FormError::Invalid(_))
    ));
}

/// Walls lean about the plane that stays, by the integral of the sections.
#[test]
fn drafted_walls_lean() {
    let angle = 0.12_f64;
    let slope = angle.tan();
    let (height, still) = (2.0, 0.5);
    // By Simpson's rule, which is right for the square of what the walls go in.
    let by = |area: &dyn Fn(f64) -> f64| {
        let at = |z: f64| area((z - still) * slope);
        height / 6.0 * (at(0.0) + 4.0 * at(height / 2.0) + at(height))
    };
    let walls = |solid: &ExactBRep, back: Transform3| {
        faces(solid, move |p| near(back.transform_point3(p).z, 1.0))
    };
    let cases = [
        (
            "block",
            plate(4.0, 3.0, None, height),
            by(&|s| (4.0 - 2.0 * s) * (3.0 - 2.0 * s)),
        ),
        (
            "pin",
            round(1.0, height),
            by(&|s| PI * (1.0 - s) * (1.0 - s)),
        ),
        (
            "rounded",
            plate(4.0, 3.0, Some(0.8), height),
            by(&|s| (4.0 - 2.0 * s) * (3.0 - 2.0 * s) - (4.0 - PI) * (0.8 - s) * (0.8 - s)),
        ),
        (
            "holed",
            both(
                &plate(4.0, 3.0, None, height),
                &moved(&round(0.6, 4.0), -Vec3::Z),
                BooleanOperator::Difference,
            ),
            // The hole's wall leans in too, which is away from the hole's axis along the pull.
            by(&|s| (4.0 - 2.0 * s) * (3.0 - 2.0 * s) - PI * (0.6 + s) * (0.6 + s)),
        ),
    ];
    for (k, (what, solid, want)) in cases.into_iter().enumerate() {
        for to in [Transform3::IDENTITY, placing(k as u32)] {
            let placed = solid.transformed(&to).expect("placed");
            let chosen = walls(&placed, to.inverse());
            let (pull, neutral) = (
                to.transform_vector3(Vec3::Z),
                to.transform_point3(Point3::new(7.0, 1.0, still)),
            );
            let made = check(
                what,
                draft(&placed, &chosen, pull, neutral, angle, TOL),
                want,
            );
            assert_eq!(
                made.topology().faces().len(),
                solid.topology().faces().len()
            );
        }
    }
    // Leaned and then offset: a cone goes out across its slope, and its ends along the axis.
    let pin = round(1.0, height);
    let cone = draft(
        &pin,
        &walls(&pin, Transform3::IDENTITY),
        Vec3::Z,
        Point3::ZERO,
        angle,
        TOL,
    )
    .expect("a cone");
    for d in [0.2, -0.2] {
        let radius = |z: f64| 1.0 - z * slope + d / angle.cos();
        let (low, high) = (radius(-d), radius(height + d));
        let want = PI * (height + 2.0 * d) * (low * low + low * high + high * high) / 3.0;
        check("cone", offset(&cone, d, TOL), want);
    }
    // One wall alone, out and in.
    let block = plate(4.0, 3.0, None, height);
    let one = faces(&block, |p| near(p.x, 2.0));
    for angle in [angle, -angle] {
        let gone = angle.tan() * (height * height / 2.0 - still * height) * 3.0;
        let made = draft(&block, &one, Vec3::Z, Point3::Z * still, angle, TOL);
        check("one wall", made, 24.0 - gone);
    }
    let top = faces(&block, |p| near(p.z, height));
    let refused = |faces: &[FaceId], angle: f64| {
        draft(&block, faces, Vec3::Z, Point3::ZERO, angle, TOL).expect_err("refused")
    };
    assert!(matches!(refused(&top, 0.1), FormError::Invalid(_)));
    assert!(matches!(refused(&one, FRAC_PI_2), FormError::Invalid(_)));
    assert!(matches!(refused(&one, 0.0), FormError::Invalid(_)));
    // Leaned until the walls cross below the top.
    assert_eq!(
        refused(&walls(&block, Transform3::IDENTITY), 0.7),
        FormError::TooLarge
    );
}
