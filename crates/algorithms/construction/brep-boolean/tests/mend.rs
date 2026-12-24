//! Sewing and uniting (#137): solids taken apart, shaken, turned over and put together again, and split
//! faces and edges made one without a change of the solid.

use axiolid_brep::{ExactBRep, ExactBRepBuilder};
use axiolid_brep_audit::geometric_audit;
use axiolid_brep_boolean::blend::{blend_edges, Blend};
use axiolid_brep_boolean::form::FormError;
use axiolid_brep_boolean::mend::{loose, sew, unify};
use axiolid_brep_boolean::{boolean, BooleanError};
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_core::{BooleanOperator, Mat3, Point3, Tolerance, Transform3, Vec3};
use axiolid_measure::exact_properties;
use axiolid_profile::{CircleProfile, Profile, RectangleProfile};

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

fn volume(solid: &ExactBRep, tolerance: Tolerance) -> f64 {
    let health = geometric_audit(solid, tolerance);
    assert!(health.is_consistent(), "{:?}", health.defects());
    assert!(axiolid_topology::audit_brep(solid.topology()).is_closed_manifold());
    exact_properties(solid, tolerance)
        .expect("measurable")
        .signed_volume
}

struct Numbers(u64);

impl Numbers {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 40) as f64 / 16_777_216.0
    }

    fn way(&mut self) -> Vec3 {
        let mut part = || 2.0 * self.unit() - 1.0;
        Vec3::new(part(), part(), part() + 1e-3).normalize()
    }
}

/// The same sheet, used from its other side.
fn turned_over(sheet: &ExactBRep) -> ExactBRep {
    let mut to = ExactBRepBuilder::default();
    to.append(sheet, true);
    to.finish().expect("a sheet")
}

fn bodies() -> Vec<(&'static str, ExactBRep)> {
    let block = plate(4.0, 3.0, None, 2.0);
    let holed = both(
        &block,
        &moved(&round(0.6, 4.0), Vec3::new(0.3, 0.2, -1.0)),
        BooleanOperator::Difference,
    );
    let all: Vec<_> = (0..12)
        .filter_map(|k| block.topology().edge_id_at(k))
        .collect();
    let rounded = blend_edges(&block, &all, Blend::Fillet(0.4), TOL)
        .expect("rounded")
        .solid;
    let turn = Transform3::from_mat3_translation(
        Mat3::from_axis_angle(Vec3::new(1.0, 2.0, 0.5).normalize(), 0.9),
        Vec3::new(20.0, -7.0, 3.0),
    );
    vec![
        ("block", block),
        ("pin", round(1.0, 2.0)),
        ("plate", plate(4.0, 3.0, Some(0.8), 1.0)),
        ("turned", holed.transformed(&turn).expect("turned")),
        ("holed", holed),
        ("rounded", rounded),
    ]
}

/// Faces taken apart and mixed, some turned over: the solid comes back, to the last places.
#[test]
fn a_solid_taken_apart_is_put_together() {
    let mut numbers = Numbers(137);
    for (what, body) in bodies() {
        let mut sheets = loose(&body).expect("sheets");
        assert_eq!(sheets.len(), body.topology().faces().len());
        for k in (1..sheets.len()).rev() {
            sheets.swap(k, (numbers.unit() * (k + 1) as f64) as usize);
        }
        for sheet in &mut sheets {
            if numbers.unit() < 0.5 {
                *sheet = turned_over(sheet);
            }
        }
        let sewn = sew(&sheets, TOL).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(
            (sewn.free, sewn.body.topology().solids().len()),
            (0, 1),
            "{what}"
        );
        assert!(sewn.gap < 1e-12, "{what}: {}", sewn.gap);
        let (got, want) = (volume(&sewn.body, TOL), volume(&body, TOL));
        assert!((got - want).abs() < 1e-9 * want, "{what}: {got} {want}");
        let counts = |b: &ExactBRep| {
            (
                b.topology().faces().len(),
                b.topology().edges().len(),
                b.topology().vertices().len(),
            )
        };
        assert_eq!(counts(&sewn.body), counts(&body), "{what}");
    }
}

/// Faces each moved a little: sewn within a tolerance as large as that, and not within a smaller one.
#[test]
fn gaps_within_the_tolerance_are_closed() {
    let mut numbers = Numbers(138);
    let off = 2e-4;
    let wide = Tolerance::new(1e-3, 1e-6).expect("valid");
    for (what, body) in bodies() {
        let shaken: Vec<ExactBRep> = loose(&body)
            .expect("sheets")
            .iter()
            .map(|s| moved(s, numbers.way() * off))
            .collect();
        let sewn = sew(&shaken, wide).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(
            (sewn.free, sewn.body.topology().solids().len()),
            (0, 1),
            "{what}"
        );
        assert!(sewn.gap > 1e-6 && sewn.gap <= 1e-3, "{what}: {}", sewn.gap);
        assert!(axiolid_topology::audit_brep(sewn.body.topology()).is_closed_manifold());
        let health = geometric_audit(&sewn.body, wide);
        assert!(health.is_consistent(), "{what}: {:?}", health.defects());
        let apart = sew(&shaken, TOL).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(
            apart.free > 0 && apart.body.topology().solids().is_empty(),
            "{what}"
        );
    }
}

/// A side of one face against two halves of it: the long edges are divided where the others end.
#[test]
fn an_edge_is_divided_where_others_meet_it() {
    let half = plate(2.0, 3.0, None, 2.0);
    let pair = both(&half, &moved(&half, Vec3::X * 2.0), BooleanOperator::Union);
    let one = unify(&pair, TOL).expect("one block");
    let side = |sheet: &ExactBRep, z: f64| {
        sheet
            .topology()
            .vertices()
            .iter()
            .all(|v| (v.position.z - z).abs() < 1e-9)
    };
    // The top in two pieces on a body whose sides are whole, and the other way about.
    for (from, top) in [(&one, &pair), (&pair, &one)] {
        let mut sheets: Vec<ExactBRep> = loose(from)
            .expect("sheets")
            .into_iter()
            .filter(|s| !side(s, 2.0))
            .collect();
        let open = sew(&sheets, TOL).expect("an open box");
        assert!(open.free >= 4 && open.body.topology().solids().is_empty());
        sheets.extend(
            loose(top)
                .expect("sheets")
                .into_iter()
                .filter(|s| side(s, 2.0)),
        );
        let sewn = sew(&sheets, TOL).expect("a block");
        assert_eq!((sewn.free, sewn.body.topology().solids().len()), (0, 1));
        assert!((volume(&sewn.body, TOL) - 24.0).abs() < 1e-9);
        let made = unify(&sewn.body, TOL).expect("one block");
        assert_eq!(made.topology().faces().len(), 6);
        assert_eq!(
            (
                made.topology().edges().len(),
                made.topology().vertices().len()
            ),
            (12, 8)
        );
    }
}

/// A bevel narrower than the tolerance is the edge again, and one wider stays.
#[test]
fn a_bevel_too_small_to_be_one_goes() {
    let wide = Tolerance::new(1e-3, 1e-6).expect("valid");
    let block = plate(4.0, 3.0, None, 2.0);
    for (count, size, faces) in [(1, 3e-4, 6), (12, 3e-4, 6), (1, 5e-3, 7)] {
        let edges: Vec<_> = (0..count)
            .filter_map(|k| block.topology().edge_id_at(k))
            .collect();
        let bevelled = blend_edges(&block, &edges, Blend::Chamfer(size), TOL)
            .expect("bevelled")
            .solid;
        assert_eq!(bevelled.topology().faces().len(), 6 + count);
        let sewn = sew(&loose(&bevelled).expect("sheets"), wide)
            .unwrap_or_else(|e| panic!("{count} {size}: {e}"));
        assert_eq!(
            (sewn.free, sewn.body.topology().solids().len()),
            (0, 1),
            "{count} {size}"
        );
        assert_eq!(sewn.body.topology().faces().len(), faces, "{count} {size}");
        if faces == 6 {
            let topology = sewn.body.topology();
            assert_eq!((topology.edges().len(), topology.vertices().len()), (12, 8));
            assert!((volume(&sewn.body, wide) - 24.0).abs() < 26.0 * 1e-3);
        }
    }
}

/// What a boolean leaves split becomes one, and the solid stays what it was.
#[test]
fn split_faces_and_edges_become_one() {
    let half = plate(2.0, 3.0, None, 2.0);
    let count = |b: &ExactBRep| {
        (
            b.topology().faces().len(),
            b.topology().edges().len(),
            b.topology().vertices().len(),
        )
    };
    let turn = Transform3::from_mat3_translation(
        Mat3::from_axis_angle(Vec3::new(3.0, 1.0, 0.5).normalize(), 1.9),
        Vec3::new(-20.0, 7.0, 3.0),
    );
    for to in [Transform3::IDENTITY, turn] {
        let pair = both(&half, &moved(&half, Vec3::X * 2.0), BooleanOperator::Union);
        // A hole through the joint, whose rims are cut in two there.
        let hole = moved(&round(0.5, 4.0), Vec3::new(1.0, 0.0, -1.0));
        let holed = both(&pair, &hole, BooleanOperator::Difference);
        for (solid, want) in [(&pair, (6, 12, 8)), (&holed, (7, 15, 10))] {
            let solid = solid.transformed(&to).expect("placed");
            let made = unify(&solid, TOL).expect("united");
            assert!((volume(&made, TOL) - volume(&solid, TOL)).abs() < 1e-9);
            assert_eq!(count(&made), want);
            // Once more changes nothing.
            assert_eq!(count(&unify(&made, TOL).expect("united")), want);
        }
    }
    // A block rounded all over keeps its 26 faces: none goes on in another on one surface.
    let (_, rounded) = bodies().remove(5);
    let made = unify(&rounded, TOL).expect("united");
    assert_eq!(made.topology().faces().len(), 26);
    assert!((volume(&made, TOL) - volume(&rounded, TOL)).abs() < 1e-9);
    // A step's faces lie in one plane but do not touch: they stay two.
    let step = both(
        &plate(4.0, 3.0, None, 2.0),
        &moved(&plate(1.0, 5.0, None, 2.0), Vec3::Z),
        BooleanOperator::Difference,
    );
    assert_eq!(
        unify(&step, TOL).expect("united").topology().faces().len(),
        10
    );
}

#[test]
fn what_cannot_be_sewn_is_named() {
    let block = plate(4.0, 3.0, None, 2.0);
    // Three times the same face: no edge has two sides then.
    let sheets = loose(&block).expect("sheets");
    let thrice = [sheets[0].clone(), sheets[0].clone(), sheets[0].clone()];
    assert_eq!(
        sew(&thrice, TOL).unwrap_err(),
        FormError::Invalid("more than two free edges run alike")
    );
    // Corners in a row, each near the next: none is near them all.
    let wide = Tolerance::new(1e-2, 1e-6).expect("valid");
    let row: Vec<ExactBRep> = (0..3)
        .map(|k| moved(&sheets[0], Vec3::splat(0.004 * f64::from(k))))
        .collect();
    assert_eq!(
        sew(&row, wide).unwrap_err(),
        FormError::Boolean(BooleanError::NearCoincidence)
    );
    let nothing = sew(&[], TOL);
    assert!(nothing.is_err());
    let far = Point3::new(10.0, 0.0, 0.0);
    // All its faces inside out: the solid is not.
    let inward: Vec<ExactBRep> = sheets.iter().map(turned_over).collect();
    assert!((volume(&sew(&inward, TOL).expect("a block").body, TOL) - 24.0).abs() < 1e-9);
    // Two blocks apart are two solids.
    let two: Vec<ExactBRep> = loose(&block)
        .unwrap()
        .into_iter()
        .chain(loose(&moved(&block, far)).unwrap())
        .collect();
    assert_eq!(
        sew(&two, TOL).expect("two").body.topology().solids().len(),
        2
    );
}
