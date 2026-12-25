//! `FaceDomain` on a periodic face with no pole (#125, #167).
//!
//! A cylinder wall covering every angle must contain a point whatever turn
//! its angle is stated in: inversion may return `-0.2` or `2 pi - 0.2`.
//! The whole-period shifts once had the wrong sign, so a negative angle was
//! tried only further away from the domain and read as outside -- a region
//! of the ring below classified outside the ring, and the boolean dropped it.

mod common;

use axiolid_brep_boolean::boolean;
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_core::{BooleanOperator, Point2, Point3, Tolerance, Vec3};
use axiolid_measure::FaceDomain;
use axiolid_profile::{CircleProfile, Profile, RectangleProfile};
use axiolid_surface::Surface;

const TAU: f64 = std::f64::consts::TAU;

#[test]
fn a_wall_contains_its_points_at_every_turn_of_the_angle() {
    let ring = revolve_profile_exact(
        &Profile::Rectangle(RectangleProfile {
            x: 2.0,
            y: 3.0,
            thickness: None,
            outer_radius: None,
            inner_radius: None,
        }),
        Point3::new(-5.0, 0.0, 0.0),
        Vec3::Y,
        TAU,
        Tolerance::METRE,
    )
    .expect("a ring");
    let topology = ring.topology();
    let wall = (0..topology.faces().len())
        .find(|&i| {
            matches!(
                &ring.surfaces()[topology.faces()[i].surface.unwrap().index()],
                Surface::Cylinder(c) if (c.radius - 6.0).abs() < 1e-12
            )
        })
        .expect("the outer wall");
    let face = topology.face_id_at(wall).unwrap();
    let domain = FaceDomain::new(&ring, face, Tolerance::METRE)
        .unwrap()
        .expect("classifiable");
    for u in [-0.2, TAU - 0.2, 2.0 * TAU - 0.2, -TAU - 0.2, 0.3] {
        assert_eq!(
            domain.contains(Point2::new(u, 1.5)).unwrap(),
            Some(true),
            "angle {u}"
        );
        assert_eq!(
            domain.contains(Point2::new(u, 3.5)).unwrap(),
            Some(false),
            "angle {u} above"
        );
    }
}

#[test]
fn a_wall_is_whole_across_its_seam() {
    // A joined pin's wall begins at the angle 0, an extruded one's elsewhere.
    let disc = |radius| {
        Profile::Circle(CircleProfile {
            radius,
            thickness: None,
        })
    };
    let pin = |radius, height| {
        extrude_profile_exact(&disc(radius), Vec3::Z, height, Tolerance::METRE).expect("a pin")
    };
    let step = boolean(
        &pin(2.0, 1.0),
        &pin(0.5, 3.0),
        BooleanOperator::Union,
        Tolerance::METRE,
    )
    .expect("a stepped pin");
    let mut walls = 0;
    for body in [step, pin(1.0, 3.0)] {
        let topology = body.topology();
        for (index, face) in topology.faces().iter().enumerate() {
            if !matches!(
                &body.surfaces()[face.surface.unwrap().index()],
                Surface::Cylinder(_)
            ) {
                continue;
            }
            walls += 1;
            let id = topology.face_id_at(index).unwrap();
            let domain = FaceDomain::new(&body, id, Tolerance::METRE)
                .unwrap()
                .expect("classifiable");
            let (lo, hi) = domain.bounds();
            for turns in -2..=2 {
                let joint = lo.x + f64::from(turns) * TAU;
                for off in [
                    -1e-8, -1e-12, -1e-15, -4e-16, -1.4e-16, 0.0, 1.4e-16, 4e-16, 1e-15, 1e-8,
                ] {
                    let at = |v| domain.contains(Point2::new(joint + off, v)).unwrap();
                    let inside = at(0.5 * (lo.y + hi.y));
                    assert_eq!(inside, Some(true), "{index}, {turns} turns, off by {off}");
                    assert_eq!(at(hi.y + 0.1), Some(false), "{index}, above, off by {off}");
                }
            }
        }
    }
    assert_eq!(walls, 3);
}

#[test]
fn a_symmetric_arch_is_not_cut_off_at_its_feet() {
    // The walls of a box end in arches whose tops lie right in their middles.
    let rise = |h: [f64; 4]| h.to_vec();
    let heights = [
        rise([1.0, 2.0, 2.0, 1.0]),
        rise([2.0, 3.0, 3.0, 2.0]),
        rise([2.0, 3.0, 3.0, 2.0]),
        rise([1.0, 2.0, 2.0, 1.0]),
    ];
    let body = common::spline_box_grid(Vec3::ZERO, 3.0, &heights);
    let topology = body.topology();
    let mut walls = 0;
    for (index, face) in topology.faces().iter().enumerate() {
        let Surface::Plane(plane) = &body.surfaces()[face.surface.unwrap().index()] else {
            continue;
        };
        if plane.frame.z.z.abs() > 0.5 {
            continue;
        }
        walls += 1;
        let id = topology.face_id_at(index).unwrap();
        let domain = FaceDomain::new(&body, id, Tolerance::METRE)
            .unwrap()
            .expect("classifiable");
        assert!(
            (domain.bounds().1.y - 1.75).abs() < 1e-12,
            "{:?}",
            domain.bounds()
        );
        for k in 1..40 {
            let x = f64::from(k) / 40.0;
            let top = 1.0 + 3.0 * x * (1.0 - x);
            for (v, inside) in [(top - 1e-4, true), (top + 1e-4, false)] {
                let at = domain.contains(Point2::new(3.0 * x, v)).unwrap();
                assert_eq!(at, Some(inside), "{index}: {x} {v}");
            }
        }
    }
    assert_eq!(walls, 4);
}
