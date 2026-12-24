//! Holes, pockets, bosses, ribs and cuts (#152): each result closed, consistent and of the volume
//! worked out by hand, and each feature that cannot be made refused by name.

mod common;

use std::f64::consts::{FRAC_PI_2, PI};

use axiolid_brep::ExactBRep;
use axiolid_brep_audit::geometric_audit;
use axiolid_brep_boolean::form::{split, Extent, FormError, Formed, Hole, HoleEntry, Rib, Sketch};
use axiolid_brep_boolean::{boolean, boolean_with_sources};
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_core::{
    BooleanOperator, Frame3, Interval, Mat3, Plane3, Point2, Point3, Tolerance, Transform3, Vec2,
    Vec3,
};
use axiolid_curve::{Curve2, Line2};
use axiolid_measure::exact_properties;
use axiolid_profile::{
    CircleProfile, Contour, ContourProfile, Profile, ProfileSegment, RectangleProfile,
};
use axiolid_surface::Surface;

const TOL: Tolerance = Tolerance::METRE;

fn rectangle(x: f64, y: f64) -> Profile {
    Profile::Rectangle(RectangleProfile {
        x,
        y,
        thickness: None,
        outer_radius: None,
        inner_radius: None,
    })
}

fn round(radius: f64) -> Profile {
    Profile::Circle(CircleProfile {
        radius,
        thickness: None,
    })
}

fn outline(points: &[Point2]) -> Profile {
    let side = |k: usize| {
        let (from, to) = (points[k], points[(k + 1) % points.len()]);
        ProfileSegment {
            curve: Curve2::Line(Line2 {
                origin: from,
                direction: to - from,
            }),
            domain: Interval::new(0.0, 1.0),
            same_sense: true,
        }
    };
    Profile::Contour(ContourProfile {
        outer: Contour::new((0..points.len()).map(side).collect()),
        holes: Vec::new(),
    })
}

fn moved(solid: &ExactBRep, by: Vec3) -> ExactBRep {
    solid
        .transformed(&Transform3::from_translation(by))
        .expect("moved")
}

/// A block from the origin.
fn block(x: f64, y: f64, z: f64) -> ExactBRep {
    let solid = extrude_profile_exact(&rectangle(x, y), Vec3::Z, z, TOL).expect("a block");
    moved(&solid, Vec3::new(x / 2.0, y / 2.0, 0.0))
}

fn plane(origin: Point3, normal: Vec3) -> Plane3 {
    Plane3 { origin, normal }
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

fn check(made: &Formed, want: f64, faces: usize) {
    let got = volume(&made.solid);
    assert!(
        (got - want).abs() < 1e-9 * want.max(1.0),
        "{got} for {want}"
    );
    assert_eq!(made.faces.len(), faces);
}

/// Every hole by its closed form, in a level block and in one turned and moved, from any side.
#[test]
fn holes_take_what_they_should() {
    let level = block(4.0, 3.0, 1.0);
    let turn = Transform3::from_mat3_translation(
        Mat3::from_axis_angle(Vec3::new(1.0, 2.0, 0.5).normalize(), 0.9),
        Vec3::new(20.0, -7.0, 3.0),
    );
    let turned = level.transformed(&turn).expect("turned");
    let r = 0.2;
    let disc = PI * r * r;
    let sink = (0.5 - r) / (FRAC_PI_2 / 2.0).tan();
    let cone = PI * sink * (0.25 + 0.5 * r + r * r) / 3.0;
    let top = Point3::new(1.5, 1.2, 1.0);
    let bore = HoleEntry::Counterbore {
        radius: 0.4,
        depth: 0.3,
    };
    let countersink = HoleEntry::Countersink {
        radius: 0.5,
        angle: FRAC_PI_2,
    };
    let down = -Vec3::Z;
    let cases = [
        (Hole::through(top, down, r), disc, 1),
        (
            Hole::through(top, down, r).entry(bore),
            0.3 * PI * 0.16 + 0.7 * disc,
            3,
        ),
        (
            Hole::through(top, down, r).entry(countersink),
            cone + (1.0 - sink) * disc,
            2,
        ),
        (Hole::blind(top, down, r, 0.6), 0.6 * disc, 2),
        (
            Hole::blind(top, down, r, 0.6).pointed(2.0),
            0.6 * disc + disc * r / 1.0_f64.tan() / 3.0,
            2,
        ),
        (
            Hole::blind(top, down, r, 0.6).entry(bore),
            0.3 * PI * 0.16 + 0.3 * disc,
            4,
        ),
    ];
    for (hole, taken, faces) in cases {
        check(&hole.cut(&level, TOL).expect("a hole"), 12.0 - taken, faces);
    }
    // Slanted, from the turned block's side.
    let at = turn.transform_point3(Point3::new(0.0, 1.5, 0.5));
    let along = turn.transform_vector3(Vec3::X);
    check(
        &Hole::through(at, along * 7.0, r)
            .cut(&turned, TOL)
            .expect("a hole"),
        12.0 - 4.0 * disc,
        1,
    );
    let made = Hole::blind(at, along, r, 1.0)
        .entry(countersink)
        .cut(&turned, TOL)
        .expect("a hole");
    check(&made, 12.0 - cone - (1.0 - sink) * disc, 3);
    // The faces named are those on the hole.
    for face in &made.faces {
        let id = made.solid.topology().faces()[face.index()].surface.unwrap();
        let surface = &made.solid.surfaces()[id.index()];
        assert!(match surface {
            Surface::Cylinder(c) => (c.radius - r).abs() < 1e-12,
            Surface::Cone(_) => true,
            Surface::Plane(p) => p.frame.z.dot(along).abs() > 1.0 - 1e-12,
            _ => false,
        });
    }
}

/// A channel: through takes both flanges, to the next only the first.
#[test]
fn a_hole_to_the_next_wall_stops_there() {
    let channel = both(
        &block(4.0, 2.0, 2.0),
        &moved(&block(5.0, 2.0, 1.4), Vec3::new(0.5, 0.0, 0.3)),
        BooleanOperator::Difference,
    );
    let whole = 16.0 - 3.5 * 2.0 * 1.4;
    let (at, disc) = (Point3::new(2.0, 1.0, 2.0), PI * 0.09);
    let through = Hole::through(at, -Vec3::Z, 0.3);
    check(
        &through.cut(&channel, TOL).expect("both"),
        whole - 0.6 * disc,
        2,
    );
    check(
        &through.to_next().cut(&channel, TOL).expect("one"),
        whole - 0.3 * disc,
        1,
    );
    // Over the web's edge the walls hang together, and there is no first.
    let web = Hole::through(Point3::new(0.5, 1.0, 2.0), -Vec3::Z, 0.3).to_next();
    check(
        &web.cut(&channel, TOL).expect("one wall"),
        {
            let half = disc / 2.0;
            whole - 2.0 * half - 0.6 * half
        },
        1,
    );
}

/// Pockets of any outline, a slot in a cylinder, and a boss on a face.
#[test]
fn sketches_cut_and_grow() {
    let body = block(4.0, 3.0, 1.0);
    let frame = |origin: Point3, z: Vec3| {
        let x = Vec3::X;
        Frame3 {
            origin,
            x,
            y: z.cross(x),
            z,
        }
    };
    let top = Point3::new(2.0, 1.5, 1.0);
    let pocket = |profile: Profile, extent| Sketch {
        profile,
        frame: frame(top, -Vec3::Z),
        extent,
    };
    check(
        &pocket(rectangle(1.0, 0.5), Extent::Blind(0.4))
            .cut(&body, TOL)
            .expect("a pocket"),
        12.0 - 0.2,
        5,
    );
    check(
        &pocket(round(0.5), Extent::Through)
            .cut(&body, TOL)
            .expect("a pocket"),
        12.0 - PI / 4.0,
        1,
    );
    let boss = |profile: Profile, extent| Sketch {
        profile,
        frame: frame(top, Vec3::Z),
        extent,
    };
    check(
        &boss(rectangle(1.0, 0.5), Extent::Blind(0.4))
            .grow(&body, TOL)
            .expect("a boss"),
        12.2,
        5,
    );
    check(
        &boss(round(0.5), Extent::Blind(0.4))
            .grow(&body, TOL)
            .expect("a boss"),
        12.0 + 0.1 * PI,
        2,
    );
    // From a sketch above, down to the body.
    let above = Sketch {
        profile: rectangle(1.0, 0.5),
        frame: frame(top + Vec3::Z * 0.7, -Vec3::Z),
        extent: Extent::ToNext,
    };
    check(
        &above.grow(&body, TOL).expect("a boss"),
        12.0 + 0.5 * 0.7,
        5,
    );
    // On a lying cylinder: the foot follows it.
    let bar = extrude_profile_exact(&round(1.0), Vec3::Z, 4.0, TOL).expect("a bar");
    let bar = bar
        .transformed(&Transform3::from_rotation_y(FRAC_PI_2))
        .expect("laid");
    let above = Sketch {
        profile: rectangle(1.0, 1.0),
        frame: frame(Point3::new(2.0, 0.0, 1.5), -Vec3::Z),
        extent: Extent::ToNext,
    };
    // Below the sketch down to the circle over a half either side.
    let under = 0.5 * 0.75_f64.sqrt() + 0.5_f64.asin();
    check(
        &above.grow(&bar, TOL).expect("a boss"),
        4.0 * PI + 1.5 - under,
        5,
    );
    let slot = Sketch {
        extent: Extent::Blind(1.0),
        ..above
    };
    check(
        &slot.cut(&bar, TOL).expect("a slot"),
        4.0 * PI - (under - 0.5),
        5,
    );
}

/// A rib in the corner of an angle, straight and with a bend, and one across a channel.
#[test]
fn ribs_fill_the_corner() {
    let angle = both(
        &block(3.0, 2.0, 0.2),
        &block(0.2, 2.0, 3.0),
        BooleanOperator::Union,
    );
    let whole = 3.0 * 2.0 * 0.2 + 0.2 * 2.0 * 2.8;
    // The plane y = 1, its x along x and its y upward.
    let frame = Frame3 {
        origin: Point3::new(0.0, 1.0, 0.0),
        x: Vec3::X,
        y: Vec3::Z,
        z: -Vec3::Y,
    };
    let rib = |path: &[(f64, f64)], toward: Vec2| Rib {
        path: path.iter().map(|&(x, y)| Point2::new(x, y)).collect(),
        toward,
        thickness: 0.1,
        frame,
    };
    let straight = rib(&[(0.2, 1.2), (1.2, 0.2)], Vec2::new(-1.0, -1.0));
    check(&straight.grow(&angle, TOL).expect("a rib"), whole + 0.05, 3);
    // The other way along the path, and straight down.
    let mut other = rib(&[(1.2, 0.2), (0.2, 1.2)], Vec2::NEG_Y);
    check(&other.grow(&angle, TOL).expect("a rib"), whole + 0.05, 3);
    // With its ends inside the body.
    other.path = vec![Point2::new(1.3, 0.1), Point2::new(0.1, 1.3)];
    check(&other.grow(&angle, TOL).expect("a rib"), whole + 0.05, 3);
    let bent = rib(&[(0.2, 1.2), (0.6, 0.6), (1.2, 0.2)], Vec2::new(-1.0, -1.0));
    let area = 0.5 * (0.4 * (1.0 + 0.4)) + 0.5 * 0.6 * 0.4;
    check(
        &bent.grow(&angle, TOL).expect("a rib"),
        whole + 0.1 * area,
        4,
    );

    // An end in the air, and a way that does not lead to the body.
    let short = rib(&[(0.5, 1.2), (1.2, 0.2)], Vec2::NEG_Y);
    assert_eq!(short.grow(&angle, TOL).unwrap_err(), FormError::Open);
    let up = rib(&[(0.4, 1.2), (1.2, 0.4)], Vec2::new(0.2, 1.0));
    assert_eq!(up.grow(&angle, TOL).unwrap_err(), FormError::Open);
    // Touching the body in two lines and nowhere else (#553).
    let touching = rib(&[(0.2, 1.2), (1.2, 0.2)], Vec2::ONE);
    assert_eq!(touching.grow(&angle, TOL).unwrap_err(), FormError::Open);
    let behind = rib(&[(0.2, 1.2), (1.2, 0.2), (0.6, 0.1)], Vec2::NEG_Y);
    assert!(matches!(
        behind.grow(&angle, TOL),
        Err(FormError::Invalid(_))
    ));
}

/// Bars that touch an angle along two lines, wherever those are: two solids, and nothing taken off
/// (#553).
#[test]
fn lines_of_contact_are_decided_wherever_they_are() {
    let angle = both(
        &block(3.0, 2.0, 0.2),
        &block(0.2, 2.0, 3.0),
        BooleanOperator::Union,
    );
    let mut state = 553_u64;
    let mut unit = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 40) as f64 / 16_777_216.0
    };
    for case in 0..150 {
        // From the floor up to the wall, and as far out from there.
        let (x, z) = (0.4 + 2.0 * unit(), 0.4 + 2.0 * unit());
        let slope = Vec2::new(z - 0.2, x - 0.2).normalize() * (0.2 + unit());
        let corners = [
            Vec2::new(x, 0.2),
            Vec2::new(x, 0.2) + slope,
            Vec2::new(0.2, z) + slope,
            Vec2::new(0.2, z),
        ];
        let area = corners[0].distance(corners[3]) * slope.length();
        let (y, thick) = (0.1 + unit(), 0.05 + 0.7 * unit());
        let bar = extrude_profile_exact(&outline(&corners), Vec3::Z, thick, TOL).expect("a bar");
        let lay = Transform3::from_mat3_translation(
            Mat3::from_cols(Vec3::X, Vec3::Z, -Vec3::Y),
            Vec3::Y * (y + thick),
        );
        let bar = bar.transformed(&lay).expect("laid");
        let whole = volume(&angle);
        let solids = boolean(&angle, &bar, BooleanOperator::Union, TOL)
            .unwrap_or_else(|e| panic!("{case}: {e}"));
        assert_eq!(solids.topology().solids().len(), 2, "{case}");
        assert!(
            (volume(&solids) - whole - area * thick).abs() < 1e-9,
            "{case}"
        );
        let left = boolean(&angle, &bar, BooleanOperator::Difference, TOL)
            .unwrap_or_else(|e| panic!("{case}: {e}"));
        assert!((volume(&left) - whole).abs() < 1e-9, "{case}");
    }
}

/// A plane cuts a solid in two, and one with two legs in three.
#[test]
fn a_plane_parts_a_solid() {
    let bridge = both(
        &block(3.0, 1.0, 2.0),
        &moved(&block(1.0, 1.0, 1.0), Vec3::X),
        BooleanOperator::Difference,
    );
    let at = |z: f64| plane(Point3::new(7.0, 3.0, z), Vec3::Z);
    let halves = split(&bridge, &at(0.5), TOL).expect("three parts");
    assert_eq!((halves.above.len(), halves.below.len()), (1, 2));
    assert!((volume(&halves.above[0]) - 4.0).abs() < 1e-12);
    assert!(halves
        .below
        .iter()
        .all(|leg| (volume(leg) - 0.5).abs() < 1e-12));
    assert_eq!(
        split(&bridge, &at(3.0), TOL).unwrap_err(),
        FormError::Missed
    );
    let slant = plane(Point3::new(1.5, 0.5, 1.5), Vec3::new(1.0, 1.0, 1.0));
    let halves = split(&bridge, &slant, TOL).expect("two parts");
    let sum: f64 = halves.above.iter().chain(&halves.below).map(volume).sum();
    assert!((sum - 5.0).abs() < 1e-12);
}

/// Each solid comes out by itself, with the cavity inside it and the faces it had.
#[test]
fn solids_come_apart_with_their_cavities() {
    let hollow = both(
        &block(2.0, 2.0, 2.0),
        &moved(&block(1.0, 1.0, 1.0), Vec3::splat(0.5)),
        BooleanOperator::Difference,
    );
    let pair = both(
        &hollow,
        &moved(&block(1.0, 1.0, 1.0), Vec3::X * 5.0),
        BooleanOperator::Union,
    );
    let mut parts = pair.solids();
    assert_eq!(parts.len(), 2);
    parts.sort_by_key(|(solid, _)| solid.topology().faces().len());
    assert!((volume(&parts[0].0) - 1.0).abs() < 1e-12);
    assert!((volume(&parts[1].0) - 7.0).abs() < 1e-12);
    assert_eq!(parts[1].0.topology().solids()[0].voids.len(), 1);
    let mut seen: Vec<usize> = parts
        .iter()
        .flat_map(|(_, faces)| faces)
        .map(|f| f.index())
        .collect();
    seen.sort_unstable();
    assert_eq!(seen, (0..18).collect::<Vec<_>>());
    for (part, faces) in &parts {
        for (face, was) in part.topology().faces().iter().zip(faces) {
            let old = &pair.topology().faces()[was.index()];
            assert_eq!(
                part.surfaces()[face.surface.unwrap().index()],
                pair.surfaces()[old.surface.unwrap().index()]
            );
        }
    }
}

/// Every face of a result lies on the surface of the face it is said to be a piece of.
#[test]
fn a_result_tells_where_its_faces_come_from() {
    let far = Vec3::new(6e5, 5.6e6, 200.0);
    for by in [Vec3::ZERO, far] {
        let body = moved(&block(4.0, 3.0, 1.0), by);
        let bar = extrude_profile_exact(&round(0.5), Vec3::Z, 3.0, TOL).expect("a bar");
        let bar = moved(&bar, by + Vec3::new(1.0, 1.0, -1.0));
        for operator in [
            BooleanOperator::Union,
            BooleanOperator::Difference,
            BooleanOperator::Intersection,
        ] {
            let (solid, _, sources) =
                boolean_with_sources(&body, &bar, operator, TOL).expect("a solid");
            assert_eq!(sources.len(), solid.topology().faces().len());
            for (face, source) in solid.topology().faces().iter().zip(&sources) {
                let of = if source.operand == axiolid_brep::Operand::Subject {
                    &body
                } else {
                    &bar
                };
                let theirs = of.topology().faces()[source.face.index()].surface.unwrap();
                let ours = &solid.surfaces()[face.surface.unwrap().index()];
                match (ours, &of.surfaces()[theirs.index()]) {
                    (Surface::Plane(a), Surface::Plane(b)) => {
                        assert!(a.frame.z.cross(b.frame.z).length() < 1e-12);
                        assert!((a.frame.origin - b.frame.origin).dot(b.frame.z).abs() < 1e-6);
                    }
                    (Surface::Cylinder(a), Surface::Cylinder(b)) => {
                        assert!((a.radius - b.radius).abs() < 1e-12)
                    }
                    other => panic!("{other:?}"),
                }
            }
        }
    }
}

#[test]
fn what_makes_no_feature_is_refused() {
    let body = block(4.0, 3.0, 1.0);
    let top = Point3::new(1.0, 1.0, 1.0);
    let down = -Vec3::Z;
    let refused = |hole: Hole| hole.cut(&body, TOL).unwrap_err();
    for hole in [
        Hole::through(top, down, 0.0),
        Hole::through(top, Vec3::ZERO, 0.1),
        Hole::blind(top, down, 0.1, -1.0),
        Hole::blind(top, down, 0.1, 0.2).entry(HoleEntry::Counterbore {
            radius: 0.2,
            depth: 0.2,
        }),
        Hole::through(top, down, 0.1).entry(HoleEntry::Counterbore {
            radius: 0.1,
            depth: 0.2,
        }),
        Hole::through(top, down, 0.1).entry(HoleEntry::Countersink {
            radius: 0.2,
            angle: PI,
        }),
        Hole::through(top, down, 0.1).pointed(2.0),
        Hole::blind(top, down, 0.1, 0.2).pointed(-1.0),
    ] {
        assert!(matches!(refused(hole), FormError::Invalid(_)), "{hole:?}");
    }
    // Away from the body, beside it, and from within it.
    assert_eq!(refused(Hole::through(top, Vec3::Z, 0.1)), FormError::Missed);
    assert_eq!(
        refused(Hole::blind(top + Vec3::Z, down, 0.1, 0.5)),
        FormError::Missed
    );
    assert_eq!(
        refused(Hole::through(Point3::new(-1.0, 1.0, 1.0), down, 0.1)),
        FormError::Missed
    );
    assert_eq!(
        refused(Hole::blind(top - Vec3::Z * 0.2, down, 0.1, 0.5)),
        FormError::Covered
    );
    // As wide as all of it.
    assert_eq!(
        refused(Hole::through(Point3::new(2.0, 1.5, 1.0), down, 9.0)),
        FormError::Missed
    );
    // Beside a round bar's top the mouth is in the open only from above it.
    let bar = extrude_profile_exact(&round(1.0), Vec3::Y, 4.0, TOL);
    assert!(bar.is_err());
    let floating = Sketch {
        profile: rectangle(1.0, 1.0),
        frame: Frame3 {
            origin: Point3::new(1.0, 1.0, 2.0),
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        },
        extent: Extent::Blind(1.0),
    };
    assert_eq!(floating.grow(&body, TOL).unwrap_err(), FormError::Missed);
    let through = Sketch {
        extent: Extent::Through,
        ..floating.clone()
    };
    assert!(matches!(
        through.grow(&body, TOL),
        Err(FormError::Invalid(_))
    ));
    // Half over the edge a boss down to the body has a side it does not close.
    let over = Sketch {
        profile: rectangle(1.0, 1.0),
        frame: Frame3 {
            origin: Point3::new(0.0, 1.0, 2.0),
            x: Vec3::X,
            y: Vec3::NEG_Y,
            z: down,
        },
        extent: Extent::ToNext,
    };
    assert_eq!(over.grow(&body, TOL).unwrap_err(), FormError::Open);
    let left = Frame3 {
        y: Vec3::Y,
        ..over.frame
    };
    assert!(matches!(
        Sketch {
            frame: left,
            ..over
        }
        .grow(&body, TOL),
        Err(FormError::Invalid(_))
    ));
}
