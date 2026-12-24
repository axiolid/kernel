//! Certified boundary distance between exact B-reps (#125, ledger row C18).
//!
//! Each expected distance is a closed form from the inputs. The fixtures put
//! the nearest points strictly inside faces -- on a cylinder wall away from
//! its seam and rims, on a disc cap away from its rim -- so the interval can
//! only close through the certified face-domain witnesses, not through edge
//! points.

use axiolid_brep::ExactBRep;
use axiolid_construct::boolean_exact::{boolean_arc_prisms_exact, ArcPrism};
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_core::{
    BooleanOperator, Frame2, Interval, Point2, Point3, Tolerance, Transform3, Vec2, Vec3,
};
use axiolid_curve::{Circle2, Curve2, Line2};
use axiolid_measure::{
    boundary_clearance, boundary_distance, one_sided_body_boundary_hausdorff, plan_overlap,
    BodyMeasureError, Clearance, FaceDomain, PlanOverlap,
};
use axiolid_overlay::ArcRing;
use axiolid_profile::{CircleProfile, Contour, ContourProfile, Profile, ProfileSegment};

fn tol() -> Tolerance {
    Tolerance::METRE
}

fn cylinder(radius: f64, height: f64) -> ExactBRep {
    extrude_profile_exact(
        &Profile::Circle(CircleProfile {
            radius,
            thickness: None,
        }),
        Vec3::Z,
        height,
        tol(),
    )
    .expect("a cylinder")
}

/// A prism over `corners` between `bottom` and `top`.
fn block(corners: &[Point2], bottom: f64, top: f64) -> ExactBRep {
    let prism = |scale: f64| {
        let centre = corners.iter().fold(Point2::ZERO, |sum, p| sum + *p) / corners.len() as f64;
        ArcPrism {
            section: ArcRing::from_points(
                &corners
                    .iter()
                    .map(|p| centre + (*p - centre) * scale)
                    .collect::<Vec<_>>(),
            ),
            bottom,
            top,
        }
    };
    boolean_arc_prisms_exact(
        &prism(1.0),
        &prism(2.0),
        BooleanOperator::Intersection,
        tol(),
    )
    .expect("a block")
}

fn contains(bounds: &axiolid_measure::DistanceBounds, expected: f64) {
    assert!(
        bounds.lower <= expected + 1e-12 && expected <= bounds.upper + 1e-12,
        "[{}, {}] must contain {expected}",
        bounds.lower,
        bounds.upper
    );
    // The witnesses are within rounding of the boundaries, which `upper`
    // includes (#439).
    let gap = (bounds.point_a - bounds.point_b).length();
    let magnitude = 1.0 + bounds.point_a.length() + bounds.point_b.length();
    assert!(gap <= bounds.upper && bounds.upper - gap < 1e-12 * magnitude);
}

#[test]
fn a_cylinder_wall_and_a_turned_block_close_on_the_wall_interior() {
    // Cylinder r = 1, z in [0, 4]. A 2 x 2 block turned 45 degrees, its
    // near face on the line at distance 3 from the axis along (1, 1)/sqrt2,
    // lifted to z in [1, 2]: the nearest wall points are at u = pi/4, away
    // from the seam and both rims. Distance 3 - 1 = 2.
    let n = Point2::new(1.0, 1.0) / 2.0_f64.sqrt();
    let t = Point2::new(-n.y, n.x);
    let corner = |a: f64, b: f64| n * a + t * b;
    let turned = block(
        &[
            corner(3.0, -1.0),
            corner(5.0, -1.0),
            corner(5.0, 1.0),
            corner(3.0, 1.0),
        ],
        1.0,
        2.0,
    );
    let bounds = boundary_distance(&cylinder(1.0, 4.0), &turned, 1e-9, tol()).expect("bounded");
    contains(&bounds, 2.0);
    assert!(
        bounds.upper - bounds.lower <= 1e-9,
        "interval [{}, {}] did not close",
        bounds.lower,
        bounds.upper
    );
    // The witness on the wall is not on an edge: not at a rim, not the seam.
    // A point up to ~6e-5 past z = 2 is still within 1e-9 of the distance
    // (the gap grows with the square of the overshoot), hence the slack.
    assert!(bounds.point_a.z > 1.0 - 1e-4 && bounds.point_a.z < 2.0 + 1e-4);
    assert!((bounds.point_a.x - n.x).abs() < 1e-4 && (bounds.point_a.y - n.y).abs() < 1e-4);
}

#[test]
fn a_block_over_a_disc_cap_closes_on_the_cap_interior() {
    // A 0.4 x 0.4 block hovering 0.5 over the centre of a radius-1 cap: the
    // nearest cap points are interior to the circular domain.
    let small = block(
        &[
            Point2::new(-0.2, -0.2),
            Point2::new(0.2, -0.2),
            Point2::new(0.2, 0.2),
            Point2::new(-0.2, 0.2),
        ],
        2.5,
        3.0,
    );
    let bounds = boundary_distance(&cylinder(1.0, 2.0), &small, 1e-9, tol()).expect("bounded");
    contains(&bounds, 0.5);
    assert!(bounds.upper - bounds.lower <= 1e-9);
}

#[test]
fn clearance_is_decided_only_when_the_interval_clears_the_limit() {
    let near = block(
        &[
            Point2::new(3.0, -1.0),
            Point2::new(4.0, -1.0),
            Point2::new(4.0, 1.0),
            Point2::new(3.0, 1.0),
        ],
        1.0,
        2.0,
    );
    let wall = cylinder(1.0, 4.0);
    // True distance 2 (seam side, but the answer is what matters here).
    let (_, below) = boundary_clearance(&wall, &near, 2.001, tol()).expect("decided");
    assert_eq!(below, Clearance::Below);
    let (_, above) = boundary_clearance(&wall, &near, 1.999, tol()).expect("decided");
    assert_eq!(above, Clearance::Above);
    // Exactly at the limit, no interval of positive width can clear it.
    let (bounds, at) = boundary_clearance(&wall, &near, 2.0, tol()).expect("bounded");
    assert_eq!(at, Clearance::Indeterminate, "{bounds:?}");
    contains(&bounds, 2.0);
}

#[test]
fn touching_boundaries_measure_zero() {
    let a = block(
        &[
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
            Point2::new(0.0, 1.0),
        ],
        0.0,
        1.0,
    );
    let b = block(
        &[
            Point2::new(1.0, 0.0),
            Point2::new(2.0, 0.0),
            Point2::new(2.0, 1.0),
            Point2::new(1.0, 1.0),
        ],
        0.0,
        1.0,
    );
    let bounds = boundary_distance(&a, &b, 1e-12, tol()).expect("bounded");
    assert_eq!(bounds.lower, 0.0);
    assert!(bounds.upper <= 1e-12, "{bounds:?}");
}

#[test]
fn two_parallel_columns_are_their_axis_gap_less_both_radii() {
    // Round columns r = 0.5 and r = 0.25 with axes 3 apart, both z in
    // [0, 3]: nearest points run along two facing generators.
    let column = |cx: f64, r: f64| {
        let ring = ArcRing::circle(Point2::new(cx, 1.0), r);
        let prism = |scale: f64| ArcPrism {
            section: ArcRing::circle(Point2::new(cx, 1.0), r * scale),
            bottom: 0.0,
            top: 3.0,
        };
        let _ = ring;
        boolean_arc_prisms_exact(
            &prism(1.0),
            &prism(2.0),
            BooleanOperator::Intersection,
            tol(),
        )
        .expect("a column")
    };
    // The nearest points form whole lines, so every slice along them is a
    // near-minimal pair and refinement converges slowly there: 1e-6 is the
    // accuracy asked of this case, not 1e-9 (see the module docs).
    let bounds =
        boundary_distance(&column(0.0, 0.5), &column(3.0, 0.25), 1e-6, tol()).expect("bounded");
    contains(&bounds, 3.0 - 0.75);
    assert!(bounds.upper - bounds.lower <= 1e-6, "{bounds:?}");
}

#[test]
fn a_torus_under_a_slab_closes_on_its_crown() {
    // A circle of radius 0.5 revolved about an axis 2 away (world y): a
    // torus whose crown is the ring y = 0.5. A slab above it, y in
    // [1.25, 1.5], spanning the whole torus in x and z: distance 0.75.
    use axiolid_construct::revolve_exact::revolve_profile_exact;
    use axiolid_core::Point3;
    let torus = revolve_profile_exact(
        &Profile::Circle(CircleProfile {
            radius: 0.5,
            thickness: None,
        }),
        Point3::new(-2.0, 0.0, 0.0),
        Vec3::Y,
        std::f64::consts::TAU,
        tol(),
    )
    .expect("a torus");
    // The slab: a 10 x 0.25 rectangle in (x, y), extruded along z through
    // the torus, which spans z in [-2.5, 2.5].
    let slab = {
        let prism = |scale: f64| ArcPrism {
            section: ArcRing::from_points(&[
                Point2::new(-2.0 - 5.0 * scale, 1.375 - 0.125 * scale),
                Point2::new(-2.0 + 5.0 * scale, 1.375 - 0.125 * scale),
                Point2::new(-2.0 + 5.0 * scale, 1.375 + 0.125 * scale),
                Point2::new(-2.0 - 5.0 * scale, 1.375 + 0.125 * scale),
            ]),
            bottom: -3.0,
            top: 3.0,
        };
        boolean_arc_prisms_exact(
            &prism(1.0),
            &prism(2.0),
            BooleanOperator::Intersection,
            tol(),
        )
        .expect("a slab")
    };
    let bounds = boundary_distance(&torus, &slab, 1e-9, tol()).expect("bounded");
    contains(&bounds, 0.75);
    assert!(bounds.upper - bounds.lower <= 1e-9, "{bounds:?}");
}

/// A 4 x 4 plate, z in [0, 1], with a round hole of radius 1.
fn holed_plate() -> ExactBRep {
    let quarter = std::f64::consts::FRAC_PI_2;
    let hole = Contour::new(
        (0..4)
            .map(|index| ProfileSegment {
                curve: Curve2::Circle(Circle2 {
                    frame: Frame2 {
                        origin: Point2::ZERO,
                        x: Vec2::X,
                        y: Vec2::Y,
                    },
                    radius: 1.0,
                }),
                domain: Interval::new(quarter * index as f64, quarter * (index + 1) as f64),
                same_sense: true,
            })
            .collect(),
    );
    let corners = [
        Point2::new(-2.0, -2.0),
        Point2::new(2.0, -2.0),
        Point2::new(2.0, 2.0),
        Point2::new(-2.0, 2.0),
    ];
    let outer = Contour::new(
        (0..4)
            .map(|i| ProfileSegment {
                curve: Curve2::Line(Line2 {
                    origin: corners[i],
                    direction: corners[(i + 1) % 4] - corners[i],
                }),
                domain: Interval::UNIT,
                same_sense: true,
            })
            .collect(),
    );
    extrude_profile_exact(
        &Profile::Contour(ContourProfile {
            outer,
            holes: vec![hole],
        }),
        Vec3::Z,
        1.0,
        tol(),
    )
    .expect("a plate with a hole")
}

#[test]
fn a_block_over_a_hole_measures_to_the_rim_not_the_opening() {
    // A 0.4 x 0.4 block hovering 0.5 over the hole's centre. The opening is closer
    // than anything on the plate and faces the block, so a witness taken inside
    // the hole would undercut the true distance: block corner to rim.
    let plate = holed_plate();
    let small = block(
        &[
            Point2::new(-0.2, -0.2),
            Point2::new(0.2, -0.2),
            Point2::new(0.2, 0.2),
            Point2::new(-0.2, 0.2),
        ],
        1.5,
        2.0,
    );
    let across = 1.0 - 0.2 * 2.0_f64.sqrt();
    let expected = (across * across + 0.25).sqrt();
    let bounds = boundary_distance(&plate, &small, 1e-6, tol()).expect("bounded");
    contains(&bounds, expected);
    assert!(bounds.upper - bounds.lower <= 1e-6, "{bounds:?}");
}

#[test]
fn a_far_block_is_found_on_a_wall_whose_centre_faces_away() {
    // The whole wall starts as one patch whose centre normal points along
    // -x, while the block sits 10 away along (1, 1)/sqrt2. The nearest wall
    // point (u = pi/4, mid-height) is inside that patch but not where its
    // centre normal points: the normal-cone test must count how far the
    // patch's normals turn, or it drops the patch holding the answer.
    let c = 10.0 / 2.0_f64.sqrt();
    let far = block(
        &[
            Point2::new(c - 0.1, c - 0.1),
            Point2::new(c + 0.1, c - 0.1),
            Point2::new(c + 0.1, c + 0.1),
            Point2::new(c - 0.1, c + 0.1),
        ],
        0.75,
        1.25,
    );
    let expected = (10.0 - 0.1 * 2.0_f64.sqrt()) - 1.0;
    let bounds = boundary_distance(&cylinder(1.0, 2.0), &far, 1e-6, tol()).expect("bounded");
    contains(&bounds, expected);
    assert!(bounds.upper - bounds.lower <= 1e-6, "{bounds:?}");
}

/// A georeferenced position: the margins the lower bounds carry scale with
/// the coordinates, so these fixtures sit where they are largest (#318).
const FAR_X: f64 = 450_000.0;
const FAR_Y: f64 = 5_600_000.0;

/// `bounds` contains `truth`, allowing the upper end the rounding of the
/// witnesses' coordinates (32 ulps of their magnitudes).
fn holds_far(bounds: &axiolid_measure::DistanceBounds, truth: f64) {
    let slack = 32.0 * f64::EPSILON * (bounds.point_a.length() + bounds.point_b.length());
    assert!(
        bounds.lower <= truth && truth <= bounds.upper + slack,
        "[{}, {}] must contain {truth} (slack {slack})",
        bounds.lower,
        bounds.upper
    );
}

/// A regular `n`-gon of circumradius 0.2 about `(cx, cy)`, counter-clockwise
/// from angle `start`; the first corner is `first` when given.
fn ngon(n: usize, cx: f64, cy: f64, start: f64, first: Option<Point2>) -> Vec<Point2> {
    (0..n)
        .map(|k| {
            if let (0, Some(p)) = (k, first) {
                return p;
            }
            let theta = start + core::f64::consts::TAU * k as f64 / n as f64;
            Point2::new(cx + 0.2 * theta.cos(), cy + 0.2 * theta.sin())
        })
        .collect()
}

#[test]
fn regular_prisms_far_from_the_origin_close_as_at_the_origin() {
    for n in [8_usize, 32, 128] {
        for (x, y) in [(0.0, 0.0), (FAR_X, FAR_Y)] {
            let a_corners = ngon(n, x, y, 0.0, None);
            let b_corners = ngon(
                n,
                x + 1.1,
                y,
                core::f64::consts::PI,
                Some(Point2::new(x + 1.1 - 0.2, y)),
            );
            // The facing corners are the nearest points of the two prisms.
            let truth = b_corners[0].x - a_corners[0].x;
            let a = block(&a_corners, 0.0, 3.0);
            let b = block(&b_corners, 0.0, 3.0);
            let bounds = boundary_distance(&a, &b, 1e-6, tol()).expect("bounded");
            holds_far(&bounds, truth);
            assert!(
                bounds.upper - bounds.lower <= 1e-6,
                "n = {n} at ({x}, {y}): [{}, {}] did not close",
                bounds.lower,
                bounds.upper
            );
        }
    }
}

fn wall_and_column() -> (ExactBRep, ExactBRep, f64) {
    let rect = |x0: f64, x1: f64, y0: f64, y1: f64| {
        [
            Point2::new(x0, y0),
            Point2::new(x1, y0),
            Point2::new(x1, y1),
            Point2::new(x0, y1),
        ]
    };
    let wall = block(&rect(FAR_X, FAR_X + 4.0, FAR_Y, FAR_Y + 0.25), 0.0, 3.0);
    let column = block(
        &rect(FAR_X + 4.3, FAR_X + 4.8, FAR_Y, FAR_Y + 0.5),
        0.0,
        3.0,
    );
    // The gap between the x coordinates as stored: exact, unlike 0.3.
    (wall, column, (FAR_X + 4.3) - (FAR_X + 4.0))
}

#[test]
fn a_wall_and_a_column_far_from_the_origin_close_as_at_the_origin() {
    let (wall, column, truth) = wall_and_column();
    let bounds = boundary_distance(&wall, &column, 1e-6, tol()).expect("bounded");
    holds_far(&bounds, truth);
    assert!(
        bounds.upper - bounds.lower <= 1e-6,
        "[{}, {}] did not close",
        bounds.lower,
        bounds.upper
    );
}

#[test]
fn clearance_far_from_the_origin_is_decided() {
    let (wall, column, truth) = wall_and_column();
    let (_, below) = boundary_clearance(&wall, &column, truth + 1e-6, tol()).expect("decided");
    assert_eq!(below, Clearance::Below);
    let (_, above) = boundary_clearance(&wall, &column, truth - 1e-6, tol()).expect("decided");
    assert_eq!(above, Clearance::Above);
    let (_, exact) = boundary_clearance(&wall, &column, truth, tol()).expect("decided");
    assert_eq!(exact, Clearance::Indeterminate);
}

/// Corners of `[x0, x1] x [y0, y1]`, moved to the georeferenced position.
fn site_rect(x0: f64, x1: f64, y0: f64, y1: f64) -> [Point2; 4] {
    [(x0, y0), (x1, y0), (x1, y1), (x0, y1)].map(|(x, y)| Point2::new(FAR_X + x, FAR_Y + y))
}

/// A strip of overlap 3 mm wide is shown at a site's coordinates, where the
/// margin was once 5.6 mm (#440).
#[test]
fn a_thin_plan_overlap_is_shown_far_from_the_origin() {
    let a = block(&site_rect(0.0, 4.0, 0.0, 1.0), 0.0, 3.0);
    let b = block(&site_rect(1.0, 3.0, 0.997, 2.0), 5.0, 6.0);
    let found = plan_overlap(&a, &b, tol()).expect("decided");
    let PlanOverlap::Overlapping { at } = found else {
        panic!("{found:?}");
    };
    assert!(at.y > FAR_Y + 0.997 && at.y < FAR_Y + 1.0, "{at:?}");
}

/// Points a millimetre either side of a trim are decided on a face charted in
/// a site's coordinates (#440).
#[test]
fn a_face_domain_decides_beside_its_trim_far_from_the_origin() {
    let slab = block(&site_rect(0.0, 4.0, 0.0, 2.0), 0.0, 1.0);
    let topology = slab.topology();
    let mut decided = 0;
    for index in 0..topology.faces().len() {
        let face = topology.face_id_at(index).unwrap();
        let domain = FaceDomain::new(&slab, face, tol())
            .expect("a domain")
            .expect("classifiable");
        let (lo, hi) = domain.bounds();
        let mid = (lo + hi) * 0.5;
        for (at, inside) in [
            (Point2::new(mid.x + 0.01, lo.y + 1e-3), true),
            (Point2::new(mid.x + 0.01, hi.y - 1e-3), true),
            (Point2::new(mid.x + 0.01, lo.y - 1e-3), false),
            (Point2::new(mid.x + 0.01, hi.y + 1e-3), false),
        ] {
            let found = domain.contains(at).expect("evaluates");
            assert_eq!(found, Some(inside), "face {index} at {at:?}");
            decided += usize::from(lo.abs().max_element() > 1e5);
        }
    }
    assert!(decided > 0, "no face is charted in site coordinates");
}

/// Items of a body that sink 3 mm into each other are refused at a site's
/// coordinates as at the origin, and one that clears another's box by 3 mm is
/// not taken for its cavity (#440).
#[test]
fn a_bodys_items_are_laid_out_far_from_the_origin_as_at_the_origin() {
    let probe = [block(&site_rect(10.0, 11.0, 0.0, 1.0), 0.0, 3.0)];
    let sunk = [
        block(&site_rect(0.0, 1.0, 0.0, 1.0), 0.0, 3.0),
        block(&site_rect(0.0, 1.0, 0.997, 2.0), 0.0, 3.0),
    ];
    let found = one_sided_body_boundary_hausdorff(&sunk, &probe, 1e-2, tol());
    assert!(
        matches!(found, Err(BodyMeasureError::ItemsOverlap { .. })),
        "{found:?}"
    );
    let ell = [
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 1.0),
        (1.0, 1.0),
        (1.0, 4.0),
        (0.0, 4.0),
    ]
    .map(|(x, y)| Point2::new(FAR_X + x, FAR_Y + y));
    let ell = boolean_arc_prisms_exact(
        &ArcPrism {
            section: ArcRing::from_points(&ell),
            bottom: 0.0,
            top: 3.0,
        },
        &ArcPrism {
            section: ArcRing::from_points(&site_rect(-1.0, 5.0, -1.0, 5.0)),
            bottom: 0.0,
            top: 3.0,
        },
        BooleanOperator::Intersection,
        tol(),
    )
    .expect("an L");
    let nested = [ell, block(&site_rect(1.1, 3.9, 1.1, 4.003), 0.0, 3.0)];
    one_sided_body_boundary_hausdorff(&nested, &probe, 1e-2, tol()).expect("two items apart");
}

/// Pseudo-random numbers in `[0, 1)`, the same on every run.
fn random(seed: u64) -> impl FnMut() -> f64 {
    let mut s = seed;
    move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1_u64 << 53) as f64
    }
}

fn placed(brep: &ExactBRep, transform: Transform3) -> ExactBRep {
    brep.transformed(&transform).expect("a placed solid")
}

fn moved(brep: &ExactBRep, by: Vec3) -> ExactBRep {
    placed(brep, Transform3::from_translation(by))
}

/// A ball about the origin, its poles on the y axis.
fn ball(radius: f64) -> ExactBRep {
    let half = core::f64::consts::FRAC_PI_2;
    let segments = vec![
        ProfileSegment {
            curve: Curve2::Circle(Circle2 {
                frame: Frame2 {
                    origin: Point2::ZERO,
                    x: Vec2::X,
                    y: Vec2::Y,
                },
                radius,
            }),
            domain: Interval::new(-half, half),
            same_sense: true,
        },
        ProfileSegment {
            curve: Curve2::Line(Line2 {
                origin: Point2::new(0.0, radius),
                direction: Vec2::NEG_Y,
            }),
            domain: Interval::new(0.0, 2.0 * radius),
            same_sense: true,
        },
    ];
    let profile = Profile::Contour(ContourProfile {
        outer: Contour { segments },
        holes: Vec::new(),
    });
    revolve_profile_exact(
        &profile,
        Point3::ZERO,
        Vec3::Y,
        core::f64::consts::TAU,
        tol(),
    )
    .expect("a ball")
}

/// Tangent round surfaces meet along a line, each slice of which is a nearest
/// pair: they close on the point their axes name (#446). The first pair is the
/// issue's, at `[0, 9.2e-5]` after the step budget before.
#[test]
fn tangent_columns_at_a_site_close() {
    let column = |x: f64, y: f64, z: (f64, f64), r: f64| {
        moved(&cylinder(r, z.1 - z.0), Vec3::new(x, y, z.0))
    };
    let a = column(
        600_001.859_540_733_2,
        5_600_002.652_789_114,
        (0.2904, 2.1986),
        0.324_476_183_741_353_45,
    );
    let b = column(
        600_000.171_875_409_7,
        5_600_003.323_438_107,
        (0.0087, 1.1042),
        1.491_559_045_389_294_6,
    );
    let bounds = boundary_distance(&a, &b, 1e-6, tol()).expect("bounded");
    assert!(bounds.lower == 0.0 && bounds.upper <= 1e-6, "{bounds:?}");

    let mut next = random(0x9e37_79b9_7f4a_7c15);
    for case in 0..100 {
        let (ra, rb) = (0.2 + 1.5 * next(), 0.2 + 1.5 * next());
        let angle = 6.3 * next();
        // Beside each other, or one inside the other's round.
        let apart = if case % 4 == 0 && (ra - rb).abs() > 0.1 {
            (ra - rb).abs()
        } else {
            ra + rb
        };
        let (x, y) = (600_000.0 + 3.0 * next(), 5_600_000.0 + 3.0 * next());
        let a = column(x, y, (0.3 * next(), 1.5 + next()), ra);
        let b = column(
            x + apart * angle.cos(),
            y + apart * angle.sin(),
            (0.3 * next(), 1.5 + next()),
            rb,
        );
        let bounds = boundary_distance(&a, &b, 1e-6, tol()).expect("bounded");
        assert!(
            bounds.lower == 0.0 && bounds.upper <= 1e-6,
            "{case}: {bounds:?}"
        );
    }
}

/// The other pairs of round and flat faces: a column along a wall, crossed
/// columns, balls against a ball, a column and a wall. A gap a hundredth of a
/// millimetre wide is no touch.
#[test]
fn round_faces_that_touch_are_told_from_ones_that_do_not() {
    let turn = Transform3::from_rotation_y(0.4) * Transform3::from_rotation_x(1.1);
    let lying = |r: f64| {
        placed(
            &moved(&cylinder(r, 4.3), Vec3::new(0.0, 0.0, -1.7)),
            Transform3::from_rotation_x(0.9),
        )
    };
    let wall = block(
        &[
            Point2::new(0.0, -3.0),
            Point2::new(0.4, -3.0),
            Point2::new(0.4, 3.0),
            Point2::new(0.0, 3.0),
        ],
        -3.0,
        3.0,
    );
    let post = || moved(&cylinder(0.3, 3.9), Vec3::new(0.0, 0.0, -2.3));
    // Each second solid moved along x to touch the first at `at`.
    let pairs = [
        ("column, wall", post(), wall.clone(), 0.3),
        ("ball, wall", ball(0.5), wall, 0.5),
        ("crossed columns", post(), lying(0.2), 0.5),
        ("ball, column", ball(0.5), lying(0.2), 0.7),
        ("balls", ball(0.5), ball(0.25), 0.75),
        ("ball in ball", ball(0.5), ball(0.25), 0.25),
    ];
    for (name, first, second, at) in pairs {
        for gap in [0.0, 1e-5] {
            let far = Vec3::new(120.0, -340.0, 20.0);
            let pose = |solid: &ExactBRep, by: f64| {
                let along = Transform3::from_translation(Vec3::X * by);
                placed(solid, Transform3::from_translation(far) * turn * along)
            };
            let bounds =
                boundary_distance(&pose(&first, 0.0), &pose(&second, at + gap), 1e-6, tol())
                    .expect("bounded");
            // Inside, a step away from the wall on one side is one towards it on
            // the other.
            assert!(
                bounds.upper >= if name == "ball in ball" { 0.0 } else { gap },
                "{name}: {bounds:?}"
            );
            if gap == 0.0 {
                // Found where the axes say it is, not closed in on.
                assert!(
                    bounds.lower == 0.0 && bounds.upper <= 1e-10,
                    "{name}: {bounds:?}"
                );
            }
        }
    }
}

/// Boxes apart by a hair both ways, along an edge and at a corner: no one
/// direction shows it, and the faces beside the edge bound below it whatever
/// their patches' size (#446).
#[test]
fn boxes_corner_to_corner_close() {
    let unit = block(&[Point2::ZERO, Point2::X, Point2::ONE, Point2::Y], 0.0, 1.0);
    let turn = Transform3::from_rotation_z(0.3) * Transform3::from_rotation_x(0.7);
    for (e, accuracy) in [(1e-10, 1e-12), (1e-6, 1e-9), (0.01, 1e-9)] {
        for pose in [Transform3::IDENTITY, turn] {
            for (by, truth) in [
                (Vec3::new(1.0 + e, 1.0 + e, 0.0), 2.0_f64.sqrt()),
                (Vec3::new(1.0 + e, 1.0 + e, 0.25), 2.0_f64.sqrt()),
                (Vec3::new(1.0 + e, 1.0 + e, 1.0 + e), 3.0_f64.sqrt()),
            ] {
                let a = placed(&unit, pose);
                let b = placed(&unit, pose * Transform3::from_translation(by));
                let bounds = boundary_distance(&a, &b, accuracy, tol()).expect("bounded");
                assert!(
                    bounds.upper - bounds.lower <= accuracy,
                    "{e} {by:?}: {bounds:?}"
                );
                assert!(
                    bounds.lower <= truth * e + 1e-15 && truth * e <= bounds.upper + 1e-15,
                    "{e} {by:?}: {bounds:?}"
                );
            }
        }
    }
}

/// Round faces whose surfaces touch beside the faces: columns end to end past
/// each other, and a column over the edge of a wall. The distance is what the
/// faces leave.
#[test]
fn a_touch_beside_the_faces_is_none() {
    let low = cylinder(0.5, 1.0);
    let high = moved(&cylinder(0.3, 1.0), Vec3::new(0.8, 0.0, 1.5));
    let bounds = boundary_distance(&low, &high, 1e-4, tol()).expect("bounded");
    contains(&bounds, 0.5);
    assert!(bounds.upper - bounds.lower <= 1e-4, "{bounds:?}");
    let wall = block(
        &[
            Point2::new(0.5, 0.25),
            Point2::new(0.7, 0.25),
            Point2::new(0.7, 1.0),
            Point2::new(0.5, 1.0),
        ],
        0.0,
        1.0,
    );
    // A ball that stands on the plate's top but for the hole under it.
    let hovering = moved(&ball(0.4), Vec3::new(0.3, 0.1, 1.4));
    let truth = (1.0 - 0.1_f64.sqrt()).hypot(0.4) - 0.4;
    let bounds = boundary_distance(&holed_plate(), &hovering, 1e-5, tol()).expect("bounded");
    contains(&bounds, truth);
    assert!(bounds.upper - bounds.lower <= 1e-5, "{bounds:?}");

    let truth = 0.5_f64.hypot(0.25) - 0.5;
    let bounds = boundary_distance(&low, &wall, 1e-5, tol()).expect("bounded");
    contains(&bounds, truth);
    assert!(bounds.upper - bounds.lower <= 1e-5, "{bounds:?}");
}

/// Two balls apart close from either side: each patch's own normal counts
/// whichever solid it is on.
#[test]
fn round_solids_apart_close_in_either_order() {
    let (small, large) = (ball(0.2), ball(1.5));
    let away = moved(&small, Vec3::new(1.2, 0.9, 1.6));
    let truth = (1.2_f64 * 1.2 + 0.9 * 0.9 + 1.6 * 1.6).sqrt() - 1.7;
    for (a, b) in [(&away, &large), (&large, &away)] {
        let bounds = boundary_distance(a, b, 1e-9, tol()).expect("bounded");
        contains(&bounds, truth);
        assert!(bounds.upper - bounds.lower <= 1e-9, "{bounds:?}");
    }
}
