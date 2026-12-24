//! Fillets and chamfers (#121), each solid closed, consistent and of the volume known in closed form.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use axiolid_brep::ExactBRep;
use axiolid_brep_audit::geometric_audit;
use axiolid_brep_boolean::blend::{blend_edges, Blend};
use axiolid_brep_boolean::boolean;
use axiolid_brep_boolean::form::{FormError, Formed};
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_core::{
    BooleanOperator, Frame2, Interval, Mat3, Point2, Point3, Tolerance, Transform3, Vec2, Vec3,
};
use axiolid_curve::{Circle2, Curve2, Line2};
use axiolid_measure::exact_properties;
use axiolid_profile::{
    CircleProfile, Contour, ContourProfile, Profile, ProfileSegment, RectangleProfile,
};
use axiolid_surface::Surface;
use axiolid_topology::EdgeId;

const TOL: Tolerance = Tolerance::METRE;

fn prism(profile: &Profile, height: f64) -> ExactBRep {
    extrude_profile_exact(profile, Vec3::Z, height, TOL).expect("a prism")
}

fn rectangle(x: f64, y: f64, corner: Option<f64>) -> Profile {
    Profile::Rectangle(RectangleProfile {
        x,
        y,
        thickness: None,
        outer_radius: corner,
        inner_radius: None,
    })
}

fn round(radius: f64) -> ExactBRep {
    prism(
        &Profile::Circle(CircleProfile {
            radius,
            thickness: None,
        }),
        2.0,
    )
}

fn moved(solid: &ExactBRep, by: Vec3) -> ExactBRep {
    solid
        .transformed(&Transform3::from_translation(by))
        .expect("moved")
}

/// A block from the origin.
fn block(x: f64, y: f64, z: f64) -> ExactBRep {
    moved(
        &prism(&rectangle(x, y, None), z),
        Vec3::new(x / 2.0, y / 2.0, 0.0),
    )
}

fn both(a: &ExactBRep, b: &ExactBRep, operator: BooleanOperator) -> ExactBRep {
    boolean(a, b, operator, TOL).expect("a solid")
}

fn line(from: Point2, to: Point2) -> ProfileSegment {
    ProfileSegment {
        curve: Curve2::Line(Line2 {
            origin: from,
            direction: to - from,
        }),
        domain: Interval::new(0.0, 1.0),
        same_sense: true,
    }
}

fn arc(centre: Point2, radius: f64, from: f64, to: f64) -> ProfileSegment {
    ProfileSegment {
        curve: Curve2::Circle(Circle2 {
            frame: Frame2 {
                origin: centre,
                x: Vec2::X,
                y: Vec2::Y,
            },
            radius,
        }),
        domain: Interval::new(from, to),
        same_sense: true,
    }
}

fn contour(segments: Vec<ProfileSegment>) -> Profile {
    Profile::Contour(ContourProfile {
        outer: Contour::new(segments),
        holes: Vec::new(),
    })
}

fn volume(solid: &ExactBRep) -> f64 {
    let health = geometric_audit(solid, TOL);
    assert!(health.is_consistent(), "{:?}", health.defects());
    assert!(axiolid_topology::audit_brep(solid.topology()).is_closed_manifold());
    exact_properties(solid, TOL)
        .expect("measurable")
        .signed_volume
}

/// The edges whose middle, between their ends, satisfies something; all the way round, the end itself.
fn edges(solid: &ExactBRep, pick: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    let topology = solid.topology();
    let at = |v: axiolid_topology::VertexId| topology.vertices()[v.index()].position;
    let all = (0..topology.edges().len()).filter(|&k| {
        let edge = &topology.edges()[k];
        pick(at(edge.start).midpoint(at(edge.end)))
    });
    all.filter_map(|k| topology.edge_id_at(k)).collect()
}

fn check(made: Result<Formed, FormError>, want: f64, faces: usize) -> ExactBRep {
    let made = made.expect("a blend");
    let got = volume(&made.solid);
    assert!(
        (got - want).abs() < 1e-9 * want.max(1.0),
        "{got} for {want}"
    );
    assert_eq!(made.faces.len(), faces);
    made.solid
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

/// What a fillet takes from a right angle.
fn corner(r: f64) -> f64 {
    r * r * (1.0 - PI / 4.0)
}

/// What a fillet takes round a rim of a radius, the piece outside of a circle `rim` in.
fn rim(radius: f64, r: f64) -> f64 {
    TAU * (radius * corner(r) - r * r * r * (5.0 / 6.0 - PI / 4.0))
}

#[test]
fn one_edge_of_a_block() {
    let body = block(4.0, 3.0, 2.0);
    let one = edges(&body, |p| near(p.x, 0.0) && near(p.y, 0.0));
    assert_eq!(one.len(), 1);
    check(
        blend_edges(&body, &one, Blend::Fillet(0.5), TOL),
        24.0 - 2.0 * corner(0.5),
        1,
    );
    check(
        blend_edges(&body, &one, Blend::Chamfer(0.5), TOL),
        24.0 - 2.0 * 0.125,
        1,
    );
    // Up to the whole face, and not beyond.
    check(
        blend_edges(&body, &one, Blend::Fillet(2.9), TOL),
        24.0 - 2.0 * corner(2.9),
        1,
    );
    assert_eq!(
        blend_edges(&body, &one, Blend::Fillet(3.1), TOL).unwrap_err(),
        FormError::TooLarge
    );
    assert_eq!(
        blend_edges(&body, &one, Blend::Chamfer(3.5), TOL).unwrap_err(),
        FormError::TooLarge
    );
    // A wall stands in the way along some of the edge: the tool's side would show in it.
    let wall = moved(&block(1.0, 1.0, 1.0), Vec3::new(0.2, 1.0, 2.0));
    let walled = both(&body, &wall, BooleanOperator::Union);
    let top = edges(&walled, |p| near(p.x, 0.0) && near(p.z, 2.0));
    assert_eq!(top.len(), 1);
    check(
        blend_edges(&walled, &top, Blend::Fillet(0.1), TOL),
        25.0 - 3.0 * corner(0.1),
        1,
    );
    assert_eq!(
        blend_edges(&walled, &top, Blend::Fillet(0.5), TOL).unwrap_err(),
        FormError::TooLarge
    );
    // A long edge, turned and moved.
    let turn = Transform3::from_mat3_translation(
        Mat3::from_axis_angle(Vec3::new(3.0, 1.0, 2.0).normalize(), 2.1),
        Vec3::new(-30.0, 12.0, 5.0),
    );
    let turned = body.transformed(&turn).expect("turned");
    let back = turn.inverse();
    let one = edges(&turned, |p| {
        let p = back.transform_point3(p);
        near(p.y, 3.0) && near(p.z, 2.0)
    });
    check(
        blend_edges(&turned, &one, Blend::Fillet(0.5), TOL),
        24.0 - 4.0 * corner(0.5),
        1,
    );
}

/// Every edge: twelve cylinders and eight balls, as a ball's sweep through a smaller block.
#[test]
fn a_block_rounded_all_over() {
    let body = block(4.0, 3.0, 2.0);
    let all = edges(&body, |_| true);
    assert_eq!(all.len(), 12);
    let r = 0.4;
    let [a, b, c] = [4.0 - 2.0 * r, 3.0 - 2.0 * r, 2.0 - 2.0 * r];
    let want = a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r * r * r;
    let made = check(blend_edges(&body, &all, Blend::Fillet(r), TOL), want, 20);
    assert_eq!(made.topology().faces().len(), 26);
    let balls = made.topology().faces().iter().filter(|f| {
        matches!(
            made.surfaces()[f.surface.unwrap().index()],
            Surface::Sphere(_)
        )
    });
    assert_eq!(balls.count(), 8);
    // Bevelled, and with only the four edges of the top, mitred.
    let top = edges(&body, |p| near(p.z, 2.0));
    let d = 0.3;
    check(
        blend_edges(&body, &top, Blend::Chamfer(d), TOL),
        24.0 - (14.0 * d * d / 2.0 - 4.0 * d * d * d / 3.0),
        4,
    );
}

/// A leaning corner: three edges of a wedge, whose faces meet at other than right angles.
#[test]
fn a_ball_in_a_leaning_corner() {
    let (p, q, s) = (Point2::ZERO, Point2::new(4.0, 0.0), Point2::new(1.5, 3.0));
    let body = prism(&contour(vec![line(p, q), line(q, s), line(s, p)]), 3.0);
    let r = 0.3;
    let at = Point3::new(0.0, 0.0, 3.0);
    let three: Vec<EdgeId> = {
        let topology = body.topology();
        let there = |v: axiolid_topology::VertexId| {
            topology.vertices()[v.index()].position.distance(at) < 1e-9
        };
        (0..topology.edges().len())
            .filter(|&k| there(topology.edges()[k].start) || there(topology.edges()[k].end))
            .filter_map(|k| topology.edge_id_at(k))
            .collect()
    };
    let made = blend_edges(&body, &three, Blend::Fillet(r), TOL).expect("a corner");
    assert_eq!(made.faces.len(), 4);
    let _ = volume(&made.solid);
    // The ball touches the three faces: its centre is that far from each.
    let centre = made.solid.surfaces().iter().find_map(|s| match s {
        Surface::Sphere(s) => Some(s.frame.origin),
        _ => None,
    });
    let centre = centre.expect("a ball");
    assert!(near(centre.z, 3.0 - r) && near(centre.y, r));
    assert!(near(s.normalize().perp_dot(centre.truncate()), -r));
}

/// Rims: the ends of a pin, the mouths of a hole, a boss on a plate.
#[test]
fn round_edges() {
    let pin = round(1.0);
    let r = 0.25;
    let rims = edges(&pin, |p| {
        near(p.truncate().length(), 1.0) && (near(p.z, 0.0) || near(p.z, 2.0))
    });
    assert_eq!(rims.len(), 2);
    check(
        blend_edges(&pin, &rims, Blend::Fillet(r), TOL),
        TAU - 2.0 * rim(1.0, r),
        2,
    );
    let bevel = PI * (1.0 * r * r - r * r * r / 3.0);
    check(
        blend_edges(&pin, &rims, Blend::Chamfer(r), TOL),
        TAU - 2.0 * bevel,
        2,
    );

    let plate = moved(&prism(&rectangle(4.0, 4.0, None), 1.0), Vec3::Z * 0.5);
    let holed = both(
        &plate,
        &moved(&pin, Vec3::ZERO),
        BooleanOperator::Difference,
    );
    let mouths = edges(&holed, |p| {
        near(p.truncate().length(), 1.0) && (near(p.z, 0.5) || near(p.z, 1.5))
    });
    assert_eq!(mouths.len(), 2);
    let out = TAU * (corner(r) + r * r * r * (5.0 / 6.0 - PI / 4.0));
    check(
        blend_edges(&holed, &mouths, Blend::Fillet(r), TOL),
        16.0 - PI - 2.0 * out,
        2,
    );

    let boss = both(&plate, &pin, BooleanOperator::Union);
    let whole = volume(&boss);
    let foot = edges(&boss, |p| {
        near(p.truncate().length(), 1.0) && near(p.z, 1.5)
    });
    check(
        blend_edges(&boss, &foot, Blend::Fillet(r), TOL),
        whole + out,
        1,
    );
}

/// One edge of a rounded plate's top brings the seven others, lines and arcs in turn.
#[test]
fn a_smooth_chain_goes_all_the_way_round() {
    let plate = prism(&rectangle(4.0, 3.0, Some(0.8)), 1.0);
    let whole = volume(&plate);
    let r = 0.3;
    let one = edges(&plate, |p| {
        near(p.x, 0.0) && near(p.y, 1.5) && near(p.z, 1.0)
    });
    assert_eq!(one.len(), 1);
    let straight = 2.0 * (4.0 + 3.0 - 4.0 * 0.8);
    check(
        blend_edges(&plate, &one, Blend::Fillet(r), TOL),
        whole - straight * corner(r) - rim(0.8, r),
        8,
    );
    // As large as the corners the blend closes there in a point: no more than that fits.
    assert!(blend_edges(&plate, &one, Blend::Fillet(0.9), TOL).is_err());
}

/// Concave edges: the inside of an angle, and a pocket's floor with its corners.
#[test]
fn hollow_edges_are_filled() {
    let angle = both(
        &block(3.0, 2.0, 1.0),
        &block(1.0, 2.0, 3.0),
        BooleanOperator::Union,
    );
    let inner = edges(&angle, |p| near(p.x, 1.0) && near(p.z, 1.0));
    assert_eq!(inner.len(), 1);
    check(
        blend_edges(&angle, &inner, Blend::Fillet(0.5), TOL),
        10.0 + 2.0 * corner(0.5),
        1,
    );
    check(
        blend_edges(&angle, &inner, Blend::Chamfer(0.5), TOL),
        10.0 + 0.25,
        1,
    );

    let tray = both(
        &block(4.0, 3.0, 2.0),
        &moved(&block(3.0, 2.0, 2.0), Vec3::new(0.5, 0.5, 0.5)),
        BooleanOperator::Difference,
    );
    let r = 0.25;
    let floor = edges(&tray, |p| {
        near(p.z, 0.5) && p.x > 0.4 && p.x < 3.6 && p.y > 0.4 && p.y < 2.6
    });
    assert_eq!(floor.len(), 4);
    let mitre = {
        // Along each edge less where two meet: the corner's piece counted once.
        let twice = r * r * r * (5.0 / 3.0 - FRAC_PI_2);
        10.0 * corner(r) - 4.0 * twice
    };
    check(
        blend_edges(&tray, &floor, Blend::Fillet(r), TOL),
        15.0 + mitre,
        4,
    );
    let mut hollow = floor;
    hollow.extend(edges(&tray, |p| {
        near(p.z, 1.25) && p.x > 0.4 && p.x < 3.6 && p.y > 0.4 && p.y < 2.6
    }));
    assert_eq!(hollow.len(), 8);
    // At each lower corner a cube less an eighth of a ball, and the edges shorter by that.
    let ball = r * r * r * (1.0 - PI / 6.0);
    let long = 10.0 - 8.0 * r + 4.0 * (1.5 - r);
    check(
        blend_edges(&tray, &hollow, Blend::Fillet(r), TOL),
        15.0 + long * corner(r) + 4.0 * ball,
        12,
    );
}

/// Edges between a flat and a round face, and one that runs into a wall.
#[test]
fn flats_and_walls() {
    // Two thirds of a round bar: a flat a third of the way out.
    let half = (1.0_f64 / 3.0).acos();
    let (from, to) = (Vec2::from_angle(half), Vec2::from_angle(-half));
    let bar = prism(
        &contour(vec![
            arc(Point2::ZERO, 1.0, half, TAU - half),
            line(to, from),
        ]),
        2.0,
    );
    let whole = volume(&bar);
    let sharp = edges(&bar, |p| near(p.z, 1.0) && near(p.x, 1.0 / 3.0));
    assert_eq!(sharp.len(), 2);
    let r = 0.2;
    // The ball's centre: so far from the flat, and so far within the bar.
    let centre = Point2::new(
        1.0 / 3.0 - r,
        ((1.0 - r) * (1.0 - r) - (1.0_f64 / 3.0 - r).powi(2)).sqrt(),
    );
    let on = centre.normalize();
    let foot = Point2::new(1.0 / 3.0, centre.y);
    let area = {
        // Triangle edge, foot, centre and the like: the outline's area by its parts.
        let polygon = [from, on, centre, foot];
        let flat = 0.5
            * (0..4)
                .map(|k| polygon[k].perp_dot(polygon[(k + 1) % 4]))
                .sum::<f64>()
                .abs();
        let bulge = from.angle_to(on).abs();
        let sector = (on - centre).angle_to(foot - centre).abs();
        flat + 0.5 * (bulge - bulge.sin()) - 0.5 * r * r * sector
    };
    check(
        blend_edges(&bar, &sharp, Blend::Fillet(r), TOL),
        whole - 4.0 * area,
        2,
    );

    // A block against a wall: its long edge ends there, and the blend with it.
    let body = both(
        &moved(&block(1.0, 6.0, 6.0), -Vec3::X),
        &moved(&block(3.0, 2.0, 2.0), Vec3::new(0.0, 2.0, 0.0)),
        BooleanOperator::Union,
    );
    let whole = volume(&body);
    let long = edges(&body, |p| near(p.y, 2.0) && near(p.z, 2.0));
    assert_eq!(long.len(), 1);
    check(
        blend_edges(&body, &long, Blend::Fillet(0.4), TOL),
        whole - 3.0 * corner(0.4),
        1,
    );
}

#[test]
fn what_cannot_be_blended_is_refused() {
    let body = block(4.0, 3.0, 2.0);
    let one = edges(&body, |p| near(p.x, 0.0) && near(p.y, 0.0));
    let invalid = |r: Result<Formed, FormError>| {
        assert!(
            matches!(r, Err(FormError::Invalid(_))),
            "{:?}",
            r.map(|m| m.faces.len())
        )
    };
    invalid(blend_edges(&body, &[], Blend::Fillet(0.1), TOL));
    invalid(blend_edges(&body, &one, Blend::Fillet(0.0), TOL));
    invalid(blend_edges(&body, &one, Blend::Chamfer(f64::NAN), TOL));
    // Where a flat goes over into a rounded corner there is no edge to blend, nor along a seam.
    let plate = prism(&rectangle(4.0, 3.0, Some(0.8)), 1.0);
    let smooth = edges(&plate, |p| near(p.z, 0.5));
    invalid(blend_edges(&plate, &smooth[..1], Blend::Fillet(0.1), TOL));
    // Three convex edges and a hollow one meet at the foot of a step.
    let step = both(
        &block(3.0, 2.0, 1.0),
        &block(1.0, 1.0, 3.0),
        BooleanOperator::Union,
    );
    let mixed = edges(&step, |p| {
        near(p.z, 1.0) && near(p.y, 1.0) && p.x < 1.0 || near(p.x, 1.0) && near(p.y, 1.0)
    });
    assert_eq!(mixed.len(), 2);
    invalid(blend_edges(&step, &mixed, Blend::Fillet(0.1), TOL));
}

const RIMS: usize = 40;

struct Numbers(u64);

impl Numbers {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 40) as f64 / 16_777_216.0
    }

    fn between(&mut self, from: f64, to: f64) -> f64 {
        from + (to - from) * self.unit()
    }

    fn placing(&mut self) -> Transform3 {
        let mut part = || self.between(-1.0, 1.0);
        let axis = Vec3::new(part(), part(), part() + 1.5).normalize();
        let by = Vec3::new(part(), part(), part()) * 20.0;
        Transform3::from_mat3_translation(Mat3::from_axis_angle(axis, 3.0 * part()), by)
    }
}

/// Wedges of any angles, turned anyhow, rounded or bevelled all over. A rounded one is the ball's sweep
/// through the wedge drawn in by its radius: Steiner's formula gives its volume.
#[test]
fn leaning_bodies_are_rounded_all_over() {
    let mut numbers = Numbers(121);
    for case in 0..8 {
        let (a, b) = (numbers.between(0.6, 1.4), numbers.between(0.6, 1.4));
        let base = numbers.between(3.0, 5.0);
        let height = numbers.between(1.0, 3.0);
        let tip = {
            let far = base * b.sin() / (a + b).sin();
            Vec2::from_angle(a) * far
        };
        let corners = [Vec2::ZERO, Vec2::new(base, 0.0), tip];
        let sides: Vec<ProfileSegment> = (0..3)
            .map(|k| line(corners[k], corners[(k + 1) % 3]))
            .collect();
        let wedge = prism(&contour(sides), height)
            .transformed(&numbers.placing())
            .expect("placed");
        let all = edges(&wedge, |_| true);
        let r = numbers.between(0.05, 0.3);
        let made = blend_edges(&wedge, &all, Blend::Fillet(r), TOL)
            .unwrap_or_else(|e| panic!("{case}: {e}"));
        assert_eq!(made.faces.len(), 9 + 6, "{case}");
        // The wedge drawn in: a like triangle, its sides shorter by the tangents' lengths.
        let long: Vec<f64> = (0..3)
            .map(|k| corners[k].distance(corners[(k + 1) % 3]))
            .collect();
        let (round, area) = (long.iter().sum::<f64>(), 0.5 * base * tip.y);
        let shrink = 1.0 - r * round / (2.0 * area);
        let (round, area, height) = (round * shrink, area * shrink * shrink, height - 2.0 * r);
        let surface = 2.0 * area + round * height;
        // Half the sum of the edges' lengths by the angles their normals turn.
        let bend = 0.5 * (height * TAU + 2.0 * round * FRAC_PI_2);
        let want = area * height + surface * r + bend * r * r + 4.0 / 3.0 * PI * r * r * r;
        let got = volume(&made.solid);
        assert!((got - want).abs() < 1e-9 * want, "{case}: {got} {want}");
    }
}

/// The top of a leaning wedge rounded: at each corner two blends are mitred, whatever the angle.
#[test]
fn rims_of_leaning_bodies_are_mitred() {
    let mut numbers = Numbers(124);
    for case in 0..RIMS {
        let (a, b) = (numbers.between(0.5, 1.9), numbers.between(0.5, 1.1));
        let base = numbers.between(3.0, 5.0);
        let tip = Vec2::from_angle(a) * (base * b.sin() / (a + b).sin());
        let corners = [Vec2::ZERO, Vec2::new(base, 0.0), tip];
        let side = |k: usize| corners[(k + 1) % 3] - corners[k];
        let sides: Vec<ProfileSegment> = (0..3)
            .map(|k| line(corners[k], corners[(k + 1) % 3]))
            .collect();
        let to = numbers.placing();
        let wedge = prism(&contour(sides), 2.0)
            .transformed(&to)
            .expect("placed");
        let back = to.inverse();
        let top = edges(&wedge, |p| (back.transform_point3(p).z - 2.0).abs() < 1e-9);
        assert_eq!(top.len(), 3);
        let r = numbers.between(0.05, 0.3);
        let made = blend_edges(&wedge, &top, Blend::Fillet(r), TOL)
            .unwrap_or_else(|e| panic!("{case}: {e}"));
        assert_eq!(made.faces.len(), 3);
        // At a depth z the outline is drawn in by a distance; the area lost is that times the round, but
        // for the square of it times half the sum of the corners' slopes.
        let round: f64 = (0..3).map(|k| side(k).length()).sum();
        let slopes: f64 = (0..3)
            .map(|k| 1.0 / (0.5 * (PI - side(k).angle_to(side((k + 1) % 3)))).tan())
            .sum();
        // The distance is r - sqrt(r^2 - z^2) over z up to r; its integral and that of its square.
        let once = r * r * (1.0 - PI / 4.0);
        let twice = r * r * r * (5.0 / 3.0 - FRAC_PI_2);
        let want = 0.5 * base * tip.y * 2.0 - (round * once - slopes * twice);
        let got = volume(&made.solid);
        assert!((got - want).abs() < 1e-9 * want, "{case}: {got} {want}");
    }
}

/// Plates of any size with rounded corners, turned anyhow, their rims rounded in one chain.
#[test]
fn turned_plates_are_rounded_round() {
    let mut numbers = Numbers(122);
    for case in 0..5 {
        let (x, y) = (numbers.between(2.0, 5.0), numbers.between(2.0, 5.0));
        let corner_radius = numbers.between(0.3, 0.9);
        let r = numbers.between(0.05, 0.45 * corner_radius);
        let to = numbers.placing();
        let plate = prism(&rectangle(x, y, Some(corner_radius)), 1.0);
        let whole = volume(&plate);
        let plate = plate.transformed(&to).expect("placed");
        let middle = to.transform_point3(Point3::new(0.0, y / 2.0, 1.0));
        let one = edges(&plate, |p| p.distance(middle) < 1e-9);
        assert_eq!(one.len(), 1);
        let made = blend_edges(&plate, &one, Blend::Fillet(r), TOL)
            .unwrap_or_else(|e| panic!("{case}: {x} {y} {corner_radius} {r}: {e}"));
        assert_eq!(made.faces.len(), 8);
        let straight = 2.0 * (x + y - 4.0 * corner_radius);
        let want = whole - straight * corner(r) - rim(corner_radius, r);
        let got = volume(&made.solid);
        assert!((got - want).abs() < 1e-9 * want, "{case}: {got} {want}");
    }
}

/// Pipes of one radius whose axes cross at any angle, turned anyhow: what they share is known.
#[test]
fn equal_pipes_cross_at_any_angle() {
    let mut numbers = Numbers(123);
    for case in 0..25 {
        let (angle, r) = (numbers.between(0.4, FRAC_PI_2), numbers.between(0.2, 1.0));
        let bar = moved(
            &prism(
                &Profile::Circle(CircleProfile {
                    radius: r,
                    thickness: None,
                }),
                12.0,
            ),
            Vec3::Z * -6.0,
        );
        let to = numbers.placing();
        let one = bar.transformed(&to).expect("placed");
        let two = bar
            .transformed(&(to * Transform3::from_rotation_x(angle)))
            .expect("placed");
        let share = 16.0 * r * r * r / (3.0 * angle.sin());
        let alone = PI * r * r * 12.0;
        for (operator, want) in [
            (BooleanOperator::Intersection, share),
            (BooleanOperator::Union, 2.0 * alone - share),
            (BooleanOperator::Difference, alone - share),
        ] {
            let got = boolean(&one, &two, operator, TOL)
                .unwrap_or_else(|e| panic!("{case} {angle} {r} {operator:?}: {e}"));
            assert!(
                (volume(&got) - want).abs() < 1e-8 * alone,
                "{case} {operator:?}"
            );
        }
    }
}
