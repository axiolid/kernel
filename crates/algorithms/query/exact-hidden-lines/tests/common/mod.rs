//! Solids built twice: as exact B-reps, and as signed distances that share no
//! code with the drawing.
#![allow(dead_code)]

pub mod roof;

use axiolid_brep::ExactBRep;
use axiolid_brep_boolean::boolean;
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_core::{
    BooleanOperator, Frame2, Frame3, Interval, Mat3, Point2, Point3, Tolerance, Transform3, Vec2,
    Vec3,
};
use axiolid_curve::{Circle2, Curve2, Line2};
use axiolid_exact_hidden_lines::{ExactProjection, ExactView};
use axiolid_profile::{
    CircleProfile, Contour, ContourProfile, EllipseProfile, Profile, ProfileSegment,
    RectangleProfile,
};
use std::f64::consts::{FRAC_PI_2, TAU};

pub const TOL: Tolerance = Tolerance::METRE;

type Field = Box<dyn Fn(Vec3) -> f64>;

pub struct Solid {
    pub brep: ExactBRep,
    /// Negative inside, and never larger than the distance to the boundary.
    pub field: Field,
}

impl Solid {
    pub fn placed(self, by: Transform3) -> Self {
        let back = by.inverse();
        let field = self.field;
        Self {
            brep: self.brep.transformed(&by).expect("a rigid placement"),
            field: Box::new(move |p| field(back.transform_point3(p))),
        }
    }

    pub fn at(self, x: f64, y: f64, z: f64) -> Self {
        self.placed(Transform3::from_translation(Vec3::new(x, y, z)))
    }

    pub fn cut(self, tool: Self) -> Self {
        let brep = boolean(&self.brep, &tool.brep, BooleanOperator::Difference, TOL);
        let (a, b) = (self.field, tool.field);
        Self {
            brep: brep.expect("cut"),
            field: Box::new(move |p| a(p).max(-b(p))),
        }
    }

    pub fn joined(self, other: Self) -> Self {
        let brep = boolean(&self.brep, &other.brep, BooleanOperator::Union, TOL);
        let (a, b) = (self.field, other.field);
        Self {
            brep: brep.expect("joined"),
            field: Box::new(move |p| a(p).min(b(p))),
        }
    }
}

/// Centred on the origin in plan, standing on `z = 0`.
pub fn block(x: f64, y: f64, z: f64) -> Solid {
    let base = Profile::Rectangle(RectangleProfile {
        x,
        y,
        thickness: None,
        outer_radius: None,
        inner_radius: None,
    });
    Solid {
        brep: extrude_profile_exact(&base, Vec3::Z, z, TOL).expect("a block"),
        field: Box::new(move |p| {
            (p.x.abs() - x / 2.0)
                .max(p.y.abs() - y / 2.0)
                .max((p.z - z / 2.0).abs() - z / 2.0)
        }),
    }
}

fn disc(radius: f64) -> Profile {
    Profile::Circle(CircleProfile {
        radius,
        thickness: None,
    })
}

/// About z, standing on `z = 0`.
pub fn pin(radius: f64, height: f64) -> Solid {
    Solid {
        brep: extrude_profile_exact(&disc(radius), Vec3::Z, height, TOL).expect("a pin"),
        field: Box::new(move |p| {
            (p.x.hypot(p.y) - radius).max((p.z - height / 2.0).abs() - height / 2.0)
        }),
    }
}

/// About z, its centre at the origin.
pub fn ring(major: f64, minor: f64) -> Solid {
    let axis = Point3::new(-major, 0.0, 0.0);
    let turn = 2.0 * std::f64::consts::PI;
    let made = revolve_profile_exact(&disc(minor), axis, Vec3::Y, turn, TOL).expect("a ring");
    let up = Transform3::from_mat3(Mat3::from_cols(Vec3::X, Vec3::Z, -Vec3::Y));
    let by = up * Transform3::from_translation(Vec3::X * major);
    Solid {
        brep: made.transformed(&by).expect("stood up"),
        field: Box::new(move |p| (p.x.hypot(p.y) - major).hypot(p.z) - minor),
    }
}

fn line(from: (f64, f64), to: (f64, f64)) -> ProfileSegment {
    let (from, to) = (Point2::from(from), Point2::from(to));
    ProfileSegment {
        curve: Curve2::Line(Line2 {
            origin: from,
            direction: to - from,
        }),
        domain: Interval::new(0.0, 1.0),
        same_sense: true,
    }
}

fn arc(centre: (f64, f64), radius: f64, from: f64, to: f64) -> ProfileSegment {
    ProfileSegment {
        curve: Curve2::Circle(Circle2 {
            frame: Frame2 {
                origin: Point2::from(centre),
                x: Vec2::X,
                y: Vec2::Y,
            },
            radius,
        }),
        domain: Interval::new(from, to),
        same_sense: true,
    }
}

/// An outline over (distance from the axis, height), turned about z.
fn turned(outline: Vec<ProfileSegment>) -> ExactBRep {
    let half = Profile::Contour(ContourProfile {
        outer: Contour::new(outline),
        holes: Vec::new(),
    });
    let made = revolve_profile_exact(&half, Point3::ZERO, Vec3::Y, TAU, TOL).expect("a solid");
    let up = Transform3::from_mat3(Mat3::from_cols(Vec3::X, Vec3::Z, -Vec3::Y));
    made.transformed(&up).expect("stood up")
}

/// About the origin.
pub fn ball(radius: f64) -> Solid {
    let half = arc((0.0, 0.0), radius, -FRAC_PI_2, FRAC_PI_2);
    Solid {
        brep: turned(vec![half, line((0.0, radius), (0.0, -radius))]),
        field: Box::new(move |p| p.length() - radius),
    }
}

/// Its base on `z = 0`, its apex above.
pub fn cone(radius: f64, height: f64) -> Solid {
    let (base, tip) = ((radius, 0.0), (0.0, height));
    let outline = vec![
        line((0.0, 0.0), base),
        line(base, tip),
        line(tip, (0.0, 0.0)),
    ];
    let square = height / height.hypot(radius);
    Solid {
        brep: turned(outline),
        field: Box::new(move |p| {
            ((p.x.hypot(p.y) - radius * (1.0 - p.z / height)) * square).max(-p.z)
        }),
    }
}

/// A pin whose upper rim is rounded, so its side goes on smoothly in a torus
/// and that in the top.
pub fn button(radius: f64, height: f64, round: f64) -> Solid {
    let (r, h) = (radius - round, height - round);
    let outline = vec![
        line((0.0, 0.0), (radius, 0.0)),
        line((radius, 0.0), (radius, h)),
        arc((r, h), round, 0.0, FRAC_PI_2),
        line((r, height), (0.0, height)),
        line((0.0, height), (0.0, 0.0)),
    ];
    Solid {
        brep: turned(outline),
        field: Box::new(move |p| {
            let out = Vec2::new(p.x.hypot(p.y) - r, p.z - h);
            let corner = out.max(Vec2::ZERO).length() + out.max_element().min(0.0) - round;
            corner.max(-p.z)
        }),
    }
}

/// A block whose upright edges are rounded.
pub fn rounded(x: f64, y: f64, z: f64, round: f64) -> Solid {
    let base = Profile::Rectangle(RectangleProfile {
        x,
        y,
        thickness: None,
        outer_radius: Some(round),
        inner_radius: None,
    });
    Solid {
        brep: extrude_profile_exact(&base, Vec3::Z, z, TOL).expect("a rounded block"),
        field: Box::new(move |p| {
            let out = Vec2::new(p.x.abs() - x / 2.0 + round, p.y.abs() - y / 2.0 + round);
            let side = out.max(Vec2::ZERO).length() + out.max_element().min(0.0) - round;
            side.max((p.z - z / 2.0).abs() - z / 2.0)
        }),
    }
}

/// On an ellipse, standing on `z = 0`.
pub fn oval(a: f64, b: f64, height: f64) -> Solid {
    let base = Profile::Ellipse(EllipseProfile {
        semi_axis_x: a,
        semi_axis_y: b,
    });
    Solid {
        brep: extrude_profile_exact(&base, Vec3::Z, height, TOL).expect("an oval pin"),
        field: Box::new(move |p| {
            (((p.x / a).hypot(p.y / b) - 1.0) * a.min(b))
                .max((p.z - height / 2.0).abs() - height / 2.0)
        }),
    }
}

/// Turned by an angle about an axis.
pub fn turn(axis: Vec3, angle: f64) -> Transform3 {
    Transform3::from_axis_angle(axis.normalize(), angle)
}

/// A view from the direction `toward`, turned about it by `roll`.
pub fn view_from(toward: Vec3, roll: f64) -> ExactView {
    let z = toward.normalize();
    let side = if z.z.abs() > 0.9 { Vec3::X } else { Vec3::Z };
    let x = side.cross(z).normalize();
    let y = z.cross(x);
    let (sin, cos) = roll.sin_cos();
    ExactView::new(Frame3 {
        origin: Point3::ZERO,
        x: x * cos + y * sin,
        y: y * cos - x * sin,
        z,
    })
}

/// The view from an eye toward a point, turned about that by `roll`.
pub fn view_at(eye: Vec3, target: Vec3, roll: f64, near: f64) -> ExactView {
    let mut frame = view_from(eye - target, roll).frame;
    frame.origin = eye;
    ExactView::perspective(frame, near)
}

/// How far a point is beyond the planes that cut solids in a view.
pub fn beyond(view: &ExactView, p: Vec3) -> f64 {
    let f = view.frame;
    let near = view.near.map(|n| (p - f.origin).dot(f.z) - n);
    let clips = view
        .clips
        .iter()
        .map(|c| (p - c.point).dot(c.normal.normalize()));
    clips.chain(near).fold(f64::NEG_INFINITY, f64::max)
}

/// The unit direction from a point to the viewer.
pub fn toward(view: &ExactView, p: Vec3) -> Vec3 {
    match view.projection {
        ExactProjection::Perspective => (view.frame.origin - p).normalize(),
        _ => view.frame.z,
    }
}

/// The least field value met going from `p` along `toward`, from `skip` on.
pub fn least_ahead(field: &dyn Fn(Vec3) -> f64, p: Vec3, toward: Vec3, skip: f64) -> f64 {
    let (mut s, mut least) = (skip, f64::INFINITY);
    while s < 30.0 {
        let f = field(p + toward * s);
        least = least.min(f);
        s += f.abs().max(2e-4);
    }
    least
}

/// How far the first point met lies behind the viewer's end of a ray.
pub fn front(field: &dyn Fn(Vec3) -> f64, view: &ExactView, x: f64, y: f64) -> Option<f64> {
    let f = view.frame;
    let (from, along) = match view.projection {
        ExactProjection::Perspective => (f.origin, (f.x * x + f.y * y - f.z).normalize()),
        _ => (f.origin + f.x * x + f.y * y + f.z * 15.0, -f.z),
    };
    let mut s = 0.0;
    while s < 30.0 {
        let d = field(from + along * s);
        if d <= 1e-7 {
            return Some(s);
        }
        s += d.max(1e-6);
    }
    None
}
