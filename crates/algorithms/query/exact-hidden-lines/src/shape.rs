//! A face's surface in its own frame: signed distance, ray hits, parameters
//! and the contours a view sees on it.

use axiolid_core::{Frame3, Interval, Point2, Point3, Scalar, Vec3};
use axiolid_curve::{Circle3, Curve3, Ellipse3, Line3};
use axiolid_nurbs::{
    implicit_surface_intersection, surface_contours, ExactIntersectionRefusal, SurfaceRays, Viewer,
};
use axiolid_surface::{Plane, Surface};
use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::rc::Rc;

use crate::curves::{ConeSection, TorusCurve};
use crate::lens::Sight;
use crate::{DrawnCurve, ExactDrawingError};

/// Below this sine a direction counts as along an axis or in a plane.
const ALONG: Scalar = 1e-9;

#[derive(Debug, Clone)]
enum Family {
    Plane,
    Cylinder {
        r: Scalar,
    },
    Elliptical {
        a: Scalar,
        b: Scalar,
    },
    Cone {
        r: Scalar,
        slope: Scalar,
    },
    Sphere {
        r: Scalar,
    },
    Torus {
        major: Scalar,
        minor: Scalar,
    },
    /// In world coordinates; the frame says nothing.
    Spline(Rc<Spline>),
}

#[derive(Debug)]
struct Spline {
    surface: Surface,
    rays: SurfaceRays,
}

/// Curves on a surface with the ranges to look at.
type Curves = Vec<(DrawnCurve, Interval)>;

/// An elementary surface with an orthonormal frame, or a B-spline surface.
#[derive(Debug, Clone)]
pub(crate) struct Shape {
    frame: Frame3,
    family: Family,
}

/// A stretch of a ray where it is on a surface: one crossing, or a touch.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Hit {
    pub(crate) from: Scalar,
    pub(crate) to: Scalar,
    /// The parameters there, where finding them again takes a search.
    pub(crate) uv: Option<Point2>,
}

impl Shape {
    /// `Err` names what is refused.
    pub(crate) fn new(surface: &Surface) -> Result<Self, &'static str> {
        let positive = |r: Scalar| r.is_finite() && r > 0.0;
        let (frame, family, sound) = match surface {
            Surface::Plane(p) => (p.frame, Family::Plane, true),
            Surface::Cylinder(c) => (
                c.frame,
                Family::Cylinder { r: c.radius },
                positive(c.radius),
            ),
            Surface::EllipticalCylinder(c) => (
                c.frame,
                Family::Elliptical {
                    a: c.semi_axis_x,
                    b: c.semi_axis_y,
                },
                positive(c.semi_axis_x) && positive(c.semi_axis_y),
            ),
            Surface::Cone(c) => (
                c.frame,
                Family::Cone {
                    r: c.radius,
                    slope: c.semi_angle.tan(),
                },
                c.radius.is_finite() && c.semi_angle.abs() < FRAC_PI_2 && c.semi_angle != 0.0,
            ),
            Surface::Sphere(s) => (s.frame, Family::Sphere { r: s.radius }, positive(s.radius)),
            Surface::Torus(t) => (
                t.frame,
                Family::Torus {
                    major: t.major_radius,
                    minor: t.minor_radius,
                },
                positive(t.minor_radius) && t.major_radius > t.minor_radius,
            ),
            Surface::BSpline(b) => {
                let rays = SurfaceRays::new(b).ok_or("a B-spline surface that is not clamped")?;
                let frame = Frame3 {
                    origin: Point3::ZERO,
                    x: Vec3::X,
                    y: Vec3::Y,
                    z: Vec3::Z,
                };
                let spline = Spline {
                    surface: surface.clone(),
                    rays,
                };
                (frame, Family::Spline(Rc::new(spline)), true)
            }
            _ => return Err("a surface family that is not elementary"),
        };
        if !sound {
            return Err("a surface whose radii are not those of a simple solid of revolution");
        }
        let (x, y, z) = (frame.x, frame.y, frame.z);
        let square = [
            x.dot(x) - 1.0,
            y.dot(y) - 1.0,
            z.dot(z) - 1.0,
            x.dot(y),
            y.dot(z),
            z.dot(x),
        ];
        if !frame.origin.is_finite() || !square.iter().all(|e| e.abs() <= 1e-9) {
            return Err("a surface whose frame is not orthonormal");
        }
        Ok(Self { frame, family })
    }

    /// The torus a curve is on.
    pub(crate) fn torus_of(contour: &TorusCurve) -> Self {
        let (major, minor) = contour.radii();
        Self {
            frame: contour.frame(),
            family: Family::Torus { major, minor },
        }
    }

    fn local(&self, p: Point3) -> Vec3 {
        self.turned(p - self.frame.origin)
    }

    fn turned(&self, v: Vec3) -> Vec3 {
        Vec3::new(
            v.dot(self.frame.x),
            v.dot(self.frame.y),
            v.dot(self.frame.z),
        )
    }

    fn world(&self, v: Vec3) -> Vec3 {
        self.frame.x * v.x + self.frame.y * v.y + self.frame.z * v.z
    }

    /// Signed distance, positive outside; for an elliptical cylinder a lower
    /// bound of it. It never changes faster than the point moves.
    pub(crate) fn distance(&self, p: Point3) -> Scalar {
        self.local_distance(self.local(p))
    }

    /// The nearest point of a B-spline surface; there is one from anywhere.
    fn nearest(spline: &Spline, p: Point3) -> Option<axiolid_nurbs::NearestPoint> {
        spline.rays.nearest(p, Scalar::INFINITY)
    }

    fn local_distance(&self, l: Vec3) -> Scalar {
        let rho = l.x.hypot(l.y);
        match &self.family {
            Family::Spline(s) => Self::nearest(s, l).map_or(Scalar::INFINITY, |n| {
                let off = l - n.point;
                off.length().copysign(off.dot(n.normal))
            }),
            Family::Plane => l.z,
            Family::Cylinder { r } => rho - r,
            &Family::Elliptical { a, b } => ((l.x / a).hypot(l.y / b) - 1.0) * a.min(b),
            &Family::Cone { r, slope } => {
                (rho - (r + slope * l.z).abs()) / (1.0 + slope * slope).sqrt()
            }
            Family::Sphere { r } => l.length() - r,
            Family::Torus { major, minor } => (rho - major).hypot(l.z) - minor,
        }
    }

    /// A normal at a point of the surface: unit, and turning smoothly along
    /// any curve on it. Zero at an apex.
    pub(crate) fn normal(&self, p: Point3) -> Vec3 {
        let l = self.local(p);
        let flat = Vec3::new(l.x, l.y, 0.0);
        let n = match self.family {
            Family::Spline(ref s) => Self::nearest(s, p).map_or(Vec3::ZERO, |n| n.normal),
            Family::Plane => Vec3::Z,
            Family::Cylinder { .. } => flat,
            Family::Elliptical { a, b } => Vec3::new(l.x / (a * a), l.y / (b * b), 0.0),
            Family::Cone { r, slope } => {
                let side = (r + slope * l.z).signum();
                flat.normalize_or_zero() * side - Vec3::Z * slope
            }
            Family::Sphere { .. } => l,
            Family::Torus { major, .. } => l - flat.normalize_or_zero() * major,
        };
        self.world(n.normalize_or_zero())
    }

    /// The parameters of a point of the surface.
    pub(crate) fn parameters(&self, p: Point3) -> Point2 {
        let l = self.local(p);
        let angle = l.y.atan2(l.x);
        match self.family {
            Family::Spline(ref s) => Self::nearest(s, p).map_or(Point2::NAN, |n| n.uv),
            Family::Plane => Point2::new(l.x, l.y),
            Family::Cylinder { .. } => Point2::new(angle, l.z),
            Family::Elliptical { a, b } => Point2::new((l.y / b).atan2(l.x / a), l.z),
            // Past the apex the radius is negative, and the angle opposite.
            Family::Cone { r, slope } if r + slope * l.z < 0.0 => {
                Point2::new((-l.y).atan2(-l.x), l.z)
            }
            Family::Cone { .. } => Point2::new(angle, l.z),
            Family::Sphere { .. } => Point2::new(angle, l.z.atan2(l.x.hypot(l.y))),
            Family::Torus { major, .. } => Point2::new(angle, l.z.atan2(l.x.hypot(l.y) - major)),
        }
    }

    /// Where the line `p + s d` meets the surface, in order of `s`.
    ///
    /// Two crossings between which the line stays within `grain` of the
    /// surface are one hit, and so is a place where it comes within `grain`
    /// and turns away. A line that lies in the surface has none: the edges
    /// and contours of a face seen edge-on stand for it.
    ///
    /// # Errors
    ///
    /// A B-spline surface and a line for which the search does not end.
    pub(crate) fn hits(
        &self,
        p: Point3,
        d: Vec3,
        grain: Scalar,
    ) -> Result<Vec<Hit>, ExactDrawingError> {
        if let Family::Spline(s) = &self.family {
            let hits = s.rays.hits(p, d, grain);
            let hits = hits.ok_or(ExactDrawingError::Evaluation)?;
            let plain = hits.into_iter().map(|h| Hit {
                from: h.from,
                to: h.to,
                uv: Some(h.uv),
            });
            return Ok(plain.collect());
        }
        let (l, q) = (self.local(p), self.turned(d));
        let flat = l.x * q.x + l.y * q.y;
        let across = q.x * q.x + q.y * q.y;
        // Coefficients from the constant up.
        let poly: Vec<Scalar> = match self.family {
            Family::Spline(_) => return Ok(Vec::new()),
            Family::Plane if q.z.abs() <= ALONG => return Ok(Vec::new()),
            Family::Plane => vec![l.z, q.z],
            Family::Cylinder { .. } | Family::Elliptical { .. } if across.sqrt() <= ALONG => {
                return Ok(Vec::new())
            }
            Family::Cylinder { r } => vec![l.x * l.x + l.y * l.y - r * r, 2.0 * flat, across],
            Family::Elliptical { a, b } => {
                let (lx, ly, qx, qy) = (l.x / a, l.y / b, q.x / a, q.y / b);
                vec![
                    lx * lx + ly * ly - 1.0,
                    2.0 * (lx * qx + ly * qy),
                    qx * qx + qy * qy,
                ]
            }
            Family::Cone { r, slope } => {
                let (w, dw) = (r + slope * l.z, slope * q.z);
                vec![
                    l.x * l.x + l.y * l.y - w * w,
                    2.0 * (flat - w * dw),
                    across - dw * dw,
                ]
            }
            Family::Sphere { r } => vec![l.dot(l) - r * r, 2.0 * l.dot(q), q.dot(q)],
            Family::Torus { major, minor } => {
                // (x.x + R^2 - r^2)^2 = 4 R^2 (x^2 + y^2)
                let m = [
                    l.dot(l) + major * major - minor * minor,
                    2.0 * l.dot(q),
                    q.dot(q),
                ];
                let k = 4.0 * major * major;
                vec![
                    m[0] * m[0] - k * (l.x * l.x + l.y * l.y),
                    2.0 * m[0] * m[1] - k * 2.0 * flat,
                    m[1] * m[1] + 2.0 * m[0] * m[2] - k * across,
                    2.0 * m[1] * m[2],
                    m[2] * m[2],
                ]
            }
        };
        let roots = polynomial_roots(&poly);
        let near = |s: Scalar| self.local_distance(l + q * s).abs() <= grain;
        // The middle alone may be a touch between two crossings far apart.
        let stays = |a: Scalar, b: Scalar| [0.25, 0.5, 0.75].iter().all(|f| near(a + (b - a) * f));
        let mut hits: Vec<Hit> = Vec::new();
        for &s in &roots {
            match hits.last_mut() {
                Some(last) if stays(last.to, s) => last.to = s,
                _ => hits.push(Hit {
                    from: s,
                    to: s,
                    uv: None,
                }),
            }
        }
        for s in polynomial_roots(&derivative(&poly)) {
            if near(s) && !hits.iter().any(|h| (h.from..=h.to).contains(&s)) {
                hits.push(Hit {
                    from: s,
                    to: s,
                    uv: None,
                });
            }
        }
        hits.sort_by(|a, b| a.from.total_cmp(&b.from));
        Ok(hits)
    }

    fn ruling(&self, at: Vec3, along: Vec3, v: (Scalar, Scalar)) -> (DrawnCurve, Interval) {
        let line = Line3 {
            origin: self.frame.origin + self.world(at),
            direction: self.world(along),
        };
        (
            DrawnCurve::Curve(Curve3::Line(line)),
            Interval::new(v.0, v.1),
        )
    }

    /// The ruling at an angle, over the second parameter.
    fn ruling_at(&self, u: Scalar, v: (Scalar, Scalar)) -> (DrawnCurve, Interval) {
        let (sin, cos) = u.sin_cos();
        let e = Vec3::new(cos, sin, 0.0);
        match self.family {
            Family::Cone { r, slope } => self.ruling(e * r, e * slope + Vec3::Z, v),
            Family::Elliptical { a, b } => {
                self.ruling(Vec3::new(a * cos, b * sin, 0.0), Vec3::Z, v)
            }
            Family::Cylinder { r } => self.ruling(e * r, Vec3::Z, v),
            Family::Plane | Family::Sphere { .. } | Family::Torus { .. } | Family::Spline(_) => {
                self.ruling(Vec3::ZERO, Vec3::Z, v)
            }
        }
    }

    /// A circle about a local centre, in the plane of two world directions.
    fn circle(&self, centre: Vec3, x: Vec3, y: Vec3, radius: Scalar) -> (DrawnCurve, Interval) {
        let frame = Frame3 {
            origin: self.frame.origin + self.world(centre),
            x,
            y,
            z: x.cross(y),
        };
        (
            DrawnCurve::Curve(Curve3::Circle(Circle3 { frame, radius })),
            Interval::new(0.0, TAU),
        )
    }

    /// A circle about the axis.
    fn parallel(&self, height: Scalar, radius: Scalar) -> (DrawnCurve, Interval) {
        self.circle(Vec3::Z * height, self.frame.x, self.frame.y, radius)
    }

    /// The two circles round a torus at tube angles `middle` give or take
    /// `half`.
    fn parallels(&self, (major, minor): (Scalar, Scalar), middle: Scalar, half: Scalar) -> Curves {
        [middle - half, middle + half]
            .map(|v| self.parallel(minor * v.sin(), major + minor * v.cos()))
            .to_vec()
    }

    /// The contours a view sees: the curves where the surface runs along it.
    /// `lo` and `hi` bound the face's parameters, and with them the rulings of
    /// a cylinder or cone.
    ///
    /// # Errors
    ///
    /// Why the contour of a B-spline surface cannot be traced.
    pub(crate) fn contours(
        &self,
        sight: Sight,
        (lo, hi): (Point2, Point2),
    ) -> Result<Curves, &'static str> {
        if let Family::Spline(s) = &self.family {
            let Surface::BSpline(b) = &s.surface else {
                return Ok(Vec::new());
            };
            let viewer = match sight {
                Sight::Along(d) => Viewer::Direction(d),
                Sight::From(eye) => Viewer::Eye(eye),
            };
            let found = surface_contours(b, viewer, Some((lo, hi)));
            return found.map(traced).map_err(|refusal| match refusal {
                ExactIntersectionRefusal::UnsupportedPair => "a B-spline surface with a crease",
                _ => "a B-spline surface whose contour in this view is not regular",
            });
        }
        let v = (lo.y, hi.y);
        Ok(match sight {
            Sight::Along(d) => self.contours_along(d, v),
            Sight::From(eye) => self.contours_from(eye, v),
        })
    }

    fn contours_along(&self, d: Vec3, v: (Scalar, Scalar)) -> Curves {
        let f = &self.frame;
        let q = self.turned(d);
        let across = q.x.hypot(q.y);
        match self.family {
            Family::Plane | Family::Spline(_) => Vec::new(),
            Family::Cylinder { .. } | Family::Elliptical { .. } if across <= ALONG => Vec::new(),
            Family::Cylinder { r } => {
                let side = Vec3::new(-q.y, q.x, 0.0) * (r / across);
                vec![
                    self.ruling(side, Vec3::Z, v),
                    self.ruling(-side, Vec3::Z, v),
                ]
            }
            Family::Elliptical { a, b } => {
                let u = (-q.x * b).atan2(q.y * a);
                vec![self.ruling_at(u, v), self.ruling_at(u + PI, v)]
            }
            Family::Cone { slope, .. } => {
                let lean = slope * q.z;
                if lean.abs() >= across {
                    return Vec::new();
                }
                let (middle, half) = (q.y.atan2(q.x), (lean / across).acos());
                vec![
                    self.ruling_at(middle - half, v),
                    self.ruling_at(middle + half, v),
                ]
            }
            Family::Sphere { r } => {
                let x = d.any_orthonormal_vector();
                vec![self.circle(Vec3::ZERO, x, d.cross(x), r)]
            }
            Family::Torus { major, minor } if q.z.abs() <= ALONG => {
                // Seen in its own plane: the top and bottom circles and the
                // two sections the view looks along.
                let side = Vec3::new(-q.y, q.x, 0.0) / across;
                let e = self.world(side);
                let centre = side * major;
                vec![
                    self.parallel(minor, major),
                    self.parallel(-minor, major),
                    self.circle(centre, e, f.z, minor),
                    self.circle(-centre, -e, f.z, minor),
                ]
            }
            Family::Torus { major, minor } => torus_curves(TorusCurve::all(
                *f,
                (major, minor),
                q.y.atan2(q.x),
                [0.0, across],
                q.z,
                [0.0, 0.0],
            )),
        }
    }

    /// Where `n . (eye - p) = 0`.
    fn contours_from(&self, eye: Point3, v: (Scalar, Scalar)) -> Curves {
        let e = self.local(eye);
        let (out, phase) = (e.x.hypot(e.y), e.y.atan2(e.x));
        match self.family {
            Family::Plane | Family::Spline(_) => Vec::new(),
            Family::Cylinder { r } => self.rulings(e.x / r, e.y / r, 1.0, v),
            Family::Elliptical { a, b } => self.rulings(e.x / a, e.y / b, 1.0, v),
            Family::Cone { r, slope } => self.rulings(e.x, e.y, r + slope * e.z, v),
            Family::Sphere { r } => {
                let far = e.length();
                if far <= r {
                    return Vec::new();
                }
                let d = self.world(e / far);
                let x = d.any_orthonormal_vector();
                let radius = r * ((far - r) * (far + r)).sqrt() / far;
                vec![self.circle(e * (r * r / (far * far)), x, d.cross(x), radius)]
            }
            Family::Torus { major, minor } if out <= ALONG * major => {
                let half = (minor / major.hypot(e.z)).acos();
                self.parallels((major, minor), e.z.atan2(-major), half)
            }
            Family::Torus { major, minor } => torus_curves(TorusCurve::all(
                self.frame,
                (major, minor),
                phase,
                [-major, out],
                e.z,
                [minor, 0.0],
            )),
        }
    }

    /// The rulings where `a cos u + b sin u = c`.
    fn rulings(&self, a: Scalar, b: Scalar, c: Scalar, v: (Scalar, Scalar)) -> Curves {
        let size = a.hypot(b);
        if size <= c.abs() {
            return Vec::new();
        }
        let (middle, half) = (b.atan2(a), (c / size).acos());
        vec![
            self.ruling_at(middle - half, v),
            self.ruling_at(middle + half, v),
        ]
    }

    /// The curves in which a plane cuts the surface, not where it touches it.
    /// `lo` and `hi` bound the face's parameters, and `grain` is the rounding
    /// of a point.
    pub(crate) fn sections(
        &self,
        point: Point3,
        normal: Vec3,
        (lo, hi): (Point2, Point2),
        grain: Scalar,
    ) -> Result<Curves, &'static str> {
        if let Family::Spline(s) = &self.family {
            let x = normal.any_orthonormal_vector();
            let plane = Surface::Plane(Plane {
                frame: Frame3 {
                    origin: point,
                    x,
                    y: normal.cross(x),
                    z: normal,
                },
            });
            return match implicit_surface_intersection(&s.surface, &plane, Some((lo, hi))) {
                Ok(found) => Ok(traced(found)),
                Err(
                    ExactIntersectionRefusal::Disjoint | ExactIntersectionRefusal::NotRegularCurve,
                ) => Ok(Vec::new()),
                Err(_) => Err("a B-spline surface whose cut by a plane is not regular"),
            };
        }
        Ok(self.plane_sections(point, normal, (lo, hi), grain))
    }

    fn plane_sections(
        &self,
        point: Point3,
        normal: Vec3,
        (lo, hi): (Point2, Point2),
        grain: Scalar,
    ) -> Curves {
        let m = self.turned(normal);
        let (flat, phase) = (m.x.hypot(m.y), m.y.atan2(m.x));
        // The plane is `m . l = h`.
        let h = normal.dot(point - self.frame.origin);
        let v = (lo.y, hi.y);
        let tall = v.0.abs().max(v.1.abs());
        match self.family {
            Family::Spline(_) => Vec::new(),
            Family::Plane if flat <= ALONG => Vec::new(),
            Family::Plane => {
                let along = Vec3::new(-m.y, m.x, 0.0) / flat;
                let foot = Vec3::new(m.x, m.y, 0.0) * (h / (flat * flat));
                let corners = [lo, hi, Point2::new(lo.x, hi.y), Point2::new(hi.x, lo.y)];
                let reach = corners.map(|c| c.x * along.x + c.y * along.y);
                let from = reach.into_iter().fold(Scalar::INFINITY, Scalar::min);
                let to = reach.into_iter().fold(Scalar::NEG_INFINITY, Scalar::max);
                vec![self.ruling(foot, along, (from, to))]
            }
            Family::Cylinder { r } => self.cylinder_sections(m, h, [r, r], (v, tall), grain),
            Family::Elliptical { a, b } => self.cylinder_sections(m, h, [a, b], (v, tall), grain),
            Family::Cone { r, slope } => {
                self.cone_sections([flat, m.z, h], phase, (r, slope), v, grain)
            }
            Family::Sphere { r } => {
                if h.abs() >= r {
                    return Vec::new();
                }
                let x = normal.any_orthonormal_vector();
                let radius = ((r - h) * (r + h)).sqrt();
                vec![self.circle(m * h, x, normal.cross(x), radius)]
            }
            Family::Torus { major, minor } if flat <= ALONG => {
                let height = h / (m.z * minor);
                if height.abs() >= 1.0 {
                    return Vec::new();
                }
                self.parallels((major, minor), 0.5 * PI, height.acos())
            }
            Family::Torus { major, minor } if m.z.abs() <= ALONG && h.abs() <= grain => {
                let side = Vec3::new(-m.y, m.x, 0.0) / flat;
                let e = self.world(side);
                vec![
                    self.circle(side * major, e, self.frame.z, minor),
                    self.circle(-side * major, -e, self.frame.z, minor),
                ]
            }
            Family::Torus { major, minor } => torus_curves(TorusCurve::all(
                self.frame,
                (major, minor),
                phase,
                [0.0, minor * flat],
                minor * m.z,
                [h, -major * flat],
            )),
        }
    }

    fn cylinder_sections(
        &self,
        m: Vec3,
        h: Scalar,
        [a, b]: [Scalar; 2],
        (v, tall): ((Scalar, Scalar), Scalar),
        grain: Scalar,
    ) -> Curves {
        if m.z.abs() * tall <= grain || m.z.abs() <= ALONG {
            return self.rulings(a * m.x, b * m.y, h, v);
        }
        // `centre + p cos u + q sin u`: conjugate half diameters, turned to
        // the axes of the ellipse.
        let p = Vec3::new(a, 0.0, -a * m.x / m.z);
        let q = Vec3::new(0.0, b, -b * m.y / m.z);
        let turn = 0.5 * (2.0 * p.dot(q)).atan2(p.dot(p) - q.dot(q));
        let (sin, cos) = turn.sin_cos();
        let (x, y) = (p * cos + q * sin, q * cos - p * sin);
        vec![self.ellipse(Vec3::Z * (h / m.z), x, y)]
    }

    /// An ellipse by its centre and half axes, all local.
    fn ellipse(&self, centre: Vec3, x: Vec3, y: Vec3) -> (DrawnCurve, Interval) {
        let (a, b) = (x.length(), y.length());
        let (x, y) = (self.world(x / a), self.world(y / b));
        let frame = Frame3 {
            origin: self.frame.origin + self.world(centre),
            x,
            y,
            z: x.cross(y),
        };
        let ellipse = Ellipse3 {
            frame,
            semi_axis_x: a,
            semi_axis_y: b,
        };
        (
            DrawnCurve::Curve(Curve3::Ellipse(ellipse)),
            Interval::new(0.0, TAU),
        )
    }

    /// The plane is `flat x + up z = h` in the frame turned by `phase`, and
    /// at the angle `u` from there it meets the cone at the distance
    /// `size / (up + lean cos u)` from the axis.
    fn cone_sections(
        &self,
        [flat, up, h]: [Scalar; 3],
        phase: Scalar,
        (r, slope): (Scalar, Scalar),
        v: (Scalar, Scalar),
        grain: Scalar,
    ) -> Curves {
        let (size, lean) = (r * up + slope * h, slope * flat);
        if flat <= ALONG {
            let height = h / up;
            let radius = (r + slope * height).abs();
            if radius <= grain {
                return Vec::new();
            }
            return vec![self.parallel(height, radius)];
        }
        if size.abs() <= grain * slope.abs() {
            // Through the apex.
            let k = -up / lean;
            if k.abs() >= 1.0 {
                return Vec::new();
            }
            let half = k.acos();
            return vec![
                self.ruling_at(phase - half, v),
                self.ruling_at(phase + half, v),
            ];
        }
        let (sin, cos) = phase.sin_cos();
        if up.abs() > lean.abs() * (1.0 + 1e-9) {
            let ends = [1.0, -1.0].map(|k| {
                let out = size / (up + lean * k);
                Vec3::new(out * k * cos, out * k * sin, (out - r) / slope)
            });
            let least = (size / (up + lean) * (size / (up - lean))).sqrt();
            let side = Vec3::new(-sin, cos, 0.0) * least;
            return vec![self.ellipse((ends[0] + ends[1]) * 0.5, (ends[0] - ends[1]) * 0.5, side)];
        }
        // Over the heights of the face, on each side of the apex, the cosine
        // of the angle runs one way.
        let apex = -r / slope;
        let cosine = |z: Scalar| (h - up * z) / (flat * (r + slope * z));
        let mut parts = vec![v];
        if v.0 < apex && apex < v.1 {
            parts = vec![(v.0, apex), (apex, v.1)];
        }
        let mut out = Vec::new();
        for (z0, z1) in parts {
            // At the apex itself the cosine goes out of bounds.
            let near = 1e-9 * (z1 - z0);
            let (k0, k1) = (
                cosine(if z0 == apex { z0 + near } else { z0 }),
                cosine(if z1 == apex { z1 - near } else { z1 }),
            );
            let (least, most) = (k0.min(k1).max(-1.0), k0.max(k1).min(1.0));
            if least >= most {
                continue;
            }
            let curve = |from: Scalar, to: Scalar| {
                let c = ConeSection::new(self.frame, (r, slope), phase, [size, up, lean]);
                (DrawnCurve::Cone(c), Interval::new(phase + from, phase + to))
            };
            let (near, far) = (most.acos(), least.acos());
            if most >= 1.0 {
                out.push(curve(-far, far));
            } else if least <= -1.0 {
                out.push(curve(near, TAU - near));
            } else {
                out.extend([curve(near, far), curve(-far, -near)]);
            }
        }
        out
    }
}

fn traced(curves: Vec<axiolid_curve::ImplicitSection3>) -> Curves {
    let whole = |c: axiolid_curve::ImplicitSection3| {
        let end = c.curve.end();
        (
            DrawnCurve::Curve(Curve3::ImplicitSection(c)),
            Interval::new(0.0, end),
        )
    };
    curves.into_iter().map(whole).collect()
}

fn torus_curves(curves: Vec<TorusCurve>) -> Curves {
    let whole = |c| (DrawnCurve::Torus(c), Interval::new(0.0, TAU));
    curves.into_iter().map(whole).collect()
}

fn derivative(poly: &[Scalar]) -> Vec<Scalar> {
    let from = poly.iter().enumerate().skip(1);
    from.map(|(k, c)| k as Scalar * c).collect()
}

fn value(poly: &[Scalar], s: Scalar) -> Scalar {
    poly.iter().rev().fold(0.0, |sum, c| sum * s + c)
}

/// The real roots where a polynomial (constant first) changes sign, in order.
///
/// Between two neighbouring roots of its derivative a polynomial is monotone,
/// so a sign change there is one root, bisected to the last bits.
fn polynomial_roots(poly: &[Scalar]) -> Vec<Scalar> {
    let size = poly.iter().fold(0.0, |m: Scalar, c| m.max(c.abs()));
    let mut poly = poly;
    while let [rest @ .., last] = poly {
        if last.abs() > size * 1e-300 && *last != 0.0 {
            break;
        }
        poly = rest;
    }
    match poly {
        [] | [_] => return Vec::new(),
        [c, m] => return vec![-c / m],
        _ => {}
    }
    let lead = poly[poly.len() - 1].abs();
    // Cauchy's bound holds every root.
    let reach = 1.0
        + poly[..poly.len() - 1]
            .iter()
            .fold(0.0, |m: Scalar, c| m.max(c.abs()))
            / lead;
    if !reach.is_finite() {
        return Vec::new();
    }
    let mut stops = vec![-reach];
    stops.extend(polynomial_roots(&derivative(poly)));
    stops.push(reach);
    let mut roots: Vec<Scalar> = Vec::new();
    for pair in stops.windows(2) {
        let (mut a, mut b) = (pair[0], pair[1]);
        let (fa, fb) = (value(poly, a), value(poly, b));
        if (fa < 0.0) == (fb < 0.0) {
            continue;
        }
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            if m <= a || m >= b {
                break;
            }
            if (value(poly, m) < 0.0) == (fa < 0.0) {
                a = m;
            } else {
                b = m;
            }
        }
        roots.push(0.5 * (a + b));
    }
    roots
}

/// The angle of `y` over `x` moved into the turn that starts at `from`.
pub(crate) fn angle_from(from: Scalar, angle: Scalar) -> Scalar {
    let turned = (angle - from).rem_euclid(TAU);
    // Rounding below the start is the start, not a turn later.
    if TAU - turned < 1e-13 * PI {
        from
    } else {
        from + turned
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roots_are_where_the_sign_changes() {
        // (s - 1)(s - 2)(s + 3) = s^3 - 7 s + 6
        let roots = polynomial_roots(&[6.0, -7.0, 0.0, 1.0]);
        for (got, want) in roots.iter().zip([-3.0, 1.0, 2.0]) {
            assert!((got - want).abs() < 1e-12, "{roots:?}");
        }
        assert_eq!(roots.len(), 3);
        assert!(polynomial_roots(&[1.0, 0.0, 1.0]).is_empty());
        assert!(polynomial_roots(&[3.0]).is_empty());
    }

    #[test]
    fn a_touch_between_two_crossings_joins_neither() {
        // Through the top circle of a ring, along a chord of its plane there.
        let frame = Frame3 {
            origin: Point3::ZERO,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        let ring = Shape {
            frame,
            family: Family::Torus {
                major: 2.0,
                minor: 0.5,
            },
        };
        let inside = Vec3::new(1.0, 0.0, -0.2).normalize();
        for (lift, want) in [(0.0, 1), (1e-3, 0)] {
            let hits = ring
                .hits(Point3::new(0.0, 2.0, 0.5 + lift), Vec3::X, 1e-12)
                .unwrap();
            assert_eq!(hits.len(), want, "{hits:?}");
        }
        // Outer equator, tangent to the tube and leaning into the hole.
        let hits = ring
            .hits(Point3::new(0.0, 1.5, 0.0), inside, 1e-12)
            .unwrap();
        assert!(hits.len() >= 3, "{hits:?}");
        assert!(hits.iter().all(|h| h.to - h.from < 1e-6), "{hits:?}");
    }

    #[test]
    fn an_angle_moves_into_its_turn() {
        assert!((angle_from(1.0, 0.5) - (0.5 + TAU)).abs() < 1e-15);
        assert_eq!(angle_from(1.0, 1.0 - 1e-16), 1.0);
    }
}
