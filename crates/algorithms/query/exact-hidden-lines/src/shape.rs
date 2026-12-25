//! A face's surface in its own frame: signed distance, ray hits, parameters
//! and the contours a view sees on it.

use axiolid_core::{Frame3, Interval, Point2, Point3, Scalar, Vec3};
use axiolid_curve::{Circle3, Curve3, Line3};
use axiolid_surface::Surface;
use core::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::contour::TorusContour;
use crate::DrawnCurve;

/// Below this sine a direction counts as along an axis or in a plane.
const ALONG: Scalar = 1e-9;

#[derive(Debug, Clone, Copy)]
enum Family {
    Plane,
    Cylinder { r: Scalar },
    Elliptical { a: Scalar, b: Scalar },
    Cone { r: Scalar, slope: Scalar },
    Sphere { r: Scalar },
    Torus { major: Scalar, minor: Scalar },
}

/// An elementary surface with an orthonormal frame.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Shape {
    frame: Frame3,
    family: Family,
}

/// A stretch of a ray where it is on a surface: one crossing, or a touch.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Hit {
    pub(crate) from: Scalar,
    pub(crate) to: Scalar,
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
            Surface::BSpline(_) => return Err("a B-spline surface"),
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

    /// The torus a contour is of.
    pub(crate) fn torus_of(contour: &TorusContour) -> Self {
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

    fn local_distance(&self, l: Vec3) -> Scalar {
        let rho = l.x.hypot(l.y);
        match self.family {
            Family::Plane => l.z,
            Family::Cylinder { r } => rho - r,
            Family::Elliptical { a, b } => ((l.x / a).hypot(l.y / b) - 1.0) * a.min(b),
            Family::Cone { r, slope } => {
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
    pub(crate) fn hits(&self, p: Point3, d: Vec3, grain: Scalar) -> Vec<Hit> {
        let (l, q) = (self.local(p), self.turned(d));
        let flat = l.x * q.x + l.y * q.y;
        let across = q.x * q.x + q.y * q.y;
        // Coefficients from the constant up.
        let poly: Vec<Scalar> = match self.family {
            Family::Plane if q.z.abs() <= ALONG => return Vec::new(),
            Family::Plane => vec![l.z, q.z],
            Family::Cylinder { .. } | Family::Elliptical { .. } if across.sqrt() <= ALONG => {
                return Vec::new()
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
                _ => hits.push(Hit { from: s, to: s }),
            }
        }
        for s in polynomial_roots(&derivative(&poly)) {
            if near(s) && !hits.iter().any(|h| (h.from..=h.to).contains(&s)) {
                hits.push(Hit { from: s, to: s });
            }
        }
        hits.sort_by(|a, b| a.from.total_cmp(&b.from));
        hits
    }

    /// The contours a view along the unit direction `d` sees: the curves
    /// where the surface runs along it. `v` is the face's range of the second
    /// parameter, which bounds the rulings of a cylinder or cone.
    pub(crate) fn contours(&self, d: Vec3, v: (Scalar, Scalar)) -> Vec<(DrawnCurve, Interval)> {
        let f = &self.frame;
        let q = self.turned(d);
        let across = q.x.hypot(q.y);
        let turn = Interval::new(0.0, TAU);
        let ruling = |at: Vec3, along: Vec3| {
            let line = Line3 {
                origin: f.origin + self.world(at),
                direction: self.world(along),
            };
            (
                DrawnCurve::Curve(Curve3::Line(line)),
                Interval::new(v.0, v.1),
            )
        };
        let circle = |centre: Vec3, x: Vec3, y: Vec3, radius: Scalar| {
            let frame = Frame3 {
                origin: f.origin + self.world(centre),
                x,
                y,
                z: x.cross(y),
            };
            (
                DrawnCurve::Curve(Curve3::Circle(Circle3 { frame, radius })),
                turn,
            )
        };
        match self.family {
            Family::Plane => Vec::new(),
            Family::Cylinder { .. } | Family::Elliptical { .. } if across <= ALONG => Vec::new(),
            Family::Cylinder { r } => {
                let side = Vec3::new(-q.y, q.x, 0.0) * (r / across);
                vec![ruling(side, Vec3::Z), ruling(-side, Vec3::Z)]
            }
            Family::Elliptical { a, b } => {
                let u = (-q.x * b).atan2(q.y * a);
                let side = Vec3::new(a * u.cos(), b * u.sin(), 0.0);
                vec![ruling(side, Vec3::Z), ruling(-side, Vec3::Z)]
            }
            Family::Cone { r, slope } => {
                let lean = slope * q.z;
                if lean.abs() >= across {
                    return Vec::new();
                }
                let (middle, half) = (q.y.atan2(q.x), (lean / across).acos());
                [middle - half, middle + half]
                    .into_iter()
                    .map(|u| {
                        let e = Vec3::new(u.cos(), u.sin(), 0.0);
                        ruling(e * r, e * slope + Vec3::Z)
                    })
                    .collect()
            }
            Family::Sphere { r } => {
                let x = d.any_orthonormal_vector();
                vec![circle(Vec3::ZERO, x, d.cross(x), r)]
            }
            Family::Torus { major, minor } if q.z.abs() <= ALONG => {
                // Seen in its own plane: the top and bottom circles and the
                // two sections the view looks along.
                let up = Vec3::Z * minor;
                let e = self.world(Vec3::new(-q.y, q.x, 0.0) / across);
                let centre = Vec3::new(-q.y, q.x, 0.0) * (major / across);
                vec![
                    circle(up, f.x, f.y, major),
                    circle(-up, f.x, f.y, major),
                    circle(centre, e, f.z, minor),
                    circle(-centre, -e, f.z, minor),
                ]
            }
            Family::Torus { major, minor } => [false, true]
                .into_iter()
                .map(|inner| {
                    let c = TorusContour::new(*f, major, minor, q, inner);
                    (DrawnCurve::TorusContour(c), turn)
                })
                .collect(),
        }
    }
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
            let hits = ring.hits(Point3::new(0.0, 2.0, 0.5 + lift), Vec3::X, 1e-12);
            assert_eq!(hits.len(), want, "{hits:?}");
        }
        // Outer equator, tangent to the tube and leaning into the hole.
        let hits = ring.hits(Point3::new(0.0, 1.5, 0.0), inside, 1e-12);
        assert!(hits.len() >= 3, "{hits:?}");
        assert!(hits.iter().all(|h| h.to - h.from < 1e-6), "{hits:?}");
    }

    #[test]
    fn an_angle_moves_into_its_turn() {
        assert!((angle_from(1.0, 0.5) - (0.5 + TAU)).abs() < 1e-15);
        assert_eq!(angle_from(1.0, 1.0 - 1e-16), 1.0);
    }
}
