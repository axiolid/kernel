//! Whether two faces lie on one surface, whatever their frames.

use axiolid_core::{Frame3, Point2, Point3, Scalar, Tolerance, Vec3};
use axiolid_curve::{Circle3, Curve3, Ellipse3};
use axiolid_surface::Surface;
use core::f64::consts::TAU;

use crate::predicate;
use crate::report::{self, ToleranceDecisionKind};

/// Whether two supports are the same surface point set: a column's
/// half-walls lie on one cylinder parameterised from opposite sides, and two
/// operands' coplanar faces on one plane with unrelated frames.
///
/// Within tolerance in `f64`, the exact predicate decides whether the two
/// are exactly one surface; a reading it does not confirm is reported
/// ([`ToleranceDecisionKind::CoincidentSupports`], #236).
pub(crate) fn same_support(a: &Surface, b: &Surface, tolerance: Tolerance) -> bool {
    let Some((linear, angular)) = support_offsets(a, b) else {
        return false;
    };
    report::support(
        ToleranceDecisionKind::CoincidentSupports,
        linear,
        angular,
        tolerance,
        || predicate::same_support(a, b),
    )
    .holds()
}

/// How far apart two supports of one family are, in `f64`: the largest
/// offset (linear) and turn (angular) a reading of them as one would need,
/// or `None` when no tolerance makes them one (other families, opposite
/// cones).
fn support_offsets(a: &Surface, b: &Surface) -> Option<(Scalar, Scalar)> {
    let turn = |x: Vec3, y: Vec3| x.normalize().cross(y.normalize()).length();
    let off_axis = |o1: Point3, o2: Point3, z: Vec3| (o2 - o1).cross(z.normalize()).length();
    let gap = |x: Scalar, y: Scalar| (x - y).abs();
    let finite = |(l, a): (Scalar, Scalar)| (l.is_finite() && a.is_finite()).then_some((l, a));
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => finite((
            (q.frame.origin - p.frame.origin)
                .dot(p.frame.z.normalize())
                .abs(),
            turn(p.frame.z, q.frame.z),
        )),
        (Surface::Cylinder(p), Surface::Cylinder(q)) => finite((
            gap(p.radius, q.radius).max(off_axis(p.frame.origin, q.frame.origin, p.frame.z)),
            turn(p.frame.z, q.frame.z),
        )),
        (Surface::EllipticalCylinder(p), Surface::EllipticalCylinder(q)) => {
            let axis = off_axis(p.frame.origin, q.frame.origin, p.frame.z);
            let tilt = turn(p.frame.z, q.frame.z);
            // The same ellipse, with the axes possibly named the other way.
            let named = |sx: Scalar, sy: Scalar, x: Vec3| {
                (
                    axis.max(gap(p.semi_axis_x, sx)).max(gap(p.semi_axis_y, sy)),
                    tilt.max(turn(p.frame.x, x)),
                )
            };
            let (l1, a1) = named(q.semi_axis_x, q.semi_axis_y, q.frame.x);
            let (l2, a2) = named(q.semi_axis_y, q.semi_axis_x, q.frame.y);
            finite(if l1.max(a1) <= l2.max(a2) {
                (l1, a1)
            } else {
                (l2, a2)
            })
        }
        (Surface::Cone(p), Surface::Cone(q)) => {
            // One nappe: the same apex, opening the same way at the same
            // angle.
            let (tp, tq) = (p.semi_angle.tan(), q.semi_angle.tan());
            if tp == 0.0 || tq == 0.0 {
                return None;
            }
            let apex = |c: &axiolid_surface::Cone, t: Scalar| {
                c.frame.origin - c.frame.z.normalize() * (c.radius / t)
            };
            let (zp, zq) = (p.frame.z * tp.signum(), q.frame.z * tq.signum());
            if zp.dot(zq) <= 0.0 || (tp.abs() - tq.abs()).abs() > 1e-12 * (1.0 + tp.abs()) {
                return None;
            }
            finite(((apex(p, tp) - apex(q, tq)).length(), turn(zp, zq)))
        }
        (Surface::Sphere(p), Surface::Sphere(q)) => finite((
            gap(p.radius, q.radius).max((p.frame.origin - q.frame.origin).length()),
            0.0,
        )),
        (Surface::Torus(p), Surface::Torus(q)) => finite((
            gap(p.major_radius, q.major_radius)
                .max(gap(p.minor_radius, q.minor_radius))
                .max((p.frame.origin - q.frame.origin).length()),
            turn(p.frame.z, q.frame.z),
        )),
        _ => (a == b).then_some((0.0, 0.0)),
    }
}

/// Which parameters of a surface are angles, periodic with `2 pi`.
pub(crate) fn periods(surface: &Surface) -> (bool, bool) {
    match surface {
        Surface::Cylinder(_)
        | Surface::EllipticalCylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_) => (true, false),
        Surface::Torus(_) => (true, true),
        _ => (false, false),
    }
}

/// The window a face's sections are traced in: its parameter box, a little
/// larger so edges on the box are inside it; a whole turn exactly where the
/// face goes all the way round, and a sphere's latitudes no further than
/// its poles.
pub(crate) fn window(surface: &Surface, lo: Point2, hi: Point2) -> (Point2, Point2) {
    let (pu, pv) = periods(surface);
    let pad = 1e-6 * (1.0 + (hi - lo).length());
    let (mut a, mut b) = (lo - Point2::splat(pad), hi + Point2::splat(pad));
    // A whole turn starts off the face's own seam angle by an irrational
    // fraction of a radian, so the window's edge is never where a symmetric
    // section crosses or turns; pieces are moved into the face's range
    // afterwards.
    let offset = 0.123_456_789_012_345_67;
    if pu && hi.x - lo.x >= TAU - 1e-9 {
        (a.x, b.x) = (lo.x + offset, lo.x + offset + TAU);
    }
    if pv && hi.y - lo.y >= TAU - 1e-9 {
        (a.y, b.y) = (lo.y + offset, lo.y + offset + TAU);
    }
    if matches!(surface, Surface::Sphere(_)) {
        a.y = a.y.max(-core::f64::consts::FRAC_PI_2);
        b.y = b.y.min(core::f64::consts::FRAC_PI_2);
    }
    (a, b)
}

/// The surface with its frame's rounding residue cleared: a component of
/// the origin or an axis that is only a few ulps of the frame's own size
/// (the `6e-17` a constructor's `cos(pi/2)` leaves) becomes zero. Two
/// pipes built at right angles then meet as the Steinmetz pair they were
/// meant to be, not as skew cylinders 1e-16 apart whose section is
/// singular in all but name. The change is far below any tolerance.
pub(crate) fn cleaned(surface: &Surface) -> Surface {
    let clean_vec = |v: Vec3, scale: Scalar| {
        let floor = 8.0 * Scalar::EPSILON * scale;
        let c = |x: Scalar| if x.abs() <= floor { 0.0 } else { x };
        Vec3::new(c(v.x), c(v.y), c(v.z))
    };
    let frame = |f: axiolid_core::Frame3, size: Scalar| {
        let scale = f.origin.abs().max_element().max(size);
        axiolid_core::Frame3 {
            origin: clean_vec(f.origin, scale),
            x: clean_vec(f.x, f.x.abs().max_element()),
            y: clean_vec(f.y, f.y.abs().max_element()),
            z: clean_vec(f.z, f.z.abs().max_element()),
        }
    };
    match surface {
        Surface::Plane(p) => Surface::Plane(axiolid_surface::Plane {
            frame: frame(p.frame, 1.0),
        }),
        Surface::Cylinder(c) => Surface::Cylinder(axiolid_surface::Cylinder {
            frame: frame(c.frame, c.radius),
            ..*c
        }),
        Surface::EllipticalCylinder(c) => {
            Surface::EllipticalCylinder(axiolid_surface::EllipticalCylinder {
                frame: frame(c.frame, c.semi_axis_x.max(c.semi_axis_y)),
                ..*c
            })
        }
        Surface::Cone(c) => Surface::Cone(axiolid_surface::Cone {
            frame: frame(c.frame, c.radius.abs()),
            ..*c
        }),
        Surface::Sphere(s) => Surface::Sphere(axiolid_surface::Sphere {
            frame: frame(s.frame, s.radius),
            ..*s
        }),
        Surface::Torus(t) => Surface::Torus(axiolid_surface::Torus {
            frame: frame(t.frame, t.major_radius + t.minor_radius),
            ..*t
        }),
        other => other.clone(),
    }
}

/// What rounding leaves of a touch at a point: some units in the last place of its coordinates.
///
/// Not the rounding floor of the report: that covers whole constructions and grows with how far out
/// the operands are, to micrometres where two crossings a micrometre deep are two.
pub(crate) fn hair(at: Point3) -> Scalar {
    128.0 * Scalar::EPSILON * at.abs().max_element().max(1.0)
}

/// [`hair`] where two surfaces lie.
fn hair_of(a: &Surface, b: &Surface) -> Scalar {
    let size = |s: &Surface| match s {
        Surface::Plane(p) => p.frame.origin.abs(),
        Surface::Cylinder(c) => c.frame.origin.abs() + Vec3::splat(c.radius),
        Surface::Cone(c) => c.frame.origin.abs() + Vec3::splat(c.radius.abs()),
        Surface::Sphere(s) => s.frame.origin.abs() + Vec3::splat(s.radius),
        Surface::Torus(t) => t.frame.origin.abs() + Vec3::splat(t.major_radius + t.minor_radius),
        _ => Vec3::ZERO,
    };
    hair(size(a).max(size(b)))
}

/// The two ellipses in which cylinders of one radius with crossing axes meet, if radii and axes agree
/// but for rounding. Both have the shared direction, across both axes, for their `y`.
pub(crate) fn crossing_cylinders(a: &Surface, b: &Surface) -> Option<[Curve3; 2]> {
    let (ellipses, off) = nearly_crossing(a, b)?;
    (off <= hair_of(a, b)).then_some(ellipses)
}

/// [`crossing_cylinders`] within the caller's tolerance, on the report.
pub(crate) fn read_crossing_cylinders(
    a: &Surface,
    b: &Surface,
    tolerance: Tolerance,
) -> Option<[Curve3; 2]> {
    let (ellipses, off) = nearly_crossing(a, b)?;
    report::near(ToleranceDecisionKind::CrossingCylinders, off, tolerance).then_some(ellipses)
}

/// The ellipses, and how far a cylinder is from being one of the two they are of.
fn nearly_crossing(a: &Surface, b: &Surface) -> Option<([Curve3; 2], Scalar)> {
    let (Surface::Cylinder(a), Surface::Cylinder(b)) = (a, b) else {
        return None;
    };
    let (u, v) = (a.frame.z.normalize(), b.frame.z.normalize());
    let across = u.cross(v);
    let sine = across.length();
    // Nearly along each other they meet in ellipses too long to be told.
    if sine < 1e-3 {
        return None;
    }
    let across = across / sine;
    let between = b.frame.origin - a.frame.origin;
    let apart = between.dot(across);
    // Where the axes are nearest.
    let along = between.cross(v).dot(across) / sine;
    let centre = a.frame.origin + u * along + across * (0.5 * apart);
    let radius = 0.5 * (a.radius + b.radius);
    let ellipse = |way: Vec3| {
        let x = way.normalize();
        Curve3::Ellipse(Ellipse3 {
            frame: Frame3 {
                origin: centre,
                x,
                y: across,
                z: x.cross(across),
            },
            semi_axis_x: radius / u.cross(x).length(),
            semi_axis_y: radius,
        })
    };
    let off = apart.abs().max((a.radius - b.radius).abs());
    Some(([ellipse(u + v), ellipse(u - v)], off))
}

/// The two circles in which a torus meets a plane square to its axis or along it, if the plane is one but
/// for rounding (#560). Tilted by that alone, the plane would cut the torus in slivers no number tells
/// from a touch, just where its seams are.
pub(crate) fn torus_circles(a: &Surface, b: &Surface) -> Option<[Curve3; 2]> {
    let (Surface::Torus(t), Surface::Plane(p)) = (a, b) else {
        return match (a, b) {
            (Surface::Plane(_), Surface::Torus(_)) => torus_circles(b, a),
            _ => None,
        };
    };
    let residue = hair_of(a, b);
    let (axis, normal) = (t.frame.z.normalize(), p.frame.z.normalize());
    let reach = t.major_radius + t.minor_radius;
    // How far the plane is from the torus's centre, along its own normal.
    let off = (p.frame.origin - t.frame.origin).dot(normal);
    let circle = |origin: Point3, x: Vec3, y: Vec3, radius: Scalar| {
        let z = x.cross(y);
        Curve3::Circle(Circle3 {
            frame: Frame3 { origin, x, y, z },
            radius,
        })
    };
    if normal.cross(axis).length() * reach <= residue {
        let up = off * normal.dot(axis).signum();
        let half = (t.minor_radius - up) * (t.minor_radius + up);
        // Within the tube, and not where it only touches ([`grazes`]).
        if half <= 0.0 {
            return None;
        }
        let centre = t.frame.origin + axis * up;
        let ring = |radius| circle(centre, t.frame.x, t.frame.y, radius);
        let half = half.sqrt();
        return Some([ring(t.major_radius + half), ring(t.major_radius - half)]);
    }
    if normal.dot(axis).abs() * reach <= residue && off.abs() <= residue {
        let out = axis.cross(normal).normalize();
        let tube = |out: Vec3| {
            circle(
                t.frame.origin + out * t.major_radius,
                out,
                axis,
                t.minor_radius,
            )
        };
        return Some([tube(out), tube(-out)]);
    }
    None
}

/// Whether a torus or sphere touches a plane, or a cylinder or cone about one axis with it, to within
/// rounding, all the way round or in a point, without crossing it (#121).
///
/// Both are what their sections through the axis sweep: a circle, and a line. They touch where the line
/// is as far from the circle's centre as its radius.
pub(crate) fn grazes(a: &Surface, b: &Surface) -> bool {
    let residue = hair_of(a, b);
    touches(a, b, residue) || touches(b, a, residue)
}

fn touches(round: &Surface, other: &Surface, residue: Scalar) -> bool {
    // The axis, the other's distance from it and slope at the axis's origin.
    let (origin, axis) = match (round, other) {
        (Surface::Sphere(s), Surface::Plane(p)) => {
            let far = (s.frame.origin - p.frame.origin).dot(p.frame.z.normalize());
            return (far.abs() - s.radius).abs() <= residue;
        }
        (Surface::Torus(t), _) => (t.frame.origin, t.frame.z.normalize()),
        (Surface::Sphere(_), Surface::Cylinder(c)) => (c.frame.origin, c.frame.z.normalize()),
        (Surface::Sphere(_), Surface::Cone(c)) => (c.frame.origin, c.frame.z.normalize()),
        _ => return false,
    };
    let on_axis = |p: Point3| (p - origin).cross(axis).length() <= residue;
    let along = |z: Vec3, reach: Scalar| z.normalize().cross(axis).length() * reach <= residue;
    // The circle in the plane through the axis: how far out, how far along, how large.
    let (out, up, radius) = match round {
        Surface::Torus(t) => (t.major_radius, 0.0, t.minor_radius),
        Surface::Sphere(s) if on_axis(s.frame.origin) => {
            (0.0, (s.frame.origin - origin).dot(axis), s.radius)
        }
        _ => return false,
    };
    let reach = out + radius;
    // How far the line is from the circle's centre.
    let far = match other {
        Surface::Plane(p) if along(p.frame.z, reach) => (p.frame.origin - origin).dot(axis) - up,
        Surface::Cylinder(c) if on_axis(c.frame.origin) && along(c.frame.z, reach) => {
            c.radius - out
        }
        Surface::Cone(c) if on_axis(c.frame.origin) && along(c.frame.z, reach) => {
            let turned = c.frame.z.dot(axis).signum();
            let height = turned * (up - (c.frame.origin - origin).dot(axis));
            let (sin, cos) = c.semi_angle.sin_cos();
            (c.radius - out) * cos + height * sin
        }
        _ => return false,
    };
    (far.abs() - radius).abs() <= residue
}

/// A box of a face's parameters.
type Window = (Point2, Point2);

/// Whether a torus and a tube of its radius, cylinder or torus, go on in each other: the faces lie
/// [`beside`] each other.
///
/// There the two touch all along the circle between them, and no section can be traced.
pub(crate) fn go_on(a: &Surface, of_a: Window, b: &Surface, of_b: Window) -> bool {
    let tube = |s: &Surface| match s {
        Surface::Cylinder(c) => Some(c.radius),
        Surface::Torus(t) => Some(t.minor_radius),
        _ => None,
    };
    let (Some(one), Some(two)) = (tube(a), tube(b)) else {
        return false;
    };
    let straight = matches!((a, b), (Surface::Cylinder(_), Surface::Cylinder(_)));
    !straight && (one - two).abs() <= hair_of(a, b) && beside(a, of_a, b, of_b)
}

/// Whether faces on two tubes, cylinders or tori, lie on either side of a plane across one of them, to
/// within rounding (#121): they can meet in that plane only, where they end.
pub(crate) fn beside(a: &Surface, of_a: Window, b: &Surface, of_b: Window) -> bool {
    let residue = hair_of(a, b);
    // Across each tube at either end of its face.
    let ways = |s: &Surface, window: Window| match s {
        Surface::Cylinder(c) => vec![c.frame.z.normalize()],
        Surface::Torus(t) => [window.0.x, window.1.x]
            .map(|u| t.frame.y * u.cos() - t.frame.x * u.sin())
            .to_vec(),
        _ => Vec::new(),
    };
    ways(a, of_a).into_iter().chain(ways(b, of_b)).any(|way| {
        let (Some(one), Some(two)) = (reach(a, of_a, way), reach(b, of_b, way)) else {
            return false;
        };
        one.1 <= two.0 + residue || two.1 <= one.0 + residue
    })
}

/// Bounds on where a tube's face lies along a direction.
fn reach(surface: &Surface, (lo, hi): Window, way: Vec3) -> Option<(Scalar, Scalar)> {
    let product = |a: (Scalar, Scalar), b: (Scalar, Scalar)| {
        let all = [a.0 * b.0, a.0 * b.1, a.1 * b.0, a.1 * b.1];
        let least = all.into_iter().fold(Scalar::INFINITY, Scalar::min);
        (
            least,
            all.into_iter().fold(Scalar::NEG_INFINITY, Scalar::max),
        )
    };
    // How far a turn from one angle to another reaches, at a radius of one.
    let round = |x: Vec3, y: Vec3| {
        let (c, s) = (way.dot(x), way.dot(y));
        let at = |u: Scalar| c * u.cos() + s * u.sin();
        let size = c.hypot(s);
        let passes = |peak: Scalar| peak + TAU * ((lo.x - peak) / TAU).ceil() <= hi.x;
        let top = s.atan2(c);
        let (a, b) = (at(lo.x), at(hi.x));
        (
            if passes(top + 0.5 * TAU) {
                -size
            } else {
                a.min(b)
            },
            if passes(top) { size } else { a.max(b) },
        )
    };
    let (from, parts) = match surface {
        Surface::Cylinder(c) => {
            let long = product((lo.y, hi.y), (way.dot(c.frame.z), way.dot(c.frame.z)));
            let wide = product(round(c.frame.x, c.frame.y), (c.radius, c.radius));
            (c.frame.origin, [long, wide])
        }
        Surface::Torus(t) => {
            let out = (
                t.major_radius - t.minor_radius,
                t.major_radius + t.minor_radius,
            );
            let up = (way.dot(t.frame.z) * t.minor_radius).abs();
            (
                t.frame.origin,
                [product(round(t.frame.x, t.frame.y), out), (-up, up)],
            )
        }
        _ => return None,
    };
    let from = way.dot(from);
    Some((
        from + parts[0].0 + parts[1].0,
        from + parts[0].1 + parts[1].1,
    ))
}
