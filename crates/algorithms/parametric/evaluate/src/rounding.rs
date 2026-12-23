//! How far an evaluated point may be from the exact one (#460).
//!
//! A point of a curve or a surface is computed as a sum of rounded products, so it
//! is off by a few machine epsilons of the *magnitude of the terms* it is summed
//! from: at a site's coordinates of 5.6e6 by nanometres, however small the shape.
//! That magnitude depends on how this crate evaluates each family, which is why it
//! is stated here, beside the evaluators: a change of an evaluator has to revisit it.
//!
//! # The bound
//!
//! The computed point lies within [`POINT_EPSILONS`] `eps M` of the exact one, `eps`
//! being `f64::EPSILON` and `M` the scale [`surface_point_scale`] or
//! [`curve3_point_scale`] gives:
//!
//! | family | `M` |
//! |---|---|
//! | plane | `|o| + |u| Lu + |v| Lv` |
//! | cylinder | `|o| + 2 |r| s + |u| Lu + |v| Lv` |
//! | elliptical cylinder | `|o| + (|a| + |b|) s + ...` |
//! | cone | `|o| + 2 (|r| + |v| tan(angle)) s + ...` |
//! | sphere | `|o| + 3 |r| s + ...` |
//! | torus | `|o| + (2 R + 3 r) s + ...` |
//! | line | `|o| + |t| |d|` |
//! | circle | `|o| + (2 + |t|) |r| s` |
//! | ellipse | `|o| + (|a| + |b| + |t| max(|a|, |b|)) s` |
//! | polyline | `3 max |P|` |
//! | B-spline | `(p + 1) (w_max / w_min) max |P|`, `p` the sum of its degrees |
//!
//! with `o` the frame's origin, `s` its longest axis, and `Lu`, `Lv` the speeds
//! [`surface_speeds`] bounds. A coordinate sums at most twelve rounded terms of
//! magnitude at most `M` (`gamma_12 = 6 eps`), a vector's length takes a factor
//! `sqrt 3` (10.4 `eps`), and the rounding of an angle or a parameter, times the
//! speed there, is what the parameter terms hold. The library's sine, cosine and
//! tangent are taken to be within one unit in the last place.
//!
//! A B-spline's point is reached over `p` levels of de Boor's scheme in homogeneous
//! coordinates and divided by its weight. Each level adds at most `4 eps` of the
//! largest homogeneous coordinate `w_max max |P|`, and the division by at least
//! `w_min` gives `((8 p + 0.5) rho + 0.5) eps max |P|` a coordinate, `rho = w_max /
//! w_min`: with `sqrt 3` below `16 (p + 1) rho eps max |P|`. That is to first order
//! in `p rho eps`, so weights further apart than `1 / (64 p eps)` are refused, as is
//! one that is not positive.
//!
//! The parameter is taken as given: how far it stands from the one meant is the
//! caller's to add.

use axiolid_core::{Frame3, Point2, Scalar};
use axiolid_curve::Curve3;
use axiolid_surface::Surface;

/// How many machine epsilons of its scale an evaluated point is off by at most.
pub const POINT_EPSILONS: Scalar = 16.0;

/// Why a family or an instance of it has no stated rounding.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PointScaleError {
    /// The family has none here.
    Unsupported,
    /// A B-spline has a weight that is not positive.
    NonPositiveWeight,
    /// A B-spline's weights are too far apart for the bound to hold.
    WeightRatio,
    /// The scale is not finite.
    NotFinite,
}

impl core::fmt::Display for PointScaleError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Unsupported => "this family has no stated evaluation rounding",
            Self::NonPositiveWeight => "a B-spline weight is not positive",
            Self::WeightRatio => "a B-spline's weights are too far apart to bound its rounding",
            Self::NotFinite => "the scale of the evaluation is not finite",
        })
    }
}

impl core::error::Error for PointScaleError {}

fn finite(scale: Scalar) -> Result<Scalar, PointScaleError> {
    if scale.is_finite() {
        Ok(scale)
    } else {
        Err(PointScaleError::NotFinite)
    }
}

/// Largest length a frame axis carries (1 for an orthonormal frame).
fn frame_scale(frame: &Frame3) -> Scalar {
    frame.x.length().max(frame.y.length()).max(frame.z.length())
}

/// The largest `|cos t|` for `t` in `[a, b]`.
fn max_cos(a: Scalar, b: Scalar) -> Scalar {
    let (a, b) = (a.min(b), a.max(b));
    let k = (a / core::f64::consts::PI).ceil();
    if k * core::f64::consts::PI <= b {
        1.0
    } else {
        a.cos().abs().max(b.cos().abs())
    }
}

/// Bounds on `|S_u|` and `|S_v|` over the box from `lo` to `hi`, in closed form. A
/// B-spline has none here and reads `(0, 0)`: its points are bounded by its control
/// net.
///
/// # Errors
///
/// [`PointScaleError::Unsupported`] and [`PointScaleError::NotFinite`].
pub fn surface_speeds(
    surface: &Surface,
    lo: Point2,
    hi: Point2,
) -> Result<(Scalar, Scalar), PointScaleError> {
    let bounds = match surface {
        Surface::Plane(p) => (p.frame.x.length(), p.frame.y.length()),
        Surface::Cylinder(c) => (c.radius.abs() * frame_scale(&c.frame), c.frame.z.length()),
        Surface::EllipticalCylinder(c) => (
            c.semi_axis_x.abs().max(c.semi_axis_y.abs()) * frame_scale(&c.frame),
            c.frame.z.length(),
        ),
        Surface::Cone(c) => {
            let slope = c.semi_angle.tan();
            let radius = (c.radius + lo.y * slope)
                .abs()
                .max((c.radius + hi.y * slope).abs());
            let scale = frame_scale(&c.frame);
            (radius * scale, scale * (1.0 + slope * slope).sqrt())
        }
        Surface::Sphere(s) => {
            // |S_u| = r cos v, which vanishes at the poles: bounding it by r
            // would split near-polar patches round the pole for nothing.
            let r = s.radius.abs() * frame_scale(&s.frame);
            (r * max_cos(lo.y, hi.y), r)
        }
        Surface::Torus(t) => {
            let scale = frame_scale(&t.frame);
            (
                (t.major_radius.abs() + t.minor_radius.abs() * max_cos(lo.y, hi.y)) * scale,
                t.minor_radius.abs() * scale,
            )
        }
        // A B-spline patch is bounded by its control net instead.
        Surface::BSpline(_) => (0.0, 0.0),
        _ => return Err(PointScaleError::Unsupported),
    };
    if bounds.0.is_finite() && bounds.1.is_finite() {
        Ok(bounds)
    } else {
        Err(PointScaleError::NotFinite)
    }
}

/// The magnitude `M` of the terms the points of a surface over the box from `lo` to
/// `hi` are summed from: each computed point is within [`POINT_EPSILONS`] `eps M` of
/// the exact one (the [module documentation](self)).
///
/// It never grows for a box inside another, so one scale may stand for a whole
/// face.
///
/// # Errors
///
/// [`PointScaleError`].
pub fn surface_point_scale(
    surface: &Surface,
    lo: Point2,
    hi: Point2,
) -> Result<Scalar, PointScaleError> {
    if let Surface::BSpline(spline) = surface {
        return spline_scale(
            spline.control_points.iter().flatten().map(|p| p.length()),
            spline.weights.as_ref().map(|w| w.iter().flatten().copied()),
            Scalar::from(spline.u_degree) + Scalar::from(spline.v_degree),
        );
    }
    let (lu, lv) = surface_speeds(surface, lo, hi)?;
    let params = lo.x.abs().max(hi.x.abs()) * lu + lo.y.abs().max(hi.y.abs()) * lv;
    finite(match surface {
        Surface::Plane(p) => p.frame.origin.length() + params,
        Surface::Cylinder(c) => {
            c.frame.origin.length() + 2.0 * c.radius.abs() * frame_scale(&c.frame) + params
        }
        Surface::EllipticalCylinder(c) => {
            c.frame.origin.length()
                + (c.semi_axis_x.abs() + c.semi_axis_y.abs()) * frame_scale(&c.frame)
                + params
        }
        Surface::Cone(c) => {
            let reach = lo.y.abs().max(hi.y.abs());
            c.frame.origin.length()
                + 2.0 * (c.radius.abs() + reach * c.semi_angle.tan().abs()) * frame_scale(&c.frame)
                + params
        }
        Surface::Sphere(s) => {
            s.frame.origin.length() + 3.0 * s.radius.abs() * frame_scale(&s.frame) + params
        }
        Surface::Torus(t) => {
            t.frame.origin.length()
                + (2.0 * t.major_radius.abs() + 3.0 * t.minor_radius.abs()) * frame_scale(&t.frame)
                + params
        }
        _ => return Err(PointScaleError::Unsupported),
    })
}

/// The magnitude `M` of the terms the points of a curve over the parameters from
/// `t0` to `t1`, in either order, are summed from ([`surface_point_scale`]).
///
/// # Errors
///
/// [`PointScaleError`].
pub fn curve3_point_scale(
    curve: &Curve3,
    t0: Scalar,
    t1: Scalar,
) -> Result<Scalar, PointScaleError> {
    let t = t0.abs().max(t1.abs());
    finite(match curve {
        Curve3::Line(line) => line.origin.length() + t * line.direction.length(),
        Curve3::Circle(c) => {
            c.frame.origin.length() + (2.0 + t) * c.radius.abs() * frame_scale(&c.frame)
        }
        Curve3::Ellipse(e) => {
            let (a, b) = (e.semi_axis_x.abs(), e.semi_axis_y.abs());
            e.frame.origin.length() + (a + b + t * a.max(b)) * frame_scale(&e.frame)
        }
        Curve3::Polyline(p) => 3.0 * p.points.iter().map(|p| p.length()).fold(0.0, Scalar::max),
        Curve3::BSpline(spline) => {
            return spline_scale(
                spline.control_points.iter().map(|p| p.length()),
                spline.weights.as_ref().map(|w| w.iter().copied()),
                Scalar::from(spline.degree),
            )
        }
        _ => return Err(PointScaleError::Unsupported),
    })
}

/// A B-spline's `M`: the levels its points are summed over, the spread of its
/// weights and its farthest control point.
fn spline_scale(
    lengths: impl Iterator<Item = Scalar>,
    weights: Option<impl Iterator<Item = Scalar>>,
    degrees: Scalar,
) -> Result<Scalar, PointScaleError> {
    let largest = lengths.fold(0.0, Scalar::max);
    let ratio = match weights {
        None => 1.0,
        Some(weights) => {
            let (mut lo, mut hi) = (Scalar::INFINITY, 0.0_f64);
            for w in weights {
                if w.is_nan() || w <= 0.0 {
                    return Err(PointScaleError::NonPositiveWeight);
                }
                lo = lo.min(w);
                hi = hi.max(w);
            }
            hi / lo
        }
    };
    if ratio > 1.0 / (64.0 * degrees.max(1.0) * Scalar::EPSILON) {
        return Err(PointScaleError::WeightRatio);
    }
    finite((degrees + 1.0) * ratio * largest)
}

/// How far [`crate::surface::evaluate`]'s point at `(u, v)` is from the surface's
/// exact one there at most; `None` where no bound is stated ([`PointScaleError`]) or
/// a parameter is not finite.
#[must_use]
pub fn surface_point_error(surface: &Surface, u: Scalar, v: Scalar) -> Option<Scalar> {
    let at = Point2::new(u, v);
    let scale = surface_point_scale(surface, at, at).ok()?;
    at.is_finite()
        .then_some(POINT_EPSILONS * Scalar::EPSILON * scale)
}

/// How far [`crate::evaluate3`]'s point at `t` is from the curve's exact one there at
/// most; `None` where no bound is stated or `t` is not finite.
#[must_use]
pub fn curve3_point_error(curve: &Curve3, t: Scalar) -> Option<Scalar> {
    let scale = curve3_point_scale(curve, t, t).ok()?;
    t.is_finite()
        .then_some(POINT_EPSILONS * Scalar::EPSILON * scale)
}
