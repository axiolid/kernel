//! The contour of a torus seen from outside its plane.

use axiolid_core::{Frame3, Point3, Scalar, Vec3};

/// Half of a torus's contour under a parallel view: the points where the
/// surface runs along the view direction, by the angle `u` round the axis.
///
/// With `e(u)` the radial direction and `d` the view direction in the torus's
/// frame, the tube's angle solves `cos v (d . e) + sin v d_z = 0`, so
/// `(cos v, sin v)` is `(d_z, -(d . e))` made unit, and the other half has the
/// opposite sign. The curve is the torus's own, exact up to rounding, and
/// smooth for every direction out of the torus's plane.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TorusContour {
    frame: Frame3,
    major: Scalar,
    minor: Scalar,
    /// View direction in the torus's frame, turned so that `z >= 0`.
    view: Vec3,
    inner: bool,
}

impl TorusContour {
    pub(crate) fn new(
        frame: Frame3,
        major: Scalar,
        minor: Scalar,
        view: Vec3,
        inner: bool,
    ) -> Self {
        let view = if view.z < 0.0 { -view } else { view };
        Self {
            frame,
            major,
            minor,
            view,
            inner,
        }
    }

    /// The torus's frame.
    #[must_use]
    pub fn frame(&self) -> Frame3 {
        self.frame
    }

    /// The torus's radii: of the circle its tube runs round, and of the tube.
    #[must_use]
    pub fn radii(&self) -> (Scalar, Scalar) {
        (self.major, self.minor)
    }

    /// Whether this is the half on the inner side of the tube.
    #[must_use]
    pub fn is_inner(&self) -> bool {
        self.inner
    }

    /// The point at the angle `u` round the axis.
    #[must_use]
    pub fn point(&self, u: Scalar) -> Point3 {
        let (sin, cos) = u.sin_cos();
        let lean = self.view.x * cos + self.view.y * sin;
        let side = if self.inner { -1.0 } else { 1.0 };
        let scale = side * self.minor / self.view.z.hypot(lean);
        let (out, up) = (self.major + self.view.z * scale, -lean * scale);
        self.frame.origin
            + self.frame.x * (out * cos)
            + self.frame.y * (out * sin)
            + self.frame.z * up
    }

    /// The angle round the axis of a point.
    pub(crate) fn angle(&self, p: Point3) -> Scalar {
        let l = p - self.frame.origin;
        l.dot(self.frame.y).atan2(l.dot(self.frame.x))
    }

    /// How far the curve strays from its chord over `[a, b]`, at most.
    pub(crate) fn chord_bound(&self, a: Scalar, b: Scalar) -> Scalar {
        // With s = d . e: v' = -s' z / (s^2 + z^2), and
        // |v''| <= (|s''| z + 2 |s| |s'| |v'|) / (s^2 + z^2).
        let across = self.view.x.hypot(self.view.y);
        let z = self.view.z;
        let half = 0.5 * (b - a).abs();
        let middle = 0.5 * (a + b);
        let lean = (self.view.x * middle.cos() + self.view.y * middle.sin()).abs();
        let least = (lean - across * half).max(0.0);
        let q = least * least + z * z;
        let first = across * z / q;
        // s / (s^2 + z^2) is at most 1 / (2 z), and at most 1 / s.
        let ratio = (0.5 / z).min(if least > 0.0 {
            1.0 / least
        } else {
            Scalar::INFINITY
        });
        let second = across * z / q + 2.0 * across * ratio * first;
        let bend = self.major + self.minor * (1.0 + 2.0 * first + first * first + second);
        (4.0 * half * half) * 0.125 * bend * (1.0 + 1e-12)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn contour(tilt: Scalar, inner: bool) -> TorusContour {
        let frame = Frame3 {
            origin: Point3::new(1.0, 2.0, 3.0),
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        let view = Vec3::new(0.6 * tilt.sin(), 0.8 * tilt.sin(), tilt.cos());
        TorusContour::new(frame, 3.0, 1.0, view, inner)
    }

    #[test]
    fn the_chord_bound_holds() {
        for tilt in [0.0, 0.3, 1.2, 1.5, 1.57] {
            for inner in [false, true] {
                let c = contour(tilt, inner);
                for k in 0..200 {
                    let a = 0.05 * k as Scalar;
                    for h in [0.3, 0.01, 0.0005] {
                        let bound = c.chord_bound(a, a + h);
                        let (p, q) = (c.point(a), c.point(a + h));
                        for i in 1..20 {
                            let f = i as Scalar / 20.0;
                            let off = (c.point(a + h * f) - (p + (q - p) * f)).length();
                            assert!(off <= bound + 1e-14, "{tilt} {a} {h}: {off} > {bound}");
                        }
                    }
                }
            }
        }
    }
}
