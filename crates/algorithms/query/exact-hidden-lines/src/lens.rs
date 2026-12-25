//! What a view does to points: where they are in the image, how near, and
//! which of them it keeps.

use axiolid_core::{Point3, Scalar, Vec3};

use crate::{CutBy, ExactDrawingError, ExactProjection, ExactView};

/// The view as the search for meetings uses it.
///
/// A mapped point has the image in `x` and `y` and in `z` a key that is
/// larger nearer the viewer and affine along the image of a straight line:
/// the depth in a parallel view, and one over the distance in a perspective
/// one. There the image is taken at the distance `screen`.
#[derive(Debug, Clone)]
pub(crate) struct Lens {
    pub(crate) view: ExactView,
    pub(crate) screen: Scalar,
}

/// From where a face is looked at.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Sight {
    /// Against this unit direction.
    Along(Vec3),
    /// From this point.
    From(Point3),
}

impl Lens {
    pub(crate) fn new(view: &ExactView, screen: Scalar) -> Self {
        Self {
            view: view.clone(),
            screen,
        }
    }

    pub(crate) fn sight(&self) -> Sight {
        match self.view.projection {
            ExactProjection::Parallel => Sight::Along(self.view.frame.z),
            ExactProjection::Perspective => Sight::From(self.view.frame.origin),
        }
    }

    /// The unit direction from a point to the viewer.
    pub(crate) fn toward(&self, p: Point3) -> Vec3 {
        match self.sight() {
            Sight::Along(d) => d,
            Sight::From(eye) => (eye - p).normalize_or_zero(),
        }
    }

    pub(crate) fn image(&self, p: Point3) -> Vec3 {
        let l = self.view.local(p);
        match self.view.projection {
            ExactProjection::Parallel => l,
            ExactProjection::Perspective => {
                let scale = -self.screen / l.z;
                Vec3::new(l.x * scale, l.y * scale, scale)
            }
        }
    }

    /// The depth along the frame's `z` of a mapped point's key.
    pub(crate) fn depth(&self, key: Scalar) -> Scalar {
        match self.view.projection {
            ExactProjection::Parallel => key,
            ExactProjection::Perspective => -self.screen / key,
        }
    }

    /// How far the image and the key of a point stray from those of a chord
    /// at most, when the point is within `off` of it in space. `None` where
    /// it might be at the eye.
    pub(crate) fn stray(&self, ends: &[Point3; 2], off: Scalar) -> Option<(Scalar, Scalar)> {
        match self.view.projection {
            ExactProjection::Parallel => Some((off, off)),
            ExactProjection::Perspective => {
                let [a, b] = ends.map(|p| self.view.local(p));
                let near = (-a.z).min(-b.z);
                let left = near - off;
                if near.is_nan() || left <= 0.5 * near {
                    return None;
                }
                let slope = (a.x.hypot(a.y) / -a.z).max(b.x.hypot(b.y) / -b.z);
                let image = self.screen * off * slope.hypot(1.0) / left;
                Some((image, self.screen * off / (near * left)))
            }
        }
    }

    /// How much larger a length at a point can be in the image.
    pub(crate) fn scale(&self, p: Point3) -> Scalar {
        match self.view.projection {
            ExactProjection::Parallel => 1.0,
            ExactProjection::Perspective => {
                let l = self.view.local(p);
                self.screen * (l.x.hypot(l.y) / -l.z).hypot(1.0) / -l.z
            }
        }
    }

    /// The fraction of a chord in space at a fraction of its image, from the
    /// keys of its ends.
    pub(crate) fn along(&self, keys: [Scalar; 2], f: Scalar) -> Scalar {
        match self.view.projection {
            ExactProjection::Parallel => f,
            ExactProjection::Perspective => f * keys[1] / ((1.0 - f) * keys[0] + f * keys[1]),
        }
    }
}

/// A plane a view keeps one side of.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Side {
    pub(crate) point: Point3,
    /// Unit, out of the kept side.
    pub(crate) normal: Vec3,
    /// What a cut is named after. The far depth and the border of the image
    /// only leave out: what they cut shows no section.
    pub(crate) by: Option<CutBy>,
}

impl Side {
    /// How far beyond the plane a point is.
    pub(crate) fn beyond(&self, p: Point3) -> Scalar {
        self.normal.dot(p - self.point)
    }
}

/// The planes of a view.
pub(crate) fn sides(view: &ExactView, tolerance: Scalar) -> Result<Vec<Side>, ExactDrawingError> {
    let invalid = |why| Err(ExactDrawingError::Invalid(why));
    let f = &view.frame;
    let mut out = Vec::new();
    let mut add = |point, normal: Vec3, by| {
        out.push(Side {
            point,
            normal: normal.normalize(),
            by,
        });
    };
    let perspective = view.projection == ExactProjection::Perspective;
    let known = |d: Option<Scalar>| d.is_none_or(Scalar::is_finite);
    if !known(view.near) || !known(view.far) {
        return invalid("a depth must be finite");
    }
    if perspective && view.near.is_none_or(|near| near > -8.0 * tolerance) {
        return invalid(
            "a perspective view needs a near depth below zero by more than the tolerance",
        );
    }
    if let (Some(near), Some(far)) = (view.near, view.far) {
        if far >= near {
            return invalid("the far depth must be below the near depth");
        }
    }
    if let Some(near) = view.near {
        add(f.origin + f.z * near, f.z, Some(CutBy::Near));
    }
    if let Some(far) = view.far {
        add(f.origin + f.z * far, -f.z, None);
    }
    for (k, plane) in view.clips.iter().enumerate() {
        let size = plane.normal.length();
        if !plane.point.is_finite() || !(size.is_finite() && size > 0.0) {
            return invalid("a clip plane needs a finite point and a normal that is not zero");
        }
        add(plane.point, plane.normal, Some(CutBy::Clip(k)));
    }
    if let Some(region) = view.region {
        let (lo, hi) = (region.min, region.max);
        if !(lo.is_finite() && hi.is_finite() && lo.x < hi.x && lo.y < hi.y) {
            return invalid("the image region must be a box with an inside");
        }
        for (axis, lo, hi) in [(f.x, lo.x, hi.x), (f.y, lo.y, hi.y)] {
            if perspective {
                // `u / -w <= hi`, and the other way about for `lo`.
                add(f.origin, axis + f.z * hi, None);
                add(f.origin, -axis - f.z * lo, None);
            } else {
                add(f.origin + axis * hi, axis, None);
                add(f.origin + axis * lo, -axis, None);
            }
        }
    }
    Ok(out)
}
