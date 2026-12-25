//! Contours of B-spline surfaces: where a viewer looks along the surface
//! (#569, ADR 0123).
//!
//! With the homogeneous point `(A, w)` of a rational surface, its normal is
//! along `w A_u x A_v + w_u A_v x A + w_v A x A_u`, and for a viewer in a
//! direction `d` the contour is where that is square to `d`. For an eye at
//! `E`, `A` is taken from there, `A - w E`, and the contour is where
//! `A . (A_u x A_v) = 0`. Both are Bernstein polynomials on each Bezier patch,
//! so the zero set is traced with certified topology like a section (ADR
//! 0077): every branch and every closed loop in the window is found.

use axiolid_core::{Point2, Point3, Scalar, Vec3};
use axiolid_curve::{BSplineSurface, Carrier, Field2, ImplicitSection3, PatchField2};

use crate::exact_surface_intersection::ExactIntersectionRefusal;
use crate::implicit_section::refusal_of;
use crate::implicit_trace::{trace, Periodic, TraceRefusal};
use crate::spline_field::{bezier_net, Bern};
use axiolid_curve::implicit::Cell;

/// From where a surface is looked at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Viewer {
    /// From far away, in this direction.
    Direction(Vec3),
    /// From this point.
    Eye(Point3),
}

fn cross(a: &[Bern; 3], b: &[Bern; 3]) -> [Bern; 3] {
    core::array::from_fn(|k| {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        a[i].mul(&b[j]).add(&a[j].mul(&b[i]), -1.0)
    })
}

fn dot(a: &[Bern; 3], b: &[Bern; 3]) -> Bern {
    let first = a[0].mul(&b[0]);
    first.add(&a[1].mul(&b[1]), 1.0).add(&a[2].mul(&b[2]), 1.0)
}

fn along(a: &[Bern; 3], d: Vec3) -> Bern {
    a[0].scaled(d.x).add(&a[1], d.y).add(&a[2], d.z)
}

fn largest<'a>(all: impl IntoIterator<Item = &'a Bern>) -> Scalar {
    let each = all.into_iter().flat_map(|b| &b.c);
    each.fold(0.0, |m: Scalar, c| m.max(c.abs()))
}

/// How the surface is turned to the viewer, times a positive factor: zero on
/// the contour. `None` for a surface that is not clamped or has no patches,
/// and `Some(None)` where it is seen edge-on all over.
#[allow(clippy::needless_range_loop)] // patch grid by index
fn contour_field(
    surface: &BSplineSurface,
    viewer: Viewer,
) -> Result<Option<Field2>, ExactIntersectionRefusal> {
    let bad = ExactIntersectionRefusal::UnsupportedPair;
    let (p, q, u_breaks, v_breaks, net) = bezier_net(surface).ok_or(bad.clone())?;
    let (nu, nv) = (u_breaks.len() - 1, v_breaks.len() - 1);
    if p == 0 || q == 0 {
        return Err(bad);
    }
    let from = match viewer {
        Viewer::Direction(_) => surface.control_points[0][0],
        Viewer::Eye(eye) => eye,
    };
    let rational = surface.weights.is_some();
    let mut patches = Vec::with_capacity(nu * nv);
    let (mut degree, mut size, mut most) = ((0, 0), 0.0, 0.0);
    for iu in 0..nu {
        for jv in 0..nv {
            let part = |k: usize| {
                let ends = (0..=p).flat_map(|a| (0..=q).map(move |b| (a, b)));
                let shift = if k < 3 { from[k] } else { 0.0 };
                let c = ends.map(|(a, b)| net[iu][jv][a][b][k] - net[iu][jv][a][b][3] * shift);
                Bern {
                    p,
                    q,
                    c: c.collect(),
                }
            };
            let (hu, hv) = (
                u_breaks[iu + 1] - u_breaks[iu],
                v_breaks[jv + 1] - v_breaks[jv],
            );
            let point = [part(0), part(1), part(2)];
            let slope_u: [Bern; 3] = core::array::from_fn(|k| point[k].slope(true, hu));
            let slope_v: [Bern; 3] = core::array::from_fn(|k| point[k].slope(false, hv));
            let flat = cross(&slope_u, &slope_v);
            let area = largest(&slope_u) * largest(&slope_v);
            let f = match viewer {
                Viewer::Eye(_) => {
                    most = Scalar::max(most, area * largest(&point));
                    dot(&point, &flat)
                }
                Viewer::Direction(d) if !rational => {
                    most = Scalar::max(most, area * d.length());
                    along(&flat, d)
                }
                Viewer::Direction(d) => {
                    let w = part(3);
                    let (wu, wv) = (w.slope(true, hu), w.slope(false, hv));
                    most = Scalar::max(most, area * d.length() * largest([&w]));
                    let one = w.mul(&along(&flat, d));
                    let two = wu.mul(&along(&cross(&slope_v, &point), d));
                    let three = wv.mul(&along(&cross(&point, &slope_u), d));
                    one.add(&two, 1.0).add(&three, 1.0)
                }
            };
            size = Scalar::max(size, largest([&f]));
            degree = (f.p, f.q);
            patches.push(f.c);
        }
    }
    if !size.is_finite() {
        return Err(bad);
    }
    if size <= 1e-11 * most {
        return Ok(None);
    }
    let field = PatchField2 {
        u_breaks,
        v_breaks,
        u_degree: degree.0,
        v_degree: degree.1,
        patches,
    };
    if creased(&field, 1e-9 * most) {
        return Err(bad);
    }
    Ok(Some(Field2::Patches(field)))
}

/// Whether the field jumps from one patch to the next, as along a crease.
fn creased(field: &PatchField2, slack: Scalar) -> bool {
    let (nu, nv) = (field.u_breaks.len() - 1, field.v_breaks.len() - 1);
    let (p, q) = (field.u_degree, field.v_degree);
    let at = |i: usize, j: usize, a: usize, b: usize| field.patches[i * nv + j][a * (q + 1) + b];
    let along_u = (1..nu).any(|i| {
        let ends = (0..nv).flat_map(|j| (0..=q).map(move |b| (j, b)));
        ends.into_iter()
            .any(|(j, b)| (at(i - 1, j, p, b) - at(i, j, 0, b)).abs() > slack)
    });
    let along_v = (1..nv).any(|j| {
        let ends = (0..nu).flat_map(|i| (0..=p).map(move |a| (i, a)));
        ends.into_iter()
            .any(|(i, a)| (at(i, j - 1, a, q) - at(i, j, a, 0)).abs() > slack)
    });
    along_u || along_v
}

/// The contour of a B-spline surface in a window of its parameters (its whole
/// domain when `None`), as curves on it: where a viewer looks along it. A
/// surface seen edge-on all over has none.
///
/// # Errors
///
/// - `UnsupportedPair`: a surface that is not clamped, of degree zero, not
///   finite, or with a crease, along which its normal jumps.
/// - `Undecided`: the trace ran out of budget, or met a singular point it
///   could not match to the signs about it.
pub fn surface_contours(
    surface: &BSplineSurface,
    viewer: Viewer,
    window: Option<(Point2, Point2)>,
) -> Result<Vec<ImplicitSection3>, ExactIntersectionRefusal> {
    let Some(field) = contour_field(surface, viewer)? else {
        return Ok(Vec::new());
    };
    let ((u0, u1), (v0, v1)) = surface
        .domain()
        .ok_or(ExactIntersectionRefusal::UnsupportedPair)?;
    let (lo, hi) = window.unwrap_or((Point2::new(u0, v0), Point2::new(u1, v1)));
    // A little past the window, so a contour that reaches its edge is found
    // there and not on the trace's own.
    let pad = (hi - lo) * 1e-6;
    let domain = Cell {
        lo: lo - pad,
        hi: hi + pad,
    };
    let curves = match trace(&field, domain, Periodic { u: false, v: false }) {
        Ok(curves) => curves,
        // The surface turns away and back in a point: no contour.
        Err(TraceRefusal::Touching(_)) => return Ok(Vec::new()),
        Err(refusal) => return Err(refusal_of(refusal)),
    };
    let (lo, hi) = (lo.max(Point2::new(u0, v0)), hi.min(Point2::new(u1, v1)));
    let within = curves.iter().flat_map(|c| c.clipped(lo, hi));
    Ok(within
        .map(|curve| ImplicitSection3 {
            carrier: Carrier::Spline(Box::new(surface.clone())),
            curve,
        })
        .collect())
}
