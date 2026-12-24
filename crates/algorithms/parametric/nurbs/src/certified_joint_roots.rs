//! Roots of `curve(t) = surface(u, v)` where a corner of the curve or a crease of the surface
//! runs through them (#209).
//!
//! The Krawczyk operator of the smooth query asks for its image strictly inside a parameter box,
//! and a root on the common side of two boxes is inside neither. Such a side is halved for ever
//! where it is a knot, for every box ends there. So the box is taken across the knots here, over
//! all the pieces it meets.
//!
//! Let `F(x) = curve(t) - surface(u, v)`, continuous over the box `B` and smooth on each piece,
//! and `J` a matrix of intervals holding the Jacobian of every piece over its part of `B`. For
//! `x`, `c` in `B`, `F(x) - F(c) = A (x - c)` with `A` in `J`: the segment from `c` to `x` runs
//! through finitely many pieces, and `A` is the mean of their Jacobians along it, which a matrix
//! of intervals holds with them. That is all the operator's proof needs, so with `Y` any matrix,
//! `K = c - Y F(c) + (1 - Y J) (B - c)` strictly inside `B` shows that `F` has exactly one root in
//! `B` and that it is in `K`.
//!
//! A root on the edge of the surface or at an end of the curve is no other matter once `F` goes on
//! past it: each axis is continued by point reflection, `S(e - d, v) = 2 S(e, v) - S(e + d, v)`, which
//! is continuous, keeps the derivative across the edge and has `2 S_v(e, v) - S_v(e + d, v)` along it.
//! [`alone`] says so that a box holds one root at most, whatever side of the edge it is on.

use axiolid_contracts::GeomResult;
use axiolid_core::{Point3, Scalar};

use crate::certified_bezier::{Cell, Interval};
use crate::certified_curve_surface_intersection::{
    determinant3_interval, dot3, inverse3, residual_norm_upper, TransverseCurveSurfaceIntersection3,
};
use crate::certified_projection::ParameterInterval;
use crate::certified_surface_bezier::Patch;

/// A box of `t`, `u` and `v`.
pub(crate) type Box3 = [ParameterInterval; 3];

/// Steps of narrowing before a root is given up as unresolved.
const STEPS: usize = 64;

/// How often a box is grown to hold its image, which may be longer than it along one axis where
/// the box's sides are not in the proportion the Jacobians ask for.
const GROWTH: usize = 12;

/// Whether `inner` lies in `outer`.
pub(crate) fn holds(outer: &Box3, inner: &Box3) -> bool {
    let mut axes = outer.iter().zip(inner);
    axes.all(|(o, i)| o.start <= i.start && i.end <= o.end)
}

/// The one root about `around`, and the box it is the only root in, within `domain`.
pub(crate) fn root_across_joints(
    cells: &[Cell],
    patches: &[Patch],
    around: &Box3,
    domain: &Box3,
    tolerance: Scalar,
) -> GeomResult<Option<(TransverseCurveSurfaceIntersection3, Box3)>> {
    let Some((only, first)) = contained(cells, patches, around, domain, domain)? else {
        return Ok(None);
    };
    // The root is certain, and is only narrowed down.
    let (mut found, mut image) = (only, Some(first));
    for _ in 0..STEPS {
        let Some((held, determinant)) = image else {
            return Ok(None);
        };
        for (b, k) in found.iter_mut().zip(&held) {
            (b.start, b.end) = (k.lower(), k.upper());
        }
        if determinant > 0.0 && found.iter().all(|b| b.end - b.start <= tolerance) {
            let root = certificate(cells, patches, &found, determinant)?;
            return Ok(Some((root, only)));
        }
        // Rounding may stop it short of the tolerance.
        image = operator(cells, patches, &found, domain)?.filter(|next| inside(&found, &next.0));
    }
    Ok(None)
}

/// A box about `around` that holds one root at most, of the curve and surface continued past
/// their ends; `None` where that is not shown.
pub(crate) fn alone(
    cells: &[Cell],
    patches: &[Patch],
    around: &Box3,
    domain: &Box3,
) -> GeomResult<Option<Box3>> {
    let mut beyond = *domain;
    for axis in &mut beyond {
        let half = 0.5 * (axis.end - axis.start);
        (axis.start, axis.end) = (axis.start - half, axis.end + half);
    }
    let found = contained(cells, patches, around, &beyond, domain)?;
    Ok(found.map(|(only, _)| only))
}

type Image = ([Interval; 3], Scalar);

fn inside(b: &Box3, k: &[Interval; 3]) -> bool {
    let mut axes = b.iter().zip(k);
    axes.all(|(b, k)| b.start < k.lower() && k.upper() < b.end)
}

/// A box about `around` and within `limit` whose image lies strictly inside it, with the image.
///
/// It starts half its width past `around` either way.
fn contained(
    cells: &[Cell],
    patches: &[Patch],
    around: &Box3,
    limit: &Box3,
    domain: &Box3,
) -> GeomResult<Option<(Box3, Image)>> {
    let mut found = *around;
    for (axis, whole) in found.iter_mut().zip(limit) {
        let half = 0.5 * (axis.end - axis.start);
        axis.start = (axis.start - half).max(whole.start);
        axis.end = (axis.end + half).min(whole.end);
    }
    for _ in 0..GROWTH {
        let Some(next) = operator(cells, patches, &found, domain)? else {
            return Ok(None);
        };
        if inside(&found, &next.0) {
            return Ok(Some((found, next)));
        }
        let was = found;
        for ((axis, k), whole) in found.iter_mut().zip(&next.0).zip(limit) {
            let more = 0.1 * (k.upper() - k.lower());
            axis.start = axis.start.min(k.lower() - more).max(whole.start);
            axis.end = axis.end.max(k.upper() + more).min(whole.end);
        }
        if found == was {
            return Ok(None);
        }
    }
    Ok(None)
}

/// The part of a cell or patch side `[start, end]` in `axis`, where it has a width.
fn part(axis: &ParameterInterval, start: Scalar, end: Scalar) -> Option<(Scalar, Scalar)> {
    let (from, to) = (axis.start.max(start), axis.end.min(end));
    (from < to).then_some((from, to))
}

/// The pieces of the curve and of the surface over a box.
fn pieces(cells: &[Cell], patches: &[Patch], over: &Box3) -> GeomResult<(Vec<Cell>, Vec<Patch>)> {
    let mut curve = Vec::new();
    for cell in cells {
        if let Some((from, to)) = part(&over[0], cell.start, cell.end) {
            curve.push(cell.restrict(from, to)?);
        }
    }
    let mut surface = Vec::new();
    for patch in patches {
        let u = part(&over[1], patch.u_start, patch.u_end);
        let v = part(&over[2], patch.v_start, patch.v_end);
        if let Some(((u0, u1), (v0, v1))) = u.zip(v) {
            surface.push(patch.restrict(u0, u1, v0, v1)?);
        }
    }
    Ok((curve, surface))
}

/// The Krawczyk operator over a box, and a lower bound on the determinant's size there.
fn operator(
    cells: &[Cell],
    patches: &[Patch],
    over: &Box3,
    domain: &Box3,
) -> GeomResult<Option<Image>> {
    // What lies past an end is read where it is reflected to.
    let mut folded = *over;
    let mut past = [false; 3];
    for ((axis, whole), past) in folded.iter_mut().zip(domain).zip(&mut past) {
        let (low, high) = (whole.start - axis.start, axis.end - whole.end);
        *past = low > 0.0 || high > 0.0;
        axis.end = axis.end.max(whole.start + low).min(whole.end);
        axis.start = axis.start.min(whole.end - high).max(whole.start);
    }
    let (curve, surface) = pieces(cells, patches, &folded)?;
    let (Some(first), Some(patch)) = (curve.first(), surface.first()) else {
        return Ok(None);
    };
    let minus = Interval::exact(-1.0)?;
    let mut columns: [Option<[Interval; 3]>; 3] = [None; 3];
    let mut join = |column: usize, with: [Interval; 3]| -> GeomResult<()> {
        columns[column] = Some(match columns[column] {
            None => with,
            Some(known) => {
                let mut both = known;
                for (both, with) in both.iter_mut().zip(with) {
                    *both = Interval::hull([*both, with])?;
                }
                both
            }
        });
        Ok(())
    };
    let negated = |d: [Interval; 3]| -> GeomResult<[Interval; 3]> {
        Ok([
            d[0].multiply(minus)?,
            d[1].multiply(minus)?,
            d[2].multiply(minus)?,
        ])
    };
    for cell in &curve {
        join(0, cell.derivative_intervals()?)?;
    }
    for patch in &surface {
        join(1, negated(patch.partial_u_intervals()?)?)?;
        join(2, negated(patch.partial_v_intervals()?)?)?;
    }
    let [Some(a), Some(mut b), Some(mut c)] = columns else {
        return Ok(None);
    };
    // Twice the derivative along an edge less the one beside it.
    let two = Interval::exact(2.0)?;
    for (column, across) in [(&mut b, past[2]), (&mut c, past[1])] {
        for slot in column.iter_mut().filter(|_| across) {
            let reflected = two.multiply(*slot)?.subtract(*slot)?;
            *slot = Interval::hull([*slot, reflected])?;
        }
    }
    let mut jacobian = [[minus; 3]; 3];
    for row in 0..3 {
        jacobian[row] = [a[row], b[row], c[row]];
    }
    let middle = |i: Interval| 0.5 * i.lower() + 0.5 * i.upper();
    let Some(inverse) = inverse3(jacobian.map(|row| row.map(middle))) else {
        return Ok(None);
    };
    // The end of the first pieces: on the knots the box is taken across, where it is.
    let at = [first.end, patch.u_end, patch.v_end];
    let on = first.point_at(at[0])?.euclidean()?;
    let under = patch.point_at(at[1], at[2])?.euclidean()?;
    let residual = [
        on[0].subtract(under[0])?,
        on[1].subtract(under[1])?,
        on[2].subtract(under[2])?,
    ];
    let mut image = [minus; 3];
    for (row, slot) in image.iter_mut().enumerate() {
        let mut sum = Interval::exact(at[row])?.subtract(dot3(inverse[row], residual)?)?;
        for column in 0..3 {
            let along = [
                jacobian[0][column],
                jacobian[1][column],
                jacobian[2][column],
            ];
            let identity = Interval::exact(if row == column { 1.0 } else { 0.0 })?;
            let left = identity.subtract(dot3(inverse[row], along)?)?;
            let reach = Interval::hull([
                Interval::exact(over[column].start)?.subtract(Interval::exact(at[column])?)?,
                Interval::exact(over[column].end)?.subtract(Interval::exact(at[column])?)?,
            ])?;
            sum = sum.add(left.multiply(reach)?)?;
        }
        *slot = sum;
    }
    let determinant = determinant3_interval(jacobian)?.absolute_lower_bound();
    Ok(Some((image, determinant)))
}

fn certificate(
    cells: &[Cell],
    patches: &[Patch],
    found: &Box3,
    determinant: Scalar,
) -> GeomResult<TransverseCurveSurfaceIntersection3> {
    let (curve, surface) = pieces(cells, patches, found)?;
    let mut residual = 0.0_f64;
    let mut ends = Vec::new();
    for cell in &curve {
        ends.push(cell.point_at(cell.end)?.euclidean()?);
        for patch in &surface {
            residual = residual.max(residual_norm_upper(cell, patch)?);
        }
    }
    for patch in &surface {
        ends.push(patch.point_at(patch.u_end, patch.v_end)?.euclidean()?);
    }
    let share = 1.0 / ends.len() as Scalar;
    let middle = |axis: usize| -> Scalar {
        let sum = ends
            .iter()
            .map(|p| 0.5 * p[axis].lower() + 0.5 * p[axis].upper());
        sum.map(|x| x * share).sum()
    };
    Ok(TransverseCurveSurfaceIntersection3 {
        curve_parameter: found[0],
        surface_u_parameter: found[1],
        surface_v_parameter: found[2],
        point: Point3::new(middle(0), middle(1), middle(2)),
        residual_upper_bound: residual,
        jacobian_determinant_lower_bound: determinant,
    })
}
