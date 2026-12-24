//! Exact fixed-reference sweeps of profiles along chains of segments and
//! arcs (#122).
//!
//! The profile stands square to the chain with its `x` along the reference,
//! as `axiolid_construct::pipe` lays it. Along a segment that is an exact
//! extrusion; along an arc whose plane holds the reference, or is square to
//! it, the profile turns with the arc and no further, an exact revolution. The
//! bodies of the pieces are built one by one, and sewn without the caps in
//! which they meet.
//!
//! Refused by name: whatever `fixed_reference_plan` refuses, corners among
//! it, an arc oblique to the reference by more than the tolerance, whose walls
//! twist, and profiles that
//! the extrusion or the revolution refuse. Whether far parts of the chain run
//! into each other is not looked at.

use axiolid_brep::ExactBRep;
use axiolid_brep_boolean::mend::{loose, sew, Sewn};
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_construct::pipe::{fixed_reference_plan, FixedReferencePlan, PathPiece};
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Mat3, Point3, Scalar, Tolerance, Transform3, Vec3};
use axiolid_profile::Profile;
use axiolid_surface::Surface;

use super::{remap_construction_error, unsupported};
use crate::directrix::PiecePath;

/// What rounding leaves of a joint, of how far out the chain reaches.
const ROUNDING: Scalar = 1e-13;

/// The body, and by how much its joints were read.
pub(super) fn compile(
    profile: &Profile,
    reach: Scalar,
    path: &PiecePath,
    reference: Vec3,
    tolerance: Tolerance,
) -> GeomResult<(ExactBRep, Scalar)> {
    let plan = fixed_reference_plan(
        &path.pieces,
        path.closed,
        reference,
        reach,
        tolerance.linear(),
        tolerance,
    )
    .map_err(remap_construction_error)?;
    const OBLIQUE: &str = "exact fixed-reference sweep along an arc oblique to the reference";
    let FixedReferencePlan::Untwisted(chain) = plan else {
        return Err(unsupported(OBLIQUE));
    };
    let pieces = chain.pieces();
    let mut bodies = Vec::with_capacity(pieces.len());
    // How far the profile is turned where arcs are read as square to the
    // reference, or as holding it.
    let mut read: Scalar = 0.0;
    for piece in pieces {
        let (start, along) = (piece.start_point(), piece.start_tangent());
        let x = (reference - along * reference.dot(along)).normalize();
        let y = along.cross(x);
        let local = match *piece {
            PathPiece::Segment { start, end } => {
                extrude_profile_exact(profile, Vec3::Z, start.distance(end), tolerance)
            }
            PathPiece::Arc {
                centre,
                axis,
                angle,
                ..
            } => {
                let axis = axis * angle.signum();
                // In the profile's plane, along one of its axes. The plan has
                // seen to it that a reference not quite so is off by less
                // than the tolerance.
                let (u, v) = (axis.dot(x), axis.dot(y));
                let direction = if v.abs() < u.abs() {
                    Vec3::X * u.signum()
                } else {
                    Vec3::Y * v.signum()
                };
                read = read.max(reach * u.abs().min(v.abs()));
                let to = centre - start;
                let origin = Point3::new(to.dot(x), to.dot(y), 0.0);
                revolve_profile_exact(profile, origin, direction, angle.abs(), tolerance)
            }
            _ => return Err(unsupported("exact fixed-reference sweep of this piece")),
        }
        .map_err(remap_construction_error)?;
        let place = Transform3::from_mat3_translation(Mat3::from_cols(x, y, along), start);
        let body = local
            .transformed(&place)
            .map_err(|error| GeomError::InvalidInput(format!("fixed-reference sweep: {error}")))?;
        bodies.push(body);
    }

    let ends = pieces.iter().map(|p| p.start_point().abs().max_element());
    let far = ends.fold(reach.max(1.0), Scalar::max);
    if read <= ROUNDING * far {
        read = 0.0;
    }
    if let [_] = bodies.as_slice() {
        return Ok((bodies.remove(0), read));
    }

    // Every face but the caps in which pieces meet.
    let closes = {
        let (first, last) = (&pieces[0], &pieces[pieces.len() - 1]);
        path.closed || last.end_point().distance(first.start_point()) <= tolerance.linear()
    };
    let count = pieces.len();
    let mut faces = Vec::new();
    for (k, (piece, body)) in pieces.iter().zip(&bodies).enumerate() {
        let mut met = Vec::with_capacity(2);
        if k > 0 || closes {
            met.push((piece.start_point(), piece.start_tangent()));
        }
        if k + 1 < count || closes {
            met.push((piece.end_point(), piece.end_tangent()));
        }
        let sheets = loose(body).map_err(not_sewn)?;
        let before = faces.len();
        let all = sheets.len();
        faces.extend(sheets.into_iter().filter(|sheet| {
            !met.iter()
                .any(|&(at, along)| caps(sheet, at, along, tolerance))
        }));
        // One face for each region of the profile.
        if all - (faces.len() - before) < met.len() {
            return Err(unsupported(JOINT));
        }
    }
    // At rounding first, so that no detail of the profile is taken for one.
    let fine = Tolerance::new(
        (ROUNDING * far).min(tolerance.linear()),
        tolerance.angular(),
    );
    let fine = fine.map_err(|error| GeomError::InvalidInput(error.to_string()))?;
    let whole = |sewn: &Sewn| sewn.free == 0 && sewn.body.topology().solids().len() == 1;
    match sew(&faces, fine) {
        Ok(sewn) if whole(&sewn) => return Ok((sewn.body, read)),
        _ => {}
    }
    let sewn = sew(&faces, tolerance).map_err(not_sewn)?;
    if !whole(&sewn) {
        return Err(unsupported(JOINT));
    }
    let moved = sewn.gap.max(fine.linear()) + read;
    Ok((sewn.body, moved))
}

const JOINT: &str = "exact fixed-reference sweep whose pieces do not meet in one section";

fn not_sewn(error: impl core::fmt::Display) -> GeomError {
    let _ = error;
    unsupported(JOINT)
}

/// Whether a face lies in the profile's plane at a place of the chain. No wall
/// does: each holds the way on somewhere.
fn caps(sheet: &ExactBRep, at: Point3, along: Vec3, tolerance: Tolerance) -> bool {
    let [face] = sheet.topology().faces() else {
        return false;
    };
    let surface = face.surface.and_then(|id| sheet.surfaces().get(id.index()));
    if !matches!(surface, Some(Surface::Plane(_))) {
        return false;
    }
    let vertices = sheet.topology().vertices();
    let mut used = face
        .bounds
        .iter()
        .filter_map(|bound| sheet.topology().loops().get(bound.loop_id.index()))
        .flat_map(|wire| &wire.edges)
        .filter_map(|use_| sheet.topology().edges().get(use_.edge.index()))
        .filter_map(|edge| vertices.get(edge.start.index()));
    used.all(|v| (v.position - at).dot(along).abs() <= tolerance.linear())
}
