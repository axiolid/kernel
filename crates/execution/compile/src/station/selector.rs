//! Trim selectors read on a curve relation (#432, ADR 0101).
//!
//! A trim of a relation reads its selectors in the relation's parameter
//! (`super::trim`). A parameter selector is one; an arc length and a point name one,
//! found on the curve that carries it:
//!
//! - a trim, a placed curve and a surface curve pass the selector on to the curve
//!   whose parameter they have, a point carried back by the placement;
//! - an atomic curve resolves it as a trim of that curve alone does: an arc length
//!   from its parameter `0` in the trim's sense, a point by inversion, exactly or not at
//!   all;
//! - a composite's parameter is its arc length, so an arc length is one as it
//!   stands, from the composite's start in the trim's sense, round the closing joint
//!   of a closed one. A point is looked for on each piece, and is the distance there.
//!   A point where pieces meet is one distance; on the closing joint it is the
//!   start. One the curve passes twice names no distance and is refused.
//!
//! An offset has its basis's parameter, while a length along it is its own and a point
//! on it is no point of its basis: both stay refused.
//!
//! Which of several selectors is read follows the trim's preference as on an atomic
//! curve: the parameter kind (a parameter or an arc length) for
//! [`TrimmingPreference::Parameter`], a point for [`TrimmingPreference::Cartesian`]
//! and the first one stated for [`TrimmingPreference::Unspecified`]. A preferred point
//! that is not on the curve falls back to a parameter, if one is stated.

use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Point3, Scalar, Tolerance};
use axiolid_curve::{Curve2, Curve3};
use axiolid_model::{
    CurveRelation, GeometryGraph, GeometryNode, MasterRepresentation, NodeId, TrimSelector,
    TrimmingPreference,
};
use axiolid_reference::arc_parameter::{
    parameter_at_arc_length2, parameter_at_arc_length3, ARC_LENGTH_TOLERANCE,
};
use axiolid_reference::station::{StationCurve, StationPiece};

use super::trim::{composite_basis, is_closed, unsupported, MAX_DEPTH};
use crate::directrix::{is_parameter_kind, point_parameter};

/// Why an arc-length or point selector on a trim of an offset is refused.
const SELECTOR_ON_OFFSET: &str = "a point or arc-length selector on a trim of an offset curve: \
     its parameter is its basis's, along which neither is measured";

/// Why one through an instanced curve is refused.
const SELECTOR_ON_INSTANCE: &str = "an arc-length selector on a trim of an instanced curve whose \
     transform is not rigid: its length is not its source's";

/// Why a point a composite passes twice is refused.
const POINT_PASSED_TWICE: &str = "a trim's point selector on a composite curve that passes the \
     point more than once: it names no one distance along it";

/// The relation a selector is read on.
#[derive(Clone, Copy)]
pub(crate) struct On<'g> {
    pub(crate) graph: &'g GeometryGraph,
    pub(crate) basis: NodeId,
    /// The trim's own sense.
    pub(crate) sense: bool,
    /// How close to the curve a point must lie.
    pub(crate) tolerance: Tolerance,
}

/// A trim's `selectors` read as the parameter of the relation `on` (see the
/// [module documentation](self)); `label` names the end in a refusal.
///
/// # Errors
///
/// No selector the preference admits, a point off the curve or on it twice, a length
/// past the curve, and a relation neither is read on, by name.
pub(crate) fn relation_parameter(
    on: On<'_>,
    selectors: &[TrimSelector],
    preference: TrimmingPreference,
    label: &str,
) -> GeomResult<Scalar> {
    let measure = || -> GeomResult<Option<Scalar>> {
        let Some(selector) = selectors.iter().find(|s| is_parameter_kind(s)) else {
            return Ok(None);
        };
        match *selector {
            TrimSelector::Parameter(value) => Ok(Some(value)),
            TrimSelector::ArcLength(length) if length.is_finite() => {
                let signed = if on.sense { length } else { -length };
                at_length(on.graph, on.basis, signed, 0).map(Some)
            }
            _ => Err(GeomError::InvalidInput(format!(
                "a trim's {label} arc length must be finite"
            ))),
        }
    };
    let mut refusal = None;
    let mut point = || {
        selectors
            .iter()
            .filter_map(|selector| match selector {
                TrimSelector::Point2(p) => Some(Point3::new(p.x, p.y, 0.0)),
                TrimSelector::Point3(p) => Some(*p),
                _ => None,
            })
            .find_map(|p| match at_point(on.graph, on.basis, p, on.tolerance, 0) {
                Ok(value) => Some(value),
                Err(error) => {
                    refusal.get_or_insert(error);
                    None
                }
            })
    };
    let points_first = match preference {
        TrimmingPreference::Cartesian => true,
        TrimmingPreference::Parameter => false,
        _ => selectors.first().is_some_and(|s| !is_parameter_kind(s)),
    };
    let selected = if points_first {
        match point() {
            Some(value) => Some(value),
            None => measure()?,
        }
    } else {
        measure()?
    };
    match selected {
        Some(value) if value.is_finite() => Ok(value),
        Some(_) => Err(GeomError::InvalidInput(format!(
            "a trim's {label} parameter is not finite"
        ))),
        None => Err(refusal.unwrap_or_else(|| {
            GeomError::InvalidInput(format!(
                "a trim's {label} needs a selector its preference admits: a parameter, an arc \
                 length or a point on the curve"
            ))
        })),
    }
}

/// What a relation hands a selector on to.
enum Carried {
    Curve2(Curve2),
    Curve3(Curve3),
    Composite,
    /// Another node, a point carried back by the placement if there is one, `rigid`
    /// where that keeps lengths.
    On(NodeId, Option<axiolid_core::Transform3>, bool),
}

fn carried(graph: &GeometryGraph, id: NodeId, depth: usize) -> GeomResult<Carried> {
    if depth > MAX_DEPTH {
        return Err(GeomError::BudgetExceeded {
            resource: "relations and placements nested in a trim",
        });
    }
    match graph.get(id) {
        Some(GeometryNode::Curve2(curve)) => Ok(Carried::Curve2(curve.clone())),
        Some(GeometryNode::Curve3(curve)) => Ok(Carried::Curve3(curve.clone())),
        Some(GeometryNode::OpenProfile(profile)) => Ok(Carried::On(profile.path, None, true)),
        Some(GeometryNode::Instance(instance)) => {
            let m = instance.transform.matrix3;
            let near = 1e-12;
            let rigid = (m.transpose() * m).abs_diff_eq(axiolid_core::Mat3::IDENTITY, near);
            Ok(Carried::On(
                instance.source,
                Some(instance.transform),
                rigid,
            ))
        }
        Some(GeometryNode::InstanceAtStation(placed)) => {
            let transform = super::placement(graph, id)?.transform;
            Ok(Carried::On(placed.source, Some(transform), true))
        }
        Some(GeometryNode::CurveRelation(relation)) => match relation {
            CurveRelation::Trimmed { basis, .. } => Ok(Carried::On(*basis, None, true)),
            CurveRelation::SurfaceCurve {
                curve_3d,
                master: MasterRepresentation::Curve3d,
                ..
            } => Ok(Carried::On(*curve_3d, None, true)),
            CurveRelation::Composite { .. } => Ok(Carried::Composite),
            CurveRelation::Offset { .. }
            | CurveRelation::OffsetByStations { .. }
            | CurveRelation::OffsetsAtStations { .. } => Err(unsupported(SELECTOR_ON_OFFSET)),
            _ => Err(unsupported(
                "a point or arc-length selector on a trim of a surface curve its p-curve \
                 governs or of a parameter curve",
            )),
        },
        _ => Err(GeomError::InvalidInput(format!(
            "a trim's basis {id:?} is not a curve"
        ))),
    }
}

/// The parameter at a signed arc length from the start.
fn at_length(
    graph: &GeometryGraph,
    id: NodeId,
    length: Scalar,
    depth: usize,
) -> GeomResult<Scalar> {
    match carried(graph, id, depth)? {
        Carried::Curve2(curve) => {
            let from = super::seam::length_from(StationCurve::Two(&curve), length);
            parameter_at_arc_length2(&curve, from, length)
        }
        Carried::Curve3(curve) => {
            let from = super::seam::length_from(StationCurve::Three(&curve), length);
            parameter_at_arc_length3(&curve, from, length)
        }
        Carried::On(_, _, false) => Err(unsupported(SELECTOR_ON_INSTANCE)),
        Carried::On(source, _, true) => at_length(graph, source, length, depth + 1),
        Carried::Composite => {
            if length >= 0.0 {
                return Ok(length);
            }
            // Against the sense from the start: back from the end of a closed one.
            let basis = composite_basis(graph, id)?;
            Ok(if is_closed(&basis)? {
                basis.length() + length
            } else {
                length
            })
        }
    }
}

/// The parameter at a point of the curve.
fn at_point(
    graph: &GeometryGraph,
    id: NodeId,
    point: Point3,
    tolerance: Tolerance,
    depth: usize,
) -> GeomResult<Scalar> {
    match carried(graph, id, depth)? {
        Carried::Curve2(curve) => on_curve(StationCurve::Two(&curve), point, tolerance),
        Carried::Curve3(curve) => on_curve(StationCurve::Three(&curve), point, tolerance),
        Carried::On(source, transform, _) => {
            let point = match transform {
                Some(transform) => transform.inverse().transform_point3(point),
                None => point,
            };
            at_point(graph, source, point, tolerance, depth + 1)
        }
        Carried::Composite => {
            let basis = composite_basis(graph, id)?;
            let mut found: Vec<Scalar> = Vec::new();
            let mut start = 0.0;
            for piece in basis.pieces() {
                let into = along_piece(piece, point, tolerance)?;
                found.extend(into.into_iter().map(|into| start + into));
                start += piece.length();
            }
            let length = basis.length();
            let near = tolerance.linear().max(ARC_LENGTH_TOLERANCE * length);
            let Some(&first) = found.first() else {
                return Err(GeomError::InvalidInput(
                    "a trim's point selector does not lie on the composite curve it trims".into(),
                ));
            };
            let same = |d: Scalar| (d - first).abs() <= near;
            let closing = first <= near && is_closed(&basis)?;
            if found
                .iter()
                .all(|&d| same(d) || (closing && length - d <= near))
            {
                Ok(first)
            } else {
                Err(unsupported(POINT_PASSED_TWICE))
            }
        }
    }
}

fn on_curve(curve: StationCurve<'_>, point: Point3, tolerance: Tolerance) -> GeomResult<Scalar> {
    if matches!(curve, StationCurve::Two(_)) && point.z.abs() > tolerance.linear() {
        return Err(GeomError::InvalidInput(
            "a trim's point selector lies off the plane of the curve it trims".into(),
        ));
    }
    point_parameter(curve, point, tolerance)
}

/// How far into `piece` a point on it lies, each time it is passed; nothing for one that
/// is not on it.
fn along_piece(
    piece: &StationPiece<'_>,
    point: Point3,
    tolerance: Tolerance,
) -> GeomResult<Vec<Scalar>> {
    if matches!(piece.curve, StationCurve::Offset(_)) {
        return Err(unsupported(SELECTOR_ON_OFFSET));
    }
    let local = match piece.placement {
        Some(rigid) => rigid.inverse().transform_point3(point),
        None => point,
    };
    let near = tolerance.linear();
    let length = piece.length();
    let travelled = |into: Scalar| {
        let into = into.clamp(0.0, length);
        if piece.reversed {
            length - into
        } else {
            into
        }
    };
    if let Some(vertices) = corners(piece.curve) {
        // A polyline's measure is the length along its segments.
        return Ok(on_segments(&vertices, local, near)
            .into_iter()
            .map(|d| d - piece.start)
            .filter(|&into| into >= -near && into <= length + near)
            .map(travelled)
            .collect());
    }
    let Ok(t) = on_curve(piece.curve, local, tolerance) else {
        return Ok(Vec::new());
    };
    let (a, b) = piece.native_span()?;
    let conic = matches!(
        piece.curve,
        StationCurve::Two(Curve2::Circle(_) | Curve2::Ellipse(_))
            | StationCurve::Three(Curve3::Circle(_) | Curve3::Ellipse(_))
    );
    let turn = core::f64::consts::TAU;
    // The turn of a conic the piece runs on, from just before its start.
    let measured = |t: Scalar| -> GeomResult<Scalar> {
        if t <= a {
            return Ok(0.0);
        }
        StationPiece::between_parameters(piece.curve, a, t).map(|part| part.length())
    };
    let candidates = if conic {
        let t = a + (t - a).rem_euclid(turn);
        vec![t - turn, t]
    } else {
        vec![t]
    };
    for t in candidates {
        // Before the start or past the end by less than the tolerance is that end.
        let beyond = if t < a {
            (measured_back(piece, t, a)?, 0.0)
        } else if t > b {
            (measured(t)? - length, length)
        } else {
            (0.0, measured(t)?)
        };
        if beyond.0 <= near {
            return Ok(vec![travelled(beyond.1)]);
        }
    }
    Ok(Vec::new())
}

/// The vertices of a polyline, the first again at the end of a closed one.
fn corners(curve: StationCurve<'_>) -> Option<Vec<Point3>> {
    let (mut points, closed): (Vec<Point3>, bool) = match curve {
        StationCurve::Two(Curve2::Polyline(polyline)) => (
            polyline.points.iter().map(|p| p.extend(0.0)).collect(),
            polyline.closed,
        ),
        StationCurve::Three(Curve3::Polyline(polyline)) => {
            (polyline.points.clone(), polyline.closed)
        }
        _ => return None,
    };
    if closed {
        points.extend(points.first().copied());
    }
    Some(points)
}

/// The lengths along the segments between `vertices` at which they pass within `near` of
/// `point`; a vertex's on either segment.
fn on_segments(vertices: &[Point3], point: Point3, near: Scalar) -> Vec<Scalar> {
    let mut found: Vec<Scalar> = Vec::new();
    let mut start = 0.0;
    for pair in vertices.windows(2) {
        let (along, length) = (pair[1] - pair[0], pair[0].distance(pair[1]));
        if length > 0.0 {
            let d = ((point - pair[0]).dot(along) / length).clamp(0.0, length);
            let on = pair[0] + along * (d / length);
            let at = start + d;
            if on.distance(point) <= near {
                found.push(at);
            }
        }
        start += length;
    }
    found
}

/// How far `t` lies before the start `a` of a piece; infinite off its curve.
fn measured_back(piece: &StationPiece<'_>, t: Scalar, a: Scalar) -> GeomResult<Scalar> {
    Ok(StationPiece::between_parameters(piece.curve, t, a)
        .map_or(Scalar::INFINITY, |part| part.length()))
}
