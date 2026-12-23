//! A swept disk's directrix read as exact segments and arcs (#232).
//!
//! Lines, polylines, circles, their trims and composites of them resolve
//! to [`PathPiece`]s with the same parameter conventions as the sampled
//! reading in the parent module, so `axiolid_construct::pipe` can bound
//! the tube against its exact centreline and mitre its corners. Any
//! other family (an ellipse, a B-spline) yields `None`, and the caller
//! sweeps the sampled path as before. A closed polyline is a loop (#248):
//! its closing segment included, swept by
//! `axiolid_construct::pipe::swept_disk_along_loop`; a parameter range on
//! it, or a closed polyline inside a composite, is refused by name.

use axiolid_construct::pipe::PathPiece;
use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult};
use axiolid_core::{Interval, Point3, Scalar};
use axiolid_curve::{Circle3, Curve3};
use axiolid_model::{CurveRelation, GeometryGraph, GeometryNode, MasterRepresentation, NodeId};

use super::{
    conic_slack, laps_round_seam, parameter, period_of, periodic_trim_interval, polyline_between,
    relation_ends, runs_along_composite, span_round_joint, unsupported_curve_evaluation, MAX_DEPTH,
};

/// A directrix read as exact pieces.
#[derive(Debug, Clone)]
pub(crate) struct PiecePath {
    /// The pieces in the direction of travel.
    pub(crate) pieces: Vec<PathPiece>,
    /// Whether the last piece ends where the first starts, as a loop.
    pub(crate) closed: bool,
}

/// The directrix as exact pieces in the direction of travel, or `None`
/// when it holds a curve other than a line, a polyline or a circle, or is
/// one circle or arc alone (that keeps the conic sweep of #231).
pub(crate) fn pieces(
    graph: &GeometryGraph,
    id: NodeId,
    range: Option<(Scalar, Scalar)>,
    options: &ExecutionOptions,
) -> GeomResult<Option<PiecePath>> {
    let pieces = exact_pieces(graph, id, range, options)?;
    Ok(pieces.filter(|p| p.closed || !matches!(p.pieces.as_slice(), [PathPiece::Arc { .. }])))
}

/// [`pieces`] without the lone-arc exception: a fixed-reference sweep
/// along one arc is a chain of one piece (#122).
pub(crate) fn exact_pieces(
    graph: &GeometryGraph,
    id: NodeId,
    range: Option<(Scalar, Scalar)>,
    options: &ExecutionOptions,
) -> GeomResult<Option<PiecePath>> {
    resolve(graph, id, range, options, 0)
}

/// [`exact_pieces`] for a fixed-reference sweep: its refusals say so.
pub(crate) fn fixed_reference_pieces(
    graph: &GeometryGraph,
    id: NodeId,
    range: Option<(Scalar, Scalar)>,
    options: &ExecutionOptions,
) -> GeomResult<Option<PiecePath>> {
    exact_pieces(graph, id, range, options).map_err(|error| match error {
        GeomError::InvalidInput(what) => {
            GeomError::InvalidInput(format!("fixed-reference sweep: {what}"))
        }
        GeomError::Degenerate(what) => {
            GeomError::Degenerate(format!("fixed-reference sweep: {what}"))
        }
        GeomError::UnsupportedInput {
            backend,
            operation,
            input,
        } => GeomError::UnsupportedInput {
            backend,
            operation,
            input: match input {
                "a swept disk along a composite holding a closed polyline" => {
                    "a fixed-reference sweep along a composite holding a closed polyline"
                }
                other => other,
            },
        },
        GeomError::BudgetExceeded { resource } => GeomError::BudgetExceeded {
            resource: if resource == "directrix relation depth" {
                "fixed-reference sweep directrix relation depth"
            } else {
                resource
            },
        },
        other => other,
    })
}

type Resolved = Option<PiecePath>;

/// Open pieces.
fn open(pieces: Vec<PathPiece>) -> Resolved {
    Some(PiecePath {
        pieces,
        closed: false,
    })
}

fn reversed(path: Resolved) -> Resolved {
    path.map(|p| PiecePath {
        pieces: p.pieces.iter().rev().map(PathPiece::reversed).collect(),
        closed: p.closed,
    })
}

fn resolve(
    graph: &GeometryGraph,
    id: NodeId,
    range: Option<(Scalar, Scalar)>,
    options: &ExecutionOptions,
    depth: usize,
) -> GeomResult<Resolved> {
    if depth > MAX_DEPTH {
        return Err(GeomError::BudgetExceeded {
            resource: "directrix relation depth",
        });
    }
    match graph.get(id) {
        Some(GeometryNode::Curve3(curve)) => curve_pieces(curve, range, options),
        Some(GeometryNode::CurveRelation(CurveRelation::SurfaceCurve {
            curve_3d,
            master: MasterRepresentation::Curve3d,
            ..
        })) => resolve(graph, *curve_3d, range, options, depth + 1),
        Some(GeometryNode::CurveRelation(CurveRelation::SurfaceCurve { .. })) => {
            Err(unsupported_curve_evaluation())
        }
        Some(GeometryNode::CurveRelation(CurveRelation::Trimmed {
            basis,
            start,
            end,
            sense_agreement,
            preference,
        })) => {
            let basis_curve = match graph.get(*basis) {
                Some(GeometryNode::Curve3(curve)) => Some(curve),
                _ => None,
            };
            let (a, b) = match basis_curve {
                Some(curve) => (
                    parameter(
                        start,
                        *preference,
                        "start",
                        curve,
                        *sense_agreement,
                        options.tolerance(),
                    )?,
                    parameter(
                        end,
                        *preference,
                        "end",
                        curve,
                        *sense_agreement,
                        options.tolerance(),
                    )?,
                ),
                None => relation_ends(
                    graph,
                    *basis,
                    (start, end),
                    (*sense_agreement, *preference),
                    options,
                )?,
            };
            if a == b {
                return Err(GeomError::Degenerate(
                    "trimmed directrix has an empty interval".into(),
                ));
            }
            if let Some((curve, period)) = basis_curve.and_then(|c| period_of(c).map(|p| (c, p))) {
                let Curve3::Circle(circle) = curve else {
                    return Ok(None);
                };
                let (lo, hi) = periodic_trim_interval(
                    period,
                    a,
                    b,
                    *sense_agreement,
                    range,
                    conic_slack(curve, options, a, b),
                )?;
                let out = arc(circle, lo, hi).and_then(|p| open(vec![p]));
                return Ok(if *sense_agreement { out } else { reversed(out) });
            }
            // Round the seam of a closed polyline, as the sampled reading (#524): the only
            // other closed curve that has exact pieces is a circle a surface curve carries.
            if let Some(laps) =
                laps_round_seam(graph, *basis, (a, b), *sense_agreement, range, options)?
            {
                let mut pieces = Vec::new();
                for lap in laps {
                    let Some(part) = lap_pieces(graph, *basis, lap, options, depth + 1)? else {
                        return Ok(None);
                    };
                    pieces.extend(part);
                }
                let out = open(pieces);
                return Ok(if *sense_agreement { out } else { reversed(out) });
            }
            // Round the joint of a closed composite, as the sampled reading (#433).
            if (b > a) != *sense_agreement && runs_along_composite(graph, *basis, 0) {
                let Some(whole) = resolve(graph, *basis, None, options, depth + 1)? else {
                    return Ok(None);
                };
                let slack = options.tolerance().linear();
                let ends = whole.pieces.first().zip(whole.pieces.last());
                if ends.is_some_and(|(f, l)| f.start_point().distance(l.end_point()) <= slack) {
                    let total = whole.pieces.iter().map(PathPiece::length).sum();
                    let (lo, hi) = span_round_joint(total, (a, b), range, slack)?;
                    let twice = [whole.pieces.as_slice(), &whole.pieces].concat();
                    let out = open(trim_by_length(&twice, lo, hi, slack)?);
                    return Ok(if *sense_agreement { out } else { reversed(out) });
                }
            }
            let selected = range.unwrap_or((a, b));
            let slack = options.tolerance().linear();
            if selected.0.min(selected.1) < a.min(b) - slack
                || selected.0.max(selected.1) > a.max(b) + slack
            {
                return Err(GeomError::InvalidInput(
                    "sweep range exceeds trimmed directrix".into(),
                ));
            }
            let out = resolve(graph, *basis, Some(selected), options, depth + 1)?;
            Ok(if *sense_agreement { out } else { reversed(out) })
        }
        Some(GeometryNode::CurveRelation(CurveRelation::Composite { segments })) => {
            let mut out: Vec<PathPiece> = Vec::new();
            let slack = options.tolerance().linear();
            for segment in segments {
                let Some(child) = resolve(graph, segment.curve, None, options, depth + 1)? else {
                    return Ok(None);
                };
                if child.closed {
                    return Err(GeomError::UnsupportedInput {
                        backend: crate::BACKEND_ID,
                        operation: axiolid_contracts::Operation::Sweep,
                        input: "a swept disk along a composite holding a closed polyline",
                    });
                }
                let child = if segment.same_sense {
                    child.pieces
                } else {
                    reversed(Some(child)).map(|p| p.pieces).unwrap_or_default()
                };
                if let (Some(last), Some(first)) = (out.last(), child.first()) {
                    let gap = last.end_point().distance(first.start_point());
                    if gap > slack {
                        return Err(GeomError::InvalidInput(format!(
                            "composite directrix has a {gap} unit gap"
                        )));
                    }
                }
                out.extend(child);
            }
            match range {
                None => Ok(open(out)),
                Some((start, end)) => trim_by_length(&out, start, end, slack).map(open),
            }
        }
        // No exact pieces: swept as sampled (#241).
        Some(GeometryNode::CurveRelation(
            CurveRelation::OffsetByStations { .. } | CurveRelation::OffsetsAtStations { .. },
        )) => Ok(None),
        // A curve placed at a station (#264): swept as sampled.
        Some(GeometryNode::InstanceAtStation(_)) => Ok(None),
        Some(GeometryNode::CurveRelation(_)) => Err(unsupported_curve_evaluation()),
        Some(_) => Err(GeomError::InvalidInput(format!(
            "sweep directrix {id:?} is not a 3D curve"
        ))),
        None => Err(GeomError::InvalidInput(format!(
            "directrix {id:?} is outside the graph"
        ))),
    }
}

/// The interval of `curve` a sweep `range` selects, read as the sampled
/// path reads it: sorted, inside the natural domain up to the linear
/// tolerance (a line has none), clamped to it.
fn domain(
    curve: &Curve3,
    range: Option<(Scalar, Scalar)>,
    options: &ExecutionOptions,
) -> GeomResult<Interval> {
    let natural = axiolid_reference::curve::domain3(curve);
    let Some((start, end)) = range else {
        return Ok(natural);
    };
    if !(start.is_finite() && end.is_finite()) {
        return Err(GeomError::InvalidInput(
            "sweep parameter range must be finite".into(),
        ));
    }
    if start == end {
        return Err(GeomError::Degenerate(
            "sweep parameter range is empty".into(),
        ));
    }
    let (rlo, rhi) = (start.min(end), start.max(end));
    if matches!(curve, Curve3::Line(_)) {
        return Ok(Interval::new(rlo, rhi));
    }
    let (lo, hi) = (
        natural.start.min(natural.end),
        natural.start.max(natural.end),
    );
    let slack = options.tolerance().linear();
    if rlo < lo - slack || rhi > hi + slack {
        return Err(GeomError::InvalidInput(
            "sweep parameter range falls outside curve domain".into(),
        ));
    }
    Ok(Interval::new(rlo.max(lo), rhi.min(hi)))
}

/// Refuses, as `flatten3` does, a span of at most one unit on a polyline of more segments:
/// a normalised range would silently drop its vertices.
fn unnormalised(d: Interval, segments: usize) -> GeomResult<()> {
    let requested = d.end - d.start;
    if segments > 1 && requested <= 1.0 {
        return Err(GeomError::InvalidInput(format!(
            "polyline domain {d:?} spans {requested} of {segments} segments; a \
             polyline parameter is one unit per segment"
        )));
    }
    Ok(())
}

/// The segments between consecutive points.
fn segments(points: &[Point3]) -> Vec<PathPiece> {
    points
        .windows(2)
        .map(|w| PathPiece::Segment {
            start: w[0],
            end: w[1],
        })
        .collect()
}

/// The pieces of one side of a closed curve's seam ([`laps_round_seam`]).
fn lap_pieces(
    graph: &GeometryGraph,
    id: NodeId,
    lap: (Scalar, Scalar),
    options: &ExecutionOptions,
    depth: usize,
) -> GeomResult<Option<Vec<PathPiece>>> {
    match graph.get(id) {
        Some(GeometryNode::Curve3(Curve3::Polyline(p))) => {
            Ok(Some(segments(&polyline_between(&p.points, p.closed, lap))))
        }
        Some(GeometryNode::CurveRelation(CurveRelation::SurfaceCurve { curve_3d, .. })) => {
            lap_pieces(graph, *curve_3d, lap, options, depth + 1)
        }
        _ => Ok(resolve(graph, id, Some(lap), options, depth)?.map(|p| p.pieces)),
    }
}

fn curve_pieces(
    curve: &Curve3,
    range: Option<(Scalar, Scalar)>,
    options: &ExecutionOptions,
) -> GeomResult<Resolved> {
    match curve {
        Curve3::Line(line) => {
            let d = domain(curve, range, options)?;
            Ok(open(vec![PathPiece::Segment {
                start: line.origin + line.direction * d.start,
                end: line.origin + line.direction * d.end,
            }]))
        }
        Curve3::Polyline(polyline) if polyline.closed => {
            // A range cuts the loop open (#524), unless it is all of it.
            if let Some(range) = range {
                let d = domain(curve, Some(range), options)?;
                let natural = axiolid_reference::curve::domain3(curve);
                if (d.start, d.end) != (natural.start, natural.end) {
                    unnormalised(d, polyline.points.len())?;
                    let points = polyline_between(&polyline.points, true, (d.start, d.end));
                    return Ok(open(segments(&points)));
                }
            }
            // A loop (#248): every vertex a joint, the one where it closes too.
            let mut points = polyline.points.clone();
            // A closed polyline may or may not repeat its first point.
            if points.len() > 1 && points.first() == points.last() {
                points.pop();
            }
            let n = points.len();
            let pieces: Vec<PathPiece> = (0..n)
                .map(|k| (points[k], points[(k + 1) % n]))
                .filter(|(start, end)| start != end)
                .map(|(start, end)| PathPiece::Segment { start, end })
                .collect();
            if pieces.len() < 2 {
                return Err(GeomError::Degenerate(
                    "a closed sweep directrix needs at least three distinct points".into(),
                ));
            }
            Ok(Some(PiecePath {
                pieces,
                closed: true,
            }))
        }
        Curve3::Polyline(polyline) => {
            let d = domain(curve, range, options)?;
            let points = &polyline.points;
            let count = points.len().saturating_sub(1);
            unnormalised(d, count)?;
            let mut out = Vec::with_capacity(count);
            for k in 0..count {
                let (lo, hi) = (d.start.max(k as Scalar), d.end.min((k + 1) as Scalar));
                if hi <= lo {
                    continue;
                }
                let (p, q) = (points[k], points[k + 1]);
                let (start, end) = (
                    p + (q - p) * (lo - k as Scalar),
                    p + (q - p) * (hi - k as Scalar),
                );
                // A repeated vertex has no direction to sweep along.
                if start != end {
                    out.push(PathPiece::Segment { start, end });
                }
            }
            if out.is_empty() {
                return Err(GeomError::Degenerate(
                    "a sweep directrix needs at least two points".into(),
                ));
            }
            Ok(open(out))
        }
        Curve3::Circle(circle) => {
            let d = domain(curve, range, options)?;
            Ok(arc(circle, d.start, d.end).and_then(|p| open(vec![p])))
        }
        _ => Ok(None),
    }
}

/// The arc of `circle` from parameter `lo` to `hi`, or `None` when its
/// frame is not orthonormal (then it is an ellipse in all but name).
fn arc(circle: &Circle3, lo: Scalar, hi: Scalar) -> Option<PathPiece> {
    let (x, y) = (circle.frame.x, circle.frame.y);
    let unit = |v: axiolid_core::Vec3| (v.length() - 1.0).abs() <= 1e-9;
    if !(unit(x) && unit(y) && x.dot(y).abs() <= 1e-9 && circle.radius > 0.0) {
        return None;
    }
    let point: Point3 = circle.frame.origin + (x * lo.cos() + y * lo.sin()) * circle.radius;
    Some(PathPiece::Arc {
        centre: circle.frame.origin,
        axis: x.cross(y).normalize(),
        start: point,
        angle: hi - lo,
    })
}

/// The pieces between arc lengths `start` and `end`, walked backwards
/// when `start > end`: the sampled reading's length trim, measured on the
/// exact pieces.
fn trim_by_length(
    pieces: &[PathPiece],
    start: Scalar,
    end: Scalar,
    tolerance: Scalar,
) -> GeomResult<Vec<PathPiece>> {
    if !(start.is_finite() && end.is_finite()) {
        return Err(GeomError::InvalidInput(
            "composite range must be finite".into(),
        ));
    }
    if start == end {
        return Err(GeomError::Degenerate("composite range is empty".into()));
    }
    let total: Scalar = pieces.iter().map(PathPiece::length).sum();
    let (lo, hi) = (start.min(end), start.max(end));
    if lo < -tolerance || hi > total + tolerance {
        return Err(GeomError::InvalidInput(format!(
            "composite range ({start}, {end}) exceeds length {total}"
        )));
    }
    let (lo, hi) = (lo.max(0.0), hi.min(total));
    let mut out = Vec::new();
    let mut at = 0.0;
    for piece in pieces {
        let length = piece.length();
        let (a, b) = (lo.max(at), hi.min(at + length));
        if b > a && length > 0.0 {
            out.push(piece.between((a - at) / length, (b - at) / length));
        }
        at += length;
    }
    if start > end {
        out = out.iter().rev().map(PathPiece::reversed).collect();
    }
    Ok(out)
}
