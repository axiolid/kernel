//! The parameter a trim of a curve relation is read in (#424, ADR 0082).
//!
//! A trim reads its selectors in the parameter of the curve it trims, and
//! every relation has one:
//!
//! - a trim has its basis's parameter (ISO 10303-42), an offset its basis's,
//!   a placed curve its source's;
//! - an atomic curve has its own.
//!
//! This module reads the span `[lo, hi]` of that parameter a trim keeps (the
//! trim's own span), and narrows it to a window a trim above it keeps in
//! turn. A closed conic is a periodic carrier: a trim of it runs from its
//! start selector in its sense, across the seam if it must, and a window
//! on a trim of it is read modulo the period into the trim's arc, as a sweep
//! range is on a directrix (`crate::directrix`).
//!
//! A composite that ends where it starts is closed the same way (#433): a trim
//! whose selectors run against its sense goes round through the closing joint, its
//! parameter read modulo the composite's length. Such a span ends past the length
//! ([`round_the_joint`]), and [`pieces_round`] cuts it.
//!
//! The polyline compiler (`crate::polyline`) and the station basis
//! (`super::basis`) read a trim of a trim through the same span, so a
//! sampled directrix, a polyline and a station on it agree.

use axiolid_contracts::{GeomError, GeomResult, Operation};
use axiolid_core::Scalar;
use axiolid_curve::{Curve2, Curve3};
use axiolid_model::{
    CurveRelation, GeometryGraph, GeometryNode, NodeId, TrimSelector, TrimmingPreference,
};
use axiolid_reference::arc_parameter::ARC_LENGTH_TOLERANCE;
use axiolid_reference::curve::{domain2, domain3};
use axiolid_reference::station::{
    CompositeBasis, DistanceConvention, StationCurve, StationPiece, JOINT_TOLERANCE,
};

/// Most relations and placements a trim's carrier is read through.
const MAX_DEPTH: usize = 256;

/// Why a point or arc-length selector, or a Cartesian preference, on a trim
/// of a relation is refused. TODO(#432): read them on a relation.
const TRIM_SELECTOR_ON_RELATION: &str = "a point or arc-length trim selector, or a Cartesian \
     preference, on a trim of a curve relation or of a placed curve: only a parameter selector \
     is read in a relation's parameter";

/// Why a trim whose parameters leave the trimmed curve's is refused.
const TRIM_OUTSIDE: &str = "a trim's parameters lie outside the trimmed curve it trims";

/// Why a trim of a curve relation measured in plan distance is refused.
const TRIM_OF_PLAN_MEASURED: &str = "a trim of a curve relation measured in plan distance \
     (elevated or banked pieces): a composite's parameter is its 3D arc length";

/// Why a trim of a composite no arc length is measured along is refused.
const TRIM_OF_UNMEASURED: &str = "a trim of a composite holding an instanced curve, a parameter \
     curve or a surface curve its p-curve governs: no arc length is measured along it";

/// The curve a trim cuts, as far as its parameter goes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Carrier {
    /// A closed conic: its parameter runs round with this period.
    Periodic(Scalar),
    /// A curve over `[lo, hi]` of its parameter; one that repeats with a
    /// `period` is a trim of a closed conic, or of a closed composite round its
    /// joint, and a `closed` one meets itself where it ends.
    Interval {
        lo: Scalar,
        hi: Scalar,
        period: Option<Scalar>,
        closed: bool,
    },
    /// An unbounded line.
    Unbounded,
}

impl Carrier {
    /// The period the parameter repeats with, if it does.
    fn period(self) -> Option<Scalar> {
        match self {
            Self::Periodic(period) => Some(period),
            Self::Interval { period, .. } => period,
            Self::Unbounded => None,
        }
    }
}

fn unsupported(input: &'static str) -> GeomError {
    GeomError::UnsupportedInput {
        backend: crate::BACKEND_ID,
        operation: Operation::CurveEvaluation,
        input,
    }
}

/// The carrier of an atomic 2D curve.
fn carrier2(curve: &Curve2) -> Carrier {
    match curve {
        Curve2::Circle(_) | Curve2::Ellipse(_) => Carrier::Periodic(core::f64::consts::TAU),
        Curve2::Line(_) => Carrier::Unbounded,
        _ => {
            let domain = domain2(curve);
            interval(domain.start, domain.end)
        }
    }
}

/// The carrier of an atomic 3D curve.
fn carrier3(curve: &Curve3) -> Carrier {
    match curve {
        Curve3::Circle(_) | Curve3::Ellipse(_) => Carrier::Periodic(core::f64::consts::TAU),
        Curve3::Line(_) => Carrier::Unbounded,
        _ => {
            let domain = domain3(curve);
            interval(domain.start, domain.end)
        }
    }
}

fn interval(a: Scalar, b: Scalar) -> Carrier {
    Carrier::Interval {
        lo: a.min(b),
        hi: a.max(b),
        period: None,
        closed: false,
    }
}

/// The carrier of the curve `id`, through placements, profiles, offsets and
/// trims.
///
/// # Errors
///
/// A node with no parameter a trim could be read in, by name; the nesting
/// is bounded.
pub(crate) fn carrier(
    graph: &GeometryGraph,
    id: NodeId,
    tolerance: Option<Scalar>,
    depth: usize,
) -> GeomResult<Carrier> {
    if depth > MAX_DEPTH {
        return Err(GeomError::BudgetExceeded {
            resource: "relations and placements nested in a trim",
        });
    }
    match graph.get(id) {
        Some(GeometryNode::Curve2(curve)) => Ok(carrier2(curve)),
        Some(GeometryNode::Curve3(curve)) => Ok(carrier3(curve)),
        Some(GeometryNode::Instance(instance)) => {
            carrier(graph, instance.source, tolerance, depth + 1)
        }
        Some(GeometryNode::InstanceAtStation(at)) => {
            carrier(graph, at.source, tolerance, depth + 1)
        }
        Some(GeometryNode::OpenProfile(profile)) => {
            carrier(graph, profile.path, tolerance, depth + 1)
        }
        Some(GeometryNode::CurveRelation(CurveRelation::Offset { basis, .. })) => {
            carrier(graph, *basis, tolerance, depth + 1)
        }
        Some(GeometryNode::CurveRelation(CurveRelation::Trimmed {
            basis,
            start,
            end,
            sense_agreement,
            preference,
        })) => {
            let inner = carrier(graph, *basis, tolerance, depth + 1)?;
            let (span, period) = span_in(
                graph,
                inner,
                *basis,
                (start, end),
                (*sense_agreement, *preference),
                None,
                tolerance,
                depth + 1,
            )?;
            Ok(Carrier::Interval {
                lo: span.0,
                hi: span.1,
                period,
                closed: false,
            })
        }
        Some(GeometryNode::CurveRelation(CurveRelation::Composite { .. })) => {
            let basis = composite_basis(graph, id)?;
            Ok(Carrier::Interval {
                lo: 0.0,
                hi: basis.length(),
                period: None,
                closed: is_closed(&basis)?,
            })
        }
        _ => Err(unsupported(
            "a trim of a node with no curve parameter to read it in: a collection, a surface \
             curve, an offset by stations or a node that is not a curve",
        )),
    }
}

/// Whether a composite ends where it starts, to the tolerance its joints meet by.
///
/// # Errors
///
/// The evaluators' refusals.
pub(super) fn is_closed(basis: &CompositeBasis<'_>) -> GeomResult<bool> {
    let [first, last] = basis.end_points()?;
    let tolerance = JOINT_TOLERANCE * first.abs().max_element().max(1.0);
    Ok(first.distance(last) <= tolerance)
}

/// The span `[y, x + length]` a trim of a closed curve of this `length` keeps
/// between its parameters `x < y` when it goes round through the closing joint
/// (#433). A trim that starts or ends at the joint, within `slack`, does not pass it:
/// `[0, x]`, `[y, length]`, and the whole curve between the joint and itself, as a full
/// turn of a conic.
pub(crate) fn round_the_joint(
    length: Scalar,
    (x, y): (Scalar, Scalar),
    slack: Scalar,
) -> (Scalar, Scalar) {
    match (x <= slack, length - y <= slack) {
        (true, true) => (0.0, length),
        (true, false) => (y, length),
        (false, true) => (0.0, x),
        (false, false) => (y, x + length),
    }
}

/// The pieces of a composite over a span that may go round its closing joint
/// ([`round_the_joint`]).
///
/// # Errors
///
/// As [`CompositeBasis::pieces_between`].
pub(crate) fn pieces_round<'g>(
    basis: &CompositeBasis<'g>,
    (lo, hi): (Scalar, Scalar),
) -> GeomResult<Vec<StationPiece<'g>>> {
    let length = basis.length();
    let slack = ARC_LENGTH_TOLERANCE * length.max(1.0);
    if hi <= length + slack {
        return basis.pieces_between(lo, hi);
    }
    if lo >= length - slack {
        return basis.pieces_between((lo - length).max(0.0), hi - length);
    }
    let mut pieces = basis.pieces_between(lo, length)?;
    pieces.extend(basis.pieces_between(0.0, hi - length)?);
    Ok(pieces)
}

/// The composite curve `id` measured as a station basis is: its parameter
/// is its 3D arc length from its start (#424, ADR 0082).
///
/// # Errors
///
/// A composite holding a curve no arc length runs along (an instanced
/// curve, a p-curve) and one measured in plan distance, by name; and as a
/// station basis is built.
pub(crate) fn composite_basis(graph: &GeometryGraph, id: NodeId) -> GeomResult<CompositeBasis<'_>> {
    let pieces = super::relation_pieces(graph, id).map_err(|error| match error {
        GeomError::UnsupportedInput { input, .. } if input == super::basis::UNSUPPORTED_BASIS => {
            unsupported(TRIM_OF_UNMEASURED)
        }
        other => other,
    })?;
    let basis = CompositeBasis::new(pieces)?;
    if basis.convention() != DistanceConvention::ArcLength3d {
        return Err(unsupported(TRIM_OF_PLAN_MEASURED));
    }
    Ok(basis)
}

/// A certified upper bound of the speed of the curve `id` is the parameter
/// of: its own for an atomic curve, its basis's for a trim, `1` for a
/// composite (its parameter is arc length); `None` where none is known (an
/// offset, a placed curve).
fn carrier_speed(graph: &GeometryGraph, id: NodeId, depth: usize) -> Option<Scalar> {
    if depth > MAX_DEPTH {
        return None;
    }
    match graph.get(id) {
        Some(GeometryNode::Curve2(curve)) => crate::directrix::speed_bound2(curve),
        Some(GeometryNode::Curve3(curve)) => crate::directrix::speed_bound3(curve),
        Some(GeometryNode::OpenProfile(profile)) => carrier_speed(graph, profile.path, depth + 1),
        Some(GeometryNode::CurveRelation(CurveRelation::Trimmed { basis, .. })) => {
            carrier_speed(graph, *basis, depth + 1)
        }
        Some(GeometryNode::CurveRelation(CurveRelation::Composite { .. })) => Some(1.0),
        _ => None,
    }
}

/// The span `[lo, hi]` of its basis's parameter a trim of `basis` keeps,
/// narrowed to the `incoming` window of a trim above it, when one is given.
///
/// The basis's own curve reads its selectors as a station basis does
/// ([`super::trim_parameters`]: a parameter, an arc length or a point); any
/// other basis reads a parameter selector in its carrier. A parameter may
/// lie past the carrier's span by the linear `tolerance` along the curve
/// (`None`: by the relative [`crate::directrix::parameter_slack`]).
///
/// # Errors
///
/// A selector other than a parameter on a relation, and a span outside the
/// carrier's or empty, by name.
pub(crate) fn trimmed_span(
    graph: &GeometryGraph,
    basis: NodeId,
    selectors: (&[TrimSelector], &[TrimSelector]),
    sense: (bool, TrimmingPreference),
    incoming: Option<(Scalar, Scalar)>,
    tolerance: Option<Scalar>,
    depth: usize,
) -> GeomResult<(Scalar, Scalar)> {
    let inner = carrier(graph, basis, tolerance, depth)?;
    span_in(
        graph, inner, basis, selectors, sense, incoming, tolerance, depth,
    )
    .map(|(span, _)| span)
}

/// [`trimmed_span`] over the `carrier` of the basis, read once, and the period a
/// window on it is read modulo.
#[allow(clippy::too_many_arguments)]
fn span_in(
    graph: &GeometryGraph,
    carrier: Carrier,
    basis: NodeId,
    (start, end): (&[TrimSelector], &[TrimSelector]),
    (sense, preference): (bool, TrimmingPreference),
    incoming: Option<(Scalar, Scalar)>,
    tolerance: Option<Scalar>,
    depth: usize,
) -> GeomResult<((Scalar, Scalar), Option<Scalar>)> {
    // The slack a parameter may lie past the carrier's span by: the linear
    // tolerance along the curve, when there is one and a speed bound.
    let slack = match (tolerance, carrier_speed(graph, basis, depth)) {
        (Some(tolerance), Some(speed)) if speed.is_finite() && speed > 0.0 => {
            Some(tolerance / speed)
        }
        _ => None,
    };
    let read = |curve| super::trim_parameters(curve, start, end, sense, preference);
    let (own, period) = match graph.get(basis) {
        Some(GeometryNode::Curve2(curve)) => (read(StationCurve::Two(curve))?, carrier.period()),
        Some(GeometryNode::Curve3(curve)) => (read(StationCurve::Three(curve))?, carrier.period()),
        _ => {
            let a = relation_parameter(start, preference)?;
            let b = relation_parameter(end, preference)?;
            cut(carrier, (a, b), sense, slack)?
        }
    };
    match incoming {
        None => Ok((own, period)),
        Some(window) => Ok((narrowed(own, period, window, slack)?, period)),
    }
}

/// A trim selector list read as a parameter of a relation: its first
/// parameter-kind selector, finite.
///
/// # Errors
///
/// An arc-length selector, a list with no parameter selector (a point only)
/// and a Cartesian preference, by name; a parameter that is not finite.
fn relation_parameter(
    selectors: &[TrimSelector],
    preference: TrimmingPreference,
) -> GeomResult<Scalar> {
    if preference == TrimmingPreference::Cartesian {
        return Err(unsupported(TRIM_SELECTOR_ON_RELATION));
    }
    match selectors
        .iter()
        .find(|selector| crate::directrix::is_parameter_kind(selector))
    {
        Some(TrimSelector::Parameter(value)) if value.is_finite() => Ok(*value),
        Some(TrimSelector::Parameter(_)) => Err(GeomError::InvalidInput(
            "a trim's parameter is not finite".into(),
        )),
        _ => Err(unsupported(TRIM_SELECTOR_ON_RELATION)),
    }
}

/// The span `[lo, hi]` a trim between parameters `a` and `b` of a relation
/// keeps, in the sense it runs by, and the period a window on it is read modulo.
fn cut(
    carrier: Carrier,
    (a, b): (Scalar, Scalar),
    sense: bool,
    slack: Option<Scalar>,
) -> GeomResult<((Scalar, Scalar), Option<Scalar>)> {
    if a == b {
        return Err(GeomError::Degenerate(
            "a trimmed curve has an empty parameter interval".into(),
        ));
    }
    match carrier {
        Carrier::Periodic(period) => Ok((
            crate::directrix::periodic_arc(period, a, b, sense),
            Some(period),
        )),
        Carrier::Unbounded => Ok(((a.min(b), a.max(b)), None)),
        Carrier::Interval {
            lo,
            hi,
            period,
            closed,
        } => {
            let kept = narrowed((lo, hi), period, (a, b), slack)?;
            if !closed || (b > a) == sense {
                return Ok((kept, period));
            }
            let near = slack.unwrap_or(ARC_LENGTH_TOLERANCE * hi.max(1.0));
            let round = round_the_joint(hi, kept, near);
            Ok((round, (round.1 > hi).then_some(hi)))
        }
    }
}

/// The part of the span `(lo, hi)` the `window` names: its ends read modulo
/// `period` into the span where the carrier repeats, within `slack` of the
/// span's ends otherwise (`None`: the relative
/// [`crate::directrix::parameter_slack`]).
///
/// # Errors
///
/// A window outside the span, and an empty one, by name.
pub(crate) fn narrowed(
    (lo, hi): (Scalar, Scalar),
    period: Option<Scalar>,
    (a, b): (Scalar, Scalar),
    slack: Option<Scalar>,
) -> GeomResult<(Scalar, Scalar)> {
    let slack = slack.unwrap_or_else(|| crate::directrix::parameter_slack(&[lo, hi, a, b]));
    if let Some(period) = period {
        return crate::directrix::range_on_periodic_arc((lo, hi), period, (a, b), slack).map_err(
            |error| match error {
                GeomError::InvalidInput(_) => GeomError::InvalidInput(TRIM_OUTSIDE.into()),
                other => other,
            },
        );
    }
    let (x, y) = (a.min(b), a.max(b));
    if x < lo - slack || y > hi + slack {
        return Err(GeomError::InvalidInput(TRIM_OUTSIDE.into()));
    }
    let (x, y) = (x.max(lo), y.min(hi));
    if x >= y {
        return Err(GeomError::Degenerate(
            "a trimmed curve has an empty parameter interval".into(),
        ));
    }
    Ok((x, y))
}
