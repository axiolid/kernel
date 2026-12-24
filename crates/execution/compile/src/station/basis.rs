//! The curve a station is measured along, read from the graph (#241,
//! #264, #285, #289).
//!
//! An atomic 2D or 3D curve is read as it is, unbounded on a line. A curve
//! placed at a station is its source carried by the placement. A curve
//! relation -- a composite, a trim, a surface curve whose 3D curve
//! governs, nested and placed in any combination -- is flattened into
//! `axiolid_reference::station::StationPiece`s, the spans of atomic curves
//! it runs along, and measured as one
//! `axiolid_reference::station::CompositeBasis`, whose module
//! documentation states the distance convention, the joint rule and the
//! exactness a composite carries. [`curve_path`] hands the same pieces out
//! as the owned, neutral [`CurvePath`] (#290), which a caller reads through
//! the curve-evaluation contract's `path_*` queries exactly as a station on
//! the relation is read here; the pieces resolved for a station borrow the
//! graph's curves, so resolving one copies none.
//!
//! The flattening reads a relation as a composite directrix does
//! (`crate::directrix`): a composite's segments in order, a segment whose
//! sense disagrees reversed; an untrimmed line inside a composite is its
//! parameter domain `[0, 1]`; a trim of an atomic curve between the
//! basis parameters its selectors name (a point selector inverted, on a
//! B-spline by the inversion a curve path's point bound takes, #306; an arc
//! length measured, a closed conic's trim possibly across its parameter
//! seam), reversed where its sense disagrees; a trim of a relation between
//! parameter selectors read as distances along it, round its closing joint where it
//! is closed and they run against the trim's sense (#433), which needs the
//! relation measured in arc length (its parameter), except a trim of a trim
//! (through curves placed at stations), whose selectors are read in the
//! inner trim's basis's parameter and narrow it, as a directrix and a
//! polyline read it (`super::trim`, #424); a curve placed at a
//! station carried by its placement, a trim of it in its source's
//! parameter; an offset (#289) as offset pieces beside its basis's pieces,
//! one per span between seams (an offset by stations also split at its
//! stations), measured in its own length.

use axiolid_contracts::{GeomError, GeomResult, Operation};
use axiolid_core::{Scalar, Tolerance, Transform3};
use axiolid_curve::{Curve2, Curve3, CurvePath, OffsetFrame, OffsetLaw, PathOffsets, PathPiece};
use axiolid_model::{
    CurveRelation, GeometryGraph, GeometryNode, MasterRepresentation, NodeId, RunStation, SeamSide,
    StationFrame, TrimSelector, TrimmingPreference,
};
use axiolid_reference::arc_parameter::ARC_LENGTH_TOLERANCE;
use axiolid_reference::station::{
    exact_station_seams2, exact_station_seams3, offset_pieces, snapped_distance2,
    snapped_distance3, station_frame_is_exact2, station_frame_is_exact3, station_seams2,
    station_seams3, station_section2_on, station_section3_on, CompositeBasis, DistanceConvention,
    FrameLaw, SectionFrame, StationCurve, StationPiece, StationSeam, JOINT_TOLERANCE,
};

use super::seam::Seam;
/// Most relations and placements a station basis may be nested through.
const MAX_BASIS_DEPTH: usize = 64;

/// The refusal of a basis no station can be measured along.
pub(crate) const UNSUPPORTED_BASIS: &str =
    "a station along an instanced curve, or along a curve relation other than a composite, a \
     trim, a surface curve whose 3D curve governs, a curve placed at a station, or an offset";

fn unsupported(input: &'static str) -> GeomError {
    GeomError::UnsupportedInput {
        backend: crate::BACKEND_ID,
        operation: Operation::CurveEvaluation,
        input,
    }
}

/// A graph curve flattened: one atomic curve whole (possibly placed), or
/// spans of atomic curves end to end.
// Large only by `StationCurve`'s offset variant, which an atomic curve
// never is (#289); one value lives for one flattening step.
#[allow(clippy::large_enum_variant)]
enum Flat<'g> {
    Atomic {
        curve: StationCurve<'g>,
        placed: Option<Transform3>,
        /// Whether the placement, if any, is exact.
        exact: bool,
    },
    Pieces(Vec<StationPiece<'g>>),
}

impl<'g> Flat<'g> {
    /// As pieces: an atomic curve whole (a line its domain `[0, 1]`).
    fn into_pieces(self) -> GeomResult<Vec<StationPiece<'g>>> {
        match self {
            Self::Atomic {
                curve,
                placed,
                exact,
            } => {
                let piece = StationPiece::whole(curve)?;
                Ok(vec![match placed {
                    Some(rigid) => piece.placed(rigid, exact),
                    None => piece,
                }])
            }
            Self::Pieces(pieces) => Ok(pieces),
        }
    }
}

/// The curve `id` a distance runs along, flattened into the neutral
/// [`CurvePath`] (#290): the pieces a station on it is measured along, its
/// curves copied, to be read through the curve-evaluation contract's
/// `path_*` queries.
///
/// A relation (a composite, a trim, a surface curve whose 3D curve
/// governs, a curve placed at a station, nested in any combination) is
/// flattened as a station basis is (see the module documentation); an
/// atomic curve is one piece, whole, an untrimmed line its parameter domain
/// `[0, 1]` as inside a composite (a station along the atomic curve itself
/// reads a line unbounded, so query an atomic basis through the per-curve
/// methods). Placements at stations are resolved here, each exact only on
/// an exactly read frame. The path is not measured: the contract's
/// provider refuses one whose pieces do not meet or measure alike, by name.
///
/// Every piece is stated, its span ending where the kernel measures its
/// curve to end (an offset's own length, a B-spline's arc length): a
/// caller without the graph that builds the same pieces with their ends
/// left open (`PathPiece::whole`, #298) reads the same path.
///
/// # Errors
///
/// A node that is not a curve, an instanced curve or a relation no
/// distance runs along, and a trim or a placement that does not resolve,
/// each by name.
pub fn curve_path(graph: &GeometryGraph, id: NodeId) -> GeomResult<CurvePath> {
    Ok(flatten(graph, id, 0)?
        .into_pieces()?
        .into_iter()
        .map(PathPiece::from)
        .collect())
}

/// The curve relation `id` flattened into the pieces a station on it is
/// measured along (#424): the pieces a trim of a composite is cut from.
///
/// # Errors
///
/// As [`curve_path`].
pub(crate) fn relation_pieces(
    graph: &GeometryGraph,
    id: NodeId,
) -> GeomResult<Vec<StationPiece<'_>>> {
    flatten(graph, id, 0)?.into_pieces()
}

/// Pieces traversed the other way: in reverse order, each reversed.
fn reversed(pieces: Vec<StationPiece<'_>>) -> Vec<StationPiece<'_>> {
    pieces
        .into_iter()
        .rev()
        .map(StationPiece::reversed)
        .collect()
}

/// A station's basis: an atomic curve, possibly placed at stations (#264),
/// or a curve relation measured as a composite (#285).
// Large only by `StationCurve`'s offset variant, which an atomic basis
// never is (#289); one value lives for one resolution or run.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone)]
pub(crate) enum Basis<'g> {
    Atomic {
        curve: StationCurve<'g>,
        /// The composed placements, when the curve is placed.
        placed: Option<Transform3>,
        /// Whether a frame read on it is exact (a line, placed in exact
        /// frames).
        exact: bool,
        /// Whether the placement, if any, is exact, whatever the curve is
        /// (#405): a curve placed at a station whose frame is not exact
        /// has no frame law to certify a frame against.
        placed_exactly: bool,
    },
    Composite(CompositeBasis<'g>),
}

impl<'g> Basis<'g> {
    pub(crate) fn of(graph: &'g GeometryGraph, id: NodeId) -> GeomResult<Self> {
        Self::of_depth(graph, id, 0)
    }

    pub(super) fn of_depth(graph: &'g GeometryGraph, id: NodeId, depth: usize) -> GeomResult<Self> {
        Ok(match flatten(graph, id, depth)? {
            Flat::Atomic {
                curve,
                placed,
                exact,
            } => Basis::Atomic {
                curve,
                placed,
                placed_exactly: exact,
                exact: exact
                    && match curve {
                        StationCurve::Two(curve) => station_frame_is_exact2(curve),
                        StationCurve::Three(curve) => station_frame_is_exact3(curve),
                        _ => false,
                    },
            },
            Flat::Pieces(pieces) => Basis::Composite(CompositeBasis::new(pieces)?),
        })
    }

    /// The section frame at `distance`, in `frame`, read from `side` on a
    /// seam or a joint.
    pub(crate) fn section_on(
        &self,
        distance: Scalar,
        frame: StationFrame,
        side: SeamSide,
    ) -> GeomResult<SectionFrame> {
        let section = match self {
            Self::Atomic { curve, placed, .. } => {
                let section = match curve {
                    StationCurve::Two(curve) => station_section2_on(curve, distance, side)?,
                    StationCurve::Three(curve) => station_section3_on(curve, distance, side)?,
                    _ => {
                        return Err(unsupported(
                            "a station basis curve this compiler does not know",
                        ))
                    }
                };
                match placed {
                    Some(rigid) => section.carried(*rigid, curve.convention())?,
                    None => section,
                }
            }
            Self::Composite(composite) => composite.section_on(distance, side)?,
        };
        match frame {
            StationFrame::Section => Ok(section),
            StationFrame::Plan => section.plan(),
            _ => Err(unsupported("a station frame this compiler does not know")),
        }
    }

    /// The distance a station at `distance` with the seam-snapping
    /// `window` (#294) is read at: a seam's own distance when exactly one
    /// lies within the window (located exactly, or by a certified
    /// interval), else `distance`. A placement moves no seam.
    pub(crate) fn snapped_distance(&self, distance: Scalar, window: Scalar) -> GeomResult<Scalar> {
        match self {
            Self::Atomic { curve, .. } => match curve {
                StationCurve::Two(curve) => snapped_distance2(curve, distance, window),
                StationCurve::Three(curve) => snapped_distance3(curve, distance, window),
                _ => Err(unsupported(
                    "a station basis curve this compiler does not know",
                )),
            },
            Self::Composite(composite) => composite.snapped_distance(distance, window),
        }
    }

    /// Where the basis ends in its station measure, by the kernel's own
    /// length (#303): the length [`curve_path`] states for it, as
    /// `CompositeBasis` measures that path, bitwise (an atomic curve's
    /// `StationPiece::whole`, a line's parameter domain `|d|`; a
    /// composite's running sum). A placement moves no distance.
    pub(crate) fn length(&self) -> GeomResult<Scalar> {
        match self {
            Self::Atomic { curve, .. } => Ok(StationPiece::whole(*curve)?.length()),
            Self::Composite(composite) => Ok(composite.length()),
        }
    }

    /// Whether the frame at `distance`, read from `side`, is exact,
    /// rounding aside.
    pub(super) fn frame_is_exact(&self, distance: Scalar, side: SeamSide) -> bool {
        match self {
            Self::Atomic { exact, .. } => *exact,
            Self::Composite(composite) => composite.frame_is_exact_at(distance, side),
        }
    }

    /// Certified derivative bounds of the frame law along the basis over
    /// spans that cross no seam (#247, #316), its quadratures certified to
    /// `tolerance`: `axiolid_reference::station::FrameLaw`, whose
    /// `bounds` are `None` where they are not certified.
    pub(super) fn frame_law(&self, tolerance: Scalar) -> GeomResult<FrameLaw<'_, 'g>> {
        match self {
            Self::Atomic {
                curve,
                placed,
                placed_exactly,
                ..
            } => FrameLaw::atomic_placed(*curve, *placed, *placed_exactly, tolerance),
            Self::Composite(composite) => composite.frame_law(tolerance),
        }
    }

    /// Every seam (a B-spline's corner knots by quadrature); a placement
    /// moves none of them.
    pub(super) fn seams(&self) -> GeomResult<Vec<StationSeam>> {
        match self {
            Self::Atomic { curve, .. } => match curve {
                StationCurve::Two(curve) => station_seams2(curve),
                StationCurve::Three(curve) => station_seams3(curve),
                _ => Err(unsupported(
                    "a station basis curve this compiler does not know",
                )),
            },
            Self::Composite(composite) => composite.seams(),
        }
    }

    /// Every seam, each exact or refused.
    pub(super) fn exact_seams(&self) -> GeomResult<Vec<StationSeam>> {
        match self {
            Self::Atomic { curve, .. } => match curve {
                StationCurve::Two(curve) => exact_station_seams2(curve),
                StationCurve::Three(curve) => exact_station_seams3(curve),
                _ => Err(unsupported(
                    "a station basis curve this compiler does not know",
                )),
            },
            Self::Composite(composite) => composite.exact_seams(),
        }
    }
}

fn flatten<'g>(graph: &'g GeometryGraph, id: NodeId, depth: usize) -> GeomResult<Flat<'g>> {
    flatten_in(graph, id, None, depth)
}

/// Whether `id`, through the curves placed at stations that carry it, is a
/// trim: a trim above it reads its parameters in that trim's basis's
/// parameter (#424).
fn is_trim_through_placements(graph: &GeometryGraph, mut id: NodeId) -> bool {
    loop {
        match graph.get(id) {
            Some(GeometryNode::InstanceAtStation(placed)) => id = placed.source,
            Some(GeometryNode::CurveRelation(CurveRelation::Trimmed { .. })) => return true,
            _ => return false,
        }
    }
}

/// [`flatten`] a trim, or a curve placed at a station that carries one,
/// over its `window` of its basis's parameter (#424); every other curve
/// is flattened whole.
fn flatten_in<'g>(
    graph: &'g GeometryGraph,
    id: NodeId,
    window: Option<(Scalar, Scalar)>,
    depth: usize,
) -> GeomResult<Flat<'g>> {
    if depth > MAX_BASIS_DEPTH {
        return Err(GeomError::BudgetExceeded {
            resource: "relations and placements nested in a station basis",
        });
    }
    match graph.get(id) {
        Some(GeometryNode::Curve2(curve)) => Ok(Flat::Atomic {
            curve: StationCurve::Two(curve),
            placed: None,
            exact: true,
        }),
        Some(GeometryNode::Curve3(curve)) => Ok(Flat::Atomic {
            curve: StationCurve::Three(curve),
            placed: None,
            exact: true,
        }),
        // A curve placed at a station (#264): its source carried by the
        // placement, whatever the source is.
        Some(GeometryNode::InstanceAtStation(placed)) => {
            let source = flatten_in(graph, placed.source, window, depth + 1)?;
            let placement = super::placement_at(graph, &placed.station, depth + 1)?;
            Ok(match source {
                Flat::Atomic {
                    curve,
                    placed: inner,
                    exact,
                } => Flat::Atomic {
                    curve,
                    placed: Some(match inner {
                        Some(inner) => placement.transform * inner,
                        None => placement.transform,
                    }),
                    exact: exact && placement.exact,
                },
                Flat::Pieces(pieces) => Flat::Pieces(
                    pieces
                        .into_iter()
                        .map(|piece| piece.placed(placement.transform, placement.exact))
                        .collect(),
                ),
            })
        }
        // A composite (#285): its segments end to end, a segment whose
        // sense disagrees traversed backwards.
        Some(GeometryNode::CurveRelation(CurveRelation::Composite { segments })) => {
            let mut out = Vec::new();
            for segment in segments {
                let pieces = flatten(graph, segment.curve, depth + 1)?.into_pieces()?;
                out.extend(match segment.same_sense {
                    true => pieces,
                    false => reversed(pieces),
                });
            }
            Ok(Flat::Pieces(out))
        }
        Some(GeometryNode::CurveRelation(CurveRelation::Trimmed {
            basis,
            start,
            end,
            sense_agreement,
            preference,
        })) => {
            if matches!(
                graph.get(*basis),
                Some(GeometryNode::CurveRelation(
                    CurveRelation::Offset { .. }
                        | CurveRelation::OffsetByStations { .. }
                        | CurveRelation::OffsetsAtStations { .. }
                ))
            ) {
                return Err(unsupported(
                    "a trim of an offset curve as a station basis: an offset takes its basis's \
                     parameter, not its own length, and that parameter is not read along it",
                ));
            }
            // A trim of a trim reads its parameters in the inner trim's
            // basis's parameter, as a directrix and a polyline do (#424),
            // not as a distance along the inner trim; a trim read inside
            // such a trim is narrowed to the span asked of it.
            let nested = is_trim_through_placements(graph, *basis);
            let span = if nested || window.is_some() {
                Some(super::trimmed_span(
                    graph,
                    *basis,
                    (start, end),
                    (*sense_agreement, *preference),
                    window,
                    None,
                    depth + 1,
                )?)
            } else {
                None
            };
            let pieces = match flatten_in(graph, *basis, span.filter(|_| nested), depth + 1)? {
                Flat::Atomic {
                    curve,
                    placed,
                    exact,
                } => {
                    let (lo, hi) = match span {
                        Some(span) => span,
                        None => trim_parameters(curve, start, end, *sense_agreement, *preference)?,
                    };
                    // Round the seam of a closed curve, a piece on either side (#524).
                    let seam = Seam::of(curve).filter(|seam| seam.period_on((lo, hi)).is_some());
                    let laps = seam.map_or_else(|| vec![(lo, hi)], |seam| seam.laps((lo, hi)));
                    laps.into_iter()
                        .map(|(lo, hi)| {
                            let piece = StationPiece::between_parameters(curve, lo, hi)?;
                            Ok(match placed {
                                Some(rigid) => piece.placed(rigid, exact),
                                None => piece,
                            })
                        })
                        .collect::<GeomResult<Vec<_>>>()?
                }
                Flat::Pieces(pieces) if nested => pieces,
                Flat::Pieces(pieces) => {
                    let composite = CompositeBasis::new(pieces)?;
                    if composite.convention() != DistanceConvention::ArcLength3d {
                        return Err(unsupported(
                            "a trim of a plan-measured curve relation as a station basis: its \
                             parameter is its arc length, not the plan distance it is measured \
                             in",
                        ));
                    }
                    let (a, b) = match span {
                        Some(span) => span,
                        None => {
                            let on = super::On {
                                graph,
                                basis: *basis,
                                sense: *sense_agreement,
                                tolerance: point_tolerance(&[start, end]),
                            };
                            let a = super::relation_parameter(on, start, *preference, "start")?;
                            let b = super::relation_parameter(on, end, *preference, "end")?;
                            // A closed one is trimmed round its joint (#433), between
                            // selectors on it.
                            let (x, y) = (a.min(b), a.max(b));
                            if a != b {
                                composite.pieces_between(x, y)?;
                            }
                            if a != b
                                && (b > a) != *sense_agreement
                                && super::trim::is_closed(&composite)?
                            {
                                let length = composite.length();
                                let near = ARC_LENGTH_TOLERANCE * length.max(1.0);
                                super::round_the_joint(length, (x, y), near)
                            } else {
                                (x, y)
                            }
                        }
                    };
                    super::pieces_round(&composite, (a, b))?
                }
            };
            Ok(Flat::Pieces(if *sense_agreement {
                pieces
            } else {
                reversed(pieces)
            }))
        }
        Some(GeometryNode::CurveRelation(CurveRelation::SurfaceCurve {
            curve_3d,
            master: MasterRepresentation::Curve3d,
            ..
        })) => flatten(graph, *curve_3d, depth + 1),
        // A constant offset (#289): one offset piece per span of its basis
        // between seams, measured in its own length.
        Some(GeometryNode::CurveRelation(CurveRelation::Offset {
            basis,
            distance,
            reference_direction,
        })) => {
            let law = match reference_direction {
                None => OffsetLaw::Planar {
                    distance: *distance,
                },
                Some(direction) => OffsetLaw::Directed {
                    distance: *distance,
                    reference_direction: *direction,
                },
            };
            let base = flatten(graph, *basis, depth + 1)?.into_pieces()?;
            Ok(Flat::Pieces(offset_pieces(&base, law)?))
        }
        // An offset by distances at stations (#289): from its first
        // station to its last, one law per interval between stations, the
        // stations at their snapped distances (#301).
        Some(GeometryNode::CurveRelation(
            relation @ (CurveRelation::OffsetByStations { .. }
            | CurveRelation::OffsetsAtStations { .. }),
        )) => {
            let (basis, stations, frame) = super::offset_run(relation)?;
            offset_by_stations(graph, basis, &stations, frame, depth)
        }
        Some(GeometryNode::Instance(_) | GeometryNode::CurveRelation(_)) => {
            Err(unsupported(UNSUPPORTED_BASIS))
        }
        Some(_) => Err(GeomError::InvalidInput(format!(
            "station basis {id:?} is not a curve"
        ))),
        None => Err(GeomError::InvalidInput(format!(
            "station basis {id:?} is outside the graph"
        ))),
    }
}

/// What an offset by stations runs along: an atomic curve, measured from
/// its own start (a line unbounded), or a relation's composite.
// Large only by `StationCurve`'s offset variant, which an atomic curve
// never is; one value lives for one flattening.
#[allow(clippy::large_enum_variant)]
enum Along<'g> {
    Atomic(StationCurve<'g>, Option<Transform3>, bool),
    Composite(CompositeBasis<'g>),
}

impl Along<'_> {
    /// The distance a station with the seam-snapping `window` is read at
    /// (#294, #301); a placement moves no seam.
    fn snapped_distance(&self, distance: Scalar, window: Scalar) -> GeomResult<Scalar> {
        match self {
            Self::Atomic(StationCurve::Two(curve), ..) => {
                snapped_distance2(curve, distance, window)
            }
            Self::Atomic(StationCurve::Three(curve), ..) => {
                snapped_distance3(curve, distance, window)
            }
            Self::Atomic(..) => Err(unsupported(
                "a station basis curve this compiler does not know",
            )),
            Self::Composite(composite) => composite.snapped_distance(distance, window),
        }
    }

    /// Where the basis ends in its station measure (#303), as
    /// [`Basis::length`] reads it.
    fn length(&self) -> GeomResult<Scalar> {
        match self {
            Self::Atomic(curve, ..) => Ok(StationPiece::whole(*curve)?.length()),
            Self::Composite(composite) => Ok(composite.length()),
        }
    }
}

/// An offset by distances at stations along `basis`, flattened (#289):
/// the basis between each pair of consecutive stations (in its station
/// measure), offset by the offsets interpolated linearly between them in
/// `frame`. The stations stand at their snapped distances (#301), a
/// station at the basis's start or end resolved first (#303); the
/// side a station names is not read here, since every station is a joint
/// of the offset, read by whatever station is measured along it.
fn offset_by_stations<'g>(
    graph: &'g GeometryGraph,
    basis: NodeId,
    stations: &[RunStation],
    frame: StationFrame,
    depth: usize,
) -> GeomResult<Flat<'g>> {
    if stations.len() < 2 {
        return Err(GeomError::InvalidInput(
            "an offset curve by stations needs at least two stations".into(),
        ));
    }
    let frame = match frame {
        StationFrame::Section => OffsetFrame::Section,
        StationFrame::Plan => OffsetFrame::Plan,
        _ => return Err(unsupported("a station frame this compiler does not know")),
    };
    let offsets = |station: &RunStation| {
        let offsets = &station.station.offsets;
        PathOffsets::new(offsets.lateral, offsets.vertical, offsets.longitudinal)
    };
    let base = match flatten(graph, basis, depth + 1)? {
        Flat::Pieces(pieces) => Along::Composite(CompositeBasis::new(pieces)?),
        Flat::Atomic {
            curve,
            placed,
            exact,
        } => Along::Atomic(curve, placed, exact),
    };
    let distances = super::snapped_run(
        |distance, window| base.snapped_distance(distance, window),
        super::resolved_run(|| base.length(), stations)?,
    )?;
    let mut out = Vec::new();
    for (pair, at) in stations.windows(2).zip(distances.windows(2)) {
        let (a, b) = (at[0], at[1]);
        // An atomic basis is measured from its own start, unbounded on a
        // line; a relation along its composite.
        let span = match &base {
            Along::Atomic(curve, placed, exact) => {
                let piece = StationPiece::between(*curve, a, b)?;
                vec![match placed {
                    Some(rigid) => piece.placed(*rigid, *exact),
                    None => piece,
                }]
            }
            Along::Composite(composite) => composite.pieces_between(a, b)?,
        };
        let law = OffsetLaw::Linear {
            start: offsets(&pair[0]),
            end: offsets(&pair[1]),
            frame,
        };
        out.extend(offset_pieces(&span, law)?);
    }
    Ok(Flat::Pieces(out))
}

/// The tolerance a point selector is inverted to: the joint tolerance at
/// the scale of the points named.
pub(super) fn point_tolerance(selectors: &[&[TrimSelector]]) -> Tolerance {
    let scale = selectors
        .iter()
        .flat_map(|list| list.iter())
        .map(|selector| match selector {
            TrimSelector::Point2(p) => p.abs().max_element(),
            TrimSelector::Point3(p) => p.abs().max_element(),
            _ => 0.0,
        })
        .fold(1.0, Scalar::max);
    Tolerance::new(JOINT_TOLERANCE * scale, Tolerance::METRE.angular()).unwrap_or(Tolerance::METRE)
}

/// The basis parameters `lo < hi` a trim of an atomic curve spans, as a
/// composite directrix reads them: a closed conic from the start
/// selector in the trim's sense (possibly across its parameter seam), and so
/// another closed curve, whose span then ends past its domain ([`Seam`]); an
/// open curve between its two selectors.
pub(crate) fn trim_parameters(
    curve: StationCurve<'_>,
    start: &[TrimSelector],
    end: &[TrimSelector],
    sense: bool,
    preference: TrimmingPreference,
) -> GeomResult<(Scalar, Scalar)> {
    let tolerance = point_tolerance(&[start, end]);
    let (a, b) = match curve {
        StationCurve::Three(curve) => (
            crate::directrix::parameter(start, preference, "start", curve, sense, tolerance)?,
            crate::directrix::parameter(end, preference, "end", curve, sense, tolerance)?,
        ),
        StationCurve::Two(curve) => (
            parameter2(start, preference, "start", curve, sense, tolerance)?,
            parameter2(end, preference, "end", curve, sense, tolerance)?,
        ),
        _ => {
            return Err(unsupported(
                "a station basis curve this compiler does not know",
            ))
        }
    };
    if a == b {
        return Err(GeomError::Degenerate(
            "a trimmed station basis has an empty interval".into(),
        ));
    }
    let closed = matches!(
        curve,
        StationCurve::Two(Curve2::Circle(_) | Curve2::Ellipse(_))
            | StationCurve::Three(Curve3::Circle(_) | Curve3::Ellipse(_))
    );
    if closed {
        return crate::directrix::periodic_trim_interval(
            core::f64::consts::TAU,
            a,
            b,
            sense,
            None,
            crate::directrix::parameter_slack(&[a, b]),
        );
    }
    match Seam::of(curve) {
        Some(seam) => seam.span((a, b), sense, crate::directrix::parameter_slack(&[a, b])),
        None => Ok((a.min(b), a.max(b))),
    }
}

/// A trim selector of a 2D curve read as its parameter, by the rules a 3D
/// directrix's trims are read by (`crate::directrix`): a parameter as is,
/// an arc length measured from parameter `0` in the trim's sense, a point
/// inverted exactly or refused (a B-spline's by the inversion a curve
/// path's point bound takes, #304, #306: `crate::directrix::point_parameter`).
fn parameter2(
    selectors: &[TrimSelector],
    preference: TrimmingPreference,
    label: &str,
    curve: &Curve2,
    sense: bool,
    tolerance: Tolerance,
) -> GeomResult<Scalar> {
    let measured = |selector: &TrimSelector| -> GeomResult<Option<Scalar>> {
        match selector {
            TrimSelector::Parameter(value) => Ok(Some(*value)),
            TrimSelector::ArcLength(length) => {
                if !length.is_finite() {
                    return Err(GeomError::InvalidInput(format!(
                        "trimmed station basis {label} arc length must be finite"
                    )));
                }
                let signed = if sense { *length } else { -*length };
                axiolid_reference::arc_parameter::parameter_at_arc_length2(
                    curve,
                    super::seam::length_from(StationCurve::Two(curve), signed),
                    signed,
                )
                .map(Some)
                .map_err(|error| {
                    GeomError::InvalidInput(format!(
                        "trimmed station basis {label} arc length {length} does not resolve \
                             on its basis: {error}"
                    ))
                })
            }
            _ => Ok(None),
        }
    };
    let is_measure = |selector: &&TrimSelector| {
        matches!(
            selector,
            TrimSelector::Parameter(_) | TrimSelector::ArcLength(_)
        )
    };
    let first_measure = || -> GeomResult<Option<Scalar>> {
        selectors.iter().find(is_measure).map_or(Ok(None), measured)
    };
    let mut refusal = None;
    let mut invert = || {
        crate::directrix::first_point(
            selectors,
            |selector| match selector {
                TrimSelector::Point2(p) => Some(axiolid_core::Point3::new(p.x, p.y, 0.0)),
                _ => None,
            },
            StationCurve::Two(curve),
            tolerance,
            &mut refusal,
        )
    };
    let selected = match preference {
        TrimmingPreference::Parameter => first_measure()?,
        TrimmingPreference::Unspecified => match selectors.first() {
            Some(selector) if is_measure(&selector) => measured(selector)?,
            _ => invert(),
        },
        TrimmingPreference::Cartesian => match invert() {
            Some(value) => Some(value),
            None => first_measure()?,
        },
    };
    selected
        .filter(|value| value.is_finite())
        .ok_or_else(|| match refusal {
            Some(refusal) => refusal,
            None => GeomError::InvalidInput(format!(
                "trimmed station basis {label} needs a parameter selector, or a point selector \
                 that lies on the basis curve"
            )),
        })
}
