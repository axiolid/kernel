//! Stations along a graph's curves, resolved (#241, ADR 0082).
//!
//! A [`CurveStation`] node, an [`OffsetByStations`] curve, a
//! [`StationedSpine`] solid and a [`SectionedSurface`] all name positions
//! by a distance along a basis curve. This module resolves them through
//! `axiolid_reference::station`, whose module documentation states the
//! distance and frame conventions and the accuracy every resolved point
//! carries (the arc-length inverse's `ARC_LENGTH_TOLERANCE` where the
//! measure is numerical).
//!
//! The basis is an atomic 2D or 3D curve node, a curve placed at a station
//! (#264), or a curve relation a distance runs along (#285, #289): a
//! composite, a trim, a surface curve whose 3D curve governs, an offset or
//! an offset curve by stations, nested and placed in any combination,
//! measured as one composite (see [Composite bases](#composite-bases-285)
//! and [Offset bases](#offset-bases-289)). An instance and any other
//! relation (a p-curve) are refused by name.
//!
//! # Meshing between stations
//!
//! Everything between two stations is interpolated linearly in distance:
//! the offsets, and each section point with its counterpart. The meshed
//! sections stand at the stations and at distances bisected between them
//! until every placed point at an interval's midpoint is within the chord
//! budget of the midpoint of its chord, and (#247) until each cell's
//! certified bound fits the budget. The `bound` module states the exact
//! surface and the bound: a sectioned spine or surface reports
//! [`DeviationBound::Certified`] wherever the frame law along its basis has
//! certified derivative bounds -- since #316 also where it reads its frame
//! by quadrature, on an ellipse, a B-spline or an offset beside a curve in
//! closed form, and since #361 on an intrinsic plan (a clothoid, or lines,
//! arcs and transitions in one piecewise law), alone or under an elevation
//! -- and, since #396, a banked curve over it with the roll bounded from the
//! cant law, along a chain of such pieces and of cubic transitions too (#522,
//! #394) -- and [`DeviationBound::Unbounded`] by name elsewhere (a frame on an
//! intrinsic space curve with torsion or tilted, an offset beside an intrinsic curve or a
//! chain, different curved profiles that do not pair). A cell beside a
//! mitre is bounded (#335) against the exact mitred solid, see
//! [seams](#seams-263).
//!
//! Different curved profiles that pair segment for segment (#361) -- lines,
//! circular and elliptic arcs, matched by ring and segment index after
//! orientation -- are flattened together
//! ([`axiolid_construct::profile::paired_profile_rings`]): each segment is
//! cut into one common number of equal steps of its own parameter, so a
//! vertex of one section is matched to the vertex at the same fraction of
//! the other and the flattening bound holds for every interpolated section,
//! not only the stations. That bound is the profile's share, and the fold
//! margin. A polyline or B-spline segment, another segment family or a
//! different segment structure does not pair and stays unbounded by name;
//! the exact compiler refuses a curved section that changes either way.
//!
//! A spine whose section planes fold is no solid (#361), and a sectioned
//! surface or open-section run alike no sheet (#407): where a section
//! vertex lies on the inner side of a bend at or past its centre of
//! curvature, or recedes along the tangent faster than the basis advances,
//! the planes stop advancing and the sections cross. The spine is refused as
//! invalid input, by this compiler and the exact one alike, wherever the
//! frame law has a jet, a touch within rounding (and, on a frame read by
//! quadrature, the frames' certified error) included: the rate of a section
//! point along its turned plane's normal, from the frame's twist, rise and
//! bend, decides a turned section and a frame read by quadrature (an
//! ellipse, a B-spline, an offset beside them) as it does an unturned one
//! (#406). A section turned to face backwards along its basis is refused by
//! the same rule. Only a span across a curvature break of a frame read by
//! quadrature, or one the frames cannot be bounded over, is checked by the
//! `bound` module's conservative bound, which never refuses and reports
//! [`DeviationBound::Unbounded`] by name when it cannot exclude a fold. The
//! check is local: a run that meets itself far away is not detected (#407).
//!
//! The `exact` module builds the runs with a closed form exactly (#247):
//! a constant section along a line or a straight polyline (an extrusion)
//! or along a horizontal circle (a revolution), and a linear taper of
//! straight-edged sections along a straight basis (a planar polyhedron).
//!
//! # Orientation and tags (#246)
//!
//! An [`OrientedCurveStation`] and the sections of a
//! [`SectionsAtStations`] spine or an [`OpenSectionsAtStations`] surface may
//! carry an explicit orientation, which turns the frame a profile is placed
//! in (and a resolved station presents) while the offsets stay in the base
//! frame; between two sections the unit axis and reference direction are
//! interpolated linearly in the base frame and orthonormalised again.
//! Tagged sections are matched by tag: an open section's polyline is
//! reversed when its tags run backwards, and a closed section's rings are
//! re-ordered and re-started so that every ring lines up with the first
//! section's, which needs a polygonal contour. The rules are
//! `axiolid_model::station`'s; a mismatch is refused by name.
//!
//! # Seams (#263)
//!
//! A station on a seam of its basis curve (`axiolid_reference::station`'s
//! module documentation says when it is on one) reads the piece its
//! [`SeamSide`] names: an [`OrientedCurveStation`]'s own side, the
//! outgoing piece for a plain [`CurveStation`]. A run of sections or
//! offsets reads the outgoing piece at its first station and the incoming
//! one at its last, the pieces it lies on. Where it crosses a seam whose
//! two tangents differ -- between two stations, or at a station standing
//! on the seam -- it gets a section in the seam's [`Mitre`] plane, the
//! bisector of the two tangents, each side's placement projected along its
//! own tangent onto the plane; the sampling meets that section exactly and
//! refines on either side of it as before. A near reversal is refused by
//! name. A seam whose tangents agree (a chain join, a jump in a banked
//! curve's roll alone) is sampled as before.
//!
//! The deviation reported across a mitre (#335) is measured against the
//! exact mitred solid: each side's surface extruded past its end along its
//! end tangent and cut by the mitre plane, moved along its normal by the
//! longitudinal offset, plus the planar faces between the two cuts. The mesh
//! keeps its one mitre row, the midpoint of the projections; the `bound`
//! module's `mitre` states the bound per cell. A cell that does not cross the
//! plane transversally, or lies between two mitres on a curved piece or with
//! a changing section, is unbounded by name and refined; a gap between the
//! mitre row and a side's cut that no refinement removes is reported as it is.
//!
//! An [`OrientedCurveStation`] may carry a seam-snapping window (#294),
//! a distance in its basis's measure: within it of exactly one seam whose
//! frame may jump, the station is read ON that seam from its side, its
//! point the seam's (`axiolid_reference::station::window` states the
//! rule); a window holding two seams, or with one whose certified position
//! straddles its edge, is refused by name. Every resolution of an oriented
//! station applies it: [`resolve`], [`placement`] and so an
//! [`InstanceAtStation`] wherever it is compiled or used as a basis. A
//! numerical joint (after an offset, an ellipse or a B-spline piece) is
//! located by its certified interval
//! (`axiolid_reference::station::CompositeBasis::joint_intervals`).
//!
//! The stations of a run carry a window and a side too (#301): the
//! sections of a [`SectionsAtStations`] spine or an
//! [`OpenSectionsAtStations`] surface, and the stations of an
//! [`OffsetsAtStations`] curve. Each is snapped by the same rule before the
//! run is read, and the run then stands on the snapped distances; snapped
//! distances that no longer increase strictly are refused by name. An
//! interior station snapped onto a seam whose tangents differ is the
//! mitre's knot, so its section is the mitre section whatever side it
//! names; the run's first station reads the outgoing piece and its last
//! the incoming one, as before; an interior station on a seam whose
//! tangents agree is placed in the frame of the side it names. An offset
//! by stations used as a basis breaks its law at the snapped distances.
//!
//! A station of an [`OffsetsAtStations`] curve may stand at its basis's
//! start or end without stating the distance (#303,
//! `axiolid_model::RunStation::at_basis_end`). It is resolved before the
//! run is snapped: the start to `0`, the end to the basis's length by the
//! kernel's own measure, the length [`curve_path`] states for the basis as
//! `axiolid_reference::station::CompositeBasis` measures it, bitwise (a
//! line's parameter domain `|d|`, as #298 resolves an open path end). The
//! resolved distances must increase strictly, so a stated station at or
//! past the basis's end is refused by name; the windows then snap them as
//! above. Every reading of the offset resolves alike: swept as a
//! directrix, and flattened as a basis or by [`curve_path`].
//!
//! [`seams`] reads where a graph curve's seams are without evaluating it:
//! an atomic curve's from its stored data, a composite basis's joints at
//! the running sum of its pieces' lengths with each piece's own seams
//! inside it (#285).
//!
//! # Placing at a station (#264)
//!
//! An [`InstanceAtStation`] reuses a node in the frame of an oriented
//! station: [`placement`] resolves that station exactly as [`resolve`]
//! does (its frame, orientation and seam side) and returns the rigid
//! motion taking the source's local `x`, `y`, `z` onto the oriented
//! tangent, left lateral and up, its origin onto the station's point
//! (`axiolid_model::station` names the mapping). The frame is exact only
//! on a line ([`ResolvedPlacement::exact`]); on any other basis it is the
//! exact curve's at a distance read by an estimate, and
//! [`placement_accuracy`] states how far the placement lies from the exact
//! one (#405): [`PlacementAccuracy::Certified`] on a circle, a polyline, a
//! plan intrinsic curve, an elevated or banked curve over a line, a circle, an
//! intrinsic curve or a chain, and composites of them, where a
//! mesh placed in it reports the frame's error as a certified
//! `StationPlacement` contribution that grows every bound of the instance;
//! [`PlacementAccuracy::Unbounded`] by name elsewhere, where it reports its
//! placement [`DeviationBound::Unbounded`]. The `accuracy` module states
//! the bound.
//!
//! A station along a placed curve is its source's station carried by the
//! placement: a rigid motion keeps arc length, and one that keeps `+Z`
//! keeps plan distance and carries the source's section frame
//! (reference-up, banked or 2D) onto the placed curve's own. Where the
//! placement tilts `+Z` (#285), an arc-length-measured source's station
//! keeps its carried point and tangent and takes the placed curve's own
//! reference-up frame against `+Z`, since the carried frame is not it; an
//! elevated or banked source so placed is refused by name, its plan
//! distance not being the placed curve's
//! (`axiolid_reference::station::SectionFrame::carried`). The source may
//! be any curve a station can be measured along, a relation included.
//!
//! # Composite bases (#285)
//!
//! A curve relation is flattened into the spans of atomic curves it runs
//! along (`axiolid_reference::station::StationPiece`), read as a
//! composite directrix reads it: segments in order, one whose sense
//! disagrees reversed, an untrimmed line its domain `[0, 1]`, a trim
//! between the parameters its selectors name (a closed conic's possibly
//! across its parameter seam), a trim of a relation between parameter
//! selectors read as its arc length, a placed curve carried by its
//! placement. The spans are measured as one
//! `axiolid_reference::station::CompositeBasis`, whose module
//! documentation states the rules:
//!
//! - the distance runs end to end through the pieces, each in its own
//!   convention, all of which must agree: plan distance when every piece
//!   is an elevated or banked curve, arc length when none is (so a
//!   composite of segments placed at stations of an elevated curve is
//!   measured in its own segments' arc length); mixed pieces are refused
//!   by name;
//! - consecutive pieces must meet within
//!   `axiolid_reference::station::JOINT_TOLERANCE` (relative); a gap and
//!   a piece whose undeclared sense runs it backwards are refused by name;
//! - every joint is a seam under the #263 rule: a station on it reads the
//!   piece its [`SeamSide`] names, the incoming one at its end or the
//!   outgoing one at its start; a run crossing a joint whose tangents
//!   differ is mitred there like any seam;
//! - a frame on a composite is exact only where every piece up to and
//!   including the one read is a line placed, if at all, exactly
//!   ([`ResolvedPlacement::exact`]).
//!
//! # Curve paths (#290)
//!
//! [`curve_path`] hands out the flattening itself: the relation as an
//! owned `axiolid_curve::CurvePath`, the neutral pieces a consumer reads through
//! the curve-evaluation contract's `path_point_at_on`, `path_tangent_at_on`
//! and `path_frame_at_on`. The reference provider measures it with the same
//! `CompositeBasis` a station here is resolved by, so a placement framed
//! through the contract agrees with the station lowered as geometry.
//!
//! # Offset bases (#289)
//!
//! A constant offset (2D: along the left normal; 3D: along `V x T`) and an
//! offset curve by stations are flattened into offset pieces
//! (`axiolid_reference::station::offset_pieces`): the basis split at every
//! seam of its pieces and, for an offset by stations, at every station, so
//! each seam of the basis and each break of the distance law is a joint of
//! the offset. A station along it is measured in the offset's OWN length
//! from its start (its own plan length beside an elevated or banked curve)
//! and framed by its own section frame; the
//! `axiolid_reference::station::offset` module documentation states the
//! closed forms (a line beside a line, exact; a circle beside a circle),
//! the numerical reading of every other offset (never exact, so a placement
//! on it is unbounded) and the refusals: a collapse, a cusp, a planar
//! self-crossing, an offset across a corner of its basis where its two
//! sides do not meet, an offset of an offset. A trim of an offset relation
//! is refused by name: an offset takes its basis's parameter, not its own
//! length.
//!
//! [`InstanceAtStation`]: axiolid_model::InstanceAtStation
//! [`OffsetByStations`]: axiolid_model::CurveRelation::OffsetByStations
//! [`OffsetsAtStations`]: axiolid_model::CurveRelation::OffsetsAtStations
//! [`SectionsAtStations`]: axiolid_model::SolidOperation::SectionsAtStations
//! [`OpenSectionsAtStations`]: axiolid_model::SurfaceRelation::OpenSectionsAtStations
//! [`StationedSpine`]: axiolid_model::SolidOperation::StationedSpine
//! [`SectionedSurface`]: axiolid_model::SurfaceRelation::SectionedSurface
//! [`DeviationBound::Unbounded`]: crate::DeviationBound::Unbounded

use axiolid_construct::loft::{loft_tapered, Station as LoftStation};
use axiolid_construct::profile::{
    paired_profile_rings, profile_deviation, profile_rings, ProfileDeviation, Rings,
};
use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult, Operation};
use axiolid_core::{Frame3, Point2, Point3, Scalar, Tolerance, Transform3};
use axiolid_curve::Curve2;
use axiolid_mesh::TriMesh;
use axiolid_model::{
    BasisEnd, CurveRelation, CurveStation, GeometryGraph, GeometryNode, NodeId,
    OrientedCurveStation, RunStation, SeamSide, SectionAtStation, StationFrame, StationOffsets,
    StationOrientation,
};
use axiolid_profile::{Contour, Profile};
use axiolid_reference::arc_parameter::ARC_LENGTH_TOLERANCE;
use axiolid_reference::station::{Mitre, SectionFrame, StationSeam};

use crate::DeviationBound;

mod accuracy;
mod basis;
mod bound;
mod exact;
mod meeting;
mod seam;
mod selector;
mod trim;

pub(crate) use accuracy::UNCERTIFIED_STATION_FRAME;
pub use accuracy::{placement_accuracy, PlacementAccuracy, PlacementBound};
pub use basis::curve_path;
pub(crate) use basis::{relation_pieces, trim_parameters, Basis};
pub(crate) use bound::CERTIFICATION_SHARE;
pub(crate) use exact::stationed_spine_exact;
pub(crate) use seam::{length_from, Seam};
pub(crate) use selector::{relation_parameter, On};
pub(crate) use trim::{composite_basis, narrowed, pieces_round, round_the_joint, trimmed_span};

/// Most sections one interval between two stations is bisected into.
const MAX_DEPTH: u32 = 12;

/// Most sections one stationed sweep or offset curve may mesh.
const MAX_SECTIONS: usize = 1 << 16;

/// A station resolved to a point and a frame.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ResolvedStation {
    /// The station's point: the curve point moved by the offsets.
    pub point: Point3,
    /// The frame at the station, at `point`: `x` the tangent, `y` up,
    /// `z` to the right (`-lateral`), the curve-evaluation provider's
    /// layout.
    pub frame: Frame3,
    /// The basis curve's section frame at the distance, before the
    /// offsets, in the requested [`StationFrame`]; on a seam, the frame of
    /// the piece the station's [`SeamSide`] names.
    pub section: SectionFrame,
}

/// Resolve a [`CurveStation`] or an [`OrientedCurveStation`] node to its
/// point and frame.
///
/// See the [module documentation](self) and
/// `axiolid_reference::station` for the conventions and the accuracy. An
/// oriented station's frame is turned by its orientation; its point, and
/// [`ResolvedStation::section`], are not. On a seam of the basis curve an
/// oriented station reads the piece its `seam` names, a plain one the
/// outgoing piece (#263); within its seam-snapping window of one seam, an
/// oriented station is read on that seam (#294).
///
/// # Errors
///
/// A node that is not a [`GeometryNode::CurveStation`] or a
/// [`GeometryNode::OrientedCurveStation`], a basis no station can be
/// measured along (see the [module documentation](self): an instance, a
/// p-curve, a composite with a gap, an undeclared reversed piece or pieces
/// measured differently, a tilted plan-measured placement, a degenerate
/// offset), a distance beyond the basis curve's length, a degenerate
/// orientation, a seam-snapping window holding two seams or with a seam on
/// its edge, a seam whose distance cannot be certified, and every refusal
/// of the curve evaluators, by name.
pub fn resolve(graph: &GeometryGraph, id: NodeId) -> GeomResult<ResolvedStation> {
    let station = match graph.get(id) {
        Some(GeometryNode::CurveStation(station)) => OrientedCurveStation::from(*station),
        Some(GeometryNode::OrientedCurveStation(station)) => *station,
        _ => {
            return Err(GeomError::InvalidInput(format!(
                "node {id:?} is not a curve station"
            )))
        }
    };
    resolve_oriented(graph, &station, 0).map(|(resolved, _, _)| resolved)
}

/// An oriented station resolved, with what it was resolved from.
struct Parts<'g> {
    /// The basis the station is measured along.
    basis: Basis<'g>,
    /// The distance the station is read at, snapped onto its window's seam.
    distance: Scalar,
    resolved: ResolvedStation,
    /// The frame at the station turned by its orientation.
    turned: SectionFrame,
    /// Whether that frame is exact (see [`ResolvedPlacement::exact`]).
    exact: bool,
}

/// An oriented station resolved: the station, its turned frame, and
/// whether that frame is exact (see [`ResolvedPlacement::exact`]).
fn resolve_oriented(
    graph: &GeometryGraph,
    station: &OrientedCurveStation,
    depth: usize,
) -> GeomResult<(ResolvedStation, SectionFrame, bool)> {
    let parts = resolve_parts(graph, station, depth)?;
    Ok((parts.resolved, parts.turned, parts.exact))
}

/// [`resolve_oriented`] with the basis and the distance the frame was read
/// at, which [`placement_accuracy`] reads the same frame's error at.
fn resolve_parts<'g>(
    graph: &'g GeometryGraph,
    station: &OrientedCurveStation,
    depth: usize,
) -> GeomResult<Parts<'g>> {
    let OrientedCurveStation {
        station: CurveStation {
            basis,
            station,
            frame,
        },
        orientation,
        seam,
        seam_window,
        ..
    } = station;
    let basis = Basis::of_depth(graph, *basis, depth)?;
    // Within its window of one seam, the station is read on that seam
    // (#294); with no window, where it stands.
    let distance = basis.snapped_distance(station.distance, *seam_window)?;
    let section = basis.section_on(distance, *frame, *seam)?;
    let point = place(&section, &station.offsets, Point2::ZERO);
    let turned = oriented(&section, orientation, orientation, 0.0)?;
    let mut placed = turned.frame();
    placed.origin = point;
    let exact = basis.frame_is_exact(distance, *seam);
    Ok(Parts {
        basis,
        distance,
        resolved: ResolvedStation {
            point,
            frame: placed,
            section,
        },
        turned,
        exact,
    })
}

/// A node placed at a station (#264), resolved.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ResolvedPlacement {
    /// The rigid motion from the source's local coordinates: local `x`,
    /// `y`, `z` onto the station's oriented tangent, left lateral and up,
    /// the local origin onto [`ResolvedStation::point`].
    pub transform: Transform3,
    /// The station the node is placed at.
    pub station: ResolvedStation,
    /// Whether the frame is exact, rounding aside: the basis is a line
    /// (`axiolid_reference::station::station_frame_is_exact2` and
    /// `station_frame_is_exact3`), itself placed, if at all, in exact
    /// frames; on a composite basis (#285), every piece up to and
    /// including the one the station is read on is such a line. Otherwise
    /// the frame is the exact curve's at a distance read by an estimate
    /// (the arc-length inverse, quadrature), and nothing placed in it is
    /// reported exact; [`placement_accuracy`] bounds its error (#405).
    pub exact: bool,
}

/// Resolve an [`InstanceAtStation`] node's placement (#264).
///
/// The frame is the one [`resolve`] gives the node's
/// [`OrientedCurveStation`], seam side included; the transform maps the
/// source's local `x`, `y`, `z` onto its oriented tangent, left lateral
/// and up (`axiolid_model::station` names the mapping).
///
/// # Errors
///
/// A node that is not an [`InstanceAtStation`], and every refusal of
/// [`resolve`]: a distance beyond the basis curve's length, a zero or
/// vertical tangent where the frame needs a plan, a degenerate
/// orientation, a basis no station can be measured along (an instance, a
/// p-curve, a composite whose pieces do not meet or are measured
/// differently, a degenerate offset), each by name.
///
/// [`InstanceAtStation`]: axiolid_model::InstanceAtStation
pub fn placement(graph: &GeometryGraph, id: NodeId) -> GeomResult<ResolvedPlacement> {
    match graph.get(id) {
        Some(GeometryNode::InstanceAtStation(placed)) => placement_at(graph, &placed.station, 0),
        _ => Err(GeomError::InvalidInput(format!(
            "node {id:?} is not an instance at a station"
        ))),
    }
}

fn placement_at(
    graph: &GeometryGraph,
    station: &OrientedCurveStation,
    depth: usize,
) -> GeomResult<ResolvedPlacement> {
    let (resolved, turned, exact) = resolve_oriented(graph, station, depth)?;
    let mut transform = turned.placement();
    transform.translation = resolved.point;
    Ok(ResolvedPlacement {
        transform,
        station: resolved,
        exact,
    })
}

/// Where a graph curve's seams are, read from its stored data (#263): the
/// distances in its station measure, with the curve's own parameter.
///
/// An atomic 2D or 3D curve reports
/// `axiolid_reference::station::exact_station_seams2` or
/// `exact_station_seams3` (every seam exact, or refused), and a curve
/// placed at a station its source's. A curve relation a station can be
/// measured along (#285: a composite, a trim, nested and placed, 2D or 3D)
/// reports `axiolid_reference::station::CompositeBasis::exact_seams`: the
/// joints of its pieces in the direction of travel, at the running sum of
/// their lengths in the station measure, and the seams of each piece's
/// curve inside the piece; the distance is also the parameter reported.
/// No joint is smooth, since a joint's continuity is declared, not
/// guaranteed by the data. `options` is not read: the seams are the
/// curve's, whatever the tolerance.
///
/// # Errors
///
/// A seam whose distance would need a quadrature (a B-spline's corner
/// knot, a joint after an ellipse or a B-spline piece), a relation no
/// station can be measured along, a composite whose pieces do not meet or
/// are measured differently, an instance, and a node that is not a curve,
/// each by name.
pub fn seams(
    graph: &GeometryGraph,
    curve: NodeId,
    _options: &ExecutionOptions,
) -> GeomResult<Vec<StationSeam>> {
    match graph.get(curve) {
        Some(GeometryNode::Instance(_)) => Err(GeomError::UnsupportedInput {
            backend: crate::BACKEND_ID,
            operation: Operation::CurveEvaluation,
            input: "seams of an instanced curve",
        }),
        // An atomic curve, a curve placed at a station (its source's seams,
        // #264) and a curve relation measured as a composite (#285).
        Some(
            GeometryNode::Curve2(_)
            | GeometryNode::Curve3(_)
            | GeometryNode::InstanceAtStation(_)
            | GeometryNode::CurveRelation(_),
        ) => Basis::of(graph, curve)?.exact_seams(),
        Some(_) => Err(GeomError::InvalidInput(format!(
            "node {curve:?} is not a curve"
        ))),
        None => Err(GeomError::InvalidInput(format!(
            "curve {curve:?} is outside the graph"
        ))),
    }
}

/// The arc-length tolerance around a distance: what counts as ON a seam.
fn seam_slack(distance: Scalar) -> Scalar {
    ARC_LENGTH_TOLERANCE * distance.abs().max(1.0)
}

/// Why a run's snapped stations cannot be read (#301).
const SNAPPED_NOT_INCREASING: &str =
    "station: the run's stations, snapped onto seams within their windows, no longer increase \
     strictly in distance: two snapped onto one seam, or one snapped past its neighbour";

/// The distances a run's stations are read at (#301): each `(distance,
/// window)` snapped by `snap`, a basis's own snapping by the #294 rule
/// (`axiolid_reference::station::window`; a window of `0` keeps the
/// distance). The snapped distances must still increase strictly.
fn snapped_run(
    snap: impl Fn(Scalar, Scalar) -> GeomResult<Scalar>,
    stations: impl IntoIterator<Item = (Scalar, Scalar)>,
) -> GeomResult<Vec<Scalar>> {
    let distances = stations
        .into_iter()
        .map(|(distance, window)| snap(distance, window))
        .collect::<GeomResult<Vec<_>>>()?;
    if distances.windows(2).any(|pair| pair[1] <= pair[0]) {
        return Err(GeomError::InvalidInput(SNAPPED_NOT_INCREASING.into()));
    }
    Ok(distances)
}

/// Why a run's stations, the basis's ends resolved, cannot be read (#303).
const RESOLVED_NOT_INCREASING: &str =
    "station: the run's stations, its stations at the basis's ends measured by the kernel, do \
     not increase strictly in distance: a stated station at or past the basis's end";

/// The `(distance, window)` each station of an offset run is snapped from
/// (#303): a stated station at its distance, one at the basis's start at
/// `0`, one at its end at `length()`, the basis's length by the kernel's
/// own measure (read once, and only for a run that has such a station).
/// The resolved distances must increase strictly.
fn resolved_run(
    length: impl FnOnce() -> GeomResult<Scalar>,
    stations: &[RunStation],
) -> GeomResult<Vec<(Scalar, Scalar)>> {
    let end = match stations
        .iter()
        .any(|station| station.basis_end == Some(BasisEnd::End))
    {
        true => length()?,
        false => Scalar::NAN,
    };
    let resolved = stations
        .iter()
        .map(|station| {
            let distance = match station.basis_end {
                None => station.station.distance,
                Some(BasisEnd::Start) => 0.0,
                Some(BasisEnd::End) => end,
                Some(_) => {
                    return Err(GeomError::UnsupportedInput {
                        backend: crate::BACKEND_ID,
                        operation: Operation::CurveEvaluation,
                        input: "a run station at a basis end this compiler does not know",
                    })
                }
            };
            Ok((distance, station.seam_window))
        })
        .collect::<GeomResult<Vec<_>>>()?;
    if resolved.windows(2).any(|pair| pair[1].0 <= pair[0].0) {
        return Err(GeomError::InvalidInput(RESOLVED_NOT_INCREASING.into()));
    }
    Ok(resolved)
}

/// The side each station of a run names, at its snapped distance (#301).
type RunSides = Vec<(Scalar, SeamSide)>;

/// A run of sections' snapped distances (#301, [`snapped_run`]) and the
/// side each names there.
fn snapped_sections(
    basis: &Basis<'_>,
    sections: &[SectionAtStation],
) -> GeomResult<(Vec<Scalar>, RunSides)> {
    let distances = snapped_run(
        |distance, window| basis.snapped_distance(distance, window),
        sections
            .iter()
            .map(|section| (section.station.distance, section.seam_window)),
    )?;
    let sides = distances
        .iter()
        .zip(sections)
        .map(|(at, section)| (*at, section.seam))
        .collect();
    Ok((distances, sides))
}

/// An offset curve by stations, read in its general form (#301): its
/// basis, its stations (a plain station reads the outgoing piece, with no
/// window) and its frame.
fn offset_run(relation: &CurveRelation) -> GeomResult<(NodeId, Vec<RunStation>, StationFrame)> {
    match relation {
        CurveRelation::OffsetByStations {
            basis,
            stations,
            frame,
        } => Ok((
            *basis,
            stations.iter().copied().map(RunStation::from).collect(),
            *frame,
        )),
        CurveRelation::OffsetsAtStations {
            basis,
            stations,
            frame,
        } => Ok((*basis, stations.clone(), *frame)),
        _ => Err(GeomError::InvalidInput(
            "not an offset curve by stations".into(),
        )),
    }
}

/// A run of stations along one basis curve, with the seams it meets.
struct Run<'g> {
    basis: Basis<'g>,
    frame: StationFrame,
    /// Mitred sections at interior distances, each one of the run's
    /// knots.
    mitres: Vec<(Scalar, Mitre)>,
    /// Each mitre's knot and the plane its section stands in: the mitre's,
    /// moved along its normal by the longitudinal offset there.
    planes: Vec<(Scalar, MitrePlane)>,
    /// The run's last distance, when it lies on a seam: read from the
    /// incoming piece there.
    end: Option<Scalar>,
    /// The sides the stations after the first name (#301), at their
    /// snapped distances: read where such a station stands on a seam that
    /// is not mitred and is not the run's end, which `end` decides.
    sides: RunSides,
}

/// How a run reads a distance.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reading {
    /// The section the mesh stands there: mitred on a mitre's knot.
    Placed,
    /// On a mitre's knot, the plain section of the piece ending there: the
    /// interval before it is sampled as that piece alone would be.
    Incoming,
    /// On a mitre's knot, the plain section of the piece starting there.
    Outgoing,
}

/// A mitre's plane: a point on it and its unit normal.
type MitrePlane = (Point3, axiolid_core::Vec3);

/// The frames a run places one section in.
enum RunFrame {
    /// One frame: `base` locates the origin, `turned` orients the section.
    /// `before` and `after` are the planes of the nearest mitres ahead of
    /// and behind the section, which it must not cross.
    Plain {
        base: SectionFrame,
        turned: SectionFrame,
        before: Option<MitrePlane>,
        after: Option<MitrePlane>,
    },
    /// A mitre, with each side's turned frame.
    Mitred {
        mitre: Mitre,
        incoming: SectionFrame,
        outgoing: SectionFrame,
    },
}

impl RunFrame {
    /// A section point `local` with `offsets`: placed in the frame, or in
    /// each side's frame and projected onto the mitre plane. `None` for a
    /// point of a plain section beyond the plane of a mitre next to it,
    /// which that mitre would cut.
    fn place(&self, offsets: &StationOffsets, local: Point2) -> Option<Point3> {
        match self {
            Self::Plain {
                base,
                turned,
                before,
                after,
            } => {
                let point = place_turned(base, turned, offsets, local);
                // Signed height above a mitre plane, along its normal.
                let height = |(on, normal): &MitrePlane| (point - *on).dot(*normal);
                let slack = |(on, _): &MitrePlane| seam_slack((point - *on).length());
                let crosses = before.as_ref().is_some_and(|m| height(m) > slack(m))
                    || after.as_ref().is_some_and(|m| height(m) < -slack(m));
                (!crosses).then_some(point)
            }
            Self::Mitred {
                mitre,
                incoming,
                outgoing,
            } => {
                let across = StationOffsets::new(offsets.lateral, offsets.vertical, 0.0);
                Some(mitre.place(
                    place_turned(&mitre.incoming, incoming, &across, local),
                    place_turned(&mitre.outgoing, outgoing, &across, local),
                    offsets.longitudinal,
                ))
            }
        }
    }
}

/// Why a run cannot place a section: a mitre would cut it.
fn cut_by_mitre() -> GeomError {
    GeomError::InvalidInput(
        "station: a section of the run reaches beyond the mitre plane of a seam the run \
         crosses, so the mitre would cut it"
            .into(),
    )
}

impl<'g> Run<'g> {
    /// The run over `knots` (ascending): the seams strictly between its
    /// first and last knot whose tangents differ get a mitre and a knot of
    /// their own (an existing knot within tolerance is reused); a seam on
    /// the last knot is read from its incoming side. `sides` are the sides
    /// the run's stations name at their distances (#301); the first
    /// knot's is dropped, since the run reads the outgoing piece there (a
    /// seam on the last knot is read from its incoming side whatever side
    /// a station there names). `stations` are the
    /// run's own stations and their offsets. Returns the run and its knots.
    fn new(
        basis: Basis<'g>,
        frame: StationFrame,
        mut knots: Vec<Scalar>,
        mut sides: RunSides,
        (stations, offsets): (&[Scalar], &[StationOffsets]),
    ) -> GeomResult<(Self, Vec<Scalar>)> {
        let (first, last) = (knots[0], knots[knots.len() - 1]);
        sides.retain(|(at, _)| *at > first);
        let mut run = Self {
            basis,
            frame,
            mitres: Vec::new(),
            planes: Vec::new(),
            end: None,
            sides,
        };
        for seam in run.basis.seams()? {
            let at = seam.distance;
            if seam.smooth || at <= first + seam_slack(first) || at > last + seam_slack(last) {
                continue;
            }
            if at >= last - seam_slack(last) {
                run.end = Some(last);
                continue;
            }
            let incoming = run.basis.section_on(at, frame, SeamSide::Incoming)?;
            let outgoing = run.basis.section_on(at, frame, SeamSide::Outgoing)?;
            let Some(mitre) = Mitre::between(&incoming, &outgoing)? else {
                continue;
            };
            let knot = match knots.iter().find(|k| (**k - at).abs() <= seam_slack(at)) {
                Some(k) => *k,
                None => {
                    let index = knots.partition_point(|k| *k < at);
                    knots.insert(index, at);
                    at
                }
            };
            let (i, u) = interval(stations, knot);
            let along = lerp_offsets(&offsets[i], &offsets[i + 1], u).longitudinal;
            let on = mitre.outgoing.point + mitre.normal * along;
            run.planes.push((knot, (on, mitre.normal)));
            run.mitres.push((knot, mitre));
        }
        Ok((run, knots))
    }

    /// The frames at `s` read as `reading`, the fraction `u` between
    /// sections oriented `a` and `b`.
    fn at(
        &self,
        s: Scalar,
        reading: Reading,
        a: &StationOrientation,
        b: &StationOrientation,
        u: Scalar,
    ) -> GeomResult<RunFrame> {
        if let Some((_, mitre)) = self.mitres.iter().find(|(knot, _)| *knot == s) {
            let plain = |base: &SectionFrame| -> GeomResult<RunFrame> {
                Ok(RunFrame::Plain {
                    base: *base,
                    turned: oriented(base, a, b, u)?,
                    before: None,
                    after: None,
                })
            };
            return match reading {
                Reading::Incoming => plain(&mitre.incoming),
                Reading::Outgoing => plain(&mitre.outgoing),
                Reading::Placed => Ok(RunFrame::Mitred {
                    mitre: *mitre,
                    incoming: oriented(&mitre.incoming, a, b, u)?,
                    outgoing: oriented(&mitre.outgoing, a, b, u)?,
                }),
            };
        }
        // The run's end reads the piece it lies on; an interior station on
        // a seam that is not mitred, the side it names (#301).
        let side = if self.end == Some(s) {
            SeamSide::Incoming
        } else {
            self.sides
                .iter()
                .find(|(at, _)| *at == s)
                .map_or(SeamSide::Outgoing, |(_, side)| *side)
        };
        let base = self.basis.section_on(s, self.frame, side)?;
        let plane = |(_, plane): &(Scalar, MitrePlane)| *plane;
        let before = self.planes.iter().find(|(knot, _)| *knot > s).map(plane);
        let after = self
            .planes
            .iter()
            .rev()
            .find(|(knot, _)| *knot < s)
            .map(plane);
        Ok(RunFrame::Plain {
            turned: oriented(&base, a, b, u)?,
            base,
            before,
            after,
        })
    }
}

/// A section point `local` (profile `x` lateral, `y` up) placed with the
/// station offsets.
fn place(section: &SectionFrame, offsets: &StationOffsets, local: Point2) -> Point3 {
    section.place(
        local.x + offsets.lateral,
        local.y + offsets.vertical,
        offsets.longitudinal,
    )
}

/// The frame a section is placed in at the fraction `u` between two
/// sections oriented `a` and `b`: `base` itself when neither is oriented,
/// else `base` turned by the unit axes interpolated linearly in it.
fn oriented(
    base: &SectionFrame,
    a: &StationOrientation,
    b: &StationOrientation,
    u: Scalar,
) -> GeomResult<SectionFrame> {
    if a.is_base() && b.is_base() {
        return Ok(*base);
    }
    let unit = |orientation: &StationOrientation| {
        orientation
            .unit_axes()
            .map_err(|detail| GeomError::InvalidInput(format!("station: {detail}")))
    };
    let ((axis_a, ref_a), (axis_b, ref_b)) = (unit(a)?, unit(b)?);
    base.oriented(Some(axis_a.lerp(axis_b, u)), Some(ref_a.lerp(ref_b, u)))
}

/// A section point `local` placed in the `turned` frame (profile `x` along
/// its lateral axis, `y` along its up) at the origin the `offsets` locate
/// in the `base` frame.
fn place_turned(
    base: &SectionFrame,
    turned: &SectionFrame,
    offsets: &StationOffsets,
    local: Point2,
) -> Point3 {
    base.place(offsets.lateral, offsets.vertical, offsets.longitudinal)
        + local.x * turned.lateral
        + local.y * turned.up
}

fn lerp(a: Scalar, b: Scalar, u: Scalar) -> Scalar {
    a + (b - a) * u
}

fn lerp_offsets(a: &StationOffsets, b: &StationOffsets, u: Scalar) -> StationOffsets {
    StationOffsets::new(
        lerp(a.lateral, b.lateral, u),
        lerp(a.vertical, b.vertical, u),
        lerp(a.longitudinal, b.longitudinal, u),
    )
}

/// Whether the meshed span between two sections `lo` and `hi` passes the
/// sampling test: each placed point at the midpoint `mid` within `chord`
/// of its chord's midpoint, and each wall quad between neighbours `(i, j)`
/// within `chord` of flat ([`quad_spread`]), so the two triangles the loft
/// cuts it into stay near the bilinear patch.
fn passes(
    lo: &[Point3],
    hi: &[Point3],
    mid: &[Point3],
    edges: &[(usize, usize)],
    chord: Scalar,
) -> bool {
    let straight = lo
        .iter()
        .zip(hi)
        .zip(mid)
        .all(|((p, q), m)| (*m - 0.5 * (*p + *q)).length() <= chord);
    straight
        && edges
            .iter()
            .all(|&(i, j)| quad_spread(lo[i], lo[j], hi[i], hi[j]) <= chord)
}

/// How far the wall quad `a -> b` over `c -> d` strays from flat: the
/// smaller of its twist `|a - b - c + d| / 4` and the height of `d` above
/// the plane through `a, b, c`. A planar quad (a linear taper along a
/// straight directrix) needs no refinement.
fn quad_spread(a: Point3, b: Point3, c: Point3, d: Point3) -> Scalar {
    let twist = 0.25 * (a - b - c + d).length();
    let normal = (b - a).cross(c - a).normalize_or_zero();
    if normal == axiolid_core::Vec3::ZERO {
        twist
    } else {
        twist.min(normal.dot(d - a).abs())
    }
}

/// Distances at which an interval `[a, b]` is meshed, `a` included and `b`
/// excluded: bisected until [`passes`] holds and `accept` takes the cell
/// (#247: its certified bound within the budget), at most [`MAX_DEPTH`]
/// deep.
///
/// The ends are read as the pieces inside the interval see them (#263): a
/// mitre's knot at `a` as its outgoing piece's plain section, at `b` as its
/// incoming piece's, so an interval beside a mitre is sampled as that
/// piece alone would be. A midpoint section a mitre would cut (`None`) is
/// not inserted: the interval is joined straight to its end instead.
/// `accept` bounds the cell by the rows the mesh stands (#335): at a mitre's
/// knot the mitred row, not the plain section the sampling test reads.
fn refine<F, A>(
    a: Scalar,
    b: Scalar,
    chord: Scalar,
    edges: &[(usize, usize)],
    eval: &F,
    accept: &A,
    out: &mut Vec<Scalar>,
) -> GeomResult<()>
where
    F: Fn(Scalar, Reading) -> GeomResult<Option<Vec<Point3>>>,
    A: Fn(Scalar, Scalar, &[Point3], &[Point3]) -> GeomResult<bool>,
{
    let start = eval(a, Reading::Outgoing)?.ok_or_else(cut_by_mitre)?;
    let end = eval(b, Reading::Incoming)?.ok_or_else(cut_by_mitre)?;
    // The mesh's rows at the ends, which `accept` bounds the cells by: a
    // mitre's knot is the mitred row there, not the plain section (#335).
    let start_row = eval(a, Reading::Placed)?.ok_or_else(cut_by_mitre)?;
    let end_row = eval(b, Reading::Placed)?.ok_or_else(cut_by_mitre)?;
    // Depth-first, left half first, so distances come out increasing.
    let mut stack = vec![(a, b, start, end, 0u32)];
    while let Some((lo, hi, at_lo, at_hi, depth)) = stack.pop() {
        let mid = 0.5 * (lo + hi);
        let at_mid = eval(mid, Reading::Placed)?;
        let straight = match &at_mid {
            None => true,
            Some(at_mid) => {
                let row_lo = if lo == a { &start_row } else { &at_lo };
                let row_hi = if hi == b { &end_row } else { &at_hi };
                passes(&at_lo, &at_hi, at_mid, edges, chord) && accept(lo, hi, row_lo, row_hi)?
            }
        };
        match at_mid {
            Some(at_mid) if !(straight || depth >= MAX_DEPTH || !(mid > lo && mid < hi)) => {
                stack.push((mid, hi, at_mid.clone(), at_hi, depth + 1));
                stack.push((lo, mid, at_lo, at_mid, depth + 1));
            }
            _ => out.push(lo),
        }
        if out.len() > MAX_SECTIONS {
            return Err(GeomError::BudgetExceeded {
                resource: "station sections",
            });
        }
    }
    Ok(())
}

/// Every distance a run of stations is meshed at, first and last included.
fn sample_run<F, A>(
    distances: &[Scalar],
    chord: Scalar,
    edges: &[(usize, usize)],
    eval: F,
    accept: A,
) -> GeomResult<Vec<Scalar>>
where
    F: Fn(Scalar, Reading) -> GeomResult<Option<Vec<Point3>>>,
    A: Fn(Scalar, Scalar, &[Point3], &[Point3]) -> GeomResult<bool>,
{
    let mut out = Vec::new();
    for pair in distances.windows(2) {
        refine(pair[0], pair[1], chord, edges, &eval, &accept, &mut out)?;
    }
    if let Some(last) = distances.last() {
        out.push(*last);
    }
    Ok(out)
}

/// The station interval `[i, i + 1]` containing `s` and the fraction
/// along it.
fn interval(distances: &[Scalar], s: Scalar) -> (usize, Scalar) {
    let last = distances.len() - 2;
    let i = distances
        .windows(2)
        .position(|pair| s <= pair[1])
        .unwrap_or(last)
        .min(last);
    let (a, b) = (distances[i], distances[i + 1]);
    (i, ((s - a) / (b - a)).clamp(0.0, 1.0))
}

/// The point of an offset curve by stations at distance `s`, read as
/// `reading`; `None` where a mitre would cut it.
fn offset_point(
    run: &Run<'_>,
    stations: &[RunStation],
    distances: &[Scalar],
    s: Scalar,
    reading: Reading,
) -> GeomResult<Option<Point3>> {
    let (i, u) = interval(distances, s);
    let offsets = lerp_offsets(
        &stations[i].station.offsets,
        &stations[i + 1].station.offsets,
        u,
    );
    let base = StationOrientation::default();
    Ok(run
        .at(s, reading, &base, &base, u)?
        .place(&offsets, Point2::ZERO))
}

/// An [`CurveRelation::OffsetByStations`] or
/// [`CurveRelation::OffsetsAtStations`] sampled as a sweep directrix: its
/// parameter is the basis distance, so `range` narrows the run of
/// stations, at their snapped distances (#301).
pub(crate) fn offset_curve_points(
    graph: &GeometryGraph,
    relation: &CurveRelation,
    range: Option<(Scalar, Scalar)>,
    options: &ExecutionOptions,
) -> GeomResult<Vec<Point3>> {
    let (basis, stations, frame) = offset_run(relation)?;
    if stations.len() < 2 {
        return Err(GeomError::InvalidInput(
            "an offset curve by stations needs at least two stations".into(),
        ));
    }
    let basis = Basis::of(graph, basis)?;
    let distances = snapped_run(
        |distance, window| basis.snapped_distance(distance, window),
        resolved_run(|| basis.length(), &stations)?,
    )?;
    let sides: RunSides = distances
        .iter()
        .zip(stations.iter())
        .map(|(at, station)| (*at, station.seam))
        .collect();
    let (first, last) = (distances[0], distances[distances.len() - 1]);
    let mut knots = distances.clone();
    if let Some((a, b)) = range {
        if !(a.is_finite() && b.is_finite()) || a.min(b) < first || a.max(b) > last {
            return Err(GeomError::InvalidInput(format!(
                "range ({a}, {b}) leaves the offset curve's span [{first}, {last}]"
            )));
        }
        let (lo, hi) = (a.min(b), a.max(b));
        knots.retain(|&d| d > lo && d < hi);
        knots.insert(0, lo);
        knots.push(hi);
    }
    let offsets: Vec<StationOffsets> = stations.iter().map(|s| s.station.offsets).collect();
    let (run, knots) = Run::new(basis, frame, knots, sides, (&distances, &offsets))?;
    let chord = crate::compiler::chord_error(options);
    let at = |s, reading| offset_point(&run, &stations, &distances, s, reading);
    let samples = sample_run(
        &knots,
        chord,
        &[],
        |s, reading| at(s, reading).map(|p| p.map(|p| vec![p])),
        |_, _, _, _| Ok(true),
    )?;
    let mut points = samples
        .into_iter()
        .map(|s| at(s, Reading::Placed)?.ok_or_else(cut_by_mitre))
        .collect::<GeomResult<Vec<_>>>()?;
    if let Some((a, b)) = range {
        if a > b {
            points.reverse();
        }
    }
    Ok(points)
}

/// Linear interpolation of two ring sets of one structure.
fn lerp_rings(a: &Rings, b: &Rings, u: Scalar) -> Rings {
    let mix = |p: &Point2, q: &Point2| Point2::new(lerp(p.x, q.x, u), lerp(p.y, q.y, u));
    Rings {
        outer: a
            .outer
            .iter()
            .zip(&b.outer)
            .map(|(p, q)| mix(p, q))
            .collect(),
        holes: a
            .holes
            .iter()
            .zip(&b.holes)
            .map(|(ha, hb)| ha.iter().zip(hb).map(|(p, q)| mix(p, q)).collect())
            .collect(),
    }
}

fn same_structure(a: &Rings, b: &Rings) -> bool {
    a.outer.len() == b.outer.len()
        && a.holes.len() == b.holes.len()
        && a.holes
            .iter()
            .zip(&b.holes)
            .all(|(p, q)| p.len() == q.len())
}

/// Mesh a [`SolidOperation::StationedSpine`](axiolid_model::SolidOperation::StationedSpine).
///
/// The profiles are flattened to half the chord budget and the stations
/// sampled to the other half, as the other doubly curved sweeps split it.
pub(crate) fn stationed_spine(
    graph: &GeometryGraph,
    directrix: NodeId,
    sections: &[SectionAtStation],
    frame: StationFrame,
    options: &ExecutionOptions,
) -> GeomResult<TriMesh> {
    stationed_spine_bounded(graph, directrix, sections, frame, options).map(|(mesh, _)| mesh)
}

/// [`stationed_spine`] and the deviation of its mesh (#247): the
/// profile's flattening bound plus the worst cell's certified bound
/// ([`bound`]), or the reason it is unbounded.
pub(crate) fn stationed_spine_bounded(
    graph: &GeometryGraph,
    directrix: NodeId,
    sections: &[SectionAtStation],
    frame: StationFrame,
    options: &ExecutionOptions,
) -> GeomResult<(TriMesh, DeviationBound)> {
    let basis = Basis::of(graph, directrix)?;
    let half = 0.5 * crate::compiler::chord_error(options);
    let (rings, tagged, paired) = spine_rings(graph, sections, half, options.tolerance())?;
    let (distances, sides) = spine_distances(&basis, sections)?;
    let offsets: Vec<StationOffsets> = sections.iter().map(|s| s.station.offsets).collect();
    let (run, knots) = Run::new(
        basis,
        frame,
        distances.clone(),
        sides,
        (&distances, &offsets),
    )?;
    let placed = |s: Scalar, reading: Reading| -> GeomResult<Option<(Rings, Vec<Point3>)>> {
        let (i, u) = interval(&distances, s);
        let local = lerp_rings(&rings[i], &rings[i + 1], u);
        let offsets = lerp_offsets(
            &sections[i].station.offsets,
            &sections[i + 1].station.offsets,
            u,
        );
        let at = run.at(
            s,
            reading,
            &sections[i].orientation,
            &sections[i + 1].orientation,
            u,
        )?;
        let points: Option<Vec<Point3>> = local
            .outer
            .iter()
            .chain(local.holes.iter().flatten())
            .map(|p| at.place(&offsets, *p))
            .collect();
        Ok(points.map(|points| (local, points)))
    };
    let edges = wall_edges(&rings[0]);
    let profile = profile_bound(graph, sections, tagged, paired, half, options.tolerance())?;
    let law = bound::SectionLaw::new(
        &run,
        &distances,
        sections.iter().map(|s| s.station.offsets).collect(),
        sections.iter().map(|s| s.orientation).collect(),
        ring_points(&rings),
        &edges,
        half,
    )?;
    // Sections that fold are no solid (#361): refused where the planes
    // are certified to stop advancing.
    let fold = match &profile {
        Ok(d) => law.fold(*d)?,
        Err(_) => Ok(()),
    };
    let samples = sample_run(
        &knots,
        half,
        &edges,
        |s, reading| placed(s, reading).map(|section| section.map(|(_, points)| points)),
        |lo, hi, at_lo, at_hi| {
            within(
                &law,
                profile.is_ok() && fold.is_ok(),
                half,
                lo,
                hi,
                at_lo,
                at_hi,
            )
        },
    )?;
    let mut stations = Vec::with_capacity(samples.len());
    let mut rows = Vec::with_capacity(samples.len());
    for s in &samples {
        let (local, points) = placed(*s, Reading::Placed)?.ok_or_else(cut_by_mitre)?;
        rows.push(points.clone());
        let mut it = points.into_iter();
        let mut loops = Vec::with_capacity(1 + local.holes.len());
        loops.push(it.by_ref().take(local.outer.len()).collect());
        for hole in &local.holes {
            loops.push(it.by_ref().take(hole.len()).collect());
        }
        stations.push(LoftStation { loops });
    }
    let bound = settle(&law, profile, fold, &samples, &rows)?;
    let mesh = loft_tapered(&rings[0], &rings[rings.len() - 1], &stations)?;
    meeting::refuse_meeting(&mesh, rows[0].len(), &samples)?;
    Ok((mesh, bound))
}

/// The wall edges of a spine's sections: each ring of `first` closes on
/// itself, the vertices numbered outer ring first, then the holes.
fn wall_edges(first: &Rings) -> Vec<(usize, usize)> {
    let mut edges = Vec::new();
    let mut base = 0;
    for len in std::iter::once(first.outer.len()).chain(first.holes.iter().map(Vec::len)) {
        edges.extend((0..len).map(|k| (base + k, base + (k + 1) % len)));
        base += len;
    }
    edges
}

/// Every section's vertices, outer ring first, then the holes.
fn ring_points(rings: &[Rings]) -> Vec<Vec<Point2>> {
    rings
        .iter()
        .map(|r| {
            r.outer
                .iter()
                .chain(r.holes.iter().flatten())
                .copied()
                .collect()
        })
        .collect()
}

/// Refuses a spine whose section planes fold (#361) before an exact
/// compiler builds it, as the mesh compiler does: the same check
/// ([`bound::SectionLaw::fold`]). A run whose fold cannot be excluded is
/// one the exact compiler cannot vouch for either, so it is refused by name
/// as `unsupported` builds it.
///
/// # Errors
///
/// A fold, or a touch within rounding, as invalid input; a fold that cannot
/// be excluded, by name; the check's budget, by name.
#[allow(clippy::too_many_arguments)]
pub(super) fn refuse_fold(
    graph: &GeometryGraph,
    basis: Basis<'_>,
    sections: &[SectionAtStation],
    frame: StationFrame,
    rings: &[Rings],
    (tagged, paired): (bool, Option<Scalar>),
    (distances, sides): (Vec<Scalar>, RunSides),
    options: &ExecutionOptions,
    unsupported: fn(&'static str) -> GeomError,
) -> GeomResult<()> {
    let half = 0.5 * crate::compiler::chord_error(options);
    let Ok(margin) = profile_bound(graph, sections, tagged, paired, half, options.tolerance())?
    else {
        return Ok(());
    };
    let offsets: Vec<StationOffsets> = sections.iter().map(|s| s.station.offsets).collect();
    let (run, _) = Run::new(
        basis,
        frame,
        distances.clone(),
        sides,
        (&distances, &offsets),
    )?;
    let edges = wall_edges(&rings[0]);
    let law = bound::SectionLaw::new(
        &run,
        &distances,
        sections.iter().map(|s| s.station.offsets).collect(),
        sections.iter().map(|s| s.orientation).collect(),
        ring_points(rings),
        &edges,
        half,
    )?;
    law.fold(margin)?.map_err(unsupported)
}

/// A spine's section rings, each matched to the first's vertex for vertex
/// (by tag, or by ring and index), the untagged ones flattened to
/// `budget`; whether the sections are tagged; and, for untagged sections
/// whose different curved profiles pair segment for segment (#361), the
/// deviation of the rings flattened together.
pub(super) fn spine_rings(
    graph: &GeometryGraph,
    sections: &[SectionAtStation],
    budget: Scalar,
    tolerance: Tolerance,
) -> GeomResult<(Vec<Rings>, bool, Option<Scalar>)> {
    if sections.len() < 2 {
        return Err(GeomError::InvalidInput(
            "a station-placed spine needs at least two sections".into(),
        ));
    }
    let tagged = !sections[0].tags.is_empty();
    if sections
        .iter()
        .any(|section| section.tags.is_empty() == tagged)
    {
        return Err(GeomError::InvalidInput(
            "station-placed spine sections mix tagged and untagged sections: tag every \
             section or none"
                .into(),
        ));
    }
    let shape = |section: &SectionAtStation| match graph.get(section.profile) {
        Some(GeometryNode::Profile(shape)) => Ok(shape),
        _ => Err(GeomError::InvalidInput(format!(
            "spine section profile {:?} is not a Profile node",
            section.profile
        ))),
    };
    let mut paired = None;
    let rings = if tagged {
        let tagged = sections
            .iter()
            .map(|section| tagged_rings(shape(section)?, &section.tags, tolerance))
            .collect::<GeomResult<Vec<_>>>()?;
        let first = &tagged[0].1;
        tagged
            .iter()
            .map(|(rings, tags)| match_rings(first, rings, tags))
            .collect::<GeomResult<Vec<_>>>()?
    } else {
        let alone = sections
            .iter()
            .map(|section| profile_rings(shape(section)?, budget, tolerance))
            .collect::<GeomResult<Vec<_>>>()?;
        // Different curved profiles flatten together where they pair.
        let profiles = sections.iter().map(shape).collect::<GeomResult<Vec<_>>>()?;
        let one = sections.iter().all(|s| {
            s.profile == sections[0].profile
                || graph.get(s.profile) == graph.get(sections[0].profile)
        });
        let mut curved = false;
        for profile in &profiles {
            curved |=
                profile_deviation(profile, budget, tolerance)? != ProfileDeviation::Bounded(0.0);
        }
        if !one && !curved && profiles.iter().any(|p| mirrors(p) != mirrors(profiles[0])) {
            return Err(GeomError::InvalidInput(
                "station-placed spine sections: a mirrored profile against an unmirrored one \
                 reverses its ring, so vertices matched by index lie on opposite sides; tag \
                 the sections or mirror every one"
                    .into(),
            ));
        }
        let together = if one || !curved {
            None
        } else {
            paired_profile_rings(&profiles, budget, tolerance)?
        };
        match together {
            Some(together) => {
                paired = Some(together.deviation);
                together.rings
            }
            None => alone,
        }
    };
    if rings.iter().any(|ring| !same_structure(ring, &rings[0])) {
        return Err(GeomError::InvalidInput(
            "station-placed spine sections must share their ring structure: vertices are \
             matched by ring and index"
                .into(),
        ));
    }
    Ok((rings, tagged, paired))
}

/// Whether a profile's placement chain mirrors it (an odd number of
/// transforms of negative determinant), which reverses its flattened ring.
fn mirrors(profile: &Profile) -> bool {
    match profile {
        Profile::Derived { basis, transform } => {
            mirrors(basis) != (transform.matrix2.determinant() < 0.0)
        }
        _ => false,
    }
}

/// A spine's stations' distances, increasing as given and snapped by
/// their windows (#301), with the side each names.
pub(super) fn spine_distances(
    basis: &Basis<'_>,
    sections: &[SectionAtStation],
) -> GeomResult<(Vec<Scalar>, RunSides)> {
    if sections
        .windows(2)
        .any(|pair| pair[1].station.distance <= pair[0].station.distance)
    {
        return Err(GeomError::InvalidInput(
            "station-placed spine distances must increase strictly".into(),
        ));
    }
    snapped_sections(basis, sections)
}

/// Why sections with different curved profiles that do not pair segment for
/// segment are unbounded (#247, #361).
const CURVED_TAPER: &str =
    "stationed sections: different curved profiles at the stations that do not pair segment \
     for segment (another segment family, a polyline segment, a different segment structure) \
     have no exact vertex correspondence between them";

/// The profile's share of a spine's bound (#247): `0` for straight-edged
/// sections (their rings are the exact profiles, a tagged section's
/// always), the worst flattening bound where every section is one curved
/// profile (the interpolation between a profile and itself is that
/// profile, placed rigidly), the `paired` bound where different curved
/// profiles were flattened together (#361), else the reason it is
/// unbounded.
fn profile_bound(
    graph: &GeometryGraph,
    sections: &[SectionAtStation],
    tagged: bool,
    paired: Option<Scalar>,
    budget: Scalar,
    tolerance: Tolerance,
) -> GeomResult<Result<Scalar, &'static str>> {
    if tagged {
        return Ok(Ok(0.0));
    }
    // Different curved profiles flattened together (#361).
    if let Some(bound) = paired {
        return Ok(Ok(bound));
    }
    let mut worst: Scalar = 0.0;
    for section in sections {
        let Some(GeometryNode::Profile(shape)) = graph.get(section.profile) else {
            return Ok(Err(CURVED_TAPER));
        };
        match profile_deviation(shape, budget, tolerance)? {
            ProfileDeviation::Bounded(d) => worst = worst.max(d),
            ProfileDeviation::Unbounded(reason) => return Ok(Err(reason)),
            _ => return Ok(Err("profile deviation")),
        }
    }
    let first = graph.get(sections[0].profile);
    let one = sections
        .iter()
        .all(|s| s.profile == sections[0].profile || graph.get(s.profile) == first);
    Ok(if worst == 0.0 || one {
        Ok(worst)
    } else {
        Err(CURVED_TAPER)
    })
}

/// Whether a sampled cell is fine enough (#247): its certified bound within
/// `budget`, or any cell where the run is not bounded (the sampling test
/// alone decides there). A cell beside a mitre is split while its bound is
/// past the budget unless its floor is (#335: the gap no splitting removes),
/// and while it is unbounded for a reason a split can remove.
fn within(
    law: &bound::SectionLaw<'_, '_>,
    bounded: bool,
    budget: Scalar,
    lo: Scalar,
    hi: Scalar,
    at_lo: &[Point3],
    at_hi: &[Point3],
) -> GeomResult<bool> {
    if !bounded {
        return Ok(true);
    }
    Ok(match law.cell(lo, hi, at_lo, at_hi)? {
        // Past the budget only if splitting can help: it cannot remove the
        // floor.
        Ok(cell) => cell.value <= budget || cell.floor > budget,
        Err(reason) => !bound::refinable(reason),
    })
}

/// A run's deviation (#247): `fixed` (the profile's share) plus the worst
/// certified bound over the meshed cells between consecutive `samples`,
/// whose placed points are `rows`; unbounded by the first reason met: the
/// profile's, a fold that cannot be excluded (#361), then a cell's.
fn settle(
    law: &bound::SectionLaw<'_, '_>,
    fixed: Result<Scalar, &'static str>,
    fold: Result<(), &'static str>,
    samples: &[Scalar],
    rows: &[Vec<Point3>],
) -> GeomResult<DeviationBound> {
    let mut worst = match fixed {
        Ok(value) => value,
        Err(reason) => return Ok(DeviationBound::Unbounded(reason)),
    };
    if let Err(reason) = fold {
        return Ok(DeviationBound::Unbounded(reason));
    }
    let mut cells: Scalar = 0.0;
    for (pair, points) in samples.windows(2).zip(rows.windows(2)) {
        match law.cell(pair[0], pair[1], &points[0], &points[1])? {
            Ok(cell) => cells = cells.max(cell.value),
            Err(reason) => return Ok(DeviationBound::Unbounded(reason)),
        }
    }
    worst += cells;
    Ok(DeviationBound::Certified(worst))
}

/// Why a tagged closed section cannot be matched (#246).
fn tag_mismatch(detail: &str) -> GeomError {
    GeomError::InvalidInput(format!("station-placed spine tags: {detail}"))
}

/// A tagged closed section's rings, wound outer counter-clockwise and holes
/// clockwise, each with its tags in ring order. The tags name the contour
/// vertices, the outer ring's then each hole's, in authored order.
fn tagged_rings(
    profile: &Profile,
    tags: &[String],
    tolerance: Tolerance,
) -> GeomResult<(Rings, Vec<Vec<String>>)> {
    let mut rings = polygon_rings(profile, tolerance)?;
    let count: usize = rings.iter().map(Vec::len).sum();
    if count != tags.len() {
        return Err(tag_mismatch(&format!(
            "a section has {} tags for {count} contour vertices",
            tags.len()
        )));
    }
    let mut names = tags.iter();
    let mut ring_tags = Vec::with_capacity(rings.len());
    for (k, ring) in rings.iter_mut().enumerate() {
        let mut ring_names: Vec<String> = names.by_ref().take(ring.len()).cloned().collect();
        let area = axiolid_reference::signed_area2(ring);
        if area == 0.0 || !area.is_finite() {
            return Err(GeomError::Degenerate(
                "a tagged spine section has a ring without area".into(),
            ));
        }
        // The outer ring counter-clockwise, holes clockwise, as
        // `profile_rings` winds them; the tags turn with their vertices.
        if (area > 0.0) != (k == 0) {
            ring.reverse();
            ring_names.reverse();
        }
        ring_tags.push(ring_names);
    }
    let outer = rings.remove(0);
    Ok((
        Rings {
            outer,
            holes: rings,
        },
        ring_tags,
    ))
}

/// The vertex rings of a polygonal profile, outer first, in authored order.
fn polygon_rings(profile: &Profile, tolerance: Tolerance) -> GeomResult<Vec<Vec<Point2>>> {
    match profile {
        Profile::Contour(contour) => std::iter::once(&contour.outer)
            .chain(&contour.holes)
            .map(|ring| polygon_vertices(ring, tolerance))
            .collect(),
        Profile::Derived { basis, transform } => {
            let mut rings = polygon_rings(basis, tolerance)?;
            for point in rings.iter_mut().flatten() {
                *point = transform.transform_point2(*point);
            }
            Ok(rings)
        }
        _ => Err(GeomError::UnsupportedInput {
            backend: crate::BACKEND_ID,
            operation: Operation::ProfileTriangulation,
            input: "a tagged spine section whose profile is not a contour: tags name contour \
                    vertices",
        }),
    }
}

/// A closed contour's vertices: each straight segment's points in the
/// contour's sense, coincident neighbours merged, the closing repeat
/// dropped.
fn polygon_vertices(contour: &Contour, tolerance: Tolerance) -> GeomResult<Vec<Point2>> {
    let linear = tolerance.linear();
    let near = |a: Point2, b: Point2| (a.x - b.x).abs() <= linear && (a.y - b.y).abs() <= linear;
    let mut out: Vec<Point2> = Vec::new();
    for segment in &contour.segments {
        if !matches!(segment.curve, Curve2::Line(_) | Curve2::Polyline(_)) {
            return Err(GeomError::UnsupportedInput {
                backend: crate::BACKEND_ID,
                operation: Operation::ProfileTriangulation,
                input: "a tagged spine section with a curved contour segment: tags name the \
                        vertices of straight segments",
            });
        }
        // A line or a polyline flattens to its own vertices whatever the
        // chord budget.
        let mut points =
            axiolid_reference::curve::flatten2(&segment.curve, segment.domain, 1.0, 16)?;
        if !segment.same_sense {
            points.reverse();
        }
        for point in points {
            if !out.last().is_some_and(|last| near(*last, point)) {
                out.push(point);
            }
        }
    }
    while out.len() > 1 && near(out[0], out[out.len() - 1]) {
        out.pop();
    }
    if out.len() < 3 {
        return Err(GeomError::Degenerate(format!(
            "a tagged spine section's contour has {} vertices, need at least 3",
            out.len()
        )));
    }
    Ok(out)
}

/// `rings` re-ordered so that ring `r`, vertex `m` carries the tag
/// `first[r][m]`: the first section's ring structure, matched by tag.
fn match_rings(first: &[Vec<String>], rings: &Rings, tags: &[Vec<String>]) -> GeomResult<Rings> {
    let index: std::collections::HashMap<&str, (usize, usize)> = tags
        .iter()
        .enumerate()
        .flat_map(|(r, ring)| {
            ring.iter()
                .enumerate()
                .map(move |(m, tag)| (tag.as_str(), (r, m)))
        })
        .collect();
    let points = |r: usize| {
        if r == 0 {
            &rings.outer
        } else {
            &rings.holes[r - 1]
        }
    };
    if tags.len() != first.len() {
        return Err(tag_mismatch("the sections have different numbers of rings"));
    }
    let mut matched: Vec<Vec<Point2>> = Vec::with_capacity(first.len());
    for (r, want) in first.iter().enumerate() {
        let Some(&(found, start)) = want.first().and_then(|tag| index.get(tag.as_str())) else {
            return Err(tag_mismatch(
                "a section lacks a tag the first section carries",
            ));
        };
        let have = &tags[found];
        let len = want.len();
        let cyclic = have.len() == len && (0..len).all(|m| have[(start + m) % len] == want[m]);
        if (r == 0) != (found == 0) || !cyclic {
            return Err(tag_mismatch(
                "the tags must map each ring of the first section onto one ring of every \
                 other, the outer onto the outer, in the same cyclic order",
            ));
        }
        let ring = points(found);
        matched.push((0..len).map(|m| ring[(start + m) % len]).collect());
    }
    let outer = matched.remove(0);
    Ok(Rings {
        outer,
        holes: matched,
    })
}

/// The open polyline of a sectioned surface's section, checked against
/// its tags.
fn open_section(graph: &GeometryGraph, section: &SectionAtStation) -> GeomResult<Vec<Point2>> {
    let path = match graph.get(section.profile) {
        Some(GeometryNode::OpenProfile(profile)) => profile.path,
        _ => {
            return Err(GeomError::InvalidInput(format!(
                "sectioned surface section {:?} is not an OpenProfile node",
                section.profile
            )))
        }
    };
    let points = match graph.get(path) {
        Some(GeometryNode::Curve2(Curve2::Polyline(polyline))) if !polyline.closed => {
            polyline.points.clone()
        }
        _ => {
            return Err(GeomError::UnsupportedInput {
                backend: crate::BACKEND_ID,
                operation: Operation::CurveEvaluation,
                input: "a sectioned surface section that is not an open polyline: its tags \
                        name polyline vertices",
            })
        }
    };
    if !section.tags.is_empty() && section.tags.len() != points.len() {
        return Err(GeomError::InvalidInput(format!(
            "a sectioned surface section has {} tags for {} vertices",
            section.tags.len(),
            points.len()
        )));
    }
    Ok(points)
}

/// Mesh a [`SurfaceRelation::SectionedSurface`](axiolid_model::SurfaceRelation::SectionedSurface)
/// as an open sheet, with its deviation (#247): the worst cell's certified
/// bound ([`bound`]; an open section is a polyline, its own exact
/// section), or the reason it is unbounded. Sections whose planes fold are
/// no sheet (#407): refused as a spine is, with no flattening margin.
///
/// # Errors
///
/// A fold, or a touch within rounding, is `InvalidInput`; the bisection
/// budget fails by name with `BudgetExceeded`.
pub(crate) fn sectioned_surface(
    graph: &GeometryGraph,
    directrix: NodeId,
    sections: &[SectionAtStation],
    frame: StationFrame,
    options: &ExecutionOptions,
) -> GeomResult<(TriMesh, DeviationBound)> {
    if sections.len() < 2 {
        return Err(GeomError::InvalidInput(
            "a sectioned surface needs at least two sections".into(),
        ));
    }
    let basis = Basis::of(graph, directrix)?;
    let mut polylines = sections
        .iter()
        .map(|section| open_section(graph, section))
        .collect::<GeomResult<Vec<_>>>()?;
    let count = polylines[0].len();
    if count < 2 || polylines.iter().any(|points| points.len() != count) {
        return Err(GeomError::InvalidInput(
            "sectioned surface sections must have one vertex per tag, at least two, and the \
             same count"
                .into(),
        ));
    }
    // Joined by tag: a section whose tags run backwards is joined reversed.
    let first = &sections[0].tags;
    for (section, points) in sections.iter().zip(&mut polylines) {
        if section.tags == *first {
            continue;
        }
        if section.tags.iter().eq(first.iter().rev()) {
            points.reverse();
        } else {
            return Err(GeomError::InvalidInput(
                "sectioned surface sections carry inconsistent tags: every section must carry \
                 the first section's tags in its order or in reverse, or none"
                    .into(),
            ));
        }
    }
    let distances: Vec<Scalar> = sections.iter().map(|s| s.station.distance).collect();
    if distances.windows(2).any(|pair| pair[1] <= pair[0]) {
        return Err(GeomError::InvalidInput(
            "sectioned surface distances must increase strictly".into(),
        ));
    }
    let (distances, sides) = snapped_sections(&basis, sections)?;
    let offsets: Vec<StationOffsets> = sections.iter().map(|s| s.station.offsets).collect();
    let (run, knots) = Run::new(
        basis,
        frame,
        distances.clone(),
        sides,
        (&distances, &offsets),
    )?;
    let placed = |s: Scalar, reading: Reading| -> GeomResult<Option<Vec<Point3>>> {
        let (i, u) = interval(&distances, s);
        let offsets = lerp_offsets(
            &sections[i].station.offsets,
            &sections[i + 1].station.offsets,
            u,
        );
        let at = run.at(
            s,
            reading,
            &sections[i].orientation,
            &sections[i + 1].orientation,
            u,
        )?;
        Ok(polylines[i]
            .iter()
            .zip(&polylines[i + 1])
            .map(|(p, q)| at.place(&offsets, Point2::new(lerp(p.x, q.x, u), lerp(p.y, q.y, u))))
            .collect())
    };
    let chord = crate::compiler::chord_error(options);
    let edges: Vec<(usize, usize)> = (0..count - 1).map(|k| (k, k + 1)).collect();
    let law = bound::SectionLaw::new(
        &run,
        &distances,
        sections.iter().map(|s| s.station.offsets).collect(),
        sections.iter().map(|s| s.orientation).collect(),
        polylines.clone(),
        &edges,
        chord,
    )?;
    // Sections whose planes fold are no sheet either (#407): refused where
    // the planes are certified to stop advancing; an open section is its
    // own exact polyline, so no flattening margin.
    let fold = law.fold(0.0)?;
    let samples = sample_run(&knots, chord, &edges, placed, |lo, hi, at_lo, at_hi| {
        within(&law, fold.is_ok(), chord, lo, hi, at_lo, at_hi)
    })?;
    let mut positions = Vec::with_capacity(samples.len() * count);
    let mut rows = Vec::with_capacity(samples.len());
    for s in &samples {
        let row = placed(*s, Reading::Placed)?.ok_or_else(cut_by_mitre)?;
        positions.extend(row.iter().copied());
        rows.push(row);
    }
    let bound = settle(&law, Ok(0.0), fold, &samples, &rows)?;
    let mut indices = Vec::with_capacity((samples.len() - 1) * (count - 1) * 6);
    for row in 0..samples.len() - 1 {
        let a = (row * count) as u32;
        let b = ((row + 1) * count) as u32;
        for k in 0..count as u32 - 1 {
            indices.extend([a + k, a + k + 1, b + k + 1, a + k, b + k + 1, b + k]);
        }
    }
    let mesh = TriMesh::new(positions, indices);
    reject_degenerate(&mesh, options.tolerance())?;
    meeting::refuse_meeting(&mesh, count, &samples)?;
    Ok((mesh, bound))
}

/// Refuse a sheet with a collapsed triangle: two sections that place a
/// tag at one point would leave a sliver no consumer can orient.
fn reject_degenerate(mesh: &TriMesh, tolerance: Tolerance) -> GeomResult<()> {
    let floor = tolerance.linear() * tolerance.linear();
    for triangle in mesh.indices.as_chunks::<3>().0 {
        let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[triangle[k] as usize]);
        if (b - a).cross(c - a).length() <= floor {
            return Err(GeomError::Degenerate(
                "a sectioned surface has a collapsed triangle between two sections".into(),
            ));
        }
    }
    Ok(())
}
