//! Which within-tolerance decisions a boolean took (#236).
//!
//! Every decision the crate docs list under "decisions within tolerance"
//! goes through one of the helpers here, which either settles it without
//! the tolerance or records it in the report of the boolean that is
//! running:
//!
//! - **Support decisions** ([`support`]) are about the operands' own
//!   surfaces: two supports are one, a plane is parallel or perpendicular to
//!   a cylinder's axis or touches it. An exact predicate on the operands'
//!   numbers (`axiolid-exact`, see `crate::predicate`) settles the exactly
//!   coincident, parallel and perpendicular cases; only a reading the exact
//!   predicate does not confirm is recorded.
//! - **Point decisions** ([`near`], [`near_angle`]) are about constructed
//!   points and curves: a cut on an edge, cuts or vertices read as one, a
//!   section running along an edge. Those values are rounded `f64`
//!   evaluations of exact curves, so a residue up to the rounding floor
//!   ([`rounding`]: `2^-40` of the operands' extent, about `4000` units in
//!   the last place) is the rounding of one exact point, not a decision; a
//!   residue above it and within the caller's tolerance is recorded.
//!
//! The report lives in a per-thread session opened by the public entry
//! points ([`crate::boolean_with_report`], [`crate::boolean`],
//! [`crate::section_edges`], [`crate::split_face`]) with the caller's
//! tolerance; an entry point called inside another's session joins it.
//! Nothing is shared across threads and nothing outlives the call.
//!
//! **Nothing is read at a zero tolerance (#251).** A support reading the
//! exact predicate rejects moves or turns the operands by a positive
//! amount, however small its `f64` measure: one whose measure rounds to
//! exactly `0` is not exact. So a tolerance with a zero part takes no such
//! reading ([`support`]): at [`Tolerance::ZERO`] the exact answer stands
//! and the general closed form decides. The session enforces the contract
//! too: a decision recorded at [`Tolerance::ZERO`], or beyond the caller's
//! tolerance, is a bug -- a debug assertion -- and in a release build the
//! entry point refuses it ([`BooleanError::ToleranceExceeded`]) rather than
//! return a result its report misdescribes.

use std::cell::RefCell;

use axiolid_brep::ExactBRep;
use axiolid_core::{Scalar, Tolerance};
use axiolid_surface::Surface;

use crate::BooleanError;

/// What a within-tolerance decision read (#236).
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ToleranceDecisionKind {
    /// Two faces' supports read as one surface: normals or axes within the
    /// angular tolerance, offsets within the linear one.
    CoincidentSupports,
    /// Two surfaces read as touching, not crossing, where their normals
    /// agree within the angular tolerance.
    Contact,
    /// A point read as lying on an edge, a curve, a pole or a surface.
    IncidentPoint,
    /// A section read as running along a boundary edge.
    SectionAlongEdge,
    /// A section touching the surface next to an edge, cut where it meets
    /// the edge itself.
    TangentCrossing,
    /// Cuts on a curve, a boundary split and the piece's end, or two
    /// evaluations of a vertex, read as one point.
    MergedPoints,
    /// A section read as an iso-parameter curve of a face (a meridian, a
    /// latitude, a ruling or a circle about an axis).
    IsoCurve,
    /// A plane read as parallel to a cylinder's axis.
    PlaneParallelToAxis,
    /// A plane read as perpendicular to a cylinder's axis.
    PlanePerpendicularToAxis,
    /// A plane read as touching a cylinder along a ruling.
    PlaneTouchesCylinder,
    /// A revolution's axis read as lying in its profile's plane, or a vertex of
    /// the profile as lying on it (#465).
    RevolutionAxis,
    /// Two cylinders read as of one radius and with axes that cross, so that they
    /// meet in two ellipses.
    CrossingCylinders,
}

/// The worst reading of one kind a boolean made within tolerance.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ToleranceDecision {
    /// What was read.
    pub kind: ToleranceDecisionKind,
    /// The largest distance a feature was moved by a reading of this kind,
    /// in the operands' length unit (zero for a purely angular reading).
    pub linear: Scalar,
    /// The largest angle a direction was turned by a reading of this kind,
    /// in radians (zero for a purely linear reading).
    pub angular: Scalar,
}

/// The within-tolerance decisions one boolean took (#236).
///
/// Empty means no such decision fired: the result is the exact boolean of
/// the operands as given, its new vertices and curves evaluated in `f64`
/// (see the crate docs). Otherwise it is the exact boolean of operands
/// moved by at most [`Self::linear`] and turned by at most
/// [`Self::angular`], both within the caller's tolerance.
///
/// Either way, constructed points closer than [`ROUNDING_FACTOR`] times
/// [`Self::extent`], or than a finer tolerance (#461), were read as one point
/// without a decision, and are not reported (#244); [`Self::rounding_floor`]
/// covers that residue and the move of an unrecorded angular one.
///
/// A boolean the caller's tolerance left refused is cut again at
/// [`FINER_FACTOR`] times it (#332); its readings then lie within that
/// finer tolerance, and [`Self::finer`] says so.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BooleanReport {
    decisions: Vec<ToleranceDecision>,
    /// The operands' extent the rounding floor was scaled from (#244).
    extent: Scalar,
    /// The linear rounding floor that applied ([`floor`], #461).
    rounding: Scalar,
    /// Whether the boolean was cut at the finer tolerance (#332).
    finer: bool,
}

impl BooleanReport {
    /// The report of one reading taken outside a boolean, by what built an
    /// operand: nothing read when both magnitudes are zero.
    #[must_use]
    pub fn of_reading(kind: ToleranceDecisionKind, linear: Scalar, angular: Scalar) -> Self {
        let mut report = Self::default();
        if linear > 0.0 || angular > 0.0 {
            report.add(kind, linear, angular);
        }
        report
    }

    /// One entry per kind of reading that fired, in [`ToleranceDecisionKind`]
    /// order, each with its worst magnitude.
    #[must_use]
    pub fn decisions(&self) -> &[ToleranceDecision] {
        &self.decisions
    }

    /// Whether no within-tolerance decision fired: the result is the exact
    /// boolean of the operands as given.
    #[must_use]
    pub fn is_exact(&self) -> bool {
        self.decisions.is_empty()
    }

    /// The largest distance any reading moved a feature (zero when exact).
    #[must_use]
    pub fn linear(&self) -> Scalar {
        self.decisions
            .iter()
            .map(|d| d.linear)
            .fold(0.0, Scalar::max)
    }

    /// The largest angle any reading turned a direction (zero when exact).
    #[must_use]
    pub fn angular(&self) -> Scalar {
        self.decisions
            .iter()
            .map(|d| d.angular)
            .fold(0.0, Scalar::max)
    }

    /// Whether a reading of `kind` fired.
    #[must_use]
    pub fn contains(&self, kind: ToleranceDecisionKind) -> bool {
        self.decisions.iter().any(|d| d.kind == kind)
    }

    /// The absolute rounding floor that applied to this result (#244), in
    /// the operands' length unit: the linear floor, plus what an angular
    /// residue of [`ROUNDING_FACTOR`] (radians, read without a decision)
    /// moves a point of the operands by, at most `2 sqrt(3)` times
    /// [`Self::extent`] (a turn about any point of the operands' box).
    ///
    /// The linear floor is [`ROUNDING_FACTOR`] times [`Self::extent`]. Where
    /// that is wider than the tolerance the boolean was cut at, it is that
    /// tolerance, but never less than the coordinates themselves round to, 64
    /// units in the last place of the extent (#461).
    ///
    /// A residue between constructed points (cuts, vertices, a point on an
    /// edge) up to the linear floor was read as one
    /// exact point evaluated twice, without the tolerance, and is in no
    /// [`ToleranceDecision`]; only a larger one is a decision within
    /// tolerance. This floor is the widening that covers those unrecorded
    /// linear and angular residues, not the threshold between them and a
    /// decision: a residue below it may still be a reported decision. So a
    /// consumer widening
    /// distances on the result widens them by this floor too, even when
    /// [`Self::is_exact`] holds. Zero when no general boolean produced the
    /// report (the default report).
    #[must_use]
    pub fn rounding_floor(&self) -> Scalar {
        self.rounding + ROUNDING_FACTOR * self.extent * 2.0 * 3.0_f64.sqrt()
    }

    /// The extent [`Self::rounding_floor`] is scaled from (#244): the
    /// largest coordinate magnitude of the operands as given to the
    /// boolean, the larger of the two operands' readings, each the largest
    /// of
    ///
    /// - `max(|x|, |y|, |z|)` over every topology vertex, and
    /// - per plane, cylinder, elliptical cylinder, cone, sphere or torus
    ///   surface, `max(|x|, |y|, |z|)` of its frame origin plus its size:
    ///   zero for a plane, `|radius|` for a cylinder, a cone (its radius at
    ///   the frame origin) or a sphere, the larger semi-axis for an
    ///   elliptical cylinder, `|major + minor|` for a torus; other surface
    ///   families add nothing beyond their vertices.
    ///
    /// Coordinates are read about the operands' own origin, so the extent
    /// grows with their distance from it. An operand whose reading is not
    /// finite counts as zero. After [`Self::merged`], the largest extent of the merged
    /// reports.
    #[must_use]
    pub fn extent(&self) -> Scalar {
        self.extent
    }

    /// This report and `other` together: what a chain of booleans read
    /// (each kind once, with the worst magnitude of either).
    ///
    /// The merged linear floor and [`Self::extent`] are each the larger of
    /// the two, sound for every boolean of
    /// the chain: each one's floor is at most it. A rigid placement of a
    /// result leaves distances between its points unchanged, so a report
    /// carried through one keeps its floor as is (#244).
    ///
    /// The merged report is [`Self::finer`] when either is.
    #[must_use]
    pub fn merged(mut self, other: &BooleanReport) -> BooleanReport {
        for d in &other.decisions {
            self.add(d.kind, d.linear, d.angular);
        }
        self.extent = self.extent.max(other.extent);
        self.rounding = self.rounding.max(other.rounding);
        self.finer |= other.finer;
        self
    }

    /// Whether the boolean was cut at [`FINER_FACTOR`] times the caller's
    /// tolerance, its readings at the caller's own having left it refused
    /// (#332): features of the operands closer than the caller's tolerance
    /// but further apart than the finer one were then decided by the exact
    /// predicates, and every reading in [`Self::decisions`] lies within
    /// the finer tolerance. After [`Self::merged`], whether any boolean of
    /// the chain was.
    #[must_use]
    pub fn finer(&self) -> bool {
        self.finer
    }

    fn add(&mut self, kind: ToleranceDecisionKind, linear: Scalar, angular: Scalar) {
        match self.decisions.binary_search_by(|d| d.kind.cmp(&kind)) {
            Ok(i) => {
                let d = &mut self.decisions[i];
                d.linear = d.linear.max(linear);
                d.angular = d.angular.max(angular);
            }
            Err(i) => self.decisions.insert(
                i,
                ToleranceDecision {
                    kind,
                    linear,
                    angular,
                },
            ),
        }
    }
}

/// The rounding floor relative to the operands' extent: `2^-40` (#236,
/// #244).
///
/// The absolute linear floor of a boolean is this factor times the
/// operands' extent, or a tolerance finer than that (#461);
/// [`BooleanReport::rounding_floor`] returns it, with
/// what the angular floor adds, and [`BooleanReport::extent`] defines the
/// extent. Angular residues have a floor of this factor itself, in
/// radians, unscaled.
pub const ROUNDING_FACTOR: Scalar = 1.0 / 1_099_511_627_776.0;

/// The ratio of the tolerance a refused boolean is cut again at to the
/// caller's (#332): `2^-10`, about a micrometre under a millimetre.
///
/// Readings within the caller's tolerance make features closer than it one
/// (#228); two such features further apart than rounding (the sides of two
/// abutting openings a few micrometres to just under a millimetre apart,
/// a box tangent to a curved face) can leave no reading that every face
/// pair agrees with, and the boolean is refused. At this fraction of the
/// tolerance such features are apart, decided by the exact predicates,
/// while the readings still cover what they exist for: the rounding of
/// separately placed operands, orders of magnitude below it.
/// [`BooleanReport::finer`] says when a result was cut so.
pub const FINER_FACTOR: Scalar = 1.0 / 1024.0;

/// The relative rounding floor ([`ROUNDING_FACTOR`]).
pub(crate) const ROUNDING: Scalar = ROUNDING_FACTOR;

/// The least the relative rounding floor narrows to: `2^-46`, 64 units in the
/// last place.
const LEAST_ROUNDING: Scalar = 1.0 / 70_368_744_177_664.0;

struct Session {
    /// The tolerance of this cut, the caller's or a retry's finer one: every
    /// recorded decision lies within it, at [`Tolerance::ZERO`] none may be
    /// recorded (#251), and the exit check bounds a vertex by it (#461).
    tolerance: Tolerance,
    /// Whether a decision the tolerance does not admit was asked for: the
    /// entry point refuses ([`BooleanError::ToleranceExceeded`]).
    exceeded: bool,
    /// The operands' extent ([`BooleanReport::extent`]).
    extent: Scalar,
    /// The linear rounding floor of this cut ([`floor`]).
    rounding: Scalar,
    report: BooleanReport,
    /// Whether a cut near an imprinted edge's end merges into it within the
    /// caller's tolerance (`true`), or only within the rounding floor: the
    /// retry of a boolean the wider merge left refused (#291).
    ends_within_tolerance: bool,
    /// Whether such a merge above the rounding floor was made.
    merged_an_end: bool,
    /// Whether the session was started over at the finer tolerance (#332).
    finer: bool,
    /// Whether an imprinted line edge short of the other face's boundary
    /// by less than the tolerance is extended to it (#409).
    extends_ends: bool,
    /// Whether a vertex off its curve by more than the rounding floor is
    /// recorded as read to lie on it (#528), and a section end that meets
    /// nothing joined to the nearest vertex (#529): the last retry.
    reads_what_is_refused: bool,
}

thread_local! {
    static SESSION: RefCell<Option<Session>> = const { RefCell::new(None) };
}

/// The open session of one entry point; dropping it closes the session.
pub(crate) struct Guard {
    owner: bool,
}

impl Guard {
    /// The report of the session, closing it. A guard that joined an outer
    /// session returns an empty report: the outer one holds the decisions.
    ///
    /// # Errors
    ///
    /// [`BooleanError::ToleranceExceeded`] when a decision the caller's
    /// tolerance does not admit was asked for (see [`record`]).
    pub(crate) fn finish(self) -> Result<BooleanReport, BooleanError> {
        if !self.owner {
            return Ok(BooleanReport::default());
        }
        SESSION
            .with(|s| {
                s.borrow_mut().as_mut().map(|s| {
                    if s.exceeded {
                        return Err(BooleanError::ToleranceExceeded);
                    }
                    Ok(BooleanReport {
                        extent: s.extent,
                        rounding: s.rounding,
                        finer: s.finer,
                        ..std::mem::take(&mut s.report)
                    })
                })
            })
            .unwrap_or_else(|| Ok(BooleanReport::default()))
    }
}

impl Drop for Guard {
    fn drop(&mut self) {
        if self.owner {
            SESSION.with(|s| *s.borrow_mut() = None);
        }
    }
}

impl Guard {
    /// Whether this guard's own session merged a cut into an imprinted
    /// edge's end above the rounding floor, so that a refusal may be the
    /// merge's ([`imprint_end_tolerance`]); `false` for a joined session.
    pub(crate) fn merged_an_end(&self) -> bool {
        self.owner && SESSION.with(|s| s.borrow().as_ref().is_some_and(|s| s.merged_an_end))
    }

    /// Whether this guard owns its session, so that it can be restarted.
    pub(crate) fn owns(&self) -> bool {
        self.owner
    }

    /// Whether a decision the caller's tolerance does not admit was asked
    /// for in this guard's own session ([`Guard::finish`] would refuse).
    pub(crate) fn exceeded(&self) -> bool {
        self.owner && SESSION.with(|s| s.borrow().as_ref().is_some_and(|s| s.exceeded))
    }

    /// Start this guard's own session over as it was opened, at the
    /// caller's `tolerance`: no decision, no retry flag (#418, the cut of
    /// operands as given after a recentred cut was refused). `false` for a
    /// joined session.
    pub(crate) fn restart(&self, tolerance: Tolerance) -> bool {
        if !self.owner {
            return false;
        }
        SESSION.with(|s| {
            if let Some(s) = s.borrow_mut().as_mut() {
                s.tolerance = tolerance;
                s.rounding = floor(s.extent, tolerance);
                s.report = BooleanReport::default();
                s.exceeded = false;
                s.ends_within_tolerance = true;
                s.merged_an_end = false;
                s.finer = false;
                s.extends_ends = false;
                s.reads_what_is_refused = false;
            }
        });
        true
    }

    /// Start this guard's own session over as it was opened, but that a
    /// vertex off its curve within the caller's `tolerance` is recorded as
    /// read to lie on it (#528), and a section end that meets nothing as the
    /// nearest vertex (#529). `false` for a joined session, and at a
    /// tolerance within the rounding floor.
    pub(crate) fn retry_reading_what_is_refused(&self, tolerance: Tolerance) -> bool {
        if tolerance.linear() <= rounding() || !self.restart(tolerance) {
            return false;
        }
        SESSION.with(|s| {
            if let Some(s) = s.borrow_mut().as_mut() {
                s.reads_what_is_refused = true;
            }
        });
        true
    }

    /// Start this guard's own session over at `tolerance`, its decisions
    /// dropped and imprinted edges' ends merged within it again: the retry
    /// of a boolean at a finer tolerance (#332). `false` for a joined
    /// session, which cannot be retried.
    pub(crate) fn retry_at(&self, tolerance: Tolerance) -> bool {
        if !self.owner {
            return false;
        }
        SESSION.with(|s| {
            if let Some(s) = s.borrow_mut().as_mut() {
                s.tolerance = tolerance;
                s.rounding = floor(s.extent, tolerance);
                s.report = BooleanReport::default();
                s.exceeded = false;
                s.ends_within_tolerance = true;
                s.merged_an_end = false;
                s.finer = true;
            }
        });
        true
    }

    /// Start this guard's own session over at the caller's `tolerance`, its
    /// decisions dropped, with an imprinted line edge short of the other
    /// face's boundary extended to it (#409). `false` for a joined session.
    pub(crate) fn retry_extending(&self, tolerance: Tolerance) -> bool {
        if !self.owner {
            return false;
        }
        SESSION.with(|s| {
            if let Some(s) = s.borrow_mut().as_mut() {
                s.tolerance = tolerance;
                s.rounding = floor(s.extent, tolerance);
                s.report = BooleanReport::default();
                s.exceeded = false;
                s.ends_within_tolerance = true;
                s.merged_an_end = false;
                s.finer = false;
                s.extends_ends = true;
            }
        });
        true
    }

    /// Start this guard's own session over, its decisions dropped, with
    /// imprinted edges' ends merged only within the rounding floor (#291).
    pub(crate) fn retry_with_rounding_ends(&self) {
        if !self.owner {
            return;
        }
        SESSION.with(|s| {
            if let Some(s) = s.borrow_mut().as_mut() {
                s.report = BooleanReport::default();
                s.exceeded = false;
                s.ends_within_tolerance = false;
                s.merged_an_end = false;
            }
        });
    }
}

/// The tolerance within which a cut on an imprinted edge merges into the
/// edge's own end: the caller's, or [`Tolerance::ZERO`] (the rounding floor
/// only) on the retry of a boolean the wider merge left refused (#291).
pub(crate) fn imprint_end_tolerance(tolerance: Tolerance) -> Tolerance {
    let within = SESSION.with(|s| s.borrow().as_ref().is_none_or(|s| s.ends_within_tolerance));
    if within {
        tolerance
    } else {
        Tolerance::ZERO
    }
}

/// Whether an imprinted line edge short of the other face's boundary is
/// extended to it (#409).
pub(crate) fn extends_ends() -> bool {
    SESSION.with(|s| s.borrow().as_ref().is_some_and(|s| s.extends_ends))
}

/// Whether this is the last cut, which reads within the tolerance what every
/// other one refused: a vertex off its curve as on it (#528), a section end
/// that meets nothing as the nearest vertex (#529).
pub(crate) fn reads_what_is_refused() -> bool {
    SESSION.with(|s| s.borrow().as_ref().is_some_and(|s| s.reads_what_is_refused))
}

/// Note a merge into an imprinted edge's end above the rounding floor.
pub(crate) fn merged_an_end() {
    SESSION.with(|s| {
        if let Some(s) = s.borrow_mut().as_mut() {
            s.merged_an_end = true;
        }
    });
}

/// Open a session for the given operands at the caller's tolerance, or
/// join the one already open.
pub(crate) fn open(operands: &[&ExactBRep], tolerance: Tolerance) -> Guard {
    let owner = SESSION.with(|s| s.borrow().is_none());
    if owner {
        let extent = operands.iter().map(|b| extent(b)).fold(0.0, Scalar::max);
        SESSION.with(|s| {
            *s.borrow_mut() = Some(Session {
                tolerance,
                exceeded: false,
                extent,
                rounding: floor(extent, tolerance),
                report: BooleanReport::default(),
                ends_within_tolerance: true,
                merged_an_end: false,
                finer: false,
                extends_ends: false,
                reads_what_is_refused: false,
            });
        });
    }
    Guard { owner }
}

/// The linear rounding floor of operands of `extent` cut at `tolerance`: [`ROUNDING`] times the
/// extent, but no more than the tolerance where the coordinates are known better (#461).
///
/// The factor leaves room for thousands of units in the last place, which a construction hardly
/// ever loses. Where that room is wider than the tolerance asked for, two points the caller tells
/// apart would be one unrecorded, so it narrows to [`LEAST_ROUNDING`], what an evaluation does
/// lose. At a tolerance without a linear part nothing is read within it, and the room stays.
fn floor(extent: Scalar, tolerance: Tolerance) -> Scalar {
    let (room, needed) = (ROUNDING * extent, LEAST_ROUNDING * extent);
    if tolerance.linear() > 0.0 {
        room.min(tolerance.linear()).max(needed)
    } else {
        room
    }
}

/// The largest coordinate magnitude of a B-rep: its vertices, and each
/// surface's origin widened by its size.
fn extent(brep: &ExactBRep) -> Scalar {
    let mut out: Scalar = 0.0;
    for v in brep.topology().vertices() {
        out = out.max(v.position.abs().max_element());
    }
    for s in brep.surfaces() {
        let (origin, size) = match s {
            Surface::Plane(p) => (p.frame.origin, 0.0),
            Surface::Cylinder(c) => (c.frame.origin, c.radius),
            Surface::EllipticalCylinder(c) => (c.frame.origin, c.semi_axis_x.max(c.semi_axis_y)),
            Surface::Cone(c) => (c.frame.origin, c.radius.abs()),
            Surface::Sphere(c) => (c.frame.origin, c.radius),
            Surface::Torus(t) => (t.frame.origin, t.major_radius + t.minor_radius),
            _ => continue,
        };
        out = out.max(origin.abs().max_element() + size.abs());
    }
    if out.is_finite() {
        out
    } else {
        0.0
    }
}

/// The least the rounding floor of the open session can narrow to for a finer cut.
pub(crate) fn least_rounding() -> Scalar {
    SESSION.with(|s| {
        s.borrow()
            .as_ref()
            .map_or(0.0, |s| LEAST_ROUNDING * s.extent)
    })
}

/// The linear rounding floor of the open session (zero without one).
pub(crate) fn rounding() -> Scalar {
    SESSION.with(|s| s.borrow().as_ref().map_or(0.0, |s| s.rounding))
}

/// The tolerance the open session cuts at: the caller's, or the finer one of
/// the retry under way (`None` without a session).
pub(crate) fn cut_at() -> Option<Tolerance> {
    SESSION.with(|s| s.borrow().as_ref().map(|s| s.tolerance))
}

/// Whether no decision has been recorded in the open session so far (`true`
/// without one): the report so far is exact.
pub(crate) fn exact() -> bool {
    SESSION.with(|s| {
        s.borrow()
            .as_ref()
            .is_none_or(|s| s.report.decisions.is_empty())
    })
}

/// The tolerance with its parts raised to the rounding floor: for naming a
/// rounded point on the curve or surface it was evaluated from, which is
/// bookkeeping, not a decision.
pub(crate) fn floored(tolerance: Tolerance) -> Tolerance {
    Tolerance::new(
        tolerance.linear().max(rounding()),
        tolerance.angular().max(ROUNDING),
    )
    .unwrap_or(tolerance)
}

/// Record a within-tolerance reading in the open session.
///
/// A reading must lie within the session's tolerance, and at
/// [`Tolerance::ZERO`] there is none (#236, #251): the helpers below never
/// ask otherwise. A call that does is a bug -- a debug assertion -- and in
/// a release build marks the session, whose entry point then refuses
/// ([`Guard::finish`]) instead of returning a result the report
/// misdescribes.
pub(crate) fn record(kind: ToleranceDecisionKind, linear: Scalar, angular: Scalar) {
    SESSION.with(|s| {
        if let Some(s) = s.borrow_mut().as_mut() {
            let admitted = s.tolerance != Tolerance::ZERO
                && linear <= s.tolerance.linear()
                && angular <= s.tolerance.angular();
            // The crate's own unit tests take the release build's refusal.
            #[cfg(not(test))]
            debug_assert!(
                admitted,
                "{kind:?} ({linear}, {angular}) recorded at tolerance {:?} (#251)",
                s.tolerance
            );
            if admitted {
                s.report.add(kind, linear, angular);
            } else {
                s.exceeded = true;
            }
        }
    });
}

/// A point decision on a linear residue: within the rounding floor it is
/// one point, unrecorded; within the caller's tolerance it is recorded.
pub(crate) fn near(kind: ToleranceDecisionKind, residue: Scalar, tolerance: Tolerance) -> bool {
    let within = residue <= tolerance.linear().max(rounding());
    if !within {
        return false;
    }
    if residue > rounding() {
        record(kind, residue, 0.0);
    }
    true
}

/// A point decision on an angular residue, as [`near`].
pub(crate) fn near_angle(
    kind: ToleranceDecisionKind,
    residue: Scalar,
    tolerance: Tolerance,
) -> bool {
    let within = residue <= tolerance.angular().max(ROUNDING);
    if !within {
        return false;
    }
    if residue > ROUNDING {
        record(kind, 0.0, residue);
    }
    true
}

/// How a support decision came out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Reading {
    /// The exact predicate holds: no tolerance was used.
    Exact,
    /// Not exactly, but within the caller's tolerance: recorded.
    Within,
    /// Neither.
    Apart,
}

impl Reading {
    /// Exactly, or within tolerance.
    pub(crate) fn holds(self) -> bool {
        self != Reading::Apart
    }
}

/// A support decision: `linear` and `angular` are the `f64` measures of how
/// far the reading moves and turns the operands. Within the caller's
/// tolerance (or within rounding of zero), the exact predicate is asked:
/// confirmed, the reading is exact and unrecorded; otherwise it is taken
/// within tolerance and recorded, or refused beyond it.
///
/// A reading the exact predicate rejects moves or turns the operands by a
/// positive amount even when its `f64` measure is exactly `0` (a rotation's
/// rounding cancels in `f64`, not in the numbers given). A tolerance part of
/// zero admits no positive amount, so such a reading is refused there,
/// whatever its measure: at [`Tolerance::ZERO`] the exact answer stands
/// (#251).
pub(crate) fn support(
    kind: ToleranceDecisionKind,
    linear: Scalar,
    angular: Scalar,
    tolerance: Tolerance,
    exact: impl FnOnce() -> bool,
) -> Reading {
    let (eps, alpha) = (tolerance.linear(), tolerance.angular());
    if !(linear <= eps.max(rounding()) && angular <= alpha.max(ROUNDING)) {
        return Reading::Apart;
    }
    if exact() {
        return Reading::Exact;
    }
    if eps > 0.0 && alpha > 0.0 && linear <= eps && angular <= alpha {
        record(kind, linear, angular);
        return Reading::Within;
    }
    Reading::Apart
}

#[cfg(test)]
mod tests {
    use super::*;
    use ToleranceDecisionKind::*;

    #[test]
    fn a_report_keeps_each_kind_once_with_its_worst_magnitude() {
        let mut r = BooleanReport::default();
        assert!(r.is_exact());
        r.add(MergedPoints, 1e-9, 0.0);
        r.add(CoincidentSupports, 2e-9, 1e-12);
        r.add(MergedPoints, 3e-9, 0.0);
        assert_eq!(r.decisions().len(), 2);
        assert_eq!(r.decisions()[0].kind, CoincidentSupports);
        assert_eq!(r.linear(), 3e-9);
        assert_eq!(r.angular(), 1e-12);
        let merged = BooleanReport::default().merged(&r);
        assert_eq!(merged, r);
    }

    #[test]
    fn merged_reports_keep_the_larger_rounding_floor() {
        let small = BooleanReport {
            extent: 3.0,
            rounding: ROUNDING_FACTOR * 3.0,
            ..BooleanReport::default()
        };
        let large = BooleanReport {
            extent: 10.0,
            rounding: ROUNDING_FACTOR * 10.0,
            ..BooleanReport::default()
        };
        for merged in [small.clone().merged(&large), large.clone().merged(&small)] {
            assert_eq!(merged.extent(), 10.0);
            assert_eq!(
                merged.rounding_floor(),
                ROUNDING_FACTOR * 10.0 * (1.0 + 2.0 * 3.0_f64.sqrt())
            );
            assert!(merged.is_exact());
        }
        assert_eq!(BooleanReport::default().rounding_floor(), 0.0);
    }

    #[test]
    fn a_session_reports_the_floor_it_applied() {
        let guard = open(&[], Tolerance::ZERO);
        assert_eq!(rounding(), 0.0);
        let report = guard.finish().expect("nothing recorded");
        assert_eq!((report.extent(), report.rounding_floor()), (0.0, 0.0));
        assert_eq!(ROUNDING_FACTOR, (2.0 as Scalar).powi(-40));
    }

    #[test]
    fn a_session_is_bounded_by_the_tolerance_of_the_cut_under_way() {
        let tol = Tolerance::METRE;
        let guard = open(&[], tol);
        assert_eq!(cut_at(), Some(tol));
        let finer = Tolerance::new(tol.linear() / 1024.0, tol.angular()).expect("a tolerance");
        assert!(guard.retry_at(finer));
        assert_eq!(cut_at(), Some(finer));
        assert!(guard.retry_extending(tol));
        assert_eq!(cut_at(), Some(tol));
        assert!(guard.retry_at(finer) && guard.restart(tol));
        assert_eq!(cut_at(), Some(tol));
        drop(guard);
        assert_eq!(cut_at(), None);
    }

    #[test]
    fn the_floor_is_no_wider_than_the_tolerance_unless_the_coordinates_are() {
        let at = |linear: Scalar| Tolerance::new(linear, 1e-9).expect("a tolerance");
        // Wide enough apart, the floor is the factor's, as at a zero tolerance.
        assert_eq!(floor(100.0, at(1e-6)), ROUNDING_FACTOR * 100.0);
        assert_eq!(floor(100.0, Tolerance::ZERO), ROUNDING_FACTOR * 100.0);
        // At 5.6e6 the factor's is 5.1e-6, over the micrometre asked for.
        assert_eq!(floor(5.6e6, at(1e-6)), 1e-6);
        // And below 64 units in the last place no tolerance reaches.
        assert_eq!(floor(5.6e6, at(1e-9)), 5.6e6 * 64.0 * Scalar::EPSILON);
    }

    #[test]
    fn a_retry_applies_and_reports_its_own_floor() {
        let guard = open(&[], at_metre());
        SESSION.with(|s| s.borrow_mut().as_mut().expect("open").extent = 5.6e6);
        assert!(guard.restart(at_metre()));
        assert_eq!(rounding(), 1e-6);
        let finer = Tolerance::new(1e-7, 1e-9).expect("a tolerance");
        assert!(guard.retry_at(finer));
        assert_eq!(rounding(), least_rounding().max(1e-7));
        assert!(guard.retry_extending(at_metre()));
        assert_eq!(rounding(), 1e-6);
        let report = guard.finish().expect("nothing recorded");
        let turned = ROUNDING_FACTOR * 5.6e6 * 2.0 * 3.0_f64.sqrt();
        assert_eq!(report.rounding_floor(), 1e-6 + turned);
    }

    fn at_metre() -> Tolerance {
        Tolerance::METRE
    }

    #[test]
    fn a_session_is_exact_until_a_decision_is_recorded() {
        assert!(exact());
        let guard = open(&[], Tolerance::METRE);
        assert!(exact());
        assert!(near(MergedPoints, 5e-7, Tolerance::METRE));
        assert!(!exact());
        assert!(guard.restart(Tolerance::METRE));
        assert!(exact());
    }

    #[test]
    fn a_restarted_session_is_as_it_was_opened() {
        let tol = Tolerance::METRE;
        let guard = open(&[], tol);
        let finer = Tolerance::new(tol.linear() / 1024.0, tol.angular()).expect("a tolerance");
        assert!(guard.retry_at(finer));
        guard.retry_with_rounding_ends();
        assert!(guard.retry_extending(tol));
        assert!(extends_ends());
        assert_eq!(imprint_end_tolerance(tol), tol);
        guard.retry_with_rounding_ends();
        assert_eq!(imprint_end_tolerance(tol), Tolerance::ZERO);
        assert!(guard.restart(tol));
        assert!(!extends_ends());
        assert_eq!(imprint_end_tolerance(tol), tol);
        assert!(!guard.exceeded());
        let report = guard.finish().expect("nothing recorded");
        assert!(!report.finer());
        assert!(report.decisions().is_empty());
    }

    #[test]
    fn a_joined_session_cannot_be_restarted() {
        let outer = open(&[], Tolerance::METRE);
        let inner = open(&[], Tolerance::METRE);
        assert!(!inner.owns() && outer.owns());
        assert!(!inner.restart(Tolerance::METRE));
    }

    #[test]
    fn readings_within_rounding_are_unrecorded_and_beyond_tolerance_refused() {
        let tol = Tolerance::METRE;
        let guard = open(&[], tol);
        // No operands: the floor is zero, so any residue is a decision.
        assert!(near(MergedPoints, 0.0, tol));
        assert!(near(MergedPoints, 5e-7, tol));
        assert!(!near(MergedPoints, 2e-6, tol));
        assert!(!near(MergedPoints, Scalar::NAN, tol));
        // Exact support readings are not recorded; others are.
        let exact = support(CoincidentSupports, 1e-7, 0.0, tol, || true);
        assert_eq!(exact, Reading::Exact);
        let within = support(PlaneParallelToAxis, 1e-7, 0.0, tol, || false);
        assert_eq!(within, Reading::Within);
        let apart = support(PlaneParallelToAxis, 1e-5, 0.0, tol, || true);
        assert_eq!(apart, Reading::Apart);
        let report = guard.finish().expect("within tolerance");
        assert_eq!(report.decisions().len(), 2);
        assert!(report.contains(MergedPoints));
        assert!(report.contains(PlaneParallelToAxis));
        assert!(!report.contains(CoincidentSupports));
    }

    #[test]
    fn a_reading_the_exact_predicate_rejects_is_never_taken_at_a_zero_part() {
        // #251: an `f64` measure of exactly zero is not exact. At
        // `Tolerance::ZERO`, or with a zero part, only the exact predicate
        // can confirm a reading; nothing is recorded.
        let partial = [
            Tolerance::ZERO,
            Tolerance::new(1e-6, 0.0).expect("valid"),
            Tolerance::new(0.0, 1e-9).expect("valid"),
        ];
        for tol in partial {
            let guard = open(&[], tol);
            for kind in [
                CoincidentSupports,
                PlaneParallelToAxis,
                PlanePerpendicularToAxis,
                PlaneTouchesCylinder,
            ] {
                assert_eq!(support(kind, 0.0, 0.0, tol, || false), Reading::Apart);
                assert_eq!(support(kind, 0.0, 0.0, tol, || true), Reading::Exact);
            }
            let report = guard.finish().expect("nothing recorded");
            assert!(report.is_exact(), "{tol:?}: {report:?}");
        }
        // Both parts positive: a zero measure the predicate rejects is
        // still taken, and reported (unchanged).
        let guard = open(&[], Tolerance::METRE);
        let within = support(PlanePerpendicularToAxis, 0.0, 0.0, Tolerance::METRE, || {
            false
        });
        assert_eq!(within, Reading::Within);
        let report = guard.finish().expect("within tolerance");
        assert!(report.contains(PlanePerpendicularToAxis));
    }

    #[test]
    fn points_within_rounding_are_never_recorded_at_zero_tolerance() {
        let guard = open(&[], Tolerance::ZERO);
        assert!(near(MergedPoints, 0.0, Tolerance::ZERO));
        assert!(!near(MergedPoints, 1e-300, Tolerance::ZERO));
        assert!(near_angle(Contact, 0.0, Tolerance::ZERO));
        assert!(!near_angle(Contact, 2.0 * ROUNDING, Tolerance::ZERO));
        assert!(guard.finish().expect("nothing recorded").is_exact());
    }

    #[test]
    fn a_decision_recorded_at_zero_tolerance_is_refused() {
        // The helpers never record at `Tolerance::ZERO`; a direct record is
        // a bug: a debug assertion outside these tests, and a named refusal.
        let guard = open(&[], Tolerance::ZERO);
        record(PlanePerpendicularToAxis, 0.0, 0.0);
        assert_eq!(guard.finish(), Err(BooleanError::ToleranceExceeded));
    }

    #[test]
    fn a_decision_beyond_the_tolerance_is_refused() {
        let guard = open(&[], Tolerance::METRE);
        record(MergedPoints, 2e-6, 0.0);
        assert_eq!(guard.finish(), Err(BooleanError::ToleranceExceeded));
    }

    #[test]
    fn a_joined_session_keeps_the_outer_tolerance() {
        let outer = open(&[], Tolerance::METRE);
        let inner = open(&[], Tolerance::ZERO);
        // The outer session's tolerance applies to a joined entry point.
        assert!(near(MergedPoints, 5e-7, Tolerance::METRE));
        assert!(inner.finish().expect("joined").is_exact());
        assert!(outer.finish().expect("within").contains(MergedPoints));
    }
}
