#![forbid(unsafe_code)]

//! General exact booleans between exact B-reps with analytic faces.
//!
//! The general-fuse pipeline of ADR 0075, built in stages:
//!
//! - [`section_edges`]: where two operands' faces cross, as exact curves
//!   trimmed exactly to both faces;
//! - [`split_face`]: one face cut along its section edges into regions, in
//!   the face's own parameters, with exact pcurves;
//! - [`boolean`]: the regions classified against the other solid, selected
//!   by operator and sewn into the result.
//!
//! With the feature `form`, `form` cuts holes and pockets and grows bosses
//! and ribs by it, `blend` rounds and bevels edges, and `reshape` offsets,
//! hollows and drafts, and `mend` sews loose faces and unites split ones.
//!
//! Operands may touch as well as cross: faces sharing a patch of one
//! surface, sections running along existing edges, tangent contact, and
//! solids meeting along an edge or at a point are all handled, not
//! refused. A traced section along an operand's line or conic edge takes
//! that edge's curve, so a revolution's cap coplanar with a face sews
//! (#382).
//!
//! Nothing is meshed or fitted. A configuration a step cannot build is
//! refused by name ([`BooleanError`]).
//!
//! # What a result guarantees
//!
//! Every surface of the result is an operand's surface, unchanged. Every
//! new edge lies on an exact section curve (a closed form or a certified
//! trace); vertices are those curves evaluated in `f64`.
//!
//! **Exact decisions.** Which section two supports have (closed forms,
//! ruled, torus and traced sections), where a section crosses the surface
//! next to a face's edge (`exact_curve_surface_intersection`), whether a
//! point lies in a face (certified membership; too close to decide is
//! refused, not guessed) and whether it lies in a solid (ray parity over
//! exact ray/surface intersections).
//!
//! **Decisions within tolerance.** Operands built or placed separately meet
//! faces that agree only up to rounding (#228). These decisions use the
//! caller's [`Tolerance`] and nothing else: `eps = tolerance.linear()` for
//! distances, `alpha = tolerance.angular()` for directions.
//!
//! - two supports are one surface when their normals or axes agree within
//!   `alpha` and their offsets within `eps`;
//! - two supports touch rather than cross where their normals agree within
//!   `alpha`;
//! - a point lies on an edge, or on a pole, within `eps`;
//! - a section runs along an edge when every point of the edge is proved
//!   within `eps` of it (two lines, or two circles, in closed form);
//! - a section that touches the surface next to an edge, whose double root
//!   rounding split or lost, is cut where it meets the edge itself, within
//!   `eps`;
//! - cuts on a section (traced sections too, #381) within `eps` of each
//!   other are one cut, a boundary split within `eps` of the boundary
//!   piece's end is that end, a cut on an edge imprinted from a coincident
//!   face within `eps` of that edge's own end is that end (#276), and two
//!   evaluations of a vertex within `eps` are one vertex;
//! - a section is an iso-parameter curve of a face within `eps`;
//! - a plane is parallel or perpendicular to a cylinder's axis, or touches
//!   the cylinder, when that moves the plane by at most `eps` over where
//!   the section can matter: the largest common box of any pair of their
//!   faces, one reading per pair of supports.
//!
//! **One contact, every face pair (#243).** A plane read as touching a
//! cylinder (a round hole tangent to a face, placed separately, or a
//! fraction of the tolerance into or short of it) stands for the plane
//! moved onto the cylinder, touching it along one ruling. Every face pair
//! that crosses either surface near it agrees: a curve on the cylinder
//! (a cap's circle, a face's circle across the axis) and a line in the
//! plane (a cap's chord, the plane's own edge) are cut where they meet
//! that contact ruling, not at their exact roots `2 sqrt(2 r d)` apart; and
//! no point where the given and the moved plane disagree on a side decides
//! a piece or a region. A curve whose meeting with the ruling cannot be
//! placed is refused ([`BooleanError::UnsupportedContact`]) at that
//! tolerance (see the finer retry below). An exactly
//! tangent pair is decided by the exact predicates instead.
//!
//! **Oblique round walls (#287).** An exact extrusion along a leaning
//! direction sweeps each arc of its profile into a tilted
//! [`EllipticalCylinder`](axiolid_surface::EllipticalCylinder) whose axis
//! is the direction. Such a face is evaluated, inverted (the angle of the
//! section coordinates over the semi-axes) and classified like any other.
//! A plane meets it in an ellipse, or a circle where it is exactly one, and
//! a plane along its axis in rulings; a cylinder or another such wall on an
//! exactly parallel axis meets it in rulings: all closed forms, cased by
//! exact predicates, with closed-form pcurves. Other pairs take the ruled
//! and traced sections as before. The within-tolerance plane/cylinder
//! readings above are for right cylinders only: whether a plane is
//! parallel to such a wall's axis or touches it is always decided exactly.
//!
//! **A hole touching a fillet (#249).** A round hole touching a flange
//! with root fillets touches each fillet too, and the perpendicular
//! cylinders meet in two loops crossing at the fillet/flange edge. The
//! trace is taken over the fillet's whole turn when its face's box cuts
//! through the crossing, a section is cut at a smooth edge where the edge
//! crosses the other surface, and under a contact reading the crossing is
//! placed on the contact; where the section misses the contact point by
//! more than the tolerance the reading is refused
//! ([`BooleanError::UnsupportedContact`]) and the boolean is cut again at
//! the finer tolerance below, where a hole a fraction of the tolerance off
//! the flange is no contact but a gap, decided exactly. See `tangency`.
//!
//! **Exact first (#236).** A reading about the operands' own surfaces --
//! two supports are one, a plane is parallel or perpendicular to a
//! cylinder's axis or touches it -- is first put to an exact predicate on
//! the operands' `f64` numbers (dyadic arithmetic, `axiolid-exact`). Faces
//! that are exactly coplanar, parallel or perpendicular, as operands placed
//! by matrices with entries `0` and `+-1` meet, are decided exactly and use
//! no tolerance. A reading the exact predicate rejects is not exact even
//! when its `f64` measure is exactly zero (one general rotation turns a
//! hole's axis and a wall's normal into the same `f64` vector, though the
//! numbers given are not perpendicular), so a tolerance with a zero part
//! never takes it (#251): at [`Tolerance::ZERO`] the exact answer stands
//! and the general closed form decides. A reading about constructed points
//! (a cut, a vertex, a point on an edge) compares `f64` evaluations of exact curves, so a
//! residue up to `2^-40` of the operands' extent (about four thousand units
//! in the last place) is the rounding of one exact point, read without the
//! tolerance; only a larger residue is a decision within tolerance. Where a
//! finer tolerance is asked for, that room narrows to it, down to the 64 units
//! in the last place an evaluation does lose (#461), so features the caller
//! tells apart are not read as one. No parameter's share of its own size
//! reaches further along a curve than that either. The
//! widening that covers such unrecorded residues is
//! [`BooleanReport::rounding_floor`] (#244): that room, [`ROUNDING_FACTOR`] times
//! [`BooleanReport::extent`] unless narrowed, plus the
//! move of an angular residue of that factor (radians) over the same
//! extent. It is not the threshold for a decision.
//!
//! **Guarantee.** [`boolean_with_report`] returns a [`BooleanReport`] of the
//! within-tolerance decisions that fired, by kind, with the furthest each
//! moved or turned the operands. When it is empty
//! ([`BooleanReport::is_exact`]), the result is the exact boolean of the
//! operands as given: every decision was exact, and new vertices are exact
//! points evaluated in `f64`. Constructed points closer than
//! [`ROUNDING_FACTOR`] times [`BooleanReport::extent`] count as one point
//! and are not reported, and [`BooleanReport::rounding_floor`] covers them, so a consumer widening distances on any result, exact or not,
//! widens them by that floor too. At [`Tolerance::ZERO`] nothing can be
//! read within tolerance, so every result is exact (and still has its
//! floor); operands that only miss each other by rounding are then refused,
//! not guessed. The report's session enforces it (#251): a decision
//! recorded at [`Tolerance::ZERO`], or beyond the caller's tolerance, is a
//! debug assertion, and otherwise refused
//! ([`BooleanError::ToleranceExceeded`]) rather than returned with a
//! report that misdescribes it. When the report is not
//! empty, the result is the exact boolean of operands whose faces were
//! moved by at most `eps` (and, for a coincidence or contact of
//! directions, turned by at most `alpha`), with every surface and curve
//! exact for those; the report bounds how far. A reading that no single
//! such perturbation explains is refused instead: cuts chained within `eps`
//! of each other over more than `eps` are [`BooleanError::NearCoincidence`].
//! Features further apart than the tolerance always go through the exact
//! predicates: a gap of ten tolerances stays a gap.
//!
//! **Finer where the readings fail (#332).** Two features of the operands
//! closer than `eps` but further apart than rounding are each read within
//! the tolerance, and the readings need not agree: the sides of two
//! abutting openings in a curved wall, one reaching a few micrometres (or
//! just under a millimetre) past the other, their planes turned by more
//! than `alpha`, leave cuts merged at a point on neither face's boundary,
//! and the faces do not sew. A boolean refused at the caller's tolerance
//! is cut again at [`FINER_FACTOR`] (`2^-10`) times it, where such
//! features are apart and decided by the exact predicates, and the
//! readings still cover the rounding of separately placed operands. The
//! result is then the exact boolean of operands moved by at most the finer
//! tolerance, and [`BooleanReport::finer`] says so; a boolean refused at
//! both returns the refusal at the caller's tolerance. A boolean that
//! succeeds at the caller's tolerance is never cut again.
//!
//! **Surfaces that touch (#121).** Rounded edges make faces that touch their
//! neighbours all along, where a crossing is the root of rounding off and a
//! section cannot be traced. A ball or torus that touches a plane, or a cylinder
//! or cone about its axis, to within rounding, crosses it in no curve. Tubes that
//! lie on either side of a plane across one of them meet in no more than their
//! ends there. Cylinders of one radius whose axes cross to within rounding, or
//! where they could not be traced within the tolerance
//! ([`ToleranceDecisionKind::CrossingCylinders`]), meet in two ellipses. Two
//! crossings of a section and an edge between which the section stays on the edge
//! are one point where it touches it. At a tolerance with a zero part none of this is
//! read.
//!
//! **Nothing left (#121).** That a boolean leaves nothing
//! ([`BooleanError::EmptyResult`]) is an answer. Where faces cut through each other
//! at an angle it cannot be one, and is refused as [`BooleanError::Undecided`].
//!
//! **A line edge short of the face it ends on (#409).** A door stopping
//! `3e-7` short of a wall's face has its end face read as the wall's, but
//! the edge of its floor along that face ends that short of the wall
//! floor's edge, further than the fixed slack with which a split face
//! welds piece ends, so the wall's floor does not split round the door's
//! footprint. A boolean still refused at the finer tolerance is cut a last
//! time at the caller's, with an imprinted line edge extended to the
//! crossing with the other face's boundary where that lies within `eps` of
//! the edge's end (`imprint_cuts`), mirroring the door past the face,
//! whose edge the crossing falls inside. The move is a merge of points
//! above the rounding floor, so the report is not exact; a boolean the
//! finer tolerance cuts is never cut so.
//!
//! **A point near a support it is not read on (#332, #327).** A region is
//! classified at a point inside it by ray parity, and a point within `eps`
//! of any face's support is first not trusted: a reading may have moved
//! that face onto the point's own. Where no point of a region is decided
//! so, its points are classified again reading the ray's start exactly: a
//! point is on a support only within the rounding floor, but for the faces
//! read as its own support. A box whose face is tangent to a curved wall's
//! inner cylinder (its face's points micrometres to millimetres from the
//! cylinder, off the contact ruling) is then decided at the caller's
//! tolerance, for the operands as given.
//!
//! **Operands far from the origin (#418, #419).** A coordinate a million
//! metres out has a nanometre ulp, and the certified decisions work at the
//! scale of the operands: the same union that sews at the origin was
//! refused ("the kept faces do not sew", "a point too close to a face
//! boundary to classify") at `(6e5, 5.6e6, 200)`. Operands whose common
//! vertex box lies at least four diagonals from the origin are moved by
//! `-c` first, `c` its centre rounded to the ulp of the largest
//! coordinate, and the result is moved back by `+c`. The move is taken only
//! where [`ExactBRep::translated_exactly`] proves that every vertex, frame
//! origin, curve origin and control point moves with no rounding: the
//! recentred operands are then the same solids, shifted, and a vertex of an
//! operand that survives returns to its own coordinates. A new vertex is
//! rounded once, to the ulp of its far coordinate. The report refers to the
//! operands as given, whose extent scales the rounding floor. An axis whose
//! centre lies within four diagonals of zero is not moved. Operands that
//! do not move exactly (a curve or control point whose sum with `c`
//! rounds, an elevated or banked curve), and operands whose recentred cut
//! is refused, are cut where they are, as before: planar faces charted in
//! world coordinates (#227) keep parameters as far out as they were, and
//! the classifier cannot decide them there. Operands nearer the origin on
//! every axis are cut bit for bit as without it.
//!
//! **Checked before it is returned (#445).** Every vertex of a result lies
//! on the curve of each edge it bounds, and on each edge use's pcurve lifted
//! through its face's surface at the use's ends, within the caller's linear
//! tolerance and, for an exact report, within the rounding floor too (at
//! [`Tolerance::ZERO`] the floor alone). A result over that bound is refused
//! ([`BooleanError::VertexOffCurve`]) rather than returned with a report that
//! misdescribes it; the check runs inside the cut, so the retries above
//! apply to its refusal. Far from the origin the floor can exceed the
//! caller's tolerance (a tolerance within a few ulps of the coordinates is
//! refused this way); the check caps what reaches a vertex, it does not
//! tighten the floor.
//!
//! **The last cut (#528, #529).** Where every cut above is refused, the
//! boolean is cut once more at the caller's tolerance, reading two things the others refuse. A vertex off its
//! curve by more than the floor but within `eps` lies on it
//! ([`ToleranceDecisionKind::IncidentPoint`]): a section that turns within
//! microns of a cone's apex is known no better than its equation's
//! coefficients, a metre away, are rounded. And a section's end that meets no
//! other piece of its face, which no section has, is the nearest vertex within
//! `eps` ([`ToleranceDecisionKind::MergedPoints`]): a side turned `1e-7` off a
//! tube's axis is read as cutting it in a circle, a fraction of a micrometre
//! off the ruling it meets. A boolean any other cut decides is never cut so.
//!
//! Bookkeeping in a face's parameters (ordering pieces leaving a vertex,
//! naming a point's parameters on the surface it was evaluated from) uses
//! fixed relative slacks. Relative to a parameter they are far below any
//! tolerance only near the origin: in world-charted parameters such as a
//! line's `-y = 5.6e6` they span 5.6e-6, more than a tolerance. So a
//! window's end never replaces a feature cut within the slack of it (#445),
//! and the check above refuses what a slack leaves. Two piece ends weld into
//! one vertex of a split face only where they also lie within the
//! tolerance on the surface (#332), so a slack spanning more of a long arc
//! than a fine tolerance never joins what a split kept apart. It never
//! decides geometry: an order it cannot settle is refused
//! ([`BooleanError::TangentSplit`], [`BooleanError::UnclosedSplit`]).

mod assemble;
#[cfg(feature = "form")]
pub mod blend;
mod bounds;
mod classify;
mod consistency;
mod contact;
#[cfg(feature = "form")]
pub mod form;
#[cfg(feature = "form")]
pub mod mend;
mod predicate;
mod recentre;
mod report;
#[cfg(feature = "form")]
pub mod reshape;
mod seams;
mod section;
mod split;
mod support;
mod tangency;

pub use report::{
    BooleanReport, ToleranceDecision, ToleranceDecisionKind, FINER_FACTOR, ROUNDING_FACTOR,
};
pub use section::{section_edges, SectionEdge};
pub use split::{split_face, Piece, PieceSource, Region};

use axiolid_brep::{ExactBRep, Operand};
use axiolid_core::{BooleanOperator, Tolerance};
use axiolid_evaluate::surface::{locate, normal};
use axiolid_surface::Surface;
use axiolid_topology::{FaceId, Orientation};

/// The exact boolean of two exact B-rep solids.
///
/// ADR 0075 stages 1 and 2: faces on planes, cylinders, elliptical
/// cylinders, cones, spheres and tori, meeting in any section
/// `exact_surface_intersection` builds (lines, conics, ruled, torus and
/// traced sections).
///
/// # Errors
///
/// Anything a step refuses (see [`BooleanError`]), or a result with nothing
/// left.
pub fn boolean(
    a: &ExactBRep,
    b: &ExactBRep,
    operator: BooleanOperator,
    tolerance: Tolerance,
) -> Result<ExactBRep, BooleanError> {
    boolean_with_report(a, b, operator, tolerance).map(|(result, _)| result)
}

/// The face of an operand that a face of a boolean's result is a piece of.
///
/// Where faces of both operands lie on each other, the kept piece is the
/// first operand's.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct FaceSource {
    /// The operand.
    pub operand: Operand,
    /// Its face.
    pub face: FaceId,
}

/// A result and, for each of its faces in order, where it comes from.
pub(crate) struct Cut {
    pub(crate) brep: ExactBRep,
    pub(crate) sources: Vec<FaceSource>,
}

/// [`boolean_with_report`], with the face each face of the result is a piece
/// of (#152): one entry for each face, in the order of the result's faces.
///
/// A boolean makes no surfaces, so every face has a source. An operand's face
/// may be the source of several faces or of none.
///
/// # Errors
///
/// As [`boolean`].
pub fn boolean_with_sources(
    a: &ExactBRep,
    b: &ExactBRep,
    operator: BooleanOperator,
    tolerance: Tolerance,
) -> Result<(ExactBRep, BooleanReport, Vec<FaceSource>), BooleanError> {
    let (cut, report) = cut(a, b, operator, tolerance)?;
    Ok((cut.brep, report, cut.sources))
}

/// [`boolean`], with the within-tolerance decisions it took (#236).
///
/// An exact report ([`BooleanReport::is_exact`]) means no decision used the
/// tolerance: the result is the exact boolean of `a` and `b` as given (see
/// "What a result guarantees"). Otherwise the report names each kind of
/// reading that fired and the furthest it moved or turned the operands,
/// within `tolerance`. At [`Tolerance::ZERO`] nothing can be read within
/// tolerance, so a result is always exact: operands placed with exact axis
/// matrices (entries `0` and `+-1`) meet in exactly coincident, parallel and
/// perpendicular faces, which the exact predicates decide.
///
/// A boolean refused at `tolerance` is cut again at [`FINER_FACTOR`] times
/// it (#332): features closer than `tolerance` but further apart than the
/// finer one are then decided exactly. The report says so
/// ([`BooleanReport::finer`]), and its readings lie within the finer
/// tolerance. Where that is refused too, the refusal at `tolerance` is
/// returned.
///
/// # Errors
///
/// As [`boolean`].
pub fn boolean_with_report(
    a: &ExactBRep,
    b: &ExactBRep,
    operator: BooleanOperator,
    tolerance: Tolerance,
) -> Result<(ExactBRep, BooleanReport), BooleanError> {
    cut(a, b, operator, tolerance).map(|(cut, report)| (cut.brep, report))
}

fn cut(
    a: &ExactBRep,
    b: &ExactBRep,
    operator: BooleanOperator,
    tolerance: Tolerance,
) -> Result<(Cut, BooleanReport), BooleanError> {
    // A shell may use its faces from their other side, as a cavity's does. From
    // here on a face's own flag says how it faces.
    let (plain_a, plain_b) = (a.with_shells_forward(), b.with_shells_forward());
    let a = plain_a.as_ref().unwrap_or(a);
    let b = plain_b.as_ref().unwrap_or(b);
    // The session reads the operands as given: its readings and rounding
    // floor refer to them, recentred or not.
    let session = report::open(&[a, b], tolerance);
    // Only an owned session can be started over for the fallback below.
    let near = session.owns().then(|| recentre::operands(a, b)).flatten();
    if let Some((near_a, near_b, centre)) = near {
        let moved = solve(&session, &near_a, &near_b, operator, tolerance)
            .and_then(|near| {
                let brep = recentre::restore(&near.brep, centre)?;
                consistency::check(&brep, tolerance)?;
                Ok(Cut { brep, ..near })
            })
            .ok()
            .filter(|_| !session.exceeded());
        if let Some(result) = moved {
            return Ok((result, session.finish()?));
        }
        // Never worse than the operands as given: planar faces charted in
        // world coordinates (#227) keep parameters as far out as before the
        // move, so a refusal here may be the move's. Cut them where they are,
        // in a session as it was opened.
        session.restart(tolerance);
    }
    let result = match solve(&session, a, b, operator, tolerance) {
        // Every cut is refused. A vertex off its curve by more than an exact report allows
        // (#528), or a section that ends inside a face (#529), is within the tolerance on the
        // curve, or at the vertex beside it, and the report says so.
        Err(refused)
            if refused != BooleanError::EmptyResult
                && session.retry_reading_what_is_refused(tolerance) =>
        {
            attempt(&session, a, b, operator, tolerance).map_err(|_| refused)?
        }
        result => result?,
    };
    Ok((result, session.finish()?))
}

/// The attempts of [`boolean_with_report`], each in the open session.
fn solve(
    session: &report::Guard,
    a: &ExactBRep,
    b: &ExactBRep,
    operator: BooleanOperator,
    tolerance: Tolerance,
) -> Result<Cut, BooleanError> {
    let refused = match attempt(session, a, b, operator, tolerance) {
        Ok(result) => return Ok(result),
        Err(refused) => refused,
    };
    // Finer where the tolerance's readings fail (#332): see
    // [`FINER_FACTOR`]. Nothing is retried where nothing is left, at a
    // tolerance with a zero part, or finer than the coordinates are known.
    let finer = Tolerance::new(tolerance.linear() * FINER_FACTOR, tolerance.angular());
    if let Ok(finer) = finer {
        if refused != BooleanError::EmptyResult
            && finer.linear() > report::least_rounding()
            && finer.angular() > 0.0
            && session.retry_at(finer)
        {
            if let Ok(result) = attempt(session, a, b, operator, finer) {
                return Ok(result);
            }
        }
    }
    // Last, a line edge a fraction of the tolerance short of the face it
    // ends on is extended to it (#409): at the caller's tolerance, so the
    // exact finer cut above is preferred where it succeeds.
    if refused != BooleanError::EmptyResult
        && tolerance.linear() > report::least_rounding()
        && session.retry_extending(tolerance)
    {
        // Not `attempt`: its fallback to ends merged only within the
        // rounding floor is the cut the first attempt already made.
        return run(a, b, operator, tolerance).map_err(|_| refused);
    }
    Err(refused)
}

/// [`run`] in the open session, cut again with imprinted edges' ends
/// merged only within the rounding floor where the wider merge left it
/// refused (#291: never worse for the end merge).
fn attempt(
    session: &report::Guard,
    a: &ExactBRep,
    b: &ExactBRep,
    operator: BooleanOperator,
    tolerance: Tolerance,
) -> Result<Cut, BooleanError> {
    match run(a, b, operator, tolerance) {
        Ok(result) => Ok(result),
        Err(_) if session.merged_an_end() => {
            session.retry_with_rounding_ends();
            run(a, b, operator, tolerance)
        }
        Err(refused) => Err(refused),
    }
}

fn run(
    a: &ExactBRep,
    b: &ExactBRep,
    operator: BooleanOperator,
    tolerance: Tolerance,
) -> Result<Cut, BooleanError> {
    // Faces that wind round their surface without a seam get one first.
    let seamed_a = seams::with_seams(a, tolerance)?;
    let seamed_b = seams::with_seams(b, tolerance)?;
    let a = seamed_a.as_ref().unwrap_or(a);
    let b = seamed_b.as_ref().unwrap_or(b);
    let (edges, contacts) = section::sections_and_contacts(a, b, tolerance)?;
    let solid_a = classify::Solid::new(a, tolerance)?;
    let solid_b = classify::Solid::new(b, tolerance)?;
    let mut kept = Vec::new();
    let cuts: Vec<axiolid_core::Point3> = edges.iter().flat_map(|e| [e.start, e.end]).collect();
    for (operand, other, other_solid, first) in [(a, b, &solid_b, true), (b, a, &solid_a, false)] {
        let topology = operand.topology();
        for index in 0..topology.faces().len() {
            let face = topology
                .face_id_at(index)
                .ok_or(BooleanError::DanglingReference)?;
            let record = &topology.faces()[index];
            let surface: Surface = record
                .surface
                .and_then(|id| operand.surfaces().get(id.index()))
                .ok_or(BooleanError::DanglingReference)?
                .clone();
            let mine: Vec<SectionEdge> = edges
                .iter()
                .filter(|e| {
                    if first {
                        e.face_a == face
                    } else {
                        e.face_b == face
                    }
                })
                .cloned()
                .collect();
            // The other operand's faces on this face's surface: a region
            // may lie on one of them rather than inside or outside.
            let coincident: Vec<usize> = (0..other.topology().faces().len())
                .filter(|&f| {
                    other.topology().faces()[f]
                        .surface
                        .and_then(|s| other.surfaces().get(s.index()))
                        .is_some_and(|s| support::same_support(&surface, s, tolerance))
                })
                .collect();
            for region in split_face(operand, face, &mine, first, &cuts, tolerance)? {
                let sign = match record.orientation {
                    Orientation::Forward if !region.against => 1.0,
                    Orientation::Reversed if region.against => 1.0,
                    _ => -1.0,
                };
                let (keep, flip) = decide(
                    &region,
                    &surface,
                    sign,
                    other_solid,
                    &coincident,
                    &contacts,
                    operator,
                    first,
                    tolerance,
                )?;
                if keep {
                    kept.push(assemble::Kept {
                        surface: surface.clone(),
                        orientation: record.orientation,
                        region,
                        flip,
                        source: FaceSource {
                            operand: if first {
                                Operand::Subject
                            } else {
                                Operand::Tool
                            },
                            face,
                        },
                    });
                }
            }
        }
    }
    let result = match assemble::assemble(&kept, tolerance) {
        // Solids whose faces cut through each other share something, and neither
        // holds the other: that nothing is left is then a piece misjudged.
        Err(BooleanError::EmptyResult) if cut_through(a, b, &edges, tolerance)? => {
            return Err(BooleanError::Undecided)
        }
        result => result?,
    };
    consistency::check(&result.brep, tolerance)?;
    Ok(result)
}

/// Whether a section runs through the inside of two faces that cross there at an
/// angle.
fn cut_through(
    a: &ExactBRep,
    b: &ExactBRep,
    edges: &[SectionEdge],
    tolerance: Tolerance,
) -> Result<bool, BooleanError> {
    for edge in edges.iter().filter(|e| !e.along_a && !e.along_b) {
        let middle = 0.5 * (edge.span.start + edge.span.end);
        let point = axiolid_evaluate::evaluate3(&edge.curve, middle)
            .map_err(|_| BooleanError::Evaluation)?;
        let across = |brep: &ExactBRep, face: FaceId| {
            let record = &brep.topology().faces()[face.index()];
            let surface = record
                .surface
                .and_then(|id| brep.surfaces().get(id.index()));
            let surface = surface.ok_or(BooleanError::DanglingReference)?;
            let (u, v) = locate(surface, point, report::floored(tolerance))
                .map_err(|_| BooleanError::Evaluation)?;
            normal(surface, u, v).map_err(|_| BooleanError::Evaluation)
        };
        let (one, two) = (across(a, edge.face_a)?, across(b, edge.face_b)?);
        // Well above what a touch within the tolerance leaves.
        if one.normalize().cross(two.normalize()).length() > 0.1 {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a region is kept, and whether it bounds the result from its
/// other side: classified at the first interior point that decides.
///
/// A point within the tolerance of a surface its own is read as touching
/// (`contacts`) does not decide: there the given operands and the moved
/// ones the reading stands for can put it on different sides (#243).
///
/// The points are first classified with their ray's start read within
/// tolerance; only where none decides so are they classified again with
/// it read exactly ([`classify::Start::Exact`], #332). A region lying all
/// over within the tolerance of a support it is not read as one with (a
/// side face of one opening a few micrometres inside its neighbour, their
/// planes turned by more than the angular tolerance) is decided by the
/// exact crossing of that support, for the operands as given.
#[allow(clippy::too_many_arguments)]
fn decide(
    region: &Region,
    surface: &Surface,
    sign: f64,
    other_solid: &classify::Solid<'_>,
    coincident: &[usize],
    contacts: &contact::Contacts,
    operator: BooleanOperator,
    first: bool,
    tolerance: Tolerance,
) -> Result<(bool, bool), BooleanError> {
    let points = classify::interior_points(region, surface)?;
    for start in [
        classify::Start::Tolerance,
        classify::Start::Exact(coincident),
    ] {
        for &point in &points {
            if contacts.disputed(surface, point) {
                continue;
            }
            match classify_point(
                point,
                surface,
                sign,
                other_solid,
                coincident,
                start,
                operator,
                first,
                tolerance,
            ) {
                Err(BooleanError::Undecided) => {}
                other => return other,
            }
        }
    }
    Err(BooleanError::Undecided)
}

#[allow(clippy::too_many_arguments)]
fn classify_point(
    point: axiolid_core::Point3,
    surface: &Surface,
    sign: f64,
    other_solid: &classify::Solid<'_>,
    coincident: &[usize],
    start: classify::Start<'_>,
    operator: BooleanOperator,
    first: bool,
    tolerance: Tolerance,
) -> Result<(bool, bool), BooleanError> {
    if let Some(theirs) = other_solid.on_face(point, coincident, tolerance)? {
        // On the other solid's boundary: kept once, from the first
        // operand, where the operator leaves a boundary.
        let (u, v) = locate(surface, point, report::floored(tolerance))
            .map_err(|_| BooleanError::Evaluation)?;
        let ours = normal(surface, u, v).map_err(|_| BooleanError::Evaluation)? * sign;
        let same = ours.dot(theirs) > 0.0;
        let keep = first
            && match operator {
                BooleanOperator::Union | BooleanOperator::Intersection => same,
                BooleanOperator::Difference => !same,
                _ => return Err(BooleanError::UnsupportedSection),
            };
        return Ok((keep, false));
    }
    let inside = other_solid.contains(point, start, tolerance)?;
    Ok(match (operator, first) {
        (BooleanOperator::Union, _) => (!inside, false),
        (BooleanOperator::Intersection, _) => (inside, false),
        (BooleanOperator::Difference, true) => (!inside, false),
        (BooleanOperator::Difference, false) => (inside, true),
        _ => return Err(BooleanError::UnsupportedSection),
    })
}

use axiolid_measure::ExactMeasureError;
use core::fmt;

/// Why a boolean step could not be carried out exactly.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BooleanError {
    /// Two faces' supports intersect in a curve this stage does not take
    /// (anything but a line, circle or ellipse).
    UnsupportedSection,
    /// A face is trimmed by an edge or pcurve family this stage cannot
    /// intersect or classify against.
    UnsupportedTrim,
    /// A point was too close to a face boundary to classify.
    Undecided,
    /// A curve or surface could not be evaluated or inverted.
    Evaluation,
    /// A handle referenced missing geometry.
    DanglingReference,
    /// A face domain could not be built.
    Measure(ExactMeasureError),
    /// A face whose surface, or a section on it, has no exact pcurve in
    /// this stage.
    UnsupportedSplit,
    /// The pieces of a split face do not close into loops.
    UnclosedSplit,
    /// Two pieces leave a vertex of a split face in the same direction and
    /// bend alike there, so no order between them can be read off.
    TangentSplit,
    /// The operation leaves nothing: an intersection of solids that only
    /// touch, or a difference that removes everything. An exact B-rep
    /// cannot be empty, so this is the answer, not a refusal.
    EmptyResult,
    /// A cavity of the result lies inside none of its solids.
    AmbiguousCavity,
    /// The kept faces did not sew into a valid exact B-rep.
    Assembly,
    /// Features lie within tolerance of each other in a chain longer than
    /// the tolerance, so no single perturbation within tolerance makes them
    /// one: reading them as one would move a feature further than the
    /// caller allowed (#228).
    NearCoincidence,
    /// A plane read as touching a cylinder within tolerance is crossed by a
    /// curve whose meeting with their contact ruling this stage cannot
    /// place (a curve of the plane that is no line, a curve of the
    /// cylinder that is no ruling or conic), so the reading could not be
    /// made the same for every face pair (#243).
    UnsupportedContact,
    /// A decision this stage reads within tolerance was asked for beyond
    /// the caller's tolerance: any such reading at [`Tolerance::ZERO`],
    /// where the result must be exact (#251). The within-tolerance
    /// readings never ask for one; this refusal stands in for a result
    /// whose report would misdescribe it.
    ToleranceExceeded,
    /// A vertex of the result lies off the curve of an edge it bounds, or
    /// off an edge use's pcurve lifted at its end, further than the report
    /// allows: the caller's linear tolerance, and for an exact report the
    /// rounding floor too (#445). Refused rather than returned with a
    /// report that misdescribes it.
    VertexOffCurve,
}

impl fmt::Display for BooleanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedSection => {
                f.write_str("a face pair meets in a curve this stage does not build")
            }
            Self::UnsupportedTrim => {
                f.write_str("a face is trimmed by a curve family this stage cannot intersect")
            }
            Self::Undecided => f.write_str("a point lies too close to a face boundary to classify"),
            Self::Evaluation => f.write_str("a curve or surface could not be evaluated"),
            Self::DanglingReference => f.write_str("a handle references missing geometry"),
            Self::Measure(error) => write!(f, "a face domain could not be built: {error}"),
            Self::UnsupportedSplit => {
                f.write_str("a face or section has no exact pcurve in this stage")
            }
            Self::UnclosedSplit => f.write_str("the pieces of a split face do not close"),
            Self::TangentSplit => {
                f.write_str("two pieces leave a vertex of a split face in one direction")
            }
            Self::EmptyResult => f.write_str("the operation leaves nothing"),
            Self::AmbiguousCavity => {
                f.write_str("a cavity of the result lies inside none of its solids")
            }
            Self::Assembly => f.write_str("the kept faces did not sew into a valid exact B-rep"),
            Self::NearCoincidence => f.write_str(
                "features lie within tolerance of each other in a chain longer than the tolerance",
            ),
            Self::UnsupportedContact => f.write_str(
                "a curve crosses a plane read as touching a cylinder where the contact cannot be placed",
            ),
            Self::ToleranceExceeded => {
                f.write_str("a decision within tolerance was asked for beyond the caller's tolerance")
            }
            Self::VertexOffCurve => f.write_str(
                "a vertex of the result lies off its edge's curve beyond what its report allows",
            ),
        }
    }
}

impl std::error::Error for BooleanError {}
