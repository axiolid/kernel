//! Face splitting: a face cut along its section edges (ADR 0075, step 3).
//!
//! Everything happens in the face's own parameters, where its boundary uses
//! already have pcurves:
//!
//! 1. Each section edge on the face gets an exact pcurve, derived from the
//!    two surfaces: on a plane a line, circle or ellipse maps to its own
//!    family in the plane's coordinates; on a cylinder a ruling is a vertical
//!    line, a circle about the axis a horizontal one, and a plane's oblique
//!    cut a `Sinusoid2` (ADR 0071). A tilted elliptical cylinder (an oblique
//!    extrusion's round wall, #287) is the same in its own angle: a ruling
//!    is a vertical line, and a plane's cut, circle or ellipse, the
//!    `Sinusoid2` `v = mean + cosine cos u + sine sin u` read off the
//!    plane. Every other section on every analytic
//!    face -- a sphere, cone or torus, or a curved section on a plane or
//!    cylinder -- gets the implicit pcurve of ADR 0077: the other surface's
//!    equation read in the face's parameters, traced once per surface over
//!    the face's parameter box, and the stretch between the section's ends
//!    cut out of it.
//! 2. Boundary uses are split wherever a section edge ends on them; an
//!    end within tolerance of the use's own end, or of another cut, is that
//!    point, not a sliver (#228). The cut's pcurve parameter is the one
//!    that lands on the cut point: a face's angles may lie a turn away
//!    from the surface inverse's (a reflected wall reads `2 pi - u`), and
//!    a turn of a line pcurve's own parameter is another point (#288).
//! 3. The pieces form a graph in `(u, v)`, their ends welded where they
//!    meet in parameters and lie within the tolerance on the surface
//!    (#332): boundary pieces are walked the way their loop runs, section
//!    pieces both ways. Starting from each
//!    unused half-edge, the walk turns at every vertex to the first
//!    outgoing half-edge clockwise from the one it arrived on, which keeps
//!    one region on its left.
//! 4. Loops running anticlockwise bound regions; clockwise ones are holes,
//!    each given to the smallest region around it.
//!
//! A seam is two vertices in `(u, v)`, so a periodic face splits like any
//! other. Two outgoing pieces leaving a vertex in the same direction
//! (tangent sections) are refused, not ordered by guesswork.

use axiolid_brep::ExactBRep;
use axiolid_core::{Frame2, Interval, Point2, Point3, Scalar, Tolerance, Vec2};
use axiolid_curve::{Curve2, Curve3, Ellipse2, Line2, Sinusoid2};
use axiolid_evaluate::curve::{derivative2, evaluate2, locate2, locate3, second_derivative2};
use axiolid_evaluate::evaluate3;
use axiolid_evaluate::surface::{evaluate as surface_point, locate};
use axiolid_measure::FaceDomain;
use axiolid_surface::Surface;
use axiolid_topology::{EdgeId, FaceBound, FaceId, Orientation};
use core::f64::consts::{PI, TAU};

use crate::report::{self, ToleranceDecisionKind};
use crate::section::SectionEdge;
use crate::support::{periods, window};
use crate::BooleanError;

/// Where a piece of a split face's boundary came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PieceSource {
    /// Part of one of the face's own edges.
    Boundary(EdgeId),
    /// Part of the section edge with this index in the list given.
    Section(usize),
    /// A stretch of parameters that is one point in space -- a sphere's
    /// pole, a cone's apex -- closing a loop in the face's parameters. It
    /// bounds regions while the face is split but is no edge of the result.
    Collapsed,
}

/// One stretch of a split face's boundary, in the direction the region's
/// loop runs.
#[derive(Debug, Clone, PartialEq)]
pub struct Piece {
    /// The 3D curve it lies on.
    pub curve: Curve3,
    /// Its span on `curve`, from where the loop enters it to where it
    /// leaves.
    pub span: Interval,
    /// Its pcurve on the face.
    pub pcurve: Curve2,
    /// Its span on `pcurve`, in the same direction.
    pub pspan: Interval,
    /// Where it came from.
    pub source: PieceSource,
}

/// One region of a split face: an outer loop and its holes.
#[derive(Debug, Clone, PartialEq)]
pub struct Region {
    /// Outer loop, anticlockwise in the face's parameters.
    pub outer: Vec<Piece>,
    /// Holes, clockwise.
    pub holes: Vec<Vec<Piece>>,
    /// Whether the face's own loops wind clockwise in its parameters, so
    /// the region (always anticlockwise) faces opposite to the face's
    /// orientation flag.
    pub against: bool,
}

/// Split `face` of `brep` along the section edges lying on it.
///
/// `sections` are the section edges on this face. `first` says
/// whether `brep` is the first operand of the sections, which picks the
/// side whose `along_*` flag applies: a section running along one of the
/// face's own edges splits nothing but the edge, at its ends. `cuts` are
/// every point where the operand's edges are cut, by sections on any face:
/// an edge is cut the same way in both faces that share it.
///
/// # Errors
///
/// A face or section this stage cannot give exact pcurves to, tangent
/// pieces at a vertex, or a boundary that does not close in parameters.
pub fn split_face(
    brep: &ExactBRep,
    face: FaceId,
    sections: &[SectionEdge],
    first: bool,
    cuts: &[Point3],
    tolerance: Tolerance,
) -> Result<Vec<Region>, BooleanError> {
    let session = report::open(&[brep], tolerance);
    let regions = split_face_in_session(brep, face, sections, first, cuts, tolerance)?;
    session.finish()?;
    Ok(regions)
}

/// [`split_face`] inside the open report session.
fn split_face_in_session(
    brep: &ExactBRep,
    face: FaceId,
    sections: &[SectionEdge],
    first: bool,
    cuts: &[Point3],
    tolerance: Tolerance,
) -> Result<Vec<Region>, BooleanError> {
    let topology = brep.topology();
    let record = topology
        .faces()
        .get(face.index())
        .ok_or(BooleanError::DanglingReference)?;
    let surface = record
        .surface
        .and_then(|id| brep.surfaces().get(id.index()))
        .ok_or(BooleanError::DanglingReference)?;
    let domain = FaceDomain::new(brep, face, tolerance)
        .map_err(BooleanError::Measure)?
        .ok_or(BooleanError::UnsupportedTrim)?;
    let (lo, hi) = domain.bounds();

    // Section pieces with exact pcurves, their starts placed in the face's
    // own parameter range.
    let mut pieces: Vec<(Piece, bool)> = Vec::new();
    // Only a cut inside the face's box (enlarged by the tolerance) can lie
    // on its boundary (#228).
    let reach = crate::bounds::face_box(surface, lo, hi, tolerance);
    let mut ends: Vec<Point3> = cuts
        .iter()
        .copied()
        .filter(|p| reach.as_ref().is_none_or(|b| b.contains(*p)))
        .collect();
    // One stretch of curve can reach a face from several face pairs (a
    // shared patch's edge is also where the neighbouring faces meet it).
    let mut seen: Vec<&SectionEdge> = Vec::new();
    let mut traces = Traces::default();
    for (index, section) in sections.iter().enumerate() {
        ends.push(section.start);
        ends.push(section.end);
        let (along, other) = if first {
            (section.along_a, &section.other_a)
        } else {
            (section.along_b, &section.other_b)
        };
        if along
            || seen
                .iter()
                .any(|other| same_stretch(other, section, tolerance))
        {
            continue;
        }
        seen.push(section);
        let piece = section_piece(
            surface,
            other,
            section,
            index,
            lo,
            hi,
            &mut traces,
            tolerance,
        )?;
        pieces.push((piece, true));
    }

    // Boundary uses, split where a section ends on them.
    for bound in &record.bounds {
        let uses = bound_uses(brep, bound)?;
        let closed = close_poles(surface, uses, tolerance)?;
        for piece in closed {
            for part in split_use(surface, piece, &ends, tolerance)? {
                pieces.push((part, false));
            }
        }
    }

    // Sections ending at a pole meet the collapsed piece there: split it at
    // those points in parameters, so the graph has a vertex for them.
    let mut section_ends: Vec<Point2> = Vec::new();
    for (piece, section) in &pieces {
        if *section {
            for t in [piece.pspan.start, piece.pspan.end] {
                section_ends
                    .push(evaluate2(&piece.pcurve, t).map_err(|_| BooleanError::Evaluation)?);
            }
        }
    }
    let to_poles = ends_read_on_poles(surface, &pieces, &section_ends, tolerance)?;
    let pole_ends: Vec<Point2> = to_poles.iter().map(|(_, pole)| *pole).collect();
    let mut split_pieces = Vec::with_capacity(pieces.len());
    for (piece, section) in pieces {
        if piece.source != PieceSource::Collapsed {
            split_pieces.push((piece, section));
            continue;
        }
        let (a, b) = (
            evaluate2(&piece.pcurve, piece.pspan.start).map_err(|_| BooleanError::Evaluation)?,
            evaluate2(&piece.pcurve, piece.pspan.end).map_err(|_| BooleanError::Evaluation)?,
        );
        let slack = 1e-9 * (1.0 + a.x.abs().max(b.x.abs()));
        let mut cuts: Vec<Scalar> = pole_ends
            .iter()
            .filter(|p| (p.y - a.y).abs() <= slack)
            .filter(|p| p.x > a.x.min(b.x) + slack && p.x < a.x.max(b.x) - slack)
            .map(|p| (p.x - a.x) / (b.x - a.x))
            .collect();
        cuts.sort_by(Scalar::total_cmp);
        cuts.dedup_by(|x, y| (*x - *y).abs() <= 1e-12);
        let mut from = piece.pspan.start;
        for c in cuts.into_iter().chain(std::iter::once(piece.pspan.end)) {
            split_pieces.push((
                Piece {
                    pspan: Interval::new(from, c),
                    ..piece.clone()
                },
                false,
            ));
            from = c;
        }
    }
    let mut pieces = split_pieces;

    // A face whose loops wind clockwise (a region an earlier boolean turned
    // over) is traced with its boundary reversed, so regions come out
    // anticlockwise; they then face against the face's flag.
    let mut swept = 0.0;
    for (piece, section) in &pieces {
        if !section {
            swept += sweep(piece)?;
        }
    }
    let against = swept < 0.0;
    if against {
        for (piece, section) in &mut pieces {
            if !*section {
                *piece = directed(piece, true);
            }
        }
    }
    let mut regions = trace(surface, &pieces, &to_poles, tolerance)?;
    for region in &mut regions {
        region.against = against;
    }
    Ok(regions)
}

/// A face bound's edge uses as pieces, in the direction the bound runs.
fn bound_uses(brep: &ExactBRep, bound: &FaceBound) -> Result<Vec<Piece>, BooleanError> {
    let topology = brep.topology();
    let wire = topology
        .loops()
        .get(bound.loop_id.index())
        .ok_or(BooleanError::DanglingReference)?;
    let mut uses: Vec<Piece> = Vec::with_capacity(wire.edges.len());
    for (index, use_) in wire.edges.iter().enumerate() {
        let edge = &topology.edges()[use_.edge.index()];
        let curve = edge
            .curve
            .and_then(|id| brep.curves3().get(id.index()))
            .ok_or(BooleanError::DanglingReference)?
            .clone();
        let span = brep
            .edge_interval(use_.edge)
            .ok_or(BooleanError::DanglingReference)?;
        let span = match use_.orientation {
            Orientation::Forward => span,
            Orientation::Reversed => Interval::new(span.end, span.start),
        };
        let pcurve = use_
            .pcurve
            .and_then(|id| brep.curves2().get(id.index()))
            .ok_or(BooleanError::DanglingReference)?
            .clone();
        let pspan = brep
            .pcurve_interval(bound.loop_id, index)
            .ok_or(BooleanError::DanglingReference)?;
        uses.push(Piece {
            curve,
            span,
            pcurve,
            pspan,
            source: PieceSource::Boundary(use_.edge),
        });
    }
    if bound.orientation == Orientation::Reversed {
        uses.reverse();
        for piece in &mut uses {
            piece.span = Interval::new(piece.span.end, piece.span.start);
            piece.pspan = Interval::new(piece.pspan.end, piece.pspan.start);
        }
    }
    Ok(uses)
}

/// The section ends within the tolerance of a pole that are at it, each with the pole at its own
/// angle: those that meet no other piece's end there, or one that is at the pole (#528).
///
/// At it is within rounding of it. Two sections past a pole meet beside it. Where one of them is read as running along the
/// boundary through the pole, the other ends alone, and it ends on that boundary: at the pole.
fn ends_read_on_poles(
    surface: &Surface,
    pieces: &[(Piece, bool)],
    section_ends: &[Point2],
    tolerance: Tolerance,
) -> Result<Vec<(Point2, Point2)>, BooleanError> {
    let at = |p: Point2| surface_point(surface, p.x, p.y).map_err(|_| BooleanError::Evaluation);
    let mut poles = Vec::new();
    for (piece, _) in pieces {
        if piece.source == PieceSource::Collapsed {
            let p = evaluate2(&piece.pcurve, piece.pspan.start);
            let p = p.map_err(|_| BooleanError::Evaluation)?;
            poles.push((p.y, at(p)?));
        }
    }
    let mut out = Vec::new();
    if poles.is_empty() {
        return Ok(out);
    }
    let reach = report::floored(tolerance).linear();
    // The boundary's own corners near a pole, but not on it.
    let mut corners = Vec::new();
    for (piece, section) in pieces {
        if !section && piece.source != PieceSource::Collapsed {
            let p = evaluate2(&piece.pcurve, piece.pspan.start);
            let p = p.map_err(|_| BooleanError::Evaluation)?;
            let slack = 1e-9 * (1.0 + p.x.abs());
            if poles.iter().all(|(v, _)| (p.y - v).abs() > slack) {
                corners.push(at(p)?);
            }
        }
    }
    let ends = section_ends.iter().map(|&p| at(p));
    let ends = ends.collect::<Result<Vec<_>, _>>()?;
    for (i, &end) in section_ends.iter().enumerate() {
        let pole = poles.iter().find(|(_, p)| (*p - ends[i]).length() <= reach);
        let Some(&(v, pole)) = pole else {
            continue;
        };
        let beside = |p: &Point3| (*p - ends[i]).length() <= reach;
        let others = (0..ends.len()).filter(|&k| k != i && beside(&ends[k]));
        let met = others.clone().next().is_some() || corners.iter().any(beside);
        // Ends that meet are at the pole together, where one of them is.
        let there = |p: &Point3| (*p - pole).length() <= report::rounding();
        let taken = there(&ends[i]) || others.clone().any(|k| there(&ends[k]));
        // Beyond a slack in the parameters only where every other cut was refused.
        let beside_it = (end.y - v).abs() <= 1e-9 * (1.0 + end.x.abs());
        let alone = !met && (beside_it || report::reads_what_is_refused());
        if alone || taken {
            let gap = (pole - ends[i]).length();
            report::near(ToleranceDecisionKind::IncidentPoint, gap, tolerance);
            out.push((end, Point2::new(end.x, v)));
        }
    }
    Ok(out)
}

/// Whether a face's loops wind clockwise in its parameters, so that it
/// faces opposite to its orientation flag: [`Region::against`] for the
/// face as given (#324). An extrusion's face on the inner arc of its
/// profile winds so, and a face of an earlier result turned over.
///
/// The winding is the sign of `1/2 int (u dv - v du)` over the loops, as
/// [`split_face`] sums it, a gap between one use's end and the next one's
/// start (at a pole) closed by its chord in parameters, as the collapsed
/// piece [`close_poles`] lays there.
pub(crate) fn face_against(brep: &ExactBRep, face: FaceId) -> Result<bool, BooleanError> {
    let record = brep
        .topology()
        .faces()
        .get(face.index())
        .ok_or(BooleanError::DanglingReference)?;
    let mut swept = 0.0;
    for bound in &record.bounds {
        let uses = bound_uses(brep, bound)?;
        for (i, piece) in uses.iter().enumerate() {
            swept += sweep(piece)?;
            let next = &uses[(i + 1) % uses.len()];
            let a =
                evaluate2(&piece.pcurve, piece.pspan.end).map_err(|_| BooleanError::Evaluation)?;
            let b =
                evaluate2(&next.pcurve, next.pspan.start).map_err(|_| BooleanError::Evaluation)?;
            swept += 0.5 * (a.x * b.y - b.x * a.y);
        }
    }
    Ok(swept < 0.0)
}

/// `1/2 int (u dv - v du)` along a piece: summed over a face's loops, its
/// sign is the loops' winding, even where a seam leaves them open.
fn sweep(piece: &Piece) -> Result<Scalar, BooleanError> {
    let n = 64;
    let mut total = 0.0;
    let mut previous =
        evaluate2(&piece.pcurve, piece.pspan.start).map_err(|_| BooleanError::Evaluation)?;
    for i in 1..=n {
        let p =
            piece.pspan.start + (piece.pspan.end - piece.pspan.start) * i as Scalar / n as Scalar;
        let q = evaluate2(&piece.pcurve, p).map_err(|_| BooleanError::Evaluation)?;
        total += 0.5 * (previous.x * q.y - q.x * previous.y);
        previous = q;
    }
    Ok(total)
}

/// A loop's uses with a [`PieceSource::Collapsed`] piece wherever one use
/// ends and the next starts at the same point in space but not in
/// parameters, at a pole: a sphere's seam reaches its north pole at
/// `(2 pi, pi/2)` and leaves it at `(0, pi/2)`.
fn close_poles(
    surface: &Surface,
    uses: Vec<Piece>,
    tolerance: Tolerance,
) -> Result<Vec<Piece>, BooleanError> {
    let n = uses.len();
    let mut out = Vec::with_capacity(n + 2);
    for i in 0..n {
        let next = &uses[(i + 1) % n];
        let a =
            evaluate2(&uses[i].pcurve, uses[i].pspan.end).map_err(|_| BooleanError::Evaluation)?;
        let b = evaluate2(&next.pcurve, next.pspan.start).map_err(|_| BooleanError::Evaluation)?;
        out.push(uses[i].clone());
        let pa = axiolid_evaluate::surface::evaluate(surface, a.x, a.y)
            .map_err(|_| BooleanError::Evaluation)?;
        let pb = axiolid_evaluate::surface::evaluate(surface, b.x, b.y)
            .map_err(|_| BooleanError::Evaluation)?;
        // Ends beside each other in the parameters and in space: a share of the parameters
        // alone is half a metre on a plane charted from 5.6e6 away (#461).
        let slack = 1e-7 * (1.0 + a.x.abs().max(a.y.abs()));
        let reach = report::floored(tolerance).linear();
        if (a - b).length() <= slack && (pa - pb).length() <= reach {
            continue;
        }
        let (su, sv) = axiolid_evaluate::surface::partials(surface, a.x, a.y)
            .map_err(|_| BooleanError::Evaluation)?;
        let scale = 1.0 + sv.length();
        let pole = su.length() <= 1e-9 * scale
            && report::near(
                ToleranceDecisionKind::IncidentPoint,
                (pa - pb).length(),
                tolerance,
            );
        if !pole {
            // A gap that is not a pole: the loop winds round a seam with no
            // seam edge, which this split does not close.
            return Err(BooleanError::UnclosedSplit);
        }
        out.push(Piece {
            curve: Curve3::Line(axiolid_curve::Line3 {
                origin: pa,
                direction: axiolid_core::Vec3::ZERO,
            }),
            span: Interval::new(0.0, 1.0),
            pcurve: Curve2::Line(Line2 {
                origin: a,
                direction: b - a,
            }),
            pspan: Interval::new(0.0, 1.0),
            source: PieceSource::Collapsed,
        });
    }
    Ok(out)
}

/// Whether two section edges are the same stretch of curve, either way.
fn same_stretch(a: &SectionEdge, b: &SectionEdge, tolerance: Tolerance) -> bool {
    let gap = |p: Point3, q: Point3| (p - q).length();
    let mid = |e: &SectionEdge| evaluate3(&e.curve, 0.5 * (e.span.start + e.span.end));
    let (Ok(ma), Ok(mb)) = (mid(a), mid(b)) else {
        return false;
    };
    let residue = gap(a.start, b.start)
        .max(gap(a.end, b.end))
        .min(gap(a.start, b.end).max(gap(a.end, b.start)))
        .max(gap(ma, mb));
    report::near(ToleranceDecisionKind::MergedPoints, residue, tolerance)
}

/// Traced sections of the face's surface, one set per other surface, or
/// the fact that the trace could not be done (so it is not tried again).
#[derive(Default)]
struct Traces {
    done: Vec<(Surface, Option<Vec<axiolid_curve::ImplicitCurve2>>)>,
}

impl Traces {
    fn of(
        &mut self,
        surface: &Surface,
        other: &Surface,
        lo: Point2,
        hi: Point2,
    ) -> Result<&[axiolid_curve::ImplicitCurve2], BooleanError> {
        let index = match self.done.iter().position(|(s, _)| s == other) {
            Some(index) => index,
            None => {
                let curves =
                    axiolid_nurbs::trace_section_pcurves(surface, other, window(surface, lo, hi))
                        .ok();
                self.done.push((other.clone(), curves));
                self.done.len() - 1
            }
        };
        self.done[index]
            .1
            .as_deref()
            .ok_or(BooleanError::UnsupportedSplit)
    }
}

/// The pcurve on `surface` of an edge it shares with `other`, and its span the
/// way the edge runs.
#[cfg(feature = "form")]
pub(crate) fn pcurve_on(
    surface: &Surface,
    other: &Surface,
    section: &SectionEdge,
    lo: Point2,
    hi: Point2,
    tolerance: Tolerance,
) -> Result<(Curve2, Interval), BooleanError> {
    let mut traces = Traces::default();
    section_piece(surface, other, section, 0, lo, hi, &mut traces, tolerance)
        .map(|piece| (piece.pcurve, piece.pspan))
}

/// A section edge with its exact pcurve on `surface`.
///
/// On a seam the start's angle is ambiguous (`0` and `2 pi` name one
/// point), so each placement in the face's range is tried and the one whose
/// piece runs inside the range is kept.
#[allow(clippy::too_many_arguments)]
fn section_piece(
    surface: &Surface,
    other: &Surface,
    section: &SectionEdge,
    index: usize,
    lo: Point2,
    hi: Point2,
    traces: &mut Traces,
    tolerance: Tolerance,
) -> Result<Piece, BooleanError> {
    let closed_form = iso_curve(surface, &section.curve, tolerance)
        || matches!(
            (surface, &section.curve),
            (
                Surface::Plane(_),
                Curve3::Line(_) | Curve3::Circle(_) | Curve3::Ellipse(_)
            ) | (
                Surface::Cylinder(_) | Surface::EllipticalCylinder(_),
                Curve3::Line(_) | Curve3::Circle(_) | Curve3::Ellipse(_)
            )
        );
    if !closed_form {
        if let Some(piece) = own_piece(surface, section, index, lo, hi) {
            return Ok(piece);
        }
        return implicit_piece(surface, other, section, index, lo, hi, traces, tolerance);
    }
    // A start at a pole has no angle: read the piece a little way in.
    let first = match place(surface, section.start, lo, hi, tolerance) {
        Ok(p) => p,
        Err(_) => {
            let t = section.span.start + 0.01 * (section.span.end - section.span.start);
            let p = evaluate3(&section.curve, t).map_err(|_| BooleanError::Evaluation)?;
            place(surface, p, lo, hi, tolerance)?
        }
    };
    let slack = 1e-9 * (1.0 + lo.x.abs().max(hi.x.abs()));
    let mut candidates = vec![first];
    if periods(surface).0 {
        for shift in [TAU, -TAU] {
            let other_turn = Point2::new(first.x + shift, first.y);
            if other_turn.x >= lo.x - slack && other_turn.x <= hi.x + slack {
                candidates.push(other_turn);
            }
        }
    }
    let mut fallback = None;
    for start_uv in candidates {
        let piece = section_piece_from(surface, section, index, start_uv, tolerance)?;
        let mid = evaluate2(&piece.pcurve, 0.5 * (piece.pspan.start + piece.pspan.end))
            .map_err(|_| BooleanError::Evaluation)?;
        if mid.x >= lo.x - slack && mid.x <= hi.x + slack {
            return Ok(piece);
        }
        fallback.get_or_insert(piece);
    }
    fallback.ok_or(BooleanError::Evaluation)
}

/// The carrier a traced curve on `surface` is read on (ADR 0077), in the
/// surface's own parameterisation.
fn carrier_of(surface: &Surface) -> Option<axiolid_curve::Carrier> {
    Some(match surface {
        Surface::Plane(p) => axiolid_curve::Carrier::Plane(p.frame),
        Surface::Cylinder(c) => axiolid_curve::Carrier::Ruled(axiolid_curve::RuledCarrier {
            frame: c.frame,
            x_radius: c.radius,
            y_radius: c.radius,
            slope: 0.0,
        }),
        Surface::EllipticalCylinder(c) => {
            axiolid_curve::Carrier::Ruled(axiolid_curve::RuledCarrier {
                frame: c.frame,
                x_radius: c.semi_axis_x,
                y_radius: c.semi_axis_y,
                slope: 0.0,
            })
        }
        Surface::Cone(c) => axiolid_curve::Carrier::Ruled(axiolid_curve::RuledCarrier {
            frame: c.frame,
            x_radius: c.radius,
            y_radius: c.radius,
            slope: c.semi_angle.tan(),
        }),
        Surface::Sphere(s) => axiolid_curve::Carrier::Sphere {
            frame: s.frame,
            radius: s.radius,
        },
        Surface::Torus(t) => axiolid_curve::Carrier::Torus(axiolid_curve::TorusCarrier {
            frame: t.frame,
            major_radius: t.major_radius,
            minor_radius: t.minor_radius,
        }),
        // A B-spline carries a section of two B-splines in its own
        // parameters (ADR 0077).
        Surface::BSpline(b) => axiolid_curve::Carrier::Spline(Box::new(b.clone())),
        _ => return None,
    })
}

/// A traced section carried on this face's own surface: its pcurve is the
/// section's own implicit curve, which defines its points (the carrier at
/// the pcurve's point), moved by whole turns into the face's range. No
/// second trace is needed, and none could do better: a hole touching a
/// fillet where the fillet face ends has its double point on the face's
/// box, where a trace over that box is undecided (#249).
fn own_piece(
    surface: &Surface,
    section: &SectionEdge,
    index: usize,
    lo: Point2,
    hi: Point2,
) -> Option<Piece> {
    let Curve3::ImplicitSection(traced) = &section.curve else {
        return None;
    };
    if carrier_of(surface).as_ref() != Some(&traced.carrier) {
        return None;
    }
    let (pu, pv) = periods(surface);
    let middle = traced
        .curve
        .point(0.5 * (section.span.start + section.span.end))?;
    let into = |x: Scalar, a: Scalar, b: Scalar, periodic: bool| {
        if !periodic || (x >= a - 1e-9 && x <= b + 1e-9) {
            0.0
        } else {
            ((0.5 * (a + b) - x) / TAU).round() * TAU
        }
    };
    let pcurve = traced.curve.shifted(
        into(middle.x, lo.x, hi.x, pu),
        into(middle.y, lo.y, hi.y, pv),
    );
    Some(Piece {
        curve: section.curve.clone(),
        span: section.span,
        pcurve: Curve2::Implicit(pcurve),
        pspan: section.span,
        source: PieceSource::Section(index),
    })
}

/// A section edge's pcurve on an analytic face as its space curve read in
/// the face's parameters (`Curve2::Lifted`), sharing the edge's parameter;
/// the guide unwraps its angles into the face's range.
fn lifted_piece(
    surface: &Surface,
    section: &SectionEdge,
    index: usize,
    lo: Point2,
    hi: Point2,
    tolerance: Tolerance,
) -> Result<Piece, BooleanError> {
    let carrier = carrier_of(surface).ok_or(BooleanError::UnsupportedSplit)?;
    if let Curve3::PairSection(pair) = &section.curve {
        let first = pair.side(&carrier).ok_or(BooleanError::UnsupportedSplit)?;
        let (t0, t1) = (section.span.start, section.span.end);
        let n = 4 * pair.nodes.len();
        let mut guide = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let (a, b, _) = pair
                .solve(t0 + (t1 - t0) * i as Scalar / n as Scalar)
                .ok_or(BooleanError::Evaluation)?;
            guide.push(if first { a } else { b });
        }
        return Ok(Piece {
            curve: section.curve.clone(),
            span: section.span,
            pcurve: Curve2::Lifted(axiolid_curve::LiftedCurve2 {
                curve: Box::new(section.curve.clone()),
                carrier,
                start: t0,
                end: t1,
                guide,
            }),
            pspan: section.span,
            source: PieceSource::Section(index),
        });
    }
    let (pu, pv) = periods(surface);
    let n = 128;
    let (t0, t1) = (section.span.start, section.span.end);
    let mut guide: Vec<Point2> = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let t = t0 + (t1 - t0) * i as Scalar / n as Scalar;
        let p = evaluate3(&section.curve, t).map_err(|_| BooleanError::Evaluation)?;
        let (mut u, mut v) =
            locate(surface, p, report::floored(tolerance)).map_err(|_| BooleanError::Evaluation)?;
        if let Some(last) = guide.last() {
            if pu {
                u += ((last.x - u) / TAU).round() * TAU;
            }
            if pv {
                v += ((last.y - v) / TAU).round() * TAU;
            }
        }
        guide.push(Point2::new(u, v));
    }
    // Whole turns into the face's range, judged at the middle.
    let middle = guide[n / 2];
    let into = |x: Scalar, a: Scalar, b: Scalar, periodic: bool| {
        if !periodic || (x >= a - 1e-9 && x <= b + 1e-9) {
            0.0
        } else {
            ((0.5 * (a + b) - x) / TAU).round() * TAU
        }
    };
    let shift = Vec2::new(
        into(middle.x, lo.x, hi.x, pu),
        into(middle.y, lo.y, hi.y, pv),
    );
    for p in &mut guide {
        *p += shift;
    }
    Ok(Piece {
        curve: section.curve.clone(),
        span: section.span,
        pcurve: Curve2::Lifted(axiolid_curve::LiftedCurve2 {
            curve: Box::new(section.curve.clone()),
            carrier,
            start: t0,
            end: t1,
            guide,
        }),
        pspan: section.span,
        source: PieceSource::Section(index),
    })
}

/// The slope past which a cone is read as near flat: its two nappes then meet a plane along
/// its axis in branches closer than two ten-thousandths of the distance between their ends.
const NEAR_FLAT: Scalar = 1e4;

/// Whether a trace on a plane would have to tell the two nappes of a near-flat cone apart,
/// micrometres from each other over the whole face (#470). The section itself, traced on the
/// cone, is one of them.
fn nappes_nearly_touch(surface: &Surface, other: &Surface) -> bool {
    matches!(
        (surface, other),
        (Surface::Plane(_), Surface::Cone(cone)) if cone.semi_angle.tan().abs() > NEAR_FLAT
    )
}

/// A section edge's implicit pcurve (ADR 0077): the stretch of the other
/// surface's traced equation, in this face's parameters, from the edge's
/// start through its middle to its end.
#[allow(clippy::too_many_arguments)]
fn implicit_piece(
    surface: &Surface,
    other: &Surface,
    section: &SectionEdge,
    index: usize,
    lo: Point2,
    hi: Point2,
    traces: &mut Traces,
    tolerance: Tolerance,
) -> Result<Piece, BooleanError> {
    let uv = |p: Point3| -> Result<Point2, BooleanError> {
        let (u, v) =
            locate(surface, p, report::floored(tolerance)).map_err(|_| BooleanError::Evaluation)?;
        Ok(Point2::new(u, v))
    };
    let at = |f: Scalar| {
        evaluate3(
            &section.curve,
            section.span.start + f * (section.span.end - section.span.start),
        )
        .map_err(|_| BooleanError::Evaluation)
    };
    let closed = report::near(
        ToleranceDecisionKind::MergedPoints,
        (section.start - section.end).length(),
        tolerance,
    );
    if nappes_nearly_touch(surface, other) {
        return lifted_piece(surface, section, index, lo, hi, tolerance);
    }
    let curves = match traces.of(surface, other, lo, hi) {
        Ok(curves) => curves,
        // The other surface has no equation to read here (a B-spline), or
        // its trace here cannot be decided (branches nearly touching, read
        // far from the parameters' origin): the section's own space curve,
        // read on this face through its closed-form inverse.
        Err(BooleanError::UnsupportedSplit) => {
            return lifted_piece(surface, section, index, lo, hi, tolerance);
        }
        Err(e) => return Err(e),
    };
    let stretch = axiolid_nurbs::extract_stretch(
        curves,
        periods(surface),
        uv(section.start)?,
        [uv(at(1.0 / 3.0)?)?, uv(at(2.0 / 3.0)?)?],
        uv(section.end)?,
        closed,
    )
    .ok_or(BooleanError::UnsupportedSplit)?;
    // Whole turns into the face's own range, judged at the middle.
    let (pu, pv) = periods(surface);
    let middle = stretch
        .point(0.5 * stretch.end())
        .ok_or(BooleanError::Evaluation)?;
    let into = |x: Scalar, a: Scalar, b: Scalar, periodic: bool| {
        if !periodic || (x >= a - 1e-9 && x <= b + 1e-9) {
            return 0.0;
        }
        let k = ((0.5 * (a + b) - x) / TAU).round();
        k * TAU
    };
    let stretch = stretch.shifted(
        into(middle.x, lo.x, hi.x, pu),
        into(middle.y, lo.y, hi.y, pv),
    );
    let end = stretch.end();
    Ok(Piece {
        curve: section.curve.clone(),
        span: section.span,
        pcurve: Curve2::Implicit(stretch),
        pspan: Interval::new(0.0, end),
        source: PieceSource::Section(index),
    })
}

/// Whether a curve is an iso-curve of the surface -- a sphere's meridian or
/// latitude, a cone's ruling or circle about its axis, a torus's tube or
/// ring circle -- whose pcurve is a straight line, affine in the curve's own
/// parameter.
fn iso_curve(surface: &Surface, curve: &Curve3, tolerance: Tolerance) -> bool {
    let parallel = |a: axiolid_core::Vec3, b: axiolid_core::Vec3| {
        a.normalize().cross(b.normalize()).length() <= 1e-12
    };
    let off_axis =
        |p: Point3, o: Point3, z: axiolid_core::Vec3| (p - o).cross(z.normalize()).length();
    // The largest linear residue of the reading, or `None` where its
    // directions do not agree.
    let residue: Option<Scalar> = match (surface, curve) {
        (Surface::Sphere(sp), Curve3::Circle(c)) => {
            let n = c.frame.x.cross(c.frame.y);
            let meridian = (n.normalize().dot(sp.frame.z.normalize()).abs() <= 1e-12).then(|| {
                (c.frame.origin - sp.frame.origin)
                    .length()
                    .max((c.radius - sp.radius).abs())
            });
            let latitude = parallel(n, sp.frame.z)
                .then(|| off_axis(c.frame.origin, sp.frame.origin, sp.frame.z));
            least(meridian, latitude)
        }
        (Surface::Cone(k), Curve3::Line(l)) => {
            let slope = k.semi_angle.tan();
            let apex = k.frame.origin - k.frame.z.normalize() * (k.radius / slope);
            let d = l.direction.normalize();
            let axis = k.frame.z.normalize();
            ((d.dot(axis).abs() - k.semi_angle.cos().abs()).abs() <= 1e-12)
                .then(|| (apex - l.origin).cross(d).length())
        }
        (Surface::Cone(k), Curve3::Circle(c)) => {
            let n = c.frame.x.cross(c.frame.y);
            parallel(n, k.frame.z).then(|| off_axis(c.frame.origin, k.frame.origin, k.frame.z))
        }
        (Surface::Torus(t), Curve3::Circle(c)) => {
            let n = c.frame.x.cross(c.frame.y);
            let z = t.frame.z.normalize();
            let ring = parallel(n, z).then(|| off_axis(c.frame.origin, t.frame.origin, z));
            let d = c.frame.origin - t.frame.origin;
            let tube = (n.normalize().dot(z).abs() <= 1e-12).then(|| {
                d.dot(z)
                    .abs()
                    .max((d.length() - t.major_radius).abs())
                    .max((c.radius - t.minor_radius).abs())
            });
            least(ring, tube)
        }
        _ => None,
    };
    residue.is_some_and(|r| report::near(ToleranceDecisionKind::IsoCurve, r, tolerance))
}

/// The smaller of two optional residues.
fn least(a: Option<Scalar>, b: Option<Scalar>) -> Option<Scalar> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    }
}

/// The straight pcurve of an iso-curve piece, affine in the curve's
/// parameter: read at two interior points (clear of a pole at an end,
/// where the angle has no value) and extended linearly.
fn affine_pcurve(
    surface: &Surface,
    section: &SectionEdge,
    start_uv: Point2,
    tolerance: Tolerance,
) -> Result<(Curve2, Interval), BooleanError> {
    let (t0, t1) = (section.span.start, section.span.end);
    let (ta, tb) = (t0 + 0.25 * (t1 - t0), t0 + 0.75 * (t1 - t0));
    let (pu, pv) = periods(surface);
    let uv = |t: Scalar, near: Point2| -> Result<Point2, BooleanError> {
        let p = evaluate3(&section.curve, t).map_err(|_| BooleanError::Evaluation)?;
        let (mut u, mut v) =
            locate(surface, p, report::floored(tolerance)).map_err(|_| BooleanError::Evaluation)?;
        if pu {
            u += ((near.x - u) / TAU).round() * TAU;
        }
        if pv {
            v += ((near.y - v) / TAU).round() * TAU;
        }
        Ok(Point2::new(u, v))
    };
    let a = uv(ta, start_uv)?;
    // By way of the middle: of a whole turn the two are half a turn apart, and
    // rounding would say which way it goes (#123).
    let b = uv(tb, uv(0.5 * (t0 + t1), a)?)?;
    let direction = (b - a) / (tb - ta);
    if let Surface::Cone(c) = surface {
        // A ruling ends at the apex. Read a rounding past it, it would end
        // where the surface has no point (#559).
        let apex = -c.radius / c.semi_angle.tan();
        let [from, to] = [t0, t1].map(|t| a + direction * (t - ta));
        let there = |p: Point2| (p.y - apex).abs() <= report::rounding();
        if there(from) || there(to) {
            let onto = |p: Point2| Point2::new(p.x, if there(p) { apex } else { p.y });
            let (from, to) = (onto(from), onto(to));
            let line = Line2 {
                origin: from,
                direction: to - from,
            };
            return Ok((Curve2::Line(line), Interval::UNIT));
        }
    }
    Ok((
        Curve2::Line(Line2 {
            origin: a - direction * ta,
            direction,
        }),
        section.span,
    ))
}

/// [`section_piece`] with the start's parameters given.
fn section_piece_from(
    surface: &Surface,
    section: &SectionEdge,
    index: usize,
    start_uv: Point2,
    tolerance: Tolerance,
) -> Result<Piece, BooleanError> {
    let (pcurve, pspan) = match (surface, &section.curve) {
        _ if iso_curve(surface, &section.curve, tolerance) => {
            affine_pcurve(surface, section, start_uv, tolerance)?
        }
        (Surface::Plane(p), curve) => {
            let f = p.frame;
            let local = |q: Point3| Point2::new((q - f.origin).dot(f.x), (q - f.origin).dot(f.y));
            let dir = |d: axiolid_core::Vec3| Vec2::new(d.dot(f.x), d.dot(f.y));
            let pcurve = match curve {
                Curve3::Line(l) => Curve2::Line(Line2 {
                    origin: local(l.origin),
                    direction: dir(l.direction),
                }),
                Curve3::Circle(c) => Curve2::Ellipse(Ellipse2 {
                    frame: Frame2 {
                        origin: local(c.frame.origin),
                        x: dir(c.frame.x),
                        y: dir(c.frame.y),
                    },
                    semi_axis_x: c.radius,
                    semi_axis_y: c.radius,
                }),
                Curve3::Ellipse(e) => Curve2::Ellipse(Ellipse2 {
                    frame: Frame2 {
                        origin: local(e.frame.origin),
                        x: dir(e.frame.x),
                        y: dir(e.frame.y),
                    },
                    semi_axis_x: e.semi_axis_x,
                    semi_axis_y: e.semi_axis_y,
                }),
                _ => return Err(BooleanError::UnsupportedSplit),
            };
            // On a plane the pcurve shares the curve's parameter.
            (pcurve, section.span)
        }
        (Surface::Cylinder(c), Curve3::Line(l)) => {
            // A ruling: constant angle, height linear in the parameter.
            let pcurve = Curve2::Line(Line2 {
                origin: start_uv - Vec2::new(0.0, l.direction.dot(c.frame.z)) * section.span.start,
                direction: Vec2::new(0.0, l.direction.dot(c.frame.z)),
            });
            (pcurve, section.span)
        }
        (Surface::Cylinder(c), Curve3::Circle(circle)) => {
            // About the axis: constant height, angle turning with the
            // parameter one way or the other.
            let turn = circle.frame.x.cross(circle.frame.y).dot(c.frame.z).signum();
            let pcurve = Curve2::Line(Line2 {
                origin: start_uv - Vec2::new(turn, 0.0) * section.span.start,
                direction: Vec2::new(turn, 0.0),
            });
            (pcurve, section.span)
        }
        (Surface::Cylinder(c), Curve3::Ellipse(ellipse)) => {
            // A plane's oblique cut: v = mean + a cos u + b sin u, with the
            // angle itself as parameter. The plane is the ellipse's own.
            let n = ellipse.frame.x.cross(ellipse.frame.y);
            let nz = n.dot(c.frame.z);
            if nz == 0.0 {
                return Err(BooleanError::UnsupportedSplit);
            }
            let wave = Sinusoid2 {
                mean: n.dot(ellipse.frame.origin - c.frame.origin) / nz,
                cosine: -c.radius * n.dot(c.frame.x) / nz,
                sine: -c.radius * n.dot(c.frame.y) / nz,
            };
            let pcurve = Curve2::Sinusoid(wave);
            let span = angle_span(surface, section, start_uv.x, tolerance)?;
            (pcurve, span)
        }
        (Surface::EllipticalCylinder(c), Curve3::Line(l)) => {
            // A ruling (#287): constant angle, `v` linear in the parameter.
            let rise = l.direction.dot(c.frame.z);
            let pcurve = Curve2::Line(Line2 {
                origin: start_uv - Vec2::new(0.0, rise) * section.span.start,
                direction: Vec2::new(0.0, rise),
            });
            (pcurve, section.span)
        }
        (Surface::EllipticalCylinder(c), Curve3::Circle(_) | Curve3::Ellipse(_)) => {
            // A plane's cut (#287), circle or ellipse alike: the plane
            // `n . (p - q) = 0` through `S(u, v) = O + a cos u X +
            // b sin u Y + v Z` gives `v = mean + cosine cos u + sine sin u`
            // with the angle itself as parameter, as on a right cylinder.
            let (origin, n) = match &section.curve {
                Curve3::Circle(circle) => {
                    (circle.frame.origin, circle.frame.x.cross(circle.frame.y))
                }
                Curve3::Ellipse(ellipse) => {
                    (ellipse.frame.origin, ellipse.frame.x.cross(ellipse.frame.y))
                }
                _ => return Err(BooleanError::UnsupportedSplit),
            };
            let nz = n.dot(c.frame.z);
            if nz == 0.0 {
                return Err(BooleanError::UnsupportedSplit);
            }
            let wave = Sinusoid2 {
                mean: n.dot(origin - c.frame.origin) / nz,
                cosine: -c.semi_axis_x * n.dot(c.frame.x) / nz,
                sine: -c.semi_axis_y * n.dot(c.frame.y) / nz,
            };
            let span = angle_span(surface, section, start_uv.x, tolerance)?;
            (Curve2::Sinusoid(wave), span)
        }
        _ => return Err(BooleanError::UnsupportedSplit),
    };
    Ok(Piece {
        curve: section.curve.clone(),
        span: section.span,
        pcurve,
        pspan,
        source: PieceSource::Section(index),
    })
}

/// The angle span a section covers on a cylinder, unwrapped through its
/// midpoint from `start`.
fn angle_span(
    surface: &Surface,
    section: &SectionEdge,
    start: Scalar,
    tolerance: Tolerance,
) -> Result<Interval, BooleanError> {
    let at = |t: Scalar| -> Result<Scalar, BooleanError> {
        let p = evaluate3(&section.curve, t).map_err(|_| BooleanError::Evaluation)?;
        Ok(locate(surface, p, report::floored(tolerance))
            .map_err(|_| BooleanError::Evaluation)?
            .0)
    };
    let near = |raw: Scalar, reference: Scalar| raw + TAU * ((reference - raw) / TAU).round();
    let (t0, t1) = (section.span.start, section.span.end);
    let full = (t1 - t0).abs() >= TAU - 1e-12;
    let q1 = near(at(t0 + 0.25 * (t1 - t0))?, start);
    let q2 = near(at(t0 + 0.5 * (t1 - t0))?, q1);
    let q3 = near(at(t0 + 0.75 * (t1 - t0))?, q2);
    let end = if full {
        start + TAU * (q1 - start).signum()
    } else {
        near(at(t1)?, q3)
    };
    Ok(Interval::new(start, end))
}

/// A point's parameters on the surface, the angle shifted by whole turns
/// into the face's own range.
fn place(
    surface: &Surface,
    point: Point3,
    lo: Point2,
    hi: Point2,
    tolerance: Tolerance,
) -> Result<Point2, BooleanError> {
    let (mut u, mut v) =
        locate(surface, point, report::floored(tolerance)).map_err(|_| BooleanError::Evaluation)?;
    let (pu, pv) = periods(surface);
    let slack = 1e-9;
    let wrap = |x: &mut Scalar, a: Scalar, b: Scalar| {
        while *x < a - slack {
            *x += TAU;
        }
        while *x > b + slack {
            *x -= TAU;
        }
    };
    if pu {
        wrap(&mut u, lo.x, hi.x);
    }
    if pv {
        wrap(&mut v, lo.y, hi.y);
    }
    Ok(Point2::new(u, v))
}

/// Split one boundary use wherever a section ends strictly inside it.
fn split_use(
    surface: &Surface,
    piece: Piece,
    ends: &[Point3],
    tolerance: Tolerance,
) -> Result<Vec<Piece>, BooleanError> {
    let mut cuts: Vec<(Scalar, Scalar)> = Vec::new();
    let (lo, hi) = (
        piece.span.start.min(piece.span.end),
        piece.span.start.max(piece.span.end),
    );
    let slack = 1e-9 * (1.0 + lo.abs().max(hi.abs()));
    let near = |t: Scalar| crate::section::slack_at(&piece.curve, t, slack, tolerance);
    // A cut within tolerance of the piece's own ends, or of a cut already
    // taken, is that point: splitting there would leave a sliver whose
    // ends weld into one vertex (#228). The cut moves by at most the
    // caller's linear tolerance.
    let mut taken = Vec::with_capacity(ends.len() + 2);
    for t in [piece.span.start, piece.span.end] {
        taken.push(evaluate3(&piece.curve, t).map_err(|_| BooleanError::Evaluation)?);
    }
    for &point in ends {
        let nearest = taken
            .iter()
            .map(|q: &Point3| (point - *q).length())
            .fold(Scalar::INFINITY, Scalar::min);
        if report::near(ToleranceDecisionKind::MergedPoints, nearest, tolerance) {
            continue;
        }
        let Ok(t) = locate3(&piece.curve, point, report::floored(tolerance)) else {
            continue;
        };
        let t = if matches!(piece.curve, Curve3::Circle(_) | Curve3::Ellipse(_)) {
            [t - TAU, t, t + TAU, t + 2.0 * TAU]
                .into_iter()
                .find(|c| *c > lo + near(lo) && *c < hi - near(hi))
        } else {
            (t > lo + near(lo) && t < hi - near(hi)).then_some(t)
        };
        let Some(t) = t else { continue };
        let on = evaluate3(&piece.curve, t).map_err(|_| BooleanError::Evaluation)?;
        if !report::near(
            ToleranceDecisionKind::IncidentPoint,
            (on - point).length(),
            tolerance,
        ) {
            continue;
        }
        // The same point on the pcurve, through the surface's parameters.
        let (u, v) = locate(surface, point, report::floored(tolerance))
            .map_err(|_| BooleanError::Evaluation)?;
        let (pu, pv) = periods(surface);
        let turns: &[Scalar] = &[0.0, TAU, -TAU, 2.0 * TAU, -2.0 * TAU];
        let mut shifts = Vec::new();
        for &a in if pu { turns } else { &turns[..1] } {
            for &b in if pv { turns } else { &turns[..1] } {
                shifts.push((a, b));
            }
        }
        let mut found = None;
        for (du, dv) in shifts {
            if let Ok(p) = locate2(
                &piece.pcurve,
                Point2::new(u + du, v + dv),
                report::floored(tolerance),
            ) {
                let (plo, phi) = (
                    piece.pspan.start.min(piece.pspan.end),
                    piece.pspan.start.max(piece.pspan.end),
                );
                // A turn of the pcurve's own parameter is the same point
                // only on a pcurve periodic in it (a conic's angle, a
                // sinusoid over the face's angle); on a line it is another
                // point, which a face whose angles lie a turn away from
                // the surface inverse's (a reflected wall, #288) would
                // otherwise cut at. So a candidate must land where the edge
                // is cut, within what a pcurve and its edge may differ by.
                let lands = |c: Scalar| -> Result<bool, BooleanError> {
                    if c < plo - slack || c > phi + slack {
                        return Ok(false);
                    }
                    let at = evaluate2(&piece.pcurve, c).map_err(|_| BooleanError::Evaluation)?;
                    let back =
                        surface_point(surface, at.x, at.y).map_err(|_| BooleanError::Evaluation)?;
                    Ok((back - on).length() <= 2.0 * report::floored(tolerance).linear())
                };
                for c in [p - TAU, p, p + TAU] {
                    if lands(c)? {
                        found = Some(c);
                        break;
                    }
                }
                if found.is_some() {
                    break;
                }
            }
        }
        let p = found.ok_or(BooleanError::Evaluation)?;
        if !cuts.iter().any(|(c, _)| (c - t).abs() <= near(t)) {
            cuts.push((t, p));
            taken.push(on);
        }
    }
    if cuts.is_empty() {
        return Ok(vec![piece]);
    }
    let forward = piece.span.end >= piece.span.start;
    cuts.sort_by(|a, b| {
        let order = a.0.total_cmp(&b.0);
        if forward {
            order
        } else {
            order.reverse()
        }
    });
    let mut out = Vec::with_capacity(cuts.len() + 1);
    let (mut t0, mut p0) = (piece.span.start, piece.pspan.start);
    for (t, p) in cuts {
        out.push(Piece {
            span: Interval::new(t0, t),
            pspan: Interval::new(p0, p),
            ..piece.clone()
        });
        (t0, p0) = (t, p);
    }
    out.push(Piece {
        span: Interval::new(t0, piece.span.end),
        pspan: Interval::new(p0, piece.pspan.end),
        ..piece
    });
    Ok(out)
}

/// A directed use of a piece in the graph.
#[derive(Debug, Clone, Copy)]
struct Half {
    piece: usize,
    reversed: bool,
    from: usize,
    to: usize,
    /// Direction leaving `from`, and direction arriving at `to`.
    leave: Scalar,
    arrive: Scalar,
    /// Signed curvature in the running direction at `from` and at `to`,
    /// which orders pieces leaving a vertex in the same direction.
    bend_leave: Scalar,
    bend_arrive: Scalar,
    /// Points a small way along from `from` and back from `to`, at the
    /// fractions of [`PROBES`]: where two pieces leave a vertex with the
    /// same direction and bend (touching to third order or more), their
    /// chords to these points still part.
    probe_leave: [Point2; 3],
    probe_arrive: [Point2; 3],
}

/// Join every section end that meets no other piece to the nearest vertex within the tolerance
/// (#528, #529).
///
/// A section does not end inside a face: an end alone is one of two evaluations of a vertex
/// further apart in parameters than the slack that welds them. A section read as a circle is up
/// to the tolerance off the section it meets; two sections that meet 14 nanometres from a cone's
/// apex end radians apart by their rounding alone. Both are one point at the tolerance, and
/// reported so. Asked for only by the last cut, since a finer one may tell the two apart. A vertex at a pole is met there by the collapsed piece, at its own angle.
fn join_loose_ends(
    surface: &Surface,
    pieces: &[(Piece, bool)],
    vertices: &[(Point2, Point3)],
    ends: &mut [[usize; 2]],
    tolerance: Tolerance,
) -> Result<(), BooleanError> {
    let reach = report::floored(tolerance).linear();
    let mut met = vec![0_usize; vertices.len()];
    for &v in ends.iter().flatten() {
        met[v] += 1;
    }
    // The length of a unit step along `u` and along `v`.
    let steps = |p: Point2| -> Result<Vec2, BooleanError> {
        let (su, sv) = axiolid_evaluate::surface::partials(surface, p.x, p.y)
            .map_err(|_| BooleanError::Evaluation)?;
        Ok(Vec2::new(su.length(), sv.length()))
    };
    for index in 0..pieces.len() {
        for side in 0..2 {
            let loose = ends[index][side];
            if !pieces[index].1 || met[loose] != 1 {
                continue;
            }
            let (p, at) = vertices[loose];
            let mut nearest: Option<(Scalar, usize)> = None;
            for (i, &(q, b)) in vertices.iter().enumerate() {
                let gap = (b - at).length();
                let further = nearest.is_some_and(|(best, _)| gap >= best);
                if met[i] == 0 || ends[index].contains(&i) || gap > reach || further {
                    continue;
                }
                // Near on the surface too, not across a seam, a thin tube or a pole.
                let (here, there, off) = (steps(p)?, steps(q)?, (p - q).abs());
                let along = here.max(there) * off;
                let floor = report::rounding().max(1e-15 * (1.0 + here.y));
                let at_pole = here.x.min(there.x) <= floor;
                if off.x < PI && along.x + along.y <= PI * reach && (!at_pole || off.x <= 1e-7) {
                    nearest = Some((gap, i));
                }
            }
            if let Some((gap, i)) = nearest {
                report::near(ToleranceDecisionKind::MergedPoints, gap, tolerance);
                met[i] += 1;
                met[loose] = 0;
                ends[index][side] = i;
            }
        }
    }
    Ok(())
}

/// Fractions of a piece's span at which [`Half`] probes it from each end.
const PROBES: [Scalar; 3] = [1e-4, 1e-3, 1e-2];

fn directed(piece: &Piece, reversed: bool) -> Piece {
    if reversed {
        Piece {
            span: Interval::new(piece.span.end, piece.span.start),
            pspan: Interval::new(piece.pspan.end, piece.pspan.start),
            ..piece.clone()
        }
    } else {
        piece.clone()
    }
}

fn angle_of(v: Vec2) -> Scalar {
    v.y.atan2(v.x)
}

/// Tangent direction of a piece in parameters at one of its ends, in the
/// piece's own running direction.
fn tangent(piece: &Piece, at_start: bool) -> Result<Vec2, BooleanError> {
    let p = if at_start {
        piece.pspan.start
    } else {
        piece.pspan.end
    };
    let d = derivative2(&piece.pcurve, p).map_err(|_| BooleanError::Evaluation)?;
    let sign = if piece.pspan.end >= piece.pspan.start {
        1.0
    } else {
        -1.0
    };
    Ok(d * sign)
}

/// Signed curvature of a piece in parameters at one of its ends, in the
/// piece's running direction.
fn bend(piece: &Piece, at_start: bool) -> Result<Scalar, BooleanError> {
    let p = if at_start {
        piece.pspan.start
    } else {
        piece.pspan.end
    };
    let d = derivative2(&piece.pcurve, p).map_err(|_| BooleanError::Evaluation)?;
    let dd = second_derivative2(&piece.pcurve, p).map_err(|_| BooleanError::Evaluation)?;
    let speed = d.length();
    if speed == 0.0 {
        return Err(BooleanError::Evaluation);
    }
    // Reversing the parameter keeps d x dd's magnitude but flips its sign.
    let sign = if piece.pspan.end >= piece.pspan.start {
        1.0
    } else {
        -1.0
    };
    Ok(sign * (d.x * dd.y - d.y * dd.x) / (speed * speed * speed))
}

fn trace(
    surface: &Surface,
    pieces: &[(Piece, bool)],
    to_poles: &[(Point2, Point2)],
    tolerance: Tolerance,
) -> Result<Vec<Region>, BooleanError> {
    // Weld piece ends in parameters, where they also lie within the
    // tolerance in space: the relative slack in parameters is bookkeeping
    // for one vertex's evaluations, but across a long angle range it can
    // reach further on the surface than the tolerance, and two vertices
    // [`split_use`] keeps apart (cuts a few micrometres apart under a
    // micrometre tolerance, #332) must stay apart here too.
    let reach = report::floored(tolerance).linear();
    let mut vertices: Vec<(Point2, Point3)> = Vec::new();
    let mut vertex = |p: Point2| -> Result<usize, BooleanError> {
        let read = to_poles.iter().find(|(end, _)| *end == p);
        let p = read.map_or(p, |(_, pole)| *pole);
        let slack = 1e-7 * (1.0 + p.x.abs().max(p.y.abs()));
        let at = surface_point(surface, p.x, p.y).map_err(|_| BooleanError::Evaluation)?;
        if let Some(i) = vertices
            .iter()
            .position(|(q, b)| (*q - p).length() <= slack && (*b - at).length() <= reach)
        {
            return Ok(i);
        }
        vertices.push((p, at));
        Ok(vertices.len() - 1)
    };
    let mut ends = Vec::with_capacity(pieces.len());
    for (piece, _) in pieces {
        let at = |t| evaluate2(&piece.pcurve, t).map_err(|_| BooleanError::Evaluation);
        let (a, b) = (at(piece.pspan.start)?, at(piece.pspan.end)?);
        ends.push([vertex(a)?, vertex(b)?]);
    }
    if report::reads_what_is_refused() {
        join_loose_ends(surface, pieces, &vertices, &mut ends, tolerance)?;
    }
    let mut halves = Vec::new();
    for (index, (piece, both_ways)) in pieces.iter().enumerate() {
        let [va, vb] = ends[index];
        let leave = angle_of(tangent(piece, true)?);
        let arrive = angle_of(tangent(piece, false)?);
        let (bend_leave, bend_arrive) = (bend(piece, true)?, bend(piece, false)?);
        let (t0, t1) = (piece.pspan.start, piece.pspan.end);
        let probe = |f: Scalar| -> Result<Point2, BooleanError> {
            evaluate2(&piece.pcurve, t0 + (t1 - t0) * f).map_err(|_| BooleanError::Evaluation)
        };
        let near_start = [probe(PROBES[0])?, probe(PROBES[1])?, probe(PROBES[2])?];
        let near_end = [
            probe(1.0 - PROBES[0])?,
            probe(1.0 - PROBES[1])?,
            probe(1.0 - PROBES[2])?,
        ];
        halves.push(Half {
            piece: index,
            reversed: false,
            from: va,
            to: vb,
            leave,
            arrive,
            bend_leave,
            bend_arrive,
            probe_leave: near_start,
            probe_arrive: near_end,
        });
        if *both_ways {
            halves.push(Half {
                piece: index,
                reversed: true,
                from: vb,
                to: va,
                leave: arrive + PI,
                arrive: leave + PI,
                bend_leave: -bend_arrive,
                bend_arrive: -bend_leave,
                probe_leave: near_end,
                probe_arrive: near_start,
            });
        }
    }

    // Walk every loop.
    let mut used = vec![false; halves.len()];
    let mut loops: Vec<Vec<usize>> = Vec::new();
    for first in 0..halves.len() {
        if used[first] {
            continue;
        }
        let mut walk = Vec::new();
        let mut current = first;
        loop {
            if used[current] {
                if current == first {
                    break;
                }
                return Err(BooleanError::UnclosedSplit);
            }
            used[current] = true;
            walk.push(current);
            let here = halves[current];
            // Back along the arriving piece, then the first outgoing half
            // clockwise from there. Pieces leaving in one direction are
            // ordered a little way out, by how they bend: a piece bending
            // left of another lies clockwise-first from `back`.
            let back = here.arrive + PI;
            let back_bend = -here.bend_arrive;
            let at = vertices[here.to].0;
            // Third order: how far clockwise from the arriving piece's chord
            // a candidate's chord turns, a small way out.
            let chord_turns = |c: &Half| -> [Scalar; 3] {
                [0, 1, 2].map(|k| {
                    let (b, o) = (here.probe_arrive[k] - at, c.probe_leave[k] - at);
                    (angle_of(b) - angle_of(o)).rem_euclid(TAU)
                })
            };
            let mut keyed: Vec<((Scalar, Scalar), usize)> = Vec::new();
            for (index, candidate) in halves.iter().enumerate() {
                if candidate.from != here.to {
                    continue;
                }
                let is_twin = candidate.piece == here.piece && candidate.reversed != here.reversed;
                let turn = (back - candidate.leave).rem_euclid(TAU);
                // Second order: the turn a small step out is about
                // `turn + (back_bend - bend) * step`.
                let delta = back_bend - candidate.bend_leave;
                let key = if is_twin {
                    (TAU, Scalar::INFINITY)
                } else if !(1e-9..=TAU - 1e-9).contains(&turn) {
                    if delta.abs() <= 1e-9 * (1.0 + back_bend.abs()) {
                        // Leaving back along the arriving piece, bending
                        // alike: its chord a small way out says which side.
                        let c = chord_turns(candidate);
                        let Some(t) = c.into_iter().find(|t| *t > 1e-12 && *t < TAU - 1e-12) else {
                            return Err(BooleanError::TangentSplit);
                        };
                        keyed.push(((if t < PI { t.min(1e-10) } else { TAU }, t), index));
                        continue;
                    }
                    if delta > 0.0 {
                        (0.0, delta)
                    } else {
                        (TAU, delta)
                    }
                } else {
                    (turn, delta)
                };
                keyed.push((key, index));
            }
            let same_turn = |x: Scalar, y: Scalar| (x - y).abs() < 1e-9;
            let same_bend =
                |x: Scalar, y: Scalar| (x - y).abs() <= 1e-9 * (1.0 + x.abs().min(1e12));
            // Tied in direction and bend: the chords a small way out, at the
            // smallest step where they part.
            let chords = |a: usize, b: usize| -> core::cmp::Ordering {
                let (ca, cb) = (chord_turns(&halves[a]), chord_turns(&halves[b]));
                for k in 0..3 {
                    if (ca[k] - cb[k]).abs() > 1e-12 {
                        return ca[k].total_cmp(&cb[k]);
                    }
                }
                core::cmp::Ordering::Equal
            };
            let order = |x: &((Scalar, Scalar), usize), y: &((Scalar, Scalar), usize)| {
                let ((xt, xb), (yt, yb)) = (x.0, y.0);
                if !same_turn(xt, yt) {
                    xt.total_cmp(&yt)
                } else if !same_bend(xb, yb) {
                    xb.total_cmp(&yb)
                } else {
                    chords(x.1, y.1)
                }
            };
            keyed.sort_by(order);
            if let [first_entry, second_entry, ..] = keyed.as_slice() {
                let ((ft, fb), (st, sb)) = (first_entry.0, second_entry.0);
                if same_turn(ft, st)
                    && same_bend(fb, sb)
                    && ft < TAU
                    && chords(first_entry.1, second_entry.1) == core::cmp::Ordering::Equal
                {
                    return Err(BooleanError::TangentSplit);
                }
            }
            let best = keyed.first().copied();
            current = best.ok_or(BooleanError::UnclosedSplit)?.1;
        }
        loops.push(walk);
    }

    // Loops as pieces, with signed areas.
    let as_pieces = |walk: &[usize]| -> Vec<Piece> {
        walk.iter()
            .map(|&h| directed(&pieces[halves[h].piece].0, halves[h].reversed))
            .collect()
    };
    // A line of contact that ends inside the face is walked there and back.
    // It encloses nothing, and the sign of its area is rounding (#553).
    let there_and_back = |walk: &[usize]| {
        let back = |h: usize| {
            let is_twin = |&o: &usize| {
                halves[o].piece == halves[h].piece && halves[o].reversed != halves[h].reversed
            };
            walk.iter().any(is_twin)
        };
        walk.iter().all(|&h| back(h))
    };
    let mut outers: Vec<(Vec<Piece>, Scalar, Vec<Point2>)> = Vec::new();
    let mut holes: Vec<(Vec<Piece>, Vec<Point2>)> = Vec::new();
    for walk in &loops {
        let loop_pieces = as_pieces(walk);
        let polygon = sample(&loop_pieces)?;
        let area = shoelace(&polygon);
        if area > 0.0 && !there_and_back(walk) {
            outers.push((loop_pieces, area, polygon));
        } else {
            holes.push((loop_pieces, polygon));
        }
    }
    let mut regions: Vec<Region> = outers
        .iter()
        .map(|(pieces, _, _)| Region {
            outer: pieces.clone(),
            holes: Vec::new(),
            against: false,
        })
        .collect();
    for (hole, polygon) in holes {
        // A point just left of the hole's boundary, on the owner's side (a
        // hole runs clockwise): a point on the boundary itself would also
        // read as inside the region the same curve bounds from within.
        let piece = &hole[0];
        let t = 0.5 * (piece.pspan.start + piece.pspan.end);
        let at = evaluate2(&piece.pcurve, t).map_err(|_| BooleanError::Evaluation)?;
        let mut d = derivative2(&piece.pcurve, t).map_err(|_| BooleanError::Evaluation)?;
        if piece.pspan.end < piece.pspan.start {
            d = -d;
        }
        let size = {
            let (mut lo, mut hi) = (polygon[0], polygon[0]);
            for p in &polygon {
                lo = lo.min(*p);
                hi = hi.max(*p);
            }
            (hi - lo).length()
        };
        let left = Vec2::new(-d.y, d.x).normalize_or_zero();
        // As near it as its rounding allows, then farther: the strip between a hole and the
        // boundary round it can be a sliver, and what lies across it is another region (#457).
        // `at` is a corner of the hole's polygon, so the nearest probe is on its outer side.
        let rounded = 64.0 * Scalar::EPSILON * at.abs().max_element();
        let steps = [1e-12, 1e-9, 1e-6].map(|share| rounded.max(share * size.max(1e-9)));
        let owner = steps
            .into_iter()
            .find_map(|step| {
                let probe = at + left * step;
                outers
                    .iter()
                    .enumerate()
                    .filter(|(_, (_, _, outer))| inside_polygon(outer, probe))
                    .min_by(|a, b| a.1 .1.total_cmp(&b.1 .1))
                    .map(|(index, _)| index)
            })
            .ok_or(BooleanError::UnclosedSplit)?;
        regions[owner].holes.push(hole);
    }
    Ok(regions)
}

/// Dense points around a loop, for its area sign and containment only.
fn sample(pieces: &[Piece]) -> Result<Vec<Point2>, BooleanError> {
    let mut out = Vec::new();
    for piece in pieces {
        for i in 0..32 {
            let p = piece.pspan.start + (piece.pspan.end - piece.pspan.start) * i as Scalar / 32.0;
            out.push(evaluate2(&piece.pcurve, p).map_err(|_| BooleanError::Evaluation)?);
        }
    }
    Ok(out)
}

fn shoelace(polygon: &[Point2]) -> Scalar {
    let mut area = 0.0;
    for i in 0..polygon.len() {
        let (p, q) = (polygon[i], polygon[(i + 1) % polygon.len()]);
        area += p.x * q.y - q.x * p.y;
    }
    0.5 * area
}

pub(crate) fn inside_polygon(polygon: &[Point2], p: Point2) -> bool {
    let mut inside = false;
    for i in 0..polygon.len() {
        let (a, b) = (polygon[i], polygon[(i + 1) % polygon.len()]);
        if (a.y > p.y) != (b.y > p.y) {
            let x = a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x);
            if x > p.x {
                inside = !inside;
            }
        }
    }
    inside
}

#[cfg(test)]
mod tests {
    use super::*;
    use axiolid_core::{Frame3, Vec3};
    use axiolid_curve::Line3;
    use axiolid_surface::{Plane, Sphere};
    use core::f64::consts::FRAC_PI_2;

    const WORLD: Frame3 = Frame3 {
        origin: Point3::ZERO,
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    };

    /// A piece straight in the parameters; its curve is not read here.
    fn piece(from: (Scalar, Scalar), to: (Scalar, Scalar), source: PieceSource) -> Piece {
        let (from, to) = (Point2::from(from), Point2::from(to));
        Piece {
            curve: Curve3::Line(Line3 {
                origin: Point3::ZERO,
                direction: Vec3::X,
            }),
            span: Interval::new(0.0, 1.0),
            pcurve: Curve2::Line(Line2 {
                origin: from,
                direction: to - from,
            }),
            pspan: Interval::new(0.0, 1.0),
            source,
        }
    }

    fn unit_sphere() -> Surface {
        Surface::Sphere(Sphere {
            frame: WORLD,
            radius: 1.0,
        })
    }

    /// Where the pieces' ends are joined to, and how far the report says they moved.
    fn joined(
        surface: &Surface,
        vertices: &[(Scalar, Scalar)],
        ends: &[[usize; 2]],
    ) -> (Vec<[usize; 2]>, Scalar) {
        let session = report::open(&[], Tolerance::METRE);
        let vertices: Vec<(Point2, Point3)> = vertices
            .iter()
            .map(|&(u, v)| (Point2::new(u, v), surface_point(surface, u, v).unwrap()))
            .collect();
        let section = piece((0.0, 0.0), (1.0, 0.0), PieceSource::Section(0));
        let pieces = vec![(section, true); ends.len()];
        let mut ends = ends.to_vec();
        join_loose_ends(surface, &pieces, &vertices, &mut ends, Tolerance::METRE).unwrap();
        (ends, session.finish().unwrap().linear())
    }

    #[test]
    fn a_loose_end_joins_the_nearest_vertex_and_says_how_far() {
        let plane = Surface::Plane(Plane { frame: WORLD });
        // Vertex 3 ends one section; 1 and 2 are beside it, the farther first. Both are met.
        let at = [
            (0.0, 0.0),
            (1.0 + 6e-7, 0.0),
            (1.0 - 3e-7, 0.0),
            (1.0, 0.0),
            (1.0, 2.0),
        ];
        let ends = [[0, 3], [1, 4], [2, 4], [1, 0], [2, 0]];
        let (joined_to, moved) = joined(&plane, &at, &ends);
        assert_eq!(joined_to, [[0, 2], [1, 4], [2, 4], [1, 0], [2, 0]]);
        assert!((moved - 3e-7).abs() < 1e-15, "{moved:e}");

        // Met by another piece, however near the others are, it stays, and nothing is read.
        let met = [[0, 3], [1, 4], [2, 4], [1, 0], [2, 0], [3, 4]];
        assert_eq!(joined(&plane, &at, &met), (met.to_vec(), 0.0));
        // Nor is a vertex farther than the tolerance taken.
        let far = [(0.0, 0.0), (1.0, 0.0), (1.0 + 2e-6, 0.0), (1.0, 2.0)];
        let ends = [[0, 1], [2, 3], [2, 0], [3, 0]];
        assert_eq!(joined(&plane, &far, &ends), (ends.to_vec(), 0.0));
    }

    #[test]
    fn beside_a_pole_ends_join_round_it_but_not_across_the_seam() {
        let sphere = unit_sphere();
        let v = FRAC_PI_2 - 2e-7;
        // A radian apart, two tenths of a micrometre from the pole: one point.
        let ends = [[0, 1], [2, 0]];
        let (joined_to, moved) = joined(&sphere, &[(0.0, 0.0), (1.0, v), (2.0, v)], &ends);
        assert_eq!(joined_to, [[0, 2], [2, 0]]);
        assert!(moved > 1e-7 && moved < 2.1e-7, "{moved:e}");
        // On either side of the seam they are the ends of its two uses.
        let seam = [(3.0, 0.0), (0.01, v), (TAU - 0.01, v)];
        assert_eq!(joined(&sphere, &seam, &ends), (ends.to_vec(), 0.0));
        // At the pole itself each angle is a vertex of its own.
        let at_pole = [(0.0, 0.0), (1.0, FRAC_PI_2), (2.0, FRAC_PI_2)];
        assert_eq!(joined(&sphere, &at_pole, &ends), (ends.to_vec(), 0.0));
    }

    #[test]
    fn a_lone_end_beside_a_pole_is_at_it_unless_a_corner_is_there() {
        let sphere = unit_sphere();
        let near = FRAC_PI_2 - 5e-7;
        let end = Point2::new(1.0, near);
        let read = |corner: Option<(Scalar, Scalar)>, last: bool| {
            let session = report::open(&[], Tolerance::METRE);
            if last {
                assert!(session.retry_reading_what_is_refused(Tolerance::METRE));
            }
            let pole = (0.0, FRAC_PI_2);
            let mut pieces = vec![
                (
                    piece((1.0, 0.0), (1.0, near), PieceSource::Section(0)),
                    true,
                ),
                (piece(pole, (TAU, pole.1), PieceSource::Collapsed), false),
            ];
            // Any edge will do for a boundary piece that starts at the corner.
            let edge = {
                let mut brep = axiolid_topology::BRep::<(), (), ()>::default();
                let vertex = brep.add_vertex(axiolid_topology::Vertex {
                    position: Point3::ZERO,
                });
                brep.add_edge(axiolid_topology::Edge {
                    start: vertex,
                    end: vertex,
                    curve: None,
                })
            };
            pieces.extend(
                corner.map(|at| (piece(at, (4.0, 0.0), PieceSource::Boundary(edge)), false)),
            );
            let ends = [Point2::new(1.0, 0.0), end];
            let found = ends_read_on_poles(&sphere, &pieces, &ends, Tolerance::METRE).unwrap();
            (found, session.finish().unwrap().linear())
        };
        let (found, moved) = read(None, true);
        assert_eq!(found, [(end, Point2::new(1.0, FRAC_PI_2))]);
        assert!((moved - 5e-7).abs() < 1e-12, "{moved:e}");
        // A corner of the boundary beside it is where it ends instead.
        assert_eq!(read(Some((1.4, near)), true), (Vec::new(), 0.0));
        // And no cut but the last reads it so.
        assert_eq!(read(None, false), (Vec::new(), 0.0));
    }
}
