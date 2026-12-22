//! Evaluation of arc-length chains ([`Chain2`]).
//!
//! A chain's parameter is cumulative arc length. Each piece is evaluated in
//! its own local frame and placed rigidly at the end of the one before it,
//! so reading a point resolves every earlier piece's end first:
//!
//! - an [`ChainPiece2::Intrinsic`] piece through [`intrinsic_point`] and
//!   [`intrinsic_tangent`]: heading exact, position Gauss-Legendre
//!   quadrature, as for [`Curve2::Intrinsic`];
//! - a [`ChainPiece2::Parametric`] piece through the arc-length inverse of
//!   [`crate::arc_parameter`]: the curve parameter whose arc length from
//!   `start` is the distance asked for, to [`ARC_LENGTH_TOLERANCE`]
//!   relative.
//!
//! # Accuracy contract
//!
//! A point at distance `s` is the exact chain's point at a distance within
//! `ARC_LENGTH_TOLERANCE * max(1, piece length)` of `s` on each parametric
//! piece it crosses, and within the intrinsic quadrature's accuracy on each
//! intrinsic piece (machine precision on the closed forms it is pinned
//! against, ADR 0060). The tangent is the exact unit tangent at that point:
//! a parametric curve's derivative or an intrinsic piece's closed-form
//! heading. Positions after a parametric piece carry its end error, rotated
//! by the remaining placement; nothing is re-fitted.
//!
//! # Refused by name
//!
//! A malformed chain (no pieces, a non-finite or degenerate start frame, a
//! non-finite or non-positive length, a malformed curvature law), a
//! parametric piece that does not start at its local origin with tangent
//! `+x` within [`PIECE_FRAME_TOLERANCE`], a piece longer than its curve
//! (named with the arc length available), and a distance outside
//! `[0, length]`.

use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Frame2, Point2, Scalar, Vec2};
use axiolid_curve::{Chain2, ChainPiece2, CurvatureLaw, Curve2, Intrinsic2};

use crate::arc_length::{intrinsic_point, intrinsic_tangent};
use crate::arc_parameter::{parameter_at_arc_length2, ARC_LENGTH_TOLERANCE};
use crate::curve::{derivative2, evaluate2};

/// How far a parametric piece's curve may sit from its local frame at its
/// start parameter: `PIECE_FRAME_TOLERANCE * max(1, length)` from the
/// origin, and `PIECE_FRAME_TOLERANCE` radians from `+x`.
pub const PIECE_FRAME_TOLERANCE: Scalar = 1e-9;

fn invalid(detail: String) -> GeomError {
    GeomError::InvalidInput(detail)
}

/// Where a piece starts, in the chain's start-frame coordinates: its origin
/// and its unit `+x` direction.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Placement {
    pub(crate) origin: Vec2,
    pub(crate) x: Vec2,
}

impl Placement {
    pub(crate) const IDENTITY: Self = Self {
        origin: Vec2::ZERO,
        x: Vec2::X,
    };

    pub(crate) fn turn(&self, v: Vec2) -> Vec2 {
        Vec2::new(
            self.x.x * v.x - self.x.y * v.y,
            self.x.y * v.x + self.x.x * v.y,
        )
    }

    pub(crate) fn place(&self, p: Vec2) -> Vec2 {
        self.origin + self.turn(p)
    }
}

/// The identity frame an intrinsic piece is integrated in.
pub(crate) fn local_frame() -> Frame2 {
    Frame2 {
        origin: Point2::ZERO,
        x: Vec2::X,
        y: Vec2::Y,
    }
}

pub(crate) fn unit(v: Vec2, what: &str) -> GeomResult<Vec2> {
    let length = v.length();
    if !(length.is_finite() && length > 0.0) {
        return Err(GeomError::Degenerate(format!(
            "{what} has no tangent direction"
        )));
    }
    Ok(v / length)
}

/// Refuse a structurally malformed chain, naming the piece at fault.
pub(crate) fn check_well_formed(chain: &Chain2) -> GeomResult<()> {
    if chain.pieces.is_empty() {
        return Err(invalid("arc-length chain has no pieces".into()));
    }
    let frame = &chain.start;
    if !(frame.origin.is_finite() && frame.x.is_finite() && frame.y.is_finite())
        || frame.x.perp_dot(frame.y) == 0.0
    {
        return Err(invalid(
            "arc-length chain start frame must be finite with independent axes".into(),
        ));
    }
    for (index, piece) in chain.pieces.iter().enumerate() {
        let length = piece.length();
        if !(length.is_finite() && length > 0.0) {
            return Err(invalid(format!(
                "arc-length chain piece {index} has length {length}; it must be finite and positive"
            )));
        }
        match piece {
            ChainPiece2::Intrinsic { curvature, .. } if !curvature.is_well_formed() => {
                return Err(invalid(format!(
                    "arc-length chain piece {index} has a malformed curvature law"
                )));
            }
            ChainPiece2::Parametric { start, .. } if !start.is_finite() => {
                return Err(invalid(format!(
                    "arc-length chain piece {index} has a non-finite start parameter"
                )));
            }
            _ => {}
        }
    }
    if !chain.is_well_formed() {
        return Err(invalid("arc-length chain is malformed".into()));
    }
    Ok(())
}

/// A parametric piece's curve must start at its local origin with tangent
/// `+x`: the chain places it rigidly and never moves it there.
pub(crate) fn check_local_start(
    index: usize,
    curve: &Curve2,
    start: Scalar,
    length: Scalar,
) -> GeomResult<()> {
    let origin = evaluate2(curve, start)?;
    let tangent = unit(derivative2(curve, start)?, "chain piece curve")?;
    let offset = Vec2::new(origin.x, origin.y).length();
    let angle = tangent.y.atan2(tangent.x).abs();
    if offset > PIECE_FRAME_TOLERANCE * length.max(1.0) || angle > PIECE_FRAME_TOLERANCE {
        return Err(invalid(format!(
            "arc-length chain piece {index} does not start at its local origin with tangent +x \
             (offset {offset}, tangent angle {angle} rad)"
        )));
    }
    Ok(())
}

/// Point and unit tangent of one piece at local arc length `s`, in the
/// piece's local frame.
fn piece_local(index: usize, piece: &ChainPiece2, s: Scalar) -> GeomResult<(Vec2, Vec2)> {
    match piece {
        ChainPiece2::Intrinsic { curvature, length } => {
            let curve = Intrinsic2::new(local_frame(), curvature.clone(), *length);
            let p = intrinsic_point(&curve, s)?;
            Ok((Vec2::new(p.x, p.y), intrinsic_tangent(&curve, s)?))
        }
        ChainPiece2::Parametric {
            curve,
            start,
            length,
        } => {
            check_local_start(index, curve, *start, *length)?;
            // The end is checked on every read, so a piece longer than its
            // curve is refused wherever the chain is read, not only past it.
            let end = parameter_at_arc_length2(curve, *start, *length).map_err(|error| {
                invalid(format!(
                    "arc-length chain piece {index} asks for arc length {length} from parameter \
                     {start}: {error}"
                ))
            })?;
            let u = if s == *length {
                end
            } else {
                parameter_at_arc_length2(curve, *start, s)?
            };
            let p = evaluate2(curve, u)?;
            Ok((
                Vec2::new(p.x, p.y),
                unit(derivative2(curve, u)?, "chain piece curve")?,
            ))
        }
        _ => Err(GeomError::Unsupported {
            backend: axiolid_contracts::BackendId::new("axiolid-evaluate"),
            operation: axiolid_contracts::Operation::CurveEvaluation,
        }),
    }
}

/// The piece at distance `s` and its local distance, `s` read as the end
/// where it is a rounding step past it. The pieces before it are not read.
fn locate_piece(chain: &Chain2, s: Scalar) -> GeomResult<(usize, Scalar)> {
    check_well_formed(chain)?;
    piece_of(chain, s)
}

/// [`locate_piece`] of a chain already checked.
fn piece_of(chain: &Chain2, s: Scalar) -> GeomResult<(usize, Scalar)> {
    if !s.is_finite() {
        return Err(invalid(
            "distance along an arc-length chain must be finite".into(),
        ));
    }
    let total = chain
        .length()
        .ok_or_else(|| invalid("arc-length chain has no finite length".into()))?;
    // A distance a rounding step past the end is the end.
    let s = if s > total && s <= total + ARC_LENGTH_TOLERANCE * total.max(1.0) {
        total
    } else {
        s
    };
    let Some((index, _, local)) = chain.piece_at(s) else {
        return Err(invalid(format!(
            "distance {s} is outside the arc-length chain [0, {total}]"
        )));
    };
    Ok((index, local))
}

/// The piece at distance `s`, its local distance, and its placement.
fn locate(chain: &Chain2, s: Scalar) -> GeomResult<(usize, Scalar, Placement)> {
    let (index, local) = locate_piece(chain, s)?;
    let mut placement = Placement::IDENTITY;
    for (before, piece) in chain.pieces[..index].iter().enumerate() {
        placement = next_placement(before, piece, placement)?;
    }
    Ok((index, local, placement))
}

/// Where the piece after `piece`, placed at `placement`, starts.
fn next_placement(
    index: usize,
    piece: &ChainPiece2,
    placement: Placement,
) -> GeomResult<Placement> {
    let (end, tangent) = piece_local(index, piece, piece.length())?;
    Ok(Placement {
        origin: placement.place(end),
        x: unit(placement.turn(tangent), "chain join")?,
    })
}

/// A chain whose placements are walked once, up to an end, so that every
/// point read after that costs its own piece only (#487). The points are
/// [`chain_point`]'s, bit for bit.
#[derive(Debug, Clone)]
pub(crate) struct PlacedChain<'a> {
    chain: &'a Chain2,
    placements: Vec<Placement>,
}

impl<'a> PlacedChain<'a> {
    /// The chain read over `[0, end]`.
    ///
    /// # Errors
    ///
    /// Whatever [`chain_point`] refuses the placement at `end` for.
    pub(crate) fn new(chain: &'a Chain2, end: Scalar) -> GeomResult<Self> {
        let (last, _) = locate_piece(chain, end)?;
        let mut placements = Vec::with_capacity(last + 1);
        placements.push(Placement::IDENTITY);
        for (index, piece) in chain.pieces[..last].iter().enumerate() {
            placements.push(next_placement(index, piece, placements[index])?);
        }
        Ok(Self { chain, placements })
    }

    /// [`chain_point`] at `s`.
    pub(crate) fn point(&self, s: Scalar) -> GeomResult<Point2> {
        let (index, local) = piece_of(self.chain, s)?;
        match self.placements.get(index) {
            Some(&placement) => placed_point(self.chain, index, local, placement),
            None => chain_point(self.chain, s),
        }
    }
}

fn to_world(frame: &Frame2, v: Vec2) -> Vec2 {
    Vec2::new(
        frame.x.x * v.x + frame.y.x * v.y,
        frame.x.y * v.x + frame.y.y * v.y,
    )
}

/// Point on a chain at arc length `s` from its start. See the
/// [module documentation](self) for the accuracy contract and refusals.
pub fn chain_point(chain: &Chain2, s: Scalar) -> GeomResult<Point2> {
    let (index, local, placement) = locate(chain, s)?;
    placed_point(chain, index, local, placement)
}

fn placed_point(
    chain: &Chain2,
    index: usize,
    local: Scalar,
    placement: Placement,
) -> GeomResult<Point2> {
    let (p, _) = piece_local(index, &chain.pieces[index], local)?;
    let v = to_world(&chain.start, placement.place(p));
    Ok(Point2::new(
        chain.start.origin.x + v.x,
        chain.start.origin.y + v.y,
    ))
}

/// Unit tangent of a chain at arc length `s` (unit when the start frame is
/// orthonormal; a skewed frame maps it as it maps an intrinsic curve's).
pub fn chain_tangent(chain: &Chain2, s: Scalar) -> GeomResult<Vec2> {
    let (index, local, placement) = locate(chain, s)?;
    let (_, t) = piece_local(index, &chain.pieces[index], local)?;
    Ok(to_world(&chain.start, placement.turn(t)))
}

/// The parameter a parametric piece is read at, for a chain span inside
/// that piece; `None` for an intrinsic piece.
fn piece_parameter(piece: &ChainPiece2, s: Scalar) -> Option<GeomResult<Scalar>> {
    match piece {
        ChainPiece2::Parametric {
            curve,
            start,
            length,
        } if s == *length => Some(parameter_at_arc_length2(curve, *start, *length)),
        ChainPiece2::Parametric { curve, start, .. } => {
            Some(parameter_at_arc_length2(curve, *start, s))
        }
        _ => None,
    }
}

/// Certified bound on the distance from a chain over arc lengths `[a, b]`
/// inside one piece to the chord joining its *evaluated* ends (#232, #438);
/// `None` across a join, for a span outside the chain, a piece whose curve
/// has no certified bound, a chain no [`ChainPositionTable`] covers, or a
/// chain that does not evaluate.
///
/// The exact arc lies within the curvature bound of the chord of its
/// exact ends. The evaluated ends are off the exact ones (a quadrature on an
/// intrinsic piece, an arc-length inverse on a parametric one, carried
/// through every placement before them), and a chord whose ends move by at
/// most `g` moves by at most `g` everywhere, so the bound adds the larger of
/// the two ends' distances from a certified table's points, each with that
/// point's own error (#414's rule for intrinsic curves). The lower end is
/// read as the piece that starts there, the upper end as the piece that
/// ends there, so a parametric piece that starts off the end of the one
/// before it charges its jump.
///
/// [`ChainPositionTable`]: crate::bound::ChainPositionTable
#[must_use]
pub fn chain_chord_bound(chain: &Chain2, a: Scalar, b: Scalar) -> Option<Scalar> {
    crate::bound::evaluated_chain_chord_bound(chain, a, b)
}

/// Certified chord bound of a chain over arc lengths `[a, b]` inside one
/// piece (#232) for the chain as defined (its exact ends); `None` across a
/// join, for a span outside the chain, a malformed chain, or a piece whose
/// curve has no certified bound or does not evaluate. The pieces before it
/// are not read: a rigid placement does not change the bound.
///
/// A chain is parameterised by arc length, so `|c''|` is its curvature.
/// An intrinsic piece bounds that from its law; a parametric piece is the
/// same point set as its curve between the two parameters the span reads,
/// so its chord bound is the curve's. Either is then mapped through the
/// rigid placement (a rotation) and the chain's start frame. The evaluated
/// ends are not charged here: [`chain_chord_bound`] adds them.
#[must_use]
pub(crate) fn exact_chain_chord_bound(chain: &Chain2, a: Scalar, b: Scalar) -> Option<Scalar> {
    let (lo, hi) = (a.min(b), a.max(b));
    let (index, local_lo) = locate_piece(chain, lo).ok()?;
    let piece = &chain.pieces[index];
    // The piece start summed exactly as `Chain2::piece_at` sums it, so both
    // ends are read at the parameters evaluation reads them at.
    let begin = chain.pieces[..index]
        .iter()
        .fold(0.0, |begin, piece| begin + piece.length());
    let length = piece.length();
    let local_hi = hi - begin;
    if local_hi > length + ARC_LENGTH_TOLERANCE * length.max(1.0) {
        return None;
    }
    // At (or a rounding step from) the piece end, read the end itself: the
    // next piece starts exactly there.
    let local_hi = if length - local_hi <= 4.0 * Scalar::EPSILON * length.max(1.0) {
        length
    } else {
        local_hi
    };
    // Validate the piece itself (its frame, its available length).
    piece_local(index, piece, local_hi).ok()?;
    let stretch = crate::bound::frame_stretch2(&chain.start);
    let local = match piece {
        ChainPiece2::Intrinsic { curvature, .. } => {
            let k = curvature_bound(curvature, local_lo, local_hi)?;
            (local_hi - local_lo).powi(2) * 0.125 * k
        }
        ChainPiece2::Parametric { curve, .. } => {
            let u0 = piece_parameter(piece, local_lo)?.ok()?;
            let u1 = piece_parameter(piece, local_hi)?.ok()?;
            crate::bound::chord_bound2(curve, u0, u1)?
        }
        _ => return None,
    };
    let bound = local * stretch * (1.0 + crate::bound::ROUNDING);
    bound.is_finite().then_some(bound)
}

/// Second derivative of a chain in its arc length at `s`: the curvature
/// vector `k n` of the piece read there, mapped through the placement and
/// the start frame (#252).
///
/// An intrinsic piece gives `k(s)` from its law and `n` from its exact
/// heading; a parametric piece `(c'' - t (t . c'')) / |c'|^2` at the
/// parameter the distance reads.
pub(crate) fn chain_second_derivative(chain: &Chain2, s: Scalar) -> GeomResult<Vec2> {
    let (index, local, placement) = locate(chain, s)?;
    let piece = &chain.pieces[index];
    let bend = match piece {
        ChainPiece2::Intrinsic { curvature, length } => {
            let curve = Intrinsic2::new(local_frame(), curvature.clone(), *length);
            let heading = curve.heading_at(local).ok_or_else(|| {
                invalid("chain piece curvature does not integrate to that distance".into())
            })?;
            let kappa = crate::frenet::law_value(curvature, local)
                .ok_or_else(|| invalid("chain piece curvature is not defined there".into()))?;
            Vec2::new(-heading.sin(), heading.cos()) * kappa
        }
        ChainPiece2::Parametric { curve, .. } => {
            piece_local(index, piece, local)?;
            let u = piece_parameter(piece, local)
                .ok_or_else(|| invalid("chain piece has no parameter there".into()))??;
            parametric_bend(curve, u)?
        }
        _ => {
            return Err(GeomError::Unsupported {
                backend: axiolid_contracts::BackendId::new("axiolid-evaluate"),
                operation: axiolid_contracts::Operation::CurveEvaluation,
            })
        }
    };
    Ok(to_world(&chain.start, placement.turn(bend)))
}

/// `(c'' - t (t . c'')) / |c'|^2` of a parametric piece's curve at the
/// parameter `u`: its curvature vector in arc length.
pub(crate) fn parametric_bend(curve: &Curve2, u: Scalar) -> GeomResult<Vec2> {
    let c1 = derivative2(curve, u)?;
    let c2 = crate::curve::second_derivative2(curve, u)?;
    let speed2 = c1.length_squared();
    if !(speed2 > 0.0 && speed2.is_finite()) {
        return Err(invalid("chain piece curve has no tangent there".into()));
    }
    let t = c1 / speed2.sqrt();
    Ok((c2 - t * t.dot(c2)) / speed2)
}

/// Certified `(sup |p''|, sup |p'''|)` of a chain `p` in its arc length
/// over `[a, b]` inside one piece (#252); `None` across a join, for a span
/// outside the chain, and where a piece is not bounded here.
///
/// In arc length `p'' = k n` and `p''' = k' n - k^2 t`, so an intrinsic
/// piece gives `k` and `|k'| + k^2` from its law (refused across a seam of
/// it, where `k` may jump). A parametric piece `c(u)` with speed at least
/// `sigma` and derivative suprema `D_2, D_3` over the parameters the span
/// reads gives `|p''| <= D_2 / sigma^2` and, with the tube wall's
/// `|t_u| <= k1 = D_2 / sigma`, `|t_uu| <= k2 = 2 D_3 / sigma + 6 D_2^2 /
/// sigma^2`, `|p'''| = |d/du (t_u / |c'|)| / |c'| <= k2 / sigma^2 + D_2^2 /
/// sigma^4`; a line is straight, and a circle on an orthonormal frame is
/// exact (`1 / r`, `1 / r^2`). Both are scaled by the start frame's
/// stretch.
pub(crate) fn chain_plan_bounds(chain: &Chain2, a: Scalar, b: Scalar) -> Option<(Scalar, Scalar)> {
    let (lo, hi) = (a.min(b), a.max(b));
    let (index, local_lo) = locate_piece(chain, lo).ok()?;
    let piece = &chain.pieces[index];
    let begin = chain.pieces[..index]
        .iter()
        .fold(0.0, |begin, piece| begin + piece.length());
    let length = piece.length();
    let local_hi = hi - begin;
    if local_hi > length + ARC_LENGTH_TOLERANCE * length.max(1.0) {
        return None;
    }
    let local_hi = if length - local_hi <= 4.0 * Scalar::EPSILON * length.max(1.0) {
        length
    } else {
        local_hi.min(length)
    };
    piece_local(index, piece, local_hi).ok()?;
    let stretch = crate::bound::frame_stretch2(&chain.start);
    let (p2, p3) = match piece {
        ChainPiece2::Intrinsic { curvature, .. } => {
            let k = curvature_bound(curvature, local_lo, local_hi)?;
            let seamed = curvature
                .seams_within(length)
                .iter()
                .any(|&seam| seam > local_lo && seam < local_hi);
            // Across a seam `k` may jump: `p''` stays bounded, `p'''` not.
            let rate = if seamed {
                Scalar::INFINITY
            } else {
                curvature_bound(&curvature.derivative(), local_lo, local_hi)?
            };
            (k, rate + k * k)
        }
        ChainPiece2::Parametric { curve, .. } => {
            let u0 = piece_parameter(piece, local_lo)?.ok()?;
            let u1 = piece_parameter(piece, local_hi)?.ok()?;
            parametric_plan_bounds(curve, u0, u1)?
        }
        _ => return None,
    };
    let scale = stretch * (1.0 + crate::bound::ROUNDING);
    let out = (p2 * scale, p3 * scale);
    out.0.is_finite().then_some(out)
}

/// `(sup |p''|, sup |p'''|)` of a 2D curve read by its arc length between
/// parameters `u0` and `u1`; see [`chain_plan_bounds`].
pub(crate) fn parametric_plan_bounds(
    curve: &Curve2,
    u0: Scalar,
    u1: Scalar,
) -> Option<(Scalar, Scalar)> {
    parametric_plan_jet(curve, u0, u1).map(|(p2, p3, _)| (p2, p3))
}

/// `(sup |p''|, sup |p'''|, inf |c'|)` of a 2D curve read by its arc length
/// between parameters `u0` and `u1`: [`parametric_plan_bounds`] and the
/// smallest speed it divides by (a line's and a unit-frame circle's exact).
pub(crate) fn parametric_plan_jet(
    curve: &Curve2,
    u0: Scalar,
    u1: Scalar,
) -> Option<(Scalar, Scalar, Scalar)> {
    let (lo, hi) = (u0.min(u1), u0.max(u1));
    match curve {
        Curve2::Line(l) => {
            let speed = l.direction.length();
            return (speed > 0.0 && speed.is_finite()).then_some((0.0, 0.0, speed));
        }
        Curve2::Circle(c) => {
            let (x, y) = (c.frame.x, c.frame.y);
            let unit = |v: Vec2| (v.length() - 1.0).abs() <= 1e-12;
            if unit(x) && unit(y) && x.dot(y).abs() <= 1e-12 && c.radius > 0.0 {
                let k = 1.0 / c.radius;
                return Some((k, k * k, c.radius));
            }
        }
        _ => {}
    }
    if crate::bound::continuity_breaks2(curve, 2)
        .iter()
        .any(|&t| t > lo && t < hi)
    {
        return None;
    }
    let bounds = crate::bound::curve_derivative_bounds2(curve, lo, hi)?;
    let (d2, d3) = (bounds.second, bounds.third);
    let mid = derivative2(curve, 0.5 * (lo + hi)).ok()?.length();
    let sigma = mid - 0.5 * (hi - lo) * d2;
    if !(sigma > 0.0 && sigma.is_finite()) {
        return None;
    }
    let k2 = 2.0 * d3 / sigma + 6.0 * d2 * d2 / (sigma * sigma);
    let s2 = sigma * sigma;
    Some((d2 / s2, k2 / s2 + d2 * d2 / (s2 * s2), sigma))
}

/// Seams of the intrinsic pieces' curvature laws, in chain arc length:
/// where the chain's curvature may jump inside a piece (#252).
pub(crate) fn chain_curvature_seams(chain: &Chain2) -> Vec<Scalar> {
    let mut out = Vec::new();
    let mut begin = 0.0;
    for piece in &chain.pieces {
        if let ChainPiece2::Intrinsic { curvature, length } = piece {
            out.extend(
                curvature
                    .seams_within(*length)
                    .into_iter()
                    .filter(|&s| s > 0.0 && s < *length)
                    .map(|s| begin + s),
            );
        }
        begin += piece.length();
    }
    out
}

/// Whether [`crate::curve::flatten2`] certifies a chain's chords: every
/// intrinsic piece's curvature is bounded and every parametric piece's curve
/// is a line, a circle, an ellipse or a B-spline with no corner anywhere in
/// its domain (#232, #438).
///
/// Conservative: a corner outside the stretch a piece reads still answers
/// `false`, since locating the stretch needs the arc-length inverse.
#[must_use]
pub fn chain_certifies(chain: &Chain2) -> bool {
    chain.is_well_formed()
        && chain.pieces.iter().all(|piece| match piece {
            ChainPiece2::Intrinsic { curvature, length } => {
                curvature_bound(curvature, 0.0, *length).is_some()
            }
            // Only the families a `ChainPositionTable` reads certify: a
            // sinusoid or a polyline piece has no certified arc length for
            // the evaluated ends to be charged against (#438).
            ChainPiece2::Parametric { curve, .. } => {
                matches!(
                    curve,
                    Curve2::Line(_) | Curve2::Circle(_) | Curve2::Ellipse(_) | Curve2::BSpline(_)
                ) && crate::bound::certifies_flattening2(curve)
                    && crate::bound::continuity_breaks2(curve, 1).is_empty()
            }
            _ => false,
        })
}

/// Upper bound on `|k(s)|` over `[lo, hi]` (`0 <= lo <= hi`), from the
/// triangle inequality term by term; `None` for a law it cannot bound.
pub(crate) fn curvature_bound(law: &CurvatureLaw, lo: Scalar, hi: Scalar) -> Option<Scalar> {
    let reach = lo.abs().max(hi.abs());
    let polynomial = |coefficients: &[Scalar]| -> Scalar {
        coefficients
            .iter()
            .enumerate()
            .map(|(power, c)| c.abs() * reach.powi(power as i32))
            .sum()
    };
    let bound = match law {
        CurvatureLaw::Constant { curvature } => curvature.abs(),
        CurvatureLaw::Polynomial { coefficients } => polynomial(coefficients),
        CurvatureLaw::Sinusoid {
            mean, amplitude, ..
        } => mean.abs() + amplitude.abs(),
        CurvatureLaw::Composite {
            polynomial: coefficients,
            harmonics,
        } => polynomial(coefficients) + harmonics.iter().map(|h| h.amplitude.abs()).sum::<Scalar>(),
        CurvatureLaw::Piecewise { breaks, laws } => {
            if laws.len() != breaks.len() + 1 {
                return None;
            }
            // Each piece is written in its own arc length from its seam.
            let mut worst: Scalar = 0.0;
            let mut begin = 0.0;
            for (index, piece) in laws.iter().enumerate() {
                let end = breaks.get(index).copied().unwrap_or(Scalar::INFINITY);
                if end >= lo && begin <= hi {
                    let from = (lo - begin).max(0.0);
                    let to = (hi.min(end) - begin).max(from);
                    worst = worst.max(curvature_bound(piece, from, to)?);
                }
                begin = end;
            }
            worst
        }
        _ => return None,
    };
    let bound = bound * (1.0 + crate::bound::ROUNDING);
    bound.is_finite().then_some(bound)
}

/// Upper bound on the rounding, in radians, of the closed-form heading of
/// `law` over `[0, length]` that is not proportional to the turning (#361).
///
/// `harmonic_turning` evaluates `-(A/w) (cos(w s + p) - cos p)`: the
/// argument carries a rounding of `eps (|w s| + |p|)`, the two cosines
/// `eps` each, and the difference, product and quotient a few more, so the
/// error is at most `c eps |A/w| (2 + |p| + |w| s)` with `c` below 4; 8 is
/// taken. A piecewise law sums over its pieces, each written in an arc
/// length no longer than `length`. A zero frequency integrates to `A
/// sin(p) s`, a relative rounding the turning term already charges. `None`
/// for a non-finite sum (a frequency too near zero to divide by).
pub(crate) fn harmonic_rounding(law: &CurvatureLaw, length: Scalar) -> Option<Scalar> {
    let term = |h: &axiolid_curve::Harmonic| -> Scalar {
        if h.angular_frequency == 0.0 {
            return 0.0;
        }
        8.0 * Scalar::EPSILON
            * (h.amplitude / h.angular_frequency).abs()
            * (2.0 + h.phase.abs() + h.angular_frequency.abs() * length)
    };
    let sum = match law {
        CurvatureLaw::Constant { .. } | CurvatureLaw::Polynomial { .. } => 0.0,
        CurvatureLaw::Sinusoid {
            amplitude,
            angular_frequency,
            phase,
            ..
        } => term(&axiolid_curve::Harmonic {
            amplitude: *amplitude,
            angular_frequency: *angular_frequency,
            phase: *phase,
        }),
        CurvatureLaw::Composite { harmonics, .. } => harmonics.iter().map(term).sum(),
        CurvatureLaw::Piecewise { laws, .. } => {
            let mut total = 0.0;
            for piece in laws {
                total += harmonic_rounding(piece, length)?;
            }
            total
        }
        _ => return None,
    };
    let out = sum * (1.0 + crate::bound::ROUNDING);
    out.is_finite().then_some(out)
}
