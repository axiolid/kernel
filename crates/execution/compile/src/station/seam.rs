//! Trims of a closed curve round its seam (#524, ADR 0101).
//!
//! ISO 10303-42 runs a trim from its first selector in its sense to the second. On a
//! closed curve that may lead through the seam, where the parameter starts and ends. A
//! conic is evaluated at any angle, so a trim of it is one span past its domain
//! ([`super::trim`]). A polyline or a B-spline is not: a span past the end is kept as
//! `[y, x + period]` like a conic's, and every reader cuts it into the [`Seam::laps`] its
//! domain holds, which join at the seam.
//!
//! A curve is closed where it ends where it starts, to the tolerance the joints of a
//! composite meet by, as a composite is. The flag a source declares it closed by is not
//! read: a polyline marked closed ends on its first point, and a B-spline marked closed
//! whose ends do not meet has no seam to pass.

use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Point3, Scalar};
use axiolid_curve::{Curve2, Curve3};
use axiolid_model::{CurveRelation, GeometryGraph, GeometryNode, MasterRepresentation, NodeId};
use axiolid_reference::curve::{domain2, domain3, evaluate2, evaluate3};
use axiolid_reference::station::{StationCurve, JOINT_TOLERANCE};

use super::trim::{round_the_joint, MAX_DEPTH, TRIM_OUTSIDE};

/// The parameters a closed curve starts and ends at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Seam {
    start: Scalar,
    end: Scalar,
    /// Where the curve is back at its start: `end`, or less where a closed polyline
    /// repeats its first point.
    back: Scalar,
    /// Whether the curve is evaluated at any parameter: a conic.
    periodic: bool,
}

impl Seam {
    /// The seam of a curve that ends where it starts, conics left to their own reading;
    /// `None` for an open or unbounded one, and one whose ends do not evaluate.
    pub(crate) fn of(curve: StationCurve<'_>) -> Option<Self> {
        let (domain, repeated) = match curve {
            StationCurve::Two(Curve2::Line(_) | Curve2::Circle(_) | Curve2::Ellipse(_))
            | StationCurve::Three(Curve3::Line(_) | Curve3::Circle(_) | Curve3::Ellipse(_)) => {
                return None
            }
            StationCurve::Two(curve) => (
                domain2(curve),
                matches!(curve, Curve2::Polyline(p) if p.closed && p.points.first() == p.points.last()),
            ),
            StationCurve::Three(curve) => (
                domain3(curve),
                matches!(curve, Curve3::Polyline(p) if p.closed && p.points.first() == p.points.last()),
            ),
            _ => return None,
        };
        let (start, end) = (domain.start.min(domain.end), domain.start.max(domain.end));
        if !(start.is_finite() && end.is_finite() && start < end) {
            return None;
        }
        let at = |t: Scalar| -> Option<Point3> {
            match curve {
                StationCurve::Two(curve) => {
                    let p = evaluate2(curve, t).ok()?;
                    Some(Point3::new(p.x, p.y, 0.0))
                }
                StationCurve::Three(curve) => evaluate3(curve, t).ok(),
                _ => None,
            }
        };
        let (first, last) = (at(start)?, at(end)?);
        let near = JOINT_TOLERANCE * first.abs().max_element().max(1.0);
        (first.distance(last) <= near).then_some(Self {
            start,
            end,
            back: if repeated { end - 1.0 } else { end },
            periodic: false,
        })
    }

    /// The seam of the curve a directrix's trim of `id` is read on, through a surface
    /// curve and a curve placed at a station: [`Seam::of`], or a conic's full turn.
    pub(crate) fn carried(graph: &GeometryGraph, id: NodeId, depth: usize) -> Option<Self> {
        if depth > MAX_DEPTH {
            return None;
        }
        match graph.get(id)? {
            GeometryNode::Curve2(Curve2::Circle(_) | Curve2::Ellipse(_))
            | GeometryNode::Curve3(Curve3::Circle(_) | Curve3::Ellipse(_)) => Some(Self {
                start: 0.0,
                end: core::f64::consts::TAU,
                back: core::f64::consts::TAU,
                periodic: true,
            }),
            GeometryNode::Curve2(curve) => Self::of(StationCurve::Two(curve)),
            GeometryNode::Curve3(curve) => Self::of(StationCurve::Three(curve)),
            GeometryNode::CurveRelation(CurveRelation::SurfaceCurve {
                curve_3d,
                master: MasterRepresentation::Curve3d,
                ..
            }) => Self::carried(graph, *curve_3d, depth + 1),
            GeometryNode::InstanceAtStation(placed) => {
                Self::carried(graph, placed.source, depth + 1)
            }
            _ => None,
        }
    }

    /// Whether a trim from `a` to `b` in `sense` is read on the closed curve: any of a
    /// conic, and one that runs against the parameters of another.
    pub(crate) fn passed(self, (a, b): (Scalar, Scalar), sense: bool) -> bool {
        self.periodic || (b > a) != sense
    }

    /// The span a trim from `a` to `b` in `sense` keeps: `[y, x + period]` where it runs
    /// through the seam, and the part between the two otherwise.
    ///
    /// # Errors
    ///
    /// A parameter further than `slack` past the curve's ends, of a trim that runs
    /// against them.
    pub(crate) fn span(
        self,
        (a, b): (Scalar, Scalar),
        sense: bool,
        slack: Scalar,
    ) -> GeomResult<(Scalar, Scalar)> {
        if self.periodic {
            return Ok(crate::directrix::periodic_arc(self.period(), a, b, sense));
        }
        let (x, y) = (a.min(b), a.max(b));
        if !self.passed((a, b), sense) {
            return Ok((x, y));
        }
        if !(x >= self.start - slack && y <= self.end + slack) {
            return Err(GeomError::InvalidInput(TRIM_OUTSIDE.into()));
        }
        let from_start = (x.max(self.start) - self.start, y.min(self.end) - self.start);
        let (lo, hi) = round_the_joint(self.period(), from_start, slack);
        Ok((lo + self.start, hi + self.start))
    }

    /// The period a parameter on `span` is read modulo: none unless it runs past the end.
    pub(crate) fn period_on(self, (_, hi): (Scalar, Scalar)) -> Option<Scalar> {
        (self.periodic || hi > self.end).then(|| self.period())
    }

    fn period(self) -> Scalar {
        self.end - self.start
    }

    /// The parts of `span` between its passes of the seam, in order, each in the curve's
    /// domain.
    pub(crate) fn laps(self, (lo, hi): (Scalar, Scalar)) -> Vec<(Scalar, Scalar)> {
        let period = self.period();
        let mut laps = Vec::new();
        let mut turn = ((lo - self.start) / period).floor();
        while self.start + turn * period < hi {
            let base = turn * period;
            let from = (lo - base).max(self.start);
            let to = (hi - base).min(self.back);
            if from < to {
                laps.push((from, to));
            }
            turn += 1.0;
        }
        laps
    }
}

/// The parameter an arc length of a trim is measured from: the start, and against the
/// sense, a negative `length`, the end of a closed curve.
pub(crate) fn length_from(curve: StationCurve<'_>, length: Scalar) -> Scalar {
    match Seam::of(curve) {
        Some(seam) if length < 0.0 => seam.end,
        Some(seam) => seam.start,
        None => 0.0,
    }
}
