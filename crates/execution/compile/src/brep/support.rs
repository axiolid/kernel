//! The surface a B-rep face lies on, as the tessellator reads it.
//!
//! The tessellator never matches a surface itself. It asks a [`Support`]
//! for a point, its parameter periods, its family name and whether two
//! faces share it, and a [`SupportOracle`] for the derivative bounds over
//! a parameter box. A support is an atomic [`axiolid_surface::Surface`] or
//! a surface relation read through a [`RelationSurface`] (#411, ADR 0103);
//! the view keeps the tessellator closed over one `Copy` type, so a further
//! support lands as one more arm here.

use crate::ruled::Side;
use crate::surface_relation::{RelationOracle, RelationSurface};
use axiolid_contracts::GeomResult;
use axiolid_core::{Point2, Point3, Scalar, Vec3};
use axiolid_model::SurfaceRelation;
use axiolid_reference::bound::{SurfaceBoundOracle, SurfaceBounds};
use axiolid_surface::{BSplineSurface, Surface};

/// How a support collapses a line of its parameters to one point, a pole
/// (#463, ADR 0112): along `v = v_pole` every `u` names the same point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PoleKind {
    /// The support turns about its pole: a sphere's pole, a cone's apex, a
    /// revolution's profile on its axis. Its meridians (`u` fixed) are
    /// curves, everywhere orthogonal to its parallels, and `|S_v|` does not
    /// depend on `u`.
    Rotational,
    /// A ruled surface's side that is an apex: its rulings (`u` fixed) are
    /// straight.
    Apex,
    /// A B-spline surface's end of `v` whose control points are one point
    /// (#499), or a ruled surface's end ruling of no length, read with its
    /// parameters exchanged (#502). Nothing is known of its meridians but their
    /// derivatives.
    Collapsed,
}

/// The parameters of a support that ends in a point, and the points the start
/// and the end of its `v` are ([`PoleKind::Collapsed`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Ended {
    pub(crate) u: (Scalar, Scalar),
    pub(crate) v: (Scalar, Scalar),
    pub(crate) poles: [Option<Point3>; 2],
}

impl Ended {
    /// The points it ends in, each with its `v`.
    pub(crate) fn at(self) -> impl Iterator<Item = (Point3, Scalar)> {
        let ends = [self.v.0, self.v.1];
        let poles = self.poles.into_iter().zip(ends);
        poles.filter_map(|(pole, v)| Some((pole?, v)))
    }

    /// The nearest of them to `point`: how far it is, and its `v`.
    pub(crate) fn nearest(self, point: Point3) -> Option<(Scalar, Scalar)> {
        self.at()
            .map(|(pole, v)| ((pole - point).length(), v))
            .min_by(|a, b| a.0.total_cmp(&b.0))
    }
}

/// The points a ruled surface's first and last ruling are, to rounding, where
/// they have no length (#502).
pub(crate) fn collapsed_rulings(sides: &[Side<'_>; 2]) -> [Option<Point3>; 2] {
    [0.0, 1.0].map(|u| {
        let (a, b) = (sides[0].at(u).ok()?, sides[1].at(u).ok()?);
        let size = a.abs().max(b.abs()).max_element().max(1.0);
        ((b - a).length() <= 1e-9 * size).then_some(a)
    })
}

/// The one point the control points of a B-spline surface at the start and at
/// the end of `v` are, to rounding, where they are (#499).
pub(crate) fn collapsed_ends(spline: &BSplineSurface) -> [Option<Point3>; 2] {
    let end = |last: bool| {
        let row = spline.control_points.iter();
        let row = row.map(|u| if last { u.last() } else { u.first() });
        let row: Vec<Point3> = row
            .collect::<Option<Vec<_>>>()?
            .into_iter()
            .copied()
            .collect();
        let first = *row.first()?;
        let size = row
            .iter()
            .map(|p| p.abs().max_element())
            .fold(1.0, Scalar::max);
        let one = row.iter().all(|p| (*p - first).length() <= 1e-9 * size);
        // The surface runs to its last control points where the knots there say so.
        let knots = if last {
            spline.v_multiplicities.last()
        } else {
            spline.v_multiplicities.first()
        };
        let clamped = knots.is_some_and(|&m| m > u32::from(spline.v_degree));
        (one && clamped && row.len() > 1).then_some(first)
    };
    [end(false), end(true)]
}

/// What a face lies on.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Support<'a> {
    /// An atomic surface value.
    Surface(&'a Surface),
    /// A surface relation, with the node it was read from.
    Relation {
        node: &'a SurfaceRelation,
        surface: RelationSurface<'a>,
        /// Whether it is read as `S'(u, v) = S(v, u)`, for a ruled surface with
        /// an end ruling of no length ([`super::exchange`], #502).
        exchanged: bool,
    },
}

/// `pair` the other way round where `swap` says so.
fn swapped<T>(swap: bool, (a, b): (T, T)) -> (T, T) {
    if swap {
        (b, a)
    } else {
        (a, b)
    }
}

impl<'a> Support<'a> {
    /// Its parameters and the points it ends in, where it is a B-spline surface or
    /// a ruled surface read with its parameters exchanged.
    pub(crate) fn ended(self) -> Option<Ended> {
        match self {
            Self::Surface(Surface::BSpline(spline)) => Some(Ended {
                u: (*spline.u_knots.first()?, *spline.u_knots.last()?),
                v: (*spline.v_knots.first()?, *spline.v_knots.last()?),
                poles: collapsed_ends(spline),
            }),
            Self::Relation {
                surface: RelationSurface::Ruled { sides },
                exchanged: true,
                ..
            } => Some(Ended {
                u: (0.0, 1.0),
                v: (0.0, 1.0),
                poles: collapsed_rulings(&sides),
            }),
            _ => None,
        }
    }

    /// The atomic surface, when the support is one.
    pub(crate) fn atomic(self) -> Option<&'a Surface> {
        match self {
            Self::Surface(surface) => Some(surface),
            Self::Relation { .. } => None,
        }
    }

    /// The support with its parameters exchanged, a relation's; an atomic
    /// surface is another one then ([`super::exchange`]).
    pub(crate) fn exchanged(self) -> Self {
        match self {
            Self::Relation {
                node,
                surface,
                exchanged,
            } => Self::Relation {
                node,
                surface,
                exchanged: !exchanged,
            },
            atomic => atomic,
        }
    }

    /// Whether the support has poles of a kind the tessellator closes with
    /// a row of samples (#463): a sphere, a cone and a surface of revolution
    /// turn about theirs, a ruled surface with an apex side has straight
    /// rulings into it, a B-spline surface may end in a point and a ruled one in
    /// a ruling of no length. `None` for every other support.
    pub(crate) fn pole_kind(self) -> Option<PoleKind> {
        match self {
            Self::Surface(Surface::Sphere(_) | Surface::Cone(_)) => Some(PoleKind::Rotational),
            Self::Surface(Surface::BSpline(spline)) => collapsed_ends(spline)
                .iter()
                .any(Option::is_some)
                .then_some(PoleKind::Collapsed),
            Self::Surface(_) => None,
            Self::Relation {
                exchanged: true, ..
            } => Some(PoleKind::Collapsed),
            Self::Relation { surface, .. } => match surface {
                RelationSurface::Revolution { .. } => Some(PoleKind::Rotational),
                RelationSurface::Ruled { sides } => sides
                    .iter()
                    .any(|side| matches!(side, Side::Apex(_)))
                    .then_some(PoleKind::Apex),
                RelationSurface::Extrusion { .. } => None,
            },
        }
    }

    /// Whether `p` is a pole of the support within `tau`, as the edge
    /// inverter reads one: a rotational support's `|S_u(p)|`, its distance
    /// from the axis per radian, at most `tau`; a ruled surface's point
    /// within `tau` of its apex, a [`PoleKind::Collapsed`] one's of the point
    /// it ends in.
    pub(crate) fn is_pole(self, p: Point2, tau: Scalar) -> bool {
        match self.pole_kind() {
            None => false,
            Some(PoleKind::Rotational) => self
                .partials(p.x, p.y)
                .is_ok_and(|(su, _)| su.length() <= tau),
            Some(PoleKind::Apex) => {
                let Self::Relation {
                    surface: RelationSurface::Ruled { sides },
                    ..
                } = self
                else {
                    return false;
                };
                let Ok(point) = self.evaluate(p.x, p.y) else {
                    return false;
                };
                sides.iter().any(|side| match side {
                    Side::Apex(apex) => (point - *apex).length() <= tau,
                    Side::Curve { .. } => false,
                })
            }
            Some(PoleKind::Collapsed) => self
                .evaluate(p.x, p.y)
                .ok()
                .and_then(|point| self.pole_distance(point))
                .is_some_and(|distance| distance <= tau),
        }
    }

    /// The support's point at `(u, v)`.
    pub(crate) fn evaluate(self, u: Scalar, v: Scalar) -> GeomResult<Point3> {
        match self {
            Self::Surface(surface) => axiolid_reference::surface::evaluate(surface, u, v),
            Self::Relation {
                surface, exchanged, ..
            } => {
                let (u, v) = swapped(exchanged, (u, v));
                surface.evaluate(u, v)
            }
        }
    }

    /// The support's tangents `S_u` and `S_v` at `(u, v)`.
    pub(crate) fn partials(self, u: Scalar, v: Scalar) -> GeomResult<(Vec3, Vec3)> {
        match self {
            Self::Surface(surface) => axiolid_reference::surface::partials(surface, u, v),
            Self::Relation {
                surface, exchanged, ..
            } => {
                let (u, v) = swapped(exchanged, (u, v));
                Ok(swapped(exchanged, surface.tangents(u, v)?))
            }
        }
    }

    /// The parameter range of each open axis, which a preimage never
    /// leaves; unbounded elsewhere.
    pub(crate) fn open_domain(self) -> ((Scalar, Scalar), (Scalar, Scalar)) {
        match self {
            Self::Surface(surface) => super::inversion::parameter_domain(surface),
            Self::Relation {
                surface, exchanged, ..
            } => swapped(exchanged, surface.open_domain()),
        }
    }

    /// The parameters `u` and `v` across which the support may not be `C^1`:
    /// a B-spline's knots of full multiplicity, the breaks of a relation's
    /// curves (#466). A triangle across one is bounded to first order only, so
    /// the tessellator lays its samples and its cells along them.
    pub(crate) fn breaks(self) -> [Vec<Scalar>; 2] {
        match self {
            Self::Surface(Surface::BSpline(b)) => {
                let full = |knots: &[Scalar], multiplicities: &[u32], degree: u16| {
                    let inner = knots.len().saturating_sub(2);
                    knots
                        .iter()
                        .zip(multiplicities)
                        .skip(1)
                        .take(inner)
                        .filter(|&(_, &m)| m >= u32::from(degree))
                        .map(|(&knot, _)| knot)
                        .collect()
                };
                [
                    full(&b.u_knots, &b.u_multiplicities, b.u_degree),
                    full(&b.v_knots, &b.v_multiplicities, b.v_degree),
                ]
            }
            Self::Surface(_) => [Vec::new(), Vec::new()],
            Self::Relation {
                surface, exchanged, ..
            } => {
                let [u, v] = surface.breaks();
                let (u, v) = swapped(exchanged, (u, v));
                [u, v]
            }
        }
    }

    /// How far `point` lies from the support's poles: from the axis a
    /// rotational support turns about, from a ruled surface's apex, or from the
    /// point a [`PoleKind::Collapsed`] one ends in.
    /// `None` without a [`PoleKind`]. It changes no faster than the point
    /// moves, so an edge of length `L` between points at `d_a` and `d_b`
    /// keeps off the poles when `d_a + d_b > L`.
    pub(crate) fn pole_distance(self, point: Point3) -> Option<Scalar> {
        let from_axis = |origin: Point3, axis: Vec3| {
            let (offset, axis) = (point - origin, axis.normalize_or_zero());
            (offset - axis * offset.dot(axis)).length()
        };
        match self {
            Self::Surface(Surface::Sphere(sphere)) => {
                Some(from_axis(sphere.frame.origin, sphere.frame.z))
            }
            Self::Surface(Surface::Cone(cone)) => Some(from_axis(cone.frame.origin, cone.frame.z)),
            Self::Surface(Surface::BSpline(_))
            | Self::Relation {
                exchanged: true, ..
            } => Some(self.ended()?.nearest(point)?.0),
            Self::Surface(_) => None,
            Self::Relation { surface, .. } => match surface {
                RelationSurface::Revolution { origin, axis, .. } => Some(from_axis(origin, axis)),
                RelationSurface::Ruled { sides } => sides
                    .iter()
                    .filter_map(|side| match side {
                        Side::Apex(apex) => Some((point - *apex).length()),
                        Side::Curve { .. } => None,
                    })
                    .reduce(Scalar::min),
                RelationSurface::Extrusion { .. } => None,
            },
        }
    }

    /// The range of `v` the support's points are inverted into, which an
    /// edge's preimage never leaves: a sphere's latitudes, a cone's side of
    /// its apex, an open axis's domain; unbounded elsewhere (#463).
    pub(crate) fn v_range(self) -> (Scalar, Scalar) {
        let unbounded = (Scalar::NEG_INFINITY, Scalar::INFINITY);
        match self {
            Self::Surface(Surface::Sphere(_)) => {
                let half = core::f64::consts::FRAC_PI_2;
                (-half, half)
            }
            Self::Surface(Surface::Cone(cone)) => {
                let slope = cone.semi_angle.tan();
                if !(slope.is_finite() && slope != 0.0) {
                    return unbounded;
                }
                let apex = -cone.radius / slope;
                if slope > 0.0 {
                    (apex, Scalar::INFINITY)
                } else {
                    (Scalar::NEG_INFINITY, apex)
                }
            }
            _ => self.open_domain().1,
        }
    }

    /// The support's parameter periods.
    pub(crate) fn periods(self) -> (Option<Scalar>, Option<Scalar>) {
        match self {
            Self::Surface(surface) => super::surface_periods(surface),
            Self::Relation {
                surface, exchanged, ..
            } => swapped(exchanged, surface.periods()),
        }
    }

    /// The support's family name, for a report.
    pub(crate) fn family(self) -> &'static str {
        match self {
            Self::Surface(surface) => super::surface_family(surface),
            Self::Relation { surface, .. } => surface.family(),
        }
    }

    /// Whether both are the same node, by identity.
    pub(crate) fn same(self, other: Self) -> bool {
        match (self, other) {
            (Self::Surface(a), Self::Surface(b)) => std::ptr::eq(a, b),
            (
                Self::Relation {
                    node: a,
                    exchanged: x,
                    ..
                },
                Self::Relation {
                    node: b,
                    exchanged: y,
                    ..
                },
            ) => std::ptr::eq(a, b) && x == y,
            _ => false,
        }
    }
}

/// The derivative bounds of a [`Support`] over parameter boxes.
#[derive(Debug, Clone)]
pub(crate) struct SupportOracle<'a> {
    kind: OracleKind<'a>,
    /// [`Support::breaks`].
    breaks: [Vec<Scalar>; 2],
}

#[derive(Debug, Clone)]
enum OracleKind<'a> {
    /// An atomic surface's oracle.
    Surface(SurfaceBoundOracle<'a>),
    /// A surface relation's oracle, and whether it is read exchanged.
    Relation(RelationOracle<'a>, bool),
}

/// `value`, on the break it is a rounding away from. A box that reached past a
/// break by a unit in the last place would be read as crossing it, and bounded
/// to first order however small it is (#466).
pub(super) fn on_break(breaks: &[Scalar], value: Scalar) -> Scalar {
    breaks
        .iter()
        .copied()
        .find(|b| (value - b).abs() <= 1e-12 * (1.0 + b.abs()))
        .unwrap_or(value)
}

impl<'a> SupportOracle<'a> {
    /// The oracle of `support`, or `None` when it has no derivative bound.
    pub(crate) fn new(support: Support<'a>) -> Option<Self> {
        let kind = match support {
            Support::Surface(surface) => OracleKind::Surface(SurfaceBoundOracle::new(surface)?),
            Support::Relation {
                surface, exchanged, ..
            } => OracleKind::Relation(RelationOracle::new(surface), exchanged),
        };
        let breaks = support.breaks();
        Some(Self { kind, breaks })
    }

    /// The first break strictly inside the parameter box: its axis (`0` for `u`)
    /// and its parameter. `None` for a box with no break in it.
    pub(crate) fn first_break(&self, lo: Point2, hi: Point2) -> Option<(usize, Scalar)> {
        [(0, lo.x, hi.x), (1, lo.y, hi.y)]
            .into_iter()
            .find_map(|(axis, lo, hi)| {
                let breaks = &self.breaks[axis];
                let (lo, hi) = (on_break(breaks, lo), on_break(breaks, hi));
                let inside = breaks.iter().find(|&&b| lo < b && b < hi)?;
                Some((axis, *inside))
            })
    }

    /// The bounds over the parameter box, or `None` when it has none.
    pub(crate) fn bounds(&self, u: (Scalar, Scalar), v: (Scalar, Scalar)) -> Option<SurfaceBounds> {
        let snapped = |axis: usize, (lo, hi): (Scalar, Scalar)| {
            let breaks = &self.breaks[axis];
            (on_break(breaks, lo), on_break(breaks, hi))
        };
        let (u, v) = (snapped(0, u), snapped(1, v));
        match &self.kind {
            OracleKind::Surface(oracle) => oracle.bounds(u, v),
            OracleKind::Relation(oracle, false) => oracle.bounds(u, v),
            OracleKind::Relation(oracle, true) => {
                let b = oracle.bounds(v, u)?;
                let [uu, uv, vv] = b.interpolation;
                Some(SurfaceBounds {
                    du: b.dv,
                    dv: b.du,
                    duu: b.dvv,
                    dvv: b.duu,
                    interpolation: [vv, uv, uu],
                    ..b
                })
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use axiolid_core::{Frame3, Interval};
    use axiolid_curve::{Circle3, Curve3, Line3};
    use axiolid_model::{GeometryGraph, GeometryGraphBuilder, GeometryNode, NodeId, RuledSide};
    use axiolid_surface::{Cone, Cylinder, Sphere, Torus};
    use std::f64::consts::{FRAC_PI_2, PI};

    const TAU: Scalar = 1e-3;

    fn frame() -> Frame3 {
        Frame3 {
            origin: Point3::new(0.2, -0.1, 0.3),
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        }
    }

    fn graph_of(curves: Vec<Curve3>) -> (GeometryGraph, Vec<NodeId>) {
        let mut builder = GeometryGraphBuilder::new();
        let ids: Vec<NodeId> = curves
            .into_iter()
            .map(|curve| builder.push(GeometryNode::Curve3(curve)).unwrap())
            .collect();
        (builder.finish(vec![ids[0]]).unwrap(), ids)
    }

    fn line(origin: Point3, direction: Vec3) -> Curve3 {
        Curve3::Line(Line3 { origin, direction })
    }

    fn circle() -> Curve3 {
        Curve3::Circle(Circle3 {
            frame: Frame3 {
                origin: Point3::ZERO,
                x: Vec3::X,
                y: Vec3::Y,
                z: Vec3::Z,
            },
            radius: 1.0,
        })
    }

    /// Any node: a support compares nodes by identity only.
    fn node(id: NodeId) -> SurfaceRelation {
        SurfaceRelation::LinearExtrusion {
            swept_curve: id,
            direction: Vec3::Z,
        }
    }

    fn relation<'a>(node: &'a SurfaceRelation, surface: RelationSurface<'a>) -> Support<'a> {
        Support::Relation {
            node,
            surface,
            exchanged: false,
        }
    }

    #[test]
    fn a_sphere_s_poles_and_a_cone_s_apex_are_poles() {
        let radius = 0.5;
        let sphere = Surface::Sphere(Sphere {
            frame: frame(),
            radius,
        });
        let support = Support::Surface(&sphere);
        assert_eq!(support.pole_kind(), Some(PoleKind::Rotational));
        for v in [FRAC_PI_2, -FRAC_PI_2] {
            assert!(support.is_pole(Point2::new(0.7, v), TAU), "{v}");
        }
        assert!(!support.is_pole(Point2::new(0.7, 0.0), TAU));
        // Half the tolerance from the axis is a pole, one and a half is not.
        assert!(support.is_pole(Point2::new(0.7, (0.5 * TAU / radius).acos()), TAU));
        assert!(!support.is_pole(Point2::new(0.7, (1.5 * TAU / radius).acos()), TAU));

        let (radius, semi_angle) = (0.4, -0.4_f64);
        let cone = Surface::Cone(Cone {
            frame: frame(),
            radius,
            semi_angle,
        });
        let support = Support::Surface(&cone);
        assert_eq!(support.pole_kind(), Some(PoleKind::Rotational));
        let apex = -radius / semi_angle.tan();
        assert!(support.is_pole(Point2::new(2.0, apex), TAU));
        assert!(!support.is_pole(Point2::new(2.0, 0.0), TAU));
    }

    #[test]
    fn a_revolved_line_meeting_its_axis_has_a_pole_there() {
        let (graph, ids) = graph_of(vec![line(Point3::ZERO, Vec3::new(0.2, 0.0, 1.0))]);
        let node = node(ids[0]);
        let surface = RelationSurface::revolution(&graph, ids[0], Point3::ZERO, Vec3::Z).unwrap();
        let support = relation(&node, surface);
        assert_eq!(support.pole_kind(), Some(PoleKind::Rotational));
        assert!(support.is_pole(Point2::new(1.0, 0.0), TAU));
        assert!(!support.is_pole(Point2::new(1.0, 0.5), TAU));
    }

    #[test]
    fn a_ruled_surface_has_a_pole_at_an_apex_on_either_side() {
        let (graph, ids) = graph_of(vec![circle()]);
        let apex = Point3::new(0.0, 0.0, 1.0);
        let curve = RuledSide::Curve {
            curve: ids[0],
            interval: Interval {
                start: 0.0,
                end: PI,
            },
        };
        let node = node(ids[0]);
        for (apex_v, first, second) in [
            (0.0, RuledSide::Apex(apex), curve),
            (1.0, curve, RuledSide::Apex(apex)),
        ] {
            let surface = RelationSurface::ruled(&graph, &first, &second).unwrap();
            let support = relation(&node, surface);
            assert_eq!(support.pole_kind(), Some(PoleKind::Apex), "{apex_v}");
            assert!(support.is_pole(Point2::new(0.3, apex_v), TAU), "{apex_v}");
            assert!(!support.is_pole(Point2::new(0.3, 0.5), TAU), "{apex_v}");
            assert!(
                !support.is_pole(Point2::new(0.3, 1.0 - apex_v), TAU),
                "{apex_v}"
            );
        }
    }

    #[test]
    fn surfaces_without_a_pole_have_none() {
        let cylinder = Surface::Cylinder(Cylinder {
            frame: frame(),
            radius: 0.3,
        });
        let torus = Surface::Torus(Torus {
            frame: frame(),
            major_radius: 1.0,
            minor_radius: 0.2,
        });
        for surface in [&cylinder, &torus] {
            let support = Support::Surface(surface);
            assert_eq!(support.pole_kind(), None);
            assert!(!support.is_pole(Point2::new(0.1, 0.1), TAU));
        }
        let (graph, ids) = graph_of(vec![circle(), line(Point3::new(0.0, 0.0, 1.0), Vec3::X)]);
        let node = node(ids[0]);
        let extrusion = RelationSurface::extrusion(&graph, ids[0], Vec3::Z).unwrap();
        assert_eq!(relation(&node, extrusion).pole_kind(), None);
        let side = |i: usize, end: Scalar| RuledSide::Curve {
            curve: ids[i],
            interval: Interval { start: 0.0, end },
        };
        let ruled = RelationSurface::ruled(&graph, &side(0, PI), &side(1, 1.0)).unwrap();
        let support = relation(&node, ruled);
        assert_eq!(support.pole_kind(), None);
        assert!(!support.is_pole(Point2::new(0.5, 0.0), TAU));
    }

    /// A ruled surface read with its parameters exchanged is the same surface, and
    /// says so of its points, its derivatives, their bounds and its breaks (#502).
    #[test]
    fn an_exchanged_ruled_surface_is_the_surface_turned() {
        let spline = Curve3::BSpline(axiolid_curve::BSplineCurve3 {
            degree: 1,
            control_points: vec![Point3::X, Point3::new(0.5, 0.2, 0.7), Point3::Z],
            knots: vec![0.0, 0.3, 1.0],
            multiplicities: vec![2, 1, 2],
            weights: None,
            knot_spec: axiolid_curve::KnotSpec::Unspecified,
            closed: false,
            self_intersect: None,
        });
        let (graph, ids) = graph_of(vec![circle(), spline]);
        let side = |i: usize, end: Scalar| RuledSide::Curve {
            curve: ids[i],
            interval: Interval { start: 0.0, end },
        };
        let ruled = RelationSurface::ruled(&graph, &side(0, 2.0), &side(1, 1.0)).unwrap();
        let node = node(ids[0]);
        let native = relation(&node, ruled);
        let turned = native.exchanged();
        assert!(!native.same(turned) && turned.same(turned));
        let ended = turned.ended().expect("it ends in a point");
        assert_eq!(ended.poles, [Some(Point3::X), None]);
        assert_eq!(ended.nearest(Point3::X), Some((0.0, 0.0)));
        assert_eq!(turned.pole_kind(), Some(PoleKind::Collapsed));
        assert_eq!(turned.pole_distance(Point3::ZERO), Some(1.0));
        assert!(turned.is_pole(Point2::new(0.4, 0.0), TAU));
        assert!(!turned.is_pole(Point2::new(0.0, 0.4), TAU));
        let [u, v] = turned.breaks();
        assert_eq!((v, u), (native.breaks()[0].clone(), Vec::new()));
        let (u, v) = (0.7, 0.2);
        let point = native.evaluate(u, v).unwrap();
        assert_eq!(turned.evaluate(v, u).unwrap(), point);
        let (su, sv) = native.partials(u, v).unwrap();
        assert_eq!(turned.partials(v, u).unwrap(), (sv, su));
        let bounds = |support, u, v| SupportOracle::new(support).unwrap().bounds(u, v).unwrap();
        let a = bounds(native, (0.5, 0.8), (0.1, 0.4));
        let b = bounds(turned, (0.1, 0.4), (0.5, 0.8));
        assert_eq!((a.du, a.dv, a.duu, a.duv), (b.dv, b.du, b.dvv, b.duv));
        assert_eq!((a.dvv, a.smooth), (b.duu, b.smooth));
        let [uu, uv, vv] = a.interpolation;
        assert_eq!(b.interpolation, [vv, uv, uu]);
        assert!(uu > vv);
    }
}
