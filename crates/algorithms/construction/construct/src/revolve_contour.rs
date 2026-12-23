//! General contour revolution (ADR 0059).
//!
//! `revolve_rectangle` builds one shape from four known corners. This module
//! revolves an ARBITRARY closed section, which is what lets `Contour`,
//! `Section`, `CenterLine`, `Derived` and `Composite` revolve: they all lower
//! to a contour already, so the refusals they carried were about this module
//! not existing rather than about the geometry being impossible.
//!
//! # Which surface each segment sweeps
//!
//! Measured, not assumed (`revolve.py`):
//!
//! | profile segment | swept surface |
//! |---|---|
//! | parallel to the axis | cylinder |
//! | perpendicular to the axis | plane (annulus) |
//! | oblique | cone |
//! | circular arc | torus |
//! | circular arc ending on the axis, centred on it | sphere (#379) |
//!
//! The cone check fitted `r` as an affine function of `z` to a residual of
//! `2e-13`; the torus check evaluated the implicit form to `1.1e-15`.
//!
//! # Parameterisation
//!
//! Cylinder and cone both parameterise as `(angle, height)`, so a wall
//! between two coaxial circles uses the same four-edge seam loop in both
//! cases. That is why they share one code path here: giving the cone its own
//! loop builder would let the two drift.

use axiolid_brep::{ExactBRep, ExactBRepBuilder};
use axiolid_contracts::{GeomError, GeomResult, Operation};
use axiolid_core::{Frame2, Frame3, Interval, Point2, Point3, Scalar, Tolerance, Vec2, Vec3};
use axiolid_curve::{Circle2, Circle3, Curve2, Curve3, Line2, Line3};
use axiolid_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};
use axiolid_topology::{
    Edge, EdgeId, EdgeUse, Face, FaceBound, FaceId, Loop, LoopId, Orientation, Shell, Solid,
    Vertex, VertexId,
};

use axiolid_guarantees::Sign;
use axiolid_overlay::{ArcRing, ArcVertex};

use crate::contour_lower::arc_ring_signed_area;
use crate::revolve::side_of_axis;
use crate::BACKEND_ID;

const TAU: Scalar = core::f64::consts::TAU;

fn unsupported(input: &'static str) -> GeomError {
    GeomError::UnsupportedInput {
        backend: BACKEND_ID,
        operation: Operation::Sweep,
        input,
    }
}

/// One revolved section vertex: its distance from the axis and its height.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Station {
    /// Signed distance from the axis, in the profile plane.
    pub(crate) radius: Scalar,
    /// Position along the axis.
    pub(crate) height: Scalar,
    /// Bulge of the segment LEAVING this station.
    pub(crate) bulge: Scalar,
    /// Exactly on the axis (#379): the exact `side_of_axis` sign is zero.
    pub(crate) on_axis: bool,
    /// The largest magnitude the coordinates above were computed from: the
    /// radius is a difference of the vertex's `x` and the axis's, so it
    /// carries their rounding, not its own.
    pub(crate) magnitude: Scalar,
}

/// What a section edge sweeps when one of its ends may lie on the axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Contact {
    /// Both ends on the axis, straight: sweeps nothing, so no face.
    Axis,
    /// One end on the axis, straight and exactly perpendicular to it: a disc.
    Cap,
    /// An arc with one end on the axis: a sphere's pole, or a spindle or
    /// horn torus's.
    Arc,
    /// A straight edge with an end on the axis that is not perpendicular to
    /// it: a cone's slant up to its apex.
    Cone,
}

/// Revolve a lowered section a full turn about the profile's local y axis.
///
/// The section may touch the axis (#379), classified with the exact
/// `side_of_axis` sign, no tolerance: an edge lying on the axis sweeps no
/// face, and a straight edge ending on it exactly perpendicularly (equal
/// heights) sweeps a disc cap, so a solid cylinder and a stepped shaft
/// revolve. A section with vertices on both sides of the axis is refused as
/// crossing it. A vertex on the axis is admitted when one of its two edges
/// lies on the axis and the other is another axis edge, a disc cap, a
/// straight edge to a cone's apex or an arc to a sphere's pole. The apex or
/// pole is a vertex of the B-rep, not a degenerate edge: the wall's loop runs
/// `[rim circle], seam, [rim circle], seam reversed` and leaves a gap along
/// the pole line in its parameters, which consumers close (ADR 0059). An arc
/// with exactly one end on the axis is a sphere when its circle is centred on
/// the axis to rounding (64 ulps of the coordinates it is computed from);
/// otherwise it is a spindle or horn torus and is refused by name, as is an
/// arc with both ends on the axis. A vertex on the axis with no axis edge (a
/// pinch point) is refused by name, and so is a vertex off the axis by no
/// more than the tolerance, as neither on it nor clear of it, or a straight
/// edge ending on the axis within the tolerance of perpendicular to it but
/// not exactly.
/// Several separate contacts (a cavity along the axis) give one solid per
/// outermost shell with the nested shells as its voids.
pub fn revolve_arc_ring(
    ring: &ArcRing,
    axis_origin: Point3,
    tolerance: Tolerance,
) -> GeomResult<ExactBRep> {
    revolve_ring_scaled(ring, axis_origin, 0.0, tolerance)
}

/// [`revolve_arc_ring`] for a ring whose coordinates were computed from
/// magnitudes up to `magnitude` (a section mapped into an axis frame was a
/// difference of larger numbers), which the rounding gates read (#450).
pub(crate) fn revolve_ring_scaled(
    ring: &ArcRing,
    axis_origin: Point3,
    magnitude: Scalar,
    tolerance: Tolerance,
) -> GeomResult<ExactBRep> {
    // The axis is the line along +y through `axis_origin`: in the profile
    // plane only when the origin is (#450).
    if axis_origin.z != 0.0 {
        return Err(unsupported(
            "exact revolution about an axis out of the profile plane",
        ));
    }
    let epsilon = tolerance.linear();
    let halved = split_axis_semicircles(ring, axis_origin);
    let ring = &halved;
    let count = ring.vertices.len();
    if count < 3 {
        return Err(GeomError::Degenerate(format!(
            "a revolved section needs at least three vertices, got {count}"
        )));
    }

    // Counter-clockwise in the profile plane gives outward wall normals once
    // revolved, matching the extrusion convention.
    let area = arc_ring_signed_area(ring);
    if area == 0.0 {
        return Err(GeomError::Degenerate(
            "revolved section encloses no area".to_owned(),
        ));
    }
    let forward = area > 0.0;

    let axis_point = Point2::new(axis_origin.x, axis_origin.y);
    let (mut positive, mut negative) = (false, false);
    let stations = (0..count)
        .map(|index| {
            let source = if forward { index } else { count - 1 - index };
            let vertex = ring.vertices[source];
            if !(vertex.point.x.is_finite() && vertex.point.y.is_finite()) {
                return Err(GeomError::InvalidInput(
                    "revolved section must have finite vertices".to_owned(),
                ));
            }
            let bulge = if forward {
                vertex.bulge
            } else {
                // Reversing the walk moves each bulge onto the segment that
                // now leaves this station, and flips its side.
                -ring.vertices[(source + count - 1) % count].bulge
            };
            let side = side_of_axis(axis_point, Vec3::Y, vertex.point);
            match side {
                Sign::Positive => positive = true,
                Sign::Negative => negative = true,
                _ => {}
            }
            Ok(Station {
                radius: vertex.point.x - axis_origin.x,
                height: vertex.point.y,
                bulge,
                on_axis: side == Sign::Zero,
                magnitude: vertex
                    .point
                    .x
                    .abs()
                    .max(vertex.point.y.abs())
                    .max(axis_origin.x.abs())
                    .max(magnitude),
            })
        })
        .collect::<GeomResult<Vec<Station>>>()?;

    if positive && negative {
        return Err(unsupported(
            "exact revolution of a section crossing the axis",
        ));
    }
    if stations
        .iter()
        .any(|station| !station.on_axis && station.radius.abs() <= epsilon)
    {
        return Err(unsupported(
            "exact revolution of a section within tolerance of the axis but not on it to the bit",
        ));
    }
    check_axis_contact(&stations, epsilon)?;
    // Mirror a section on the negative side so every radius is positive; a
    // full turn makes the two cases the same solid. `side_of_axis` is
    // positive to the left of the upward axis, which is the negative radius.
    // A mirror turns the walk clockwise, so it is walked backwards again:
    // each bulge moves onto the segment that now leaves its station, and
    // mirroring flips it back.
    let stations: Vec<Station> = if positive {
        (0..count)
            .map(|index| {
                let source = count - 1 - index;
                Station {
                    radius: -stations[source].radius,
                    height: stations[source].height,
                    bulge: stations[(source + count - 1) % count].bulge,
                    on_axis: stations[source].on_axis,
                    magnitude: stations[source].magnitude,
                }
            })
            .collect()
    } else {
        stations
    };

    build(&stations, axis_origin, epsilon)
}

/// `ring`, with each semicircle (bulge of magnitude exactly 1) between two
/// vertices exactly on the axis split at its midpoint, as `lower_arc` splits a
/// sweep of a half turn: a bulge below 1 is a lemon (refused, both ends on
/// the axis), but a bulge of 1 is a sphere's meridian, whose two quarter arcs
/// each have one end on the axis (#379).
pub(crate) fn split_axis_semicircles(ring: &ArcRing, axis_origin: Point3) -> ArcRing {
    let axis_point = Point2::new(axis_origin.x, axis_origin.y);
    let count = ring.vertices.len();
    let mut vertices = Vec::with_capacity(count + 1);
    for (index, vertex) in ring.vertices.iter().enumerate() {
        vertices.push(*vertex);
        let to = ring.vertices[(index + 1) % count].point;
        let on_axis = |p: Point2| {
            p.x.is_finite() && p.y.is_finite() && side_of_axis(axis_point, Vec3::Y, p) == Sign::Zero
        };
        if vertex.bulge.abs() == 1.0 && on_axis(vertex.point) && on_axis(to) {
            let chord = to - vertex.point;
            let length = chord.length();
            if length > 0.0 && length.is_finite() {
                // The semicircle bulges to the right of its chord for a
                // positive bulge; the quarter arcs carry `tan(pi / 8)`.
                let side = vertex.bulge.signum();
                let middle = vertex.point
                    + chord * 0.5
                    + Vec2::new(chord.y, -chord.x) / length * (0.5 * length * side);
                let quarter = side * (core::f64::consts::FRAC_PI_8).tan();
                let last = vertices.len() - 1;
                vertices[last].bulge = quarter;
                vertices.push(ArcVertex {
                    point: middle,
                    bulge: quarter,
                });
            }
        }
    }
    ArcRing::new(vertices)
}

/// What the edge leaving station `index` sweeps, judged exactly.
fn contact(stations: &[Station], index: usize) -> Option<Contact> {
    let here = stations[index];
    let there = stations[(index + 1) % stations.len()];
    match (here.on_axis, there.on_axis) {
        (false, false) => None,
        _ if here.bulge != 0.0 => Some(Contact::Arc),
        (true, true) => Some(Contact::Axis),
        _ if here.height == there.height => Some(Contact::Cap),
        _ => Some(Contact::Cone),
    }
}

/// Refuse every vertex on the axis that is not the end of an edge along the
/// axis (a pinch point, a non-manifold vertex), an arc with both ends on the
/// axis (a lemon or a spindle torus), and a cone's edge so near perpendicular to the
/// axis that it is neither a disc nor a cone to the tolerance. Whether an arc
/// with one end on the axis is a sphere is decided when its wall is built.
fn check_axis_contact(stations: &[Station], epsilon: Scalar) -> GeomResult<()> {
    let count = stations.len();
    for (index, station) in stations.iter().enumerate() {
        if !station.on_axis {
            continue;
        }
        if station.bulge != 0.0 && stations[(index + 1) % count].on_axis {
            return Err(unsupported(
                "exact revolution of a section with an arc with both ends on the axis",
            ));
        }
        let incoming = contact(stations, (index + count - 1) % count);
        let outgoing = contact(stations, index);
        match (incoming, outgoing) {
            (Some(Contact::Axis), Some(_)) | (Some(_), Some(Contact::Axis)) => {}
            (Some(Contact::Arc), _) | (_, Some(Contact::Arc)) => {
                return Err(unsupported(
                    "exact revolution of a section touching the axis at an isolated vertex where an arc ends (a pinch point or a horn torus)",
                ));
            }
            _ => {
                return Err(unsupported(
                    "exact revolution of a section touching the axis at an isolated vertex (a pinch point)",
                ));
            }
        }
        // A cone's rise is rounding, not geometry, when it is within the
        // tolerance: the edge is neither a disc (equal heights, exactly) nor
        // a cone the audit can hold to the tolerance.
        for (edge, other) in [
            (incoming, (index + count - 1) % count),
            (outgoing, (index + 1) % count),
        ] {
            if edge == Some(Contact::Cone)
                && (station.height - stations[other].height).abs() <= epsilon
            {
                return Err(unsupported(
                    "exact revolution of an edge ending on the axis within the tolerance of perpendicular to it but not exactly",
                ));
            }
        }
    }
    Ok(())
}

/// Assemble the revolved solid: one circular edge per station, one wall face
/// per segment.
fn build(stations: &[Station], axis_origin: Point3, epsilon: Scalar) -> GeomResult<ExactBRep> {
    let count = stations.len();
    let mut builder = ExactBRepBuilder::default();
    builder
        .topology_mut()
        .try_reserve(count * 2, count * 2, count * 2, count, 1, 1)
        .map_err(|_| GeomError::BudgetExceeded {
            resource: "exact revolution topology",
        })?;

    let axis_frame = |height: Scalar| frame_at(axis_origin.x, height);

    // One circular edge per station off the axis, plus a seam so each wall
    // loop closes. A station on the axis traces no circle and has none.
    let mut circles = Vec::with_capacity(count);
    let mut vertices = Vec::with_capacity(count);
    let mut points = Vec::with_capacity(count);
    for (index, station) in stations.iter().enumerate() {
        let position = Point3::new(axis_origin.x + station.radius, station.height, 0.0);
        points.push(position);
        if station.on_axis {
            circles.push(None);
            // A cone's apex or a sphere's pole is a vertex its seam ends at; a
            // station that only ends axis edges and discs has none.
            let apex = [(index + count - 1) % count, index]
                .into_iter()
                .any(|edge| matches!(contact(stations, edge), Some(Contact::Cone | Contact::Arc)));
            vertices.push(apex.then(|| builder.topology_mut().add_vertex(Vertex { position })));
            continue;
        }
        let vertex = builder.topology_mut().add_vertex(Vertex { position });
        let curve = builder.add_curve3(Curve3::Circle(Circle3 {
            frame: axis_frame(station.height),
            radius: station.radius,
        }));
        let edge = builder.topology_mut().add_edge(Edge {
            start: vertex,
            end: vertex,
            curve: Some(curve),
        });
        builder.set_edge_interval(edge, Interval::new(0.0, TAU));
        circles.push(Some(edge));
        vertices.push(Some(vertex));
    }

    // Each face with the two stations of the edge it sweeps.
    let mut faces: Vec<(FaceId, usize, usize)> = Vec::with_capacity(count);
    for index in 0..count {
        let next = (index + 1) % count;
        let here = stations[index];
        let there = stations[next];
        let face = if here.on_axis || there.on_axis {
            // `check_axis_contact` admitted only an axis edge, a disc, a
            // cone's slant and an arc.
            if here.on_axis && there.on_axis {
                continue;
            }
            if here.bulge != 0.0 {
                sphere_wall(
                    &mut builder,
                    axis_origin.x,
                    &circles,
                    &vertices,
                    stations,
                    index,
                )?
            } else if here.height == there.height {
                cap_wall(&mut builder, axis_origin.x, &circles, stations, index)?
            } else {
                straight_wall(
                    &mut builder,
                    axis_origin.x,
                    &circles,
                    &vertices,
                    &points,
                    stations,
                    index,
                    true,
                )?
            }
        } else if here.bulge != 0.0 {
            torus_wall(
                &mut builder,
                axis_origin.x,
                &circles,
                &vertices,
                stations,
                index,
            )?
        } else {
            match straight(here, there, epsilon) {
                // A degenerate face, skipped rather than emitted.
                Straight::Nothing => continue,
                Straight::Annulus => {
                    annulus_wall(&mut builder, axis_origin.x, &circles, stations, index)?
                }
                swept => straight_wall(
                    &mut builder,
                    axis_origin.x,
                    &circles,
                    &vertices,
                    &points,
                    stations,
                    index,
                    swept == Straight::Cone,
                )?,
            }
        };
        faces.push((face, index, next));
    }

    if faces.len() < 2 {
        return Err(GeomError::Degenerate(format!(
            "a revolved solid needs at least two faces, got {}",
            faces.len()
        )));
    }
    finish(builder, stations, faces)
}

/// What a straight edge off the axis sweeps.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Straight {
    /// Its ends are one point.
    Nothing,
    /// At one distance from the axis.
    Cylinder,
    /// At one height.
    Annulus,
    /// Neither, however slightly (#470).
    Cone,
}

/// What the straight edge from `here` to `there` sweeps. Radii or heights are one within
/// the rounding of the coordinates they were computed from, and never within the caller's
/// tolerance: the edge's ends would then lie off the surface named, unreported (#470).
pub(crate) fn straight(here: Station, there: Station, epsilon: Scalar) -> Straight {
    let magnitude = here
        .magnitude
        .max(there.magnitude)
        .max(here.height.abs())
        .max(there.height.abs());
    // At a tolerance of zero nothing is read.
    let one = |a: Scalar, b: Scalar| (a - b).abs() <= epsilon.min(EDGE_ROUNDING * magnitude);
    match (
        one(here.radius, there.radius),
        one(here.height, there.height),
    ) {
        (true, true) => Straight::Nothing,
        (true, false) => Straight::Cylinder,
        (false, true) => Straight::Annulus,
        (false, false) => Straight::Cone,
    }
}

/// How far apart two radii or heights may be, in units of the largest coordinate they were
/// computed from, and be one: the gate of [`CENTRE_ROUNDING`].
const EDGE_ROUNDING: Scalar = 64.0 * Scalar::EPSILON;

/// The steepest slope, radius over height, of a cone built here. Its height parameter keeps
/// 33 of a radius's 53 bits there, and a point's rounding along it is a million times the
/// point's own; past it the traced sections and the inversion of a point run out (#470).
pub(crate) const STEEPEST: Scalar = 1_048_576.0;

/// The semi-angle of the cone an oblique segment sweeps, measured so that the radius grows as
/// `r + v tan(angle)`, and the `v` of its two ends from the end `basis` it is framed at.
///
/// On a cone steeper than it is long, `v` is read from the radius: near a right angle `tan`
/// loses the last digits of the slope, which at the height given would leave the end off its
/// circle by a nanometre along the cone, and at that `v` leaves it off the cone by its rise
/// times those digits, far below rounding.
///
/// # Errors
///
/// A slope past [`STEEPEST`], or a rise that is not a number.
pub(crate) fn cone_wall(
    here: Station,
    there: Station,
    basis: Station,
) -> GeomResult<(Scalar, [Scalar; 2])> {
    let (run, rise) = (there.radius - here.radius, there.height - here.height);
    let semi_angle = (run / rise).atan();
    let slope = semi_angle.tan();
    let along = |station: Station| {
        if run.abs() > rise.abs() {
            (station.radius - basis.radius) / slope
        } else {
            station.height - basis.height
        }
    };
    let ends = [along(here), along(there)];
    // Not `>`: a NaN is refused.
    let carried = run.abs() <= STEEPEST * rise.abs();
    if !(carried && semi_angle != 0.0 && ends.iter().all(|v| v.is_finite())) {
        return Err(unsupported(
            "exact revolution of an edge so near perpendicular to the axis that a cone cannot carry its slope",
        ));
    }
    Ok((semi_angle, ends))
}

/// A cylinder or cone wall between two coaxial circles.
///
/// Both parameterise as `(angle, height)`, so one seam loop serves both: only
/// the SURFACE differs. The seam is traversed forward and reversed so the
/// loop is vertex-connected without enclosing extra area.
///
/// A cone with an end on the axis is framed at its apex, where its radius is
/// exactly zero, so the apex is at `v = 0` and the loop omits the circle
/// there (#379).
#[allow(clippy::too_many_arguments)]
fn straight_wall(
    builder: &mut ExactBRepBuilder,
    axis_x: Scalar,
    circles: &[Option<EdgeId>],
    vertices: &[Option<VertexId>],
    points: &[Point3],
    stations: &[Station],
    index: usize,
    cone: bool,
) -> GeomResult<FaceId> {
    let count = stations.len();
    let next = (index + 1) % count;
    let here = stations[index];
    let there = stations[next];

    let seam_curve = builder.add_curve3(Curve3::Line(Line3 {
        origin: points[index],
        direction: points[next] - points[index],
    }));
    let seam = builder.topology_mut().add_edge(Edge {
        start: slot(vertices, index)?,
        end: slot(vertices, next)?,
        curve: Some(seam_curve),
    });
    builder.set_edge_interval(seam, Interval::UNIT);

    // The station the surface is framed at: the apex when an end is on the
    // axis, else the start, as before.
    let basis = if there.on_axis { there } else { here };
    let (surface, [from, to]) = if cone {
        let (semi_angle, ends) = cone_wall(here, there, basis)?;
        let cone = Cone {
            frame: frame_at(axis_x, basis.height),
            radius: basis.radius,
            semi_angle,
        };
        (builder.add_surface(Surface::Cone(cone)), ends)
    } else {
        let cylinder = Cylinder {
            frame: frame_at(axis_x, here.height),
            radius: here.radius,
        };
        let ends = [0.0, there.height - here.height];
        (builder.add_surface(Surface::Cylinder(cylinder)), ends)
    };

    let loop_id = seam_loop_between(builder, circles[index], circles[next], seam, from, to);
    Ok(add_face(builder, surface, loop_id, Orientation::Forward))
}

/// How far an arc's centre may lie from the axis, in machine epsilons of the
/// largest magnitude it is computed from, for the arc to be a sphere's
/// meridian (#379).
///
/// No bulge encodes a quarter arc exactly (`tan(pi / 8)` is irrational), so
/// the centre computed from an arc that is a sphere's is a few ulps of the
/// magnitude of its coordinates off the axis. That magnitude is the vertices'
/// and the axis's (a radius is their difference, so a ball of radius 1e-3
/// about `x = 12.5` carries the rounding of 12.5), and for a section mapped
/// into an axis frame the given section's. It is a rounding gate, not a
/// tolerance: it only chooses between a sphere and a refusal, and the sphere
/// is placed exactly on the axis. It is not reported.
const CENTRE_ROUNDING: Scalar = 64.0 * Scalar::EPSILON;

/// The circle about the axis that an arc ending on it runs along: its centre's
/// height, its radius, and the latitudes of the arc's two ends.
pub(crate) struct Meridian {
    pub(crate) centre: Scalar,
    pub(crate) radius: Scalar,
    pub(crate) start: Scalar,
    pub(crate) end: Scalar,
}

/// The meridian of the arc from `here` to `there`, one of them on the axis.
///
/// The circle is centred on the axis at the height equidistant from both arc
/// ends, `c = h_pole + (r^2 + d^2) / (2 d)` for the other end at radius `r`
/// and height difference `d` from the pole, so its pole is on the axis
/// exactly, at the latitude `+-pi/2`.
///
/// An arc whose circle is not centred on the axis is a spindle or horn torus
/// (a lemon, an apple, an ogive nose): refused by name, since it bounds no
/// two-manifold solid here.
pub(crate) fn meridian(here: Station, there: Station) -> GeomResult<Meridian> {
    let arc = crate::extrude_arc::arc_geometry(
        Point2::new(here.radius, here.height),
        Point2::new(there.radius, there.height),
        here.bulge,
    )?;
    let (pole, other) = if here.on_axis {
        (here, there)
    } else {
        (there, here)
    };
    let rise = other.height - pole.height;
    let not_centred = || {
        unsupported(
            "exact revolution of an arc ending on the axis whose circle is not centred on it (spindle or horn torus)",
        )
    };
    if rise == 0.0 {
        return Err(not_centred());
    }
    let centre = pole.height + (other.radius * other.radius + rise * rise) / (2.0 * rise);
    let radius = (centre - pole.height).abs();
    let scale = here
        .radius
        .abs()
        .max(here.height.abs())
        .max(there.radius.abs())
        .max(there.height.abs())
        .max(here.magnitude)
        .max(there.magnitude)
        + arc.radius;
    let offset = (arc.centre - Point2::new(0.0, centre)).length();
    if offset.is_nan() || offset > CENTRE_ROUNDING * scale {
        return Err(not_centred());
    }
    let latitude = |station: Station| {
        if station.on_axis {
            if station.height > centre {
                core::f64::consts::FRAC_PI_2
            } else {
                -core::f64::consts::FRAC_PI_2
            }
        } else {
            (station.height - centre).atan2(station.radius)
        }
    };
    let (start, end) = (latitude(here), latitude(there));
    // The arc's own sweep and the latitudes agree on a meridian that stays
    // on one side of the axis; a whole turn apart, the arc runs across it.
    if (arc.sweep - (end - start)).abs() >= core::f64::consts::PI {
        return Err(unsupported(
            "exact revolution of a section crossing the axis",
        ));
    }
    Ok(Meridian {
        centre,
        radius,
        start,
        end,
    })
}

/// A sphere wall: an arc with one end on the axis, centred on it, swept a
/// full turn.
///
/// The sphere is framed at the centre of the arc's [`Meridian`]. Its `v` is
/// the latitude, and the seam is the meridian circle between the arc's two
/// latitudes. The loop omits the pole's circle, as a cone's does at its apex.
fn sphere_wall(
    builder: &mut ExactBRepBuilder,
    axis_x: Scalar,
    circles: &[Option<EdgeId>],
    vertices: &[Option<VertexId>],
    stations: &[Station],
    index: usize,
) -> GeomResult<FaceId> {
    let next = (index + 1) % stations.len();
    let Meridian {
        centre,
        radius,
        start,
        end,
    } = meridian(stations[index], stations[next])?;

    let surface = builder.add_surface(Surface::Sphere(Sphere {
        frame: frame_at(axis_x, centre),
        radius,
    }));
    // The seam is the meridian in the profile plane: a circle about the
    // sphere's centre, from the first latitude to the second.
    let seam_curve = builder.add_curve3(Curve3::Circle(Circle3 {
        frame: Frame3 {
            origin: Point3::new(axis_x, centre, 0.0),
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        },
        radius,
    }));
    let seam = builder.topology_mut().add_edge(Edge {
        start: slot(vertices, index)?,
        end: slot(vertices, next)?,
        curve: Some(seam_curve),
    });
    builder.set_edge_interval(seam, Interval::new(start, end));
    let loop_id = seam_loop_between(builder, circles[index], circles[next], seam, start, end);
    Ok(add_face(builder, surface, loop_id, Orientation::Forward))
}

/// The circle or vertex of a station, which a station on the axis has none of.
fn slot<T: Copy>(slots: &[Option<T>], index: usize) -> GeomResult<T> {
    slots[index]
        .ok_or_else(|| GeomError::Degenerate("a wall references a station on the axis".to_owned()))
}

/// A planar disc: the straight edge between a station off the axis and one on
/// it, exactly perpendicular to the axis, swept a full turn.
///
/// The one circle of the off-axis station bounds it; it faces the way the
/// annulus does, outward on an edge that runs inward to the axis and the
/// other way on one that leaves it.
fn cap_wall(
    builder: &mut ExactBRepBuilder,
    axis_x: Scalar,
    circles: &[Option<EdgeId>],
    stations: &[Station],
    index: usize,
) -> GeomResult<FaceId> {
    let next = (index + 1) % stations.len();
    let (rim, orientation) = if stations[index].on_axis {
        (next, Orientation::Reversed)
    } else {
        (index, Orientation::Forward)
    };
    let surface = builder.add_surface(Surface::Plane(Plane {
        frame: frame_at(axis_x, stations[rim].height),
    }));
    let loop_id = circle_loop(
        builder,
        slot(circles, rim)?,
        stations[rim].radius,
        Orientation::Forward,
    );
    Ok(add_face(builder, surface, loop_id, orientation))
}

/// A planar annulus between two circles at the same height.
fn annulus_wall(
    builder: &mut ExactBRepBuilder,
    axis_x: Scalar,
    circles: &[Option<EdgeId>],
    stations: &[Station],
    index: usize,
) -> GeomResult<FaceId> {
    let count = stations.len();
    let next = (index + 1) % count;
    let here = stations[index];
    let there = stations[next];
    let surface = builder.add_surface(Surface::Plane(Plane {
        frame: frame_at(axis_x, here.height),
    }));

    // The larger circle bounds the face and the smaller one is its hole, so
    // the two loops carry opposite orientations.
    let (outer, inner) = if here.radius > there.radius {
        (index, next)
    } else {
        (next, index)
    };
    let outer_loop = circle_loop(
        builder,
        slot(circles, outer)?,
        stations[outer].radius,
        Orientation::Forward,
    );
    let inner_loop = circle_loop(
        builder,
        slot(circles, inner)?,
        stations[inner].radius,
        Orientation::Reversed,
    );
    let orientation = if here.radius > there.radius {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    Ok(builder.topology_mut().add_face(Face {
        surface: Some(surface),
        bounds: vec![
            FaceBound {
                loop_id: outer_loop,
                orientation: Orientation::Forward,
                outer: true,
            },
            FaceBound {
                loop_id: inner_loop,
                orientation: Orientation::Forward,
                outer: false,
            },
        ],
        orientation,
    }))
}
/// A torus wall: an arc segment revolved about the axis.
///
/// A torus parameterises as `(angle about the axis, angle about the tube)`,
/// so the trim region is the SAME rectangle the cylinder and cone use -- only
/// the `v` range is the arc's own sweep instead of a height.
fn torus_wall(
    builder: &mut ExactBRepBuilder,
    axis_x: Scalar,
    circles: &[Option<EdgeId>],
    vertices: &[Option<VertexId>],
    stations: &[Station],
    index: usize,
) -> GeomResult<FaceId> {
    let count = stations.len();
    let next = (index + 1) % count;
    let here = stations[index];
    let there = stations[next];

    let arc = crate::extrude_arc::arc_geometry(
        Point2::new(here.radius, here.height),
        Point2::new(there.radius, there.height),
        here.bulge,
    )?;
    let (centre_radius, centre_height) = (arc.centre.x, arc.centre.y);

    // A tube wider than its own ring distance is a SPINDLE torus: the surface
    // passes through the axis and self-intersects, so the solid it bounds is
    // not the one the section describes.
    if arc.radius >= centre_radius.abs() - Scalar::EPSILON {
        return Err(unsupported(
            "revolved arc whose tube reaches the axis (spindle torus)",
        ));
    }
    if centre_radius <= 0.0 {
        return Err(unsupported(
            "revolved arc centred on the far side of the axis",
        ));
    }

    let surface = builder.add_surface(Surface::Torus(Torus {
        frame: frame_at(axis_x, centre_height),
        major_radius: centre_radius,
        minor_radius: arc.radius,
    }));

    // `v` is measured from the outward radial direction in the tube plane.
    let angle_of =
        |station: Station| (station.height - centre_height).atan2(station.radius - centre_radius);
    let start = angle_of(here);
    // Walk the arc in its own direction rather than taking the shorter way
    // round: the sweep says which half of the tube is material.
    let end = start + arc.sweep;

    // The seam runs ACROSS the tube, and on a torus that path is an arc, not
    // a ruling: a straight chord sags below the surface by the sagitta
    // `r*(1 - cos(sweep/2))`, which the audit reports exactly. Cylinders and
    // cones get a straight seam because their v-direction genuinely is a
    // straight ruling; a torus does not.
    let seam_frame = Frame3 {
        origin: Point3::new(axis_x + centre_radius, centre_height, 0.0),
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    };
    let seam_curve = builder.add_curve3(Curve3::Circle(Circle3 {
        frame: seam_frame,
        radius: arc.radius,
    }));
    let seam = builder.topology_mut().add_edge(Edge {
        start: slot(vertices, index)?,
        end: slot(vertices, next)?,
        curve: Some(seam_curve),
    });
    builder.set_edge_interval(seam, Interval::new(start, end));

    let loop_id = seam_loop_between(
        builder,
        Some(slot(circles, index)?),
        Some(slot(circles, next)?),
        seam,
        start,
        end,
    );
    Ok(add_face(builder, surface, loop_id, Orientation::Forward))
}
// --- shared helpers ---------------------------------------------------------

/// A surface frame on the axis at `height`, with local z along the axis.
///
/// `axis_x` is not optional: every circle in the solid is centred on the axis,
/// so a frame at x = 0 disagrees with them by exactly the axis offset. The
/// audit reports that as a pcurve error equal to `|axis_x|`.
///
/// The profile plane is `z = 0` and the axis is world `y`, so each frame puts
/// its own `z` along the axis. Its `y` is world `-z`, not `+z`: `(X, Z, Y)` is
/// LEFT-handed, and on a left-handed frame a loop running anticlockwise in
/// `(u, v)` runs clockwise about `S_u x S_v`. Every loop here is built
/// anticlockwise in its parameters, so a left-handed frame turned the whole
/// solid inside out -- consistently enough that the topological and
/// geometric audits, which only compare faces with each other, passed it.
/// `exact_properties` measured `-2 pi R A` for every revolution.
pub(crate) fn frame_at(axis_x: Scalar, height: Scalar) -> Frame3 {
    Frame3 {
        origin: Point3::new(axis_x, height, 0.0),
        x: Vec3::X,
        y: Vec3::NEG_Z,
        z: Vec3::Y,
    }
}

/// A closed loop around one circular edge, in the cap plane.
fn circle_loop(
    builder: &mut ExactBRepBuilder,
    edge: EdgeId,
    radius: Scalar,
    orientation: Orientation,
) -> LoopId {
    let pcurve = builder.add_curve2(Curve2::Circle(Circle2 {
        frame: Frame2 {
            origin: Vec2::ZERO,
            x: Vec2::X,
            y: Vec2::Y,
        },
        radius,
    }));
    let loop_id = builder.topology_mut().add_loop(Loop {
        edges: vec![EdgeUse {
            edge,
            orientation,
            pcurve: Some(pcurve),
        }],
    });
    // A reversed edge use walks the curve backwards, so its pcurve interval
    // must run backwards too. Leaving it forward puts the pcurve start
    // diametrically opposite the edge start: the audit reports the mismatch
    // as exactly twice the radius.
    let interval = match orientation {
        Orientation::Forward => Interval::new(0.0, TAU),
        Orientation::Reversed => Interval::new(TAU, 0.0),
    };
    builder.set_pcurve_interval(loop_id, 0, interval);
    loop_id
}

/// The seam loop for a wall spanning `v` from `from` to `to`: the lower
/// circle, the seam up, the upper circle back, the seam down.
///
/// A wall between two disjoint circles cannot close with two edges: a loop
/// must be vertex-connected, so the seam is traversed once each way. It adds
/// no area because the two traversals cancel. A circle that is `None` is a
/// pole or apex, a vertex: the loop omits its use and leaves a gap along the
/// pole line in the wall's parameters.
fn seam_loop_between(
    builder: &mut ExactBRepBuilder,
    lower: Option<EdgeId>,
    upper: Option<EdgeId>,
    seam: EdgeId,
    from: Scalar,
    to: Scalar,
) -> LoopId {
    let rise = to - from;
    let mut uses = Vec::with_capacity(4);
    if let Some(lower) = lower {
        uses.push((
            lower,
            Orientation::Forward,
            Line2 {
                origin: Vec2::new(0.0, from),
                direction: Vec2::X,
            },
            Interval::new(0.0, TAU),
        ));
    }
    uses.push((
        seam,
        Orientation::Forward,
        Line2 {
            origin: Vec2::new(TAU, from),
            direction: Vec2::new(0.0, rise),
        },
        Interval::UNIT,
    ));
    if let Some(upper) = upper {
        uses.push((
            upper,
            Orientation::Reversed,
            Line2 {
                origin: Vec2::new(0.0, to),
                direction: Vec2::X,
            },
            Interval::new(TAU, 0.0),
        ));
    }
    uses.push((
        seam,
        Orientation::Reversed,
        Line2 {
            origin: Vec2::new(0.0, from),
            direction: Vec2::new(0.0, rise),
        },
        Interval::new(1.0, 0.0),
    ));
    let (edges, intervals): (Vec<_>, Vec<_>) = uses
        .into_iter()
        .map(|(edge, orientation, line, interval)| {
            let pcurve = builder.add_curve2(Curve2::Line(line));
            (
                EdgeUse {
                    edge,
                    orientation,
                    pcurve: Some(pcurve),
                },
                interval,
            )
        })
        .unzip();
    let loop_id = builder.topology_mut().add_loop(Loop { edges });
    for (use_index, interval) in intervals.into_iter().enumerate() {
        builder.set_pcurve_interval(loop_id, use_index, interval);
    }
    loop_id
}

fn add_face(
    builder: &mut ExactBRepBuilder,
    surface: axiolid_brep::SurfaceId,
    loop_id: LoopId,
    orientation: Orientation,
) -> FaceId {
    builder.topology_mut().add_face(Face {
        surface: Some(surface),
        bounds: vec![FaceBound {
            loop_id,
            orientation: Orientation::Forward,
            outer: true,
        }],
        orientation,
    })
}

/// Close the faces into shells, one per connected piece of the revolved
/// section (two stations are connected by an edge between them off the
/// axis), and the shells into solids by nesting.
///
/// A section touching the axis in several places gives several pieces: a
/// cavity along the axis is a piece of its own. The pieces' ranges along the
/// axis (the heights of every station of each of its faces, an apex's
/// included) decide the nesting exactly, from heights taken from the input:
/// one strictly inside another's range is its void. A piece nested twice (a
/// solid inside a cavity) is refused. The faces already face out of the
/// material, so a void's faces face into its cavity as they are.
fn finish(
    mut builder: ExactBRepBuilder,
    stations: &[Station],
    faces: Vec<(FaceId, usize, usize)>,
) -> GeomResult<ExactBRep> {
    struct Piece {
        label: usize,
        faces: Vec<FaceId>,
        low: Scalar,
        high: Scalar,
    }
    let count = stations.len();
    let mut label: Vec<usize> = (0..count).collect();
    for index in 0..count {
        let next = (index + 1) % count;
        if stations[index].on_axis || stations[next].on_axis {
            continue;
        }
        let (a, b) = (label[index], label[next]);
        for l in label.iter_mut() {
            if *l == b {
                *l = a;
            }
        }
    }
    let mut pieces: Vec<Piece> = Vec::new();
    for (index, station) in stations.iter().enumerate() {
        if station.on_axis {
            continue;
        }
        match pieces.iter_mut().find(|piece| piece.label == label[index]) {
            Some(piece) => {
                piece.low = piece.low.min(station.height);
                piece.high = piece.high.max(station.height);
            }
            None => pieces.push(Piece {
                label: label[index],
                faces: Vec::new(),
                low: station.height,
                high: station.height,
            }),
        }
    }
    for (face, index, next) in faces {
        // The edge's station off the axis names its piece.
        let representative = if stations[index].on_axis { next } else { index };
        if let Some(piece) = pieces
            .iter_mut()
            .find(|piece| piece.label == label[representative])
        {
            piece.faces.push(face);
            // An apex or a disc's axis end lies off the piece's off-axis
            // stations; without it a cavity inside a spinning top would not
            // nest.
            for station in [index, next] {
                piece.low = piece.low.min(stations[station].height);
                piece.high = piece.high.max(stations[station].height);
            }
        }
    }
    let contains = |outer: &Piece, inner: &Piece| outer.low < inner.low && inner.high < outer.high;
    let depth: Vec<usize> = pieces
        .iter()
        .map(|piece| pieces.iter().filter(|other| contains(other, piece)).count())
        .collect();
    if depth.iter().any(|&d| d > 1) {
        return Err(unsupported(
            "exact revolution of a section with a solid nested inside a cavity",
        ));
    }
    let shells: Vec<_> = pieces
        .iter()
        .map(|piece| {
            builder.topology_mut().add_shell(Shell {
                faces: piece
                    .faces
                    .iter()
                    .map(|&face| (face, Orientation::Forward))
                    .collect(),
                closed: true,
            })
        })
        .collect();
    for outer in (0..pieces.len()).filter(|&piece| depth[piece] == 0) {
        let voids = (0..pieces.len())
            .filter(|&inner| depth[inner] == 1 && contains(&pieces[outer], &pieces[inner]))
            .map(|inner| shells[inner])
            .collect();
        builder.topology_mut().add_solid(Solid {
            outer: shells[outer],
            voids,
        });
    }
    builder.finish().map_err(|error| {
        GeomError::InvalidInput(format!("revolved solid failed validation: {error:?}"))
    })
}
