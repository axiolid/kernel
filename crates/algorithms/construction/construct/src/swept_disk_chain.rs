//! Exact swept disks along smooth chains of segments and arcs (#122).
//!
//! A disk held square to a chain sweeps a cylinder along each segment and a
//! piece of a torus along each arc. Where two pieces go on smoothly their
//! walls share the disk's circle, so the body's boundary is those walls and
//! two caps, or no caps for a loop: bent bars, pipes with bends, stirrups.
//!
//! Each wall is two faces. Their common edges run where one direction of
//! the disk, carried along without turning about the chain, meets the
//! wall: a line on a cylinder, a circle about its axis on a torus.
//!
//! # What is refused
//!
//! A joint that turns, or leaves a gap, by more than the tolerance at the
//! wall: a corner has no smooth wall, and is not mitred here. A disk that
//! reaches an arc's axis. A loop out of a plane, round which the disk comes
//! back turned. Whether far parts of the chain run into each other is not
//! looked at.

use core::f64::consts::{PI, TAU};

use axiolid_brep::{Curve2Id, ExactBRep, ExactBRepBuilder};
use axiolid_contracts::{GeomError, GeomResult, Operation};
use axiolid_core::{Frame2, Frame3, Interval, Mat3, Point2, Point3, Scalar, Tolerance, Vec2, Vec3};
use axiolid_curve::{Circle2, Circle3, Curve2, Curve3, Line2, Line3};
use axiolid_surface::{Cylinder, Plane, Surface, Torus};
use axiolid_topology::{
    Edge, EdgeId, EdgeUse, Face, FaceBound, FaceId, LoopId, Orientation, Vertex, VertexId,
};

use crate::extrude_exact::{add_loop, finish_closed};
use crate::pipe::PathPiece;
use crate::BACKEND_ID;

/// A swept disk's body, and by how much its joints were read.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct DiskChain {
    /// The body.
    pub solid: ExactBRep,
    /// The farthest that a wall is from the circle it shares at a joint:
    /// what gaps and turns there amount to, within the tolerance. Rounding
    /// leaves some.
    pub moved: Scalar,
}

fn unsupported(input: &'static str) -> GeomError {
    GeomError::UnsupportedInput {
        backend: BACKEND_ID,
        operation: Operation::Sweep,
        input,
    }
}

/// The disk where two pieces meet: its centre, the way on, and the direction
/// carried along.
#[derive(Debug, Clone, Copy)]
struct Station {
    centre: Point3,
    along: Vec3,
    aside: Vec3,
}

impl Station {
    /// With the carried direction square to the way.
    fn squared(centre: Point3, along: Vec3, aside: Vec3) -> Self {
        let aside = (aside - along * aside.dot(along)).normalize();
        Self {
            centre,
            along,
            aside,
        }
    }

    /// The circle's frame: angles from the carried direction, right-handed
    /// about the way.
    fn frame(&self) -> Frame3 {
        Frame3 {
            origin: self.centre,
            x: self.aside,
            y: self.along.cross(self.aside),
            z: self.along,
        }
    }

    /// How far a circle of a radius here is from the other's.
    fn off(&self, other: &Self, radius: Scalar) -> Scalar {
        let turn = (self.along - other.along)
            .length()
            .max((self.aside - other.aside).length());
        self.centre.distance(other.centre) + radius * turn
    }
}

/// A piece with its wall's surface and the disk at its end.
struct Leg {
    piece: PathPiece,
    from: Station,
    to: Station,
    /// Of an arc, its axis for a turn to the left, the turn, and the angle
    /// round the tube of the carried direction.
    bend: Option<Bend>,
}

#[derive(Debug, Clone, Copy)]
struct Bend {
    centre: Point3,
    axis: Vec3,
    out: Vec3,
    radius: Scalar,
    turn: Scalar,
    round: Scalar,
}

fn leg(piece: PathPiece, before: Option<&Station>) -> GeomResult<Leg> {
    match piece {
        PathPiece::Segment { start, end } => {
            let along = (end - start).try_normalize().ok_or_else(|| {
                GeomError::Degenerate("a swept disk's segment has no length".into())
            })?;
            let aside = before.map_or_else(|| along.any_orthonormal_vector(), |b| b.aside);
            let from = Station::squared(start, along, aside);
            let to = Station {
                centre: end,
                ..from
            };
            Ok(Leg {
                piece,
                from,
                to,
                bend: None,
            })
        }
        PathPiece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            let radius = (start - centre).length();
            if !(radius.is_finite() && radius > 0.0 && angle.is_finite() && angle != 0.0) {
                return Err(GeomError::Degenerate(
                    "a swept disk's arc has no length".into(),
                ));
            }
            if angle.abs() >= TAU {
                return Err(unsupported(
                    "swept disk along an arc of a full turn in a chain",
                ));
            }
            // A turn to the left about the axis, whichever way it was given.
            let axis = (axis * angle.signum()).normalize();
            let turn = angle.abs();
            let out = (start - centre) / radius;
            let along = axis.cross(out);
            let aside = before.map_or(axis, |b| b.aside);
            let from = Station::squared(start, along, aside);
            let round = from.aside.dot(axis).atan2(from.aside.dot(out));
            let by = Mat3::from_axis_angle(axis, turn);
            let to = Station {
                centre: centre + by * (start - centre),
                along: by * along,
                aside: by * from.aside,
            };
            Ok(Leg {
                piece,
                from,
                to,
                bend: Some(Bend {
                    centre,
                    axis,
                    out,
                    radius,
                    turn,
                    round,
                }),
            })
        }
    }
}

/// A disk of `radius`, with an optional bore of `inner_radius`, swept along
/// a chain whose pieces go on smoothly in each other, each starting where
/// the last ended; round a loop if it is `closed`.
///
/// ```
/// use axiolid_construct::pipe::PathPiece;
/// use axiolid_construct::swept_disk_chain::swept_disk_along_chain_exact;
/// use axiolid_core::{Point3, Tolerance, Vec3};
///
/// // A bar bent by a right angle: 1 m, a bend of 0.1 m, and 0.5 m.
/// let bend = PathPiece::Arc {
///     centre: Point3::new(1.0, 0.1, 0.0),
///     axis: Vec3::Z,
///     start: Point3::new(1.0, 0.0, 0.0),
///     angle: std::f64::consts::FRAC_PI_2,
/// };
/// let at = bend.end_point();
/// let chain = [
///     PathPiece::Segment { start: Point3::ZERO, end: Point3::new(1.0, 0.0, 0.0) },
///     bend,
///     PathPiece::Segment { start: at, end: at + Vec3::Y * 0.5 },
/// ];
/// let bar = swept_disk_along_chain_exact(&chain, false, 0.01, None, Tolerance::METRE)?;
/// // Three walls in two halves each, and two caps.
/// assert_eq!(bar.solid.topology().faces().len(), 8);
/// # Ok::<(), axiolid_contracts::GeomError>(())
/// ```
///
/// # Errors
///
/// Invalid input for an empty chain, radii that make no disk, pieces that
/// are not finite or have no length; refused by name for corners and gaps, a
/// disk reaching an arc's axis, and a loop the disk comes back turned from.
/// See the [module documentation](self).
pub fn swept_disk_along_chain_exact(
    pieces: &[PathPiece],
    closed: bool,
    radius: Scalar,
    inner_radius: Option<Scalar>,
    tolerance: Tolerance,
) -> GeomResult<DiskChain> {
    if !(radius.is_finite() && radius > 0.0) {
        return Err(GeomError::InvalidInput(format!(
            "swept disk radius must be positive and finite, got {radius}"
        )));
    }
    // A bore of radius zero is no bore.
    let bore = inner_radius.filter(|&r| r != 0.0);
    if bore.is_some_and(|r| !(r.is_finite() && r > 0.0 && r < radius)) {
        return Err(GeomError::InvalidInput(format!(
            "swept disk inner radius must lie in [0, {radius}), got {inner_radius:?}"
        )));
    }
    let finite = |p: &PathPiece| p.start_point().is_finite() && p.end_point().is_finite();
    if pieces.is_empty() || !pieces.iter().all(finite) {
        return Err(GeomError::InvalidInput(
            "a swept disk's chain must have pieces, all finite".into(),
        ));
    }

    let mut legs: Vec<Leg> = Vec::with_capacity(pieces.len());
    let mut moved: Scalar = 0.0;
    for &piece in pieces {
        let next = leg(piece, legs.last().map(|l| &l.to))?;
        if let Some(Bend { radius: bend, .. }) = next.bend {
            if radius >= bend - tolerance.linear() {
                return Err(unsupported("swept disk reaching its arc's axis"));
            }
        }
        if let Some(last) = legs.last() {
            moved = moved.max(joint(&last.to, &next.from, radius, tolerance)?);
        }
        legs.push(next);
    }
    if closed {
        let (first, last) = (&legs[0].from, &legs[legs.len() - 1].to);
        // The way and the place first: a corner is one however the disk turns.
        let straight = Station {
            aside: first.aside,
            ..*last
        };
        joint(&straight, first, radius, tolerance)?;
        let off = last.off(first, radius);
        if off > tolerance.linear() {
            return Err(unsupported(
                "swept disk round a loop that brings it back turned",
            ));
        }
        moved = moved.max(off);
    }

    let mut walls = Walls {
        builder: ExactBRepBuilder::default(),
        faces: Vec::new(),
    };
    // Every wall's rings, at each joint one: the ends of a loop are one.
    let mut ends: Vec<[Ring; 2]> = Vec::new();
    for wall in core::iter::once(radius).chain(bore) {
        let outward = wall == radius;
        let first = walls.ring(&legs[0].from, wall);
        let mut ring = first;
        for (k, leg) in legs.iter().enumerate() {
            let next = if closed && k + 1 == legs.len() {
                first
            } else {
                walls.ring(&leg.to, wall)
            };
            walls.wall(leg, wall, outward, [ring, next]);
            ring = next;
        }
        ends.push([first, ring]);
    }
    if !closed {
        let rings = |end: usize| ends.iter().map(|e| e[end]).collect::<Vec<_>>();
        walls.cap(&legs[0].from, &rings(0), radius, bore, true);
        walls.cap(&legs[legs.len() - 1].to, &rings(1), radius, bore, false);
    }
    let Walls { builder, faces } = walls;
    let solid = if closed && bore.is_some() {
        // The bore of a loop is a shell of its own.
        let (outer, inner) = faces.split_at(2 * legs.len());
        crate::extrude_exact::finish_with_void(builder, outer.to_vec(), inner.to_vec())?
    } else {
        finish_closed(builder, faces)?
    };
    Ok(DiskChain { solid, moved })
}

/// How far two pieces' circles are apart where they meet, if they go on
/// smoothly.
fn joint(a: &Station, b: &Station, radius: Scalar, tolerance: Tolerance) -> GeomResult<Scalar> {
    if a.centre.distance(b.centre) > tolerance.linear() {
        return Err(GeomError::InvalidInput(
            "a swept disk's chain has a gap between two pieces".into(),
        ));
    }
    let off = a.off(b, radius);
    if off > tolerance.linear() {
        return Err(unsupported("exact swept disk along a chain with a corner"));
    }
    Ok(off)
}

/// A circle in two halves: from the carried direction on, and back to it.
#[derive(Debug, Clone, Copy)]
struct Ring {
    vertices: [VertexId; 2],
    points: [Point3; 2],
    halves: [EdgeId; 2],
}

struct Walls {
    builder: ExactBRepBuilder,
    faces: Vec<FaceId>,
}

type Use = (EdgeUse<Curve2Id>, Interval);

impl Walls {
    fn edge(&mut self, ends: [VertexId; 2], curve: Curve3, span: Interval) -> EdgeId {
        let curve = self.builder.add_curve3(curve);
        let edge = self.builder.topology_mut().add_edge(Edge {
            start: ends[0],
            end: ends[1],
            curve: Some(curve),
        });
        self.builder.set_edge_interval(edge, span);
        edge
    }

    fn ring(&mut self, at: &Station, radius: Scalar) -> Ring {
        let points = [at.aside, -at.aside].map(|d| at.centre + d * radius);
        let vertices = points.map(|position| {
            let topology = self.builder.topology_mut();
            topology.add_vertex(Vertex { position })
        });
        let circle = Curve3::Circle(Circle3 {
            frame: at.frame(),
            radius,
        });
        let [a, b] = vertices;
        let halves = [
            self.edge([a, b], circle.clone(), Interval::new(0.0, PI)),
            self.edge([b, a], circle, Interval::new(PI, TAU)),
        ];
        Ring {
            vertices,
            points,
            halves,
        }
    }

    /// An edge used along a line of the face's parameters, over a span of
    /// the edge's own.
    fn on(&mut self, edge: EdgeId, line: Line2, span: Interval, forward: bool) -> Use {
        self.along(edge, Curve2::Line(line), span, forward)
    }

    fn along(&mut self, edge: EdgeId, pcurve: Curve2, span: Interval, forward: bool) -> Use {
        let pcurve = Some(self.builder.add_curve2(pcurve));
        let (orientation, span) = if forward {
            (Orientation::Forward, span)
        } else {
            (Orientation::Reversed, Interval::new(span.end, span.start))
        };
        let use_ = EdgeUse {
            edge,
            orientation,
            pcurve,
        };
        (use_, span)
    }

    fn close(&mut self, uses: Vec<Use>) -> LoopId {
        let (uses, spans) = uses.into_iter().unzip();
        add_loop(&mut self.builder, uses, spans)
    }

    fn face(&mut self, surface: Surface, loops: Vec<LoopId>, orientation: Orientation) {
        let surface = Some(self.builder.add_surface(surface));
        let bound = |(k, loop_id)| FaceBound {
            loop_id,
            orientation: Orientation::Forward,
            outer: k == 0,
        };
        let face = Face {
            surface,
            bounds: loops.into_iter().enumerate().map(bound).collect(),
            orientation,
        };
        self.faces.push(self.builder.topology_mut().add_face(face));
    }

    /// The wall round one piece, between two rings.
    fn wall(&mut self, leg: &Leg, radius: Scalar, outward: bool, [near, far]: [Ring; 2]) {
        // Where the parameters are at an angle round the ring, at either
        // end, and how the edges along the wall run.
        let (surface, length) = match (&leg.bend, leg.piece) {
            (Some(bend), _) => (
                Surface::Torus(Torus {
                    frame: Frame3 {
                        origin: bend.centre,
                        x: bend.out,
                        y: bend.axis.cross(bend.out),
                        z: bend.axis,
                    },
                    major_radius: bend.radius,
                    minor_radius: radius,
                }),
                bend.turn,
            ),
            (None, _) => (
                Surface::Cylinder(Cylinder {
                    frame: leg.from.frame(),
                    radius,
                }),
                leg.from.centre.distance(leg.to.centre),
            ),
        };
        // A torus has the way first and the ring, the other way round, second.
        let at = |angle: Scalar, way: Scalar| match &leg.bend {
            Some(bend) => Point2::new(way, bend.round - angle),
            None => Point2::new(angle, way),
        };
        let sides = [0, 1].map(|k| {
            let ends = [near.vertices[k], far.vertices[k]];
            match &leg.bend {
                Some(bend) => {
                    let (sin, cos) = (bend.round - PI * k as Scalar).sin_cos();
                    let frame = Frame3 {
                        origin: bend.centre + bend.axis * (radius * sin),
                        x: bend.out,
                        y: bend.axis.cross(bend.out),
                        z: bend.axis,
                    };
                    let circle = Curve3::Circle(Circle3 {
                        frame,
                        radius: bend.radius + radius * cos,
                    });
                    self.edge(ends, circle, Interval::new(0.0, bend.turn))
                }
                None => {
                    let line = Curve3::Line(Line3 {
                        origin: near.points[k],
                        direction: far.points[k] - near.points[k],
                    });
                    self.edge(ends, line, Interval::UNIT)
                }
            }
        });
        for half in 0..2 {
            let angles = Interval::new(PI * half as Scalar, PI * (half + 1) as Scalar);
            let across = |way: Scalar| Line2 {
                origin: at(0.0, way),
                direction: at(1.0, way) - at(0.0, way),
            };
            // Edges along the wall run over the turn, or over one.
            let whole = if leg.bend.is_some() { length } else { 1.0 };
            let side = |angle: Scalar| Line2 {
                origin: at(angle, 0.0),
                direction: (at(angle, length) - at(angle, 0.0)) / whole,
            };
            let span = Interval::new(0.0, whole);
            let uses = vec![
                self.on(near.halves[half], across(0.0), angles, true),
                self.on(sides[1 - half], side(angles.end), span, true),
                self.on(far.halves[half], across(length), angles, false),
                self.on(sides[half], side(angles.start), span, false),
            ];
            let wall = self.close(uses);
            let facing = if outward {
                Orientation::Forward
            } else {
                Orientation::Reversed
            };
            self.face(surface.clone(), vec![wall], facing);
        }
    }

    /// The disk at an end, with its bore.
    fn cap(
        &mut self,
        at: &Station,
        rings: &[Ring],
        radius: Scalar,
        bore: Option<Scalar>,
        start: bool,
    ) {
        let mut loops = Vec::with_capacity(2);
        for (ring, radius) in rings.iter().zip(core::iter::once(radius).chain(bore)) {
            let circle = Curve2::Circle(Circle2 {
                frame: Frame2 {
                    origin: Point2::ZERO,
                    x: Vec2::X,
                    y: Vec2::Y,
                },
                radius,
            });
            // Round the disk to the left, round its bore to the right.
            let forward = loops.is_empty();
            let mut uses: Vec<Use> = [Interval::new(0.0, PI), Interval::new(PI, TAU)]
                .into_iter()
                .zip(ring.halves)
                .map(|(span, half)| self.along(half, circle.clone(), span, forward))
                .collect();
            if !forward {
                uses.reverse();
            }
            loops.push(self.close(uses));
        }
        let facing = if start {
            Orientation::Reversed
        } else {
            Orientation::Forward
        };
        self.face(Surface::Plane(Plane { frame: at.frame() }), loops, facing);
    }
}
