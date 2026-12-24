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
//! Two segments that meet in a corner are mitred, as the mesh sweeps are
//! (`crate::pipe`): the plane between them cuts both cylinders in one ellipse,
//! which they share.
//!
//! # What is refused
//!
//! A gap of more than the tolerance, a corner beside an arc, a chain that
//! turns back on itself, and mitres that meet within a segment. A disk that
//! reaches an arc's axis. A loop out of a plane, round which the disk comes
//! back turned. Whether far parts of the chain run into each other is not
//! looked at.

use core::f64::consts::{PI, TAU};

use axiolid_brep::{Curve2Id, ExactBRep, ExactBRepBuilder};
use axiolid_contracts::{GeomError, GeomResult, Operation};
use axiolid_core::{Frame2, Frame3, Interval, Mat3, Point2, Point3, Scalar, Tolerance, Vec2, Vec3};
use axiolid_curve::{Circle2, Circle3, Curve2, Curve3, Ellipse3, Line2, Line3, Sinusoid2};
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

    /// The direction carried on to where the way goes along `next`: turned
    /// as the way is, and no more.
    fn carried(&self, next: Vec3) -> Vec3 {
        let both = self.along + next;
        let whole = 1.0 + self.along.dot(next);
        // Turned right round there is no one way to: any will do for a
        // chain that is refused.
        if whole <= Scalar::EPSILON {
            return self.aside;
        }
        self.aside - both * (self.aside.dot(next) / whole)
    }
}

/// A piece with its wall's surface and the disk at its end.
struct Leg {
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
            let aside = before.map_or_else(|| along.any_orthonormal_vector(), |b| b.carried(along));
            let from = Station::squared(start, along, aside);
            let to = Station {
                centre: end,
                ..from
            };
            Ok(Leg {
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
            let aside = before.map_or(axis, |b| b.carried(along));
            let from = Station::squared(start, along, aside);
            let round = from.aside.dot(axis).atan2(from.aside.dot(out));
            let by = Mat3::from_axis_angle(axis, turn);
            let to = Station {
                centre: centre + by * (start - centre),
                along: by * along,
                aside: by * from.aside,
            };
            Ok(Leg {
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
/// a chain of pieces, each starting where the last ended; round a loop if it
/// is `closed`. Pieces go on smoothly in each other, or are two segments that
/// meet in a corner, which is mitred.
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
/// are not finite or have no length, and gaps; refused by name for corners
/// beside an arc, mitres that meet, a disk reaching an arc's axis, and a loop
/// the disk comes back turned from.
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
    // The mitre plane before each leg, if there is a corner.
    let mut mitres: Vec<Option<Vec3>> = Vec::with_capacity(pieces.len() + 1);
    let mut moved: Scalar = 0.0;
    for &piece in pieces {
        let next = leg(piece, legs.last().map(|l| &l.to))?;
        if let Some(Bend { radius: bend, .. }) = next.bend {
            if radius >= bend - tolerance.linear() {
                return Err(unsupported("swept disk reaching its arc's axis"));
            }
        }
        mitres.push(match legs.last() {
            Some(last) => joint(last, &next, radius, tolerance, &mut moved)?,
            None => None,
        });
        legs.push(next);
    }
    if closed {
        let (first, last) = (&legs[0], &legs[legs.len() - 1]);
        let mitre = joint(last, first, radius, tolerance, &mut moved)?;
        let turned = last.to.carried(first.from.along) - first.from.aside;
        let off = radius * turned.length();
        if off > tolerance.linear() {
            return Err(unsupported(
                "swept disk round a loop that brings it back turned",
            ));
        }
        moved = moved.max(off);
        mitres[0] = mitre;
    }
    mitres.push(if closed { mitres[0] } else { None });
    for (k, leg) in legs.iter().enumerate() {
        // Between the mitres at its ends the shortest line of the wall.
        let (near, far) = (
            leg.end(false, mitres[k], radius),
            leg.end(true, mitres[k + 1], radius),
        );
        let rise = (far.cosine - near.cosine).hypot(far.sine - near.sine);
        if leg.bend.is_none() && far.mean - near.mean - rise <= tolerance.linear() {
            return Err(unsupported("swept disk whose mitres meet within a segment"));
        }
    }

    let mut walls = Walls {
        builder: ExactBRepBuilder::default(),
        faces: Vec::new(),
    };
    // Every wall's rings, at each joint one: the ends of a loop are one.
    let mut ends: Vec<[Ring; 2]> = Vec::new();
    for wall in core::iter::once(radius).chain(bore) {
        let outward = wall == radius;
        let first = walls.ring(&legs[0].from, mitres[0], wall);
        let mut ring = first;
        for (k, leg) in legs.iter().enumerate() {
            let next = if closed && k + 1 == legs.len() {
                first
            } else {
                walls.ring(&leg.to, mitres[k + 1], wall)
            };
            let ends = [
                leg.end(false, mitres[k], wall),
                leg.end(true, mitres[k + 1], wall),
            ];
            walls.wall(leg, wall, outward, [ring, next], ends);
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

/// The plane two pieces are mitred in where they meet in a corner, by its
/// normal along both; none where they go on smoothly, and by how much not
/// quite is noted.
fn joint(
    a: &Leg,
    b: &Leg,
    radius: Scalar,
    tolerance: Tolerance,
    moved: &mut Scalar,
) -> GeomResult<Option<Vec3>> {
    let gap = a.to.centre.distance(b.from.centre);
    if gap > tolerance.linear() {
        return Err(GeomError::InvalidInput(
            "a swept disk's chain has a gap between two pieces".into(),
        ));
    }
    let (one, two) = (a.to.along, b.from.along);
    let off = gap + radius * (one - two).length();
    if off <= tolerance.linear() {
        *moved = moved.max(off);
        return Ok(None);
    }
    *moved = moved.max(gap);
    if a.bend.is_some() || b.bend.is_some() {
        return Err(unsupported("exact swept disk with a corner beside an arc"));
    }
    let both = one + two;
    if both.length() <= 1e-6 {
        return Err(unsupported("exact swept disk that turns back on itself"));
    }
    Ok(Some(both.normalize()))
}

impl Leg {
    /// How far along the wall ends at each angle round it.
    fn end(&self, far: bool, mitre: Option<Vec3>, radius: Scalar) -> Sinusoid2 {
        let at = if far { &self.to } else { &self.from };
        let mean = match &self.bend {
            Some(bend) if far => bend.turn,
            None if far => self.from.centre.distance(self.to.centre),
            _ => 0.0,
        };
        // On the plane: `normal . (w + along v) = 0`, `w` out to the wall.
        let slope = |normal: Vec3, out: Vec3| -radius * normal.dot(out) / normal.dot(at.along);
        let frame = at.frame();
        Sinusoid2 {
            mean,
            cosine: mitre.map_or(0.0, |n| slope(n, frame.x)),
            sine: mitre.map_or(0.0, |n| slope(n, frame.y)),
        }
    }
}

/// A circle, or the ellipse of a mitre, in two halves: from the carried
/// direction on, and back to it.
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

    fn ring(&mut self, at: &Station, mitre: Option<Vec3>, radius: Scalar) -> Ring {
        let frame = at.frame();
        // Out to the wall, and along it onto the mitre's plane.
        let onto = |out: Vec3| match mitre {
            Some(normal) => out - at.along * (normal.dot(out) / normal.dot(at.along)),
            None => out,
        };
        let points = [frame.x, -frame.x].map(|d| at.centre + onto(d) * radius);
        let vertices = points.map(|position| {
            let topology = self.builder.topology_mut();
            topology.add_vertex(Vertex { position })
        });
        // The ellipse is long where the plane leans, at this angle round.
        let (curve, from) = match mitre {
            Some(normal) => {
                let lean = normal.dot(frame.y).atan2(normal.dot(frame.x));
                let (sin, cos) = lean.sin_cos();
                let long = onto(frame.x * cos + frame.y * sin);
                let (x, y) = (long.normalize(), frame.y * cos - frame.x * sin);
                let ellipse = Ellipse3 {
                    frame: Frame3 {
                        origin: at.centre,
                        x,
                        y,
                        z: x.cross(y),
                    },
                    semi_axis_x: radius * long.length(),
                    semi_axis_y: radius,
                };
                (Curve3::Ellipse(ellipse), -lean)
            }
            None => (Curve3::Circle(Circle3 { frame, radius }), 0.0),
        };
        let [a, b] = vertices;
        let halves = [
            self.edge([a, b], curve.clone(), Interval::new(from, from + PI)),
            self.edge([b, a], curve, Interval::new(from + PI, from + TAU)),
        ];
        Ring {
            vertices,
            points,
            halves,
        }
    }

    /// An edge used along a curve of the face's parameters, over a span of
    /// that curve's own.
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
    fn wall(
        &mut self,
        leg: &Leg,
        radius: Scalar,
        outward: bool,
        [near, far]: [Ring; 2],
        ends: [Sinusoid2; 2],
    ) {
        // Where the parameters are at an angle round the ring, at either
        // end, and how the edges along the wall run.
        let surface = match &leg.bend {
            Some(bend) => Surface::Torus(Torus {
                frame: Frame3 {
                    origin: bend.centre,
                    x: bend.out,
                    y: bend.axis.cross(bend.out),
                    z: bend.axis,
                },
                major_radius: bend.radius,
                minor_radius: radius,
            }),
            None => Surface::Cylinder(Cylinder {
                frame: leg.from.frame(),
                radius,
            }),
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
            let across = |end: Sinusoid2| match &leg.bend {
                None if end.cosine != 0.0 || end.sine != 0.0 => Curve2::Sinusoid(end),
                _ => Curve2::Line(Line2 {
                    origin: at(0.0, end.mean),
                    direction: at(1.0, end.mean) - at(0.0, end.mean),
                }),
            };
            // Edges along the wall run over the turn, or over one.
            let whole = leg.bend.map_or(1.0, |bend| bend.turn);
            let side = |angle: Scalar| {
                let way =
                    |end: Sinusoid2| end.mean + end.cosine * angle.cos() + end.sine * angle.sin();
                let (from, to) = (at(angle, way(ends[0])), at(angle, way(ends[1])));
                Curve2::Line(Line2 {
                    origin: from,
                    direction: (to - from) / whole,
                })
            };
            let span = Interval::new(0.0, whole);
            let uses = vec![
                self.along(near.halves[half], across(ends[0]), angles, true),
                self.along(sides[1 - half], side(angles.end), span, true),
                self.along(far.halves[half], across(ends[1]), angles, false),
                self.along(sides[half], side(angles.start), span, false),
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
