//! Fillets and chamfers along edges of exact solids (#121, ADR 0119).
//!
//! Across an edge that is straight or a circle, faces that run along it look the same everywhere: two
//! lines or arcs in a plane. The blend is found there, once, and the piece between it and the edge is
//! swept along the edge into a tool: a prism, or a solid of revolution. A convex edge loses the tool, a
//! concave one gains it, by the exact boolean. A round blend is so a cylinder or a torus, and touches
//! the faces it joins without a corner.
//!
//! Edges that go on smoothly are taken along. Where three edges with one radius meet in a corner of
//! flat faces, a ball touches all three; where two meet, or chamfers, they are mitred.

use std::collections::HashMap;

use axiolid_brep::{ExactBRep, ExactBRepBuilder, Operand};
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_construct::loft_exact::loft_polygon_stations_exact;
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_core::{
    BooleanOperator, Frame2, Frame3, Interval, Mat3, Point2, Point3, Scalar, Tolerance, Transform3,
    Vec2, Vec3,
};
use axiolid_curve::{Circle2, Circle3, Curve2, Curve3, Line2};
use axiolid_evaluate::surface::{locate, normal};
use axiolid_measure::FaceDomain;
use axiolid_profile::{Contour, ContourProfile, Profile, ProfileSegment, RectangleProfile};
use axiolid_surface::{Sphere, Surface};
use axiolid_topology::{EdgeId, FaceId, VertexId};

use crate::classify::{Solid, Start};
use crate::form::{place, positive, FormError, Formed};
use crate::{boolean_with_sources, BooleanError};

/// What takes the place of an edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Blend {
    /// The way of a ball of this radius rolling along both faces.
    Fillet(Scalar),
    /// A flat between lines so far from the edge on both faces, measured along each across the edge.
    Chamfer(Scalar),
}

/// Blend edges of a solid, and those they go on in smoothly.
///
/// The edges are of `body`, whose faces beside them must run along: planes, cylinders and cones, and
/// about a circular edge spheres and tori with its axis. The faces named in the result are the blends.
///
/// ```
/// use axiolid_brep_boolean::blend::{blend_edges, Blend};
/// use axiolid_construct::extrude::extrude_profile_exact;
/// use axiolid_core::{Tolerance, Vec3};
/// use axiolid_profile::{CircleProfile, Profile};
///
/// let round = Profile::Circle(CircleProfile { radius: 1.0, thickness: None });
/// let pin = extrude_profile_exact(&round, Vec3::Z, 3.0, Tolerance::METRE)?;
/// // Its two rims are the only edges on circles.
/// let topology = pin.topology();
/// let rims: Vec<_> = (0..topology.edges().len())
///     .filter(|&k| topology.edges()[k].start == topology.edges()[k].end)
///     .filter_map(|k| topology.edge_id_at(k))
///     .collect();
/// let made = blend_edges(&pin, &rims, Blend::Fillet(0.2), Tolerance::METRE)?;
/// assert_eq!(made.faces.len(), 2);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`FormError::Invalid`] for a size that is not positive, an edge that is not there, that joins two
/// faces smoothly or whose faces do not run along it, one that ends on a face the blend cannot be cut
/// off by, and a corner where a convex and a concave edge are blended; [`FormError::TooLarge`] where
/// the blend does not fit on the faces; and what a boolean refuses.
pub fn blend_edges(
    body: &ExactBRep,
    edges: &[EdgeId],
    blend: Blend,
    tolerance: Tolerance,
) -> Result<Formed, FormError> {
    let (Blend::Fillet(size) | Blend::Chamfer(size)) = blend;
    positive(size, "a blend's size must be positive")?;
    if edges.is_empty() {
        return Err(FormError::Invalid("no edge to blend"));
    }
    let around = Around::new(body, blend, tolerance)?;
    let mut chosen: Vec<Along> = Vec::new();
    let mut waiting: Vec<EdgeId> = edges.iter().rev().copied().collect();
    while let Some(edge) = waiting.pop() {
        if chosen.iter().any(|a| a.edge == edge) {
            continue;
        }
        let along = around.along(edge)?;
        for end in [0, 1] {
            waiting.extend(around.goes_on(&along, end));
        }
        chosen.push(along);
    }
    let ends = around.ends(&chosen)?;

    let mut made = Formed {
        solid: body.clone(),
        faces: Vec::new(),
        reports: Vec::new(),
    };
    // For each face the face of the body it is of, or the blend, or a side of a tool.
    let faces = body.topology().faces().len();
    let mut tags: Vec<Tag> = (0..faces).map(Tag::Body).collect();
    for (k, along) in chosen.iter().enumerate() {
        let (tool, of) = along.tool(k, &ends[k], tolerance)?;
        let operator = if along.convex {
            BooleanOperator::Difference
        } else {
            BooleanOperator::Union
        };
        add(&mut made, &mut tags, &tool, &of, operator, tolerance)?;
    }
    for ball in around.balls(&chosen)? {
        let tool = ball.tool(tolerance)?;
        let of = Ball::tags(&tool);
        let operator = if ball.convex {
            BooleanOperator::Difference
        } else {
            BooleanOperator::Union
        };
        add(&mut made, &mut tags, &tool, &of, operator, tolerance)?;
    }
    around.fits(&made.solid, &tags, &chosen)?;
    let blends = tags
        .iter()
        .enumerate()
        .filter(|(_, t)| matches!(t, Tag::Blend(_) | Tag::Ball));
    made.faces = blends
        .filter_map(|(k, _)| made.solid.topology().face_id_at(k))
        .collect();
    Ok(made)
}

/// What a face of the solid on the way is.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Tag {
    /// Of the body's face.
    Body(usize),
    /// The blend of the edge.
    Blend(usize),
    Ball,
    /// The end of a tool, flat across the edge; it may show where the edge runs into a wall.
    End,
    /// A side of a tool along a face of the body: it shows where the face is too small.
    Side,
}

fn add(
    made: &mut Formed,
    tags: &mut Vec<Tag>,
    tool: &ExactBRep,
    of: &[Tag],
    operator: BooleanOperator,
    tolerance: Tolerance,
) -> Result<(), FormError> {
    let (solid, report, sources) = boolean_with_sources(&made.solid, tool, operator, tolerance)?;
    *tags = sources
        .iter()
        .map(|s| match s.operand {
            Operand::Subject => tags[s.face.index()],
            Operand::Tool => of[s.face.index()],
        })
        .collect();
    made.solid = solid;
    made.reports.push(report);
    Ok(())
}

/// A face as it is cut across the edge, in the plane's own coordinates.
#[derive(Debug, Clone, Copy)]
enum Trace {
    /// Through the edge along a unit vector, which points into the face.
    Line(Vec2),
    /// About a centre, and the way along it from the edge into the face.
    Circle(Point2, Vec2),
}

/// One edge, and the blend across it.
struct Along {
    edge: EdgeId,
    faces: [FaceId; 2],
    convex: bool,
    path: Path,
    /// The edge in the plane across it, and where the blend leaves the two faces.
    corner: Point2,
    traces: [Trace; 2],
    touch: [Point2; 2],
    /// The centre of a round blend.
    centre: Option<Point2>,
}

/// How a tool ends.
#[derive(Debug, Clone, Copy)]
enum End {
    /// Flat across the edge, so far beyond its end, as a length or an angle; or short of it.
    Flat(Scalar),
    /// So far beyond at first and then cut off by a plane, at which the next blend begins.
    Mitre(Scalar, Point3, Vec3),
}

/// How the plane across an edge moves along it.
#[derive(Debug, Clone, Copy)]
enum Path {
    /// From a point along `z`, so far.
    Straight(Frame3, Scalar),
    /// About `y`, from `x` towards `-z`, by an angle.
    Round(Frame3, Scalar),
}

impl Path {
    /// The plane's frame at one end: `x` and `y` in it, `z` along the edge there for a straight one and
    /// against it for a round one.
    fn frame(&self, end: usize) -> Frame3 {
        match *self {
            Self::Straight(f, long) => Frame3 {
                origin: f.origin + f.z * (long * end as Scalar),
                ..f
            },
            Self::Round(f, angle) => {
                let turn = Mat3::from_axis_angle(f.y, angle * end as Scalar);
                Frame3 {
                    x: turn * f.x,
                    z: turn * f.z,
                    ..f
                }
            }
        }
    }

    fn at(&self, end: usize, p: Point2) -> Point3 {
        let f = self.frame(end);
        f.origin + f.x * p.x + f.y * p.y
    }

    /// The way on beyond an end.
    fn beyond(&self, end: usize) -> Vec3 {
        let along = match self {
            Self::Straight(f, _) => f.z,
            Self::Round(..) => -self.frame(end).z,
        };
        if end == 0 {
            -along
        } else {
            along
        }
    }
}

/// The body and what is asked of it time and again.
struct Around<'a> {
    body: &'a ExactBRep,
    solid: Solid<'a>,
    /// The faces beside each edge.
    beside: Vec<Vec<FaceId>>,
    /// The edges at each vertex.
    at: HashMap<VertexId, Vec<EdgeId>>,
    blend: Blend,
    size: Scalar,
    tolerance: Tolerance,
}

impl<'a> Around<'a> {
    fn new(body: &'a ExactBRep, blend: Blend, tolerance: Tolerance) -> Result<Self, FormError> {
        let topology = body.topology();
        let mut beside = vec![Vec::new(); topology.edges().len()];
        for (k, face) in topology.faces().iter().enumerate() {
            let id = topology
                .face_id_at(k)
                .ok_or(BooleanError::DanglingReference)?;
            for bound in &face.bounds {
                for used in &topology.loops()[bound.loop_id.index()].edges {
                    beside[used.edge.index()].push(id);
                }
            }
        }
        let mut at: HashMap<VertexId, Vec<EdgeId>> = HashMap::new();
        for (k, edge) in topology.edges().iter().enumerate() {
            let id = topology
                .edge_id_at(k)
                .ok_or(BooleanError::DanglingReference)?;
            at.entry(edge.start).or_default().push(id);
            if edge.end != edge.start {
                at.entry(edge.end).or_default().push(id);
            }
        }
        let (Blend::Fillet(size) | Blend::Chamfer(size)) = blend;
        Ok(Self {
            body,
            solid: Solid::new(body, tolerance)?,
            beside,
            at,
            blend,
            size,
            tolerance,
        })
    }

    fn point(&self, vertex: VertexId) -> Point3 {
        self.body.topology().vertices()[vertex.index()].position
    }

    fn surface(&self, face: FaceId) -> Result<&'a Surface, FormError> {
        let record = &self.body.topology().faces()[face.index()];
        let surface = record
            .surface
            .and_then(|s| self.body.surfaces().get(s.index()));
        Ok(surface.ok_or(BooleanError::DanglingReference)?)
    }

    /// The path of an edge, and where the edge is in the plane across.
    fn path(&self, edge: EdgeId) -> Result<(Path, Point2), FormError> {
        let record = self
            .body
            .topology()
            .edges()
            .get(edge.index())
            .ok_or(FormError::Invalid("an edge to blend is not in the body"))?;
        let curve = record
            .curve
            .and_then(|c| self.body.curves3().get(c.index()));
        let (from, to) = (self.point(record.start), self.point(record.end));
        match curve {
            None | Some(Curve3::Line(_)) => {
                let z = (to - from).normalize();
                let x = z.any_orthonormal_vector();
                let frame = Frame3 {
                    origin: from,
                    x,
                    y: z.cross(x),
                    z,
                };
                Ok((Path::Straight(frame, from.distance(to)), Point2::ZERO))
            }
            Some(Curve3::Circle(circle)) => {
                let span = self
                    .body
                    .edge_interval(edge)
                    .ok_or(BooleanError::DanglingReference)?;
                let (f, angle) = (circle.frame, span.end - span.start);
                let (sin, cos) = span.start.sin_cos();
                let x = f.x * cos + f.y * sin;
                // The angle runs from `x` to `y` of the circle, about its axis.
                let frame = Frame3 {
                    origin: f.origin,
                    x,
                    y: f.z,
                    z: x.cross(f.z),
                };
                let path = if angle > 0.0 {
                    Path::Round(frame, angle)
                } else {
                    // About the axis turned over, so that it always runs forward.
                    Path::Round(
                        Frame3 {
                            y: -f.z,
                            z: x.cross(-f.z),
                            ..frame
                        },
                        -angle,
                    )
                };
                Ok((path, Point2::new(circle.radius, 0.0)))
            }
            _ => Err(FormError::Invalid(
                "only straight and circular edges are blended",
            )),
        }
    }

    /// Where a face's trace goes from the edge, in the plane across it at one end or in its middle.
    fn trace(&self, face: FaceId, path: &Path, corner: Point2) -> Result<Trace, FormError> {
        let surface = self.surface(face)?;
        let far = FormError::Invalid("a face beside an edge to blend does not run along it");
        let near = self.tolerance.linear();
        let straight = |a: Vec3, b: Vec3| {
            a.normalize().cross(b.normalize()).length() <= self.tolerance.angular().max(1e-9)
        };
        let frame = path.frame(0);
        let flat = |p: Point3| {
            let q = p - frame.origin;
            Point2::new(q.dot(frame.x), q.dot(frame.y))
        };
        // The axis of the sweep: along a straight edge, or about which a round one turns.
        let circle = match (path, surface) {
            (Path::Straight(f, _), Surface::Cylinder(c)) if straight(c.frame.z, f.z) => {
                Some(flat(c.frame.origin))
            }
            (Path::Straight(f, _), Surface::Plane(p))
                if p.frame.z.dot(f.z).abs() <= 1e-9_f64.max(self.tolerance.angular()) =>
            {
                None
            }
            (Path::Round(f, _), Surface::Plane(p)) if straight(p.frame.z, f.y) => None,
            (Path::Round(f, _), Surface::Cylinder(c))
                if straight(c.frame.z, f.y) && flat(c.frame.origin).x.abs() <= near =>
            {
                None
            }
            (Path::Round(f, _), Surface::Cone(c))
                if straight(c.frame.z, f.y) && flat(c.frame.origin).x.abs() <= near =>
            {
                None
            }
            (Path::Round(..), Surface::Sphere(s)) if flat(s.frame.origin).x.abs() <= near => {
                Some(flat(s.frame.origin))
            }
            (Path::Round(f, _), Surface::Torus(t))
                if straight(t.frame.z, f.y) && flat(t.frame.origin).x.abs() <= near =>
            {
                let tube = Point2::new(t.major_radius, flat(t.frame.origin).y);
                Some(tube)
            }
            _ => return Err(far),
        };
        let start = path.at(0, corner);
        let (u, v) =
            locate(surface, start, self.tolerance).map_err(|_| BooleanError::Evaluation)?;
        let across = normal(surface, u, v).map_err(|_| BooleanError::Evaluation)?;
        let across = Vec2::new(across.dot(frame.x), across.dot(frame.y));
        let way = across.perp().try_normalize().ok_or(far)?;
        // Into the face: tried in the middle of the edge, away from what is at its ends.
        let half = match *path {
            Path::Straight(f, long) => Path::Straight(f, 0.5 * long),
            Path::Round(f, angle) => Path::Round(f, 0.5 * angle),
        };
        let domain = FaceDomain::new(self.body, face, self.tolerance)
            .map_err(BooleanError::Measure)?
            .ok_or(BooleanError::UnsupportedTrim)?;
        for part in [1e-2, 1e-3] {
            let inside = |way: Vec2| -> Result<Option<bool>, FormError> {
                let step = part * self.size;
                let p = match circle {
                    Some(centre) => {
                        let r = corner - centre;
                        let turn = step / r.length() * r.perp_dot(way).signum();
                        centre + Vec2::from_angle(turn).rotate(r)
                    }
                    None => corner + way * step,
                };
                let (u, v) = locate(surface, half.at(1, p), self.tolerance)
                    .map_err(|_| BooleanError::Evaluation)?;
                Ok(domain
                    .contains(Point2::new(u, v))
                    .map_err(BooleanError::Measure)?)
            };
            let way = match (inside(way)?, inside(-way)?) {
                (Some(true), Some(false)) => way,
                (Some(false), Some(true)) => -way,
                _ => continue,
            };
            return Ok(circle.map_or(Trace::Line(way), |centre| Trace::Circle(centre, way)));
        }
        Err(FormError::TooLarge)
    }

    fn along(&self, edge: EdgeId) -> Result<Along, FormError> {
        let (path, corner) = self.path(edge)?;
        let &[one, two] = self.beside[edge.index()].as_slice() else {
            return Err(FormError::Invalid(
                "an edge to blend is not between two faces",
            ));
        };
        if one == two {
            return Err(FormError::Invalid(
                "an edge to blend has one face on both sides",
            ));
        }
        let traces = [
            self.trace(one, &path, corner)?,
            self.trace(two, &path, corner)?,
        ];
        let ways = traces.map(|t| match t {
            Trace::Line(way) | Trace::Circle(_, way) => way,
        });
        if ways[0].perp_dot(ways[1]).abs() <= 1e-6 {
            return Err(FormError::Invalid(
                "the faces beside an edge to blend meet smoothly",
            ));
        }
        let between = (ways[0] + ways[1]).normalize();
        let half = match path {
            Path::Straight(f, long) => Path::Straight(f, 0.5 * long),
            Path::Round(f, angle) => Path::Round(f, 0.5 * angle),
        };
        let convex = self.solid.contains(
            half.at(1, corner + between * (1e-2 * self.size)),
            Start::Exact(&[]),
            self.tolerance,
        )?;
        let (centre, touch) = match self.blend {
            Blend::Chamfer(size) => (None, traces.map(|t| t.at(corner, size))),
            Blend::Fillet(radius) => {
                let (centre, touch) = roll(corner, &traces, radius).ok_or(FormError::TooLarge)?;
                (Some(centre), touch)
            }
        };
        Ok(Along {
            edge,
            faces: [one, two],
            convex,
            path,
            corner,
            traces,
            touch,
            centre,
        })
    }

    fn vertex(&self, edge: EdgeId, end: usize) -> VertexId {
        let edge = &self.body.topology().edges()[edge.index()];
        if end == 0 {
            edge.start
        } else {
            edge.end
        }
    }

    /// The edge an edge goes on in without a turn, its faces going on too.
    fn goes_on(&self, along: &Along, end: usize) -> Option<EdgeId> {
        let vertex = self.vertex(along.edge, end);
        let (beyond, here) = (along.path.beyond(end), along.ways(end));
        self.at[&vertex]
            .iter()
            .copied()
            .filter(|e| *e != along.edge)
            .find(|&e| {
                let Ok(other) = self.along(e) else {
                    return false;
                };
                let theirs = usize::from(self.vertex(e, 0) != vertex);
                let near = |a: Vec3, b: Vec3| a.distance(b) <= 1e-6;
                let [a, b] = other.ways(theirs);
                other.convex == along.convex
                    && near(other.path.beyond(theirs), -beyond)
                    && (near(a, here[0]) && near(b, here[1])
                        || near(a, here[1]) && near(b, here[0]))
            })
    }

    /// How each tool ends.
    fn ends(&self, chosen: &[Along]) -> Result<Vec<[End; 2]>, FormError> {
        let one = |along: &Along| {
            if self.vertex(along.edge, 0) == self.vertex(along.edge, 1) {
                return Ok([End::Flat(0.0); 2]);
            }
            Ok([self.end(along, 0, chosen)?, self.end(along, 1, chosen)?])
        };
        chosen.iter().map(one).collect()
    }

    fn end(&self, along: &Along, end: usize, chosen: &[Along]) -> Result<End, FormError> {
        if self.goes_on(along, end).is_some() {
            return Ok(End::Flat(0.0));
        }
        let vertex = self.vertex(along.edge, end);
        let start = self.point(vertex);
        let beyond = along.path.beyond(end);
        let met = |o: &&Along| {
            o.edge != along.edge && [0, 1].iter().any(|&e| self.vertex(o.edge, e) == vertex)
        };
        let met: Vec<&Along> = chosen.iter().filter(met).collect();
        if met.iter().any(|o| o.convex != along.convex) {
            return Err(FormError::Invalid(
                "a convex and a concave edge to blend meet in a corner",
            ));
        }
        if let Some(ball) = self.ball(vertex, chosen)? {
            return Ok(End::Flat((ball.centre - start).dot(beyond)));
        }
        // Of two round blends that touch one flat face the axes meet, and the cylinders cross in the
        // plane that halves the angle between them.
        let mitre = match met.as_slice() {
            [other] if along.centre.is_some() => self.mitre(along, end, other, vertex)?,
            _ => None,
        };
        // Just beyond the end, in the middle of the tool: air or material?
        let middle = (along.corner + along.touch[0] + along.touch[1]) / 3.0;
        let probe = along.path.at(end, middle);
        let solid = self.solid.contains(
            probe + beyond * (1e-3 * self.size),
            Start::Exact(&[]),
            self.tolerance,
        )?;
        // A cut goes on through air and a filling through material. The other way they stop at the end.
        let on = solid != along.convex || mitre.is_some();
        let mut planes = Vec::new();
        for &face in self.at[&vertex]
            .iter()
            .flat_map(|e| &self.beside[e.index()])
        {
            if along.faces.contains(&face) {
                continue;
            }
            let Surface::Plane(plane) = self.surface(face)? else {
                return Err(FormError::Invalid(
                    "an edge to blend ends on a face that is not flat",
                ));
            };
            planes.push(plane.frame.z);
        }
        planes.extend(mitre);
        let mut most: Scalar = 0.0;
        for across in planes {
            let slant = across.dot(beyond);
            if slant.abs() < 1e-3 {
                continue;
            }
            for q in along.outline() {
                // Straight on to the plane; about an axis it is no farther for so small a piece.
                let ahead = (start - along.path.at(end, q)).dot(across) / slant;
                if !on && ahead.abs() > self.tolerance.linear() {
                    return Err(FormError::Invalid(
                        "an edge to blend ends on a slanted face",
                    ));
                }
                most = most.max(ahead);
            }
        }
        if !on {
            return Ok(End::Flat(0.0));
        }
        let length = most + 0.1 * self.size;
        let far = match along.path {
            Path::Straight(..) => length,
            Path::Round(..) => {
                let least = along
                    .outline()
                    .map(|q| q.x)
                    .fold(Scalar::INFINITY, Scalar::min);
                // As the way to a slanted plane bends off from straight.
                2.0 * (length / least).atan()
            }
        };
        Ok(mitre.map_or(End::Flat(far), |across| End::Mitre(far, start, across)))
    }

    /// The normal, away from an edge at one end, of the plane in which its round blend meets that of
    /// another.
    fn mitre(
        &self,
        along: &Along,
        end: usize,
        other: &Along,
        vertex: VertexId,
    ) -> Result<Option<Vec3>, FormError> {
        if !matches!(
            (along.path, other.path),
            (Path::Straight(..), Path::Straight(..))
        ) {
            return Ok(None);
        }
        let Some(&shared) = along.faces.iter().find(|f| other.faces.contains(f)) else {
            return Ok(None);
        };
        if !matches!(self.surface(shared)?, Surface::Plane(_)) {
            return Ok(None);
        }
        let theirs = usize::from(self.vertex(other.edge, 0) != vertex);
        Ok((along.path.beyond(end) - other.path.beyond(theirs)).try_normalize())
    }

    /// The balls in corners of three flat faces whose edges all get one round blend.
    fn balls(&self, chosen: &[Along]) -> Result<Vec<Ball>, FormError> {
        let mut corners: Vec<VertexId> = Vec::new();
        for along in chosen {
            for vertex in [0, 1].map(|end| self.vertex(along.edge, end)) {
                if !corners.contains(&vertex) {
                    corners.push(vertex);
                }
            }
        }
        let mut out = Vec::new();
        for vertex in corners {
            out.extend(self.ball(vertex, chosen)?);
        }
        Ok(out)
    }

    fn ball(&self, vertex: VertexId, chosen: &[Along]) -> Result<Option<Ball>, FormError> {
        let Blend::Fillet(radius) = self.blend else {
            return Ok(None);
        };
        let end = |e: &Along| {
            [0, 1]
                .into_iter()
                .find(|&end| self.vertex(e.edge, end) == vertex)
        };
        let all: Vec<(&Along, usize)> = chosen.iter().filter_map(|e| Some((e, end(e)?))).collect();
        let [a, b, c] = all.as_slice() else {
            return Ok(None);
        };
        let edges = [a, b, c];
        let straight = |e: &&(&Along, usize)| {
            matches!(e.0.path, Path::Straight(..)) && e.0.convex == a.0.convex
        };
        if self.at[&vertex].len() != 3 || !edges.iter().all(straight) {
            return Ok(None);
        }
        let mut faces: Vec<FaceId> = edges.iter().flat_map(|e| e.0.faces).collect();
        faces.sort_unstable_by_key(|f| f.index());
        faces.dedup();
        let mut normals = Vec::new();
        for face in &faces {
            if let Surface::Plane(plane) = self.surface(*face)? {
                normals.push(plane.frame.z.normalize());
            }
        }
        let &[p, q, r] = normals.as_slice() else {
            return Ok(None);
        };
        let corner = self.point(vertex);
        // Into the wedge: along each edge away from the corner.
        let away = edges.map(|(e, end)| -e.path.beyond(*end));
        let inner = away[0] + away[1] + away[2];
        let normals = [p, q, r].map(|n| if n.dot(inner) < 0.0 { -n } else { n });
        // At one distance from the three planes.
        let system = Mat3::from_cols(normals[0], normals[1], normals[2]).transpose();
        let centre = corner + system.inverse() * Vec3::splat(radius);
        Ok(Some(Ball {
            centre,
            radius,
            corner,
            normals,
            away,
            convex: a.0.convex,
        }))
    }

    /// Whether every blend lies between pieces of its two faces, and no tool's side shows.
    fn fits(&self, made: &ExactBRep, tags: &[Tag], chosen: &[Along]) -> Result<(), FormError> {
        if tags.contains(&Tag::Side) {
            return Err(FormError::TooLarge);
        }
        let topology = made.topology();
        let mut beside: Vec<Vec<Tag>> = vec![Vec::new(); topology.edges().len()];
        for (face, tag) in topology.faces().iter().zip(tags) {
            for bound in &face.bounds {
                for used in &topology.loops()[bound.loop_id.index()].edges {
                    beside[used.edge.index()].push(*tag);
                }
            }
        }
        for (k, along) in chosen.iter().enumerate() {
            for face in along.faces {
                let joined = beside
                    .iter()
                    .any(|t| t.contains(&Tag::Blend(k)) && t.contains(&Tag::Body(face.index())));
                if !joined {
                    return Err(FormError::TooLarge);
                }
            }
        }
        Ok(())
    }
}

impl Trace {
    /// So far along the trace from the edge.
    fn at(&self, corner: Point2, far: Scalar) -> Point2 {
        match *self {
            Self::Line(way) => corner + way * far,
            Self::Circle(centre, way) => {
                let r = corner - centre;
                centre + Vec2::from_angle(far / r.length() * r.perp_dot(way).signum()).rotate(r)
            }
        }
    }

    /// The trace moved by `radius` to the side `towards` points to: a line by a point and its way, or a
    /// circle by its centre and radius.
    fn beside(&self, corner: Point2, towards: Vec2, radius: Scalar) -> Moved {
        match *self {
            Self::Line(way) => {
                let side = way.perp() * way.perp_dot(towards).signum();
                Moved::Line(corner + side * radius, way)
            }
            Self::Circle(centre, _) => {
                let out = corner - centre;
                Moved::Circle(centre, out.length() + radius * out.dot(towards).signum())
            }
        }
    }

    /// Where a circle about `centre` touches, and how far from the edge that is, against the way into
    /// the face less than nothing.
    fn touch(&self, corner: Point2, centre: Point2) -> (Point2, Scalar) {
        match *self {
            Self::Line(way) => {
                let far = (centre - corner).dot(way);
                (corner + way * far, far)
            }
            Self::Circle(about, way) => {
                let r = corner - about;
                let to = (centre - about).normalize_or_zero() * r.length();
                let turn = r.angle_to(to) * r.perp_dot(way).signum();
                (about + to, turn * r.length())
            }
        }
    }
}

enum Moved {
    Line(Point2, Vec2),
    Circle(Point2, Scalar),
}

/// The centre of the ball between two traces, and where it touches them.
fn roll(corner: Point2, traces: &[Trace; 2], radius: Scalar) -> Option<(Point2, [Point2; 2])> {
    let ways = traces.map(|t| match t {
        Trace::Line(way) | Trace::Circle(_, way) => way,
    });
    let one = traces[0].beside(corner, ways[1], radius);
    let two = traces[1].beside(corner, ways[0], radius);
    let line_circle = |p: Point2, way: Vec2, c: Point2, r: Scalar| {
        let along = (c - p).dot(way);
        let off = (p + way * along - c).length_squared();
        let half = r * r - off;
        if half < 0.0 {
            return Vec::new();
        }
        vec![
            p + way * (along - half.sqrt()),
            p + way * (along + half.sqrt()),
        ]
    };
    let found = match (one, two) {
        (Moved::Line(p, a), Moved::Line(q, b)) => {
            vec![p + a * ((q - p).perp_dot(b) / a.perp_dot(b))]
        }
        (Moved::Line(p, a), Moved::Circle(c, r)) | (Moved::Circle(c, r), Moved::Line(p, a))
            if r > 0.0 =>
        {
            line_circle(p, a, c, r)
        }
        (Moved::Circle(c, r), Moved::Circle(d, s)) if r > 0.0 && s > 0.0 && c != d => {
            let apart = c.distance(d);
            let way = (d - c) / apart;
            let along = 0.5 * (apart + (r * r - s * s) / apart);
            line_circle(c + way * along, way.perp(), c, r)
        }
        _ => Vec::new(),
    };
    // Of two the one on the faces' own side, and nearest the edge.
    let fitting = found.into_iter().filter_map(|centre| {
        let [a, b] = [
            traces[0].touch(corner, centre),
            traces[1].touch(corner, centre),
        ];
        (a.1 > 0.0 && b.1 > 0.0).then_some((centre, [a.0, b.0], a.1.max(b.1)))
    });
    let best = fitting.min_by(|a, b| a.2.total_cmp(&b.2))?;
    Some((best.0, best.1))
}

/// A bounded piece of a line.
fn line(from: Point2, to: Point2) -> ProfileSegment {
    ProfileSegment {
        curve: Curve2::Line(Line2 {
            origin: from,
            direction: to - from,
        }),
        domain: Interval::new(0.0, 1.0),
        same_sense: true,
    }
}

/// The shorter arc about a centre from a point to another.
fn arc(centre: Point2, from: Point2, to: Point2) -> ProfileSegment {
    let (a, b) = (from - centre, to - centre);
    let (start, sweep) = (a.to_angle(), a.angle_to(b));
    let ends = if sweep > 0.0 {
        (start, start + sweep)
    } else {
        (start + sweep, start)
    };
    ProfileSegment {
        curve: Curve2::Circle(Circle2 {
            frame: Frame2 {
                origin: centre,
                x: Vec2::X,
                y: Vec2::Y,
            },
            radius: a.length(),
        }),
        domain: Interval::new(ends.0, ends.1),
        same_sense: sweep > 0.0,
    }
}

impl Along {
    /// The ways into both faces at an end of the edge.
    fn ways(&self, end: usize) -> [Vec3; 2] {
        let f = self.path.frame(end);
        self.traces.map(|t| match t {
            Trace::Line(way) | Trace::Circle(_, way) => f.x * way.x + f.y * way.y,
        })
    }

    /// Points round the piece across the edge, all of it within their hull but for a bulge of a face.
    fn outline(&self) -> impl Iterator<Item = Point2> + '_ {
        let bulge = |k: usize| {
            let far = self.corner.distance(self.touch[k]);
            [0.25, 0.5, 0.75].map(|part| self.traces[k].at(self.corner, part * far))
        };
        [self.corner, self.touch[0], self.touch[1]]
            .into_iter()
            .chain(bulge(0))
            .chain(bulge(1))
    }

    /// The tool, and what each of its faces is.
    fn tool(
        &self,
        k: usize,
        ends: &[End; 2],
        tolerance: Tolerance,
    ) -> Result<(ExactBRep, Vec<Tag>), FormError> {
        let beyond = ends.map(|end| match end {
            End::Flat(far) | End::Mitre(far, ..) => far,
        });
        let mut tool = None;
        // Where the blend touches a face its arc and the face's trace part in one direction, and by
        // rounding they may cross there. An arc through the same ends, flatter by a hair, does not.
        for flatter in [0.0, 1e-13, 1e-12, 1e-11, 1e-10] {
            let made = self.swept(flatter, beyond, tolerance);
            let refused = matches!(
                made,
                Err(FormError::Tool(axiolid_contracts::GeomError::InvalidInput(
                    _
                )))
            );
            tool = Some(made);
            if self.centre.is_none() || !refused {
                break;
            }
        }
        let tool = tool.ok_or(FormError::TooLarge)??;
        let mut made = (tool_tags(&tool, self, k, beyond, tolerance)?, tool);
        for (k, end) in ends.iter().enumerate() {
            let End::Mitre(far, at, across) = *end else {
                continue;
            };
            // A block over all of the tool beyond the plane, which reaches back along the
            // tool the farther, the less the plane lies across it.
            let slant = across.dot(self.path.beyond(k)).abs();
            let size = 4.0 * (self.size() + far) / slant;
            let x = across.any_orthonormal_vector();
            let block = Profile::Rectangle(RectangleProfile {
                x: size,
                y: size,
                thickness: None,
                outer_radius: None,
                inner_radius: None,
            });
            let block =
                extrude_profile_exact(&block, Vec3::Z, size, tolerance).map_err(FormError::Tool)?;
            let block = block
                .transformed(&place(at, [x, across.cross(x), across]))
                .map_err(FormError::Placement)?;
            let (cut, _, sources) =
                boolean_with_sources(&made.1, &block, BooleanOperator::Difference, tolerance)?;
            let tag = |s: &crate::FaceSource| match s.operand {
                Operand::Subject => made.0[s.face.index()],
                Operand::Tool => Tag::End,
            };
            made = (sources.iter().map(tag).collect(), cut);
        }
        Ok((made.1, made.0))
    }

    /// The largest way across the piece.
    fn size(&self) -> Scalar {
        self.outline()
            .map(|q| q.distance(self.corner))
            .fold(0.0, Scalar::max)
    }

    fn swept(
        &self,
        flatter: Scalar,
        beyond: [Scalar; 2],
        tolerance: Tolerance,
    ) -> Result<ExactBRep, FormError> {
        let [a, b] = self.touch;
        let centre = self.centre.map(|c| c + (c - a.midpoint(b)) * flatter);
        let side = |k: usize, from: Point2, to: Point2| match self.traces[k] {
            Trace::Line(_) => line(from, to),
            Trace::Circle(centre, _) => arc(centre, from, to),
        };
        let across =
            |from: Point2, to: Point2| centre.map_or_else(|| line(from, to), |c| arc(c, from, to));
        // Counter-clockwise round.
        let segments = if (a - self.corner).perp_dot(b - self.corner) > 0.0 {
            vec![
                side(0, self.corner, a),
                across(a, b),
                side(1, b, self.corner),
            ]
        } else {
            vec![
                side(1, self.corner, b),
                across(b, a),
                side(0, a, self.corner),
            ]
        };
        let profile = Profile::Contour(ContourProfile {
            outer: Contour::new(segments),
            holes: Vec::new(),
        });
        let (tool, to) = match self.path {
            Path::Straight(f, long) => {
                let long = long + beyond[0] + beyond[1];
                if long <= 0.0 {
                    return Err(FormError::TooLarge);
                }
                let tool = extrude_profile_exact(&profile, Vec3::Z, long, tolerance);
                (tool, place(f.origin - f.z * beyond[0], [f.x, f.y, f.z]))
            }
            Path::Round(f, angle) => {
                let whole = core::f64::consts::TAU;
                let sweep = (angle + beyond[0] + beyond[1]).min(whole);
                // An edge all the way round is one to the last places.
                let sweep = if (sweep - whole).abs() < 1e-9 {
                    whole
                } else {
                    sweep
                };
                let tool = revolve_profile_exact(&profile, Point3::ZERO, Vec3::Y, sweep, tolerance);
                let back = Transform3::from_axis_angle(Vec3::Y, -beyond[0]);
                (tool, place(f.origin, [f.x, f.y, f.z]) * back)
            }
        };
        tool.map_err(FormError::Tool)?
            .transformed(&to)
            .map_err(FormError::Placement)
    }
}

/// What each face of a tool is.
fn tool_tags(
    tool: &ExactBRep,
    along: &Along,
    k: usize,
    beyond: [Scalar; 2],
    tolerance: Tolerance,
) -> Result<Vec<Tag>, FormError> {
    // A point of the blend across the edge, in the middle of it.
    let middle = match along.centre {
        Some(c) => {
            let [a, b] = along.touch.map(|p| p - c);
            c + (a + b).normalize() * a.length()
        }
        None => along.touch[0].midpoint(along.touch[1]),
    };
    // Halfway along the tool.
    let middle_of = |long: Scalar| 0.5 * (long + beyond[1] - beyond[0]);
    let half = match along.path {
        Path::Straight(f, long) => Path::Straight(f, middle_of(long)),
        Path::Round(f, angle) => Path::Round(f, middle_of(angle)),
    };
    let side = |j: usize| {
        let far = match along.traces[j] {
            Trace::Line(_) => along.corner.distance(along.touch[j]),
            Trace::Circle(centre, _) => {
                let (r, to) = (along.corner - centre, along.touch[j] - centre);
                r.angle_to(to).abs() * r.length()
            }
        };
        along.traces[j].at(along.corner, 0.5 * far)
    };
    let marks = [
        (half.at(1, middle), Tag::Blend(k)),
        (half.at(1, side(0)), Tag::Side),
        (half.at(1, side(1)), Tag::Side),
    ];
    marked(tool, &marks, tolerance)
}

/// The tag of the mark on each face; a face without one is an end.
fn marked(
    tool: &ExactBRep,
    marks: &[(Point3, Tag)],
    tolerance: Tolerance,
) -> Result<Vec<Tag>, FormError> {
    let topology = tool.topology();
    let mut out = vec![Tag::End; topology.faces().len()];
    for (point, tag) in marks {
        let mut found = false;
        for (k, face) in topology.faces().iter().enumerate() {
            let surface = face
                .surface
                .and_then(|s| tool.surfaces().get(s.index()))
                .ok_or(BooleanError::DanglingReference)?;
            let Ok((u, v)) = locate(surface, *point, tolerance) else {
                continue;
            };
            let there = axiolid_evaluate::surface::evaluate(surface, u, v)
                .map_err(|_| BooleanError::Evaluation)?;
            if there.distance(*point) > tolerance.linear().min(1e-9 * (1.0 + point.length())) {
                continue;
            }
            let id = topology
                .face_id_at(k)
                .ok_or(BooleanError::DanglingReference)?;
            let domain = FaceDomain::new(tool, id, tolerance)
                .map_err(BooleanError::Measure)?
                .ok_or(BooleanError::UnsupportedTrim)?;
            if domain
                .contains(Point2::new(u, v))
                .map_err(BooleanError::Measure)?
                == Some(true)
            {
                out[k] = *tag;
                found = true;
            }
        }
        if !found {
            return Err(FormError::TooLarge);
        }
    }
    Ok(out)
}

/// A ball in a corner of three flat faces.
struct Ball {
    centre: Point3,
    radius: Scalar,
    corner: Point3,
    /// The faces' normals to the ball's side, and the ways along the edges from the corner.
    normals: [Vec3; 3],
    away: [Vec3; 3],
    convex: bool,
}

impl Ball {
    /// The box between the corner, the three faces and the planes across the edges, less the ball.
    fn tool(&self, tolerance: Tolerance) -> Result<ExactBRep, FormError> {
        // Where the ball touches each face, and the edges' points across from it.
        let touch = self.normals.map(|n| self.centre - n * self.radius);
        let foot = self
            .away
            .map(|w| self.corner + w * (self.centre - self.corner).dot(w));
        // Each face has two of the edges in it; take the first face and the edge across from it.
        let on = |face: usize, edge: usize| self.normals[face].dot(self.away[edge]).abs() < 1e-6;
        let across = (0..3).find(|&e| !on(0, e)).ok_or(FormError::TooLarge)?;
        let own: Vec<usize> = (0..3).filter(|&e| e != across).collect();
        let other = |edge: usize| (1..3).find(|&f| on(f, edge)).ok_or(FormError::TooLarge);
        let low = [self.corner, foot[own[0]], touch[0], foot[own[1]]];
        let high = [
            foot[across],
            touch[other(own[0])?],
            self.centre,
            touch[other(own[1])?],
        ];
        let up = self.away[across];
        let section = |points: [Point3; 4]| {
            let normal = (points[1] - points[0])
                .cross(points[2] - points[0])
                .normalize();
            let normal = if normal.dot(up) < 0.0 {
                -normal
            } else {
                normal
            };
            let x = (points[1] - points[0]).normalize();
            let frame = Frame3 {
                origin: points[0],
                x,
                y: normal.cross(x),
                z: normal,
            };
            let ring = points
                .map(|p| Point2::new((p - points[0]).dot(frame.x), (p - points[0]).dot(frame.y)));
            (frame, ring.to_vec())
        };
        let (low, high) = (section(low), section(high));
        let turned = |(frame, ring): (Frame3, Vec<Point2>)| {
            let area: Scalar = (0..4).map(|k| ring[k].perp_dot(ring[(k + 1) % 4])).sum();
            let ring = if area < 0.0 {
                ring.into_iter().rev().collect()
            } else {
                ring
            };
            (frame, vec![ring])
        };
        let block = loft_polygon_stations_exact(&[turned(low), turned(high)], tolerance)
            .map_err(FormError::Tool)?;
        // Its poles and its seam across from the corner, off the piece it leaves there.
        let away = (self.centre - self.corner).normalize();
        let ball = ball(self.centre, self.radius, away)?;
        Ok(crate::boolean(
            &block,
            &ball,
            BooleanOperator::Difference,
            tolerance,
        )?)
    }

    /// What each face of the tool is: the one on the ball, and flat ones.
    fn tags(tool: &ExactBRep) -> Vec<Tag> {
        let one = |face: &axiolid_topology::Face<axiolid_brep::SurfaceId>| {
            let surface = face.surface.and_then(|s| tool.surfaces().get(s.index()));
            match surface {
                Some(Surface::Sphere(_)) => Tag::Ball,
                _ => Tag::End,
            }
        };
        tool.topology().faces().iter().map(one).collect()
    }
}

/// A ball: one face, whose seam runs from pole to pole through where `seam` points.
fn ball(centre: Point3, radius: Scalar, seam: Vec3) -> Result<ExactBRep, FormError> {
    use axiolid_topology::{Edge, EdgeUse, Face, FaceBound, Loop, Orientation, Shell, Vertex};
    let quarter = core::f64::consts::FRAC_PI_2;
    let whole = core::f64::consts::TAU;
    let z = seam.any_orthonormal_vector();
    let frame = Frame3 {
        origin: centre,
        x: seam,
        y: z.cross(seam),
        z,
    };
    let mut to = ExactBRepBuilder::default();
    let [south, north] = [-1.0, 1.0].map(|side| {
        let position = centre + z * (side * radius);
        to.topology_mut().add_vertex(Vertex { position })
    });
    let meridian = to.add_curve3(Curve3::Circle(Circle3 {
        frame: Frame3 {
            origin: centre,
            x: seam,
            y: z,
            z: seam.cross(z),
        },
        radius,
    }));
    let edge = to.topology_mut().add_edge(Edge {
        start: south,
        end: north,
        curve: Some(meridian),
    });
    to.set_edge_interval(edge, Interval::new(-quarter, quarter));
    let edges = [(whole, Orientation::Forward), (0.0, Orientation::Reversed)];
    let edges = edges.map(|(longitude, orientation)| EdgeUse {
        edge,
        orientation,
        pcurve: Some(to.add_curve2(Curve2::Line(Line2 {
            origin: Vec2::new(longitude, -quarter),
            direction: Vec2::Y,
        }))),
    });
    let loop_id = to.topology_mut().add_loop(Loop {
        edges: edges.to_vec(),
    });
    to.set_pcurve_interval(loop_id, 0, Interval::new(0.0, 2.0 * quarter));
    to.set_pcurve_interval(loop_id, 1, Interval::new(2.0 * quarter, 0.0));
    let surface = to.add_surface(Surface::Sphere(Sphere { frame, radius }));
    let face = to.topology_mut().add_face(Face {
        surface: Some(surface),
        bounds: vec![FaceBound {
            loop_id,
            orientation: Orientation::Forward,
            outer: true,
        }],
        orientation: Orientation::Forward,
    });
    let outer = to.topology_mut().add_shell(Shell {
        faces: vec![(face, Orientation::Forward)],
        closed: true,
    });
    to.topology_mut().add_solid(axiolid_topology::Solid {
        outer,
        voids: Vec::new(),
    });
    to.finish()
        .map_err(|_| FormError::Boolean(BooleanError::Assembly))
}
