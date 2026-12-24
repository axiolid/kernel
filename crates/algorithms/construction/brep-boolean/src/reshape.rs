//! Offsets, shells and drafts of exact solids (#123, ADR 0120).
//!
//! All three give faces other surfaces and keep how the faces hang together: an offset moves each along
//! its normal, a draft leans walls out of the way a mould opens. A plane stays a plane then, and a
//! cylinder a cylinder or a cone. What is left is to find the corners and edges again, where the new
//! surfaces meet, and that the solid is still one.
//!
//! Edges stay sharp: faces go on until they meet. For an offset rounded about its edges, blend them.

use std::collections::HashMap;

use axiolid_brep::{ExactBRep, ExactBRepBuilder};
use axiolid_core::{BooleanOperator, Interval, Mat3, Point2, Point3, Scalar, Tolerance, Vec3};
use axiolid_curve::{Circle3, Curve2, Curve3, Line2, Line3};
use axiolid_evaluate::evaluate3;
use axiolid_measure::FaceDomain;
use axiolid_nurbs::exact_surface_intersection;
use axiolid_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};
use axiolid_topology::{
    Edge, EdgeId, EdgeUse, Face, FaceBound, FaceId, Loop, Orientation, Shell, Vertex, VertexId,
};

use crate::form::{positive, unit, FormError, Formed};
use crate::section::SectionEdge;
use crate::split::pcurve_on;
use crate::{boolean_with_sources, report, BooleanError};

/// The solid whose faces lie so far outside those of another, or inside for less than nothing.
///
/// ```
/// use axiolid_brep_boolean::reshape::offset;
/// use axiolid_construct::extrude::extrude_profile_exact;
/// use axiolid_core::{Tolerance, Vec3};
/// use axiolid_measure::exact_properties;
/// use axiolid_profile::{CircleProfile, Profile};
///
/// let round = Profile::Circle(CircleProfile { radius: 1.0, thickness: None });
/// let pin = extrude_profile_exact(&round, Vec3::Z, 3.0, Tolerance::METRE)?;
/// let wide = offset(&pin, 0.5, Tolerance::METRE)?;
/// let volume = exact_properties(&wide, Tolerance::METRE)?.signed_volume;
/// assert!((volume - std::f64::consts::PI * 1.5 * 1.5 * 4.0).abs() < 1e-12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`FormError::TooLarge`] where a face or edge would vanish or turn over, or the solid cut through
/// itself or touch itself; [`FormError::Invalid`] for a distance that is nothing or no number, faces and edges other
/// than named in [`FormError::Unshaped`], and a corner of more than three faces that no longer meet.
pub fn offset(
    body: &ExactBRep,
    distance: Scalar,
    tolerance: Tolerance,
) -> Result<ExactBRep, FormError> {
    if !distance.is_finite() || distance == 0.0 {
        return Err(FormError::Invalid(
            "an offset needs a distance that is not nothing",
        ));
    }
    let shape = Shape::new(body, tolerance)?;
    let moved = shape.moved(|_| distance)?;
    shape.with(&moved)
}

/// Hollow a solid to walls of a thickness, inside its faces, open at some of them.
///
/// Without an open face the hollow is a cavity. The faces named in the result are the inner ones.
///
/// # Errors
///
/// Those of [`offset`], and what the boolean refuses.
pub fn shell(
    body: &ExactBRep,
    open: &[FaceId],
    thickness: Scalar,
    tolerance: Tolerance,
) -> Result<Formed, FormError> {
    positive(thickness, "a wall's thickness must be positive")?;
    let shape = Shape::new(body, tolerance)?;
    if open.iter().any(|f| f.index() >= shape.sides.len()) {
        return Err(FormError::Invalid("an open face is not in the body"));
    }
    // Out through the open faces, so that nothing of them is left.
    let of = |face: usize| {
        if open.iter().any(|f| f.index() == face) {
            thickness
        } else {
            -thickness
        }
    };
    let core = shape.with(&shape.moved(of)?)?;
    let (solid, report, sources) =
        boolean_with_sources(body, &core, BooleanOperator::Difference, tolerance)?;
    let made = (0..sources.len()).filter(|&k| sources[k].operand == axiolid_brep::Operand::Tool);
    let faces = made
        .filter_map(|k| solid.topology().face_id_at(k))
        .collect();
    Ok(Formed {
        solid,
        faces,
        reports: vec![report],
    })
}

/// Lean faces for a mould: each goes in by the angle for every way along `pull`, and stays where it is
/// in the plane across it through `neutral`.
///
/// Walls along `pull` lean, flat ones and round ones about it; a round one becomes a cone. An angle less
/// than nothing leans them out.
///
/// # Errors
///
/// [`FormError::Invalid`] for an angle of a quarter turn or more, a face that is not in the body or is
/// no wall along `pull`; and those of [`offset`].
pub fn draft(
    body: &ExactBRep,
    faces: &[FaceId],
    pull: Vec3,
    neutral: Point3,
    angle: Scalar,
    tolerance: Tolerance,
) -> Result<ExactBRep, FormError> {
    let pull = unit(pull)?;
    let leans = angle.abs() > 0.0 && angle.abs() < core::f64::consts::FRAC_PI_2;
    if !leans || !neutral.is_finite() {
        return Err(FormError::Invalid(
            "a draft needs an angle under a quarter turn, and a place",
        ));
    }
    let shape = Shape::new(body, tolerance)?;
    let mut surfaces: Vec<Surface> = shape.sides.iter().map(|s| s.surface.clone()).collect();
    for face in faces {
        let side = shape
            .sides
            .get(face.index())
            .ok_or(FormError::Invalid("a face to draft is not in the body"))?;
        surfaces[face.index()] = side.leaned(pull, neutral, angle)?;
    }
    shape.with(&surfaces)
}

/// A face's surface, and whether its normal points out of the solid.
struct Side<'a> {
    surface: &'a Surface,
    out: bool,
}

impl Side<'_> {
    /// The surface moved outward.
    fn moved(&self, by: Scalar) -> Result<Surface, FormError> {
        let by = if self.out { by } else { -by };
        let positive = |r: Scalar| {
            if r > 0.0 {
                Ok(r)
            } else {
                Err(FormError::TooLarge)
            }
        };
        Ok(match self.surface {
            Surface::Plane(p) => {
                let mut frame = p.frame;
                frame.origin += frame.z.normalize() * by;
                Surface::Plane(Plane { frame })
            }
            Surface::Cylinder(c) => Surface::Cylinder(Cylinder {
                radius: positive(c.radius + by)?,
                ..*c
            }),
            Surface::Cone(c) => {
                // The same cone, further along its axis; its radius at the origin may be anything.
                Surface::Cone(Cone {
                    radius: c.radius + by / c.semi_angle.cos(),
                    ..*c
                })
            }
            Surface::Sphere(s) => Surface::Sphere(Sphere {
                radius: positive(s.radius + by)?,
                ..*s
            }),
            Surface::Torus(t) => {
                let minor_radius = positive(t.minor_radius + by)?;
                positive(t.major_radius - minor_radius)?;
                Surface::Torus(Torus { minor_radius, ..*t })
            }
            _ => return Err(FormError::Unshaped),
        })
    }

    /// The wall leaned in along `pull`.
    fn leaned(&self, pull: Vec3, neutral: Point3, angle: Scalar) -> Result<Surface, FormError> {
        let wall = FormError::Invalid("a face to draft is no wall along the pull");
        let (sin, cos) = angle.sin_cos();
        match self.surface {
            Surface::Plane(p) => {
                let n = p.frame.z.normalize();
                if n.dot(pull).abs() > 1e-9 {
                    return Err(wall);
                }
                // About its line in the neutral plane: its outward normal goes up by the angle.
                let outward = if self.out { 1.0 } else { -1.0 };
                let z = n * cos + pull * (sin * outward);
                let x = n.cross(pull).normalize();
                let origin = p.frame.origin + pull * (neutral - p.frame.origin).dot(pull);
                Ok(Surface::Plane(Plane {
                    frame: axiolid_core::Frame3 {
                        origin,
                        x,
                        y: z.cross(x),
                        z,
                    },
                }))
            }
            Surface::Cylinder(c) => {
                let axis = c.frame.z.normalize();
                if axis.cross(pull).length() > 1e-9 {
                    return Err(wall);
                }
                let mut frame = c.frame;
                frame.origin += axis * (neutral - frame.origin).dot(axis);
                // Its radius shrinks along the pull where the solid is within, and grows about a hole.
                let along = axis.dot(pull).signum() * if self.out { -1.0 } else { 1.0 };
                Ok(Surface::Cone(Cone {
                    frame,
                    radius: c.radius,
                    semi_angle: along * angle,
                }))
            }
            _ => Err(wall),
        }
    }
}

/// How far a point is from a surface, more than nothing where its normal points, and that way.
fn away(surface: &Surface, p: Point3) -> Result<(Scalar, Vec3), FormError> {
    let round = |frame: &axiolid_core::Frame3| {
        let axis = frame.z.normalize();
        let off = p - frame.origin;
        let up = off.dot(axis);
        let out = off - axis * up;
        (axis, up, out.length(), out.normalize_or(frame.x))
    };
    Ok(match surface {
        Surface::Plane(s) => {
            let n = s.frame.z.normalize();
            ((p - s.frame.origin).dot(n), n)
        }
        Surface::Cylinder(s) => {
            let (_, _, far, way) = round(&s.frame);
            (far - s.radius, way)
        }
        Surface::Cone(s) => {
            let (axis, up, far, way) = round(&s.frame);
            let (sin, cos) = s.semi_angle.sin_cos();
            ((far - s.radius) * cos - up * sin, way * cos - axis * sin)
        }
        Surface::Sphere(s) => {
            let off = p - s.frame.origin;
            (off.length() - s.radius, off.normalize_or(s.frame.z))
        }
        Surface::Torus(s) => {
            let (_, _, _, way) = round(&s.frame);
            let off = p - s.frame.origin - way * s.major_radius;
            (off.length() - s.minor_radius, off.normalize_or(way))
        }
        _ => return Err(FormError::Unshaped),
    })
}

/// An edge of the solid as it was, with the faces beside it.
struct Rim {
    curve: Curve3,
    span: Interval,
    faces: [usize; 2],
    /// Whether the two faces meet without a crease, or are one along its seam.
    smooth: bool,
}

impl Rim {
    fn at(&self, part: Scalar) -> Result<Point3, FormError> {
        let t = self.span.start + (self.span.end - self.span.start) * part;
        Ok(evaluate3(&self.curve, t).map_err(|_| BooleanError::Evaluation)?)
    }
}

/// A solid read to be given other surfaces.
struct Shape<'a> {
    body: &'a ExactBRep,
    sides: Vec<Side<'a>>,
    rims: Vec<Rim>,
    tolerance: Tolerance,
}

impl<'a> Shape<'a> {
    fn new(body: &'a ExactBRep, tolerance: Tolerance) -> Result<Self, FormError> {
        let topology = body.topology();
        let mut sides = Vec::with_capacity(topology.faces().len());
        // A shell may use a face from its other side.
        let mut turned = vec![false; topology.faces().len()];
        for (face, way) in topology.shells().iter().flat_map(|s| &s.faces) {
            turned[face.index()] = *way == Orientation::Reversed;
        }
        let mut beside: Vec<Vec<usize>> = vec![Vec::new(); topology.edges().len()];
        for (k, face) in topology.faces().iter().enumerate() {
            let surface = face
                .surface
                .and_then(|s| body.surfaces().get(s.index()))
                .ok_or(BooleanError::DanglingReference)?;
            let id = topology
                .face_id_at(k)
                .ok_or(BooleanError::DanglingReference)?;
            let against = crate::split::face_against(body, id)?;
            sides.push(Side {
                surface,
                out: ((face.orientation == Orientation::Forward) != against) != turned[k],
            });
            for bound in &face.bounds {
                for used in &topology.loops()[bound.loop_id.index()].edges {
                    beside[used.edge.index()].push(k);
                }
            }
        }
        let mut rims = Vec::with_capacity(beside.len());
        for (k, faces) in beside.iter().enumerate() {
            let &[one, two] = faces.as_slice() else {
                return Err(FormError::Invalid(
                    "an edge of the solid is not between two faces",
                ));
            };
            let edge = &topology.edges()[k];
            let id = topology
                .edge_id_at(k)
                .ok_or(BooleanError::DanglingReference)?;
            let [from, to] =
                [edge.start, edge.end].map(|v| topology.vertices()[v.index()].position);
            let (curve, span) = match edge.curve.and_then(|c| body.curves3().get(c.index())) {
                Some(curve) => (
                    curve.clone(),
                    body.edge_interval(id)
                        .ok_or(BooleanError::DanglingReference)?,
                ),
                None => (
                    Curve3::Line(Line3 {
                        origin: from,
                        direction: to - from,
                    }),
                    Interval::new(0.0, 1.0),
                ),
            };
            let mut rim = Rim {
                curve,
                span,
                faces: [one, two],
                smooth: one == two,
            };
            if !rim.smooth {
                let middle = rim.at(0.5)?;
                let (_, a) = away(sides[one].surface, middle)?;
                let (_, b) = away(sides[two].surface, middle)?;
                rim.smooth = a.cross(b).length() <= 1e-6;
            }
            rims.push(rim);
        }
        Ok(Self {
            body,
            sides,
            rims,
            tolerance,
        })
    }

    fn moved(&self, by: impl Fn(usize) -> Scalar) -> Result<Vec<Surface>, FormError> {
        self.sides
            .iter()
            .enumerate()
            .map(|(k, s)| s.moved(by(k)))
            .collect()
    }

    /// The solid with other surfaces.
    fn with(&self, surfaces: &[Surface]) -> Result<ExactBRep, FormError> {
        let corners = self.corners(surfaces)?;
        let topology = self.body.topology();
        let mut edges = Vec::with_capacity(self.rims.len());
        for (rim, edge) in self.rims.iter().zip(topology.edges()) {
            let ends = [corners[edge.start.index()], corners[edge.end.index()]];
            edges.push(self.edge(rim, ends, edge.start == edge.end, surfaces)?);
        }
        let solid = self.assembled(surfaces, &corners, &edges)?;
        self.check(&solid)?;
        Ok(solid)
    }

    /// Where the corners go: onto all their faces, and along the normals from edges without a crease.
    fn corners(&self, surfaces: &[Surface]) -> Result<Vec<Point3>, FormError> {
        let topology = self.body.topology();
        let mut at: Vec<Vec<usize>> = vec![Vec::new(); topology.vertices().len()];
        for (k, edge) in topology.edges().iter().enumerate() {
            at[edge.start.index()].push(k);
            if edge.end != edge.start {
                at[edge.end.index()].push(k);
            }
        }
        let one =
            |(vertex, rims): (&Vertex, &Vec<usize>)| self.corner(vertex.position, rims, surfaces);
        topology.vertices().iter().zip(&at).map(one).collect()
    }

    fn corner(
        &self,
        from: Point3,
        rims: &[usize],
        surfaces: &[Surface],
    ) -> Result<Point3, FormError> {
        let mut faces: Vec<usize> = rims.iter().flat_map(|&r| self.rims[r].faces).collect();
        faces.sort_unstable();
        faces.dedup();
        // Faces that go on in each other have one place here: the first stands for them.
        let mut stands: HashMap<usize, usize> = faces.iter().map(|&f| (f, f)).collect();
        let mut across: Vec<Vec3> = Vec::new();
        for rim in rims.iter().map(|&r| &self.rims[r]).filter(|r| r.smooth) {
            let [one, two] = rim.faces.map(|f| stands[&f]);
            stands
                .values_mut()
                .filter(|s| **s == two)
                .for_each(|s| *s = one);
            let start = rim.at(0.0)?.distance(from) <= rim.at(1.0)?.distance(from);
            let t = if start { rim.span.start } else { rim.span.end };
            let way = axiolid_evaluate::derivative3(&rim.curve, t)
                .map_err(|_| BooleanError::Evaluation)?;
            let (_, out) = away(self.sides[rim.faces[0]].surface, from)?;
            across.push(way.cross(out).normalize_or_zero());
        }
        let on: Vec<usize> = faces.iter().copied().filter(|f| stands[f] == *f).collect();
        let mut p = from;
        for _ in 0..60 {
            let mut system = Mat3::ZERO;
            let mut right = Vec3::ZERO;
            let mut add = |off: Scalar, way: Vec3| {
                system += Mat3::from_cols(way * way.x, way * way.y, way * way.z);
                right -= way * off;
            };
            for &face in &on {
                let (off, way) = away(&surfaces[face], p)?;
                add(off, way);
            }
            for &way in &across {
                add((p - from).dot(way), way);
            }
            // The least step where there are fewer conditions than ways to go.
            let step = (system + Mat3::from_diagonal(Vec3::splat(1e-13))).inverse() * right;
            if !step.is_finite() {
                break;
            }
            p += step;
            if step.length() <= 4.0 * Scalar::EPSILON * (1.0 + p.length()) {
                break;
            }
        }
        for &face in &faces {
            let off = away(&surfaces[face], p)?.0.abs();
            if off.is_nan() || off > self.near(p) {
                return Err(FormError::Invalid(
                    "a corner's faces no longer meet in a point",
                ));
            }
        }
        Ok(p)
    }

    /// What rounding leaves of a place found.
    fn near(&self, p: Point3) -> Scalar {
        (1e-11 * (1.0 + p.length())).max(1e-3 * self.tolerance.linear())
    }

    /// An edge between its new corners on both its new surfaces.
    fn edge(
        &self,
        rim: &Rim,
        ends: [Point3; 2],
        closed: bool,
        surfaces: &[Surface],
    ) -> Result<(Curve3, Interval), FormError> {
        let [a, b] = rim.faces.map(|f| &surfaces[f]);
        let fits = |curve: &Curve3, span: Interval| -> Result<bool, FormError> {
            for part in [0.0, 0.21, 0.5, 0.83, 1.0] {
                let t = span.start + (span.end - span.start) * part;
                let p = evaluate3(curve, t).map_err(|_| BooleanError::Evaluation)?;
                if away(a, p)?.0.abs() > self.near(p) || away(b, p)?.0.abs() > self.near(p) {
                    return Ok(false);
                }
            }
            Ok(true)
        };
        let [from, to] = ends;
        let (middle, tangent) = (rim.at(0.5)?, rim.at(0.51)? - rim.at(0.49)?);
        // The same kind of curve first: a line, or a circle about the same axis.
        match &rim.curve {
            Curve3::Line(_) => {
                if (to - from).dot(tangent) <= 0.0 {
                    return Err(FormError::TooLarge);
                }
                let line = Curve3::Line(Line3 {
                    origin: from,
                    direction: to - from,
                });
                if fits(&line, Interval::new(0.0, 1.0))? {
                    return Ok((line, Interval::new(0.0, 1.0)));
                }
            }
            Curve3::Circle(circle) => {
                let f = circle.frame;
                let axis = f.z.normalize();
                let origin = f.origin + axis * (from - f.origin).dot(axis);
                let radius = from.distance(origin);
                let out = (evaluate3(&rim.curve, rim.span.start)
                    .map_err(|_| BooleanError::Evaluation)?
                    - f.origin)
                    .dot(from - origin);
                if radius <= 0.0 || out <= 0.0 {
                    return Err(FormError::TooLarge);
                }
                let moved = Curve3::Circle(Circle3 {
                    frame: axiolid_core::Frame3 { origin, ..f },
                    radius,
                });
                if let Some(span) = turned(rim.span, &f, origin, ends, closed) {
                    if fits(&moved, span)? {
                        return Ok((moved, span));
                    }
                }
            }
            _ => {}
        }
        if rim.smooth {
            return Err(FormError::Unshaped);
        }
        let found =
            exact_surface_intersection(&crate::support::cleaned(a), &crate::support::cleaned(b))
                .map_err(|_| FormError::Unshaped)?;
        let mut best: Option<(Scalar, Curve3, Interval)> = None;
        for branch in found.branches {
            let span = match &branch {
                Curve3::Line(l) => {
                    let along =
                        |p: Point3| (p - l.origin).dot(l.direction) / l.direction.length_squared();
                    Interval::new(along(from), along(to))
                }
                Curve3::Circle(axiolid_curve::Circle3 { frame, .. })
                | Curve3::Ellipse(axiolid_curve::Ellipse3 { frame, .. }) => {
                    let scale = match &branch {
                        Curve3::Ellipse(e) => (e.semi_axis_x, e.semi_axis_y),
                        _ => (1.0, 1.0),
                    };
                    let angle = |p: Point3| {
                        let off = p - frame.origin;
                        (off.dot(frame.y) / scale.1).atan2(off.dot(frame.x) / scale.0)
                    };
                    let whole = core::f64::consts::TAU;
                    let (s, e) = (angle(from), angle(to));
                    // Forward or back: the way that passes near where the edge was.
                    let ahead = if closed {
                        whole
                    } else {
                        (e - s).rem_euclid(whole)
                    };
                    let spans = [
                        Interval::new(s, s + ahead),
                        Interval::new(s, if closed { s - whole } else { s + ahead - whole }),
                    ];
                    let off = |span: &Interval| {
                        let near = |t: Scalar| {
                            evaluate3(&branch, t).map_or(Scalar::INFINITY, |p| p.distance(middle))
                        };
                        let quarter = span.start + 0.01 * (span.end - span.start);
                        let way = evaluate3(&branch, quarter).map_or(Vec3::ZERO, |p| p - from);
                        let was =
                            rim.at(0.01).unwrap_or_default() - rim.at(0.0).unwrap_or_default();
                        near(0.5 * (span.start + span.end))
                            + if closed && way.dot(was) < 0.0 {
                                Scalar::MAX
                            } else {
                                0.0
                            }
                    };
                    let [one, two] = spans;
                    if off(&one) <= off(&two) {
                        one
                    } else {
                        two
                    }
                }
                _ => continue,
            };
            let at = evaluate3(&branch, 0.5 * (span.start + span.end))
                .map_err(|_| BooleanError::Evaluation)?;
            let off = at.distance(middle);
            if fits(&branch, span)? && best.as_ref().is_none_or(|b| off < b.0) {
                best = Some((off, branch, span));
            }
        }
        let (_, curve, span) = best.ok_or(FormError::Unshaped)?;
        let at = |t: Scalar| evaluate3(&curve, t).map_err(|_| BooleanError::Evaluation);
        let way = at(span.start + 0.51 * (span.end - span.start))?
            - at(span.start + 0.49 * (span.end - span.start))?;
        if way.dot(tangent) <= 0.0 {
            return Err(FormError::TooLarge);
        }
        Ok((curve, span))
    }

    fn assembled(
        &self,
        surfaces: &[Surface],
        corners: &[Point3],
        edges: &[(Curve3, Interval)],
    ) -> Result<ExactBRep, FormError> {
        let old = self.body.topology();
        let mut to = ExactBRepBuilder::default();
        let vertices: Vec<VertexId> = corners
            .iter()
            .map(|&position| to.topology_mut().add_vertex(Vertex { position }))
            .collect();
        let mut ids: Vec<EdgeId> = Vec::with_capacity(edges.len());
        for (edge, (curve, span)) in old.edges().iter().zip(edges) {
            let curve = Some(to.add_curve3(curve.clone()));
            let [start, end] = [edge.start, edge.end].map(|v| vertices[v.index()]);
            let id = to.topology_mut().add_edge(Edge { start, end, curve });
            to.set_edge_interval(id, *span);
            ids.push(id);
        }
        let mut faces = Vec::with_capacity(surfaces.len());
        for (k, face) in old.faces().iter().enumerate() {
            let id = old.face_id_at(k).ok_or(BooleanError::DanglingReference)?;
            let domain =
                FaceDomain::new(self.body, id, self.tolerance).map_err(BooleanError::Measure)?;
            let (lo, hi) = domain.ok_or(BooleanError::UnsupportedTrim)?.bounds();
            let mut bounds = Vec::with_capacity(face.bounds.len());
            for bound in &face.bounds {
                let mut uses = Vec::new();
                let mut spans = Vec::new();
                for (n, used) in old.loops()[bound.loop_id.index()].edges.iter().enumerate() {
                    let rim = &self.rims[used.edge.index()];
                    let (curve, span) = &edges[used.edge.index()];
                    let other = rim.faces.into_iter().find(|f| *f != k).unwrap_or(k);
                    let section = SectionEdge {
                        face_a: id,
                        face_b: id,
                        curve: curve.clone(),
                        span: *span,
                        start: corners[old.edges()[used.edge.index()].start.index()],
                        end: corners[old.edges()[used.edge.index()].end.index()],
                        along_a: false,
                        along_b: false,
                        other_a: surfaces[other].clone(),
                        other_b: surfaces[other].clone(),
                    };
                    let (pcurve, pspan) = pcurve_on(
                        &surfaces[k],
                        &surfaces[other],
                        &section,
                        lo,
                        hi,
                        self.tolerance,
                    )?;
                    // The turn it was on: a seam is there twice.
                    let was = used.pcurve.and_then(|c| self.body.curves2().get(c.index()));
                    let within = self.body.pcurve_interval(bound.loop_id, n);
                    let (Some(was), Some(within)) = (was, within) else {
                        return Err(BooleanError::DanglingReference.into());
                    };
                    let pcurve = on_turn(pcurve, pspan, was, within, &surfaces[k])?;
                    let pspan = match used.orientation {
                        Orientation::Forward => pspan,
                        Orientation::Reversed => Interval::new(pspan.end, pspan.start),
                    };
                    let pcurve = to.add_curve2(pcurve);
                    uses.push(EdgeUse {
                        edge: ids[used.edge.index()],
                        orientation: used.orientation,
                        pcurve: Some(pcurve),
                    });
                    spans.push(pspan);
                }
                let loop_id = to.topology_mut().add_loop(Loop { edges: uses });
                for (n, span) in spans.into_iter().enumerate() {
                    to.set_pcurve_interval(loop_id, n, span);
                }
                bounds.push(FaceBound { loop_id, ..*bound });
            }
            let surface = Some(to.add_surface(surfaces[k].clone()));
            let made = to.topology_mut().add_face(Face {
                surface,
                bounds,
                orientation: face.orientation,
            });
            if let Some(name) = self.body.face_name(id) {
                to.set_face_name(made, name.clone());
            }
            faces.push(made);
        }
        let mut shells = Vec::new();
        for shell in old.shells() {
            let faces = shell
                .faces
                .iter()
                .map(|&(f, sense)| (faces[f.index()], sense))
                .collect();
            shells.push(to.topology_mut().add_shell(Shell {
                faces,
                closed: shell.closed,
            }));
        }
        for solid in old.solids() {
            to.topology_mut().add_solid(axiolid_topology::Solid {
                outer: shells[solid.outer.index()],
                voids: solid.voids.iter().map(|v| shells[v.index()]).collect(),
            });
        }
        Ok(to.finish().map_err(|_| BooleanError::Assembly)?)
    }

    /// That no face runs through another, and the solid has not turned inside out.
    fn check(&self, solid: &ExactBRep) -> Result<(), FormError> {
        // What rounding may leave is told by the session.
        let session = report::open(&[solid, solid], self.tolerance);
        crate::consistency::check(solid, self.tolerance)?;
        // A face with no room left encloses nothing that could be measured.
        let volume = axiolid_measure::exact_properties(solid, self.tolerance)
            .map_err(|_| FormError::TooLarge)?;
        if volume.signed_volume.is_nan() || volume.signed_volume <= 0.0 {
            return Err(FormError::TooLarge);
        }
        // Where it cannot be told whether faces meet they are too near to be apart.
        let (sections, _) = crate::section::sections_and_contacts(solid, solid, self.tolerance)
            .map_err(|_| FormError::TooLarge)?;
        drop(session);
        // Along both faces' edges they meet as they should.
        if sections
            .iter()
            .any(|s| s.face_a != s.face_b && !(s.along_a && s.along_b))
        {
            return Err(FormError::TooLarge);
        }
        Ok(())
    }
}

/// The span of an edge on a circle about the same axis, whose ends may have turned a little.
fn turned(
    was: Interval,
    frame: &axiolid_core::Frame3,
    origin: Point3,
    ends: [Point3; 2],
    closed: bool,
) -> Option<Interval> {
    let whole = core::f64::consts::TAU;
    let angle = |p: Point3, near: Scalar| {
        let t = (p - origin).dot(frame.y).atan2((p - origin).dot(frame.x));
        t + whole * ((near - t) / whole).round()
    };
    let start = angle(ends[0], was.start);
    // What was at a place exactly stays there.
    let keep = |t: Scalar, was: Scalar| {
        if (t - was).abs() <= 1e-13 * (1.0 + was.abs()) {
            was
        } else {
            t
        }
    };
    let start = keep(start, was.start);
    let end = if closed {
        start + (was.end - was.start)
    } else {
        keep(angle(ends[1], was.end), was.end)
    };
    ((end - start) * (was.end - was.start) > 0.0).then_some(Interval::new(start, end))
}

/// The pcurve moved by whole turns to where the edge's was before.
fn on_turn(
    pcurve: Curve2,
    span: Interval,
    was: &Curve2,
    within: Interval,
    surface: &Surface,
) -> Result<Curve2, FormError> {
    let (round, tube) = crate::support::periods(surface);
    if !round && !tube {
        return Ok(pcurve);
    }
    let middle = |c: &Curve2, s: Interval| {
        axiolid_evaluate::curve::evaluate2(c, 0.5 * (s.start + s.end))
            .map_err(|_| BooleanError::Evaluation)
    };
    let (now, then) = (middle(&pcurve, span)?, middle(was, within)?);
    let whole = core::f64::consts::TAU;
    let turns = |now: Scalar, then: Scalar| whole * ((then - now) / whole).round();
    let by = Point2::new(
        if round { turns(now.x, then.x) } else { 0.0 },
        if tube { turns(now.y, then.y) } else { 0.0 },
    );
    if by == Point2::ZERO {
        return Ok(pcurve);
    }
    match pcurve {
        Curve2::Line(line) => Ok(Curve2::Line(Line2 {
            origin: line.origin + by,
            ..line
        })),
        // A wave over the angle is the same a turn on, but its span is not.
        _ => Err(FormError::Unshaped),
    }
}
