//! Form features on exact solids: holes, pockets, bosses, ribs, and cutting in two (#152, ADR 0119).
//!
//! A feature is a tool solid and a boolean, both exact: a hole is turned about its axis with its
//! counterbore, countersink or drill point, a pocket or boss is a prism over a sketch. What makes it
//! more than a boolean is what is checked: a feature that misses, whose mouth is still covered, or that
//! the body does not close is refused by name and not returned as if it were made.
//!
//! ```
//! use axiolid_brep_boolean::form::{Hole, HoleEntry};
//! use axiolid_construct::extrude::extrude_profile_exact;
//! use axiolid_core::{Point2, Point3, Tolerance, Vec3};
//! use axiolid_profile::{Profile, RectangleProfile};
//!
//! let plate = Profile::Rectangle(RectangleProfile {
//!     x: 0.2,
//!     y: 0.1,
//!     thickness: None,
//!     outer_radius: None,
//!     inner_radius: None,
//! });
//! let plate = extrude_profile_exact(&plate, Vec3::Z, 0.02, Tolerance::METRE)?;
//! let hole = Hole::through(Point3::new(0.05, 0.0, 0.02), -Vec3::Z, 0.005)
//!     .entry(HoleEntry::Counterbore { radius: 0.01, depth: 0.008 });
//! let made = hole.cut(&plate, Tolerance::METRE)?;
//! // The bore, the wider bore and the shoulder between them.
//! assert_eq!(made.faces.len(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use core::fmt;

use axiolid_brep::{ExactBRep, Operand, TransformError};
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_contracts::GeomError;
use axiolid_core::{
    BooleanOperator, Frame3, Interval, Mat3, Plane3, Point2, Point3, Scalar, Tolerance, Transform3,
    Vec2, Vec3,
};
use axiolid_curve::{Curve2, Line2};
use axiolid_measure::FaceDomain;
use axiolid_profile::{Contour, ContourProfile, Profile, ProfileSegment, RectangleProfile};
use axiolid_surface::Surface;
use axiolid_topology::FaceId;

use crate::{boolean_with_sources, bounds::face_box, BooleanError, BooleanReport, FaceSource};

/// A solid with a feature made.
#[derive(Debug, Clone)]
pub struct Formed {
    /// The solid.
    pub solid: ExactBRep,
    /// The faces of it that the feature made.
    pub faces: Vec<FaceId>,
    /// What each boolean that made it read within the tolerance.
    pub reports: Vec<BooleanReport>,
}

/// Why a feature was not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FormError {
    /// A size, place or direction that no feature has.
    Invalid(&'static str),
    /// The tool could not be built: a sketch the exact prism refuses, for one.
    Tool(GeomError),
    /// The tool could not be placed.
    Placement(TransformError),
    /// The boolean was refused.
    Boolean(BooleanError),
    /// The tool does not touch the body, or leaves nothing of it.
    Missed,
    /// Material covers the mouth of a hole or pocket: it would start inside the body. On a curved face
    /// the mouth has to lie outside the body all round.
    Covered,
    /// The body does not close the feature: a boss or rib that is to end at the body goes on past it.
    Open,
    /// The walls along the way overlap, so the first of them has no end of its own.
    NotApart,
    /// A blend does not fit on the faces beside its edge, or a solid moved or leaned so far would lose
    /// a face or cut through itself.
    TooLarge,
    /// A face or edge is of a kind that is not offset or drafted: faces are planes, cylinders, cones,
    /// spheres and tori, edges lines, circles and ellipses.
    Unshaped,
}

impl fmt::Display for FormError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(what) => f.write_str(what),
            Self::Tool(error) => write!(f, "the feature's tool could not be built: {error}"),
            Self::Placement(error) => write!(f, "the feature's tool could not be placed: {error}"),
            Self::Boolean(error) => write!(f, "the feature's boolean was refused: {error}"),
            Self::Missed => {
                f.write_str("the feature does not touch the body, or leaves nothing of it")
            }
            Self::Covered => f.write_str("material covers the feature's mouth"),
            Self::Open => f.write_str("the body does not close the feature"),
            Self::Unshaped => f.write_str("a face or edge is of a kind that is not reshaped"),
            Self::TooLarge => f.write_str("the solid has no room for the change"),
            Self::NotApart => {
                f.write_str("the walls along the feature overlap, so none is the first")
            }
        }
    }
}

impl std::error::Error for FormError {}

impl From<BooleanError> for FormError {
    fn from(error: BooleanError) -> Self {
        match error {
            BooleanError::EmptyResult => Self::Missed,
            other => Self::Boolean(other),
        }
    }
}

/// How far a feature goes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Extent {
    /// So far.
    Blind(Scalar),
    /// Through everything on the way.
    Through,
    /// Cutting, through the first wall only; growing, up to the body.
    ToNext,
}

/// How a hole starts.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum HoleEntry {
    /// As it goes on.
    Plain,
    /// With a wider bore, for a screw's head.
    Counterbore {
        /// The wider bore's radius.
        radius: Scalar,
        /// Its depth.
        depth: Scalar,
    },
    /// With a cone.
    Countersink {
        /// The cone's radius at the mouth.
        radius: Scalar,
        /// The angle from one side of the cone to the other.
        angle: Scalar,
    },
}

/// A round hole.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hole {
    at: Point3,
    into: Vec3,
    radius: Scalar,
    extent: Extent,
    point: Option<Scalar>,
    entry: HoleEntry,
}

impl Hole {
    /// A hole from a place on the body, in a direction, through everything.
    #[must_use]
    pub fn through(at: Point3, into: Vec3, radius: Scalar) -> Self {
        Self {
            at,
            into,
            radius,
            extent: Extent::Through,
            point: None,
            entry: HoleEntry::Plain,
        }
    }

    /// A hole with a flat bottom so deep, unless [`Hole::pointed`].
    #[must_use]
    pub fn blind(at: Point3, into: Vec3, radius: Scalar, depth: Scalar) -> Self {
        Self {
            extent: Extent::Blind(depth),
            ..Self::through(at, into, radius)
        }
    }

    /// Stop after the first wall.
    #[must_use]
    pub fn to_next(mut self) -> Self {
        self.extent = Extent::ToNext;
        self
    }

    /// End a blind hole in a drill's point, by the angle from one side of it to the other. The depth
    /// stays that of the full bore, and the point goes deeper.
    #[must_use]
    pub fn pointed(mut self, angle: Scalar) -> Self {
        self.point = Some(angle);
        self
    }

    /// Widen the start.
    #[must_use]
    pub fn entry(mut self, entry: HoleEntry) -> Self {
        self.entry = entry;
        self
    }

    /// Cut the hole.
    ///
    /// # Errors
    ///
    /// [`FormError`]: sizes that make no hole, a hole that misses or starts inside the body, walls that
    /// are not apart, and what a boolean refuses.
    pub fn cut(&self, body: &ExactBRep, tolerance: Tolerance) -> Result<Formed, FormError> {
        let along = unit(self.into)?;
        let (entry, start) = self.mouth()?;
        if self.point.is_some() && !matches!(self.extent, Extent::Blind(_)) {
            return Err(FormError::Invalid("only a blind hole ends in a point"));
        }
        // The axis is the profile's y.
        let x = along.any_orthonormal_vector();
        let to = place(self.at, [x, along, x.cross(along)]);
        let tool = |depth: Scalar| {
            if depth <= start {
                return Err(FormError::Invalid("a hole must be deeper than its entry"));
            }
            let mut outline = vec![Vec2::ZERO];
            outline.extend_from_slice(&entry);
            outline.push(Vec2::new(self.radius, depth));
            let tip = match self.point {
                Some(angle) => depth + self.radius / cone(angle)?,
                None => depth,
            };
            outline.push(Vec2::new(0.0, tip));
            revolve_profile_exact(
                &polygon(&outline),
                Point3::ZERO,
                Vec3::Y,
                core::f64::consts::TAU,
                tolerance,
            )
            .map_err(FormError::Tool)
        };
        cut(
            body,
            self.at,
            along,
            self.extent,
            &to,
            Vec3::Y,
            tool,
            tolerance,
        )
    }

    /// The outline from the mouth to where the bore has its own width, and how deep that is.
    fn mouth(&self) -> Result<(Vec<Vec2>, Scalar), FormError> {
        positive(self.radius, "a hole's radius must be positive")?;
        Ok(match self.entry {
            HoleEntry::Plain => (vec![Vec2::new(self.radius, 0.0)], 0.0),
            HoleEntry::Counterbore { radius, depth } => {
                positive(depth, "a counterbore's depth must be positive")?;
                positive(
                    radius - self.radius,
                    "a counterbore must be wider than its hole",
                )?;
                let wide = [(radius, 0.0), (radius, depth), (self.radius, depth)];
                (wide.map(|(r, d)| Vec2::new(r, d)).to_vec(), depth)
            }
            HoleEntry::Countersink { radius, angle } => {
                positive(
                    radius - self.radius,
                    "a countersink must be wider than its hole",
                )?;
                let depth = (radius - self.radius) / cone(angle)?;
                (
                    vec![Vec2::new(radius, 0.0), Vec2::new(self.radius, depth)],
                    depth,
                )
            }
        })
    }
}

/// A sketch in a plane of its own, whose `z` is the way a feature goes from it: into the body to cut
/// or up to it, and out of it to grow a boss from a face.
#[derive(Debug, Clone, PartialEq)]
pub struct Sketch {
    /// The outline, in the frame's `x` and `y`.
    pub profile: Profile,
    /// Where it lies.
    pub frame: Frame3,
    /// How far it goes along `z`.
    pub extent: Extent,
}

impl Sketch {
    /// Cut the sketch into the body: a pocket or a slot.
    ///
    /// # Errors
    ///
    /// [`FormError`], as [`Hole::cut`].
    pub fn cut(&self, body: &ExactBRep, tolerance: Tolerance) -> Result<Formed, FormError> {
        let to = framed(&self.frame)?;
        cut(
            body,
            self.frame.origin,
            self.frame.z,
            self.extent,
            &to,
            Vec3::Z,
            |depth| self.prism(depth, tolerance),
            tolerance,
        )
    }

    /// Grow the sketch into a boss. With [`Extent::ToNext`] it goes from the sketch up to the body,
    /// wherever that is, and keeps only what the body closes.
    ///
    /// # Errors
    ///
    /// [`FormError`]: [`FormError::Missed`] where the boss would not be joined to the body,
    /// [`FormError::Open`] where it goes past the body, [`FormError::Invalid`] for
    /// [`Extent::Through`], and what a boolean refuses.
    pub fn grow(&self, body: &ExactBRep, tolerance: Tolerance) -> Result<Formed, FormError> {
        let to = framed(&self.frame)?;
        let depth = match self.extent {
            Extent::Blind(depth) => depth,
            Extent::ToNext => reach(body, self.frame.origin, self.frame.z, tolerance)?.1,
            Extent::Through => return Err(FormError::Invalid("a boss does not go through a body")),
        };
        let tool = self.prism(depth, tolerance)?;
        if matches!(self.extent, Extent::Blind(_)) {
            let placed = tool.transformed(&to).map_err(FormError::Placement)?;
            return join(body, &placed, tolerance);
        }
        let end =
            |points: &[Point3], at: Scalar| points.iter().all(|p| (p.z - at).abs() <= 1e-9 * depth);
        let roles = roles(&tool, |points| {
            if end(points, 0.0) {
                Role::Start
            } else if end(points, depth) {
                Role::Open
            } else {
                Role::Wall
            }
        });
        fill(body, &tool, &to, &roles, tolerance)
    }

    fn prism(&self, depth: Scalar, tolerance: Tolerance) -> Result<ExactBRep, FormError> {
        extrude_profile_exact(&self.profile, Vec3::Z, depth, tolerance).map_err(FormError::Tool)
    }
}

/// A rib: a thin wall under a path, filling the corner between it and the body.
#[derive(Debug, Clone, PartialEq)]
pub struct Rib {
    /// The path of the rib's free edge, in the frame's `x` and `y`, from one side of the body to the
    /// other. Its ends must lie on the body or in it.
    pub path: Vec<Point2>,
    /// The way from the path to the body, in the same plane. No two points of the path lie behind each
    /// other this way.
    pub toward: Vec2,
    /// The rib's thickness, half of it to either side of the plane.
    pub thickness: Scalar,
    /// The plane.
    pub frame: Frame3,
}

impl Rib {
    /// Grow the rib.
    ///
    /// # Errors
    ///
    /// [`FormError`]: [`FormError::Open`] where the body does not close the rib at its ends or behind
    /// it, [`FormError::Missed`] where all of it lies in the body, and what a boolean refuses.
    pub fn grow(&self, body: &ExactBRep, tolerance: Tolerance) -> Result<Formed, FormError> {
        let to = framed(&self.frame)?;
        positive(self.thickness, "a rib's thickness must be positive")?;
        if self.path.len() < 2 || !self.path.iter().all(|p| p.is_finite()) {
            return Err(FormError::Invalid(
                "a rib's path needs two points, all finite",
            ));
        }
        let toward = self
            .toward
            .try_normalize()
            .ok_or(FormError::Invalid("a rib needs a way to the body"))?;
        // Seen along the way to the body the path goes ever on.
        let across = |k: usize| (self.path[k + 1] - self.path[k]).perp_dot(toward);
        let side = across(0);
        if side == 0.0 || !(0..self.path.len() - 1).all(|k| across(k) * side > 0.0) {
            return Err(FormError::Invalid("a rib's path lies behind itself"));
        }
        let way = self.frame.x * toward.x + self.frame.y * toward.y;
        let mut far: Scalar = 0.0;
        for p in &self.path {
            let at = self.frame.origin + self.frame.x * p.x + self.frame.y * p.y;
            far = far.max(reach(body, at, way, tolerance)?.1);
        }
        let back = self.path.iter().rev().map(|p| *p + toward * far);
        let mut outline: Vec<Point2> = self.path.iter().copied().chain(back).collect();
        if side < 0.0 {
            outline.reverse();
        }
        let tool = extrude_profile_exact(&polygon(&outline), Vec3::Z, self.thickness, tolerance)
            .map_err(FormError::Tool)?;
        let near = 1e-9 * (far + self.thickness);
        let roles = roles(&tool, |points| {
            if points.iter().all(|p| p.z.abs() <= near) || points.iter().all(|p| p.z > near) {
                return Role::Wall;
            }
            let on = |p: &Point3| self.path.iter().any(|q| q.distance(p.truncate()) <= near);
            if points.iter().all(on) {
                Role::Start
            } else {
                Role::Open
            }
        });
        let to = to * Transform3::from_translation(Vec3::Z * (-0.5 * self.thickness));
        fill(body, &tool, &to, &roles, tolerance)
    }
}

/// The parts of a solid on either side of a plane, each by itself.
#[derive(Debug, Clone)]
pub struct Halves {
    /// On the side the plane's normal points to.
    pub above: Vec<ExactBRep>,
    /// On the other.
    pub below: Vec<ExactBRep>,
    /// What each boolean that made them read within the tolerance.
    pub reports: Vec<BooleanReport>,
}

/// Cut a solid in two along a plane.
///
/// # Errors
///
/// [`FormError::Missed`] where all of it lies on one side, and what a boolean refuses.
pub fn split(body: &ExactBRep, plane: &Plane3, tolerance: Tolerance) -> Result<Halves, FormError> {
    let up = unit(plane.normal)?;
    let x = up.any_orthonormal_vector();
    let y = up.cross(x);
    let mut size: Scalar = 0.0;
    for way in [x, y, up] {
        let (lo, hi) = spread(body, plane.origin, way, tolerance)?;
        size = size.max(hi.abs()).max(lo.abs() + tolerance.linear());
    }
    let block = Profile::Rectangle(RectangleProfile {
        x: 4.0 * size,
        y: 4.0 * size,
        thickness: None,
        outer_radius: None,
        inner_radius: None,
    });
    let block =
        extrude_profile_exact(&block, Vec3::Z, 2.0 * size, tolerance).map_err(FormError::Tool)?;
    let block = block
        .transformed(&place(plane.origin, [x, y, up]))
        .map_err(FormError::Placement)?;
    let mut reports = Vec::with_capacity(2);
    let mut part = |operator| -> Result<Vec<ExactBRep>, FormError> {
        let (part, report, _) = boolean_with_sources(body, &block, operator, tolerance)?;
        reports.push(report);
        Ok(part.solids().into_iter().map(|(solid, _)| solid).collect())
    };
    let above = part(BooleanOperator::Intersection)?;
    let below = part(BooleanOperator::Difference)?;
    Ok(Halves {
        above,
        below,
        reports,
    })
}

/// What a face of a tool is to its feature.
#[derive(Clone, Copy, PartialEq)]
enum Role {
    /// Where it starts: a mouth, or a rib's free edge.
    Start,
    /// A side it may show.
    Wall,
    /// Where the body has to close it.
    Open,
}

fn roles(tool: &ExactBRep, of: impl Fn(&[Point3]) -> Role) -> Vec<Role> {
    let topology = tool.topology();
    let one = |face: &axiolid_topology::Face<_>| {
        let points: Vec<Point3> = face
            .bounds
            .iter()
            .flat_map(|bound| &topology.loops()[bound.loop_id.index()].edges)
            .flat_map(|used| {
                let edge = &topology.edges()[used.edge.index()];
                [edge.start, edge.end]
            })
            .map(|vertex| topology.vertices()[vertex.index()].position)
            .collect();
        of(&points)
    };
    topology.faces().iter().map(one).collect()
}

fn faces_where(solid: &ExactBRep, keep: impl Fn(usize) -> bool) -> Vec<FaceId> {
    let all = 0..solid.topology().faces().len();
    all.filter(|&k| keep(k))
        .filter_map(|k| solid.topology().face_id_at(k))
        .collect()
}

/// Cut a tool of the depth an extent asks for out of a body.
#[allow(clippy::too_many_arguments)]
fn cut(
    body: &ExactBRep,
    at: Point3,
    along: Vec3,
    extent: Extent,
    to: &Transform3,
    axis: Vec3,
    tool: impl Fn(Scalar) -> Result<ExactBRep, FormError>,
    tolerance: Tolerance,
) -> Result<Formed, FormError> {
    let depth = match extent {
        Extent::Blind(depth) => {
            positive(depth, "a feature's depth must be positive")?;
            depth
        }
        Extent::Through => reach(body, at, along, tolerance)?.1,
        Extent::ToNext => {
            let all = tool(reach(body, at, along, tolerance)?.1)?;
            let all = all.transformed(to).map_err(FormError::Placement)?;
            let (walls, _, _) =
                boolean_with_sources(body, &all, BooleanOperator::Intersection, tolerance)?;
            let mut spans = Vec::new();
            for (wall, _) in walls.solids() {
                spans.push(spread(&wall, at, along, tolerance)?);
            }
            spans.sort_by(|a, b| a.0.total_cmp(&b.0));
            let end = spans[0].1;
            match spans.get(1) {
                Some(next) if next.0 <= end => return Err(FormError::NotApart),
                Some(next) => end.midpoint(next.0),
                None => reach(body, at, along, tolerance)?.1,
            }
        }
    };
    let tool = tool(depth)?;
    let near = 1e-9 * depth;
    let roles = roles(&tool, |points| {
        if points.iter().all(|p| p.dot(axis).abs() <= near) {
            Role::Start
        } else {
            Role::Wall
        }
    });
    let placed = tool.transformed(to).map_err(FormError::Placement)?;
    let (solid, report, sources) =
        boolean_with_sources(body, &placed, BooleanOperator::Difference, tolerance)?;
    let of_tool =
        |k: usize| (sources[k].operand == Operand::Tool).then(|| roles[sources[k].face.index()]);
    if (0..sources.len()).any(|k| of_tool(k) == Some(Role::Start)) {
        return Err(FormError::Covered);
    }
    let faces = faces_where(&solid, |k| of_tool(k).is_some());
    if faces.is_empty() {
        return Err(FormError::Missed);
    }
    Ok(Formed {
        solid,
        faces,
        reports: vec![report],
    })
}

/// Add a tool to a body it touches.
fn join(body: &ExactBRep, tool: &ExactBRep, tolerance: Tolerance) -> Result<Formed, FormError> {
    let (solid, report, sources) =
        boolean_with_sources(body, tool, BooleanOperator::Union, tolerance)?;
    if solid.topology().solids().len() > body.topology().solids().len() {
        return Err(FormError::Missed);
    }
    let faces = faces_where(&solid, |k| sources[k].operand == Operand::Tool);
    if faces.is_empty() {
        return Err(FormError::Missed);
    }
    Ok(Formed {
        solid,
        faces,
        reports: vec![report],
    })
}

/// Add what of a tool lies outside a body and begins at a start of it, if the body closes that.
fn fill(
    body: &ExactBRep,
    tool: &ExactBRep,
    to: &Transform3,
    roles: &[Role],
    tolerance: Tolerance,
) -> Result<Formed, FormError> {
    let placed = tool.transformed(to).map_err(FormError::Placement)?;
    let (rest, report, from) =
        boolean_with_sources(&placed, body, BooleanOperator::Difference, tolerance)?;
    let role = |source: FaceSource| {
        (source.operand == Operand::Subject).then(|| roles[source.face.index()])
    };
    let mut made = Formed {
        solid: body.clone(),
        faces: Vec::new(),
        reports: vec![report],
    };
    let mut any = false;
    for (part, faces) in rest.solids() {
        let role = |k: usize| role(from[faces[k].index()]);
        if !(0..faces.len()).any(|k| role(k) == Some(Role::Start)) {
            continue;
        }
        any = true;
        let (solid, report, sources) =
            boolean_with_sources(&made.solid, &part, BooleanOperator::Union, tolerance)?;
        // A side the body was to close is closed where none of it is left.
        let open =
            |s: &FaceSource| s.operand == Operand::Tool && role(s.face.index()) == Some(Role::Open);
        if sources.iter().any(open) {
            return Err(FormError::Open);
        }
        if solid.topology().solids().len() > body.topology().solids().len() {
            return Err(FormError::Open);
        }
        made.faces = faces_where(&solid, |k| match sources[k].operand {
            Operand::Tool => true,
            Operand::Subject => made.faces.contains(&sources[k].face),
        });
        made.solid = solid;
        made.reports.push(report);
    }
    if any && !made.faces.is_empty() {
        Ok(made)
    } else {
        Err(FormError::Missed)
    }
}

/// How far a body reaches from a point along a direction, with room to go past it.
fn reach(
    body: &ExactBRep,
    from: Point3,
    along: Vec3,
    tolerance: Tolerance,
) -> Result<(Scalar, Scalar), FormError> {
    let (lo, hi) = spread(body, from, along, tolerance)?;
    if hi <= 0.0 {
        return Err(FormError::Missed);
    }
    let room = 0.1 * (hi - lo) + 10.0 * tolerance.linear();
    Ok((lo - room, hi + room))
}

/// Bounds on where a body lies along a direction, from a point.
fn spread(
    body: &ExactBRep,
    from: Point3,
    along: Vec3,
    tolerance: Tolerance,
) -> Result<(Scalar, Scalar), FormError> {
    let (mut lo, mut hi) = (Scalar::INFINITY, Scalar::NEG_INFINITY);
    let mut take = |p: Point3| {
        let s = (p - from).dot(along);
        (lo, hi) = (lo.min(s), hi.max(s));
    };
    let topology = body.topology();
    for (index, face) in topology.faces().iter().enumerate() {
        let surface = face
            .surface
            .and_then(|id| body.surfaces().get(id.index()))
            .ok_or(BooleanError::DanglingReference)?;
        if let Surface::BSpline(spline) = surface {
            // Within the hull of its control points, weights being positive.
            spline
                .control_points
                .iter()
                .flatten()
                .for_each(|p| take(*p));
            continue;
        }
        let id = topology
            .face_id_at(index)
            .ok_or(BooleanError::DanglingReference)?;
        // Along the direction itself a flat face needs no box: its edges bound it.
        let straight = |e: &axiolid_topology::EdgeUse<_>| {
            let edge = &topology.edges()[e.edge.index()];
            let curve = edge.curve.and_then(|c| body.curves3().get(c.index()));
            matches!(curve, Some(axiolid_curve::Curve3::Line(_)))
                .then(|| topology.vertices()[edge.start.index()].position)
        };
        let uses = face
            .bounds
            .iter()
            .flat_map(|b| &topology.loops()[b.loop_id.index()].edges);
        let corners: Option<Vec<Point3>> = uses.map(straight).collect();
        if let (Surface::Plane(_), Some(corners)) = (surface, corners) {
            corners.into_iter().for_each(&mut take);
            continue;
        }
        let domain = FaceDomain::new(body, id, tolerance)
            .map_err(BooleanError::Measure)?
            .ok_or(BooleanError::UnsupportedTrim)?;
        let (from, to) = domain.bounds();
        let held = face_box(surface, from, to, tolerance).ok_or(BooleanError::Evaluation)?;
        held.corners().into_iter().for_each(&mut take);
    }
    Ok((lo, hi))
}

pub(crate) fn positive(value: Scalar, what: &'static str) -> Result<(), FormError> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(FormError::Invalid(what))
    }
}

pub(crate) fn unit(along: Vec3) -> Result<Vec3, FormError> {
    along
        .try_normalize()
        .ok_or(FormError::Invalid("a feature needs a direction"))
}

/// The slope of a cone by the angle from one side to the other: how much wider for each unit deeper.
fn cone(angle: Scalar) -> Result<Scalar, FormError> {
    if angle > 0.0 && angle < core::f64::consts::PI {
        Ok((0.5 * angle).tan())
    } else {
        Err(FormError::Invalid(
            "a cone's angle must lie between nothing and half a turn",
        ))
    }
}

pub(crate) fn place(at: Point3, axes: [Vec3; 3]) -> Transform3 {
    Transform3::from_mat3_translation(Mat3::from_cols(axes[0], axes[1], axes[2]), at)
}

fn framed(frame: &Frame3) -> Result<Transform3, FormError> {
    let axes = Mat3::from_cols(frame.x, frame.y, frame.z);
    if !(axes.transpose() * axes).abs_diff_eq(Mat3::IDENTITY, 1e-9) || axes.determinant() < 0.0 {
        return Err(FormError::Invalid(
            "a feature's frame must have right angles and be right-handed",
        ));
    }
    Ok(place(frame.origin, [frame.x, frame.y, frame.z]))
}

/// The profile inside a polygon, given counter-clockwise.
fn polygon(points: &[Point2]) -> Profile {
    let side = |k: usize| {
        let (from, to) = (points[k], points[(k + 1) % points.len()]);
        ProfileSegment {
            curve: Curve2::Line(Line2 {
                origin: from,
                direction: to - from,
            }),
            domain: Interval::new(0.0, 1.0),
            same_sense: true,
        }
    };
    Profile::Contour(ContourProfile {
        outer: Contour::new((0..points.len()).map(side).collect()),
        holes: Vec::new(),
    })
}
