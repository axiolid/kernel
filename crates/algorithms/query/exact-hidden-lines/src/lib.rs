#![forbid(unsafe_code)]
//! Hidden-line drawings of exact B-reps (ADR 0123).
//!
//! [`hidden_lines`] draws the edges of the topology and the smooth contours
//! of curved faces under a parallel view, each as the curve it is and cut
//! where its visibility changes. No face is tessellated, so a cylinder shows
//! two rims and two rulings, not a line for each facet.
//!
//! ```
//! use axiolid_construct::extrude::extrude_profile_exact;
//! use axiolid_core::{Frame3, Point3, Tolerance, Vec3};
//! use axiolid_exact_hidden_lines::*;
//! use axiolid_profile::{CircleProfile, Profile};
//!
//! let round = Profile::Circle(CircleProfile { radius: 1.0, thickness: None });
//! let pin = extrude_profile_exact(&round, Vec3::Z, 3.0, Tolerance::METRE)?;
//! // From the side: the viewer is on +x and sees y to the right, z up.
//! let view = ExactView::new(Frame3 {
//!     origin: Point3::ZERO,
//!     x: Vec3::Y,
//!     y: Vec3::Z,
//!     z: Vec3::X,
//! });
//! let body = DrawnBody { id: BodyId(1), brep: &pin };
//! let drawing = hidden_lines(&[body], &view, &ExactDrawingOptions::new(1e-6))?;
//! let outlines = drawing.pieces.iter().filter(|p| p.kind == PieceKind::Outline);
//! assert_eq!(outlines.count(), 2);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # What is drawn
//!
//! - an edge whose faces meet at an angle ([`PieceKind::Sharp`]) or that has
//!   one face ([`PieceKind::Boundary`]);
//! - the contour of a face, where its surface runs along the view direction
//!   ([`PieceKind::Outline`]): rulings of cylinders, elliptical cylinders and
//!   cones, circles of spheres, and of tori a closed curve of its own
//!   ([`TorusContour`]). An edge its faces pass smoothly, or a seam, counts
//!   as outline where it lies on the contour;
//! - on request, the other edges faces pass smoothly, and seams
//!   ([`PieceKind::Smooth`]).
//!
//! # What visible means
//!
//! As for triangle meshes (ADR 0090): a point is hidden when a point of some
//! face lies in front of it at the same image point. Faces hold their edges,
//! so touching an image boundary covers. Equal depth hides nothing.
//!
//! # Accuracy
//!
//! Curves are evaluated, not approximated, and where images meet is searched
//! with certified chord bounds, so no meeting is overlooked. Coordinates are
//! binary64 all the same, and the result is stated within a tolerance:
//!
//! - a point less than [`ExactDrawingOptions::tolerance`] in front hides
//!   nothing;
//! - the visibility changes where an image comes within the tolerance of the
//!   one that covers it;
//! - a stretch shorter in the image than [`ExactDrawingEvidence::resolution`]
//!   may be missing: it is given the visibility of its neighbour. The
//!   resolution is the tolerance, or more where the coordinates are large:
//!   curves touch in the image over the square root of their rounding.
//!
//! # Preconditions
//!
//! The faces of one body meet only at its edges. Bodies may overlap each
//! other; the lines in which their faces then cross are no edges and are not
//! drawn.
//!
//! # Refused
//!
//! By name ([`ExactDrawingError`]): B-spline surfaces, frames that are not
//! orthonormal, tori that cross themselves, faces without a surface, pcurves
//! the face's domain cannot be read from, and curves no chord bound is known
//! for. Perspective views and clip planes are not offered.

mod contour;
mod draw;
mod scene;
mod shape;
mod track;

use axiolid_brep::ExactBRep;
use axiolid_core::{Frame3, Interval, Point2, Point3, Scalar, Vec3};
use axiolid_curve::Curve3;
use axiolid_topology::{EdgeId, FaceId};

pub use contour::TorusContour;
pub use draw::hidden_lines;

/// Caller-chosen identity of a body, unique within a drawing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BodyId(pub u64);

/// A body to draw, in the space the view is given in.
#[derive(Debug, Clone, Copy)]
pub struct DrawnBody<'a> {
    /// Identity echoed in every piece.
    pub id: BodyId,
    /// Geometry; how its faces are turned does not matter.
    pub brep: &'a ExactBRep,
}

/// A parallel view: the viewer is on the `+z` side of the frame and looks
/// along `-z`; the image is in the frame's `x` and `y`.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExactView {
    /// Orthonormal view frame.
    pub frame: Frame3,
}

impl ExactView {
    /// The view of a frame.
    #[must_use]
    pub const fn new(frame: Frame3) -> Self {
        Self { frame }
    }

    /// Image coordinates, and the depth, larger nearer the viewer.
    #[must_use]
    pub fn map(&self, p: Point3) -> Vec3 {
        let v = p - self.frame.origin;
        Vec3::new(
            v.dot(self.frame.x),
            v.dot(self.frame.y),
            v.dot(self.frame.z),
        )
    }
}

/// What to draw and how closely.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExactDrawingOptions {
    /// Length below which depths and image points count as equal.
    pub tolerance: Scalar,
    /// Also draw hidden pieces.
    pub hidden: bool,
    /// Also draw edges their faces pass smoothly, and seams.
    pub smooth: bool,
    /// Faces whose normals differ along an edge by less than this angle, in
    /// radians, pass it smoothly.
    pub smooth_angle: Scalar,
    /// Bound on the work: search steps and visibility questions.
    pub max_steps: usize,
}

impl ExactDrawingOptions {
    /// Visible and hidden pieces, no smooth edges, a smooth angle of `1e-6`
    /// and a hundred million steps.
    #[must_use]
    pub const fn new(tolerance: Scalar) -> Self {
        Self {
            tolerance,
            hidden: true,
            smooth: false,
            smooth_angle: 1e-6,
            max_steps: 100_000_000,
        }
    }

    /// Report or omit hidden pieces.
    #[must_use]
    pub const fn with_hidden(mut self, hidden: bool) -> Self {
        self.hidden = hidden;
        self
    }

    /// Draw or omit smooth edges and seams.
    #[must_use]
    pub const fn with_smooth(mut self, smooth: bool) -> Self {
        self.smooth = smooth;
        self
    }

    /// Set the angle below which an edge is smooth.
    #[must_use]
    pub const fn with_smooth_angle(mut self, angle: Scalar) -> Self {
        self.smooth_angle = angle;
        self
    }

    /// Bound the work.
    #[must_use]
    pub const fn with_max_steps(mut self, steps: usize) -> Self {
        self.max_steps = steps;
        self
    }
}

/// What a piece is a stretch of.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PieceSource {
    /// An edge of the topology.
    Edge(EdgeId),
    /// The contour of a face.
    Contour(FaceId),
}

/// Why a piece is drawn.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PieceKind {
    /// An edge of one face, or of none.
    Boundary,
    /// An edge at which faces meet at an angle, or more than two meet.
    Sharp,
    /// The surface turns away from the viewer here, smoothly.
    Outline,
    /// An edge its faces pass smoothly, or a seam, off the contour.
    Smooth,
}

/// A curve in space a piece runs along.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub enum DrawnCurve {
    /// An edge's own curve, or a line or circle a contour is.
    Curve(Curve3),
    /// The contour of a torus.
    TorusContour(TorusContour),
}

/// A maximal stretch of one curve with one visibility and one kind.
///
/// A closed curve whose visibility changes nowhere is one piece over a whole
/// turn; one that starts elsewhere than its parameter does runs past the end
/// of the first turn.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub struct DrawnPiece {
    /// The body it is of.
    pub body: BodyId,
    /// The edge or face it is of.
    pub source: PieceSource,
    /// Why it is drawn.
    pub kind: PieceKind,
    /// Whether nothing is in front of it.
    pub visible: bool,
    /// The curve in space.
    pub curve: DrawnCurve,
    /// Its parameters there, ascending.
    pub interval: Interval,
}

impl DrawnPiece {
    /// The point in space at a parameter of the curve.
    ///
    /// # Errors
    ///
    /// [`ExactDrawingError::Evaluation`] where the curve has none.
    pub fn point(&self, t: Scalar) -> Result<Point3, ExactDrawingError> {
        self.curve.at(t)
    }

    /// The image as a polyline no farther than `tolerance` from the curve's.
    ///
    /// # Errors
    ///
    /// [`ExactDrawingError::Invalid`] for a tolerance that is not positive,
    /// and [`ExactDrawingError::StepLimit`] for one too fine to reach.
    pub fn polyline(
        &self,
        view: &ExactView,
        tolerance: Scalar,
    ) -> Result<Vec<Point2>, ExactDrawingError> {
        if !(tolerance.is_finite() && tolerance > 0.0) {
            return Err(ExactDrawingError::Invalid("the tolerance must be positive"));
        }
        let track = track::Track {
            curve: self.curve.clone(),
            from: self.interval.start,
            to: self.interval.end,
        };
        let mut budget = track::Budget { left: 10_000_000 };
        let spans = track.spans(view, tolerance, &mut budget)?;
        let first = spans.first().map(|s| s.p[0]);
        let points = first.into_iter().chain(spans.iter().map(|s| s.p[1]));
        Ok(points.map(|p| Point2::new(p.x, p.y)).collect())
    }
}

/// How a drawing came about.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ExactDrawingEvidence {
    /// Edges in the bodies.
    pub edges: usize,
    /// Edges whose image is a point, which are not drawn.
    pub point_edges: usize,
    /// Contours found on faces, before cutting by visibility.
    pub contours: usize,
    /// Stretches shorter in the image than this may be missing.
    pub resolution: Scalar,
    /// Changes of visibility no meeting of images named: they were found
    /// between samples of a stretch and located by bisection.
    pub bisected: usize,
    /// Stretches below the resolution given to a neighbour.
    pub absorbed: usize,
}

/// A drawing: pieces by body, each body's edges first and then the contours
/// of its faces, each curve's pieces in order.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub struct ExactDrawing {
    /// The view, unchanged.
    pub view: ExactView,
    /// What is drawn.
    pub pieces: Vec<DrawnPiece>,
    /// How it came about.
    pub evidence: ExactDrawingEvidence,
}

/// Why no drawing is given. Nothing is left out silently.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub enum ExactDrawingError {
    /// The request is not sound.
    Invalid(&'static str),
    /// A face cannot be drawn.
    Face {
        /// Its body.
        body: BodyId,
        /// The face.
        face: FaceId,
        /// What it has that is refused.
        why: &'static str,
    },
    /// An edge refers to geometry the body does not have.
    Edge {
        /// Its body.
        body: BodyId,
        /// The edge.
        edge: EdgeId,
    },
    /// A curve cannot be evaluated where it is needed.
    Evaluation,
    /// No chord bound is known for a curve.
    Unbounded,
    /// [`ExactDrawingOptions::max_steps`] did not suffice.
    StepLimit,
}

impl core::fmt::Display for ExactDrawingError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Invalid(why) => f.write_str(why),
            Self::Face { body, face, why } => write!(
                f,
                "face {} of body {} cannot be drawn exactly: {why}",
                face.index(),
                body.0
            ),
            Self::Edge { body, edge } => write!(
                f,
                "edge {} of body {} refers to geometry that is not there",
                edge.index(),
                body.0
            ),
            Self::Evaluation => f.write_str("a curve cannot be evaluated where it is drawn"),
            Self::Unbounded => f.write_str("no chord bound is known for a curve"),
            Self::StepLimit => f.write_str("the step limit does not suffice for this drawing"),
        }
    }
}

impl std::error::Error for ExactDrawingError {}
