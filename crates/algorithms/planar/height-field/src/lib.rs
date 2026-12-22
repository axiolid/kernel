// SPDX-License-Identifier: MPL-2.0
#![forbid(unsafe_code)]
#![warn(missing_docs)]

//! Envelopes of piecewise-linear height fields over the plan, exactly
//! decided (ADR 0113).
//!
//! A [`HeightField`] is a surface that is a function of `x` and `y`: a
//! triangulated terrain, or planes over convex plan regions (the bottom,
//! slopes and berms of a pit). [`HeightArrangement::build`] overlays any
//! number of them, and from the overlay
//!
//! - [`HeightArrangement::envelope`] is their pointwise minimum or maximum as
//!   one triangulated surface, each triangle naming the field and the piece it
//!   lies on, with the curves where the field changes;
//! - [`HeightArrangement::between`] is the closed solid between two of them
//!   for each part of the plan where one lies below the other, with its plan
//!   outline and its volume.
//!
//! The ground after an excavation is the lower envelope of the terrain and
//! the excavated surface, the pit's top edge is the switch curve, and the
//! excavated soil is the solid between the two.
//!
//! # What is exact
//!
//! Every decision is: whether a field is a function, where two fields cross,
//! which is lower beside every edge. No tolerance enters one. Output points
//! are rounded once: the plan position by snap rounding
//! ([`axiolid_exact_arrangement::snap_round`], with its displacement bound in
//! [`SnapEvidence`]), the height by evaluating the plane at the exact
//! position and rounding the result. A vertex shared by two triangles, or by
//! the two fields at a crossing, is one vertex. Input corners are returned
//! bit for bit.
//!
//! The surface of an envelope is a [`HeightField::Surface`] again, so larger
//! expressions are built step by step: a pit whose sides are the maximum of
//! one terraced field per side, then the minimum of that and a ramp.
//!
//! ```
//! use axiolid_contracts::ExecutionOptions;
//! use axiolid_core::{Point2, Point3, Tolerance, Vec2};
//! use axiolid_height_field::{
//!     Envelope, HeightArrangement, HeightField, HeightLimits, PlanePatch,
//! };
//!
//! // Level ground at height 2, and a plane rising through it at x = 1.
//! let square = |x0: f64, x1: f64| {
//!     vec![
//!         Point2::new(x0, 0.0),
//!         Point2::new(x1, 0.0),
//!         Point2::new(x1, 1.0),
//!         Point2::new(x0, 1.0),
//!     ]
//! };
//! let ground = [PlanePatch {
//!     origin: Point3::new(0.0, 0.0, 2.0),
//!     gradient: Vec2::ZERO,
//!     region: square(-1.0, 3.0),
//! }];
//! let slope = [PlanePatch {
//!     origin: Point3::new(0.0, 0.0, 1.0),
//!     gradient: Vec2::new(1.0, 0.0),
//!     region: square(0.0, 2.0),
//! }];
//! let options = ExecutionOptions::new(Tolerance::new(1e-6, 1e-9).unwrap());
//! let fields = [HeightField::Planes(&ground), HeightField::Planes(&slope)];
//! let limits = HeightLimits::new(100, 10_000);
//! let overlay = HeightArrangement::build(&fields, None, limits, &options).unwrap();
//! let lower = overlay.envelope(Envelope::Lower, &options).unwrap();
//! assert_eq!(lower.sources.len(), lower.mesh.triangle_count());
//! // The slope lies below the ground over [0, 1] x [0, 1]: a wedge.
//! let below = overlay.between(1, 0, &options).unwrap();
//! assert_eq!(below.solids.len(), 1);
//! assert_eq!(below.solids[0].volume, 0.5);
//! ```

mod cut;
mod error;
mod field;
mod overlay;
mod solid;
mod surface;

use std::cmp::Ordering;

use axiolid_contracts::DisplacementBound;
use axiolid_core::{Point2, Point3};
use axiolid_mesh::TriMesh;

pub use error::HeightFieldError;
pub use field::{HeightDomain, HeightField, PlanePatch};
pub use overlay::HeightArrangement;

/// Hard bounds for one arrangement.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HeightLimits {
    /// Maximum triangles, summed over all fields; a patch of `n` corners is
    /// `n - 2` of them.
    pub max_source_triangles: usize,
    /// Maximum candidate pairs: every triangle a search yields is counted.
    /// Bounds the building of the arrangement, and each result on its own.
    pub max_candidate_pairs: usize,
}

impl HeightLimits {
    /// Construct explicit limits.
    pub const fn new(max_source_triangles: usize, max_candidate_pairs: usize) -> Self {
        Self {
            max_source_triangles,
            max_candidate_pairs,
        }
    }
}

/// Which field wins over a point.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Envelope {
    /// The lowest: the pointwise minimum.
    Lower,
    /// The highest: the pointwise maximum.
    Upper,
}

impl Envelope {
    /// The order of a height against the current best that replaces it.
    const fn wins(self) -> Ordering {
        match self {
            Self::Lower => Ordering::Less,
            Self::Upper => Ordering::Greater,
        }
    }
}

/// Where a triangle of the output comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct HeightSource {
    /// The field, by its position in the request.
    pub field: usize,
    /// The triangle of its mesh, or the patch.
    pub piece: u32,
}

/// What happens to the height along a switch curve.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CurveKind {
    /// The two fields have one height along it: the envelope is continuous.
    Crossing,
    /// One of the fields ends there at another height: the envelope jumps
    /// from one to the other, and its surface is open along the curve.
    Rim,
}

/// A curve along which the field of an envelope changes.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub struct SwitchCurve {
    /// The two fields, ascending. The curve runs with the first on its left
    /// in the plan.
    pub fields: [usize; 2],
    /// Whether the fields meet there.
    pub kind: CurveKind,
    /// The points, at the height of the first field; they are vertices of the
    /// envelope's mesh. A closed curve does not repeat its first point.
    pub points: Vec<Point3>,
    /// Whether the last point joins the first. A curve ends where it meets
    /// the edge of a field or of the domain, or where curves branch.
    pub closed: bool,
}

/// A lower or upper envelope.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub struct EnvelopeSurface {
    /// The surface, an open mesh facing up.
    pub mesh: TriMesh,
    /// Per triangle, the field and piece it lies on.
    pub sources: Vec<HeightSource>,
    /// The curves where the field changes, by fields and kind.
    pub curves: Vec<SwitchCurve>,
    /// The faces of the plan over which several fields have the one best
    /// height; the first of them is taken there.
    pub tied_faces: usize,
    /// What rounding the plan positions did.
    pub snap: SnapEvidence,
}

/// A region of the plan.
#[derive(Debug, Clone, PartialEq)]
pub struct PlanRegion {
    /// The outer ring, counter-clockwise.
    pub outer: Vec<Point2>,
    /// The holes, clockwise.
    pub holes: Vec<Vec<Point2>>,
}

/// What a triangle of a solid is part of.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SolidFace {
    /// The lower field, seen from below.
    Lower(HeightSource),
    /// The upper field, seen from above.
    Upper(HeightSource),
    /// A vertical wall where the fields are apart at the edge.
    Wall,
}

/// The solid between two fields over one part of the plan.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub struct HeightSolid {
    /// The part of the plan. One region, unless rounding pinched it apart.
    pub plan: Vec<PlanRegion>,
    /// The boundary: closed, consistently oriented, facing outwards.
    pub mesh: TriMesh,
    /// Per triangle, what it is part of.
    pub faces: Vec<SolidFace>,
    /// The volume of `mesh`, summed exactly and rounded once.
    pub volume: f64,
}

/// The solids between two fields.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub struct HeightSolids {
    /// One per edge-connected part of the plan.
    pub solids: Vec<HeightSolid>,
    /// Parts narrower than the binary64 grid, which rounding left nothing of.
    pub collapsed: usize,
    /// What rounding the plan positions did.
    pub snap: SnapEvidence,
}

/// What snap rounding did to the boundaries of a result.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SnapEvidence {
    /// How far a plan position moved at most, in the maximum norm.
    pub displacement: DisplacementBound,
    /// Edges routed through the rounded position of another vertex.
    pub rerouted_edges: usize,
}

/// What an arrangement took.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct HeightEvidence {
    /// Flat pieces read, over all fields: a triangle each, and one or more
    /// per patch.
    pub source_pieces: usize,
    /// Segments along which two pieces of different fields cross.
    pub crossing_segments: usize,
    /// Edges of the exact arrangement.
    pub edges: usize,
    /// Bounded faces of the exact arrangement.
    pub faces: usize,
    /// Candidate pairs, as [`HeightLimits::max_candidate_pairs`] counts them.
    pub candidate_pairs: usize,
    /// Decisions the interval filter left to exact arithmetic.
    pub exact_escalations: usize,
    /// The largest height by which a corner of a [`PlanePatch`] was moved to
    /// meet its neighbour.
    pub height_displacement: f64,
}
