//! Lines of a drawing that no mesh edge carries (ADR 0090, #474).
//!
//! Where two meshes pass through each other, or a near plane cuts a solid, the
//! drawing has an outline on which no mesh has an edge.
//! [`MeshHiddenLines::cut_lines`](crate::MeshHiddenLines::cut_lines) lists
//! them for the request of a drawing, apart from its segments, which name
//! their mesh edge:
//!
//! - an **intersection** is the segment two triangles share where their
//!   surfaces cross. The triangles may belong to one mesh, unless it is
//!   declared [`not_crossing_itself`](crate::HiddenLineMesh::not_crossing_itself);
//!   two that share an edge never cross. Where the segment runs along an edge of a triangle, the
//!   surface crosses there if the two triangles at that edge leave the other
//!   surface on opposite sides. Surfaces that only touch, lie on each other
//!   or end at each other do not cross, and the seam between them is drawn,
//!   if at all, by their own edges;
//! - a **cap outline** is the segment where the near plane cuts a triangle of
//!   a [`MeshRole::Solid`](crate::MeshRole::Solid): together the outlines
//!   bound the cap, the solid's cross-section just beyond the plane. A solid
//!   that ends on the plane has none; one that stands on it, all of it beyond,
//!   is cut along its foot.
//!
//! Each line is one pair of triangles', or one triangle's, so a curve across a
//! flat face is in as many lines as triangles it crosses. Its pieces, their
//! visibility and their rounded ends are those of a
//! [`HiddenLineSegment`](crate::HiddenLineSegment): nothing lies in front of an
//! equal depth, so neither triangle hides the line it lies on.

use axiolid_core::Point2;

use crate::{MeshId, View, Visibility};

/// Which lines without a mesh edge to list.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CutLineSelection {
    /// List the intersections of triangles.
    pub intersections: bool,
    /// List the outlines of caps, of the near plane and of a clip plane.
    pub caps: bool,
}

impl CutLineSelection {
    /// Every kind of line.
    pub const fn all() -> Self {
        Self {
            intersections: true,
            caps: true,
        }
    }

    /// Select or deselect the intersections of triangles.
    pub const fn with_intersections(mut self, intersections: bool) -> Self {
        self.intersections = intersections;
        self
    }

    /// Select or deselect the outlines of caps.
    pub const fn with_caps(mut self, caps: bool) -> Self {
        self.caps = caps;
        self
    }
}

/// A source triangle.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SourceTriangle {
    /// The mesh the triangle belongs to.
    pub mesh: MeshId,
    /// Its index in the mesh.
    pub triangle: u32,
}

/// What makes a line that no mesh edge carries.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CutLineSource {
    /// Two triangles cross. `first` is the one whose mesh comes earlier in the
    /// request, of one mesh the one with the lower index. Where the line runs
    /// along an edge, the triangle is the one of lower index at that edge.
    Intersection {
        /// The earlier triangle.
        first: SourceTriangle,
        /// The later triangle.
        second: SourceTriangle,
    },
    /// The near plane cuts a triangle of a solid. Where the line runs along an
    /// edge, it is the triangle beyond the plane.
    Cap {
        /// The triangle cut.
        triangle: SourceTriangle,
    },
    /// As [`Cap`](Self::Cap), by the view's clip plane
    /// ([`View::with_clip`](crate::View::with_clip)).
    ClipCap {
        /// The triangle cut.
        triangle: SourceTriangle,
    },
    /// Two of the planes that cut the view meet inside a solid, the near plane
    /// or clip planes: the edge its two caps share, which is on no triangle.
    CapEdge {
        /// The solid.
        mesh: MeshId,
    },
    /// As [`ClipCap`](Self::ClipCap), by a clip plane after the first (#566).
    FurtherClipCap {
        /// Its position in [`View::clip_planes`], 1 or more.
        plane: u32,
        /// The triangle cut.
        triangle: SourceTriangle,
    },
}

/// A maximal positive-length piece of one line with one visibility and one
/// [`seen_through`](Self::seen_through) count.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CutLine {
    /// What makes the line.
    pub source: CutLineSource,
    /// Visibility of the whole piece.
    pub visibility: Visibility,
    /// One end: the exact point rounded once, as
    /// [`HiddenLineSegment::start`](crate::HiddenLineSegment::start).
    pub start: Point2,
    /// The other end, further along the line. The line runs from its end that
    /// comes first by the view frame's `x`, then `y`, then `z`.
    pub end: Point2,
    /// See-through triangles in front of a visible piece, as
    /// [`HiddenLineSegment::seen_through`](crate::HiddenLineSegment::seen_through).
    pub seen_through: u32,
}

impl CutLine {
    /// Construct a piece with nothing seen through.
    pub const fn new(
        source: CutLineSource,
        visibility: Visibility,
        start: Point2,
        end: Point2,
    ) -> Self {
        Self {
            source,
            visibility,
            start,
            end,
            seen_through: 0,
        }
    }

    /// Set the number of see-through triangles in front of the piece.
    pub const fn with_seen_through(mut self, seen_through: u32) -> Self {
        self.seen_through = seen_through;
        self
    }
}

/// Auditable counts for one [`cut_lines`](crate::MeshHiddenLines::cut_lines).
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CutLineEvidence {
    /// Input meshes.
    pub source_meshes: usize,
    /// Input triangles, summed over all meshes.
    pub source_triangles: usize,
    /// Intersections found, before clipping.
    pub intersections: usize,
    /// Cap outlines found, before clipping.
    pub cap_outlines: usize,
    /// Lines whose image is a single point: neither drawn nor counted in
    /// `clipped_lines`.
    pub point_lines: usize,
    /// Lines removed entirely by depth clipping or the region.
    pub clipped_lines: usize,
    /// (triangle, triangle) and (line, triangle) candidate pairs, counted
    /// together against
    /// [`HiddenLineLimits::max_candidate_pairs`](crate::HiddenLineLimits::max_candidate_pairs).
    pub candidate_pairs: usize,
    /// Decisions the exact tier took; not part of the drawing.
    pub exact_escalations: usize,
    /// Pieces dropped because their rounded endpoints coincide.
    pub collapsed_pieces: usize,
    /// Visible pieces.
    pub visible_lines: usize,
    /// Hidden pieces.
    pub hidden_lines: usize,
}

impl CutLineEvidence {
    /// Evidence for lines derived from the input meshes; the remaining counts
    /// start at zero for the provider to fill in.
    pub const fn input_mesh(source_meshes: usize, source_triangles: usize) -> Self {
        Self {
            source_meshes,
            source_triangles,
            intersections: 0,
            cap_outlines: 0,
            point_lines: 0,
            clipped_lines: 0,
            candidate_pairs: 0,
            exact_escalations: 0,
            collapsed_pieces: 0,
            visible_lines: 0,
            hidden_lines: 0,
        }
    }
}

/// The lines plus evidence.
///
/// Intersections come first, by the position of their triangles in the request,
/// then cap outlines; the pieces of a line in its direction.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub struct CutLineOutcome {
    /// The view the lines are expressed in, unchanged.
    pub view: View,
    /// Visible and hidden pieces.
    pub lines: Vec<CutLine>,
    /// Counts.
    pub evidence: CutLineEvidence,
}

impl CutLineOutcome {
    /// Construct a provider result. Registries validate it before returning it.
    pub const fn new(view: View, lines: Vec<CutLine>, evidence: CutLineEvidence) -> Self {
        Self {
            view,
            lines,
            evidence,
        }
    }
}
