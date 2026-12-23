//! Opt-in section request: faces lying in the cutting plane become regions.
//!
//! The legacy [`MeshPlaneSection::section`](crate::MeshPlaneSection::section)
//! refuses a mesh with a face in the cutting plane. This module adds the
//! request, the result and the refusal names for
//! [`MeshPlaneSection::section_request`](crate::MeshPlaneSection::section_request),
//! which reports such faces as [`InPlaneRegion`]s tagged with the side their
//! material lies on, kept apart from the cut curves (ADR 0091, #359).
//!
//! # Cut curves
//!
//! A [`SectionChain`] contains transversal crossings only. A mesh edge lying
//! in the plane yields a cut segment only when both of its triangles are off
//! the plane and their third vertices lie on opposite sides. An edge next to
//! an in-plane triangle is a region boundary, and an edge whose neighbours
//! all lie on one side only touches the plane; it is counted, not emitted.
//! A chain can therefore be open and end on a region boundary. Chain end
//! points and region vertices are projected by the same function, so they are
//! bit-identical.
//!
//! # Sheets
//!
//! [`SectionRequest::role`] says what the mesh is. A [`SectionRole::Solid`]
//! is a closed, consistently wound, outward oriented two-manifold, as for the
//! legacy method. A [`SectionRole::Sheet`] is an open surface (terrain, a
//! surface body): boundary edges are allowed, degenerate, non-manifold and
//! inconsistently wound input is refused. A cut chain of a sheet can end on
//! the mesh boundary ([`ChainEnd::MeshBoundary`]). The side of a region of a
//! sheet is the side its face's back lies on. The evidence reports the role
//! and the number of boundary edges.
//!
//! # In-plane regions
//!
//! Faces lying in the plane may overlap, and faces of different shells may
//! meet in it. Let `Up` be the union of the in-plane faces whose material lies
//! below the plane ([`InPlaneSide::Below`]) and `Down` the union of the others.
//! A point of the plane is `Below` when it is in `Up` and not in `Down`,
//! `Above` when it is in `Down` and not in `Up`, and `Both` when it is in
//! both: a region of the plane with material on both sides. A region is a
//! maximal edge-connected part of one class, so faces of one side that overlap
//! or only share a boundary segment form one region, and the regions depend
//! on the covered area, not on how it is triangulated. A provider that does
//! not merge may refuse overlapping faces by name
//! ([`REFUSED_OVERLAPPING_IN_PLANE_FACES`],
//! [`REFUSED_IN_PLANE_FACES_ON_BOTH_SIDES`]) instead (ADR 0093, #366).
//!
//! # Output invariants
//!
//! All points are finite and in the plane frame. A closed chain has at least
//! three points, starts at its lexicographically
//! smallest point (`x`, then `y`, by `total_cmp`) and has no adjacent
//! duplicates, wrap-around included. A closed chain of a solid keeps the
//! material on its left: counter-clockwise around a cut, clockwise around a
//! hole. Where the cut meets itself at a vertex the chains part there: each goes
//! round one part of what the mesh has above the plane, none passes the vertex
//! twice, and all that touch there keep it as a point (#479). An open chain has at
//! least two points,
//! no adjacent duplicates, and `points[0] < points[last]`. Chains are sorted
//! by their point sequences, a closed chain before an open one at a tie.
//! A region's outer ring is counter-clockwise and its holes are clockwise;
//! every ring has at least three points and starts at its lexicographically
//! smallest point. Holes are sorted by point sequence, regions by
//! `(side, outer)`. Rings may touch at vertices but never cross, and regions
//! have pairwise disjoint interiors. Where a region's boundary meets itself at
//! a vertex it is split there, as cut regions are (#478): each region is one
//! connected piece, written as simple rings that may touch, so a hole or a
//! footprint that touches the outer boundary is a hole that touches it.
//!
//! The coordinates are measured along the frame's axes from its origin. Each
//! point is the exact one rounded once, and all rings and chains lie in them as
//! the exact ones do: an edge that passes within rounding of a vertex goes
//! through it, and a region, hole or chain that rounding leaves nothing of is
//! dropped and counted in the evidence (#435, ADR 0100). Only where a mesh
//! passes through itself, so that its chains cross, is each point rounded on
//! its own and a part that collapses refused.
//! A self-intersecting mesh is not
//! certified (ADR 0033). The registry does not check ring orientation: a
//! floating-point area sign is unreliable far from the origin (#274); the
//! conformance suite checks it on fixtures.

use axiolid_contracts::DisplacementBound;
use axiolid_core::{Frame3, Point2};

use crate::contract::{SectionLimits, SectionSource};
use crate::cut::{CutRegion, CutRegionLimits};

/// Refusal detail: in-plane faces of one side overlap each other.
pub const REFUSED_OVERLAPPING_IN_PLANE_FACES: &str = "overlapping in-plane faces of one side";
/// Refusal detail: in-plane faces of opposite sides overlap each other.
pub const REFUSED_IN_PLANE_FACES_ON_BOTH_SIDES: &str = "in-plane faces of opposite sides overlap";
/// Refusal detail: more than two cut segments meet at one mesh vertex, and the
/// provider cannot tell which go on into each other: the mesh passes through itself
/// there. A provider may also refuse every such vertex.
pub const REFUSED_SADDLE_VERTEX: &str = "section through a saddle vertex";

/// Hard bounds on the in-plane region work of one request.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct RegionLimits {
    /// Maximum output regions.
    pub max_regions: usize,
    /// Maximum vertices across all output region rings.
    pub max_region_vertices: usize,
    /// Maximum candidate pairs examined for the in-plane faces: overlap tests
    /// or merging, and the containment of holes.
    pub max_in_plane_pairs: usize,
}

impl RegionLimits {
    /// Construct explicit region limits.
    pub const fn new(
        max_regions: usize,
        max_region_vertices: usize,
        max_in_plane_pairs: usize,
    ) -> Self {
        Self {
            max_regions,
            max_region_vertices,
            max_in_plane_pairs,
        }
    }
}

/// What the sectioned mesh is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SectionRole {
    /// A closed, consistently wound, outward oriented two-manifold. A closed
    /// chain keeps the solid on its left.
    Solid,
    /// An open or closed surface without volume: boundary edges are allowed.
    /// A chain can end on the mesh boundary.
    Sheet,
}

/// One section request that reports in-plane faces as regions.
///
/// `limits.max_contours` bounds the chains and `limits.max_output_vertices`
/// bounds the chain points.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct SectionRequest {
    /// Right-handed orthonormal mapping from local `(x,y,0)` to model space.
    pub frame: Frame3,
    /// Source, chain and chain-point bounds.
    pub limits: SectionLimits,
    /// Region bounds.
    pub region_limits: RegionLimits,
    /// What the mesh is; [`SectionRole::Solid`] unless set.
    pub role: SectionRole,
    /// Cut-region bounds; `None` unless set, which requests no cut regions.
    pub cut_regions: Option<CutRegionLimits>,
}

impl SectionRequest {
    /// Construct a request for a [`SectionRole::Solid`].
    pub const fn new(frame: Frame3, limits: SectionLimits, region_limits: RegionLimits) -> Self {
        Self {
            frame,
            limits,
            region_limits,
            role: SectionRole::Solid,
            cut_regions: None,
        }
    }

    /// Set what the mesh is.
    #[must_use]
    pub const fn with_role(mut self, role: SectionRole) -> Self {
        self.role = role;
        self
    }

    /// Also report the cut as closed regions (ADR 0092).
    #[must_use]
    pub const fn with_cut_regions(mut self, limits: CutRegionLimits) -> Self {
        self.cut_regions = Some(limits);
        self
    }
}

/// What an open chain ends on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum ChainEnd {
    /// The end lies on the boundary of an in-plane region.
    InPlaneRegion,
    /// The end lies on the boundary of the mesh, which is a sheet.
    MeshBoundary,
}

/// One plane-local cut polyline: closed, or open and ending on a region.
///
/// A closed chain's terminal point is implicit and must not duplicate the
/// first point.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct SectionChain {
    /// Plane-local points in traversal order.
    pub points: Vec<Point2>,
    /// What the first and last point end on; `None` for a closed chain.
    pub ends: Option<[ChainEnd; 2]>,
}

impl SectionChain {
    /// Construct a closed chain.
    pub fn closed(points: Vec<Point2>) -> Self {
        Self { points, ends: None }
    }

    /// Construct an open chain from what its first and last point end on.
    pub fn open(points: Vec<Point2>, start: ChainEnd, end: ChainEnd) -> Self {
        Self {
            points,
            ends: Some([start, end]),
        }
    }

    /// Whether the last point connects back to the first.
    pub const fn is_closed(&self) -> bool {
        self.ends.is_none()
    }
}

/// The side of the cutting plane a face's material lies on.
///
/// Declaration order is the sort order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum InPlaneSide {
    /// The face normal agrees with the frame's `+z`, so the material (for a
    /// sheet, the back of the face) lies on the frame's `-z` side.
    Below,
    /// The face normal opposes the frame's `+z`; the material lies on `+z`.
    Above,
    /// Faces of both facings coincide: the plane has material on both sides
    /// here. With cut regions requested, every `Both` region is a cut region
    /// (see [`CutRegion`]).
    Both,
}

/// A planar region of the section lying in the cutting plane.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct InPlaneRegion {
    /// The side of the plane the material lies on.
    pub side: InPlaneSide,
    /// Counter-clockwise outer ring.
    pub outer: Vec<Point2>,
    /// Clockwise hole rings.
    pub holes: Vec<Vec<Point2>>,
}

impl InPlaneRegion {
    /// Construct a region.
    pub fn new(side: InPlaneSide, outer: Vec<Point2>, holes: Vec<Vec<Point2>>) -> Self {
        Self { side, outer, holes }
    }
}

/// Auditable counts for one request-based section.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct PlaneSectionEvidence {
    /// Approximation source.
    pub source: SectionSource,
    /// Source triangles inspected.
    pub source_triangles: usize,
    /// What the mesh was sectioned as.
    pub role: SectionRole,
    /// Mesh edges used by one triangle only; zero for a solid.
    pub boundary_edges: usize,
    /// Source triangles lying in the plane.
    pub in_plane_triangles: usize,
    /// Plane edges that only touch the plane: nothing is emitted for them.
    pub touching_edges: usize,
    /// Candidate pairs examined for the in-plane faces: overlap tests, or the
    /// segment, piece-triangle and hole containment pairs of a merge.
    pub in_plane_pairs: usize,
    /// Distinct points, other than source vertices, where in-plane source
    /// edges cross.
    pub in_plane_crossings: usize,
    /// Output closed chains.
    pub closed_chains: usize,
    /// Output open chains.
    pub open_chains: usize,
    /// Points across all output chains.
    pub chain_vertices: usize,
    /// Output regions.
    pub regions: usize,
    /// Points across all output region rings.
    pub region_vertices: usize,
    /// Output cut regions.
    pub cut_regions: usize,
    /// Points across all output cut region rings.
    pub cut_region_vertices: usize,
    /// Candidate pairs compared while nesting the cut rings.
    pub cut_pairs: usize,
    /// How far rounding moved a point of the output from its exact place at
    /// most, per coordinate.
    pub snap_displacement: DisplacementBound,
    /// Edges bent through the rounded place of a vertex they passed within
    /// rounding of.
    pub rerouted_edges: usize,
    /// Regions, in-plane or cut, that rounding left without an area.
    pub collapsed_regions: usize,
    /// Holes of the other regions that rounding closed.
    pub collapsed_holes: usize,
    /// Chains that rounding left without a length, or without a width between
    /// their two sides.
    pub collapsed_chains: usize,
}

impl PlaneSectionEvidence {
    /// Record evidence for a section derived from the input mesh; every
    /// other count starts at zero.
    pub const fn input_mesh(source_triangles: usize) -> Self {
        Self {
            source: SectionSource::InputMesh,
            source_triangles,
            role: SectionRole::Solid,
            boundary_edges: 0,
            in_plane_triangles: 0,
            touching_edges: 0,
            in_plane_pairs: 0,
            in_plane_crossings: 0,
            closed_chains: 0,
            open_chains: 0,
            chain_vertices: 0,
            regions: 0,
            region_vertices: 0,
            cut_regions: 0,
            cut_region_vertices: 0,
            cut_pairs: 0,
            snap_displacement: DisplacementBound::ZERO,
            rerouted_edges: 0,
            collapsed_regions: 0,
            collapsed_holes: 0,
            collapsed_chains: 0,
        }
    }

    /// Record the counts taken from the source mesh.
    pub const fn with_source_counts(
        mut self,
        in_plane_triangles: usize,
        touching_edges: usize,
        in_plane_pairs: usize,
    ) -> Self {
        self.in_plane_triangles = in_plane_triangles;
        self.touching_edges = touching_edges;
        self.in_plane_pairs = in_plane_pairs;
        self
    }

    /// Record the distinct points, other than source vertices, where
    /// in-plane source edges cross.
    pub const fn with_in_plane_crossings(mut self, in_plane_crossings: usize) -> Self {
        self.in_plane_crossings = in_plane_crossings;
        self
    }

    /// Record the role and the number of boundary edges of the source.
    pub const fn with_role(mut self, role: SectionRole, boundary_edges: usize) -> Self {
        self.role = role;
        self.boundary_edges = boundary_edges;
        self
    }

    /// Record the counts of the output.
    pub fn with_output(mut self, chains: &[SectionChain], regions: &[InPlaneRegion]) -> Self {
        self.closed_chains = chains.iter().filter(|chain| chain.is_closed()).count();
        self.open_chains = chains.len() - self.closed_chains;
        self.chain_vertices = chains.iter().map(|chain| chain.points.len()).sum();
        self.regions = regions.len();
        self.region_vertices = regions
            .iter()
            .map(|region| region.outer.len() + region.holes.iter().map(Vec::len).sum::<usize>())
            .sum();
        self
    }

    /// Record the candidate pairs compared while nesting the cut rings.
    pub const fn with_cut_pairs(mut self, cut_pairs: usize) -> Self {
        self.cut_pairs = cut_pairs;
        self
    }

    /// Record how far rounding moved the output and how many edges it bent.
    pub const fn with_snapping(
        mut self,
        displacement: DisplacementBound,
        rerouted_edges: usize,
    ) -> Self {
        self.snap_displacement = displacement;
        self.rerouted_edges = rerouted_edges;
        self
    }

    /// Record what rounding left nothing of.
    pub const fn with_collapsed(mut self, regions: usize, holes: usize, chains: usize) -> Self {
        self.collapsed_regions = regions;
        self.collapsed_holes = holes;
        self.collapsed_chains = chains;
        self
    }

    /// Record the counts of the output cut regions.
    pub fn with_cut_output(mut self, cut_regions: &[CutRegion]) -> Self {
        self.cut_regions = cut_regions.len();
        self.cut_region_vertices = cut_regions
            .iter()
            .map(|region| region.outer.len() + region.holes.iter().map(Vec::len).sum::<usize>())
            .sum();
        self
    }

    /// Whether this result came from the discrete input mesh.
    pub const fn is_derived_from_input_mesh(self) -> bool {
        matches!(self.source, SectionSource::InputMesh)
    }
}

/// Cut chains and in-plane regions plus evidence.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct PlaneSection {
    /// Right-handed orthonormal mapping from local `(x,y,0)` to model space.
    pub frame: Frame3,
    /// Transversal cut chains. Empty means no crossing.
    pub chains: Vec<SectionChain>,
    /// Regions of faces lying in the plane.
    pub regions: Vec<InPlaneRegion>,
    /// Closed regions of the cut; `None` when none were requested.
    pub cut_regions: Option<Vec<CutRegion>>,
    /// Source and output counts.
    pub evidence: PlaneSectionEvidence,
}

impl PlaneSection {
    /// Construct a provider result. Registries validate it before returning it.
    pub fn new(
        frame: Frame3,
        chains: Vec<SectionChain>,
        regions: Vec<InPlaneRegion>,
        evidence: PlaneSectionEvidence,
    ) -> Self {
        Self {
            frame,
            chains,
            regions,
            cut_regions: None,
            evidence,
        }
    }

    /// Attach the cut regions of a request that asked for them.
    #[must_use]
    pub fn with_cut_regions(mut self, cut_regions: Vec<CutRegion>) -> Self {
        self.cut_regions = Some(cut_regions);
        self
    }
}
