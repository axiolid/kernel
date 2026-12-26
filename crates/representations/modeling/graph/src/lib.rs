#![forbid(unsafe_code)]

//! Format-neutral geometry intermediate representation.
//!
//! Source adapters lower into an immutable [`GeometryGraph`]. Nodes preserve
//! exact curve, surface, topology, instancing, and construction intent; kernels
//! choose how to evaluate or tessellate them. Typed append-only handles replace
//! recursive `Box` trees and make mapped-item/CSG cycles impossible.
//!
//! Source identifiers stay outside the graph: an adapter keeps them in a
//! [`NodeTable`] beside it. The graph never lowers anything to a
//! mesh; compilation lives in the execution tier.

#[cfg(feature = "serde")]
pub mod content;
pub mod curve_relation;
pub mod family;
pub mod graph;
pub mod id;
pub mod node;
pub mod solid_operation;
pub mod station;
pub mod surface_relation;
pub mod table;
mod validation;
pub mod value;
#[cfg(feature = "serde")]
pub mod wire;

pub use axiolid_core::BooleanOperator;
#[cfg(feature = "serde")]
pub use content::{ContentId, ContentTable};
pub use curve_relation::{
    CurveRelation, CurveSegment, MasterRepresentation, SurfaceSides, Transition, TrimSelector,
    TrimmingPreference,
};
pub use family::NodeFamily;
pub use graph::{GeometryGraph, GeometryGraphBuilder, GraphError};
pub use id::NodeId;
pub use node::{GeometryNode, Instance, OpenProfile, PointOnCurve, PointOnSurface};
pub use solid_operation::{Section, SolidOperation};
pub use station::{
    BasisEnd, CurveStation, InstanceAtStation, OrientedCurveStation, RunStation, SeamSide,
    SectionAtStation, Station, StationFrame, StationOffsets, StationOrientation,
    StationedOpenSection, StationedSection, ORIENTATION_TOLERANCE,
};
pub use surface_relation::{RuledSide, SurfaceRelation};
pub use table::NodeTable;
pub use value::BuiltInNode;
