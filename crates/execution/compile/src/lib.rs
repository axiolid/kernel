#![forbid(unsafe_code)]

//! Scalar reference `MeshCompiler`.

mod bounded;
mod brep;
#[cfg(feature = "cache")]
mod cached;
mod certify;
mod channels;
mod contact;
pub mod deviation;
mod directrix;
mod empty;
mod frame;
mod half_space_boundary;
mod pinch;
mod planar;
mod polyline;
mod referee;
mod regions;
mod ruled;
mod section_angle;
mod skin;
mod snap;
pub mod station;
mod surface_relation;
mod trimmed;
mod weld;

use axiolid_contracts::BackendId;

/// This provider's identity.
pub const BACKEND_ID: BackendId = BackendId::new("scalar-compile");

mod compiler;
#[cfg(feature = "cache")]
pub use cached::{CachedCompile, CachedMeshCompiler, NodeWork};
pub use compiler::ReferenceMeshCompiler;
pub use contact::UNMERGED_UNION_CONTACT;
pub use deviation::{DeviationBound, DeviationContribution, DeviationPath, DeviationReport};
pub use skin::SKIN_WITHIN_ROUNDING;

mod exact;
mod refusal;
/// What a boolean read within tolerance, as
/// [`ReferenceExactCompiler::compile_exact_with_report`] reports it (#236).
pub use axiolid_brep_boolean::{
    BooleanReport, ToleranceDecision, ToleranceDecisionKind, FINER_FACTOR, ROUNDING_FACTOR,
};
pub use directrix::ExactDirectrix;
pub use exact::{exact_directrix, ReferenceExactCompiler, SOLID_FAMILY_NAMES};
pub use refusal::Refusal;
