#![forbid(unsafe_code)]
#![warn(missing_docs)]

//! General NURBS algorithms over Axiolid's format-neutral B-spline values.
//!
//! This crate builds on the portable scalar oracle: evaluation comes from
//! `axiolid-evaluate` and is not reimplemented here. It owns differential
//! geometry and exact shape-preserving transformations; importers and
//! tessellators are consumers, not the capability boundary.
//!
//! Every tolerance-sensitive solver takes explicit, bounded options (work
//! ceilings, resolutions, tolerances) and reports an unresolved outcome or
//! refuses when they run out. A shape-preserving transform is tested against
//! independent evaluation samples of the original, not its own recurrence.

mod approximate;
mod axis;
mod certified_bezier;
mod certified_curve_distance;
mod certified_curve_intersection;
mod certified_curve_projection;
mod certified_curve_surface_intersection;
mod certified_joint_roots;
mod certified_projection;
mod certified_refinement;
mod certified_surface_arcs;
mod certified_surface_bezier;
mod certified_surface_inversion;
mod certified_surface_projection;
mod certified_surface_surface_intersection;
mod conic_roots;
mod contour;
mod curve_analysis;
mod curve_projection;
mod curve_tower;
mod degree;
mod exact_curve_intersection;
mod exact_field;
mod exact_series;
mod exact_surface_intersection;
pub mod extrema;
mod fair;
mod field;
mod fill;
mod fit;
mod fitter;
mod homogeneous;
mod implicit_ops;
mod implicit_section;
mod implicit_trace;
mod intersection_curve;
mod interval;
mod pair_certify;
mod pair_trace;
mod periodic;
mod periodic_surface;
mod projection;
mod rays;
mod revolution_profile;
mod root_chain;
mod ruled_section;
mod section_curves;
mod spline_field;
mod surface_analysis;
mod surface_ops;
mod surface_projection;
mod surface_transform;
mod torus_section;
mod transform;

pub use approximate::{
    fit_curve3, fit_curve3_to_tolerance, fit_surface_grid, CurveFit3, CurveFitOptions,
    CurveFitTolerance, Parameterisation, SurfaceFit, SurfaceFitOptions,
};
pub use certified_curve_distance::{distance_curve2_certified, distance_curve3_certified};
pub use certified_curve_intersection::{
    intersect_curve2_certified, CertifiedCurveIntersection2, CertifiedCurveIntersectionOptions,
    ClassifiedCurveContact2, CurveIntersectionDegeneracy, TransverseCurveIntersection2,
};
pub use certified_curve_projection::{project_curve2_certified, project_curve3_certified};
pub use certified_curve_surface_intersection::{
    intersect_curve_surface_certified, CertifiedCurveSurfaceIntersection3,
    CertifiedCurveSurfaceIntersectionOptions, CurveSurfaceParameterBox,
    TransverseCurveSurfaceIntersection3,
};
pub use certified_projection::{
    CertifiedProjectionOptions, CertifiedSurfaceProjection3, CertifiedSurfaceProjectionOptions,
    CurveDistanceCertificate2, CurveDistanceCertificate3, CurvePairParameterBox,
    CurveProjectionCertificate2, CurveProjectionCertificate3, ParameterInterval,
    SurfaceParameterBox, SurfaceProjectionCertificate3, SurfaceProjectionUnresolvedReason,
    MAX_CERTIFIED_SURFACE_PROJECTION_DEPTH, MAX_CERTIFIED_SURFACE_PROJECTION_WORK,
};
pub use certified_surface_arcs::{
    audit_coverage, certify_surface_arcs, CertifiedRegion, CertifiedSurfaceArcs3,
    CertifiedSurfaceArcsOptions, CoverageFault, RegionKind, MAX_AUDIT_DEPTH,
};
pub use certified_surface_inversion::{
    invert_periodic_surface_certified, invert_surface_certified, SurfaceInversionCertificate3,
    SurfaceInversionRefusal,
};
pub use certified_surface_projection::{
    project_periodic_surface_certified, project_surface_certified,
};
pub use certified_surface_surface_intersection::{
    intersect_surface_surface_certified, CertifiedSurfaceSurfaceIntersection3,
    CertifiedSurfaceSurfaceIntersectionOptions, SurfaceSurfaceParameterBox,
    SurfaceSurfaceTraceEndpoint3, TransverseSurfaceSurfaceTrace3,
};
pub use contour::{surface_contours, Viewer};
pub use curve_analysis::{analyze_curve2, analyze_curve3, CurveDifferential2, CurveDifferential3};
pub use curve_projection::{project_curve2, project_curve3};
pub use degree::{
    elevate_degree2, elevate_degree3, reduce_degree2, reduce_degree3, remove_knot2, remove_knot3,
    BoundedResult,
};
pub use exact_curve_intersection::{
    exact_curve_curve_intersection2, exact_curve_curve_intersection3,
    exact_curve_surface_intersection, ExactCurveHit, ExactCurveIntersection, ExactCurveParameter,
    ExactCurveRefusal, Isolated,
};
pub use exact_surface_intersection::{
    exact_surface_intersection, Derivation, ExactIntersectionCurve, ExactIntersectionRefusal,
};
pub use fair::{FairCurve, FairCurveSolution, Fairness};
pub use fill::{compatible_curves3, coons_surface, gordon_surface, loft_sections, Plate};
pub use fit::{interpolate_curve3, loft_surface};
pub use fitter::{fit_surface_scattered, CurveFitter, ScatteredFit};
pub use implicit_ops::{
    extract_stretch, implicit_view, section_curve_surface_intersection, trace_section_pcurves,
};
pub use implicit_section::{implicit_surface_intersection, section_field_of};
pub use intersection_curve::{
    construct_curve_surface_points, construct_surface_surface_curves,
    ConstructedCurveSurfacePoint3, ConstructedIntersectionCurve3, IntersectionCurveRefusal,
};
pub use pair_trace::spline_pair_intersection;
pub use periodic::{
    curve2_seam_continuity, curve3_seam_continuity, wrap_curve2_parameter, wrap_curve3_parameter,
    PeriodicCurve2, PeriodicCurve3, SeamContinuity,
};
pub use periodic_surface::PeriodicBSplineSurface;
pub use projection::{
    CurveProjection2, CurveProjection3, ProjectionOptions, ProjectionStatus, SurfaceProjection,
};
pub use rays::{NearestPoint, SurfaceHit, SurfaceRays};
pub use section_curves::{
    section_curve_curve_intersection2, section_curve_curve_intersection3, CurveCurveHit,
};
pub use surface_analysis::{analyze_surface, FundamentalForm, SurfaceDifferential};
pub use surface_ops::{
    elevate_surface_degree_u, elevate_surface_degree_v, iso_curve_at_u, iso_curve_at_v,
    reduce_surface_degree_u, reduce_surface_degree_v, remove_surface_knot_u, remove_surface_knot_v,
    BoundedSurface, SurfaceKnotRemoval,
};
pub use surface_projection::project_surface;
pub use surface_transform::{
    insert_surface_knot_u, insert_surface_knot_v, reverse_surface_u, reverse_surface_v,
};
pub use transform::{
    bezier_segments2, bezier_segments3, insert_knot2, insert_knot3, reverse2, reverse3, split2,
    split3,
};
