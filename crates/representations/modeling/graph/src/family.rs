//! What kind of thing a node is, by name.
//!
//! A [`GeometryNode`] and the relations and operations in it are
//! `#[non_exhaustive]`, so a consumer's match has an arm for what it does not
//! know. A [`NodeFamily`] tells it which: every variant here and in
//! [`CurveRelation`], [`SurfaceRelation`] and [`SolidOperation`] has one, with a
//! name for a report. [`NodeFamily::ALL`] lists them, so a consumer can test that
//! it handles or refuses each one, and see a new one the day it is added.

use core::fmt;

use crate::curve_relation::CurveRelation;
use crate::node::GeometryNode;
use crate::solid_operation::SolidOperation;
use crate::surface_relation::SurfaceRelation;

macro_rules! families {
    ($($(#[$doc:meta])* $family:ident => $name:literal,)*) => {
        /// The family of a node: a [`GeometryNode`] variant, or of a relation or a
        /// solid operation the variant of that.
        #[non_exhaustive]
        #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub enum NodeFamily {
            $($(#[$doc])* $family,)*
        }

        impl NodeFamily {
            /// Every family.
            pub const ALL: &'static [Self] = &[$(Self::$family,)*];

            /// Its name, distinct from every other's: a noun without an article.
            #[must_use]
            pub const fn name(self) -> &'static str {
                match self {
                    $(Self::$family => $name,)*
                }
            }
        }
    };
}

families! {
    /// [`GeometryNode::Point2`].
    Point2 => "2D point",
    /// [`GeometryNode::Point3`].
    Point3 => "3D point",
    /// [`GeometryNode::Vector2`].
    Vector2 => "2D vector",
    /// [`GeometryNode::Vector3`].
    Vector3 => "3D vector",
    /// [`GeometryNode::Frame2`].
    Frame2 => "2D frame",
    /// [`GeometryNode::Frame3`].
    Frame3 => "3D frame",
    /// [`GeometryNode::Transform`].
    Transform => "transform",
    /// [`GeometryNode::PointList2`].
    PointList2 => "2D point list",
    /// [`GeometryNode::PointList3`].
    PointList3 => "3D point list",
    /// [`GeometryNode::Curve2`].
    Curve2 => "2D curve",
    /// [`GeometryNode::Curve3`].
    Curve3 => "3D curve",
    /// [`CurveRelation::Composite`].
    CompositeCurve => "composite curve",
    /// [`CurveRelation::Trimmed`].
    TrimmedCurve => "trimmed curve",
    /// [`CurveRelation::Offset`].
    OffsetCurve => "offset curve",
    /// [`CurveRelation::SurfaceCurve`].
    SurfaceCurve => "surface curve",
    /// [`CurveRelation::ParameterCurve`].
    ParameterCurve => "parameter curve",
    /// [`CurveRelation::OffsetByStations`].
    CurveOffsetByStations => "curve offset by stations",
    /// [`CurveRelation::OffsetsAtStations`].
    CurveOffsetsAtStations => "curve with offsets at stations",
    /// [`GeometryNode::PointOnCurve`].
    PointOnCurve => "point on curve",
    /// [`GeometryNode::Surface`].
    Surface => "surface",
    /// [`SurfaceRelation::CurveBounded`].
    CurveBoundedSurface => "curve-bounded surface",
    /// [`SurfaceRelation::RectangularTrimmed`].
    RectangularTrimmedSurface => "rectangular trimmed surface",
    /// [`SurfaceRelation::Offset`].
    OffsetSurface => "offset surface",
    /// [`SurfaceRelation::LinearExtrusion`].
    SurfaceOfLinearExtrusion => "surface of linear extrusion",
    /// [`SurfaceRelation::Revolution`].
    SurfaceOfRevolution => "surface of revolution",
    /// [`SurfaceRelation::SectionedSurface`].
    SectionedSurface => "sectioned surface",
    /// [`SurfaceRelation::OpenSectionsAtStations`].
    OpenSectionsAtStations => "surface with open sections at stations",
    /// [`SurfaceRelation::Ruled`].
    RuledSurface => "ruled surface",
    /// [`GeometryNode::PointOnSurface`].
    PointOnSurface => "point on surface",
    /// [`GeometryNode::Profile`].
    Profile => "profile",
    /// [`GeometryNode::OpenProfile`].
    OpenProfile => "open profile",
    /// [`GeometryNode::Primitive`].
    Primitive => "primitive",
    /// [`GeometryNode::HalfSpace`].
    HalfSpace => "half-space",
    /// [`SolidOperation::Extrusion`].
    Extrusion => "extrusion",
    /// [`SolidOperation::TaperedExtrusion`].
    TaperedExtrusion => "tapered extrusion",
    /// [`SolidOperation::Revolution`].
    Revolution => "revolution",
    /// [`SolidOperation::TaperedRevolution`].
    TaperedRevolution => "tapered revolution",
    /// [`SolidOperation::SweptDisk`].
    SweptDisk => "swept disk",
    /// [`SolidOperation::FixedReferenceSweep`].
    FixedReferenceSweep => "fixed-reference sweep",
    /// [`SolidOperation::SurfaceCurveSweep`].
    SurfaceCurveSweep => "surface-curve sweep",
    /// [`SolidOperation::SectionedSpine`].
    SectionedSpine => "sectioned spine",
    /// [`SolidOperation::Boolean`].
    Boolean => "boolean",
    /// [`SolidOperation::BoundedHalfSpace`].
    BoundedHalfSpace => "bounded half-space",
    /// [`SolidOperation::StationedSpine`].
    StationedSpine => "station-placed spine",
    /// [`SolidOperation::SectionsAtStations`].
    SectionsAtStations => "spine with sections at stations",
    /// [`SolidOperation::BoundedHalfSpaceAlongZ`].
    BoundedHalfSpaceAlongZ => "bounded half-space along z",
    /// [`GeometryNode::BRep`].
    BRep => "B-rep",
    /// [`GeometryNode::PolygonMesh`].
    PolygonMesh => "polygon mesh",
    /// [`GeometryNode::TriMesh`].
    TriMesh => "triangle mesh",
    /// [`GeometryNode::BoundingBox`].
    BoundingBox => "bounding box",
    /// [`GeometryNode::Instance`].
    Instance => "instance",
    /// [`GeometryNode::Collection`].
    Collection => "collection",
    /// [`GeometryNode::CurveStation`].
    CurveStation => "curve station",
    /// [`GeometryNode::OrientedCurveStation`].
    OrientedCurveStation => "oriented curve station",
    /// [`GeometryNode::InstanceAtStation`].
    InstanceAtStation => "instance at a station",
}

impl fmt::Display for NodeFamily {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

// These matches have no arm for the rest: a new variant does not compile until
// it has a family.

impl GeometryNode {
    /// The node's family.
    #[must_use]
    pub const fn family(&self) -> NodeFamily {
        match self {
            Self::Point2(_) => NodeFamily::Point2,
            Self::Point3(_) => NodeFamily::Point3,
            Self::Vector2(_) => NodeFamily::Vector2,
            Self::Vector3(_) => NodeFamily::Vector3,
            Self::Frame2(_) => NodeFamily::Frame2,
            Self::Frame3(_) => NodeFamily::Frame3,
            Self::Transform(_) => NodeFamily::Transform,
            Self::PointList2(_) => NodeFamily::PointList2,
            Self::PointList3(_) => NodeFamily::PointList3,
            Self::Curve2(_) => NodeFamily::Curve2,
            Self::Curve3(_) => NodeFamily::Curve3,
            Self::CurveRelation(relation) => relation.family(),
            Self::PointOnCurve(_) => NodeFamily::PointOnCurve,
            Self::Surface(_) => NodeFamily::Surface,
            Self::SurfaceRelation(relation) => relation.family(),
            Self::PointOnSurface(_) => NodeFamily::PointOnSurface,
            Self::Profile(_) => NodeFamily::Profile,
            Self::OpenProfile(_) => NodeFamily::OpenProfile,
            Self::Primitive(_) => NodeFamily::Primitive,
            Self::HalfSpace(_) => NodeFamily::HalfSpace,
            Self::SolidOperation(operation) => operation.family(),
            Self::BRep(_) => NodeFamily::BRep,
            Self::PolygonMesh(_) => NodeFamily::PolygonMesh,
            Self::TriMesh(_) => NodeFamily::TriMesh,
            Self::BoundingBox(_) => NodeFamily::BoundingBox,
            Self::Instance(_) => NodeFamily::Instance,
            Self::Collection(_) => NodeFamily::Collection,
            Self::CurveStation(_) => NodeFamily::CurveStation,
            Self::OrientedCurveStation(_) => NodeFamily::OrientedCurveStation,
            Self::InstanceAtStation(_) => NodeFamily::InstanceAtStation,
        }
    }
}

impl CurveRelation {
    /// The relation's family.
    #[must_use]
    pub const fn family(&self) -> NodeFamily {
        match self {
            Self::Composite { .. } => NodeFamily::CompositeCurve,
            Self::Trimmed { .. } => NodeFamily::TrimmedCurve,
            Self::Offset { .. } => NodeFamily::OffsetCurve,
            Self::SurfaceCurve { .. } => NodeFamily::SurfaceCurve,
            Self::ParameterCurve { .. } => NodeFamily::ParameterCurve,
            Self::OffsetByStations { .. } => NodeFamily::CurveOffsetByStations,
            Self::OffsetsAtStations { .. } => NodeFamily::CurveOffsetsAtStations,
        }
    }
}

impl SurfaceRelation {
    /// The relation's family.
    #[must_use]
    pub const fn family(&self) -> NodeFamily {
        match self {
            Self::CurveBounded { .. } => NodeFamily::CurveBoundedSurface,
            Self::RectangularTrimmed { .. } => NodeFamily::RectangularTrimmedSurface,
            Self::Offset { .. } => NodeFamily::OffsetSurface,
            Self::LinearExtrusion { .. } => NodeFamily::SurfaceOfLinearExtrusion,
            Self::Revolution { .. } => NodeFamily::SurfaceOfRevolution,
            Self::SectionedSurface { .. } => NodeFamily::SectionedSurface,
            Self::OpenSectionsAtStations { .. } => NodeFamily::OpenSectionsAtStations,
            Self::Ruled { .. } => NodeFamily::RuledSurface,
        }
    }
}

impl SolidOperation {
    /// The operation's family.
    #[must_use]
    pub const fn family(&self) -> NodeFamily {
        match self {
            Self::Extrusion { .. } => NodeFamily::Extrusion,
            Self::TaperedExtrusion { .. } => NodeFamily::TaperedExtrusion,
            Self::Revolution { .. } => NodeFamily::Revolution,
            Self::TaperedRevolution { .. } => NodeFamily::TaperedRevolution,
            Self::SweptDisk { .. } => NodeFamily::SweptDisk,
            Self::FixedReferenceSweep { .. } => NodeFamily::FixedReferenceSweep,
            Self::SurfaceCurveSweep { .. } => NodeFamily::SurfaceCurveSweep,
            Self::SectionedSpine { .. } => NodeFamily::SectionedSpine,
            Self::Boolean { .. } => NodeFamily::Boolean,
            Self::BoundedHalfSpace { .. } => NodeFamily::BoundedHalfSpace,
            Self::StationedSpine { .. } => NodeFamily::StationedSpine,
            Self::SectionsAtStations { .. } => NodeFamily::SectionsAtStations,
            Self::BoundedHalfSpaceAlongZ { .. } => NodeFamily::BoundedHalfSpaceAlongZ,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    #[test]
    fn every_family_has_a_name_of_its_own() {
        let names: BTreeSet<&str> = NodeFamily::ALL.iter().map(|f| f.name()).collect();
        assert_eq!(names.len(), NodeFamily::ALL.len());
        assert!(names.iter().all(|name| !name.trim().is_empty()));
        assert_eq!(NodeFamily::SweptDisk.to_string(), "swept disk");
    }
}
