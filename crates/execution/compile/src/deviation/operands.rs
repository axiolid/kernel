//! How far from its operands' surfaces a boolean's mesh and the exact boolean
//! can disagree about a point (#513).
//!
//! # The bound
//!
//! For bodies `A`, `B` and their meshes `A'`, `B'`, and any operator,
//!
//! `(A op B) xor (A' op B')  is within  (A xor A') or (B xor B')`:
//!
//! a point on the same side of both operands in both readings is on the same side
//! of the result. By the same step a boolean of booleans is bounded by its
//! leaves, the operands that are no booleans themselves.
//!
//! *Each leaf.* Its mesh is its exact boundary moved by at most `d`, continuously
//! and each point on a straight way ([`super`], "Both directions": the pairing
//! of equal parameters, or of a curve with its chord). A point that changes
//! sides is passed on the way, so it lies within `d` of the exact boundary. A
//! path whose bound is one-sided only has no such pairing and no `d` here; nor
//! has a sheet or a mesh that does not close, which has no inside.
//!
//! *The mesh boolean.* That the mesh is `A' op B'` is shown and not taken from
//! the provider: [`axiolid_inspect::boolean_agreement`] compares it with the
//! operands' meshes, everywhere but within some `e` of their triangles. This
//! covers whatever the cut did to the operands on the way: a snap, the exact
//! referee's own tessellation, the frame it was cut in, a skin read away. A
//! triangle of `A'` lies within `d` of the exact boundary, so the whole is within
//! `d + e` of the leaves' exact boundaries, `d` the largest of theirs.
//!
//! Nothing here looks at the exact result, so the bound also stands where the
//! exact compiler refuses the boolean or its result has a face without a
//! closed-form foot (#514). It is to the boolean of the operands as given.
//!
//! # What it does not say
//!
//! It is no distance between surfaces: a point near an operand's surface may be
//! far from the result's (an opening the mesh left closed by a sheet thinner than
//! `e` would be admitted). It bounds volumes, by the operands' area times it, and
//! what is inside a region that keeps clear of the operands' surfaces.
//!
//! # `None`
//!
//! Where a leaf has no `d`; for a clip by a bounded half-space, whose stand-in
//! mesh is cut to the subject and is not the operand; for a boolean placed at a
//! station by an inexact frame, whose error is known over its result and not over
//! its operands; and where the comparison finds a difference or reaches no
//! verdict.

use std::sync::Arc;

use axiolid_core::{BooleanOperator, Point3, Scalar, Transform3, Vec3};
use axiolid_inspect::{boolean_agreement, BooleanOperand};
use axiolid_mesh::TriMesh;
use axiolid_mesh_compile_contract::MeshClosure;

use super::{grown, placement_rounding, stretch};
use crate::channels::{moved_mesh, Built};

/// The reaches the mesh is compared at, in chord budgets: first well under the
/// operands' own deviation, for a result cut from their meshes; then what a
/// result tessellated anew may lie from them, each within a budget of the exact
/// surface.
const REACHES: [Scalar; 2] = [1.0 / 32.0, 2.0];

/// The rounding of a placed plane's normal, in machine epsilons of the mesh's
/// largest coordinate: a unit normal is off by a few of them in each component,
/// and a point of the mesh is within `2 sqrt(3)` of that coordinate of the
/// plane's point where the plane cuts the mesh.
const PLANE_EPSILONS: Scalar = 64.0;

/// What a boolean's mesh was cut from, down to the operands that are no booleans.
#[derive(Debug, Clone)]
pub(crate) enum Operands {
    /// A closed mesh, and how far the exact body and it can disagree from the
    /// exact body's boundary.
    Solid(TriMesh, Option<Scalar>),
    /// The side of a plane its normal points away from, and how far rounding
    /// moved the plane's point.
    HalfSpace(Point3, Vec3, Scalar),
    /// A boolean.
    Boolean(BooleanOperator, Arc<Self>, Arc<Self>),
    /// An operand with no mesh of its own.
    Unknown,
}

impl Operands {
    /// `built` as an operand: what it was cut from, or itself.
    pub(crate) fn of(built: &Built) -> Arc<Self> {
        if let Some(operands) = &built.operands {
            return Arc::clone(operands);
        }
        Arc::new(if built.closure == MeshClosure::Solid {
            Self::Solid(
                TriMesh::new(built.mesh.positions.clone(), built.mesh.indices.clone()),
                built.deviation.disagreement(),
            )
        } else {
            Self::Unknown
        })
    }

    /// The region a clip keeps to or takes away: an unbounded half-space, or an
    /// intersection of some.
    pub(crate) fn region(planes: impl IntoIterator<Item = Option<(Point3, Vec3)>>) -> Arc<Self> {
        planes
            .into_iter()
            .map(|plane| {
                Arc::new(plane.map_or(Self::Unknown, |(point, outward)| {
                    Self::HalfSpace(point, outward, 0.0)
                }))
            })
            .reduce(|a, b| Arc::new(Self::Boolean(BooleanOperator::Intersection, a, b)))
            .unwrap_or_else(|| Arc::new(Self::Unknown))
    }

    /// The operands placed by `transform`: each leaf's bound grows by its stretch
    /// and by the rounding of the leaf's own coordinates.
    pub(crate) fn transformed(&self, transform: Transform3) -> Self {
        let placed = |bound: Scalar, positions: &[Point3]| {
            grown(
                bound,
                stretch(transform),
                placement_rounding(positions, transform),
            )
        };
        match self {
            Self::Solid(mesh, bound) => Self::Solid(
                moved_mesh(mesh, transform),
                bound.map(|bound| placed(bound, &mesh.positions)),
            ),
            Self::HalfSpace(point, outward, moved) => Self::HalfSpace(
                transform.transform_point3(*point),
                transform.matrix3.inverse().transpose() * *outward,
                placed(*moved, &[*point]),
            ),
            Self::Boolean(operator, left, right) => Self::Boolean(
                *operator,
                Arc::new(left.transformed(transform)),
                Arc::new(right.transformed(transform)),
            ),
            Self::Unknown => Self::Unknown,
        }
    }

    /// The operand as the comparison reads it, and the largest bound of its
    /// leaves; `None` where a leaf has none.
    fn read(&self) -> Option<(BooleanOperand<'_>, Scalar)> {
        match self {
            Self::Solid(mesh, bound) => Some((BooleanOperand::Solid(mesh), (*bound)?)),
            Self::HalfSpace(point, outward, moved) => Some((
                BooleanOperand::HalfSpace {
                    point: *point,
                    outward: *outward,
                },
                *moved,
            )),
            Self::Boolean(operator, left, right) => {
                let ((left, a), (right, b)) = (left.read()?, right.read()?);
                Some((
                    BooleanOperand::Boolean {
                        operator: *operator,
                        left: Box::new(left),
                        right: Box::new(right),
                    },
                    a.max(b),
                ))
            }
            Self::Unknown => None,
        }
    }

    /// How far from the leaves' exact boundaries `mesh` and the exact boolean can
    /// disagree about a point (the module's "The bound").
    pub(crate) fn disagreement(&self, mesh: &TriMesh, budget: Scalar) -> Option<Scalar> {
        let (operands, bound) = self.read()?;
        // A plane's normal is rounded too: over the mesh, by this much.
        let largest = mesh
            .positions
            .iter()
            .fold(0.0, |m: Scalar, p| m.max(p.abs().max_element()));
        let bound = bound + PLANE_EPSILONS * Scalar::EPSILON * largest;
        REACHES.into_iter().find_map(|reach| {
            let near = boolean_agreement(mesh, &operands, reach * budget).ok()?;
            Some((bound + near).next_up())
        })
    }
}
