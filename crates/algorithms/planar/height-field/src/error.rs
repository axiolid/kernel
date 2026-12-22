//! What is refused, by name.

use axiolid_contracts::GeomError;
use axiolid_core::Point2;

/// Why an arrangement of height fields is refused. No partial result is
/// returned with any of them.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum HeightFieldError {
    /// No field was given.
    #[error("no height field was given")]
    NoField,
    /// A field's data is malformed.
    #[error("height field {field}: {reason}")]
    InvalidField {
        /// The field, by its position in the request.
        field: usize,
        /// What is wrong with it.
        reason: String,
    },
    /// A triangle has no area in the plan, so it gives no height there.
    #[error("height field {field}: triangle {triangle} is vertical")]
    Vertical {
        /// The field.
        field: usize,
        /// The triangle of its mesh.
        triangle: u32,
    },
    /// Two pieces of one field cover the same area, so it has two heights
    /// there and is no function of the plan.
    #[error("height field {field}: pieces {} and {} overlap in the plan", pieces[0], pieces[1])]
    NotAFunction {
        /// The field.
        field: usize,
        /// The two triangles or patches, ascending.
        pieces: [u32; 2],
    },
    /// The pieces of one field meet at different heights.
    #[error("height field {field}: a step of {step} at ({}, {})", at.x, at.y)]
    Discontinuous {
        /// The field.
        field: usize,
        /// Where, rounded.
        at: Point2,
        /// The height difference, rounded.
        step: f64,
    },
    /// A plane patch's region is not convex.
    #[error("height field {field}: the region of patch {patch} is not convex")]
    PatchNotConvex {
        /// The field.
        field: usize,
        /// The patch.
        patch: usize,
    },
    /// The domain is not a simple region.
    #[error("the domain is invalid: {reason}")]
    InvalidDomain {
        /// What is wrong with it.
        reason: String,
    },
    /// No field has a height in a part of the domain.
    #[error("no height field covers the domain beside ({}, {})", at.x, at.y)]
    Uncovered {
        /// A point on the boundary of the uncovered part, rounded.
        at: Point2,
    },
    /// A field asked for by its position does not exist, or one was asked to
    /// be below itself.
    #[error("there is no pair of height fields {lower} and {upper}")]
    NoSuchPair {
        /// The field asked for as the lower one.
        lower: usize,
        /// The field asked for as the upper one.
        upper: usize,
    },
    /// A budget, cancellation, or a state the exact arithmetic cannot decide.
    #[error(transparent)]
    Geometry(#[from] GeomError),
}
