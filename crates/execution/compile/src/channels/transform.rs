//! `Instance`: move the triangles, keep every value.

use axiolid_core::{Scalar, Transform3};
use axiolid_mesh::{NormalAttribute, TriMesh};

use super::Built;
use crate::deviation::Deviation;

/// Apply `transform` to a built mesh.
///
/// Positions take the point transform. Normals take the inverse transpose of
/// its linear part, renormalised: the point transform itself would skew them
/// under non-uniform scale. Attribute VALUES are untouched -- they are
/// texture coordinates, labels, measurements, not geometry -- and so are
/// their fates.
///
/// A mirroring transform reverses winding, so each triangle's corners 1 and
/// 2 are swapped to keep the result outward. Everything addressed per corner
/// (corner-indexed channels and normals) is swapped with them, or corner 1
/// would read corner 2's value.
///
/// `rounding` bounds how far the point transform rounded any position
/// ([`crate::deviation::placement_rounding`] of the source's positions,
/// #295); every deviation bound grows by it.
pub(crate) fn transform(built: &Built, transform: Transform3, rounding: Scalar) -> Built {
    Built {
        operands: built
            .operands
            .as_ref()
            .map(|operands| std::sync::Arc::new(operands.transformed(transform))),
        ..moved(
            built,
            transform,
            built.deviation.transformed(transform, rounding),
        )
    }
}

/// `source`'s positions and triangles moved by `transform`, outward as they
/// were.
pub(crate) fn moved_mesh(source: &TriMesh, transform: Transform3) -> TriMesh {
    let positions = source
        .positions
        .iter()
        .map(|&p| transform.transform_point3(p))
        .collect();
    let mut mesh = TriMesh::new(positions, source.indices.clone());
    if transform.matrix3.determinant() < 0.0 {
        swap_corners(&mut mesh.indices);
    }
    mesh
}

/// [`transform`] for a node placed at a station whose frame lies within
/// `frame` of the exact one over the whole source (#405): every bound
/// grows by it on top of the `rounding`, and it is named under
/// [`crate::deviation::DeviationPath::StationPlacement`]
/// ([`crate::deviation::Deviation::transformed_within`]).
pub(crate) fn transform_within(
    built: &Built,
    transform: Transform3,
    rounding: Scalar,
    frame: Scalar,
) -> Built {
    moved(
        built,
        transform,
        built
            .deviation
            .transformed_within(transform, rounding, frame),
    )
}

/// `built`'s mesh moved by `transform`, with `deviation` its report.
fn moved(built: &Built, transform: Transform3, deviation: Deviation) -> Built {
    let source = &built.mesh;
    let mut mesh = moved_mesh(source, transform);
    mesh.attributes = source.attributes.clone();

    if let Some(normals) = &source.normals {
        let inverse_transpose = transform.matrix3.inverse().transpose();
        mesh.normals = Some(NormalAttribute {
            values: normals
                .values
                .iter()
                .map(|&n| (inverse_transpose * n).normalize_or_zero())
                .collect(),
            indices: normals.indices.clone(),
        });
    }

    if transform.matrix3.determinant() < 0.0 {
        for channel in &mut mesh.attributes {
            if let Some(corners) = channel.corner_indices.as_mut() {
                swap_corners(corners);
            }
        }
        if let Some(indices) = mesh.normals.as_mut().and_then(|n| n.indices.as_mut()) {
            swap_corners(indices);
        }
    }

    Built {
        mesh,
        fates: built.fates.clone(),
        closure: built.closure,
        deviation,
        local: None,
        pending_skin: None,
        pending_flush: false,
        operands: None,
    }
}

/// Swap corners 1 and 2 of every triangle in a per-corner buffer.
fn swap_corners(buffer: &mut [u32]) {
    for triangle in buffer.as_chunks_mut::<3>().0 {
        triangle.swap(1, 2);
    }
}
