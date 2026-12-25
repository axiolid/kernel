//! Runs of sections that meet themselves far away (#407).
//!
//! The [fold check](super::bound) is local: it says that each section plane
//! moves on past the section before it. A run that goes round a circle more
//! than once, or whose later leg crosses an earlier one, passes it and is no
//! solid, or no sheet, all the same.
//!
//! That is decided on the mesh, exactly: two of its triangles that belong to
//! no neighbouring rows of sections and still meet, by the signs of
//! `axiolid_heal::self_intersections`. The mesh stands within its chord error
//! of the run, so legs closer to each other than that may be refused although
//! the run itself just passes: their mesh would be no solid.
//!
//! A run that ends where it starts is not refused: it closes a ring, its two
//! caps back to back in one plane but for rounding. The exact compiler needs no
//! such check: its runs are straight or go at most once round a circle.

use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::Scalar;
use axiolid_mesh::TriMesh;

/// Refuses a mesh of rows of `per_row` vertices, one row for each of
/// `distances`, two parts of which that do not follow each other meet.
///
/// # Errors
///
/// The meeting, as invalid input, by the distances of the two parts.
pub(super) fn refuse_meeting(
    mesh: &TriMesh,
    per_row: usize,
    distances: &[Scalar],
) -> GeomResult<()> {
    // The rows a triangle spans: one for a cap, two for a wall.
    let rows = |triangle: u32| {
        let at = 3 * triangle as usize;
        let corners = mesh.indices[at..at + 3].iter();
        let rows = corners.map(|&v| v as usize / per_row);
        rows.fold((usize::MAX, 0), |(lo, hi), r| (lo.min(r), hi.max(r)))
    };
    for pair in axiolid_heal::self_intersections(mesh) {
        let (a, b) = (rows(pair.first), rows(pair.second));
        let (a, b) = if a <= b { (a, b) } else { (b, a) };
        // Rows that follow each other are the fold check's.
        if b.0 <= a.1 + 1 {
            continue;
        }
        return Err(GeomError::InvalidInput(format!(
            "station-placed sections meet themselves: the run between distances {} and {} meets itself between {} and {}, or \
             comes closer than its chord error; a touch is refused alike",
            distances[a.0], distances[a.1], distances[b.0], distances[b.1],
        )));
    }
    Ok(())
}
