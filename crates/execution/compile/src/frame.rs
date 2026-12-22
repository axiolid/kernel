//! The frame two placed operands share (#356).
//!
//! Each `Instance` is placed on its own: every vertex of a source is rounded
//! by the `f64` transform. Two faces that lie on one plane in exact
//! arithmetic (a column's and its corbel's under one turned placement) are
//! therefore a rounding residue apart once placed, and the snap, which lands
//! only on axis-aligned planes, cannot close them (ADR 0096). Operands
//! placed by the same linear part are axis-aligned alike in their own
//! frame, where the faces are exactly coplanar, or a residue apart that the
//! snap closes. These helpers decide when two transforms share a frame and
//! where the tool then lies in it; the boolean itself is cut by
//! `ReferenceMeshCompiler::boolean_in_shared_frame`.
//!
//! Any other tool is placed in its subject's frame too (#458, #504,
//! [`tool_in_subject`]): an opening turned across its wall, a hole run through
//! a beam's web. Its own coordinates round there as they would in the world,
//! and no more: the difference between the two is reported with the
//! placement's rounding ([`moved`]). In the frame the subject's faces are
//! axis-aligned, so the snap can land the tool's on them, and the distance
//! from the origin no longer decides whether a contact is one. Linear parts
//! that differ from one another by rounding alone (a rotation composed another
//! way) are one turn, and the tool's is read as the subject's.
//!
//! The world cut decides what the frame cannot: where the frame cut is
//! refused, leaves a skin within rounding, or leaves faces of differently
//! turned operands that nearly share a plane, and where the operands' instance
//! chains compose to linear parts that differ in a bit beneath equal outer
//! frames. The exact compiler referees that one ([`crate::referee`], #391).
//!
//! A half-space clip (#400) is a constructed stand-in with no coordinates of
//! its own: [`relative`] places it in its subject's frame and it is rebuilt
//! there. A
//! region, an intersection of half-spaces (#326), is placed leaf by leaf: each
//! leaf's chain is relative to the subject's frame, and the region is cut in
//! it unless one of them has no finite form there.

use axiolid_core::{Point3, Transform3, Vec3};

/// Whether two transforms have the same linear part, bit for bit (`-0.0`
/// read as `0.0`), finite, invertible and a similarity: orthogonal columns
/// of one length, to `32 f64::EPSILON` of it. Under a stretch that differs
/// by direction the local tolerance, shrunk by the largest stretch, reads
/// too small along the others, so such a frame is left to the world cut; a
/// doubtful part is read as no similarity.
pub(crate) fn shared_linear(a: Transform3, b: Transform3) -> bool {
    similarity(a) && a.matrix3.to_cols_array() == b.matrix3.to_cols_array()
}

/// Whether `t` is finite, invertible and a similarity ([`shared_linear`]
/// states the tolerance); a doubtful part is read as no similarity.
pub(crate) fn similarity(t: Transform3) -> bool {
    let columns = t.matrix3.to_cols_array();
    let determinant = t.matrix3.determinant();
    columns.iter().all(|v| v.is_finite())
        && determinant.is_finite()
        && determinant != 0.0
        && is_similarity(t)
}

fn is_similarity(transform: Transform3) -> bool {
    let m = transform.matrix3;
    let (x, y, z) = (m.x_axis, m.y_axis, m.z_axis);
    let (sx, sy, sz) = (x.length(), y.length(), z.length());
    let tolerance = 32.0 * f64::EPSILON;
    let longest = sx.max(sy).max(sz);
    if ![sx, sy, sz, longest].iter().all(|v| v.is_finite()) {
        return false;
    }
    let equal = (sx - sy).abs().max((sx - sz).abs()) <= tolerance * longest;
    let orthogonal = x.dot(y).abs() <= tolerance * sx * sy
        && x.dot(z).abs() <= tolerance * sx * sz
        && y.dot(z).abs() <= tolerance * sy * sz;
    equal && orthogonal
}

/// The tool's offset in the subject's frame: `subject.matrix3^-1 *
/// (tool.translation - subject.translation)`; `Vec3::ZERO` exactly when the
/// translations are equal bit for bit; `None` when not finite.
pub(crate) fn relative_offset(subject: Transform3, tool: Transform3) -> Option<Vec3> {
    let same = subject
        .translation
        .to_array()
        .iter()
        .zip(tool.translation.to_array())
        .all(|(a, b)| *a == b);
    if same {
        return Some(Vec3::ZERO);
    }
    let offset = subject.matrix3.inverse() * (tool.translation - subject.translation);
    offset.is_finite().then_some(offset)
}

/// Where `tool` lies in the frame of `subject` (#400): the exact
/// translation [`relative_offset`] when the linear parts are bit-equal
/// ([`shared_linear`]), else `subject^-1 * tool`, rounded. `None` when
/// the subject is no similarity or the result is not finite.
pub(crate) fn relative(subject: Transform3, tool: Transform3) -> Option<Transform3> {
    if !similarity(subject) {
        return None;
    }
    if shared_linear(subject, tool) {
        let offset = relative_offset(subject, tool)?;
        return Some(Transform3::from_translation(offset));
    }
    let relative = subject.inverse() * tool;
    (relative
        .matrix3
        .to_cols_array()
        .iter()
        .all(|v| v.is_finite())
        && relative.translation.is_finite())
    .then_some(relative)
}

/// How far a linear part may be from the identity and be the rounding of one
/// turn composed two ways, not an authored turn: each coefficient of a product
/// of three rotations is within a few units of the last place.
const SAME_TURN: f64 = 16.0 * f64::EPSILON;

/// Where any tool lies in the frame of its subject (#458, #504): [`relative`],
/// with a linear part that differs from the identity by rounding alone read as
/// the identity. Two placements composed differently from one turn then leave
/// the tool's faces parallel to the subject's, exactly.
pub(crate) fn tool_in_subject(subject: Transform3, tool: Transform3) -> Option<Transform3> {
    let relative = relative(subject, tool)?;
    if !similarity(relative) {
        return None;
    }
    let same = relative
        .matrix3
        .to_cols_array()
        .iter()
        .zip(Transform3::IDENTITY.matrix3.to_cols_array())
        .all(|(a, b)| (a - b).abs() <= SAME_TURN);
    Some(if same {
        Transform3::from_translation(relative.translation)
    } else {
        relative
    })
}

/// The farthest a point of `positions` lands from where `tool` places it when
/// it is placed by `relative` and then `subject`.
pub(crate) fn moved(
    positions: &[Point3],
    subject: Transform3,
    relative: Transform3,
    tool: Transform3,
) -> f64 {
    positions
        .iter()
        .map(|p| {
            let through = subject.transform_point3(relative.transform_point3(*p));
            through.distance(tool.transform_point3(*p))
        })
        .fold(0.0, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn turn(angle: f64, at: Vec3) -> Transform3 {
        Transform3::from_translation(at) * Transform3::from_rotation_z(angle)
    }

    #[test]
    fn bitwise_equal_linear_parts_are_shared() {
        let a = turn(0.3, Vec3::new(1.0, 2.0, 3.0));
        let b = turn(0.3, Vec3::new(-5.0, 0.0, 7.0));
        assert!(shared_linear(a, b));
        assert!(shared_linear(a, a));
    }

    #[test]
    fn a_negative_zero_is_shared() {
        let a = Transform3::from_scale(Vec3::new(1.0, 1.0, 1.0));
        let mut b = a;
        b.matrix3.x_axis.y = -0.0;
        assert!(shared_linear(a, b));
    }

    #[test]
    fn a_rotation_composed_another_way_is_not_shared() {
        let a = Transform3::from_rotation_z(0.3);
        let b = Transform3::from_rotation_z(0.15) * Transform3::from_rotation_z(0.15);
        assert_ne!(a.matrix3, b.matrix3, "the test needs different bits");
        assert!(!shared_linear(a, b));
    }

    #[test]
    fn a_singular_linear_part_is_not_shared() {
        let flat = Transform3::from_scale(Vec3::new(1.0, 1.0, 0.0));
        assert!(!shared_linear(flat, flat));
        let mut nan = Transform3::IDENTITY;
        nan.matrix3.x_axis.x = f64::NAN;
        assert!(!shared_linear(nan, nan));
    }

    #[test]
    fn a_stretch_that_differs_by_direction_is_not_shared() {
        let stretched = Transform3::from_scale(Vec3::new(1.0, 1.0, 1000.0));
        assert!(!shared_linear(stretched, stretched));
        let sheared = Transform3::from_mat3(axiolid_core::Mat3::from_cols(
            Vec3::X,
            Vec3::new(0.5, 1.0, 0.0),
            Vec3::Z,
        ));
        assert!(!shared_linear(sheared, sheared));
        let uniform =
            Transform3::from_scale(Vec3::splat(1000.0)) * Transform3::from_rotation_z(0.3);
        assert!(shared_linear(uniform, uniform));
    }

    #[test]
    fn equal_translations_give_a_zero_offset_exactly() {
        let t = turn(0.7, Vec3::new(6.0e5, 5.6e6, 204.3));
        assert_eq!(relative_offset(t, t), Some(Vec3::ZERO));
    }

    #[test]
    fn the_offset_is_in_the_subjects_frame() {
        let site = Vec3::new(6.0e5, 5.6e6, 204.3);
        let tl = turn(0.7, site);
        let tr = Transform3 {
            matrix3: tl.matrix3,
            translation: tl.translation + tl.matrix3 * Vec3::new(0.0, 0.0, 3.5),
        };
        let d = relative_offset(tl, tr).expect("finite");
        assert!((d - Vec3::new(0.0, 0.0, 3.5)).abs().max_element() < 1e-9);
        let p = Vec3::new(0.25, -0.5, 1.0);
        let by_subject = tl.transform_point3(p + d);
        let by_tool = tr.transform_point3(p);
        assert!(
            (by_subject - by_tool).abs().max_element() < 1e-15 * site.abs().max_element(),
            "{by_subject:?} {by_tool:?}"
        );
    }

    #[test]
    fn a_shared_linear_part_gives_the_exact_translation() {
        let site = Vec3::new(6.0e5, 5.6e6, 204.3);
        let subject = turn(0.7, site);
        assert_eq!(
            relative(subject, subject),
            Some(Transform3::from_translation(Vec3::ZERO))
        );
        let tool = Transform3 {
            matrix3: subject.matrix3,
            translation: subject.translation + subject.matrix3 * Vec3::new(0.5, 0.0, 0.0),
        };
        let by = relative(subject, tool).expect("finite");
        assert_eq!(by.matrix3, Transform3::IDENTITY.matrix3);
        assert_eq!(by.translation, relative_offset(subject, tool).unwrap());
        assert!(
            (by.translation - Vec3::new(0.5, 0.0, 0.0))
                .abs()
                .max_element()
                < 1e-9
        );
    }

    #[test]
    fn a_different_linear_part_is_the_inverse_composed() {
        let subject = turn(0.7, Vec3::new(3.0, -2.0, 1.0));
        let tool = Transform3::from_translation(Vec3::new(1.0, 2.0, 3.0));
        let by = relative(subject, tool).expect("finite");
        let p = Vec3::new(0.25, -0.5, 1.0);
        let in_world = tool.transform_point3(p);
        let through = subject.transform_point3(by.transform_point3(p));
        assert!((in_world - through).abs().max_element() < 1e-14);
    }

    /// One turn composed two ways is one turn, a real turn stays, and a point
    /// lands where the tool's own transform puts it but for rounding.
    #[test]
    fn a_tool_turned_with_its_subject_keeps_its_translation_alone() {
        let site = Vec3::new(3.6e5, 5.8e6, 120.0);
        let half = Transform3::from_rotation_z(0.15);
        let subject = turn(0.3, site);
        let tool = Transform3::from_translation(site)
            * half
            * half
            * Transform3::from_translation(Vec3::new(1.0, 2.0, 3.0));
        assert!(!shared_linear(subject, tool));
        let by = tool_in_subject(subject, tool).expect("finite");
        assert_eq!(by.matrix3, Transform3::IDENTITY.matrix3);
        assert!((by.translation - Vec3::new(1.0, 2.0, 3.0)).length() < 1e-8);
        let corners = [Vec3::ZERO, Vec3::new(4.0, -3.0, 2.0)];
        let off = moved(&corners, subject, by, tool);
        assert!(off < 4e-9, "{off:e}");
        // An authored turn of a nanoradian is no rounding.
        let nudged = subject * Transform3::from_rotation_z(1e-9);
        let by = tool_in_subject(subject, nudged).expect("finite");
        assert_ne!(by.matrix3, Transform3::IDENTITY.matrix3);
        // Read as no turn it would be off by its angle over the reach, and
        // `moved` says so.
        let as_none = Transform3::from_translation(by.translation);
        let near = turn(0.3, Vec3::ZERO);
        let nudged = near * Transform3::from_rotation_z(1e-9);
        let off = moved(&corners, near, as_none, nudged);
        assert!((off - 5e-9).abs() < 1e-10, "{off:e}");
    }

    #[test]
    fn a_stretched_tool_is_left_to_the_world() {
        let stretched = Transform3::from_scale(Vec3::new(1.0, 1.0, 1000.0));
        assert_eq!(tool_in_subject(Transform3::IDENTITY, stretched), None);
    }

    #[test]
    fn a_subject_that_is_no_similarity_has_no_relative_placement() {
        let flat = Transform3::from_scale(Vec3::new(1.0, 1.0, 0.0));
        assert_eq!(relative(flat, Transform3::IDENTITY), None);
        let stretched = Transform3::from_scale(Vec3::new(1.0, 1.0, 1000.0));
        assert_eq!(relative(stretched, Transform3::IDENTITY), None);
        let mut nan = Transform3::IDENTITY;
        nan.translation.x = f64::NAN;
        assert_eq!(relative(Transform3::IDENTITY, nan), None);
    }
}
