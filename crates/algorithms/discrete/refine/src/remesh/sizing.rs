//! Edge lengths by curvature, on the input's vertices.
//!
//! A triangle of side `L` whose corners lie on a ball of radius `R` is
//! `R - sqrt(R^2 - L^2 / 3)` from it at its middle. For that to be `d` the
//! side is `sqrt(6 d R - 3 d^2)`: the length asked for where the larger
//! principal curvature is `1 / R` (Dunyach, Vanderhaeghe, Barthe and Botsch,
//! "Adaptive remeshing for real-time mesh deformation", 2013).
//!
//! Curvature is read per triangle from how the normals at its corners turn
//! along its sides (Rusinkiewicz, "Estimating curvatures and their
//! derivatives on triangle meshes", 2004). Normals are a patch's own, so a
//! sharp edge between flat faces bends neither.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use axiolid_core::{Point3, Scalar, Vec3};

use super::{edits, CurvatureSizing};

/// How fast lengths may grow over the surface: by half of the way.
const GRADE: Scalar = 0.5;

/// The length asked for at each corner of each triangle, at most `target`.
pub(super) fn sizes(
    corners: &[[usize; 3]],
    triangles: &[[Point3; 3]],
    patch: &[u32],
    target: Scalar,
    sizing: CurvatureSizing,
) -> Vec<[Scalar; 3]> {
    let count = corners.iter().flatten().max().map_or(0, |v| v + 1);
    // Normals by corner, summed over the patch's faces at the vertex: the
    // faces in order of vertex and patch, a run for each.
    let mut around: Vec<(usize, u32, usize, usize)> = Vec::with_capacity(3 * corners.len());
    for (face, vertices) in corners.iter().enumerate() {
        for (k, &v) in vertices.iter().enumerate() {
            around.push((v, patch[face], face, k));
        }
    }
    around.sort_unstable();
    let mut normals = vec![[Vec3::ZERO; 3]; corners.len()];
    for run in around.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
        let sum = run.iter().fold(Vec3::ZERO, |sum, &(_, _, face, k)| {
            let t = triangles[face];
            let (p, q, r) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
            sum + edits::normal(t).normalize_or_zero() * (q - p).angle_between(r - p)
        });
        for &(_, _, face, k) in run {
            normals[face][k] = sum.normalize_or_zero();
        }
    }
    let bends: Vec<Scalar> = triangles
        .iter()
        .zip(&normals)
        .map(|(t, n)| bend(t, n))
        .collect();
    let mut size = vec![target; count];
    for run in around.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
        let (mut sum, mut area) = (0.0, 0.0);
        for &(_, _, face, _) in run {
            let own = edits::normal(triangles[face]).length();
            sum += own * bends[face];
            area += own;
        }
        let v = run[0].0;
        size[v] = size[v].min(length(sum / area, target, sizing));
    }
    grade(corners, triangles, &mut size);
    corners.iter().map(|t| t.map(|v| size[v])).collect()
}

/// The side of a triangle that stays within the deviation at a curvature.
fn length(bend: Scalar, target: Scalar, sizing: CurvatureSizing) -> Scalar {
    let least = sizing.min_edge_length.min(target);
    let d = sizing.deviation;
    if bend <= 0.0 {
        return target;
    }
    let squared = 6.0 * d / bend - 3.0 * d * d;
    // A ball no larger than the deviation asks for nothing.
    if d * bend >= 1.0 {
        return target;
    }
    squared.max(0.0).sqrt().clamp(least, target)
}

/// The larger principal curvature of a triangle, by its corners' normals.
fn bend(t: &[Point3; 3], normals: &[Vec3; 3]) -> Scalar {
    let Some(n) = edits::normal(*t).try_normalize() else {
        return 0.0;
    };
    let x = (t[1] - t[0]).normalize_or_zero();
    let y = n.cross(x);
    // The form `[a b; b c]` that takes each side to the turn along it, by
    // least squares over the three.
    let mut m = [[0.0; 3]; 3];
    let mut r = [0.0; 3];
    for k in 0..3 {
        let side = t[(k + 1) % 3] - t[k];
        let turn = normals[(k + 1) % 3] - normals[k];
        let (u, v) = (side.dot(x), side.dot(y));
        for (row, right) in [([u, v, 0.0], turn.dot(x)), ([0.0, u, v], turn.dot(y))] {
            for i in 0..3 {
                r[i] += row[i] * right;
                for j in 0..3 {
                    m[i][j] += row[i] * row[j];
                }
            }
        }
    }
    let m = axiolid_core::Mat3::from_cols_array_2d(&m);
    let whole = m.determinant();
    // Of a triangle with an area it is far from zero, at its own scale.
    let scale = m.x_axis.x + m.z_axis.z;
    if whole.abs() <= 1e-18 * scale * scale * scale {
        return 0.0;
    }
    let form = m.inverse() * Vec3::from_array(r);
    let (middle, half) = (0.5 * (form.x + form.z), 0.5 * (form.x - form.z));
    middle.abs() + half.hypot(form.y)
}

/// Let no length exceed one nearby by more than [`GRADE`] of the way there.
fn grade(corners: &[[usize; 3]], triangles: &[[Point3; 3]], size: &mut [Scalar]) {
    #[derive(PartialEq)]
    struct Next(Scalar, usize);
    impl Eq for Next {}
    impl PartialOrd for Next {
        fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
            Some(self.cmp(other))
        }
    }
    impl Ord for Next {
        fn cmp(&self, other: &Self) -> Ordering {
            other.0.total_cmp(&self.0).then(other.1.cmp(&self.1))
        }
    }
    let mut beside = vec![Vec::new(); size.len()];
    for (t, p) in corners.iter().zip(triangles) {
        for k in 0..3 {
            let l = (k + 1) % 3;
            let way = GRADE * (p[l] - p[k]).length();
            beside[t[k]].push((t[l], way));
            beside[t[l]].push((t[k], way));
        }
    }
    let mut waiting: BinaryHeap<Next> = (0..size.len()).map(|v| Next(size[v], v)).collect();
    while let Some(Next(own, v)) = waiting.pop() {
        if own > size[v] {
            continue;
        }
        for &(u, way) in &beside[v] {
            if own + way < size[u] {
                size[u] = own + way;
                waiting.push(Next(size[u], u));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plate rounded off at one end: lengths grow away from the round, by no
    /// more than half of the way, and the far end has the target.
    #[test]
    fn lengths_grow_gradually_away_from_a_bend() {
        let (radius, wide) = (0.1, 40_usize);
        // Along the section: round a quarter, then straight on.
        let mut section = Vec::new();
        for k in 0..=8 {
            let a = core::f64::consts::FRAC_PI_2 * f64::from(k) / 8.0;
            section.push((-radius * a.cos(), radius * a.sin()));
        }
        section.extend((1..wide).map(|k| (0.1 * k as Scalar, radius)));
        let at = |i: usize, j: usize| Point3::new(section[i].0, 0.1 * j as Scalar, section[i].1);
        let mut corners = Vec::new();
        for i in 0..section.len() - 1 {
            for j in 0..6 {
                let (a, b, c, d) = (7 * i + j, 7 * i + j + 7, 7 * i + j + 8, 7 * i + j + 1);
                corners.extend([[a, b, c], [a, c, d]]);
            }
        }
        let place = |v: usize| at(v / 7, v % 7);
        let triangles: Vec<[Point3; 3]> = corners.iter().map(|t| t.map(place)).collect();
        let sizing = CurvatureSizing {
            deviation: 1e-3,
            min_edge_length: 1e-3,
        };
        let patch = vec![0; corners.len()];
        let sizes = sizes(&corners, &triangles, &patch, 1.0, sizing);
        let (mut least, mut most): (Scalar, Scalar) = (1.0, 0.0);
        for (t, s) in triangles.iter().zip(&sizes) {
            for k in 0..3 {
                let l = (k + 1) % 3;
                let way = (t[l] - t[k]).length();
                assert!((s[l] - s[k]).abs() <= 0.5 * way + 1e-12, "{s:?} {way}");
                least = least.min(s[k]);
                most = most.max(s[k]);
            }
        }
        let round = (6.0 * 1e-3 * radius - 3.0 * 1e-6_f64).sqrt();
        assert!((least / round - 1.0).abs() < 0.1, "{least} {round}");
        assert_eq!(most, 1.0);
    }
}
