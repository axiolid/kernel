//! The alpha shape of points in space.
//!
//! The alpha shape for a radius `r` is the union of the Delaunay tetrahedra whose circumscribed
//! sphere is no larger than `r`: what a ball of radius `r` that holds no point leaves of the hull when
//! it carves. Five points on one sphere have tetrahedra to choose from, but all of theirs have that
//! sphere, so the shape is the points' own. Whether a sphere is small enough is decided exactly.
//!
//! What is thinner than a tetrahedron is left out, as `axiolid-triangulate`'s planar shape leaves out
//! edges: the shape is regular.

use std::fmt;

use axiolid_core::Point3;
use axiolid_exact::{certify, Arith, SignExpr};
use axiolid_guarantees::Sign;

use crate::delaunay::{Delaunay3, Delaunay3Error};

/// Why points have no alpha shape.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum AlphaShape3Error {
    /// The points were refused.
    Points(Delaunay3Error),
    /// The radius is not finite and positive.
    InvalidRadius,
}

impl fmt::Display for AlphaShape3Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Points(error) => error.fmt(f),
            Self::InvalidRadius => f.write_str("alpha radius must be finite and positive"),
        }
    }
}

impl std::error::Error for AlphaShape3Error {}

impl From<Delaunay3Error> for AlphaShape3Error {
    fn from(error: Delaunay3Error) -> Self {
        Self::Points(error)
    }
}

/// The alpha shape of a point set; see [`alpha_shape3`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlphaShape3 {
    /// The tetrahedra of the shape, of positive orientation, by the points' indices.
    pub tetrahedra: Vec<[usize; 4]>,
    /// Its surface: closed, each triangle turning counter-clockwise from outside. Where parts of the
    /// shape touch along an edge, four triangles share it.
    pub triangles: Vec<[usize; 3]>,
    /// The points no tetrahedron of the shape has, ascending; of points given twice the later ones.
    pub isolated: Vec<usize>,
}

/// The sign of `R - r` for the sphere through four points.
struct Larger([Point3; 4], f64);

impl SignExpr for Larger {
    fn sign_in<T: Arith>(&self) -> Option<Sign> {
        let [a, b, c, d] = self.0;
        let from = |p: Point3| [0, 1, 2].map(|k| T::from_f64(p[k]).sub(&T::from_f64(a[k])));
        let sides = [from(b), from(c), from(d)];
        let cross = |p: &[T; 3], q: &[T; 3]| {
            let minor = |i: usize, j: usize| p[i].mul(&q[j]).sub(&p[j].mul(&q[i]));
            [minor(1, 2), minor(2, 0), minor(0, 1)]
        };
        let dot =
            |p: &[T; 3], q: &[T; 3]| p[0].mul(&q[0]).add(&p[1].mul(&q[1])).add(&p[2].mul(&q[2]));
        // The centre from `a` is `m / (2 v)` with `v` the determinant of the sides.
        let across = [
            cross(&sides[1], &sides[2]),
            cross(&sides[2], &sides[0]),
            cross(&sides[0], &sides[1]),
        ];
        let squares = [0, 1, 2].map(|k| dot(&sides[k], &sides[k]));
        let m = [0, 1, 2].map(|axis| {
            let part = |k: usize| squares[k].mul(&across[k][axis]);
            part(0).add(&part(1)).add(&part(2))
        });
        let reach = T::from_f64(2.0)
            .mul(&dot(&sides[0], &across[0]))
            .mul(&T::from_f64(self.1));
        dot(&m, &m).sub(&reach.mul(&reach)).sign()
    }
}

/// The alpha shape of `points` for the radius `radius`. A radius larger than every gap gives the
/// convex hull; one smaller than every tetrahedron's sphere an empty shape.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_tetrahedralize::alpha_shape3;
///
/// // Two cubes a gap of two apart.
/// let cube = |x: f64| (0..8).map(move |k| Point3::new(x + f64::from(k & 1), f64::from(k >> 1 & 1), f64::from(k >> 2)));
/// let points: Vec<Point3> = cube(0.0).chain(cube(3.0)).collect();
/// assert_eq!(alpha_shape3(&points, 0.9)?.triangles.len(), 24);
/// assert_eq!(alpha_shape3(&points, 9.0)?.isolated.len(), 0);
/// assert!(alpha_shape3(&points, 0.8)?.tetrahedra.is_empty());
/// # Ok::<(), axiolid_tetrahedralize::AlphaShape3Error>(())
/// ```
///
/// # Errors
///
/// [`AlphaShape3Error`] for points [`Delaunay3::from_points`] refuses and a radius that is not finite
/// and positive.
pub fn alpha_shape3(points: &[Point3], radius: f64) -> Result<AlphaShape3, AlphaShape3Error> {
    if !(radius.is_finite() && radius > 0.0) {
        return Err(AlphaShape3Error::InvalidRadius);
    }
    let delaunay = Delaunay3::from_points(points)?;
    let all = delaunay.tetrahedra();
    let kept: Vec<bool> = all
        .tetrahedra
        .iter()
        .map(|t| certify(&Larger(t.map(|k| delaunay.points()[k]), radius)) != Ok(Sign::Positive))
        .collect();
    let mut out = AlphaShape3 {
        tetrahedra: Vec::new(),
        triangles: Vec::new(),
        isolated: Vec::new(),
    };
    let mut used = vec![false; points.len()];
    for (k, &[a, b, c, d]) in all.tetrahedra.iter().enumerate().filter(|&(k, _)| kept[k]) {
        out.tetrahedra.push([a, b, c, d]);
        for corner in [a, b, c, d] {
            used[corner] = true;
        }
        // Each face from outside, across from its corner.
        let faces = [[b, c, d], [a, d, c], [a, b, d], [a, c, b]];
        for (face, next) in faces.into_iter().zip(all.neighbors[k]) {
            if next.is_none_or(|next| !kept[next]) {
                out.triangles.push(face);
            }
        }
    }
    out.isolated = (0..points.len()).filter(|&k| !used[k]).collect();
    Ok(out)
}
