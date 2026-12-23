//! Principal axes of a point set, and the plane and the line nearest it (#133).
//!
//! The *moments* of a set are the mean products of the points' coordinates from their centre, a
//! symmetric matrix, and its eigenvectors are the set's *principal axes*: along the first it is
//! longest and along the last thinnest. The plane through the centre across the last axis is the one
//! with the least sum of squared distances to the points, and the line through it along the first the
//! nearest line (Pearson 1901).
//!
//! The moments are taken from the centre and divided by the set's size, so neither the points'
//! distance from the origin nor their scale costs digits. The axes come from Jacobi rotations of the
//! three by three matrix, so an axis is known to about rounding over how far its variance is
//! from the others'. Where two are the same the axes across are any pair of the plane they span,
//! and so a plane through points on a line, or a line through ones that spread alike two ways,
//! is refused rather than picked.

use axiolid_core::{Plane3, Point3, Ray3, Scalar, Vec3};

/// Why a set has no such axes, plane or line.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PrincipalError {
    /// Fewer points than say anything: one for axes, two for a line, three for a plane.
    TooFewPoints {
        /// How many are needed.
        needed: usize,
    },
    /// A point is not finite.
    NonFinitePoint {
        /// Its index.
        index: usize,
    },
    /// The points spread alike two ways, or not at all, and the plane or line could be any of many.
    Ambiguous,
}

impl core::fmt::Display for PrincipalError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::TooFewPoints { needed } => write!(f, "at least {needed} points are needed"),
            Self::NonFinitePoint { index } => write!(f, "point {index} is not finite"),
            Self::Ambiguous => f.write_str("the points single out no plane or line"),
        }
    }
}

impl core::error::Error for PrincipalError {}

/// The centre and principal axes of a point set.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PrincipalAxes {
    /// The mean of the points.
    pub centre: Point3,
    /// The axes, of unit length and right-handed, the one the set is longest along first.
    pub axes: [Vec3; 3],
    /// Per axis the mean of the squared distances from the centre along it, largest first.
    pub variances: [Scalar; 3],
}

/// The principal axes of `points`.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_spatial::principal_axes;
///
/// let slab = [(4.0, 1.0), (-4.0, 1.0), (-4.0, -1.0), (4.0, -1.0)];
/// let found = principal_axes(&slab.map(|(x, y)| Point3::new(x, y, 7.0)))?;
/// assert_eq!(found.centre, Point3::new(0.0, 0.0, 7.0));
/// assert_eq!(found.variances, [16.0, 1.0, 0.0]);
/// assert_eq!(found.axes[2].z.abs(), 1.0);
/// # Ok::<(), axiolid_spatial::PrincipalError>(())
/// ```
///
/// # Errors
///
/// [`PrincipalError`] for no points and for one that is not finite.
pub fn principal_axes(points: &[Point3]) -> Result<PrincipalAxes, PrincipalError> {
    if points.is_empty() {
        return Err(PrincipalError::TooFewPoints { needed: 1 });
    }
    if let Some(index) = points.iter().position(|p| !p.is_finite()) {
        return Err(PrincipalError::NonFinitePoint { index });
    }
    Ok(of_finite(points.iter().copied(), points.len()))
}

/// [`principal_axes`] of `count` finite points, one at least.
pub(crate) fn of_finite(
    points: impl Iterator<Item = Point3> + Clone,
    count: usize,
) -> PrincipalAxes {
    // Of what lies about the first, so that the sum keeps the digits a set far out shares.
    let first = points.clone().next().unwrap_or(Point3::ZERO);
    let share = 1.0 / count as Scalar;
    let mean = |from: Point3| from + points.clone().map(|p| (p - from) * share).sum::<Vec3>();
    // Once more from there, for the rounding of the first.
    let centre = mean(mean(first));
    let size = points
        .clone()
        .fold(0.0, |m: Scalar, p| m.max((p - centre).abs().max_element()));
    if size == 0.0 {
        return PrincipalAxes {
            centre,
            axes: [Vec3::X, Vec3::Y, Vec3::Z],
            variances: [0.0; 3],
        };
    }
    let mut m = [[0.0; 3]; 3];
    for p in points {
        let d = (p - centre) / size;
        for i in 0..3 {
            for j in i..3 {
                m[i][j] += d[i] * d[j] * share;
            }
        }
    }
    let (values, vectors) = eigen(m);
    let mut order = [0, 1, 2];
    order.sort_by(|&i, &j| values[j].total_cmp(&values[i]));
    let [a, b, _] = order.map(|k| vectors[k].normalize());
    PrincipalAxes {
        centre,
        axes: [a, b, a.cross(b).normalize()],
        variances: order.map(|k| values[k].max(0.0) * size * size),
    }
}

/// The eigenvalues and vectors of the symmetric matrix with the upper triangle `m`.
fn eigen(mut m: [[Scalar; 3]; 3]) -> ([Scalar; 3], [Vec3; 3]) {
    let mut v = [Vec3::X, Vec3::Y, Vec3::Z];
    let largest = m.iter().flatten().fold(0.0, |s: Scalar, x| s.max(x.abs()));
    // Each sweep squares what is left beside the diagonal; ten are more than it takes.
    for _ in 0..10 {
        let mut turned = false;
        for (p, q, k) in [(0, 1, 2), (0, 2, 1), (1, 2, 0)] {
            let off = m[p][q];
            if off.abs() <= 1e-3 * Scalar::EPSILON * largest {
                continue;
            }
            turned = true;
            let theta = (m[q][q] - m[p][p]) / (2.0 * off);
            let t = theta.signum() / (theta.abs() + theta.hypot(1.0));
            let c = 1.0 / t.hypot(1.0);
            let s = t * c;
            m[p][p] -= t * off;
            m[q][q] += t * off;
            m[p][q] = 0.0;
            // The entries beside the third axis, wherever in the triangle they are.
            let (at_p, at_q) = ((p.min(k), p.max(k)), (q.min(k), q.max(k)));
            let (x, y) = (m[at_p.0][at_p.1], m[at_q.0][at_q.1]);
            m[at_p.0][at_p.1] = c * x - s * y;
            m[at_q.0][at_q.1] = s * x + c * y;
            (v[p], v[q]) = (v[p] * c - v[q] * s, v[p] * s + v[q] * c);
        }
        if !turned {
            break;
        }
    }
    ([m[0][0], m[1][1], m[2][2]], v)
}

/// How much less one variance must be than the next for an axis to be told from it.
const APART: Scalar = 1e-10;

/// The plane or line nearest a point set, and how near it is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fit<T> {
    /// The plane or the line, through the points' centre.
    pub nearest: T,
    /// The root of the mean squared distance of the points from it, the least there is.
    pub rms: Scalar,
    /// The greatest distance of a point from it.
    pub farthest: Scalar,
}

/// The plane with the least sum of squared distances to `points`. Which way its normal points is
/// not said by the points; it is the way of its largest part.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_spatial::fit_plane;
///
/// // The corners of a square, every other one lifted.
/// let up = [0.1, -0.1, 0.1, -0.1];
/// let at = [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)];
/// let points: Vec<Point3> = at.iter().zip(up).map(|(&(x, y), z)| Point3::new(x, y, z)).collect();
/// let found = fit_plane(&points)?;
/// assert!((found.nearest.normal.z - 1.0).abs() < 1e-15);
/// assert!((found.rms - 0.1).abs() < 1e-15 && (found.farthest - 0.1).abs() < 1e-15);
/// # Ok::<(), axiolid_spatial::PrincipalError>(())
/// ```
///
/// # Errors
///
/// [`PrincipalError`] for fewer than three points, one that is not finite, and points on one line
/// or spread as thickly as widely.
pub fn fit_plane(points: &[Point3]) -> Result<Fit<Plane3>, PrincipalError> {
    let found = enough(points, 3)?;
    let [a, b, c] = found.variances;
    if b - c <= APART * a {
        return Err(PrincipalError::Ambiguous);
    }
    let normal = pointed(found.axes[2]);
    let off = |p: &Point3| (*p - found.centre).dot(normal).abs();
    Ok(measured(
        points,
        Plane3 {
            origin: found.centre,
            normal,
        },
        off,
    ))
}

/// The line with the least sum of squared distances to `points`, along the way of its largest part.
///
/// # Errors
///
/// [`PrincipalError`] for fewer than two points, one that is not finite, and points in one place or
/// spread alike two ways.
pub fn fit_line(points: &[Point3]) -> Result<Fit<Ray3>, PrincipalError> {
    let found = enough(points, 2)?;
    let [a, b, _] = found.variances;
    if a - b <= APART * a {
        return Err(PrincipalError::Ambiguous);
    }
    let direction = pointed(found.axes[0]);
    let off = |p: &Point3| (*p - found.centre).cross(direction).length();
    Ok(measured(
        points,
        Ray3 {
            origin: found.centre,
            direction,
        },
        off,
    ))
}

fn enough(points: &[Point3], needed: usize) -> Result<PrincipalAxes, PrincipalError> {
    if points.len() < needed {
        return Err(PrincipalError::TooFewPoints { needed });
    }
    principal_axes(points)
}

/// `axis` or its opposite, whichever has its largest part positive.
fn pointed(axis: Vec3) -> Vec3 {
    let largest = [axis.x, axis.y, axis.z]
        .into_iter()
        .fold(0.0, |m: Scalar, x| if x.abs() > m.abs() { x } else { m });
    axis * largest.signum()
}

fn measured<T>(points: &[Point3], nearest: T, off: impl Fn(&Point3) -> Scalar) -> Fit<T> {
    let farthest = points.iter().map(&off).fold(0.0, Scalar::max);
    let mean = |d: Scalar| (d / farthest).powi(2) / points.len() as Scalar;
    let rms = if farthest > 0.0 {
        farthest * points.iter().map(off).map(mean).sum::<Scalar>().sqrt()
    } else {
        0.0
    };
    Fit {
        nearest,
        rms,
        farthest,
    }
}
