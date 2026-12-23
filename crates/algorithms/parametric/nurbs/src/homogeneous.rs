//! Lossy operations on B-splines in homogeneous coordinates, and what they lose (#33, #202).
//!
//! A rational spline is a polynomial one a dimension up, so a knot comes out and a degree goes
//! down there as they do for a polynomial. What comes back is a curve only where every weight is
//! finite and positive. How far it lies from the original is not a difference of points there:
//! [`net_deviation`] reads it off the two nets, once the result is refined back onto the knots of
//! the original, which is exact.

use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Point2, Point3, Scalar};
use axiolid_curve::BSplineCurve;

/// A homogeneous control point: `[w x, w y, w z, w]`, with `z` zero in the plane.
pub(crate) type Homogeneous = [Scalar; 4];

/// A curve over homogeneous points; its own `weights` are `None`.
pub(crate) type HomogeneousCurve = BSplineCurve<Homogeneous>;

/// A point of the plane or of space.
pub(crate) trait Place: Copy {
    fn coordinates(self) -> [Scalar; 3];
    fn from_coordinates(c: [Scalar; 3]) -> Self;
}

impl Place for Point2 {
    fn coordinates(self) -> [Scalar; 3] {
        [self.x, self.y, 0.0]
    }
    fn from_coordinates([x, y, _]: [Scalar; 3]) -> Self {
        Self::new(x, y)
    }
}

impl Place for Point3 {
    fn coordinates(self) -> [Scalar; 3] {
        [self.x, self.y, self.z]
    }
    fn from_coordinates([x, y, z]: [Scalar; 3]) -> Self {
        Self::new(x, y, z)
    }
}

/// The curve with other points, on its own knots.
fn with_points<P, Q>(
    curve: &BSplineCurve<P>,
    control_points: Vec<Q>,
    weights: Option<Vec<Scalar>>,
) -> BSplineCurve<Q> {
    BSplineCurve {
        degree: curve.degree,
        control_points,
        knots: curve.knots.clone(),
        multiplicities: curve.multiplicities.clone(),
        weights,
        knot_spec: curve.knot_spec,
        closed: curve.closed,
        self_intersect: curve.self_intersect,
    }
}

pub(crate) fn lift<P: Place>(curve: &BSplineCurve<P>) -> HomogeneousCurve {
    let points = curve.control_points.iter().enumerate();
    let lifted = points
        .map(|(i, p)| {
            let w = curve.weights.as_ref().map_or(1.0, |weights| weights[i]);
            let [x, y, z] = p.coordinates();
            [w * x, w * y, w * z, w]
        })
        .collect();
    with_points(curve, lifted, None)
}

/// The curve of homogeneous points. A polynomial's weights are one up to rounding, and dropped.
///
/// # Errors
///
/// `Degenerate` where a rational curve's weight is not positive and finite.
pub(crate) fn lower<P: Place>(
    curve: &HomogeneousCurve,
    rational: bool,
) -> GeomResult<BSplineCurve<P>> {
    if !rational {
        let points = curve.control_points.iter();
        let points = points.map(|&[x, y, z, _]| P::from_coordinates([x, y, z]));
        return Ok(with_points(curve, points.collect(), None));
    }
    let all = curve.control_points.iter();
    if all.clone().any(|h| !is_weight(h[3])) {
        return Err(GeomError::Degenerate(
            "a weight is not positive and finite".to_owned(),
        ));
    }
    let points = all
        .clone()
        .map(|&[x, y, z, w]| P::from_coordinates([x / w, y / w, z / w]))
        .collect();
    let weights = all.map(|h| h[3]).collect();
    Ok(with_points(curve, points, Some(weights)))
}

fn is_weight(w: Scalar) -> bool {
    w.is_finite() && w > 0.0
}

/// Refuse a tolerance that is no distance.
pub(crate) fn check_tolerance(tolerance: Scalar) -> GeomResult<()> {
    if tolerance.is_finite() && tolerance >= 0.0 {
        return Ok(());
    }
    Err(GeomError::InvalidInput(
        "tolerance must be finite and non-negative".to_owned(),
    ))
}

/// Refuse a `parameter` that is no knot strictly inside the domain of the curve.
pub(crate) fn check_interior_knot<P>(curve: &BSplineCurve<P>, parameter: Scalar) -> GeomResult<()> {
    if !curve.knots.contains(&parameter) {
        return Err(GeomError::InvalidInput(format!(
            "{parameter} is not a knot"
        )));
    }
    let expanded = expand(curve);
    let lo = expanded[usize::from(curve.degree)];
    let hi = expanded[curve.control_points.len()];
    if parameter <= lo || parameter >= hi {
        return Err(GeomError::InvalidInput(
            "end knots bound the domain and cannot be removed".to_owned(),
        ));
    }
    if expanded.iter().filter(|&&k| k == parameter).count() > usize::from(curve.degree) {
        return Err(GeomError::InvalidInput(format!(
            "the spline is broken at knot {parameter}: its two sides share no point"
        )));
    }
    Ok(())
}

/// Every knot as often as its multiplicity says.
pub(crate) fn expand<P>(curve: &BSplineCurve<P>) -> Vec<Scalar> {
    let knots = curve.knots.iter().zip(&curve.multiplicities);
    knots
        .flat_map(|(&knot, &times)| core::iter::repeat_n(knot, times as usize))
        .collect()
}

/// Remove one copy of the interior knot `parameter` from every column, and bound how far any of
/// them moves; `None` where a column cannot take the removal.
pub(crate) fn remove_once(
    columns: &[HomogeneousCurve],
    parameter: Scalar,
    rational: bool,
) -> Option<(Vec<HomogeneousCurve>, Scalar)> {
    let mut candidate = Vec::with_capacity(columns.len());
    let mut refined = Vec::with_capacity(columns.len());
    for column in columns {
        let removed = remove(column, parameter)?;
        // A removal that drives a weight to zero or below leaves no valid
        // rational spline: the knot is not removable.
        if rational && removed.control_points.iter().any(|h| !is_weight(h[3])) {
            return None;
        }
        // Inserting the knot back is exact and restores the original knot
        // vector, so the two nets can be compared point for point.
        let back = crate::transform::insert(&removed, parameter, |h| *h, |h| h).ok()?;
        if back.control_points.len() != column.control_points.len() {
            return None;
        }
        candidate.push(removed);
        refined.push(back);
    }
    let pairs = columns.iter().zip(&refined);
    let pairs: Vec<_> = pairs
        .flat_map(|(a, b)| a.control_points.iter().zip(&b.control_points))
        .map(|(a, b)| (*a, *b))
        .collect();
    let bound = net_deviation(&pairs, rational)?;
    Some((candidate, bound))
}

/// Drop one copy of a knot strictly inside the domain by inverting the insertion recurrence.
///
/// Insertion computes new control points as convex combinations of old ones;
/// removal walks that backwards from both ends of the affected span. When the
/// knot is genuinely removable the two walks meet; when it is not, they
/// disagree and the resulting curve differs from the original -- which is what
/// the deviation bound detects.
fn remove(curve: &HomogeneousCurve, parameter: Scalar) -> Option<HomogeneousCurve> {
    let index = curve.knots.iter().position(|&k| k == parameter)?;
    let degree = usize::from(curve.degree);
    let expanded = expand(curve);
    // Last expanded position of this knot value.
    let span = expanded.iter().rposition(|&k| k == parameter)?;
    let multiplicity = curve.multiplicities[index] as usize;

    // Piegl & Tiller A5.8. `temp` holds the recomputed run: index 0 and
    // index `last + 1 - first` are seeded from the untouched neighbours, and
    // the two walks meet in the middle.
    let ord = degree + 1;
    let first = span - degree;
    let last = span - multiplicity;
    let points = &curve.control_points;

    let mut temp: Vec<Homogeneous> = vec![[0.0; 4]; last + 2 - first];
    temp[0] = points[first - 1];
    temp[last + 1 - first] = points[last + 1];

    let (mut i, mut j) = (first, last);
    let (mut ii, mut jj) = (1_usize, last - first);
    while j > i {
        let alfi = (parameter - expanded[i]) / (expanded[i + ord] - expanded[i]);
        let alfj = (parameter - expanded[j]) / (expanded[j + ord] - expanded[j]);
        for axis in 0..4 {
            temp[ii][axis] = (points[i][axis] - (1.0 - alfi) * temp[ii - 1][axis]) / alfi;
            temp[jj][axis] = (points[j][axis] - alfj * temp[jj + 1][axis]) / (1.0 - alfj);
        }
        i += 1;
        ii += 1;
        j -= 1;
        jj -= 1;
    }

    // The run is one point shorter than the one it replaces.
    let mut result = points[..first].to_vec();
    result.extend_from_slice(&temp[1..=last - first]);
    result.extend_from_slice(&points[last + 1..]);

    let mut out = with_points(curve, result, None);
    out.multiplicities[index] -= 1;
    if out.multiplicities[index] == 0 {
        out.knots.remove(index);
        out.multiplicities.remove(index);
    }
    Some(out)
}

/// The control points of a Bezier curve one degree up: the same curve, exactly.
///
/// The standard identity: the elevated control points are the convex
/// combination `(i/(p+1)) * P[i-1] + (1 - i/(p+1)) * P[i]`, with the endpoints
/// carried through unchanged.
pub(crate) fn raise(points: &[Homogeneous]) -> Vec<Homogeneous> {
    let p = points.len() - 1;
    let mut out = vec![points[0]];
    out.extend((1..=p).map(|i| {
        let alpha = i as Scalar / (p as Scalar + 1.0);
        [0, 1, 2, 3].map(|k| alpha * points[i - 1][k] + (1.0 - alpha) * points[i][k])
    }));
    out.push(points[p]);
    out
}

/// The control points of a Bezier curve one degree down, where it has one, and near it if not.
///
/// Forward and backward recurrences each reconstruct the lower-degree control
/// points; averaging them distributes the error instead of piling it at one
/// end, which is what a one-directional recurrence does.
fn reduce(points: &[Homogeneous]) -> Vec<Homogeneous> {
    let p = points.len() - 1;
    let mut forward = vec![points[0]; p];
    let mut backward = vec![points[p]; p];
    for i in 1..p {
        let alpha = i as Scalar / p as Scalar;
        for k in 0..4 {
            forward[i][k] = (points[i][k] - alpha * forward[i - 1][k]) / (1.0 - alpha);
        }
        let i = p - 1 - i;
        let alpha = (i + 1) as Scalar / p as Scalar;
        for k in 0..4 {
            backward[i][k] = (points[i + 1][k] - (1.0 - alpha) * backward[i + 1][k]) / alpha;
        }
    }
    forward
        .iter()
        .zip(&backward)
        .map(|(f, b)| [0, 1, 2, 3].map(|k| 0.5 * (f[k] + b[k])))
        .collect()
}

/// Lower the degree of every column, each given by its Bezier segments of one degree of two or
/// more, and bound how far any of them moves. The columns come back in Bezier form, their
/// segments sharing the points they join at.
///
/// # Errors
///
/// `Degenerate` where there is no bound.
pub(crate) fn reduce_columns(
    columns: &[Vec<HomogeneousCurve>],
    rational: bool,
) -> GeomResult<(Vec<Vec<Homogeneous>>, Scalar)> {
    let mut reduced = Vec::with_capacity(columns.len());
    let mut pairs = Vec::new();
    for segments in columns {
        let net = join(segments.iter().map(|s| reduce(&s.control_points)));
        // Compared as joined, not as reduced: a join keeps one segment's point of two.
        let degree = (net.len() - 1) / segments.len();
        for (k, segment) in segments.iter().enumerate() {
            let back = raise(&net[k * degree..=(k + 1) * degree]);
            pairs.extend(segment.control_points.iter().copied().zip(back));
        }
        reduced.push(net);
    }
    let bound = net_deviation(&pairs, rational).ok_or_else(|| {
        GeomError::Degenerate("the deviation of the reduced degree has no bound".to_owned())
    })?;
    Ok((reduced, bound))
}

/// One net of the nets of consecutive Bezier segments, which share their end points.
pub(crate) fn join(segments: impl Iterator<Item = Vec<Homogeneous>>) -> Vec<Homogeneous> {
    segments
        .enumerate()
        .flat_map(|(k, net)| net.into_iter().skip(usize::from(k > 0)))
        .collect()
}

/// The knots of consecutive Bezier segments joined at `degree`: clamped ends, and every join of
/// multiplicity `degree`.
///
/// # Errors
///
/// `InvalidInput` where a segment has no knots.
pub(crate) fn bezier_knots<P>(
    segments: &[BSplineCurve<P>],
    degree: u16,
) -> GeomResult<(Vec<Scalar>, Vec<u32>)> {
    let ends = segments.iter().map(|s| s.knots.last());
    let knots: Option<Vec<Scalar>> =
        core::iter::once(segments.first().and_then(|s| s.knots.first()))
            .chain(ends)
            .map(Option::<&Scalar>::copied)
            .collect();
    let knots =
        knots.ok_or_else(|| GeomError::InvalidInput("bezier segment has no knots".to_owned()))?;
    let mut multiplicities = vec![u32::from(degree); knots.len()];
    multiplicities[0] += 1;
    multiplicities[segments.len()] += 1;
    Ok((knots, multiplicities))
}

/// A bound on the distance between two splines on one knot vector, from the
/// pairs of their homogeneous points; `None` where there is none.
///
/// With `H`, `h` the homogeneous points and `W`, `w` the weight sums of the
/// first and second spline, and any centre `c`:
/// `S1 - S2 = sum N (H - c W1 - (h - c w2) - (S2 - c)(W1 - w2)) / W1`, so
/// `|S1 - S2| <= max (|dH_c| + R |dw|) / min W1`, with `R` the radius about
/// `c` of the second net, which contains `S2`. Polynomial nets reduce to the
/// largest control-point difference.
fn net_deviation(pairs: &[(Homogeneous, Homogeneous)], rational: bool) -> Option<Scalar> {
    let size = |d: [Scalar; 3]| (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let most = |worst: Scalar, x: Scalar| if x > worst || x.is_nan() { x } else { worst };
    let bound = if rational {
        let euclid = |h: &Homogeneous| [h[0] / h[3], h[1] / h[3], h[2] / h[3]];
        let mut min = [Scalar::INFINITY; 3];
        let mut max = [Scalar::NEG_INFINITY; 3];
        for (_, b) in pairs {
            let p = euclid(b);
            for k in 0..3 {
                min[k] = min[k].min(p[k]);
                max[k] = max[k].max(p[k]);
            }
        }
        let c = [0, 1, 2].map(|k| 0.5 * (min[k] + max[k]));
        let radius = pairs
            .iter()
            .map(|(_, b)| {
                let p = euclid(b);
                size([0, 1, 2].map(|k| p[k] - c[k]))
            })
            .fold(0.0, most);
        let mut worst: Scalar = 0.0;
        let mut least_weight = Scalar::INFINITY;
        for (a, b) in pairs {
            least_weight = least_weight.min(a[3]);
            let d = [0, 1, 2].map(|k| (a[k] - c[k] * a[3]) - (b[k] - c[k] * b[3]));
            worst = most(worst, size(d) + radius * (a[3] - b[3]).abs());
        }
        if least_weight.is_nan() || least_weight <= 0.0 {
            return None;
        }
        worst / least_weight
    } else {
        pairs
            .iter()
            .map(|(a, b)| size([0, 1, 2].map(|k| a[k] - b[k])))
            .fold(0.0, most)
    };
    bound.is_finite().then_some(bound)
}
