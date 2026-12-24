//! Surfaces through curves: lofts of unlike sections, Coons patches in a boundary, Gordon surfaces over
//! a network, and plates (#124; Piegl and Tiller, chapter 10).
//!
//! All start by giving curves one degree and one knot vector. A spline is then in the space of the
//! common basis, and interpolating it at the basis's own nodes gives it back; no shape is changed. The
//! sums that make a patch are sums of control points in that basis, so a patch contains its curves to
//! the last places and not to a tolerance.

use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Point2, Point3, Scalar, Tolerance, Vec3};
use axiolid_curve::{BSplineCurve3, KnotSpec};
use axiolid_numeric::{Lu, Matrix};
use axiolid_surface::BSplineSurface;

use crate::fit::{averaged_knots, basis_at, collapse, degree_for, span_of};

type Homogeneous = [Scalar; 4];

fn invalid(what: impl Into<String>) -> GeomError {
    GeomError::InvalidInput(what.into())
}

/// The functions a spline is a sum of: a degree and clamped knots from zero to one, repeated ones
/// written out.
#[derive(Debug, Clone, PartialEq)]
struct Basis {
    degree: usize,
    knots: Vec<Scalar>,
}

impl Basis {
    fn count(&self) -> usize {
        self.knots.len() - self.degree - 1
    }

    /// The first function that is not zero at a place, and the values from there.
    fn at(&self, t: Scalar) -> (usize, Vec<Scalar>) {
        let span = span_of(&self.knots, self.count() - 1, self.degree, t);
        (
            span - self.degree,
            basis_at(span, t, self.degree, &self.knots),
        )
    }

    /// The first `order` derivatives at a place too, each for all functions of the degree there.
    fn derivatives(&self, t: Scalar, order: usize) -> (usize, Vec<Vec<Scalar>>) {
        let (p, u) = (self.degree, &self.knots);
        let span = span_of(u, self.count() - 1, p, t);
        // Values of lower degree, and the differences that raise the derivative.
        let mut all = vec![vec![0.0; p + 1]; order + 1];
        for (k, row) in all.iter_mut().enumerate() {
            if k > p {
                continue;
            }
            let mut values = basis_at(span, t, p - k, u);
            for q in p - k + 1..=p {
                // From functions of degree q - 1 on this span to the derivative of those of degree q.
                let mut raised = vec![0.0; q + 1];
                for (r, value) in raised.iter_mut().enumerate() {
                    let i = span - q + r;
                    let part = |low: usize, j: usize| {
                        let long = u[j + q] - u[j];
                        if long > 0.0 {
                            q as Scalar * values[low] / long
                        } else {
                            0.0
                        }
                    };
                    *value = if r > 0 { part(r - 1, i) } else { 0.0 }
                        - if r < q { part(r, i + 1) } else { 0.0 };
                }
                values = raised;
            }
            *row = values;
        }
        (span - p, all)
    }

    /// Where each function sits: a linear function's values there are its coefficients.
    fn nodes(&self) -> Vec<Scalar> {
        let p = self.degree;
        let mean = |i: usize| self.knots[i + 1..=i + p].iter().sum::<Scalar>() / p as Scalar;
        (0..self.count()).map(|i| mean(i).clamp(0.0, 1.0)).collect()
    }

    /// The matrix of all functions' values at places.
    fn values(&self, places: &[Scalar]) -> Matrix {
        let mut all = Matrix::zeros(places.len(), self.count());
        for (row, &t) in places.iter().enumerate() {
            let (first, values) = self.at(t);
            for (k, value) in values.into_iter().enumerate() {
                all[(row, first + k)] = value;
            }
        }
        all
    }

    /// The least basis that holds all of some.
    fn common<'a>(all: impl Iterator<Item = &'a Self> + Clone) -> Self {
        let degree = all.clone().map(|b| b.degree).max().unwrap_or(1);
        let mut inner: Vec<(Scalar, u32)> = Vec::new();
        for basis in all {
            let up = (degree - basis.degree) as u32;
            let (knots, times) = collapse(&basis.knots);
            for (&knot, &times) in knots
                .iter()
                .zip(&times)
                .skip(1)
                .take(knots.len().saturating_sub(2))
            {
                let times = times + up;
                // Domains brought to zero and one round their knots alike to a few last places.
                match inner.iter_mut().find(|(k, _)| (*k - knot).abs() <= 1e-14) {
                    Some((_, most)) => *most = times.max(*most),
                    None => inner.push((knot, times)),
                }
            }
        }
        inner.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut knots = vec![0.0; degree + 1];
        for (knot, times) in inner {
            knots.extend(std::iter::repeat_n(knot, times as usize));
        }
        knots.extend(vec![1.0; degree + 1]);
        Self { degree, knots }
    }
}

/// A curve over its own basis, its domain brought to zero and one.
#[derive(Clone)]
struct Spline {
    basis: Basis,
    /// Knots as given but moved and scaled; not clamped if the curve is not.
    knots: Vec<Scalar>,
    net: Vec<Homogeneous>,
    rational: bool,
}

impl Spline {
    fn read(curve: &BSplineCurve3) -> GeomResult<Self> {
        // The evaluator's own check of the whole curve.
        axiolid_evaluate::curve::bspline_jet3(curve, 0.0)?;
        let degree = usize::from(curve.degree);
        let mut knots = Vec::new();
        for (knot, times) in curve.knots.iter().zip(&curve.multiplicities) {
            knots.extend(std::iter::repeat_n(*knot, *times as usize));
        }
        let count = curve.control_points.len();
        let (from, to) = (knots[degree], knots[count]);
        let long = to - from;
        if !(long > 0.0 && long.is_finite()) {
            return Err(invalid("a curve's knots span nothing"));
        }
        for knot in &mut knots {
            *knot = (*knot - from) / long;
        }
        knots[degree..=count]
            .iter_mut()
            .for_each(|k| *k = k.clamp(0.0, 1.0));
        let mut own = vec![0.0; degree];
        own.extend_from_slice(&knots[degree..=count]);
        own.extend(vec![1.0; degree]);
        // Ends that were repeated within the domain.
        let inner = own.iter().filter(|k| **k > 0.0 && **k < 1.0).copied();
        let mut clamped = vec![0.0; degree + 1];
        clamped.extend(inner);
        clamped.extend(vec![1.0; degree + 1]);
        let (_, times) = collapse(&clamped);
        if times[1..times.len() - 1]
            .iter()
            .any(|t| *t as usize > degree)
        {
            return Err(invalid(
                "a curve through which a surface is to go has a gap",
            ));
        }
        let weight = |k: usize| curve.weights.as_ref().map_or(1.0, |w| w[k]);
        let net = curve.control_points.iter().enumerate();
        Ok(Self {
            net: net
                .map(|(k, p)| [p.x * weight(k), p.y * weight(k), p.z * weight(k), weight(k)])
                .collect(),
            basis: Basis {
                degree,
                knots: clamped,
            },
            knots,
            rational: curve.weights.is_some(),
        })
    }

    fn at(&self, t: Scalar) -> Homogeneous {
        let p = self.basis.degree;
        let span = span_of(&self.knots, self.net.len() - 1, p, t);
        let mut out = [0.0; 4];
        for (k, value) in basis_at(span, t, p, &self.knots).into_iter().enumerate() {
            for (to, from) in out.iter_mut().zip(self.net[span - p + k]) {
                *to += value * from;
            }
        }
        out
    }

    fn point(&self, t: Scalar) -> Point3 {
        lowered(self.at(t)).0
    }

    /// Its control points over a basis that holds it.
    fn over(&self, basis: &Basis) -> GeomResult<Vec<Homogeneous>> {
        if *basis == self.basis && self.knots == self.basis.knots {
            return Ok(self.net.clone());
        }
        let nodes = basis.nodes();
        let values: Vec<Homogeneous> = nodes.iter().map(|t| self.at(*t)).collect();
        solved(&basis.values(&nodes), &values)
    }

    fn reversed(&self) -> Self {
        let turned = |knots: &[Scalar]| knots.iter().rev().map(|k| 1.0 - k).collect::<Vec<_>>();
        Self {
            basis: Basis {
                degree: self.basis.degree,
                knots: turned(&self.basis.knots),
            },
            knots: turned(&self.knots),
            net: self.net.iter().rev().copied().collect(),
            rational: self.rational,
        }
    }

    /// A curve that stays at a point.
    fn still(at: Point3) -> Self {
        let basis = Basis {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
        };
        Self {
            knots: basis.knots.clone(),
            basis,
            net: vec![[at.x, at.y, at.z, 1.0]; 2],
            rational: false,
        }
    }
}

fn lowered([x, y, z, w]: Homogeneous) -> (Point3, Scalar) {
    (Point3::new(x / w, y / w, z / w), w)
}

/// The rows `x` for which `matrix * x` are the rows given.
fn solved(matrix: &Matrix, rows: &[Homogeneous]) -> GeomResult<Vec<Homogeneous>> {
    let factors = Lu::new(matrix).map_err(crate::approximate::from_numeric)?;
    let mut out = vec![[0.0; 4]; matrix.cols()];
    for axis in 0..4 {
        let side: Vec<Scalar> = rows.iter().map(|r| r[axis]).collect();
        let x = factors
            .solve(&side)
            .map_err(crate::approximate::from_numeric)?
            .x;
        for (to, x) in out.iter_mut().zip(x) {
            to[axis] = x;
        }
    }
    Ok(out)
}

/// A surface's control points, rows along `u`.
type Net = Vec<Vec<Homogeneous>>;

fn transposed(net: &Net) -> Net {
    (0..net[0].len())
        .map(|j| net.iter().map(|row| row[j]).collect())
        .collect()
}

fn surface(u: &Basis, v: &Basis, net: &Net, rational: bool) -> GeomResult<BSplineSurface> {
    if net.iter().flatten().any(|h| h[3].is_nan() || h[3] <= 0.0) {
        return Err(GeomError::Degenerate(
            "a weight of the surface would not be positive".to_owned(),
        ));
    }
    let degree = |b: &Basis| u16::try_from(b.degree).map_err(|_| invalid("degree overflows"));
    let (u_knots, u_multiplicities) = collapse(&u.knots);
    let (v_knots, v_multiplicities) = collapse(&v.knots);
    let each = |f: &dyn Fn(Homogeneous) -> Scalar| -> Vec<Vec<Scalar>> {
        net.iter()
            .map(|row| row.iter().map(|h| f(*h)).collect())
            .collect()
    };
    Ok(BSplineSurface {
        u_degree: degree(u)?,
        v_degree: degree(v)?,
        control_points: net
            .iter()
            .map(|row| row.iter().map(|h| lowered(*h).0).collect())
            .collect(),
        u_knots,
        u_multiplicities,
        v_knots,
        v_multiplicities,
        weights: rational.then(|| each(&|h| h[3])),
        u_closed: false,
        v_closed: false,
        knot_spec: KnotSpec::Unspecified,
        self_intersect: None,
    })
}

/// The same curves with one degree and one knot vector from zero to one, clamped.
///
/// No curve changes its shape, nor how its parameter runs but for the move to zero and one; rational
/// ones stay so. What has these in common can be added point by point, or lofted.
///
/// # Errors
///
/// An invalid curve, or one with a gap.
pub fn compatible_curves3(curves: &[BSplineCurve3]) -> GeomResult<Vec<BSplineCurve3>> {
    let read = curves
        .iter()
        .map(Spline::read)
        .collect::<GeomResult<Vec<_>>>()?;
    let basis = Basis::common(read.iter().map(|s| &s.basis));
    let (knots, multiplicities) = collapse(&basis.knots);
    let one = |(spline, curve): (&Spline, &BSplineCurve3)| {
        let net = spline.over(&basis)?;
        Ok(BSplineCurve3 {
            degree: u16::try_from(basis.degree).map_err(|_| invalid("degree overflows"))?,
            control_points: net.iter().map(|h| lowered(*h).0).collect(),
            weights: spline.rational.then(|| net.iter().map(|h| h[3]).collect()),
            knots: knots.clone(),
            multiplicities: multiplicities.clone(),
            knot_spec: KnotSpec::Unspecified,
            closed: curve.closed,
            self_intersect: curve.self_intersect,
        })
    };
    read.iter().zip(curves).map(one).collect()
}

/// Loft through sections of any degrees and knots, rational or not, in their order.
///
/// Unlike [`loft_surface`](crate::loft_surface), which takes only sections that agree already, this
/// makes them agree first. Each section is the surface's curve along `v` at its own `u`, and `u` runs
/// by the mean distance between sections.
///
/// # Errors
///
/// Fewer than two sections, an invalid one, two that coincide, or weights so unlike that the surface
/// between sections would have one that is not positive.
pub fn loft_sections(sections: &[BSplineCurve3]) -> GeomResult<BSplineSurface> {
    if sections.len() < 2 {
        return Err(invalid("lofting needs at least two sections"));
    }
    let read = sections
        .iter()
        .map(Spline::read)
        .collect::<GeomResult<Vec<_>>>()?;
    let along = Basis::common(read.iter().map(|s| &s.basis));
    let rows = read
        .iter()
        .map(|s| s.over(&along))
        .collect::<GeomResult<Net>>()?;
    let mut places = vec![0.0];
    for pair in rows.windows(2) {
        let apart = pair[0]
            .iter()
            .zip(&pair[1])
            .map(|(a, b)| lowered(*a).0.distance(lowered(*b).0));
        let mean = apart.sum::<Scalar>() / rows[0].len() as Scalar;
        if mean <= 0.0 {
            return Err(GeomError::Degenerate(
                "consecutive sections coincide".to_owned(),
            ));
        }
        places.push(places[places.len() - 1] + mean);
    }
    let long = places[places.len() - 1];
    places.iter_mut().for_each(|p| *p /= long);
    let across = through(&places);
    let net = raised(&rows, &across, &places)?;
    let mut made = surface(&across, &along, &net, read.iter().any(|s| s.rational))?;
    made.v_closed = sections.iter().all(|s| s.closed);
    Ok(made)
}

/// The basis for a spline through values at places, zero and one among them.
fn through(places: &[Scalar]) -> Basis {
    let degree = usize::from(degree_for(places.len()));
    Basis {
        degree,
        knots: averaged_knots(places, degree),
    }
}

/// The net along `u` that takes each row at its place.
fn raised(rows: &Net, across: &Basis, places: &[Scalar]) -> GeomResult<Net> {
    let values = across.values(places);
    let columns = transposed(rows)
        .iter()
        .map(|column| solved(&values, column))
        .collect::<GeomResult<Net>>()?;
    Ok(transposed(&columns))
}

/// Four sides of a patch: along `u` where `v` is zero and one, along `v` where `u` is zero and one.
struct Sides {
    south: Spline,
    north: Spline,
    west: Spline,
    east: Spline,
}

/// Two to four curves round, put together end to end. The first runs along `u` where `v` is zero.
fn round(curves: &[BSplineCurve3], tolerance: Tolerance) -> GeomResult<(Sides, Vec<bool>)> {
    let count = curves.len();
    if !(2..=4).contains(&count) {
        return Err(invalid(format!(
            "a patch has two to four sides, not {count}"
        )));
    }
    let mut read = curves
        .iter()
        .map(Spline::read)
        .collect::<GeomResult<Vec<_>>>()?;
    if read.iter().any(|s| s.rational) {
        return Err(invalid(
            "the sides of a patch are added up, which rational curves do not allow; fit them first",
        ));
    }
    let near = |a: Point3, b: Point3| a.distance(b) <= tolerance.linear();
    let mut turned = vec![false; count];
    // The first goes to where the second has an end, and each next one on from there.
    let meets = |s: &Spline, p: Point3| near(s.point(0.0), p) || near(s.point(1.0), p);
    turned[0] = !meets(&read[1], read[0].point(1.0));
    if turned[0] {
        read[0] = read[0].reversed();
    }
    for k in 1..count {
        let at = read[k - 1].point(1.0);
        turned[k] = !near(read[k].point(0.0), at);
        if turned[k] {
            read[k] = read[k].reversed();
        }
        if !near(read[k].point(0.0), at) {
            return Err(invalid(format!(
                "side {k} does not go on where the side before it ends"
            )));
        }
    }
    let (start, end) = (read[0].point(0.0), read[count - 1].point(1.0));
    if !near(start, end) {
        return Err(invalid("the sides do not come back to where they start"));
    }
    let mut sides = read.into_iter();
    let mut next = || sides.next();
    let (Some(south), Some(second)) = (next(), next()) else {
        return Err(invalid("a patch has two to four sides"));
    };
    let (east, north) = match next() {
        Some(third) => (second, third.reversed()),
        // Two sides: they meet at either end.
        None => (Spline::still(south.point(1.0)), second.reversed()),
    };
    // Three sides: the last is the first's start.
    let west = next().map_or_else(|| Spline::still(start), |fourth| fourth.reversed());
    Ok((
        Sides {
            south,
            north,
            west,
            east,
        },
        turned,
    ))
}

/// The bilinearly blended patch over bases that hold the sides.
fn blended(sides: &Sides, u: &Basis, v: &Basis) -> GeomResult<Net> {
    let [south, north] = [sides.south.over(u)?, sides.north.over(u)?];
    let [west, east] = [sides.west.over(v)?, sides.east.over(v)?];
    let (xs, ys) = (u.nodes(), v.nodes());
    let last = south.len() - 1;
    let one = |i: usize, j: usize| {
        let (x, y) = (xs[i], ys[j]);
        core::array::from_fn(|k| {
            let along = (1.0 - y) * south[i][k] + y * north[i][k];
            let across = (1.0 - x) * west[j][k] + x * east[j][k];
            let low = (1.0 - x) * south[0][k] + x * south[last][k];
            let high = (1.0 - x) * north[0][k] + x * north[last][k];
            along + across - (1.0 - y) * low - y * high
        })
    };
    Ok((0..xs.len())
        .map(|i| (0..ys.len()).map(|j| one(i, j)).collect())
        .collect())
}

/// The Coons patch in a boundary of two, three or four curves: the simplest surface with those for its
/// sides.
///
/// The curves go round in order, each either way; ends meet within `tolerance`. The first is the side
/// where `v` is zero. With three, the side where `u` is zero is the point where the first and last
/// meet; with two, that where `u` is one is a point too. Where ends do meet, the sides are the curves
/// to the last places.
///
/// # Errors
///
/// Fewer than two curves or more than four, rational ones, ends that do not meet, an invalid curve.
pub fn coons_surface(
    boundary: &[BSplineCurve3],
    tolerance: Tolerance,
) -> GeomResult<BSplineSurface> {
    let (sides, _) = round(boundary, tolerance)?;
    let u = Basis::common([&sides.south.basis, &sides.north.basis].into_iter());
    let v = Basis::common([&sides.west.basis, &sides.east.basis].into_iter());
    surface(&u, &v, &blended(&sides, &u, &v)?, false)
}

/// The Gordon surface over a network: it contains every curve of two families that cross.
///
/// `along` are curves along `u`, each with the `v` it lies at, and `across` curves along `v`, each with
/// its `u`; both in order, from zero to one. Curve and curve must cross where they say, within
/// `tolerance`: at the parameter of the one that the other lies at, once each curve's own runs from
/// zero to one.
///
/// ```
/// use axiolid_core::{Point3, Tolerance};
/// use axiolid_nurbs::{gordon_surface, interpolate_curve3};
///
/// // Three arches one way, crossed by three the other.
/// let arch = |f: &dyn Fn(f64) -> Point3| interpolate_curve3(&[f(0.0), f(0.5), f(1.0)]);
/// let height = |x: f64, y: f64| x * (1.0 - x) + y * (1.0 - y);
/// let (mut along, mut across) = (Vec::new(), Vec::new());
/// for s in [0.0, 0.5, 1.0] {
///     along.push((s, arch(&|t| Point3::new(t, s, height(t, s)))?));
///     across.push((s, arch(&|t| Point3::new(s, t, height(s, t)))?));
/// }
/// let roof = gordon_surface(&along, &across, Tolerance::METRE)?;
/// let top = axiolid_evaluate::surface::bspline_jet(&roof, 0.5, 0.5)?.point;
/// assert!(top.distance(Point3::new(0.5, 0.5, 0.5)) < 1e-12);
/// # Ok::<(), axiolid_contracts::GeomError>(())
/// ```
///
/// # Errors
///
/// Fewer than two curves of a family, places out of order or not from zero to one, rational or invalid
/// curves, and two that do not cross where they say.
pub fn gordon_surface(
    along: &[(Scalar, BSplineCurve3)],
    across: &[(Scalar, BSplineCurve3)],
    tolerance: Tolerance,
) -> GeomResult<BSplineSurface> {
    let family = |all: &[(Scalar, BSplineCurve3)]| -> GeomResult<(Vec<Scalar>, Vec<Spline>)> {
        let places: Vec<Scalar> = all.iter().map(|c| c.0).collect();
        let ends = places.first() == Some(&0.0) && places.last() == Some(&1.0);
        if !ends || !places.windows(2).all(|p| p[0] < p[1]) {
            return Err(invalid(
                "the curves of a network lie at places in order from zero to one",
            ));
        }
        let read = all
            .iter()
            .map(|c| Spline::read(&c.1))
            .collect::<GeomResult<Vec<_>>>()?;
        if read.iter().any(|s| s.rational) {
            return Err(invalid("the curves of a network are added up, which rational ones do not allow; fit them first"));
        }
        Ok((places, read))
    };
    let ((vs, along), (us, across)) = (family(along)?, family(across)?);
    let mut crossings: Net = Vec::with_capacity(us.len());
    for (k, (u, one)) in us.iter().zip(&across).enumerate() {
        let mut row = Vec::with_capacity(vs.len());
        for (j, (v, other)) in vs.iter().zip(&along).enumerate() {
            let apart = other.point(*u).distance(one.point(*v));
            if apart > tolerance.linear() {
                return Err(invalid(format!("curve {j} along u and curve {k} along v are {apart} apart where they should cross")));
            }
            row.push(other.at(*u));
        }
        crossings.push(row);
    }
    let (from_us, from_vs) = (through(&us), through(&vs));
    let u = Basis::common(along.iter().map(|s| &s.basis).chain([&from_us]));
    let v = Basis::common(across.iter().map(|s| &s.basis).chain([&from_vs]));
    // Each family lofted, and the surface through the crossings, which both contain.
    let rows = along
        .iter()
        .map(|s| s.over(&u))
        .collect::<GeomResult<Net>>()?;
    let one = widened(&raised(&rows, &from_vs, &vs)?, &from_vs, &v)?;
    let rows = across
        .iter()
        .map(|s| s.over(&v))
        .collect::<GeomResult<Net>>()?;
    let two = widened(&raised(&rows, &from_us, &us)?, &from_us, &u)?;
    let both = raised(&crossings, &from_us, &us)?;
    let both = transposed(&raised(&transposed(&both), &from_vs, &vs)?);
    let both = widened(&both, &from_us, &u)?;
    let both = widened(&transposed(&both), &from_vs, &v)?;
    let sum =
        |i: usize, j: usize| core::array::from_fn(|k| one[j][i][k] + two[i][j][k] - both[j][i][k]);
    let net: Net = (0..u.count())
        .map(|i| (0..v.count()).map(|j| sum(i, j)).collect())
        .collect();
    surface(&u, &v, &net, false)
}

/// A net's rows over a basis that holds that they are over.
fn widened(net: &Net, from: &Basis, to: &Basis) -> GeomResult<Net> {
    let nodes = to.nodes();
    let at = |t: &Scalar| {
        let (first, values) = from.at(*t);
        let mut row = vec![[0.0; 4]; net[0].len()];
        for (k, value) in values.into_iter().enumerate() {
            for (sum, h) in row.iter_mut().zip(&net[first + k]) {
                for (sum, h) in sum.iter_mut().zip(h) {
                    *sum += value * h;
                }
            }
        }
        row
    };
    raised(&nodes.iter().map(at).collect(), to, &nodes)
}

/// A smooth surface in a boundary, as a thin plate held there takes, through points and with slopes at
/// its sides if asked.
///
/// ```
/// use axiolid_core::{Point2, Point3, Tolerance};
/// use axiolid_nurbs::{interpolate_curve3, Plate};
///
/// let side = |a: (f64, f64), b: (f64, f64)| {
///     interpolate_curve3(&[Point3::new(a.0, a.1, 0.0), Point3::new(b.0, b.1, 0.0)])
/// };
/// let square = [
///     side((0.0, 0.0), (1.0, 0.0))?,
///     side((1.0, 0.0), (1.0, 1.0))?,
///     side((1.0, 1.0), (0.0, 1.0))?,
///     side((0.0, 1.0), (0.0, 0.0))?,
/// ];
/// // Pushed up in the middle.
/// let up = Point3::new(0.5, 0.5, 0.2);
/// let plate = Plate::new(&square).through(Point2::new(0.5, 0.5), up).solve(Tolerance::METRE)?;
/// let top = axiolid_evaluate::surface::bspline_jet(&plate, 0.5, 0.5)?.point;
/// assert!(top.distance(up) < 1e-12);
/// # Ok::<(), axiolid_contracts::GeomError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Plate {
    boundary: Vec<BSplineCurve3>,
    slopes: Vec<(usize, BSplineCurve3)>,
    points: Vec<(Point2, Point3)>,
    pieces: usize,
}

/// The most unknowns of a plate.
const MOST: usize = 3000;

impl Plate {
    /// A plate in a boundary of two, three or four curves, as [`coons_surface`] takes them.
    #[must_use]
    pub fn new(boundary: &[BSplineCurve3]) -> Self {
        Self {
            boundary: boundary.to_vec(),
            slopes: Vec::new(),
            points: Vec::new(),
            pieces: 8,
        }
    }

    /// Pass through a point at a place in the unit square.
    #[must_use]
    pub fn through(mut self, at: Point2, point: Point3) -> Self {
        self.points.push((at, point));
        self
    }

    /// Leave a side of the boundary, by its number, with a derivative: how the surface moves there for
    /// each unit of its parameter inward, along the side's own parameter. For a surface that goes on
    /// smoothly from another this is that one's derivative across the side, turned to point inward.
    #[must_use]
    pub fn slope(mut self, side: usize, inward: BSplineCurve3) -> Self {
        self.slopes.push((side, inward));
        self
    }

    /// Cut the surface into at least so many pieces each way; eight unless said.
    #[must_use]
    pub fn pieces(mut self, each_way: usize) -> Self {
        self.pieces = each_way;
        self
    }

    /// The surface with the least of its squared second derivatives, by the lengths of its sides.
    ///
    /// This is the energy of a thin plate bent a little from the flat, taken on the parameters: the
    /// solution is one linear system and has no other. It is a spline of degree three or more with
    /// continuous slopes, its sides those of the boundary.
    ///
    /// # Errors
    ///
    /// What [`coons_surface`] refuses; a side with a corner in it; places outside the unit square or
    /// taken twice; slopes of a side that is not there, or that contradict each other at a corner; more
    /// than some thousand unknowns.
    pub fn solve(&self, tolerance: Tolerance) -> GeomResult<BSplineSurface> {
        let (sides, turned) = round(&self.boundary, tolerance)?;
        let slopes = self.read_slopes(&turned)?;
        let own = |ends: [&Spline; 2], slopes: [&Option<Spline>; 2]| {
            let mut inner: Vec<Scalar> = (1..self.pieces)
                .map(|k| k as Scalar / self.pieces as Scalar)
                .collect();
            let all = ends.into_iter().chain(slopes.into_iter().flatten());
            let theirs = Basis::common(all.map(|s| &s.basis));
            // A new knot beside one there is already would make a sliver.
            inner.retain(|k| {
                theirs
                    .knots
                    .iter()
                    .all(|t| (t - k).abs() > 0.2 / self.pieces as Scalar)
            });
            let mut even = vec![0.0; 4];
            even.extend(inner);
            even.extend(vec![1.0; 4]);
            let basis = Basis::common(
                [
                    &theirs,
                    &Basis {
                        degree: 3,
                        knots: even,
                    },
                ]
                .into_iter(),
            );
            let (_, times) = collapse(&basis.knots);
            if times[1..times.len() - 1]
                .iter()
                .any(|t| *t as usize >= basis.degree)
            {
                return Err(invalid("a side of a plate has a corner in it"));
            }
            Ok(basis)
        };
        let u = own([&sides.south, &sides.north], [&slopes[0], &slopes[1]])?;
        let v = own([&sides.west, &sides.east], [&slopes[2], &slopes[3]])?;
        let mut net = blended(&sides, &u, &v)?;
        let (rows, columns) = (u.count(), v.count());
        let mut held = vec![vec![false; columns]; rows];
        for (i, row) in held.iter_mut().enumerate() {
            for (j, held) in row.iter_mut().enumerate() {
                *held = i == 0 || j == 0 || i + 1 == rows || j + 1 == columns;
            }
        }
        self.hold_slopes(&slopes, [&u, &v], &mut net, &mut held, tolerance)?;
        self.bend([&u, &v], &sides, &mut net, &held)?;
        surface(&u, &v, &net, false)
    }

    /// The slopes south, north, west and east, along `u` or `v`.
    fn read_slopes(&self, turned: &[bool]) -> GeomResult<[Option<Spline>; 4]> {
        let mut out = [None, None, None, None];
        for (side, inward) in &self.slopes {
            let Some(&back) = turned.get(*side) else {
                return Err(invalid(format!("a plate has no side {side}")));
            };
            let read = Spline::read(inward)?;
            if read.rational {
                return Err(invalid("a plate's slope along a side must not be rational"));
            }
            // The place of the side, and whether going round runs against the parameter there.
            let (place, against) = match (*side, self.boundary.len()) {
                (0, _) => (0, false),
                (1, 2) | (2, _) => (1, true),
                (1, _) => (3, false),
                _ => (2, true),
            };
            if out[place]
                .replace(if back != against {
                    read.reversed()
                } else {
                    read
                })
                .is_some()
            {
                return Err(invalid(format!("side {side} of a plate has two slopes")));
            }
        }
        Ok(out)
    }

    /// Set the second row of the net along each side with a slope.
    fn hold_slopes(
        &self,
        slopes: &[Option<Spline>; 4],
        [u, v]: [&Basis; 2],
        net: &mut Net,
        held: &mut [Vec<bool>],
        tolerance: Tolerance,
    ) -> GeomResult<()> {
        let (rows, columns) = (u.count(), v.count());
        let mut set: Vec<Vec<Option<Vec3>>> = vec![vec![None; columns]; rows];
        for (place, slope) in slopes.iter().enumerate() {
            let Some(slope) = slope else { continue };
            let (along, across) = if place < 2 { (u, v) } else { (v, u) };
            // At a clamped end the derivative is the first two rows' difference by this.
            let (p, knots) = (across.degree, &across.knots);
            let long = if place % 2 == 0 {
                knots[p + 1]
            } else {
                1.0 - knots[knots.len() - p - 2]
            };
            for (k, h) in slope.over(along)?.into_iter().enumerate() {
                let (from, to) = match place {
                    0 => ((k, 0), (k, 1)),
                    1 => ((k, columns - 1), (k, columns - 2)),
                    2 => ((0, k), (1, k)),
                    _ => ((rows - 1, k), (rows - 2, k)),
                };
                let start = lowered(net[from.0][from.1]).0;
                let wanted = start + Vec3::new(h[0], h[1], h[2]) * (long / p as Scalar);
                // Where another side's curve or slope has its say, they must agree.
                let there = if held[to.0][to.1] && set[to.0][to.1].is_none() {
                    Some(lowered(net[to.0][to.1]).0)
                } else {
                    set[to.0][to.1]
                };
                if there.is_some_and(|t| t.distance(wanted) > tolerance.linear()) {
                    return Err(invalid(
                        "a plate's slopes and sides contradict each other at a corner",
                    ));
                }
                if there.is_none() {
                    set[to.0][to.1] = Some(wanted);
                    net[to.0][to.1] = [wanted.x, wanted.y, wanted.z, 1.0];
                }
            }
        }
        for (row, set) in held.iter_mut().zip(&set) {
            for (held, set) in row.iter_mut().zip(set) {
                *held |= set.is_some();
            }
        }
        Ok(())
    }

    /// Give what is free of the net the least energy.
    fn bend(
        &self,
        [u, v]: [&Basis; 2],
        sides: &Sides,
        net: &mut Net,
        held: &[Vec<bool>],
    ) -> GeomResult<()> {
        let (rows, columns) = (u.count(), v.count());
        let free: Vec<(usize, usize)> = (0..rows)
            .flat_map(|i| (0..columns).map(move |j| (i, j)))
            .filter(|&(i, j)| !held[i][j])
            .collect();
        for (at, point) in &self.points {
            if !((0.0..=1.0).contains(&at.x) && (0.0..=1.0).contains(&at.y) && point.is_finite()) {
                return Err(invalid("a plate's points lie at places in the unit square"));
            }
        }
        let size = free.len() + self.points.len();
        if size > MOST {
            return Err(GeomError::BudgetExceeded {
                resource: "plate unknowns",
            });
        }
        if size == 0 {
            return Ok(());
        }
        let long = |a: &Spline, b: &Spline| {
            let path = |s: &Spline| {
                (0..16)
                    .map(|k| {
                        s.point(k as Scalar / 16.0)
                            .distance(s.point((k + 1) as Scalar / 16.0))
                    })
                    .sum::<Scalar>()
            };
            0.5 * (path(a) + path(b))
        };
        let (a, b) = (
            long(&sides.south, &sides.north),
            long(&sides.west, &sides.east),
        );
        // The ratio of the sides is all that matters.
        let ratio = if a > 0.0 && b > 0.0 { b / a } else { 1.0 };
        let (gram_u, gram_v) = (grams(u), grams(v));
        let energy = |(i, j): (usize, usize), (k, l): (usize, usize)| {
            let of = |x: usize, y: usize| gram_u[x][(i, k)] * gram_v[y][(j, l)];
            of(2, 0) * ratio * ratio + 2.0 * of(1, 1) + of(0, 2) / (ratio * ratio)
        };
        let mut system = Matrix::zeros(size, size);
        let mut right = vec![[0.0; 4]; size];
        for (row, &one) in free.iter().enumerate() {
            for (column, &other) in free.iter().enumerate() {
                system[(row, column)] = energy(one, other);
            }
            for i in one.0.saturating_sub(u.degree)..(one.0 + u.degree + 1).min(rows) {
                for j in one.1.saturating_sub(v.degree)..(one.1 + v.degree + 1).min(columns) {
                    if held[i][j] {
                        let by = energy(one, (i, j));
                        for (to, from) in right[row].iter_mut().zip(net[i][j]) {
                            *to -= by * from;
                        }
                    }
                }
            }
        }
        for (k, (at, point)) in self.points.iter().enumerate() {
            let ((i, along), (j, across)) = (u.at(at.x), v.at(at.y));
            let row = free.len() + k;
            let mut rest = [point.x, point.y, point.z, 1.0];
            for (x, along) in along.iter().enumerate() {
                for (y, across) in across.iter().enumerate() {
                    let (place, by) = ((i + x, j + y), along * across);
                    if let Ok(column) = free.binary_search(&place) {
                        system[(row, column)] = by;
                        system[(column, row)] = by;
                    } else {
                        for (to, from) in rest.iter_mut().zip(net[place.0][place.1]) {
                            *to -= by * from;
                        }
                    }
                }
            }
            right[row] = rest;
        }
        let found = solved(&system, &right).map_err(|_| {
            GeomError::Degenerate("a plate's points lie at one place or on its sides".to_owned())
        })?;
        for (&(i, j), h) in free.iter().zip(found) {
            net[i][j] = [h[0], h[1], h[2], 1.0];
        }
        Ok(())
    }
}

/// The integrals of products of a basis's functions, of their first and of their second derivatives.
fn grams(basis: &Basis) -> [Matrix; 3] {
    // Gauss's rule with five points: right for products up to the ninth degree.
    const RULE: [(Scalar, Scalar); 5] = [
        (0.046_910_077_030_668, 0.118_463_442_528_094_54),
        (0.230_765_344_947_158_45, 0.239_314_335_249_683_24),
        (0.5, 0.284_444_444_444_444_44),
        (0.769_234_655_052_841_5, 0.239_314_335_249_683_24),
        (0.953_089_922_969_332, 0.118_463_442_528_094_54),
    ];
    let count = basis.count();
    let mut out = [0, 1, 2].map(|_| Matrix::zeros(count, count));
    let (knots, _) = collapse(&basis.knots);
    // High degrees take each span in parts.
    let parts = basis.degree.div_ceil(4);
    for span in knots.windows(2) {
        let long = (span[1] - span[0]) / parts as Scalar;
        for part in 0..parts {
            for (at, weight) in RULE {
                let (first, all) = basis.derivatives(span[0] + long * (part as Scalar + at), 2);
                for (gram, values) in out.iter_mut().zip(&all) {
                    for (i, a) in values.iter().enumerate() {
                        for (j, b) in values.iter().enumerate() {
                            gram[(first + i, first + j)] += weight * long * a * b;
                        }
                    }
                }
            }
        }
    }
    out
}
