//! Curves fitted open or closed, with weights, and with knots where they are needed; surfaces fitted to
//! points in no order (#150).
//!
//! [`CurveFitter`] solves one least-squares system over a knot vector it places by the points'
//! parameters. For a closed curve the control points go round, so the curve is as smooth where it
//! closes as at any knot; it is then written with clamped ends, which changes no point of it. To meet a
//! deviation, a knot is put where the curve is farthest off, between the points there, again and again: a
//! sharp bend gets its knots and the straight beside it none.

use axiolid_contracts::GeomError;
use axiolid_core::{Point2, Point3, Scalar, Vec3};
use axiolid_curve::{BSplineCurve3, KnotSpec};
use axiolid_numeric::{constrained_least_squares, least_squares, Matrix};
use axiolid_surface::BSplineSurface;

use crate::approximate::{
    approximation_knots, evaluate_surface, from_numeric, parameters_for, validate_degree,
    CurveFit3, FitResult, Parameterisation, SurfaceFit, SurfaceFitOptions,
};
use crate::fit::{basis_at, collapse, span_of};

/// How a curve is fitted to points: open or closed, with weights or without.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_nurbs::CurveFitter;
///
/// let circle: Vec<Point3> = (0..60)
///     .map(|k| (f64::from(k) * std::f64::consts::TAU / 60.0).sin_cos())
///     .map(|(s, c)| Point3::new(c, s, 0.0))
///     .collect();
/// let fit = CurveFitter::new(3).closed().fit_within(&circle, 1e-3, 40)?;
/// assert!(fit.max_deviation <= 1e-3);
/// // It ends where it starts.
/// let ends = &fit.curve.control_points;
/// assert!(ends[0].distance(ends[ends.len() - 1]) < 1e-12);
/// # Ok::<(), axiolid_contracts::GeomError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct CurveFitter {
    degree: u16,
    parameterisation: Parameterisation,
    closed: bool,
    through_ends: bool,
    smoothing: Scalar,
    corrections: usize,
    weights: Vec<Scalar>,
}

impl CurveFitter {
    /// An open curve of a degree, by chord lengths and nothing else.
    #[must_use]
    pub fn new(degree: u16) -> Self {
        Self {
            degree,
            parameterisation: Parameterisation::ChordLength,
            closed: false,
            through_ends: false,
            smoothing: 0.0,
            corrections: 0,
            weights: Vec::new(),
        }
    }

    /// Assign the points' parameters in another way.
    #[must_use]
    pub fn parameterisation(mut self, by: Parameterisation) -> Self {
        self.parameterisation = by;
        self
    }

    /// Close the curve: after the last point comes the first, which is not to be given twice.
    #[must_use]
    pub fn closed(mut self) -> Self {
        self.closed = true;
        self
    }

    /// Start an open curve at the first point and end it at the last, exactly.
    #[must_use]
    pub fn through_ends(mut self) -> Self {
        self.through_ends = true;
        self
    }

    /// Hold the control points' second differences down by this weight, against noise and for spans
    /// with few points.
    #[must_use]
    pub fn smoothing(mut self, weight: Scalar) -> Self {
        self.smoothing = weight;
        self
    }

    /// Bring each point's parameter nearer to its nearest place on the curve and solve again, so many
    /// times.
    #[must_use]
    pub fn corrections(mut self, times: usize) -> Self {
        self.corrections = times;
        self
    }

    /// Weigh the squared distance of each point; none means one each. A point of weight zero is no
    /// more than a parameter, and its distance is not counted.
    #[must_use]
    pub fn weights(mut self, weights: &[Scalar]) -> Self {
        self.weights = weights.to_vec();
        self
    }

    /// The curve of so many control points nearest to `points`; a closed curve is written with as many
    /// more as its degree.
    ///
    /// # Errors
    ///
    /// Refuses points, weights, a degree or a smoothing that are no numbers to go by, control points
    /// fewer than one more than the degree or more than the points that weigh anything, consecutive
    /// points at one place unless parameters are uniform, ends to go through on a closed curve, and a
    /// system with no single answer.
    pub fn fit(&self, points: &[Point3], control_points: usize) -> FitResult<CurveFit3> {
        let set = self.read(points)?;
        let degree = usize::from(self.degree);
        if control_points <= degree || control_points > set.counted {
            return Err(GeomError::InvalidInput(format!(
                "control point count {control_points} must be between {} and {}",
                degree + 1,
                set.counted
            )));
        }
        let breaks = self.breaks(&set.parameters, control_points);
        Ok(self.solve(points, &set, breaks)?.into_fit(self))
    }

    /// A curve no farther than `deviation` from any point, with knots where they are needed and no more
    /// than `most` control points.
    ///
    /// # Errors
    ///
    /// Those of [`CurveFitter::fit`], a deviation that is negative or no number, and
    /// `GeomError::BudgetExceeded` where `most` control points or the points themselves do not do.
    pub fn fit_within(
        &self,
        points: &[Point3],
        deviation: Scalar,
        most: usize,
    ) -> FitResult<CurveFit3> {
        if !deviation.is_finite() || deviation < 0.0 {
            return Err(GeomError::InvalidInput(
                "a deviation must be finite and not negative".to_owned(),
            ));
        }
        let set = self.read(points)?;
        let degree = usize::from(self.degree);
        let spent = || GeomError::BudgetExceeded {
            resource: "control points",
        };
        let least = degree + 1;
        if least > most || least > set.counted {
            return Err(spent());
        }
        let mut breaks = self.breaks(&set.parameters, least);
        loop {
            let solved = self.solve(points, &set, breaks)?;
            if solved.max <= deviation {
                return Ok(solved.into_fit(self));
            }
            // Per span its points' parameters, and how far off the farthest is.
            let mut spans: Vec<(Vec<Scalar>, Scalar)> =
                vec![(Vec::new(), 0.0); solved.breaks.len() - 1];
            for ((&t, off), weight) in solved.parameters.iter().zip(&solved.off).zip(&set.weights) {
                if *weight > 0.0 {
                    let after = solved.breaks.partition_point(|b| *b <= t);
                    let k = after.clamp(1, spans.len()) - 1;
                    spans[k].0.push(t);
                    spans[k].1 = spans[k].1.max(*off);
                }
            }
            // The middle of each span's points, so that both halves have one.
            let halves: Vec<Option<Scalar>> = spans
                .iter_mut()
                .map(|(parameters, _)| {
                    parameters.sort_by(Scalar::total_cmp);
                    let half = parameters.len() / 2;
                    let apart = half > 0 && parameters[half - 1] < parameters[half];
                    apart.then(|| parameters[half - 1].midpoint(parameters[half]))
                })
                .collect();
            // A bend with too few knots throws the curve off beside it too, so only the spans about as
            // far off as the farthest are halved. Where those are down to a point each, the nearest
            // spans that are not give the curve its freedom.
            let bad: Vec<usize> = (0..spans.len())
                .filter(|&k| spans[k].1 > deviation.max(0.5 * solved.max))
                .collect();
            let mut chosen: Vec<usize> = bad
                .iter()
                .copied()
                .filter(|&k| halves[k].is_some())
                .collect();
            if chosen.is_empty() {
                for &k in &bad {
                    chosen.extend((0..k).rev().find(|&i| halves[i].is_some()));
                    chosen.extend((k + 1..spans.len()).find(|&i| halves[i].is_some()));
                }
                chosen.sort_unstable();
                chosen.dedup();
            }
            let room = most.min(set.counted) - self.count(&solved.breaks);
            let mut next = solved.breaks;
            let had = next.len();
            next.extend(chosen.into_iter().filter_map(|k| halves[k]).take(room));
            if next.len() == had {
                return Err(spent());
            }
            next.sort_by(Scalar::total_cmp);
            next.dedup();
            breaks = next;
        }
    }

    /// The control points a knot vector with these breaks has.
    fn count(&self, breaks: &[Scalar]) -> usize {
        breaks.len() - 1
            + if self.closed {
                0
            } else {
                usize::from(self.degree)
            }
    }

    fn read(&self, points: &[Point3]) -> FitResult<Set> {
        let invalid = |what: &str| Err(GeomError::InvalidInput(what.to_owned()));
        validate_degree(self.degree)?;
        if points.len() < if self.closed { 3 } else { 2 } {
            return invalid("fitting needs at least two points, and three for a closed curve");
        }
        if !points.iter().all(|p| p.is_finite()) {
            return invalid("fitting points must be finite");
        }
        if !self.smoothing.is_finite() || self.smoothing < 0.0 {
            return invalid("smoothing weight must be finite and non-negative");
        }
        if !self.weights.is_empty() && self.weights.len() != points.len() {
            return invalid("there must be one weight for each point, or none");
        }
        if !self.weights.iter().all(|w| w.is_finite() && *w >= 0.0) {
            return invalid("weights must be finite and non-negative");
        }
        if self.closed && self.through_ends {
            return invalid("a closed curve has no ends to go through");
        }
        let weights = if self.weights.is_empty() {
            vec![1.0; points.len()]
        } else {
            self.weights.clone()
        };
        let parameters = if self.closed {
            // Round and back to the first, whose second parameter is one.
            let mut round = points.to_vec();
            round.push(points[0]);
            let mut all = parameters_for(&round, self.parameterisation)?;
            all.pop();
            all
        } else {
            parameters_for(points, self.parameterisation)?
        };
        Ok(Set {
            counted: weights.iter().filter(|w| **w > 0.0).count(),
            parameters,
            weights,
        })
    }

    /// Breaks between spans for so many control points, each span with about as many points.
    fn breaks(&self, parameters: &[Scalar], control_points: usize) -> Vec<Scalar> {
        let degree = usize::from(self.degree);
        if !self.closed {
            let knots = approximation_knots(parameters, degree, control_points);
            let mut breaks = knots[degree..=control_points].to_vec();
            breaks.dedup();
            return breaks;
        }
        let count = parameters.len();
        let at = |k: usize| if k == count { 1.0 } else { parameters[k] };
        (0..=control_points)
            .map(|j| {
                let place = j as Scalar * count as Scalar / control_points as Scalar;
                let k = (place.floor() as usize).min(count);
                let part = place - k as Scalar;
                if k == count {
                    1.0
                } else {
                    at(k) + (at(k + 1) - at(k)) * part
                }
            })
            .collect()
    }

    /// The whole knot vector: clamped, or going on round past both ends.
    fn knots(&self, breaks: &[Scalar]) -> Vec<Scalar> {
        let degree = usize::from(self.degree);
        let spans = breaks.len() - 1;
        if !self.closed {
            let mut knots = vec![breaks[0]; degree];
            knots.extend_from_slice(breaks);
            knots.extend(std::iter::repeat_n(breaks[spans], degree));
            return knots;
        }
        let turn = |k: isize| {
            let spans = spans as isize;
            breaks[k.rem_euclid(spans) as usize] + k.div_euclid(spans) as Scalar
        };
        (-(degree as isize)..=(spans + degree) as isize)
            .map(turn)
            .collect()
    }

    fn solve(&self, points: &[Point3], set: &Set, breaks: Vec<Scalar>) -> FitResult<Solved> {
        let degree = usize::from(self.degree);
        let knots = self.knots(&breaks);
        let count = self.count(&breaks);
        // The basis functions past the last control point are the first ones again.
        let last = knots.len() - degree - 2;
        let mut parameters = set.parameters.clone();
        let mut control = self.system(points, set, &parameters, &knots, count, last)?;
        for _ in 0..self.corrections {
            for (t, p) in parameters.iter_mut().zip(points) {
                let (at, way) = place(&control, &knots, degree, last, *t);
                let speed = way.length_squared();
                if speed > 0.0 {
                    let moved = *t - (at - *p).dot(way) / speed;
                    *t = if self.closed {
                        moved.rem_euclid(1.0)
                    } else {
                        moved.clamp(0.0, 1.0)
                    };
                }
            }
            if self.through_ends {
                parameters[0] = 0.0;
                parameters[points.len() - 1] = 1.0;
            }
            control = self.system(points, set, &parameters, &knots, count, last)?;
        }
        let off: Vec<Scalar> = points
            .iter()
            .zip(&parameters)
            .map(|(p, t)| place(&control, &knots, degree, last, *t).0.distance(*p))
            .collect();
        let counted = || {
            off.iter()
                .zip(&set.weights)
                .filter(|(_, w)| **w > 0.0)
                .map(|(d, _)| *d)
        };
        Ok(Solved {
            max: counted().fold(0.0, Scalar::max),
            rms: (counted().map(|d| d * d).sum::<Scalar>() / set.counted.max(1) as Scalar).sqrt(),
            off,
            parameters,
            breaks,
            knots,
            control,
        })
    }

    fn system(
        &self,
        points: &[Point3],
        set: &Set,
        parameters: &[Scalar],
        knots: &[Scalar],
        count: usize,
        last: usize,
    ) -> FitResult<Vec<Point3>> {
        let degree = usize::from(self.degree);
        let smooth = match (self.smoothing > 0.0, self.closed) {
            (true, true) => count,
            (true, false) => count.saturating_sub(2),
            _ => 0,
        };
        let mut a = Matrix::zeros(points.len() + smooth, count);
        let mut b = vec![Vec3::ZERO; points.len() + smooth];
        for (row, (&t, weight)) in parameters.iter().zip(&set.weights).enumerate() {
            let by = weight.sqrt();
            let span = span_of(knots, last, degree, t);
            for (k, value) in basis_at(span, t, degree, knots).into_iter().enumerate() {
                a[(row, (span - degree + k) % count)] += by * value;
            }
            b[row] = points[row] * by;
        }
        for k in 0..smooth {
            for (step, by) in [(0, 1.0), (1, -2.0), (2, 1.0)] {
                a[(points.len() + k, (k + step) % count)] += by * self.smoothing.sqrt();
            }
        }
        let mut out = vec![Point3::ZERO; count];
        for axis in 0..3 {
            let side: Vec<Scalar> = b.iter().map(|b| b[axis]).collect();
            let x = if self.through_ends {
                let mut c = Matrix::zeros(2, count);
                c[(0, 0)] = 1.0;
                c[(1, count - 1)] = 1.0;
                let ends = [points[0][axis], points[points.len() - 1][axis]];
                constrained_least_squares(&a, &side, &c, &ends)
                    .map_err(from_numeric)?
                    .x
            } else {
                least_squares(&a, &side).map_err(from_numeric)?.x
            };
            for (p, x) in out.iter_mut().zip(x) {
                p[axis] = x;
            }
        }
        Ok(out)
    }
}

/// Points read and found to serve.
struct Set {
    parameters: Vec<Scalar>,
    weights: Vec<Scalar>,
    /// How many weigh anything.
    counted: usize,
}

struct Solved {
    max: Scalar,
    rms: Scalar,
    /// Per point its distance at its parameter.
    off: Vec<Scalar>,
    parameters: Vec<Scalar>,
    breaks: Vec<Scalar>,
    knots: Vec<Scalar>,
    control: Vec<Point3>,
}

impl Solved {
    fn into_fit(self, by: &CurveFitter) -> CurveFit3 {
        let degree = usize::from(by.degree);
        let (control_points, knots) = if by.closed {
            clamped(&self.control, &self.knots, &self.breaks, degree)
        } else {
            (self.control, self.knots)
        };
        let (knots, multiplicities) = collapse(&knots);
        CurveFit3 {
            curve: BSplineCurve3 {
                degree: by.degree,
                control_points,
                knots,
                multiplicities,
                weights: None,
                knot_spec: KnotSpec::Unspecified,
                closed: by.closed,
                self_intersect: None,
            },
            max_deviation: self.max,
            rms_deviation: self.rms,
        }
    }
}

/// The point at `t` and the derivative there, of control points that go round.
fn place(
    control: &[Point3],
    knots: &[Scalar],
    degree: usize,
    last: usize,
    t: Scalar,
) -> (Point3, Vec3) {
    let count = control.len();
    let span = span_of(knots, last, degree, t);
    let at = |k: usize| control[k % count];
    let sum = basis_at(span, t, degree, knots).into_iter().enumerate();
    let point = sum.map(|(k, b)| at(span - degree + k) * b).sum();
    let lower = basis_at(span, t, degree - 1, knots).into_iter().enumerate();
    let way = lower
        .map(|(k, b)| {
            let i = span - degree + k;
            (at(i + 1) - at(i)) * (b * degree as Scalar / (knots[i + degree + 1] - knots[i + 1]))
        })
        .sum();
    (point, way)
}

/// The control points of the same curve over knots clamped at both ends.
///
/// A control point is the curve's polar form at the knots after its first: any span the control point
/// has a say in gives it, by de Boor's scheme with one of those knots at each step.
fn clamped(
    control: &[Point3],
    round: &[Scalar],
    breaks: &[Scalar],
    degree: usize,
) -> (Vec<Point3>, Vec<Scalar>) {
    let spans = breaks.len() - 1;
    let mut knots = vec![breaks[0]; degree];
    knots.extend_from_slice(breaks);
    knots.extend(std::iter::repeat_n(breaks[spans], degree));
    let polar = |i: usize| {
        // The clamped knots `i ..= i + degree + 1` bound its spans; take the middle one that there is.
        let span = (i + degree / 2).clamp(degree, degree + spans - 1);
        // The same span among the knots that go round has the same number.
        let mut d: Vec<Point3> = (span - degree..=span)
            .map(|k| control[k % control.len()])
            .collect();
        for r in 1..=degree {
            let u = knots[i + r];
            for j in (r..=degree).rev() {
                let k = span - degree + j;
                let (lo, hi) = (round[k], round[k + degree + 1 - r]);
                let part = (u - lo) / (hi - lo);
                d[j] = d[j - 1] + (d[j] - d[j - 1]) * part;
            }
        }
        d[degree]
    };
    let mut out: Vec<Point3> = (0..spans + degree).map(polar).collect();
    // One point, found twice.
    let end = out.len() - 1;
    out[end] = out[0];
    (out, knots)
}

/// How a surface is held where points are few, and how much each point counts.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ScatteredFit {
    /// The weight of the control net's second differences along both of its ways. Above zero it also
    /// carries the surface over places without points.
    pub smoothing: Scalar,
    /// Per point the weight of its squared distance; none means one each.
    pub weights: Vec<Scalar>,
}

/// Fit a surface to points in no order, all control points at once, each point at a parameter given.
///
/// `parameters` lie in the unit square, one for each point: their places on a plane or another simple
/// surface near them serve. Of `options` everything counts but the parameterisation. For points that
/// fill a grid, without weights and smoothing, this is what [`fit_surface_grid`](crate::fit_surface_grid)
/// finds by rows and columns.
///
/// # Errors
///
/// Refuses points and parameters that are not finite, not as many of one as of the other or out of the
/// square, weights and a smoothing that are no numbers to go by, fewer control points along a way than
/// one more than the degree, and a system with no single answer: without smoothing every part of the
/// surface needs points.
pub fn fit_surface_scattered(
    points: &[Point3],
    parameters: &[Point2],
    options: &SurfaceFitOptions,
    held: &ScatteredFit,
) -> FitResult<SurfaceFit> {
    let invalid = |what: &str| Err(GeomError::InvalidInput(what.to_owned()));
    let degrees = [
        validate_degree(options.u_degree)?,
        validate_degree(options.v_degree)?,
    ];
    let counts = [options.u_control_count, options.v_control_count];
    if points.len() < 2 || points.len() != parameters.len() {
        return invalid("a surface needs points, and as many parameters");
    }
    if !points.iter().all(|p| p.is_finite()) {
        return invalid("fitting points must be finite");
    }
    if !parameters
        .iter()
        .all(|p| (0.0..=1.0).contains(&p.x) && (0.0..=1.0).contains(&p.y))
    {
        return invalid("parameters must lie in the unit square");
    }
    if !held.smoothing.is_finite() || held.smoothing < 0.0 {
        return invalid("smoothing weight must be finite and non-negative");
    }
    if !held.weights.is_empty() && held.weights.len() != points.len()
        || !held.weights.iter().all(|w| w.is_finite() && *w >= 0.0)
    {
        return invalid("weights must be finite and non-negative, one for each point or none");
    }
    if (0..2).any(|way| counts[way] <= degrees[way]) {
        return invalid("a surface needs more control points along each way than its degree there");
    }
    let knots = [0, 1].map(|way| {
        let mut along: Vec<Scalar> = parameters.iter().map(|p| p[way]).collect();
        along.sort_by(Scalar::total_cmp);
        // The places, and not how many points each has.
        along.dedup();
        if along.len() < counts[way] {
            // Fewer places than control points: smoothing has to do, over even knots.
            let steps = counts[way] - degrees[way];
            let mut even = vec![0.0; degrees[way]];
            even.extend((0..=steps).map(|k| k as Scalar / steps as Scalar));
            even.extend(vec![1.0; degrees[way]]);
            even
        } else {
            approximation_knots(&along, degrees[way], counts[way])
        }
    });
    let [rows, columns] = counts;
    let smooth = if held.smoothing > 0.0 {
        rows.saturating_sub(2) * columns + rows * columns.saturating_sub(2)
    } else {
        0
    };
    let mut a = Matrix::zeros(points.len() + smooth, rows * columns);
    let mut b = vec![Vec3::ZERO; points.len() + smooth];
    let weight = |k: usize| held.weights.get(k).copied().unwrap_or(1.0);
    for (row, (p, at)) in points.iter().zip(parameters).enumerate() {
        let by = weight(row).sqrt();
        let [(i, u), (j, v)] = [0, 1].map(|way| {
            let span = span_of(&knots[way], counts[way] - 1, degrees[way], at[way]);
            (
                span - degrees[way],
                basis_at(span, at[way], degrees[way], &knots[way]),
            )
        });
        for (x, u) in u.iter().enumerate() {
            for (y, v) in v.iter().enumerate() {
                a[(row, (i + x) * columns + j + y)] = by * u * v;
            }
        }
        b[row] = *p * by;
    }
    if smooth > 0 {
        let by = held.smoothing.sqrt();
        let along =
            (0..rows - 2).flat_map(|i| (0..columns).map(move |j| (i * columns + j, columns)));
        let across = (0..rows).flat_map(|i| (0..columns - 2).map(move |j| (i * columns + j, 1)));
        for (k, (from, step)) in along.chain(across).enumerate() {
            for (n, value) in [(0, by), (1, -2.0 * by), (2, by)] {
                a[(points.len() + k, from + n * step)] = value;
            }
        }
    }
    let mut net = vec![vec![Point3::ZERO; columns]; rows];
    for axis in 0..3 {
        let side: Vec<Scalar> = b.iter().map(|b| b[axis]).collect();
        let x = least_squares(&a, &side).map_err(from_numeric)?.x;
        for (k, x) in x.into_iter().enumerate() {
            net[k / columns][k % columns][axis] = x;
        }
    }
    let (mut most, mut sum, mut counted) = (0.0, 0.0, 0);
    for (k, (p, at)) in points.iter().zip(parameters).enumerate() {
        if weight(k) > 0.0 {
            let found = evaluate_surface(
                &net, &knots[0], degrees[0], &knots[1], degrees[1], at.x, at.y,
            );
            let off = found.distance(*p);
            most = Scalar::max(most, off);
            sum += off * off;
            counted += 1;
        }
    }
    let [(u_knots, u_multiplicities), (v_knots, v_multiplicities)] = knots.map(|k| collapse(&k));
    Ok(SurfaceFit {
        surface: BSplineSurface {
            u_degree: options.u_degree,
            v_degree: options.v_degree,
            control_points: net,
            u_knots,
            u_multiplicities,
            v_knots,
            v_multiplicities,
            weights: None,
            u_closed: false,
            v_closed: false,
            knot_spec: KnotSpec::Unspecified,
            self_intersect: None,
        },
        max_deviation: most,
        rms_deviation: (sum / counted.max(1) as Scalar).sqrt(),
    })
}
