//! Fair curves in the plane: through given points with the least bending, as a batten held there takes,
//! or with the least change of curvature (#151, after Moreton's minimum variation curves, 1992).
//!
//! The curve is its curvature along its length, piecewise quadratic and continuous, so it is an
//! [`Intrinsic2`] as it stands. Between two points the unknowns are the length and the curvature at the
//! nodes; that it gets from one point to the next is a constraint and holds to the last places. Newton's
//! method finds where the energy is least. Every stretch only shares its direction and curvature with
//! the next, so each is eliminated by itself and the work grows with the points, not their square.

use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Frame2, Point2, Scalar, Vec2};
use axiolid_curve::{CurvatureLaw, Intrinsic2};

/// What a fair curve has as little of as it can.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum Fairness {
    /// Bending, the integral of the curvature squared: a thin batten through the points.
    #[default]
    Bending,
    /// Change of curvature, the integral of its derivative squared. Points on a circle give the circle.
    Variation,
}

/// Points for a fair curve to go through, and how it is held at them.
///
/// ```
/// use axiolid_core::Point2;
/// use axiolid_nurbs::{FairCurve, Fairness};
///
/// let points = [(0.0, 0.0), (1.0, 1.0), (2.0, 0.0), (1.0, -1.0)].map(|(x, y)| Point2::new(x, y));
/// let circle = FairCurve::new(&points).closed().least(Fairness::Variation).solve()?;
/// assert!((circle.curve.length - std::f64::consts::TAU).abs() < 1e-9);
/// assert!(circle.energy < 1e-12);
/// # Ok::<(), axiolid_contracts::GeomError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct FairCurve {
    points: Vec<Point2>,
    closed: bool,
    least: Fairness,
    tension: Scalar,
    directions: [Option<Vec2>; 2],
    curvatures: [Option<Scalar>; 2],
}

/// A fair curve; see [`FairCurve::solve`].
#[derive(Debug, Clone, PartialEq)]
pub struct FairCurveSolution {
    /// The curve, by its curvature along its length. One through points that go round ends where and as
    /// it starts.
    pub curve: Intrinsic2,
    /// The length along the curve at which it is at each point; a closed one's end is not listed.
    pub stations: Vec<Scalar>,
    /// The integral that is least, tension included.
    pub energy: Scalar,
}

impl FairCurve {
    /// A curve from the first point to the last through those between, free at its ends.
    #[must_use]
    pub fn new(points: &[Point2]) -> Self {
        Self {
            points: points.to_vec(),
            closed: false,
            least: Fairness::Bending,
            tension: 0.0,
            directions: [None; 2],
            curvatures: [None; 2],
        }
    }

    /// Go on from the last point to the first, which is not to be given twice, as smoothly as
    /// elsewhere.
    #[must_use]
    pub fn closed(mut self) -> Self {
        self.closed = true;
        self
    }

    /// Say what there is to be least of.
    #[must_use]
    pub fn least(mut self, fairness: Fairness) -> Self {
        self.least = fairness;
        self
    }

    /// Count the length too, by this much per unit. Without, a batten slides freely through its points,
    /// and one bent back sharply has no rest: longer loops always bend less.
    #[must_use]
    pub fn tension(mut self, per_length: Scalar) -> Self {
        self.tension = per_length;
        self
    }

    /// Clamp the start of an open curve along a direction.
    #[must_use]
    pub fn start_direction(mut self, along: Vec2) -> Self {
        self.directions[0] = Some(along);
        self
    }

    /// Clamp the end of an open curve along a direction.
    #[must_use]
    pub fn end_direction(mut self, along: Vec2) -> Self {
        self.directions[1] = Some(along);
        self
    }

    /// Give the curvature at the start of an open curve, positive to the left.
    #[must_use]
    pub fn start_curvature(mut self, curvature: Scalar) -> Self {
        self.curvatures[0] = Some(curvature);
        self
    }

    /// Give the curvature at the end of an open curve, positive to the left.
    #[must_use]
    pub fn end_curvature(mut self, curvature: Scalar) -> Self {
        self.curvatures[1] = Some(curvature);
        self
    }

    /// The curve with the least energy near the way the points lead: at each it turns by less than half
    /// a turn, to the side the next point is on.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for points, directions or numbers that are not finite, consecutive points at one
    /// place, too few of them, or ends given to a closed curve; `Degenerate` where no curve near has
    /// the least energy.
    pub fn solve(&self) -> GeomResult<FairCurveSolution> {
        self.check()?;
        let mut start = Start::new(self);
        let mut pieces = 4;
        let mut state = start.state(pieces);
        let mut before = start.newton(&mut state)?;
        // The energy converges with the sixth power of the pieces' size.
        while pieces < 64 {
            state = state.finer();
            pieces *= 2;
            let energy = start.newton(&mut state)?;
            let settled = (before - energy).abs() <= 1e-6 * energy.abs() + 1e-15;
            before = energy;
            if settled {
                break;
            }
        }
        Ok(start.solution(&state, before))
    }

    fn check(&self) -> GeomResult<()> {
        let invalid = |what: &str| Err(GeomError::InvalidInput(what.to_owned()));
        let count = self.points.len();
        if !self.points.iter().all(|p| p.is_finite()) {
            return invalid("the points of a fair curve must be finite");
        }
        if count < if self.closed { 3 } else { 2 } {
            return invalid("a fair curve needs two points, and three to be closed");
        }
        let wrap = self.closed.then(|| self.points[0]);
        let next = self.points.iter().skip(1).copied().chain(wrap);
        if self
            .points
            .iter()
            .zip(next)
            .any(|(a, b)| a.distance(b) <= 0.0)
        {
            return invalid("consecutive points of a fair curve coincide");
        }
        if !self.tension.is_finite() || self.tension < 0.0 {
            return invalid("the tension of a fair curve must be finite and not negative");
        }
        let given = |d: &Vec2| d.is_finite() && d.length() > 0.0;
        if !self.directions.iter().flatten().all(given)
            || !self.curvatures.iter().flatten().all(|k| k.is_finite())
        {
            return invalid(
                "directions and curvatures at the ends must be finite, and directions not zero",
            );
        }
        let held =
            self.directions.iter().flatten().count() + self.curvatures.iter().flatten().count();
        if self.closed && held > 0 {
            return invalid("a closed curve has no ends to hold");
        }
        if self.least == Fairness::Variation && self.tension == 0.0 && count + held < 3 {
            return invalid("two points alone lie on many circles, none of which varies less");
        }
        Ok(())
    }
}

/// Places and weights of Gauss's rule with six points on zero to one.
const RULE: [(Scalar, Scalar); 6] = [
    (0.033_765_242_898_423_975, 0.085_662_246_189_585_18),
    (0.169_395_306_766_867_74, 0.180_380_786_524_069_3),
    (0.380_690_406_958_401_56, 0.233_956_967_286_345_52),
    (0.619_309_593_041_598_4, 0.233_956_967_286_345_52),
    (0.830_604_693_233_132_2, 0.180_380_786_524_069_3),
    (0.966_234_757_101_576, 0.085_662_246_189_585_18),
];

/// The curve as unknowns, lengths by the mean distance of points.
#[derive(Clone)]
struct State {
    /// At each point the direction as an angle, and the curvature.
    nodes: Vec<[Scalar; 2]>,
    spans: Vec<Span>,
}

/// The unknowns between two points, and what holding the curve there takes.
#[derive(Clone)]
struct Span {
    length: Scalar,
    /// The curvature at the nodes within: the ends and middles of pieces, but for the points.
    within: Vec<Scalar>,
    force: [Scalar; 3],
}

impl State {
    /// The same curve in pieces half as long.
    fn finer(&self) -> Self {
        let count = self.nodes.len();
        let spans = self.spans.iter().enumerate().map(|(k, span)| {
            let all = span.all(self.nodes[k][1], self.nodes[(k + 1) % count][1]);
            let mut within = Vec::with_capacity(2 * all.len() - 3);
            for piece in all.windows(3).step_by(2) {
                let [a, b, c] = [piece[0], piece[1], piece[2]];
                within.extend([
                    (3.0 * a + 6.0 * b - c) / 8.0,
                    b,
                    (3.0 * c + 6.0 * b - a) / 8.0,
                    c,
                ]);
            }
            within.pop();
            Span {
                within,
                ..span.clone()
            }
        });
        Self {
            spans: spans.collect(),
            nodes: self.nodes.clone(),
        }
    }
}

impl Span {
    fn all(&self, from: Scalar, to: Scalar) -> Vec<Scalar> {
        std::iter::once(from)
            .chain(self.within.iter().copied())
            .chain([to])
            .collect()
    }
}

/// What a stretch has of energy, and by how much it misses the next point and direction there.
struct Miss {
    energy: Scalar,
    off: [Scalar; 3],
}

struct Start<'a> {
    of: &'a FairCurve,
    scale: Scalar,
    /// The way from each point to the next.
    chords: Vec<Vec2>,
    /// The angles of those, each within half a turn of the one before.
    angles: Vec<Scalar>,
    /// By how much the direction has turned where a closed curve is back.
    turn: Scalar,
    tension: Scalar,
    tables: Tables,
}

impl<'a> Start<'a> {
    fn new(of: &'a FairCurve) -> Self {
        let count = of.points.len();
        let spans = if of.closed { count } else { count - 1 };
        let ways: Vec<Vec2> = (0..spans)
            .map(|k| of.points[(k + 1) % count] - of.points[k])
            .collect();
        let scale = ways.iter().map(|w| w.length()).sum::<Scalar>() / spans as Scalar;
        let chords: Vec<Vec2> = ways.iter().map(|w| *w / scale).collect();
        let mut angles = vec![chords[0].to_angle()];
        for pair in chords.windows(2) {
            angles.push(angles[angles.len() - 1] + pair[0].angle_to(pair[1]));
        }
        let turn = if of.closed {
            angles[spans - 1] + chords[spans - 1].angle_to(chords[0]) - angles[0]
        } else {
            0.0
        };
        let tension = of.tension
            * match of.least {
                Fairness::Bending => scale * scale,
                Fairness::Variation => scale.powi(4),
            };
        Self {
            of,
            scale,
            chords,
            angles,
            turn,
            tension,
            tables: Tables::new(1),
        }
    }

    /// A first curve: at each point the direction of the circle through it and those beside it.
    fn state(&self, pieces: usize) -> State {
        let (count, spans) = (self.of.points.len(), self.chords.len());
        let size = |k: usize| self.chords[k].length();
        let mut nodes = Vec::with_capacity(count);
        for k in 0..count {
            let before = if k > 0 {
                Some((self.angles[k - 1], size(k - 1)))
            } else {
                self.of
                    .closed
                    .then(|| (self.angles[spans - 1] - self.turn, size(spans - 1)))
            };
            let after = (k < spans).then(|| (self.angles[k], size(k)));
            nodes.push(match (before, after) {
                (Some((a, u)), Some((b, v))) => {
                    [a + (b - a) * u / (u + v), 2.0 * (b - a) / (u + v)]
                }
                (Some((a, _)), None) | (None, Some((a, _))) => [a, 0.0],
                (None, None) => [0.0; 2],
            });
        }
        if !self.of.closed {
            // A free end goes on as the circle beside it does.
            if count > 2 {
                nodes[0] = [2.0 * self.angles[0] - nodes[1][0], nodes[1][1]];
                nodes[count - 1] = [
                    2.0 * self.angles[spans - 1] - nodes[count - 2][0],
                    nodes[count - 2][1],
                ];
            }
            for (end, k, span) in [(0, 0, 0), (1, count - 1, spans - 1)] {
                if let Some(along) = self.of.directions[end] {
                    nodes[k][0] = self.angles[span] + self.chords[span].angle_to(along);
                }
                if let Some(curvature) = self.of.curvatures[end] {
                    nodes[k][1] = curvature * self.scale;
                }
            }
        }
        let spans = (0..spans).map(|k| {
            let (from, to) = (nodes[k], nodes[(k + 1) % count]);
            let to_angle = to[0] + if k + 1 == count { self.turn } else { 0.0 };
            let (length, within) = first_span(
                self.chords[k],
                [from[0] - self.angles[k], to_angle - self.angles[k]],
                2 * pieces,
            );
            Span {
                length,
                within,
                force: [0.0; 3],
            }
        });
        State {
            spans: spans.collect(),
            nodes: nodes.clone(),
        }
    }

    /// The angle at the far end of a stretch.
    fn beyond(&self, state: &State, k: usize) -> Scalar {
        let count = state.nodes.len();
        state.nodes[(k + 1) % count][0] + if k + 1 == count { self.turn } else { 0.0 }
    }

    fn misses(&self, state: &State) -> Vec<Miss> {
        let count = state.nodes.len();
        let one = |(k, span): (usize, &Span)| {
            let all = span.all(state.nodes[k][1], state.nodes[(k + 1) % count][1]);
            let (_, bent) = self.tables.pull(self.of.least, &all);
            let length = span.length;
            let mut end = -self.chords[k];
            for (weight, by) in &self.tables.places {
                let angle = state.nodes[k][0] + length * dot(by, &all);
                end += Vec2::from_angle(angle) * (weight * length);
            }
            let turned = state.nodes[k][0] + length * dot(&self.tables.whole, &all);
            let energy = match self.of.least {
                Fairness::Bending => length * bent,
                Fairness::Variation => bent / length,
            };
            Miss {
                energy: energy + self.tension * length,
                off: [end.x, end.y, turned - self.beyond(state, k)],
            }
        };
        state.spans.iter().enumerate().map(one).collect()
    }

    /// Bring a curve to the least energy and give that.
    fn newton(&mut self, state: &mut State) -> GeomResult<Scalar> {
        let none =
            || GeomError::Degenerate("no curve near these points has the least energy".to_owned());
        self.tables = Tables::new(state.spans[0].within.len().div_ceil(2));
        let mut hold = 0.0;
        let mut last = Scalar::INFINITY;
        let mut misses = self.misses(state);
        for _ in 0..400 {
            if hold > 1e9 {
                return Err(none());
            }
            let Some(step) = self.step(state, hold) else {
                hold = Scalar::max(10.0 * hold, 1e-6);
                continue;
            };
            let size = step.size(state);
            // So near, energies differ by no more than their rounding, and Newton's step is right.
            if hold == 0.0 && size < 1e-6 {
                *state = state.moved(&step, 1.0);
                misses = self.misses(state);
                if size < 1e-10 || size > 0.1 * last {
                    return Ok(misses.iter().map(|m| m.energy).sum());
                }
                last = size;
                continue;
            }
            let force = step
                .spans
                .iter()
                .flat_map(|s| s.force)
                .fold(0.0, |a: Scalar, f| a.max(f.abs()));
            let merit = |all: &[Miss]| {
                let off = all
                    .iter()
                    .flat_map(|m| m.off)
                    .map(Scalar::abs)
                    .sum::<Scalar>();
                all.iter().map(|m| m.energy).sum::<Scalar>() + (2.0 * force + 1.0) * off
            };
            let had = merit(&misses);
            // A step no longer than a radian, or shorter until it gains.
            let whole = 1.0 / size.max(1.0);
            let shorter = [1.0, 0.5, 0.25, 0.1, 0.03].into_iter().find_map(|part| {
                let next = state.moved(&step, whole * part);
                let missed = self.misses(&next);
                let sound = next
                    .spans
                    .iter()
                    .zip(&self.chords)
                    .all(|(n, c)| n.length > 0.9 * c.length());
                (sound && merit(&missed) < had).then_some((next, missed, part))
            });
            let Some((next, missed, part)) = shorter else {
                hold = Scalar::max(4.0 * hold, 1e-4);
                continue;
            };
            *state = next;
            misses = missed;
            hold = match part {
                _ if part < 0.2 => Scalar::max(4.0 * hold, 1e-4),
                _ if hold < 1e-5 => 0.0,
                _ => hold / 10.0,
            };
        }
        Err(none())
    }

    /// Newton's step, held back by `hold`; its forces are the new ones and not a change.
    fn step(&self, state: &State, hold: Scalar) -> Option<State> {
        let count = state.nodes.len();
        let mut band = Band::new(2 * count);
        // Round a closed curve the points are taken from both sides in turn, so that those beside each
        // other stay near in the system.
        let place = |k: usize| match (self.of.closed, 2 * k < count) {
            (false, _) => k,
            (true, true) => 2 * k,
            (true, false) => 2 * (count - 1 - k) + 1,
        };
        let mut solved = Vec::with_capacity(state.spans.len());
        for k in 0..state.spans.len() {
            let own = self.span(state, k, hold)?;
            let ends = [place(k), place((k + 1) % count)];
            let at = [2 * ends[0], 2 * ends[0] + 1, 2 * ends[1], 2 * ends[1] + 1];
            for i in 0..4 {
                for j in 0..4 {
                    band.add(at[i], at[j], own.outer[i][j]);
                }
                band.right[at[i]] += own.outer[i][4];
            }
            solved.push((own, at));
        }
        for row in 0..2 * count {
            band.add(row, row, hold);
        }
        if !self.of.closed {
            for (end, k) in [(0, 0), (1, count - 1)] {
                if self.of.directions[end].is_some() {
                    band.fix(2 * k);
                }
                if self.of.curvatures[end].is_some() {
                    band.fix(2 * k + 1);
                }
            }
        }
        let x = band.solve()?;
        let spans = solved.into_iter().map(|(own, at)| {
            let mut inner: Vec<Scalar> = own
                .inner
                .iter()
                .map(|row| row[4] - (0..4).map(|j| row[j] * x[at[j]]).sum::<Scalar>())
                .collect();
            let force = inner.split_off(inner.len() - 3);
            let length = inner.pop().unwrap_or(0.0);
            Span {
                length,
                within: inner,
                force: [force[0], force[1], force[2]],
            }
        });
        Some(State {
            spans: spans.collect(),
            nodes: (0..count)
                .map(|k| [x[2 * place(k)], x[2 * place(k) + 1]])
                .collect(),
        })
    }

    /// The conditions of one stretch with its inner unknowns eliminated.
    fn span(&self, state: &State, k: usize, hold: Scalar) -> Option<Eliminated> {
        let count = state.nodes.len();
        let span = &state.spans[k];
        let all = span.all(state.nodes[k][1], state.nodes[(k + 1) % count][1]);
        let (n, length, tau) = (all.len(), span.length, state.nodes[k][0]);
        let [fx, fy, turning] = span.force;
        let force = Vec2::new(fx, fy);
        // The angle, the curvatures, the length: second derivatives, then derivatives of the way made.
        let mut angle = [0.0; 3];
        let mut end = -self.chords[k];
        let mut by_angle = Vec2::ZERO;
        let mut by_length = Vec2::ZERO;
        let mut by_bend = vec![Vec2::ZERO; n];
        let mut angle_bend = vec![0.0; n];
        let mut length_bend = vec![0.0; n];
        let mut bend = vec![0.0; n * n];
        for (weight, by) in &self.tables.places {
            let g = dot(by, &all);
            let along = Vec2::from_angle(tau + length * g) * *weight;
            let (a, b) = (force.dot(along), force.dot(along.perp()));
            end += along * length;
            by_angle += along.perp() * length;
            by_length += along + along.perp() * (length * g);
            angle[0] -= length * a;
            angle[1] += b - length * a * g;
            angle[2] += 2.0 * b * g - length * a * g * g;
            for (i, m) in by.iter().enumerate() {
                by_bend[i] += along.perp() * (length * length * m);
                angle_bend[i] -= length * length * a * m;
                length_bend[i] += (2.0 * length * b - length * length * a * g) * m;
                // The other half is as this one.
                let row = length.powi(3) * a * m;
                for (to, m) in bend[i * n..=i * n + i].iter_mut().zip(by) {
                    *to -= row * m;
                }
            }
        }
        let form = self.tables.form(self.of.least);
        let (pull, bent) = self.tables.pull(self.of.least, &all);
        let (slope, bend_by, mixed) = match self.of.least {
            Fairness::Bending => (bent, length, 2.0),
            Fairness::Variation => {
                angle[2] += 2.0 * bent / length.powi(3);
                (
                    -bent / (length * length),
                    1.0 / length,
                    -2.0 / (length * length),
                )
            }
        };
        let turned = tau + length * dot(&self.tables.whole, &all) - self.beyond(state, k);
        // Inner: curvatures within, length, three forces. Outer: angle and curvature at both ends.
        let inside = n - 2;
        let size = inside + 4;
        let at = |i: usize| match i {
            0 => size + 1,
            i if i == n - 1 => size + 3,
            i => i - 1,
        };
        let (l, x, y, t) = (inside, inside + 1, inside + 2, inside + 3);
        let mut m = Dense::new(size + 4, size + 5);
        let right = size + 4;
        for i in 0..n {
            for j in 0..n {
                m[(at(i), at(j))] = bend[i.max(j) * n + i.min(j)] + 2.0 * bend_by * form[i * n + j];
            }
            let whole = self.tables.whole[i];
            m.both(at(i), size, angle_bend[i]);
            m.both(at(i), l, length_bend[i] + mixed * pull[i] + turning * whole);
            m.both(at(i), x, by_bend[i].x);
            m.both(at(i), y, by_bend[i].y);
            m.both(at(i), t, length * whole);
            m[(at(i), right)] = -2.0 * bend_by * pull[i];
        }
        for i in 0..=inside {
            m[(i, i)] += hold;
        }
        m[(size, size)] = angle[0];
        m.both(size, l, angle[1]);
        m[(l, l)] += angle[2];
        m[(l, right)] = -(slope + self.tension);
        m.both(l, x, by_length.x);
        m.both(l, y, by_length.y);
        m.both(l, t, dot(&self.tables.whole, &all));
        m.both(size, x, by_angle.x);
        m.both(size, y, by_angle.y);
        m.both(size, t, 1.0);
        m.both(size + 2, t, -1.0);
        m[(x, right)] = -end.x;
        m[(y, right)] = -end.y;
        m[(t, right)] = -turned;
        m.eliminate(size)
    }

    fn solution(&self, state: &State, energy: Scalar) -> FairCurveSolution {
        let count = state.nodes.len();
        let (mut breaks, mut laws, mut stations) = (Vec::new(), Vec::new(), Vec::new());
        let mut at = 0.0;
        for (k, span) in state.spans.iter().enumerate() {
            stations.push(at * self.scale);
            let all = span.all(state.nodes[k][1], state.nodes[(k + 1) % count][1]);
            let pieces = all.len() / 2;
            let long = span.length * self.scale / pieces as Scalar;
            for (j, piece) in all.windows(3).step_by(2).enumerate() {
                let [a, b, c] = [piece[0], piece[1], piece[2]].map(|v| v / self.scale);
                breaks.push(at * self.scale + long * j as Scalar);
                laws.push(CurvatureLaw::Polynomial {
                    coefficients: vec![
                        a,
                        (4.0 * b - 3.0 * a - c) / long,
                        2.0 * (a - 2.0 * b + c) / (long * long),
                    ],
                });
            }
            at += span.length;
        }
        breaks.remove(0);
        let length = at * self.scale;
        if !self.of.closed {
            stations.push(length);
        }
        let x = Vec2::from_angle(state.nodes[0][0]);
        let per = match self.of.least {
            Fairness::Bending => self.scale,
            Fairness::Variation => self.scale.powi(3),
        };
        FairCurveSolution {
            curve: Intrinsic2::new(
                Frame2 {
                    origin: self.of.points[0],
                    x,
                    y: x.perp(),
                },
                CurvatureLaw::Piecewise { breaks, laws },
                length,
            ),
            stations,
            energy: energy / per,
        }
    }
}

impl State {
    /// Moved by a part of a step, whose forces are new ones and not a change.
    fn moved(&self, by: &Self, part: Scalar) -> Self {
        let nodes = self
            .nodes
            .iter()
            .zip(&by.nodes)
            .map(|(a, b)| [a[0] + part * b[0], a[1] + part * b[1]]);
        let spans = self.spans.iter().zip(&by.spans).map(|(a, b)| Span {
            length: a.length + part * b.length,
            within: a
                .within
                .iter()
                .zip(&b.within)
                .map(|(a, b)| a + part * b)
                .collect(),
            force: [0, 1, 2].map(|k| a.force[k] + part * (b.force[k] - a.force[k])),
        });
        Self {
            nodes: nodes.collect(),
            spans: spans.collect(),
        }
    }

    /// How far a step goes: turns in radians, lengths and curvatures by the stretch's own.
    fn size(&self, of: &Self) -> Scalar {
        let count = self.nodes.len();
        let mut most = self
            .nodes
            .iter()
            .fold(0.0, |m: Scalar, n| m.max(n[0].abs()));
        for (k, (step, span)) in self.spans.iter().zip(&of.spans).enumerate() {
            let ends = [self.nodes[k][1], self.nodes[(k + 1) % count][1]];
            let bend = step
                .within
                .iter()
                .chain(&ends)
                .fold(0.0, |m: Scalar, v| m.max(v.abs()));
            most = most
                .max(step.length.abs() / span.length)
                .max(bend * span.length);
        }
        most
    }
}

/// How the curvature at the nodes of a stretch bends and turns it, for a length of one.
struct Tables {
    /// Weights along the stretch, and per node up to there how much its curvature has turned the curve.
    places: Vec<(Scalar, Vec<Scalar>)>,
    whole: Vec<Scalar>,
    square: Vec<Scalar>,
    slope: Vec<Scalar>,
}

impl Tables {
    fn new(pieces: usize) -> Self {
        let n = 2 * pieces + 1;
        let h = 1.0 / pieces as Scalar;
        let mut places = Vec::with_capacity(6 * pieces);
        let mut whole = vec![0.0; n];
        let (mut square, mut slope) = (vec![0.0; n * n], vec![0.0; n * n]);
        let mass = [[4.0, 2.0, -1.0], [2.0, 16.0, 2.0], [-1.0, 2.0, 4.0]];
        let stiff = [[7.0, -8.0, 1.0], [-8.0, 16.0, -8.0], [1.0, -8.0, 7.0]];
        for e in 0..pieces {
            for (t, weight) in RULE {
                let (t2, t3) = (t * t, t * t * t);
                let mut by = whole[..2 * e + 3].to_vec();
                by[2 * e] += h * (t - 1.5 * t2 + 2.0 / 3.0 * t3);
                by[2 * e + 1] += h * (2.0 * t2 - 4.0 / 3.0 * t3);
                by[2 * e + 2] += h * (2.0 / 3.0 * t3 - 0.5 * t2);
                places.push((weight * h, by));
            }
            for (i, by) in [1.0, 4.0, 1.0].into_iter().enumerate() {
                whole[2 * e + i] += h * by / 6.0;
                for j in 0..3 {
                    square[(2 * e + i) * n + 2 * e + j] += h * mass[i][j] / 30.0;
                    slope[(2 * e + i) * n + 2 * e + j] += stiff[i][j] / (3.0 * h);
                }
            }
        }
        Self {
            places,
            whole,
            square,
            slope,
        }
    }

    fn form(&self, least: Fairness) -> &[Scalar] {
        match least {
            Fairness::Bending => &self.square,
            Fairness::Variation => &self.slope,
        }
    }

    /// The form applied to curvatures, and its value for them.
    fn pull(&self, least: Fairness, all: &[Scalar]) -> (Vec<Scalar>, Scalar) {
        // Only differences vary: taken from the first, equal ones cancel before they are rounded.
        let from = match least {
            Fairness::Bending => 0.0,
            Fairness::Variation => all[0],
        };
        let all: Vec<Scalar> = all.iter().map(|k| k - from).collect();
        let rows = self.form(least).chunks_exact(all.len());
        let pull: Vec<Scalar> = rows.map(|row| dot(row, &all)).collect();
        let value = dot(&pull, &all);
        (pull, value)
    }
}

/// The length of a cubic along a chord that leaves and arrives at angles to it, and its curvature at
/// all but the first and last of evenly spaced nodes, each the mean about the node.
fn first_span(chord: Vec2, turned: [Scalar; 2], nodes: usize) -> (Scalar, Vec<Scalar>) {
    const STEPS: usize = 256;
    let ends = turned.map(|a| {
        // Turned right back the cubic would have a cusp; and the farther back, the wider it swings.
        let a = a.clamp(-2.6, 2.6);
        Vec2::from_angle(a).rotate(chord) * (1.0 + a * a / 4.0)
    });
    let middle = chord * 3.0 - ends[0] - ends[1];
    let way = |t: Scalar| {
        ends[0] * (1.0 - t) * (1.0 - t) + middle * (2.0 * t * (1.0 - t)) + ends[1] * t * t
    };
    let step = 1.0 / STEPS as Scalar;
    let mut along = vec![0.0; STEPS + 1];
    let mut angle = vec![0.0; STEPS + 1];
    for k in 0..STEPS {
        let t = k as Scalar * step;
        along[k + 1] = along[k] + way(t + 0.5 * step).length() * step;
        angle[k + 1] = angle[k] + way(t).angle_to(way(t + step));
    }
    let length = along[STEPS];
    let angle_at = |s: Scalar| {
        let k = along.partition_point(|a| *a <= s).clamp(1, STEPS);
        let part = (s - along[k - 1]) / (along[k] - along[k - 1]);
        angle[k - 1] + (angle[k] - angle[k - 1]) * part
    };
    let h = length / nodes as Scalar;
    let within = (1..nodes)
        .map(|j| (angle_at((j as Scalar + 0.5) * h) - angle_at((j as Scalar - 0.5) * h)) / h);
    (length, within.collect())
}

fn dot(a: &[Scalar], b: &[Scalar]) -> Scalar {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

struct Dense {
    columns: usize,
    all: Vec<Scalar>,
}

impl std::ops::Index<(usize, usize)> for Dense {
    type Output = Scalar;
    fn index(&self, (i, j): (usize, usize)) -> &Scalar {
        &self.all[i * self.columns + j]
    }
}

impl std::ops::IndexMut<(usize, usize)> for Dense {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut Scalar {
        &mut self.all[i * self.columns + j]
    }
}

/// The inner unknowns by the four outer ones and the right side, and the conditions left on those.
struct Eliminated {
    inner: Vec<[Scalar; 5]>,
    outer: [[Scalar; 5]; 4],
}

impl Dense {
    fn new(rows: usize, columns: usize) -> Self {
        Self {
            columns,
            all: vec![0.0; rows * columns],
        }
    }

    fn both(&mut self, i: usize, j: usize, value: Scalar) {
        self[(i, j)] = value;
        self[(j, i)] = value;
    }

    /// Solve the first `size` rows for as many unknowns, and take them out of the four rows after.
    fn eliminate(mut self, size: usize) -> Option<Eliminated> {
        let width = self.columns;
        for k in 0..size {
            let pivot =
                (k..size).max_by(|&a, &b| self[(a, k)].abs().total_cmp(&self[(b, k)].abs()))?;
            if self[(pivot, k)].is_nan() || self[(pivot, k)].abs() <= 1e-13 {
                return None;
            }
            if pivot != k {
                for j in k..width {
                    self.all.swap(k * width + j, pivot * width + j);
                }
            }
            let (above, below) = self.all.split_at_mut((k + 1) * width);
            let row = &above[k * width..];
            for other in below.chunks_exact_mut(width) {
                let by = other[k] / row[k];
                if by != 0.0 {
                    for (to, from) in other[k..].iter_mut().zip(&row[k..]) {
                        *to -= by * from;
                    }
                }
            }
        }
        let mut inner = vec![[0.0; 5]; size];
        for k in (0..size).rev() {
            for c in 0..5 {
                let later: Scalar = (k + 1..size).map(|j| self[(k, j)] * inner[j][c]).sum();
                inner[k][c] = (self[(k, size + c)] - later) / self[(k, k)];
            }
        }
        let outer = [0, 1, 2, 3].map(|i| [0, 1, 2, 3, 4].map(|c| self[(size + i, size + c)]));
        Some(Eliminated { inner, outer })
    }
}

/// Unknowns that share a condition are no more than this many apart.
const NEAR: usize = 5;

/// A system whose rows reach only so far to either side.
struct Band {
    /// Row `i` from column `i - NEAR`, with room for what exchanges of rows bring in.
    rows: Vec<[Scalar; 3 * NEAR + 1]>,
    right: Vec<Scalar>,
}

impl Band {
    fn new(size: usize) -> Self {
        Self {
            rows: vec![[0.0; 3 * NEAR + 1]; size],
            right: vec![0.0; size],
        }
    }

    fn add(&mut self, i: usize, j: usize, value: Scalar) {
        self.rows[i][j + NEAR - i] += value;
    }

    /// Let an unknown be zero.
    fn fix(&mut self, k: usize) {
        self.rows[k] = [0.0; 3 * NEAR + 1];
        self.rows[k][NEAR] = 1.0;
        self.right[k] = 0.0;
    }

    fn solve(mut self) -> Option<Vec<Scalar>> {
        let size = self.rows.len();
        // Turn a row so that it starts at the column looked at.
        for (i, row) in self.rows.iter_mut().enumerate().take(NEAR) {
            row.rotate_left(NEAR - i);
        }
        for k in 0..size {
            let end = (k + NEAR + 1).min(size);
            let pivot = (k..end)
                .max_by(|&a, &b| self.rows[a][0].abs().total_cmp(&self.rows[b][0].abs()))?;
            if self.rows[pivot][0].is_nan() || self.rows[pivot][0].abs() <= 1e-13 {
                return None;
            }
            self.rows.swap(k, pivot);
            self.right.swap(k, pivot);
            let (row, right) = (self.rows[k], self.right[k]);
            for i in k + 1..end {
                let by = self.rows[i][0] / row[0];
                for (to, from) in self.rows[i].iter_mut().zip(row) {
                    *to -= by * from;
                }
                self.rows[i][0] = 0.0;
                self.rows[i].rotate_left(1);
                self.right[i] -= by * right;
            }
        }
        for k in (0..size).rev() {
            let later: Scalar = (1..(2 * NEAR + 1).min(size - k))
                .map(|j| self.rows[k][j] * self.right[k + j])
                .sum();
            self.right[k] = (self.right[k] - later) / self.rows[k][0];
        }
        Some(self.right)
    }
}
