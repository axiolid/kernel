//! Hatching: a family of parallel lines cut to a region (#139).
//!
//! # The family
//!
//! Lines run along one direction, each an offset from the one before, through a point that says
//! where they lie: line `k` passes through `origin + k * step`. A dash pattern starts at that
//! point on every line, so a step with a part along the lines staggers it, as bricks are, and
//! two regions hatched by one family match where they meet. Cross-hatching is two families.
//!
//! # What is exact
//!
//! Which lines pass a boundary's vertex on which side is an exact sign, and a line *through* a
//! vertex or *along* an edge is taken to pass a hair before it, as `step` goes, for every edge
//! alike. So a line meets a closed boundary an even number of times whatever it runs through,
//! and its pieces are paired without a tolerance: no piece is lost at a corner, none leaks out of
//! the region, and of two regions that share an edge a line along it belongs to one. Where on an
//! edge a line meets it is computed in `f64`.
//!
//! An arc is cut as an arc. Whether a line that all but touches one meets it twice or not at all
//! is decided in `f64`, once for both: it is worth a piece of that length, or none.

use axiolid_core::{Point2, Scalar, Vec2};
use axiolid_exact::{certify, Arith, SignExpr};
use axiolid_guarantees::Sign;

use crate::arc::{ArcRing, ArcVertex};
use crate::arc_overlay::ArcPolygon;
use crate::region::Region;

/// The farthest line from the origin's, whose number `f64` still counts exactly.
const FARTHEST: Scalar = 4_503_599_627_370_496.0;

/// Parallel lines to hatch with: line `k` passes through `origin + k * step`, where its dash
/// pattern starts, so a step with a part along the lines staggers the pattern and two regions
/// hatched by one family match where they meet. Cross-hatching is two families.
///
/// A line through a corner of a region or along an edge of it is taken to pass a hair before it,
/// as `step` goes, which is decided exactly: of two regions that share an edge a line along it
/// belongs to one.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct HatchFamily {
    /// A point on line 0, where its pattern starts.
    pub origin: Point2,
    /// The way the lines run; its length does not matter.
    pub direction: Vec2,
    /// From the pattern's start on one line to its start on the next.
    pub step: Vec2,
    /// Lengths drawn and left out in turn along each line, over and over: an even number, and
    /// a drawn length of zero is a dot. Empty draws the whole line.
    pub dashes: Vec<Scalar>,
}

impl HatchFamily {
    /// Whole lines through `origin` along `direction`, each `step` from the one before.
    #[must_use]
    pub const fn new(origin: Point2, direction: Vec2, step: Vec2) -> Self {
        Self {
            origin,
            direction,
            step,
            dashes: Vec::new(),
        }
    }

    /// Lines `spacing` apart at `angle` radians from the x axis, line 0 through `origin` and the
    /// next one to its left.
    #[must_use]
    pub fn at_angle(origin: Point2, angle: Scalar, spacing: Scalar) -> Self {
        let direction = Vec2::from_angle(angle);
        Self::new(origin, direction, direction.perp() * spacing)
    }

    /// The same lines drawn in `dashes`.
    #[must_use]
    pub fn with_dashes(self, dashes: Vec<Scalar>) -> Self {
        Self { dashes, ..self }
    }
}

/// One stroke of a hatching.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HatchStroke {
    /// The number of the line it is on.
    pub line: i64,
    /// Where it starts, going along the lines' direction.
    pub start: Point2,
    /// Where it ends: at `start` for a dot.
    pub end: Point2,
}

/// Why a region was not hatched.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum HatchError {
    /// A coordinate, bulge or length is not finite.
    NonFinite,
    /// The direction has no length, or the step none across it, so the lines are none or one.
    NoSpacing,
    /// The dash pattern has an odd number of lengths, a negative one, or no length in all.
    InvalidDashes,
    /// A region so far out, or so large beside the spacing, that its lines cannot be counted.
    OutOfRange,
    /// More strokes than the caller allows.
    TooMany {
        /// The most the caller allows.
        limit: usize,
    },
}

impl core::fmt::Display for HatchError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NonFinite => f.write_str("a coordinate, bulge or length is not finite"),
            Self::NoSpacing => f.write_str("the hatch lines have no direction or no spacing"),
            Self::InvalidDashes => {
                f.write_str("a dash pattern needs an even number of lengths, none negative")
            }
            Self::OutOfRange => f.write_str("the region is too far out to count its hatch lines"),
            Self::TooMany { limit } => write!(f, "the hatching has more than {limit} strokes"),
        }
    }
}

impl std::error::Error for HatchError {}

/// The strokes of `family` inside `region`, by line and then along it; at most `limit`.
///
/// ```
/// use axiolid_core::{Point2, Tolerance};
/// use axiolid_overlay::{hatch_region, HatchFamily, Polygon, Region, Ring};
///
/// let square = [(0.0, 0.0), (3.0, 0.0), (3.0, 3.0), (0.0, 3.0)].map(|(x, y)| Point2::new(x, y));
/// let outer = Ring { points: square.to_vec() };
/// let region = Region::new(vec![Polygon { outer, holes: vec![] }], Tolerance::METRE).unwrap();
/// let level = HatchFamily::at_angle(Point2::new(0.0, 0.5), 0.0, 1.0);
/// let strokes = hatch_region(&region, &level, 100).unwrap();
/// assert_eq!(strokes.len(), 3);
/// assert_eq!((strokes[1].start, strokes[1].end), (Point2::new(0.0, 1.5), Point2::new(3.0, 1.5)));
/// ```
///
/// # Errors
///
/// [`HatchError`]: a family that is none, and more than `limit` strokes.
pub fn hatch_region(
    region: &Region,
    family: &HatchFamily,
    limit: usize,
) -> Result<Vec<HatchStroke>, HatchError> {
    let rings: Vec<ArcRing> = region
        .boundary_rings()
        .iter()
        .map(|ring| ArcRing::from_points(&ring.points))
        .collect();
    hatch_rings(&rings, family, limit)
}

/// [`hatch_region`] for polygons with arcs, which do not overlap; what is inside an odd number of
/// their rings is hatched.
///
/// # Errors
///
/// As [`hatch_region`].
pub fn hatch(
    polygons: &[ArcPolygon],
    family: &HatchFamily,
    limit: usize,
) -> Result<Vec<HatchStroke>, HatchError> {
    let rings: Vec<ArcRing> = polygons
        .iter()
        .flat_map(|p| core::iter::once(&p.outer).chain(&p.holes))
        .cloned()
        .collect();
    hatch_rings(&rings, family, limit)
}

/// Where a line meets the boundary: how far along it from its pattern's start, and the point.
#[derive(Debug, Clone, Copy)]
struct Meeting {
    line: i64,
    along: Scalar,
    at: Point2,
}

fn hatch_rings(
    rings: &[ArcRing],
    family: &HatchFamily,
    limit: usize,
) -> Result<Vec<HatchStroke>, HatchError> {
    let lines = Lines::of(family)?;
    let mut spans: Vec<(i64, i64, Edge)> = Vec::new();
    let mut meetings: u64 = 0;
    for ring in rings {
        let n = ring.vertices.len();
        let finite = |v: &ArcVertex| v.point.is_finite() && v.bulge.is_finite();
        if !ring.vertices.iter().all(finite) {
            return Err(HatchError::NonFinite);
        }
        let levels = ring
            .vertices
            .iter()
            .map(|v| lines.level(v.point))
            .collect::<Result<Vec<i64>, _>>()?;
        for k in 0..n {
            let (from, to) = (ring.vertices[k], ring.vertices[(k + 1) % n]);
            let ends = [levels[k], levels[(k + 1) % n]];
            for (a, b, edge) in lines.pieces(from, to, ends)? {
                // The lines above the lower end, the upper one's own included.
                let (low, high) = (a.min(b), a.max(b));
                if low < high {
                    meetings += high.abs_diff(low);
                    spans.push((low + 1, high, edge));
                }
            }
        }
    }
    // Two meetings to a stroke at the least.
    if meetings / 2 > limit as u64 {
        return Err(HatchError::TooMany { limit });
    }
    let mut met: Vec<Meeting> = Vec::with_capacity(meetings as usize);
    for (low, high, edge) in spans {
        met.extend((low..=high).map(|line| lines.meet(line, &edge)));
    }
    met.sort_by(|a, b| {
        (a.line, a.along)
            .partial_cmp(&(b.line, b.along))
            .unwrap_or(core::cmp::Ordering::Equal)
    });
    let mut strokes: Vec<HatchStroke> = Vec::new();
    let mut k = 0;
    while k + 1 < met.len() {
        let start = met[k];
        let mut end = met[k + 1];
        k += 2;
        // Straight on where one region ends and the next begins.
        while k + 1 < met.len() && met[k].line == end.line && met[k].along == end.along {
            end = met[k + 1];
            k += 2;
        }
        if start.along < end.along {
            lines.dash(start, end, &mut strokes, limit)?;
        }
    }
    Ok(strokes)
}

/// A family with its numbers checked.
struct Lines<'f> {
    family: &'f HatchFamily,
    /// The direction and its left normal, of unit length.
    along: Vec2,
    across: Vec2,
    /// `direction x step`, whose sign says on which side of a line the next one is.
    turn: Scalar,
    period: Scalar,
}

/// A stretch of an edge that each line meets once.
#[derive(Debug, Clone, Copy)]
enum Edge {
    Straight(Point2, Point2),
    /// Of the circle, on the side of its centre the lines run to (`true`) or come from.
    Round(Point2, Scalar, bool),
}

impl<'f> Lines<'f> {
    fn of(family: &'f HatchFamily) -> Result<Self, HatchError> {
        let finite = family.origin.is_finite()
            && family.direction.is_finite()
            && family.step.is_finite()
            && family.dashes.iter().all(|d| d.is_finite());
        if !finite {
            return Err(HatchError::NonFinite);
        }
        let turn = family.direction.perp_dot(family.step);
        let along = family.direction.normalize_or_zero();
        // Two products that are equal round to the same, so of a step along the lines this is
        // nothing.
        if along == Vec2::ZERO || turn == 0.0 || !turn.is_finite() {
            return Err(HatchError::NoSpacing);
        }
        let period: Scalar = family.dashes.iter().sum();
        let dashes = &family.dashes;
        let sound = dashes.len().is_multiple_of(2) && dashes.iter().all(|&d| d >= 0.0);
        if !sound || (!dashes.is_empty() && period <= 0.0) {
            return Err(HatchError::InvalidDashes);
        }
        Ok(Self {
            family,
            along,
            across: along.perp(),
            turn,
            period,
        })
    }

    /// The last line, in their order, that `point` is on or beyond, exactly.
    fn level(&self, point: Point2) -> Result<i64, HatchError> {
        // On or beyond line `line`, seen from the lines before it.
        let past = |line: Scalar| {
            let side = sign(&Beyond {
                family: self.family,
                point,
                line,
            })?;
            Ok(side == Sign::Zero || (side == Sign::Positive) == (self.turn > 0.0))
        };
        let mut line = countable(self.reach(point).floor())? as Scalar;
        while !past(line)? {
            line -= 1.0;
        }
        while past(line + 1.0)? {
            line += 1.0;
        }
        Ok(line as i64)
    }

    /// How many steps `point` is from line 0, in `f64`.
    fn reach(&self, point: Point2) -> Scalar {
        self.family.direction.perp_dot(point - self.family.origin) / self.turn
    }

    /// An edge's pieces that each line meets at most once, with the levels of their ends.
    fn pieces(
        &self,
        from: ArcVertex,
        to: ArcVertex,
        [first, last]: [i64; 2],
    ) -> Result<Vec<(i64, i64, Edge)>, HatchError> {
        let chord = to.point - from.point;
        if from.is_straight() || chord == Vec2::ZERO {
            return Ok(vec![(first, last, Edge::Straight(from.point, to.point))]);
        }
        let bulge = from.bulge;
        let radius = chord.length() * (1.0 + bulge * bulge) / (4.0 * bulge.abs());
        let centre =
            from.point.midpoint(to.point) + chord.perp() * ((1.0 - bulge * bulge) / (4.0 * bulge));
        let sweep = 4.0 * bulge.atan();
        let start = (from.point - centre).to_angle();
        // Where the circle turns back across the lines: at its farthest either way.
        let across = self.across.to_angle();
        let mut turns: Vec<(Scalar, Scalar)> = Vec::new();
        for (angle, side) in [(across, 1.0), (across + core::f64::consts::PI, -1.0)] {
            // How far round the arc it comes, in the arc's own sense.
            let round = ((angle - start) * sweep.signum()).rem_euclid(core::f64::consts::TAU);
            if round > 0.0 && round < sweep.abs() {
                turns.push((round, side));
            }
        }
        turns.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut out = Vec::with_capacity(3);
        let (mut round, mut level) = (0.0, first);
        let ends = turns
            .iter()
            .map(|&(round, side)| {
                let reach = self.reach(centre + self.across * (side * radius));
                countable(reach.floor()).map(|level| (round, level))
            })
            .chain(core::iter::once(Ok((sweep.abs(), last))));
        for end in ends {
            let (next, reached) = end?;
            let middle = start + 0.5 * (round + next) * sweep.signum();
            let ahead = Vec2::from_angle(middle).dot(self.along) > 0.0;
            out.push((level, reached, Edge::Round(centre, radius, ahead)));
            (round, level) = (next, reached);
        }
        Ok(out)
    }

    /// Where the pattern of a line starts.
    fn start(&self, line: i64) -> Point2 {
        self.family.origin + self.family.step * line as Scalar
    }

    fn meet(&self, line: i64, edge: &Edge) -> Meeting {
        let start = self.start(line);
        let at = match *edge {
            Edge::Straight(a, b) => {
                // From one end whichever way it runs: two regions meet at the same points.
                let (a, b) = if (a.x, a.y) <= (b.x, b.y) {
                    (a, b)
                } else {
                    (b, a)
                };
                let [p, q] = [a, b].map(|end| self.across.dot(end - start));
                let t = if p == q {
                    0.5
                } else {
                    (p / (p - q)).clamp(0.0, 1.0)
                };
                a + (b - a) * t
            }
            Edge::Round(centre, radius, ahead) => {
                let off = self.across.dot(start - centre);
                let half = (radius * radius - off * off).max(0.0).sqrt();
                centre + self.across * off + self.along * if ahead { half } else { -half }
            }
        };
        Meeting {
            line,
            along: self.along.dot(at - start),
            at,
        }
    }

    /// Draw the line between two meetings in the pattern.
    fn dash(
        &self,
        from: Meeting,
        to: Meeting,
        out: &mut Vec<HatchStroke>,
        limit: usize,
    ) -> Result<(), HatchError> {
        let too_many = HatchError::TooMany { limit };
        let line = from.line;
        let mut draw = |start: Point2, end: Point2| {
            if out.len() >= limit {
                return Err(too_many);
            }
            out.push(HatchStroke { line, start, end });
            Ok(())
        };
        if self.family.dashes.is_empty() {
            return draw(from.at, to.at);
        }
        let first = (from.along / self.period).floor();
        let last = (to.along / self.period).floor();
        if last - first > limit as Scalar * 2.0 {
            return Err(too_many);
        }
        let origin = self.start(line);
        let mut turn = first;
        while turn <= last {
            let mut at = turn * self.period;
            for pair in self.family.dashes.as_chunks::<2>().0 {
                let (start, end) = (at, at + pair[0]);
                at = end + pair[1];
                let dot = pair[0] == 0.0 && start >= from.along && start < to.along;
                let (low, high) = (start.max(from.along), end.min(to.along));
                if low < high || dot {
                    let place = |along: Scalar| {
                        if along == from.along {
                            from.at
                        } else if along == to.along {
                            to.at
                        } else {
                            origin + self.along * along
                        }
                    };
                    draw(place(low), place(high))?;
                }
            }
            turn += 1.0;
        }
        Ok(())
    }
}

/// A line's number, where it can be counted.
fn countable(line: Scalar) -> Result<i64, HatchError> {
    // Not `>`: a NaN is out of range.
    if line.abs() <= FARTHEST {
        Ok(line as i64)
    } else {
        Err(HatchError::OutOfRange)
    }
}

/// Which side of line `line` a point is: `direction x (point - origin - line * step)`.
struct Beyond<'f> {
    family: &'f HatchFamily,
    point: Point2,
    line: Scalar,
}

impl SignExpr for Beyond<'_> {
    fn sign_in<A: Arith>(&self) -> Option<Sign> {
        let of = A::from_f64;
        let HatchFamily {
            origin,
            direction,
            step,
            ..
        } = self.family;
        let across = |x: A, y: A| of(direction.x).mul(&y).sub(&of(direction.y).mul(&x));
        let line = of(self.line);
        let x = of(self.point.x)
            .sub(&of(origin.x))
            .sub(&line.mul(&of(step.x)));
        let y = of(self.point.y)
            .sub(&of(origin.y))
            .sub(&line.mul(&of(step.y)));
        across(x, y).sign()
    }
}

fn sign(expression: &Beyond<'_>) -> Result<Sign, HatchError> {
    certify(expression).map_err(|_| HatchError::OutOfRange)
}
