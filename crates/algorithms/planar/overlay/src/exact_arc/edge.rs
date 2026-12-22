//! Boundary edges, exactly: segments and circular arcs from bulges.
//!
//! An arc edge from `P0` to `P1` with bulge `b` (`b = tan(theta / 4)`) lies
//! on the circle through both endpoints whose centre is
//! `C = M + (1 - b^2) / (4b) * perp(D)`, with `D = P1 - P0`, `M` the chord
//! midpoint and `perp(x, y) = (-y, x)`. Multiplying the circle equation by
//! `(4b)^2` makes every coefficient an exact dyadic:
//!
//! ```text
//! k = 4b,  kC = k*M + (1 - b^2) * perp(D)
//! k^2 |X|^2 - 2k X.(kC) + |kC|^2 - |D|^2 (1 + b^2)^2 = 0
//! ```
//!
//! Points on the arc are exactly those on the circle that lie on the side
//! `-sign(b)` of the chord line, plus the two endpoints. Along the arc,
//! `A` comes before `B` iff `sign(b) * orient(P0, A, B) > 0`: seen from
//! `P0`, the direction to a point sweeping the arc turns monotonically
//! (inscribed angle theorem), whatever the arc's size.
//!
//! Rational points on the arc come from the half-angle parametrization
//! `s = b (1 - u)`, `u in [0, 1]`:
//!
//! ```text
//! w = b (1 + s^2)^2,  g = (b - s)(1 + b s)
//! X(u) = P0 + (g / w) * ((1 - s^2) D - 2 s perp(D))
//! ```
//!
//! `u = 0` is `P0`, `u = 1` is `P1`, and a dyadic `u` gives an exact
//! dyadic homogeneous point.

use axiolid_core::Point2;
use axiolid_exact::{Arith, Dyadic};
use axiolid_guarantees::Sign;

use std::sync::Arc;

use super::point::{
    dy, orient, plainly_same, same_point, sgn, sign, Circle, Direction, Pred, Tangent, XPoint,
};

/// Which curve an edge follows.
// Edges live in short per-call vectors; boxing the arc would add an
// allocation per edge to save a few hundred bytes.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone)]
pub(crate) enum Carrier {
    /// A straight segment.
    Segment,
    /// A circular arc; `turn` is the sign of the bulge.
    Arc {
        circle: Arc<Circle>,
        turn: Sign,
        bulge: Dyadic,
    },
}

/// A conservative axis-aligned box around an edge, in plain `f64`.
///
/// Only a broad-phase filter: two edges whose boxes are apart cannot meet,
/// so their exact crossing test is skipped. Soundness needs the box to
/// contain the whole edge, never tightness; it is padded far beyond any
/// rounding in its own computation, so a missed pair would need an error
/// many orders of magnitude larger than `f64` arithmetic can make.
///
/// A box too small makes crossings vanish without any test noticing unless
/// a scene exercises it, so a change to how boxes are built needs
/// `scripts/probe_arc_overlay_mutants.py`: `tests/arc_exact_oracle.rs`
/// includes major arcs and many-edge rings for exactly this.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Bounds {
    x0: f64,
    y0: f64,
    x1: f64,
    y1: f64,
}

impl Bounds {
    pub(crate) fn around(points: &[Point2], grow: f64) -> Self {
        let mut b = Self {
            x0: f64::INFINITY,
            y0: f64::INFINITY,
            x1: f64::NEG_INFINITY,
            y1: f64::NEG_INFINITY,
        };
        for p in points {
            b.x0 = b.x0.min(p.x);
            b.y0 = b.y0.min(p.y);
            b.x1 = b.x1.max(p.x);
            b.y1 = b.y1.max(p.y);
        }
        // Relative padding: every quantity above carries a relative error
        // of a few ulps; 1e-9 of the magnitude is a million times that.
        let scale = b.x0.abs().max(b.x1.abs()).max(b.y0.abs()).max(b.y1.abs()) + grow.abs();
        let pad = grow.abs() + 1e-9 * scale + f64::MIN_POSITIVE;
        Self {
            x0: b.x0 - pad,
            y0: b.y0 - pad,
            x1: b.x1 + pad,
            y1: b.y1 + pad,
        }
    }

    /// The box holding both, or `self` alone for the first of a set.
    pub(crate) fn hull(boxes: impl Iterator<Item = Self>) -> Option<Self> {
        boxes.reduce(|a, b| Self {
            x0: a.x0.min(b.x0),
            y0: a.y0.min(b.y0),
            x1: a.x1.max(b.x1),
            y1: a.y1.max(b.y1),
        })
    }

    /// Whether the boxes share a point. Closed: touching counts.
    pub(crate) fn overlaps(&self, other: &Self) -> bool {
        self.x0 <= other.x1 && other.x0 <= self.x1 && self.y0 <= other.y1 && other.y0 <= self.y1
    }

    /// The box grown by `by` (a distance, not negative) on every side, with
    /// the same relative padding as [`Bounds::around`].
    pub(crate) fn grown(&self, by: f64) -> Self {
        let scale = self
            .x0
            .abs()
            .max(self.x1.abs())
            .max(self.y0.abs())
            .max(self.y1.abs())
            + by;
        let pad = by + 1e-9 * scale;
        Self {
            x0: self.x0 - pad,
            y0: self.y0 - pad,
            x1: self.x1 + pad,
            y1: self.y1 + pad,
        }
    }

    /// A certified lower bound on the distance between any point of this
    /// box and any point of `other`: the gap between the boxes, shrunk past
    /// the rounding of its own arithmetic. Zero when they overlap.
    pub(crate) fn gap(&self, other: &Self) -> f64 {
        let dx = (other.x0 - self.x1).max(self.x0 - other.x1).max(0.0);
        let dy = (other.y0 - self.y1).max(self.y0 - other.y1).max(0.0);
        (dx * dx + dy * dy).sqrt() * (1.0 - 1e-12)
    }

    /// Whether any coordinate is NaN, which no comparison can place.
    pub(crate) fn has_nan(&self) -> bool {
        self.x0.is_nan() || self.y0.is_nan() || self.x1.is_nan() || self.y1.is_nan()
    }

    /// The centre, for splitting sets of boxes.
    pub(crate) fn centre(&self) -> (f64, f64) {
        (0.5 * self.x0 + 0.5 * self.x1, 0.5 * self.y0 + 0.5 * self.y1)
    }

    /// Whether the box is at least as wide as it is tall.
    pub(crate) fn wider_than_tall(&self) -> bool {
        self.x1 - self.x0 >= self.y1 - self.y0
    }

    /// Whether the box lies right of every coordinate in the enclosure `x`.
    pub(crate) fn is_right_of(&self, x: (f64, f64)) -> bool {
        self.x0 > x.1
    }

    /// Whether the box may contain a point whose coordinates lie in the
    /// given enclosures.
    pub(crate) fn may_hold(&self, x: (f64, f64), y: (f64, f64)) -> bool {
        self.x0 <= x.1 && x.0 <= self.x1 && self.y0 <= y.1 && y.0 <= self.y1
    }
}

/// One input edge.
#[derive(Debug, Clone)]
pub(crate) struct Edge {
    pub(crate) p0: XPoint,
    pub(crate) p1: XPoint,
    p0f: Point2,
    d: Arc<Direction>,
    pub(crate) carrier: Carrier,
    pub(crate) bounds: Bounds,
    /// The travel direction along the edge, built once and shared by its
    /// pieces (#218).
    pub(crate) tangent: Tangent,
}

fn half(value: &Dyadic) -> Dyadic {
    value.mul(&dy(0.5))
}

/// The box of an edge from `from` to `to` with the given bulge.
///
/// Every point of the arc lies within the sagitta `|b| * |chord| / 2` of
/// the chord's box, for any bulge:
/// - a minor arc (`|b| <= 1`) stays in the band over its chord no higher
///   than the sagitta;
/// - a major arc stays within `|C - M| + r` of the chord midpoint `M`,
///   and with `|C - M| = |chord| (b^2 - 1) / (4 |b|)` and
///   `r = |chord| (1 + b^2) / (4 |b|)` that sum is the sagitta.
fn edge_bounds(from: Point2, to: Point2, bulge: f64) -> Bounds {
    let chord = ((to.x - from.x).powi(2) + (to.y - from.y).powi(2)).sqrt();
    Bounds::around(&[from, to], bulge.abs() * chord / 2.0)
}

impl Edge {
    /// The edge from `from` to `to` with the given bulge, whose exact ends
    /// `p0` and `p1` (the same two points) are given: a ring's edges share
    /// them, so a vertex is one point to every question about it (#218).
    pub(crate) fn with_ends(from: Point2, to: Point2, bulge: f64, p0: XPoint, p1: XPoint) -> Self {
        let (p0x, p0y) = (dy(from.x), dy(from.y));
        let d = (dy(to.x).sub(&p0x), dy(to.y).sub(&p0y));
        let carrier = if bulge == 0.0 {
            Carrier::Segment
        } else {
            let b = dy(bulge);
            let k = b.mul(&dy(4.0));
            let one_minus = dy(1.0).sub(&b.square());
            let mx = half(&p0x.add(&dy(to.x)));
            let my = half(&p0y.add(&dy(to.y)));
            // perp(D) = (-dy, dx)
            let kcx = k.mul(&mx).sub(&one_minus.mul(&d.1));
            let kcy = k.mul(&my).add(&one_minus.mul(&d.0));
            let chord2 = d.0.square().add(&d.1.square());
            let one_plus = dy(1.0).add(&b.square());
            let circle = Circle {
                alpha: k.square(),
                bx: dy(-2.0).mul(&k).mul(&kcx),
                by: dy(-2.0).mul(&k).mul(&kcy),
                gamma: kcx
                    .square()
                    .add(&kcy.square())
                    .sub(&chord2.mul(&one_plus.square())),
            };
            Carrier::Arc {
                circle: Arc::new(circle),
                turn: sgn(&b),
                bulge: b,
            }
        };
        let d = Arc::new(Direction::new(d.0, d.1));
        let tangent = match &carrier {
            Carrier::Segment => Tangent::Fixed(d.clone()),
            Carrier::Arc { circle, turn, .. } => Tangent::Circle(circle.clone(), *turn),
        };
        Self {
            p0,
            p1,
            p0f: from,
            d,
            carrier,
            bounds: edge_bounds(from, to, bulge),
            tangent,
        }
    }

    pub(crate) fn is_arc(&self) -> bool {
        matches!(self.carrier, Carrier::Arc { .. })
    }

    /// The exact rational point at parameter `u` in `[0, 1]`.
    pub(crate) fn point_at(&self, u: &Dyadic) -> XPoint {
        let (p0x, p0y) = (dy(self.p0f.x), dy(self.p0f.y));
        match &self.carrier {
            Carrier::Segment => XPoint::rational(
                p0x.add(&u.mul(&self.d.x)),
                p0y.add(&u.mul(&self.d.y)),
                dy(1.0),
            ),
            Carrier::Arc { bulge: b, .. } => {
                let s = b.mul(&dy(1.0).sub(u));
                let s2 = s.square();
                let w = b.mul(&dy(1.0).add(&s2).square());
                let g = b.sub(&s).mul(&dy(1.0).add(&b.mul(&s)));
                let one_minus = dy(1.0).sub(&s2);
                let two_s = dy(2.0).mul(&s);
                // V = (1 - s^2) D - 2 s perp(D), perp(D) = (-Dy, Dx)
                let vx = one_minus.mul(&self.d.x).add(&two_s.mul(&self.d.y));
                let vy = one_minus.mul(&self.d.y).sub(&two_s.mul(&self.d.x));
                XPoint::rational(
                    p0x.mul(&w).add(&g.mul(&vx)),
                    p0y.mul(&w).add(&g.mul(&vy)),
                    w,
                )
            }
        }
    }

    /// [`Edge::point_at`] at a parameter that is a double. On a segment
    /// the point's coefficients wait behind a box (#218): a piece's sample
    /// is asked about mostly where its box decides.
    pub(crate) fn point_at_f64(&self, u: f64) -> XPoint {
        match &self.carrier {
            Carrier::Segment => XPoint::along(self.p0f, self.p1.approx(), u),
            Carrier::Arc { .. } => self.point_at(&dy(u)),
        }
    }

    /// [`Edge::point_at`] in plain `f64`, for seeding searches only.
    pub(crate) fn approx_at(&self, u: f64) -> Point2 {
        let p1 = self.p1.approx();
        let (dx, dy) = (p1.x - self.p0f.x, p1.y - self.p0f.y);
        match &self.carrier {
            Carrier::Segment => Point2::new(self.p0f.x + u * dx, self.p0f.y + u * dy),
            Carrier::Arc { bulge, .. } => {
                let b = bulge.to_f64();
                let s = b * (1.0 - u);
                let w = b * (1.0 + s * s) * (1.0 + s * s);
                let f = (b - s) * (1.0 + b * s) / w;
                let one_minus = 1.0 - s * s;
                Point2::new(
                    self.p0f.x + f * (one_minus * dx + 2.0 * s * dy),
                    self.p0f.y + f * (one_minus * dy - 2.0 * s * dx),
                )
            }
        }
    }

    /// Whether `x`, known to lie on this edge's line or circle, is on the
    /// edge itself (endpoints included).
    pub(crate) fn holds(&self, x: &XPoint) -> bool {
        match &self.carrier {
            Carrier::Segment => {
                sign(Pred::Dot(&self.p0, x, &self.d)) != Sign::Negative
                    && sign(Pred::Dot(x, &self.p1, &self.d)) != Sign::Negative
            }
            Carrier::Arc { turn, .. } => {
                same_point(x, &self.p0)
                    || same_point(x, &self.p1)
                    || orient(&self.p0, &self.p1, x) == turn.flip()
            }
        }
    }

    /// For two straight edges with the same two ends: `Some(true)` when
    /// they run the same way, `Some(false)` when opposite. `None` for any
    /// other pair, which may still share points.
    pub(crate) fn same_segment(&self, other: &Self) -> Option<bool> {
        if self.is_arc() || other.is_arc() {
            return None;
        }
        // Input vertices are doubles, so the ends compare exactly.
        let (a, b) = (self.p0f, self.p1.approx());
        let (c, d) = (other.p0f, other.p1.approx());
        if a == c && b == d {
            Some(true)
        } else if a == d && b == c {
            Some(false)
        } else {
            None
        }
    }

    /// Whether `x` is one of this edge's ends, read off without arithmetic
    /// ([`plainly_same`]); `false` proves nothing.
    pub(crate) fn plainly_ends_at(&self, x: &XPoint) -> bool {
        plainly_same(x, &self.p0) || plainly_same(x, &self.p1)
    }

    /// Whether `x` lies on this edge (any point, carrier not assumed).
    pub(crate) fn contains(&self, x: &XPoint) -> bool {
        let on_carrier = match &self.carrier {
            Carrier::Segment => orient(&self.p0, &self.p1, x) == Sign::Zero,
            Carrier::Arc { circle, .. } => sign(Pred::OnCircle(x, circle)) == Sign::Zero,
        };
        on_carrier && self.holds(x)
    }

    /// Sign of `position(a) - position(b)` along the edge, both on it.
    pub(crate) fn order(&self, a: &XPoint, b: &XPoint) -> Sign {
        if same_point(a, b) {
            return Sign::Zero;
        }
        match &self.carrier {
            // position(b) - position(a) has the sign of dot(b - a, D).
            Carrier::Segment => sign(Pred::Dot(a, b, &self.d)).flip(),
            Carrier::Arc { turn, .. } => {
                if same_point(a, &self.p0) || same_point(b, &self.p1) {
                    return Sign::Negative;
                }
                if same_point(b, &self.p0) || same_point(a, &self.p1) {
                    return Sign::Positive;
                }
                // a before b iff turn * orient(P0, a, b) > 0
                let o = orient(&self.p0, a, b);
                if o == *turn {
                    Sign::Negative
                } else {
                    Sign::Positive
                }
            }
        }
    }
}

/// Points where the line `q / qw + t * e` meets `circle`, in increasing
/// `t`: none, one (tangent, `true`), or two.
///
/// Scaled by `qw^2`, the quadratic is `A t^2 + 2 B t + C` with
/// `A = alpha |e|^2 qw^2`, `B = alpha (q.e) qw + (bx ex + by ey) qw^2 / 2`,
/// `C = alpha |q|^2 + (bx qx + by qy) qw + gamma qw^2`, and the roots
/// `t = (-B +- sqrt(B^2 - A C)) / A` give points
/// `x = (qx alpha |e|^2 qw - ex B +- ex sqrt(disc)) / A`.
pub(crate) fn line_meets_circle(
    q: (&Dyadic, &Dyadic, &Dyadic),
    e: &(Dyadic, Dyadic),
    circle: &Circle,
) -> (Vec<XPoint>, bool) {
    let (qx, qy, qw) = q;
    let e2 = e.0.square().add(&e.1.square());
    let qw2 = qw.square();
    let a = circle.alpha.mul(&e2).mul(&qw2);
    let qe = qx.mul(&e.0).add(&qy.mul(&e.1));
    let b = circle
        .alpha
        .mul(&qe)
        .mul(qw)
        .add(&half(&circle.bx.mul(&e.0).add(&circle.by.mul(&e.1))).mul(&qw2));
    let c = circle
        .alpha
        .mul(&qx.square().add(&qy.square()))
        .add(&circle.bx.mul(qx).add(&circle.by.mul(qy)).mul(qw))
        .add(&circle.gamma.mul(&qw2));
    let disc = b.square().sub(&a.mul(&c));
    let base = circle.alpha.mul(&e2).mul(qw);
    let xa = qx.mul(&base).sub(&e.0.mul(&b));
    let ya = qy.mul(&base).sub(&e.1.mul(&b));
    match sgn(&disc) {
        Sign::Negative => (Vec::new(), false),
        Sign::Zero => (vec![XPoint::rational(xa, ya, a)], true),
        _ => {
            let minus = XPoint::new(
                xa.clone(),
                e.0.neg(),
                ya.clone(),
                e.1.neg(),
                a.clone(),
                disc.clone(),
            );
            let plus = XPoint::new(xa, e.0.clone(), ya, e.1.clone(), a, disc);
            (vec![minus, plus], false)
        }
    }
}

/// `orient(a, b, c)` in `f64`, when its sign is certain: the error bound
/// is Shewchuk's for the fast orientation test. `None` when the value may
/// be zero or its sign is not certain (including overflow and values near
/// underflow, where the bound does not hold).
pub(super) fn orient_f64(a: Point2, b: Point2, c: Point2) -> Option<Sign> {
    let left = (b.x - a.x) * (c.y - a.y);
    let right = (b.y - a.y) * (c.x - a.x);
    let det = left - right;
    let magnitude = left.abs() + right.abs();
    if !(magnitude >= 1e-280 && magnitude.is_finite()) {
        return None;
    }
    let bound = 3.330_669_073_875_472e-16 * magnitude;
    if det > bound {
        Some(Sign::Positive)
    } else if -det > bound {
        Some(Sign::Negative)
    } else {
        None
    }
}

/// Whether `dot(b - p, c - p) < 0` for certain: `b` and `c` leave `p` at
/// more than a right angle.
fn apart_f64(p: Point2, b: Point2, c: Point2) -> bool {
    let first = (b.x - p.x) * (c.x - p.x);
    let second = (b.y - p.y) * (c.y - p.y);
    let magnitude = first.abs() + second.abs();
    magnitude >= 1e-280
        && magnitude.is_finite()
        && -(first + second) > 3.330_669_073_875_472e-16 * magnitude
}

/// The crossings of two input segments when `f64` decides them (#173):
/// segments strictly apart, the same segment, or two segments sharing one
/// end and meeting nowhere else. `None` leaves the rest to the exact path. The
/// subdivision of a triangle soup asks mostly these questions, and the
/// exact path answered each with big-number arithmetic.
fn segments_quick(first: &Edge, second: &Edge) -> Option<Vec<XPoint>> {
    // Input vertices are doubles, so `approx` is the exact end.
    let (a, b) = (first.p0f, first.p1.approx());
    let (c, d) = (second.p0f, second.p1.approx());
    if (a == c && b == d) || (a == d && b == c) {
        return Some(vec![first.p0.clone(), first.p1.clone()]);
    }
    let sides = [
        orient_f64(a, b, c),
        orient_f64(a, b, d),
        orient_f64(c, d, a),
        orient_f64(c, d, b),
    ];
    // Both ends of one segment strictly on one side of the other's line:
    // apart, whatever the remaining signs.
    let one_side = |p: Option<Sign>, q: Option<Sign>| p.is_some() && p == q;
    if one_side(sides[0], sides[1]) || one_side(sides[2], sides[3]) {
        return Some(Vec::new());
    }
    if sides.iter().all(Option::is_some) {
        return None;
    }
    // One shared end, the other ends off each other's line: they meet
    // there and nowhere else.
    for (p, own) in [(a, &first.p0), (b, &first.p1)] {
        let far = if p == c {
            d
        } else if p == d {
            c
        } else {
            continue;
        };
        // Off the line, or on it but leaving the shared end the other
        // way (an angle over a right angle): nothing else in common.
        if orient_f64(a, b, far).is_some() || apart_f64(p, if p == a { b } else { a }, far) {
            return Some(vec![own.clone()]);
        }
    }
    None
}

/// Every point where two edges meet, endpoints included. Overlapping
/// pieces contribute the endpoints of each edge lying on the other.
pub(crate) fn crossings(first: &Edge, second: &Edge) -> Vec<XPoint> {
    let mut out: Vec<XPoint> = Vec::new();
    let mut push = |x: XPoint| {
        if first.holds(&x) && second.holds(&x) && !out.iter().any(|y| same_point(y, &x)) {
            out.push(x);
        }
    };
    let endpoints_on_each_other = |push: &mut dyn FnMut(XPoint)| {
        for p in [&first.p0, &first.p1] {
            if second.contains(p) {
                push(p.clone());
            }
        }
        for p in [&second.p0, &second.p1] {
            if first.contains(p) {
                push(p.clone());
            }
        }
    };
    match (&first.carrier, &second.carrier) {
        (Carrier::Segment, Carrier::Segment) => {
            if let Some(quick) = segments_quick(first, second) {
                return quick;
            }
            // Lines P0 + t D and Q0 + s E, with
            // t = cross(Q0 - P0, E) / cross(D, E); none when parallel.
            match XPoint::crossing(first.p0f, first.p1.approx(), second.p0f, second.p1.approx()) {
                Some(x) => push(x),
                None => endpoints_on_each_other(&mut push),
            }
        }
        (Carrier::Segment, Carrier::Arc { circle, .. })
        | (Carrier::Arc { circle, .. }, Carrier::Segment) => {
            let seg = if first.is_arc() { second } else { first };
            let (px, py) = (dy(seg.p0f.x), dy(seg.p0f.y));
            let (points, _) = line_meets_circle(
                (&px, &py, &dy(1.0)),
                &(seg.d.x.clone(), seg.d.y.clone()),
                circle,
            );
            for x in points {
                push(x);
            }
            // Endpoints landing exactly on the other edge are found by the
            // quadratic too; this keeps the rule uniform with the others.
            endpoints_on_each_other(&mut push);
        }
        (Carrier::Arc { circle: c1, .. }, Carrier::Arc { circle: c2, .. }) => {
            if c1.same_as(c2) {
                endpoints_on_each_other(&mut push);
            } else {
                // Radical line: alpha2 F1 - alpha1 F2 = u x + v y + g = 0.
                let u = c2.alpha.mul(&c1.bx).sub(&c1.alpha.mul(&c2.bx));
                let v = c2.alpha.mul(&c1.by).sub(&c1.alpha.mul(&c2.by));
                let g = c2.alpha.mul(&c1.gamma).sub(&c1.alpha.mul(&c2.gamma));
                if sgn(&u) != Sign::Zero || sgn(&v) != Sign::Zero {
                    // Q = (-u g, -v g) / n, n = u^2 + v^2; direction (-v, u).
                    let n = u.square().add(&v.square());
                    let (qx, qy) = (u.mul(&g).neg(), v.mul(&g).neg());
                    let (points, _) = line_meets_circle((&qx, &qy, &n), &(v.neg(), u), c1);
                    for x in points {
                        push(x);
                    }
                }
                // Concentric distinct circles never meet.
                endpoints_on_each_other(&mut push);
            }
        }
    }
    out
}
