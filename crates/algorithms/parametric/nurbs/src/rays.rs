//! Lines against a B-spline surface, and the surface's point nearest to one
//! (#569): many questions to one surface, each answered from its Bezier
//! patches.
//!
//! Seen along a line, a patch is a map of its parameters to the plane across,
//! `(a, b)`, and the line meets it where both are zero. A piece whose hull
//! lies off the line is dropped. One over which every matrix within the bounds
//! of the map's derivatives can be inverted holds at most one meeting, which
//! Newton's method finds. Where the map folds, the line runs along the surface
//! nearby: there the piece is read as a parabola over the fold, whose top says
//! whether the line crosses twice, touches, or passes by.

use axiolid_core::{Point2, Point3, Scalar, Vec2, Vec3};
use axiolid_curve::BSplineSurface;

use crate::spline_field::bezier_net;

/// Halvings of a piece before it is taken as it is.
const DEEPEST: usize = 48;
/// Pieces looked at for one question.
const MOST: usize = 20_000;

/// A polynomial patch over a piece of a surface's parameters: homogeneous
/// Bezier points in the axes of a question, or the surface's own.
#[derive(Debug, Clone)]
struct Net {
    p: usize,
    q: usize,
    /// `(x w, y w, z w, w)`, `v` running first.
    points: Vec<[Scalar; 4]>,
    lo: Point2,
    hi: Point2,
}

/// A point of the surface with its first derivatives.
#[derive(Debug, Clone, Copy)]
struct Jet {
    at: Vec3,
    u: Vec3,
    v: Vec3,
}

impl Net {
    fn row(&self) -> usize {
        self.q + 1
    }

    /// The ranges of the coordinates over the piece.
    fn hull(&self) -> (Vec3, Vec3) {
        let mut lo = Vec3::splat(Scalar::INFINITY);
        let mut hi = Vec3::splat(Scalar::NEG_INFINITY);
        for h in &self.points {
            let p = Vec3::new(h[0], h[1], h[2]) / h[3];
            lo = lo.min(p);
            hi = hi.max(p);
        }
        (lo, hi)
    }

    /// Both halves along one parameter.
    fn halves(&self, along_u: bool) -> [Self; 2] {
        let (mut first, mut second) = (self.clone(), self.clone());
        let row = self.row();
        let (lines, n, step) = if along_u {
            (row, self.p, row)
        } else {
            (self.p + 1, self.q, 1)
        };
        for line in 0..lines {
            let start = if along_u { line } else { line * row };
            let mut w: Vec<[Scalar; 4]> = (0..=n).map(|k| self.points[start + k * step]).collect();
            for k in 0..=n {
                first.points[start + k * step] = w[0];
                second.points[start + (n - k) * step] = w[n - k];
                for i in 0..n - k {
                    let next = w[i + 1];
                    w[i].iter_mut()
                        .zip(next)
                        .for_each(|(c, d)| *c = 0.5 * (*c + d));
                }
            }
        }
        let middle = (self.lo + self.hi) * 0.5;
        if along_u {
            (first.hi.x, second.lo.x) = (middle.x, middle.x);
        } else {
            (first.hi.y, second.lo.y) = (middle.y, middle.y);
        }
        [first, second]
    }

    /// The point and derivatives at `(s, t)` of the unit square, by which the
    /// derivatives are too.
    fn jet(&self, s: Scalar, t: Scalar) -> Jet {
        let row = self.row();
        let sum = |a: [Scalar; 4], b: [Scalar; 4], x: Scalar| -> [Scalar; 4] {
            core::array::from_fn(|k| a[k] + (b[k] - a[k]) * x)
        };
        // Down to two points along `v` in each row, then along `u`.
        let ends = |points: &mut Vec<[Scalar; 4]>, x: Scalar| {
            while points.len() > 2 {
                for i in 0..points.len() - 1 {
                    points[i] = sum(points[i], points[i + 1], x);
                }
                points.pop();
            }
            (points[0], points[1])
        };
        let mut left = Vec::with_capacity(self.p + 1);
        let mut right = Vec::with_capacity(self.p + 1);
        for a in 0..=self.p {
            let mut line = self.points[a * row..(a + 1) * row].to_vec();
            let (l, r) = ends(&mut line, t);
            left.push(l);
            right.push(r);
        }
        let ((l0, l1), (r0, r1)) = (ends(&mut left, s), ends(&mut right, s));
        let (l, r) = (sum(l0, l1, s), sum(r0, r1, s));
        let h = sum(l, r, t);
        let (at_0, at_1) = (sum(l0, r0, t), sum(l1, r1, t));
        let du: [Scalar; 4] = core::array::from_fn(|k| self.p as Scalar * (at_1[k] - at_0[k]));
        let dv: [Scalar; 4] = core::array::from_fn(|k| self.q as Scalar * (r[k] - l[k]));
        let flat = |c: [Scalar; 4]| Vec3::new(c[0], c[1], c[2]);
        let at = flat(h) / h[3];
        Jet {
            at,
            u: (flat(du) - at * du[3]) / h[3],
            v: (flat(dv) - at * dv[3]) / h[3],
        }
    }

    /// Ranges of the derivatives of `x` and `y`, homogeneous, along `u` and
    /// `v`: rows of the map's matrix up to a positive factor, where it is zero.
    fn turns(&self) -> [[(Scalar, Scalar); 2]; 2] {
        let row = self.row();
        let mut out = [[(Scalar::INFINITY, Scalar::NEG_INFINITY); 2]; 2];
        let mut take = |axis: usize, a: &[Scalar; 4], b: &[Scalar; 4]| {
            for (k, ranges) in out.iter_mut().enumerate() {
                let d = b[k] - a[k];
                ranges[axis] = (ranges[axis].0.min(d), ranges[axis].1.max(d));
            }
        };
        for a in 0..=self.p {
            for b in 0..=self.q {
                let here = &self.points[a * row + b];
                if a < self.p {
                    take(0, here, &self.points[(a + 1) * row + b]);
                }
                if b < self.q {
                    take(1, here, &self.points[a * row + b + 1]);
                }
            }
        }
        out
    }

    fn native(&self, s: Vec2) -> Point2 {
        self.lo + (self.hi - self.lo) * s
    }
}

/// Where a line meets a surface: one crossing, or a stretch along which it
/// stays within the rounding of it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceHit {
    /// Along the line, where the stretch starts.
    pub from: Scalar,
    /// Where it ends; a crossing is a point.
    pub to: Scalar,
    /// The surface's parameters there, in the middle.
    pub uv: Point2,
}

/// The surface's point nearest to a given one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NearestPoint {
    /// Its parameters.
    pub uv: Point2,
    /// Where it is.
    pub point: Point3,
    /// The unit normal there, along `S_u x S_v`; zero where there is none.
    pub normal: Vec3,
}

/// A B-spline surface made ready for many questions.
#[derive(Debug, Clone)]
pub struct SurfaceRays {
    patches: Vec<Net>,
    size: Scalar,
}

impl SurfaceRays {
    /// `None` for a surface that is not clamped, of degree zero, or with a
    /// weight that is not positive.
    #[must_use]
    pub fn new(surface: &BSplineSurface) -> Option<Self> {
        let (p, q, u_breaks, v_breaks, net) = bezier_net(surface)?;
        let mut patches = Vec::new();
        for (iu, row) in net.iter().enumerate() {
            for (jv, points) in row.iter().enumerate() {
                patches.push(Net {
                    p,
                    q,
                    points: points.iter().flatten().copied().collect(),
                    lo: Point2::new(u_breaks[iu], v_breaks[jv]),
                    hi: Point2::new(u_breaks[iu + 1], v_breaks[jv + 1]),
                });
            }
        }
        let sound = |h: &[Scalar; 4]| h.iter().all(|c| c.is_finite()) && h[3] > 0.0;
        if p == 0 || q == 0 || !patches.iter().flat_map(|n| &n.points).all(sound) {
            return None;
        }
        let whole = patches.iter().map(Net::hull);
        let (lo, hi) = whole.reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))?;
        Some(Self {
            patches,
            size: (hi - lo).max_element(),
        })
    }

    /// Where the line `origin + s direction` meets the surface, in order of
    /// `s`. `direction` is a unit vector.
    ///
    /// Two crossings between which the line stays within `grain` of the
    /// surface are one hit, and so is a place where it comes within `grain`
    /// and turns away. A stretch over which the line lies in the surface is no
    /// hit. `None` where the pieces do not come to an end.
    #[must_use]
    pub fn hits(&self, origin: Point3, direction: Vec3, grain: Scalar) -> Option<Vec<SurfaceHit>> {
        let (x, y) = direction.any_orthonormal_pair();
        let mut waiting = Vec::new();
        for patch in &self.patches {
            let points = patch.points.iter().map(|h| {
                let p = Vec3::new(h[0], h[1], h[2]) - origin * h[3];
                [x.dot(p), y.dot(p), direction.dot(p), h[3]]
            });
            waiting.push((
                Net {
                    points: points.collect(),
                    ..patch.clone()
                },
                0,
            ));
        }
        let mut hits: Vec<SurfaceHit> = Vec::new();
        let mut beside: Vec<SurfaceHit> = Vec::new();
        let mut count = 0;
        while let Some((net, depth)) = waiting.pop() {
            count += 1;
            if count > MOST {
                return None;
            }
            let (lo, hi) = net.hull();
            if lo.x > grain || hi.x < -grain || lo.y > grain || hi.y < -grain {
                continue;
            }
            // All of it within rounding of the line.
            if depth >= DEEPEST || (hi.x - lo.x <= grain && hi.y - lo.y <= grain) {
                add(&mut beside, &net, [Vec2::ZERO, Vec2::ONE], Vec2::splat(0.5));
                continue;
            }
            let turns = net.turns();
            if regular(&turns) {
                if passes_by(&net) {
                    continue;
                }
                if let Some(s) = meeting(&net, Vec2::splat(0.5)) {
                    if within(s) {
                        add(&mut hits, &net, [s, s], s);
                        continue;
                    }
                }
            } else if depth >= 4 {
                match fold(&net, grain) {
                    Fold::Clear => continue,
                    Fold::Touch([a, b], top) => {
                        add(&mut hits, &net, [a, b], top);
                        continue;
                    }
                    Fold::Twice(all) => {
                        for s in all.into_iter().filter(|s| within(*s)) {
                            add(&mut hits, &net, [s, s], s);
                        }
                        continue;
                    }
                    Fold::Unclear => {}
                }
            }
            // Across the line's direction the longer way is cut.
            let reach = |axis: usize| {
                let of = |k: usize| turns[k][axis].0.abs().max(turns[k][axis].1.abs());
                of(0).max(of(1)) * [net.p, net.q][axis] as Scalar
            };
            let halves = net.halves(reach(0) >= reach(1));
            waiting.extend(halves.map(|half| (half, depth + 1)));
        }
        // Pieces beside the line one after another: a short stretch is a touch,
        // a long one says that the line lies in the surface.
        let close = 4.0 * grain.max(1e-14 * self.size);
        let short = 64.0 * (grain * self.size).sqrt();
        let stretches = self.joined(beside, close, Scalar::INFINITY);
        let (touches, lying): (Vec<_>, Vec<_>) =
            stretches.into_iter().partition(|h| h.to - h.from <= short);
        hits.extend(touches);
        let in_it = |h: &SurfaceHit| {
            let holds = |l: &SurfaceHit| h.to >= l.from - close && h.from <= l.to + close;
            lying.iter().any(holds)
        };
        hits.retain(|h| !in_it(h));
        // A meeting on the border of two pieces is found in both.
        Some(self.joined(hits, close, 1e-5))
    }

    /// Hits within `close` of each other made one, in order, where they are
    /// within a share of the surface's parameters.
    fn joined(&self, mut hits: Vec<SurfaceHit>, close: Scalar, share: Scalar) -> Vec<SurfaceHit> {
        hits.sort_by(|a, b| a.from.total_cmp(&b.from));
        let mut out: Vec<SurfaceHit> = Vec::new();
        for hit in hits {
            let near = |last: &&mut SurfaceHit| {
                hit.from - last.to <= close && self.apart(last.uv, hit.uv) <= share
            };
            match out.iter_mut().rev().take(4).find(near) {
                Some(last) => {
                    last.to = last.to.max(hit.to);
                    last.uv = hit.uv;
                }
                None => out.push(hit),
            }
        }
        out
    }

    fn apart(&self, a: Point2, b: Point2) -> Scalar {
        let first = &self.patches[0];
        let last = &self.patches[self.patches.len() - 1];
        let wide = last.hi - first.lo;
        ((a - b) / wide).abs().max_element()
    }

    /// The surface's point nearest to `p`, when one is within `reach`.
    #[must_use]
    pub fn nearest(&self, p: Point3, reach: Scalar) -> Option<NearestPoint> {
        // No nearer than its box, and no nearer than its points are along the
        // way to the best one so far: square to the surface there, that is
        // sharp to the second order.
        let off = |net: &Net, way: Vec3| {
            let (lo, hi) = net.hull();
            let boxed = (p - p.clamp(lo, hi)).length();
            let along = net.points.iter().map(|h| {
                let q = Vec3::new(h[0], h[1], h[2]) / h[3];
                way.dot(p - q)
            });
            boxed.max(along.fold(Scalar::INFINITY, Scalar::min))
        };
        let mut waiting: Vec<(Scalar, Net, usize)> = self
            .patches
            .iter()
            .map(|n| (off(n, Vec3::ZERO), n.clone(), 0))
            .collect();
        // The nearest are looked at first.
        waiting.sort_by(|a, b| b.0.total_cmp(&a.0));
        let mut best = reach;
        let mut way = Vec3::ZERO;
        let mut found: Option<(Net, Vec2)> = None;
        let rounding = 1e-14 * (self.size + p.abs().max_element());
        for _ in 0..MOST {
            let Some((least, net, depth)) = waiting.pop() else {
                break;
            };
            let enough = |least: Scalar| match found {
                Some(_) => least >= best * (1.0 - 1e-10) - rounding,
                None => least > best,
            };
            if enough(least) || enough(off(&net, way)) {
                continue;
            }
            let s = foot(&net, p);
            let here = net.jet(s.x, s.y).at;
            let gap = (here - p).length();
            if gap < best || (found.is_none() && gap <= best) {
                best = gap;
                way = (p - here).normalize_or_zero();
                found = Some((net.clone(), s));
            }
            if best <= rounding {
                break;
            }
            if depth >= DEEPEST || hollow(&net, p) {
                continue;
            }
            let jet = net.jet(0.5, 0.5);
            let mut halves = net
                .halves(jet.u.length() >= jet.v.length())
                .map(|half| (off(&half, way), half, depth + 1));
            if halves[0].0 < halves[1].0 {
                halves.swap(0, 1);
            }
            waiting.extend(halves);
        }
        let (net, s) = found?;
        let jet = net.jet(s.x, s.y);
        Some(NearestPoint {
            uv: net.native(s),
            point: jet.at,
            normal: jet.u.cross(jet.v).normalize_or_zero(),
        })
    }
}

fn within(s: Vec2) -> bool {
    let slack = 1e-9;
    s.cmpge(Vec2::splat(-slack)).all() && s.cmple(Vec2::splat(1.0 + slack)).all()
}

fn add(hits: &mut Vec<SurfaceHit>, net: &Net, ends: [Vec2; 2], middle: Vec2) {
    let [a, b] = ends.map(|s| net.jet(s.x, s.y).at.z);
    hits.push(SurfaceHit {
        from: a.min(b),
        to: a.max(b),
        uv: net.native(middle),
    });
}

/// Whether every matrix within the ranges can be inverted.
fn regular(turns: &[[(Scalar, Scalar); 2]; 2]) -> bool {
    let times = |a: (Scalar, Scalar), b: (Scalar, Scalar)| {
        let all = [a.0 * b.0, a.0 * b.1, a.1 * b.0, a.1 * b.1];
        (
            all.into_iter().fold(Scalar::INFINITY, Scalar::min),
            all.into_iter().fold(Scalar::NEG_INFINITY, Scalar::max),
        )
    };
    let (one, two) = (
        times(turns[0][0], turns[1][1]),
        times(turns[0][1], turns[1][0]),
    );
    // Along a line in the surface nothing but rounding keeps them apart.
    let size = [one.0, one.1, two.0, two.1];
    let slack = 1e-9 * size.into_iter().fold(0.0, |m: Scalar, v| m.max(v.abs()));
    one.0 - two.1 > slack || two.0 - one.1 > slack
}

/// Whether the line certainly misses a piece: its hull in the axes the map
/// has in its middle does not hold the line. Beside a fold the image is thin
/// and askew, and a box about it holds much more.
fn passes_by(net: &Net) -> bool {
    let j = net.jet(0.5, 0.5);
    let det = j.u.x * j.v.y - j.u.y * j.v.x;
    let row = |a: Scalar, b: Scalar| {
        let along = net
            .points
            .iter()
            .map(|h| (a * h[0] + b * h[1]) / (det * h[3]));
        let (lo, hi) = along.fold((Scalar::INFINITY, Scalar::NEG_INFINITY), |(lo, hi), v| {
            (lo.min(v), hi.max(v))
        });
        // In parts of the piece, of which rounding is a small one.
        lo > 1e-9 || hi < -1e-9
    };
    row(j.v.y, -j.v.x) || row(-j.u.y, j.u.x)
}

/// Newton's method for `x = y = 0` from a place in the unit square.
fn meeting(net: &Net, from: Vec2) -> Option<Vec2> {
    let mut s = from;
    for _ in 0..20 {
        let j = net.jet(s.x, s.y);
        let det = j.u.x * j.v.y - j.u.y * j.v.x;
        let step = Vec2::new(
            (j.at.x * j.v.y - j.at.y * j.v.x) / det,
            (j.at.y * j.u.x - j.at.x * j.u.y) / det,
        );
        if !step.is_finite() {
            return None;
        }
        s -= step;
        if s.abs().max_element() > 4.0 {
            return None;
        }
        if step.abs().max_element() <= 1e-13 {
            return Some(s);
        }
    }
    let at = net.jet(s.x, s.y).at;
    let j = net.jet(from.x, from.y);
    let size = j.u.length() + j.v.length();
    (at.truncate().length() <= 1e-12 * size).then_some(s)
}

/// What a fold of the map does at the line.
enum Fold {
    /// The surface stays off the line.
    Clear,
    /// It comes within rounding, between two places about a third.
    Touch([Vec2; 2], Vec2),
    /// It crosses on both sides of the fold.
    Twice([Vec2; 2]),
    /// The piece is too large to be read as one fold.
    Unclear,
}

fn fold(net: &Net, grain: Scalar) -> Fold {
    // Axes in which the first coordinate is what the map does not fold.
    let middle = net.jet(0.5, 0.5);
    let (u, v) = (middle.u.truncate(), middle.v.truncate());
    let long = if u.length_squared() >= v.length_squared() {
        u
    } else {
        v
    };
    let Some(e) = long.try_normalize() else {
        return Fold::Unclear;
    };
    let f = e.perp();
    let steep = Vec2::new(u.dot(e), v.dot(e));
    let size = steep.length();
    // Along `way` the first coordinate stands still.
    let way = steep.perp() / size;
    let across = steep / size;
    // Across it the first coordinate has to grow all over the piece, or it is
    // zero on more than one curve.
    let turns = net.turns();
    let mut least = 0.0;
    let mut weight = Scalar::INFINITY;
    for h in &net.points {
        weight = weight.min(h[3]);
    }
    for axis in 0..2 {
        let degree = [net.p, net.q][axis] as Scalar;
        for k in 0..2 {
            let by = e[k] * across[axis] * degree;
            least += (by * turns[k][axis].0).min(by * turns[k][axis].1);
        }
    }
    if least < 0.25 * size * weight {
        return Fold::Unclear;
    }
    // Along the curve on which the first coordinate is zero: the point, the
    // second coordinate and how fast it changes.
    let on = |x: Scalar, mut y: Scalar| -> Option<(Vec2, Scalar, Scalar)> {
        for _ in 0..12 {
            let s = Vec2::splat(0.5) + way * x + across * y;
            let j = net.jet(s.x, s.y);
            let grade = Vec2::new(j.u.truncate().dot(e), j.v.truncate().dot(e));
            let rise = grade.dot(across);
            // The curve is a graph over `way` while this keeps its size.
            if rise < 0.25 * size {
                return None;
            }
            let step = j.at.truncate().dot(e) / rise;
            y -= step;
            if y.abs() > 1.5 {
                return None;
            }
            if step.abs() <= 1e-14 {
                break;
            }
        }
        let s = Vec2::splat(0.5) + way * x + across * y;
        let j = net.jet(s.x, s.y);
        let grade = Vec2::new(j.u.truncate().dot(e), j.v.truncate().dot(e));
        let along = way - across * (grade.dot(way) / grade.dot(across));
        let slope = Vec2::new(j.u.truncate().dot(f), j.v.truncate().dot(f)).dot(along);
        Some((s, j.at.truncate().dot(f), slope))
    };
    // The bend has to be one all over: read at both sides and the middle.
    let reach = 1.2;
    let (Some(a), Some(m), Some(b)) = (on(-reach, 0.0), on(0.0, 0.0), on(reach, 0.0)) else {
        return Fold::Unclear;
    };
    let (first, second) = ((m.2 - a.2) / reach, (b.2 - m.2) / reach);
    if first * second <= 0.0 || first.abs().max(second.abs()) > 1.5 * first.abs().min(second.abs())
    {
        return Fold::Unclear;
    }
    let bend = 0.5 * (first + second);
    // The top, where the slope is zero.
    let mut x = -m.2 / bend;
    let mut top = None;
    for _ in 0..30 {
        if x.abs() > reach {
            // The fold is in another piece.
            return Fold::Unclear;
        }
        let Some(at) = on(x, 0.0) else {
            return Fold::Unclear;
        };
        let step = at.2 / bend;
        if step.abs() <= 1e-10 {
            top = Some(at);
            break;
        }
        x -= step;
    }
    let Some((s, height, _)) = top else {
        return Fold::Unclear;
    };
    if height.abs() <= grain {
        let wide = (2.0 * (grain + height.abs()) / bend.abs()).sqrt();
        if wide > 1.0 {
            // Too flat a parabola to tell.
            return Fold::Unclear;
        }
        let ends = [x - wide, x + wide].map(|x| on(x, 0.0).map_or(s, |a| a.0));
        return if within(s) {
            Fold::Touch(ends, s)
        } else {
            // The piece the top is in tells; what is left here is beside it.
            Fold::Clear
        };
    }
    if height * bend > 0.0 {
        return Fold::Clear;
    }
    let wide = (-2.0 * height / bend).sqrt();
    let middle = x;
    let root = |side: Scalar| {
        let mut x = middle + side * wide;
        for _ in 0..40 {
            let at = on(x, 0.0)?;
            let step = at.1 / at.2;
            if !step.is_finite() {
                return None;
            }
            x -= step;
            if (x - middle) * side <= 0.0 {
                return None;
            }
            if x.abs() > 2.0 * reach {
                // Beyond the piece, however far.
                return Some(Vec2::splat(9.0));
            }
            if step.abs() <= 1e-13 {
                break;
            }
        }
        Some(on(x, 0.0)?.0)
    };
    match (root(-1.0), root(1.0)) {
        (Some(a), Some(b)) => Fold::Twice([a, b]),
        _ => Fold::Unclear,
    }
}

/// Whether the distance from `p` bends upwards all over a piece, as read at
/// nine places of it: then the foot found in it is the only one.
fn hollow(net: &Net, p: Point3) -> bool {
    let at = [0.0, 0.5, 1.0];
    let jets = at.map(|s| at.map(|t| net.jet(s, t)));
    (0..3).all(|i| {
        (0..3).all(|j| {
            let here = &jets[i][j];
            let r = here.at - p;
            let uu = jets[2][j].u - jets[0][j].u;
            let vv = jets[i][2].v - jets[i][0].v;
            let uv = jets[i][2].u - jets[i][0].u;
            let (one, two) = (here.u.length_squared(), here.v.length_squared());
            let a = one + r.dot(uu);
            let b = here.u.dot(here.v) + r.dot(uv);
            let c = two + r.dot(vv);
            a > 0.05 * one && c > 0.05 * two && a * c - b * b > 0.02 * one * two
        })
    })
}

/// The place in the unit square whose point is nearest to `p`, from the
/// middle on, kept in the square.
fn foot(net: &Net, p: Point3) -> Vec2 {
    let mut s = Vec2::splat(0.5);
    let mut off = (net.jet(s.x, s.y).at - p).length_squared();
    for _ in 0..40 {
        let j = net.jet(s.x, s.y);
        let r = j.at - p;
        let (mut uu, mut uv, mut vv) = (j.u.dot(j.u), j.u.dot(j.v), j.v.dot(j.v));
        // How the surface bends counts as much as how it runs, unless the
        // distance does not bend upwards here.
        let h = 1e-4;
        let (east, west) = (net.jet(s.x + h, s.y), net.jet(s.x - h, s.y));
        let (north, south) = (net.jet(s.x, s.y + h), net.jet(s.x, s.y - h));
        let bent = [
            uu + r.dot(east.u - west.u) / (2.0 * h),
            uv + r.dot(north.u - south.u) / (2.0 * h),
            vv + r.dot(north.v - south.v) / (2.0 * h),
        ];
        if bent[0] > 0.0 && bent[2] > 0.0 && bent[0] * bent[2] - bent[1] * bent[1] > 1e-6 * uu * vv
        {
            [uu, uv, vv] = bent;
        }
        let (gu, gv) = (j.u.dot(r), j.v.dot(r));
        // Where a border holds one parameter, the other moves alone.
        let held = |x: Scalar, g: Scalar| (x <= 0.0 && g > 0.0) || (x >= 1.0 && g < 0.0);
        let det = uu * vv - uv * uv;
        let step = if held(s.x, gu) && vv > 0.0 {
            Vec2::new(0.0, gv / vv)
        } else if held(s.y, gv) && uu > 0.0 {
            Vec2::new(gu / uu, 0.0)
        } else if det > 1e-14 * uu * vv {
            Vec2::new((gu * vv - gv * uv) / det, (gv * uu - gu * uv) / det)
        } else {
            break;
        };
        let mut next = s;
        let mut better = false;
        for halving in 0..8 {
            next = (s - step * (0.5 as Scalar).powi(halving)).clamp(Vec2::ZERO, Vec2::ONE);
            let now = (net.jet(next.x, next.y).at - p).length_squared();
            if now < off {
                (off, better) = (now, true);
                break;
            }
        }
        if !better {
            break;
        }
        let moved = (next - s).abs().max_element();
        s = next;
        if moved <= 1e-15 {
            break;
        }
    }
    s
}
