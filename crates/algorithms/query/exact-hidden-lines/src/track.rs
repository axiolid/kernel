//! Curves with certified chords in a view, and where two of them meet there.

use axiolid_core::{Point3, Scalar, Vec3};
use axiolid_curve::Curve3;
use axiolid_evaluate::bound::{chord_bound3, continuity_breaks3};
use axiolid_evaluate::evaluate3;

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use crate::lens::Lens;
use crate::{DrawnCurve, ExactDrawingError};

/// A curve over a parameter range `from < to`.
#[derive(Debug, Clone)]
pub(crate) struct Track {
    pub(crate) curve: DrawnCurve,
    pub(crate) from: Scalar,
    pub(crate) to: Scalar,
    /// Chord bounds asked for before, shared by all stretches of the curve. On
    /// a traced curve one costs much more than a look, and a line is held
    /// against many others.
    known: Known,
}

type Known = Rc<RefCell<HashMap<(u64, u64), Option<Scalar>>>>;

/// A stretch of a track and its chord in space: every point lies within
/// `off` of the chord.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Chord {
    pub(crate) t: [Scalar; 2],
    pub(crate) at: [Point3; 2],
    pub(crate) off: Scalar,
}

/// A chord and its image, as the lens maps it: every point's image lies
/// within `stray` of the chord's, and its key within `deep` of the chord's.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Span {
    pub(crate) t: [Scalar; 2],
    pub(crate) p: [Vec3; 2],
    pub(crate) stray: Scalar,
    pub(crate) deep: Scalar,
    pub(crate) chord: Chord,
}

impl Span {
    fn of(lens: &Lens, chord: Chord) -> Option<Self> {
        let (stray, deep) = lens.stray(&chord.at, chord.off)?;
        Some(Self {
            t: chord.t,
            p: chord.at.map(|p| lens.image(p)),
            stray,
            deep,
            chord,
        })
    }

    /// The parameter at a fraction of the image.
    pub(crate) fn at(&self, lens: &Lens, f: Scalar) -> Scalar {
        self.t[0] + (self.t[1] - self.t[0]) * lens.along([self.p[0].z, self.p[1].z], f)
    }
}

/// Work left, shared by all searches of one drawing.
pub(crate) struct Budget {
    pub(crate) left: usize,
}

impl Budget {
    pub(crate) fn step(&mut self) -> Result<(), ExactDrawingError> {
        self.left = self
            .left
            .checked_sub(1)
            .ok_or(ExactDrawingError::StepLimit)?;
        Ok(())
    }
}

impl DrawnCurve {
    pub(crate) fn at(&self, t: Scalar) -> Result<Point3, ExactDrawingError> {
        match self {
            Self::Curve(c) => evaluate3(c, t).map_err(|_| ExactDrawingError::Evaluation),
            Self::Torus(c) => Ok(c.point(t)),
            Self::Cone(c) => Ok(c.point(t)),
        }
    }

    fn chord_bound(&self, a: Scalar, b: Scalar) -> Option<Scalar> {
        match self {
            Self::Curve(c) => chord_bound3(c, a, b),
            Self::Torus(c) => c.chord_bound(a, b),
            Self::Cone(c) => c.chord_bound(a, b),
        }
    }

    fn breaks(&self) -> Vec<Scalar> {
        match self {
            Self::Curve(c) => continuity_breaks3(c, 1),
            Self::Torus(_) | Self::Cone(_) => Vec::new(),
        }
    }
}

impl Track {
    pub(crate) fn new(curve: DrawnCurve, from: Scalar, to: Scalar) -> Self {
        Self {
            curve,
            from,
            to,
            known: Known::default(),
        }
    }

    /// Another stretch of the same curve.
    pub(crate) fn part(&self, from: Scalar, to: Scalar) -> Self {
        Self {
            from,
            to,
            ..self.clone()
        }
    }

    fn chord_bound(&self, a: Scalar, b: Scalar) -> Option<Scalar> {
        if !matches!(
            self.curve,
            DrawnCurve::Curve(Curve3::ImplicitSection(_) | Curve3::PairSection(_))
        ) {
            return self.curve.chord_bound(a, b);
        }
        let key = (a.to_bits(), b.to_bits());
        if let Some(bound) = self.known.borrow().get(&key) {
            return *bound;
        }
        let bound = self.curve.chord_bound(a, b);
        self.known.borrow_mut().insert(key, bound);
        bound
    }

    pub(crate) fn image(&self, lens: &Lens, t: Scalar) -> Result<Vec3, ExactDrawingError> {
        Ok(lens.image(self.curve.at(t)?))
    }

    /// Chords over the whole track, each cut until `made` takes it.
    fn cut<T>(
        &self,
        made: impl Fn(Chord) -> Option<T>,
        budget: &mut Budget,
    ) -> Result<Vec<T>, ExactDrawingError> {
        let mut stops = vec![self.from];
        let breaks = self.curve.breaks();
        stops.extend(
            breaks
                .into_iter()
                .filter(|t| *t > self.from && *t < self.to),
        );
        stops.push(self.to);
        stops.sort_by(Scalar::total_cmp);
        stops.dedup();
        let mut out = Vec::new();
        for pair in stops.windows(2) {
            let ends = (self.curve.at(pair[0])?, self.curve.at(pair[1])?);
            let mut waiting = vec![(pair[0], pair[1], ends, 0)];
            while let Some((a, b, (p, q), depth)) = waiting.pop() {
                budget.step()?;
                let chord = |off| Chord {
                    t: [a, b],
                    at: [p, q],
                    off,
                };
                let bound = self.chord_bound(a, b);
                match bound.and_then(|off| made(chord(off))) {
                    Some(taken) => out.push(taken),
                    None if depth >= 40 => return Err(ExactDrawingError::Unbounded),
                    None => {
                        let t = 0.5 * (a + b);
                        let m = self.curve.at(t)?;
                        waiting.push((t, b, (m, q), depth + 1));
                        waiting.push((a, t, (p, m), depth + 1));
                    }
                }
            }
        }
        Ok(out)
    }

    /// Chords in space, each straying at most `off`.
    pub(crate) fn chords(
        &self,
        off: Scalar,
        budget: &mut Budget,
    ) -> Result<Vec<Chord>, ExactDrawingError> {
        self.cut(|c| (c.off <= off).then_some(c), budget)
    }

    /// Spans over the whole track, each straying at most `stray` in the image.
    pub(crate) fn spans(
        &self,
        lens: &Lens,
        stray: Scalar,
        budget: &mut Budget,
    ) -> Result<Vec<Span>, ExactDrawingError> {
        self.cut(|c| Span::of(lens, c).filter(|s| s.stray <= stray), budget)
    }

    pub(crate) fn halves(&self, lens: &Lens, s: &Span) -> Result<[Span; 2], ExactDrawingError> {
        let m = 0.5 * (s.t[0] + s.t[1]);
        let q = self.curve.at(m)?;
        let [a, b] = s.chord.at;
        let half = |t: [Scalar; 2], at: [Point3; 2]| {
            // Where no bound is known for a half, that of the whole still
            // holds off the whole's chord, whose middle strays as far again.
            let off = self.chord_bound(t[0], t[1]);
            let off = off.unwrap_or(2.0 * s.chord.off);
            Span::of(lens, Chord { t, at, off }).unwrap_or(Span {
                t,
                p: at.map(|p| lens.image(p)),
                stray: 2.0 * s.stray,
                deep: 2.0 * s.deep,
                chord: Chord { t, at, off },
            })
        };
        Ok([half([s.t[0], m], [a, q]), half([m, s.t[1]], [q, b])])
    }

    /// Length in the image between two parameters, by a few chords.
    pub(crate) fn length(
        &self,
        lens: &Lens,
        a: Scalar,
        b: Scalar,
    ) -> Result<Scalar, ExactDrawingError> {
        let mut last = self.image(lens, a)?;
        let mut sum = 0.0;
        for k in 1..=8 {
            let next = self.image(lens, a + (b - a) * k as Scalar / 8.0)?;
            sum += flat(next - last).length();
            last = next;
        }
        Ok(sum)
    }
}

pub(crate) fn flat(v: Vec3) -> Vec3 {
    Vec3::new(v.x, v.y, 0.0)
}

fn cross(a: Vec3, b: Vec3) -> Scalar {
    a.x * b.y - a.y * b.x
}

/// The distance in the image of a point from a segment, and where on it.
pub(crate) fn off_segment(p: Vec3, s: &[Vec3; 2]) -> (Scalar, Scalar) {
    let along = flat(s[1] - s[0]);
    let size = along.length_squared();
    let f = if size > 0.0 {
        (flat(p - s[0]).dot(along) / size).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (flat(p - s[0] - along * f).length(), f)
}

/// Where two segments cross in the image, as fractions of both.
fn crossing(a: &[Vec3; 2], b: &[Vec3; 2]) -> Option<(Scalar, Scalar)> {
    let (u, v, w) = (a[1] - a[0], b[1] - b[0], b[0] - a[0]);
    let area = cross(u, v);
    if area == 0.0 {
        return None;
    }
    let (f, g) = (cross(w, v) / area, cross(w, u) / area);
    ((0.0..=1.0).contains(&f) && (0.0..=1.0).contains(&g)).then_some((f, g))
}

fn apart(a: &[Vec3; 2], b: &[Vec3; 2]) -> Scalar {
    if crossing(a, b).is_some() {
        return 0.0;
    }
    let ends = [
        off_segment(a[0], b).0,
        off_segment(a[1], b).0,
        off_segment(b[0], a).0,
        off_segment(b[1], a).0,
    ];
    ends.into_iter().fold(Scalar::INFINITY, Scalar::min)
}

/// The stretch of segment `a`, in fractions of it, within `reach` of `b`.
///
/// The distance from a point moving along a line to a segment is convex, so
/// the stretch is one, about the nearest point.
fn beside(a: &[Vec3; 2], b: &[Vec3; 2], reach: Scalar) -> Option<(Scalar, Scalar)> {
    let off = |f: Scalar| off_segment(a[0] + (a[1] - a[0]) * f, b).0;
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..80 {
        let (l, h) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if off(l) <= off(h) {
            hi = h;
        } else {
            lo = l;
        }
    }
    let least = 0.5 * (lo + hi);
    let least = crossing(a, b).map_or(least, |(f, _)| f);
    if off(least) > reach {
        return None;
    }
    let edge = |mut near: Scalar, mut far: Scalar| {
        if off(far) <= reach {
            return far;
        }
        for _ in 0..60 {
            let m = 0.5 * (near + far);
            if off(m) <= reach {
                near = m;
            } else {
                far = m;
            }
        }
        near
    };
    Some((edge(least, 0.0), edge(least, 1.0)))
}

/// Where a track meets others in the image.
pub(crate) struct Meets<'a> {
    pub(crate) lens: &'a Lens,
    /// How near counts as meeting.
    pub(crate) reach: Scalar,
}

impl Meets<'_> {
    /// Add to `out` the parameters of `a` where its image meets `b`'s: every
    /// crossing, and both ends of each stretch on which they run within reach
    /// of each other.
    pub(crate) fn between(
        &self,
        (a, spans_a): (&Track, &[Span]),
        (b, spans_b): (&Track, &[Span]),
        itself: bool,
        budget: &mut Budget,
        out: &mut Vec<Scalar>,
    ) -> Result<(), ExactDrawingError> {
        let mut near: Vec<(Scalar, Scalar)> = Vec::new();
        let mut crossings: Vec<Scalar> = Vec::new();
        for (i, sa) in spans_a.iter().enumerate() {
            for (j, sb) in spans_b.iter().enumerate() {
                // A span meets itself and its neighbours along the curve.
                let around = i.abs_diff(j);
                if itself && (around <= 1 || around + 1 == spans_a.len()) {
                    continue;
                }
                let mut waiting = vec![(*sa, *sb)];
                while let Some((sa, sb)) = waiting.pop() {
                    budget.step()?;
                    if apart(&sa.p, &sb.p) > sa.stray + sb.stray + self.reach {
                        continue;
                    }
                    let fine = 0.25 * self.reach;
                    if sa.stray <= fine && sb.stray <= fine {
                        let at = |f: Scalar| sa.at(self.lens, f);
                        if let Some((f, g)) = beside(&sa.p, &sb.p, 1.5 * self.reach) {
                            near.push((at(f), at(g)));
                        }
                        if let Some((f, g)) = crossing(&sa.p, &sb.p) {
                            let s = sb.at(self.lens, g);
                            crossings.push(self.polish((a, at(f)), (b, s))?);
                        }
                    } else if sa.stray >= sb.stray {
                        waiting.extend(a.halves(self.lens, &sa)?.map(|half| (half, sb)));
                    } else {
                        waiting.extend(b.halves(self.lens, &sb)?.map(|half| (sa, half)));
                    }
                }
            }
        }
        near.sort_by(|p, q| p.0.total_cmp(&q.0));
        let mut joined: Vec<(Scalar, Scalar)> = Vec::new();
        let slack = 1e-12 * (a.to - a.from);
        for (lo, hi) in near {
            match joined.last_mut() {
                Some(last) if lo <= last.1 + slack => last.1 = last.1.max(hi),
                _ => joined.push((lo, hi)),
            }
        }
        for (lo, hi) in joined {
            let within = crossings.iter().any(|t| (lo..=hi).contains(t));
            if a.length(self.lens, lo, hi)? > 8.0 * self.reach {
                out.extend([lo, hi]);
            } else if !within {
                out.push(0.5 * (lo + hi));
            }
        }
        out.extend(crossings);
        Ok(())
    }

    /// Newton steps from the crossing of two chords to that of the curves;
    /// the start is returned where they do not come nearer.
    fn polish(
        &self,
        (a, t0): (&Track, Scalar),
        (b, s0): (&Track, Scalar),
    ) -> Result<Scalar, ExactDrawingError> {
        let (mut t, mut s) = (t0, s0);
        let (ha, hb) = (1e-6 * (a.to - a.from), 1e-6 * (b.to - b.from));
        let slope = |c: &Track, t: Scalar, h: Scalar| {
            let (lo, hi) = ((t - h).max(c.from), (t + h).min(c.to));
            Ok::<_, ExactDrawingError>(
                (c.image(self.lens, hi)? - c.image(self.lens, lo)?) / (hi - lo),
            )
        };
        let gap =
            |t, s| Ok::<_, ExactDrawingError>(b.image(self.lens, s)? - a.image(self.lens, t)?);
        let first = flat(gap(t, s)?).length();
        for _ in 0..6 {
            let (u, v, w) = (slope(a, t, ha)?, slope(b, s, hb)?, gap(t, s)?);
            let area = cross(u, v);
            if area.abs() <= 1e-12 * flat(u).length() * flat(v).length() {
                break;
            }
            t = (t + cross(w, v) / area).clamp(a.from, a.to);
            s = (s + cross(w, u) / area).clamp(b.from, b.to);
        }
        let better = flat(gap(t, s)?).length() <= first;
        Ok(if better { t } else { t0 })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ExactView;
    use axiolid_core::Frame3;
    use axiolid_curve::Line3;

    #[test]
    fn a_place_in_the_image_is_the_place_on_the_curve() {
        let frame = Frame3 {
            origin: Point3::ZERO,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        // From one before the eye to nine: halfway in the image is far from
        // halfway along.
        let line = Line3 {
            origin: Point3::new(-1.0, 0.2, -1.0),
            direction: Vec3::new(4.0, 0.0, -8.0),
        };
        let track = Track::new(DrawnCurve::Curve(Curve3::Line(line)), 0.0, 1.0);
        for view in [ExactView::new(frame), ExactView::perspective(frame, -0.5)] {
            let lens = Lens::new(&view, 5.0);
            let mut budget = Budget { left: 100 };
            let spans = track.spans(&lens, 1.0, &mut budget).expect("spans");
            let [span] = spans[..] else {
                panic!("a line is one span: {spans:?}");
            };
            for f in [0.0, 0.1, 0.5, 0.9, 1.0] {
                let image = span.p[0] + (span.p[1] - span.p[0]) * f;
                let there = track.image(&lens, span.at(&lens, f)).expect("a point");
                assert!((there - image).length() < 1e-12, "{f}: {there} {image}");
            }
        }
    }
}
