//! The bodies of a drawing as faces and curves ready to be asked.

use axiolid_core::{Point3, Scalar, Tolerance, Vec3};
use axiolid_curve::{Curve3, Line3};
use axiolid_evaluate::surface::normal;
use axiolid_measure::FaceDomain;
use axiolid_surface::Surface;
use axiolid_topology::{FaceId, Orientation};

use crate::shape::{angle_from, Shape};
use crate::track::{Budget, Span, Track};
use crate::{
    BodyId, DrawnBody, DrawnCurve, ExactDrawingError, ExactDrawingOptions, ExactView, PieceKind,
    PieceSource,
};

/// Sine below which a surface runs along the view direction all along an edge.
pub(crate) const TANGENT: Scalar = 1e-8;

/// An axis-aligned box in the image.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ImageBox {
    lo: [Scalar; 2],
    hi: [Scalar; 2],
}

impl ImageBox {
    pub(crate) const EMPTY: Self = Self {
        lo: [Scalar::INFINITY; 2],
        hi: [Scalar::NEG_INFINITY; 2],
    };

    pub(crate) fn of(spans: &[Span]) -> Self {
        spans.iter().fold(Self::EMPTY, |b, s| {
            b.with(s.p[0], s.stray).with(s.p[1], s.stray)
        })
    }

    fn with(mut self, p: Vec3, by: Scalar) -> Self {
        for (k, c) in [p.x, p.y].into_iter().enumerate() {
            self.lo[k] = self.lo[k].min(c - by);
            self.hi[k] = self.hi[k].max(c + by);
        }
        self
    }

    pub(crate) fn join(mut self, other: &Self) -> Self {
        for k in 0..2 {
            self.lo[k] = self.lo[k].min(other.lo[k]);
            self.hi[k] = self.hi[k].max(other.hi[k]);
        }
        self
    }

    pub(crate) fn meets(&self, other: &Self, slack: Scalar) -> bool {
        (0..2).all(|k| self.lo[k] <= other.hi[k] + slack && other.lo[k] <= self.hi[k] + slack)
    }

    pub(crate) fn holds(&self, p: Vec3, slack: Scalar) -> bool {
        self.meets(&Self::EMPTY.with(p, 0.0), slack)
    }
}

/// A face that can hide.
pub(crate) struct SceneFace<'a> {
    pub(crate) body: usize,
    pub(crate) id: FaceId,
    pub(crate) shape: Shape,
    pub(crate) domain: FaceDomain<'a>,
    /// Curves bounding it, as indices into [`Scene::lines`].
    pub(crate) edges: Vec<usize>,
    pub(crate) image: ImageBox,
    surface: &'a Surface,
    reversed: bool,
}

/// A curve that may be drawn, and where its visibility may change.
pub(crate) struct Line {
    pub(crate) body: usize,
    pub(crate) source: PieceSource,
    pub(crate) kind: PieceKind,
    pub(crate) track: Track,
    /// Runs along the contour of a face beside it all the way.
    pub(crate) along: bool,
    /// Its image is a point, so it is not drawn.
    pub(crate) point: bool,
    /// Faces it lies on, as indices into [`Scene::faces`].
    pub(crate) faces: Vec<usize>,
    pub(crate) spans: Vec<Span>,
    pub(crate) image: ImageBox,
    pub(crate) events: Vec<Scalar>,
}

pub(crate) struct Scene<'a> {
    pub(crate) view: ExactView,
    pub(crate) faces: Vec<SceneFace<'a>>,
    pub(crate) lines: Vec<Line>,
    /// Extent of the bodies in the view, the largest of the three.
    size: Scalar,
    pub(crate) tolerance: Scalar,
    /// Rounding of a point: closer is the same place.
    pub(crate) grain: Scalar,
    pub(crate) resolution: Scalar,
    pub(crate) budget: Budget,
    pub(crate) bisected: usize,
}

/// Parameters in `(from, to)` where `f` is zero: sign changes between samples,
/// and lows between them that reach the other side or come within `zero`.
pub(crate) fn roots(
    f: &dyn Fn(Scalar) -> Result<Scalar, ExactDrawingError>,
    (from, to): (Scalar, Scalar),
    samples: usize,
    zero: Scalar,
) -> Result<Vec<Scalar>, ExactDrawingError> {
    let at = |k: usize| from + (to - from) * k as Scalar / samples as Scalar;
    let values = (0..=samples)
        .map(|k| f(at(k)))
        .collect::<Result<Vec<_>, _>>()?;
    let bisect = |mut a: Scalar, mut b: Scalar, negative: bool| {
        for _ in 0..100 {
            let m = 0.5 * (a + b);
            if m <= a.min(b) || m >= a.max(b) {
                break;
            }
            if (f(m)? < 0.0) == negative {
                a = m;
            } else {
                b = m;
            }
        }
        Ok::<_, ExactDrawingError>(0.5 * (a + b))
    };
    let mut out = Vec::new();
    for k in 0..samples {
        if (values[k] < 0.0) != (values[k + 1] < 0.0) {
            out.push(bisect(at(k), at(k + 1), values[k] < 0.0)?);
        }
    }
    for k in 1..samples {
        let [p, q, r] = [values[k - 1], values[k], values[k + 1]];
        let negative = q < 0.0;
        let low = q.abs() <= p.abs() && q.abs() <= r.abs();
        if !low || (p < 0.0) != negative || (r < 0.0) != negative {
            continue;
        }
        let side = if negative { -1.0 } else { 1.0 };
        let (mut a, mut b) = (at(k - 1), at(k + 1));
        for _ in 0..60 {
            let (l, h) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
            if side * f(l)? <= side * f(h)? {
                b = h;
            } else {
                a = l;
            }
        }
        let least = 0.5 * (a + b);
        let value = side * f(least)?;
        if value < 0.0 {
            out.push(bisect(at(k - 1), least, negative)?);
            out.push(bisect(at(k + 1), least, negative)?);
        } else if value <= zero {
            out.push(least);
        }
    }
    Ok(out)
}

impl<'a> Scene<'a> {
    pub(crate) fn new(
        bodies: &[DrawnBody<'a>],
        view: &ExactView,
        options: &ExactDrawingOptions,
    ) -> Result<Self, ExactDrawingError> {
        let mut scene = Self {
            view: *view,
            faces: Vec::new(),
            lines: Vec::new(),
            size: 0.0,
            tolerance: options.tolerance,
            grain: 0.0,
            resolution: options.tolerance,
            budget: Budget {
                left: options.max_steps,
            },
            bisected: 0,
        };
        let mut first_line = Vec::new();
        for (body, drawn) in bodies.iter().enumerate() {
            first_line.push(scene.lines.len());
            scene.add_edges(body, drawn)?;
        }
        scene.measure(bodies)?;
        for (body, drawn) in bodies.iter().enumerate() {
            scene.add_faces(body, drawn, first_line[body])?;
        }
        scene.judge_edges(options)?;
        scene.add_contours()?;
        for face in 0..scene.faces.len() {
            let of = |l: &&Line| l.faces.contains(&face);
            let image = scene
                .lines
                .iter()
                .filter(of)
                .fold(ImageBox::EMPTY, |b, l| b.join(&l.image));
            scene.faces[face].image = image;
        }
        Ok(scene)
    }

    fn add_edges(&mut self, body: usize, drawn: &DrawnBody<'a>) -> Result<(), ExactDrawingError> {
        let topology = drawn.brep.topology();
        for (index, edge) in topology.edges().iter().enumerate() {
            let id = topology
                .edge_id_at(index)
                .ok_or(ExactDrawingError::Invalid("an edge has no handle"))?;
            let missing = ExactDrawingError::Edge {
                body: drawn.id,
                edge: id,
            };
            let track = match edge.curve {
                Some(curve) => {
                    let curve = drawn.brep.curves3().get(curve.index());
                    let interval = drawn.brep.edge_interval(id);
                    let (Some(curve), Some(interval)) = (curve, interval) else {
                        return Err(missing);
                    };
                    Track {
                        curve: DrawnCurve::Curve(curve.clone()),
                        from: interval.start.min(interval.end),
                        to: interval.start.max(interval.end),
                    }
                }
                None => {
                    let vertex = |v: axiolid_topology::VertexId| topology.vertices().get(v.index());
                    let (Some(a), Some(b)) = (vertex(edge.start), vertex(edge.end)) else {
                        return Err(missing);
                    };
                    let line = Line3 {
                        origin: a.position,
                        direction: b.position - a.position,
                    };
                    Track {
                        curve: DrawnCurve::Curve(Curve3::Line(line)),
                        from: 0.0,
                        to: 1.0,
                    }
                }
            };
            self.lines.push(Line {
                body,
                source: PieceSource::Edge(id),
                kind: PieceKind::Boundary,
                track,
                along: false,
                point: false,
                faces: Vec::new(),
                spans: Vec::new(),
                image: ImageBox::EMPTY,
                events: Vec::new(),
            });
        }
        Ok(())
    }

    /// Size the scene, set what rounding means in it, and cut the edges into
    /// spans.
    fn measure(&mut self, bodies: &[DrawnBody<'a>]) -> Result<(), ExactDrawingError> {
        let (mut lo, mut hi) = (
            Vec3::splat(Scalar::INFINITY),
            Vec3::splat(-Scalar::INFINITY),
        );
        let far = self.view.frame.origin.abs().max_element();
        let mut far = bodies
            .iter()
            .flat_map(|b| b.brep.topology().vertices())
            .fold(far, |m, v| m.max(v.position.abs().max_element()));
        for line in &self.lines {
            let whole = line
                .track
                .spans(&self.view, Scalar::INFINITY, &mut self.budget)?;
            for s in &whole {
                for p in s.p {
                    lo = lo.min(p - Vec3::splat(s.stray));
                    hi = hi.max(p + Vec3::splat(s.stray));
                }
            }
        }
        let size = (hi - lo).max_element().max(0.0);
        self.size = size;
        far = far.max(size);
        self.grain = 1e-12 * size + 16.0 * Scalar::EPSILON * far;
        self.resolution = self.tolerance.max(4.0 * (size * self.grain).sqrt());
        for k in 0..self.lines.len() {
            let spans = self.spans(&self.lines[k].track.clone())?;
            let line = &mut self.lines[k];
            let ends = spans.iter().flat_map(|s| s.p);
            let first = spans.first().map_or(Vec3::ZERO, |s| s.p[0]);
            line.point = ends
                .map(|p| crate::track::flat(p - first).length())
                .fold(0.0, Scalar::max)
                <= self.tolerance;
            line.image = ImageBox::of(&spans);
            line.spans = spans;
        }
        Ok(())
    }

    fn spans(&mut self, track: &Track) -> Result<Vec<Span>, ExactDrawingError> {
        track.spans(
            &self.view,
            (self.size / 256.0).max(self.grain),
            &mut self.budget,
        )
    }

    fn add_faces(
        &mut self,
        body: usize,
        drawn: &DrawnBody<'a>,
        first_line: usize,
    ) -> Result<(), ExactDrawingError> {
        let brep = drawn.brep;
        let topology = brep.topology();
        for (index, face) in topology.faces().iter().enumerate() {
            let id = topology
                .face_id_at(index)
                .ok_or(ExactDrawingError::Invalid("a face has no handle"))?;
            let refuse = |why| ExactDrawingError::Face {
                body: drawn.id,
                face: id,
                why,
            };
            let surface = face
                .surface
                .and_then(|s| brep.surfaces().get(s.index()))
                .ok_or(refuse("it has no surface"))?;
            let shape = Shape::new(surface).map_err(refuse)?;
            let linear = Tolerance::new(self.tolerance, 1e-9)
                .map_err(|_| ExactDrawingError::Invalid("the tolerance must be positive"))?;
            let domain = FaceDomain::new(brep, id, linear)
                .map_err(|_| refuse("its boundary does not enclose a domain"))?
                .ok_or(refuse("its domain cannot be read from its pcurves"))?;
            let at = self.faces.len();
            let mut edges = Vec::new();
            for bound in &face.bounds {
                let wire = topology
                    .loops()
                    .get(bound.loop_id.index())
                    .ok_or(refuse("a loop is not there"))?;
                for used in &wire.edges {
                    let line = first_line + used.edge.index();
                    let known = self
                        .lines
                        .get_mut(line)
                        .ok_or(refuse("an edge is not there"))?;
                    known.faces.push(at);
                    edges.push(line);
                }
            }
            self.faces.push(SceneFace {
                body,
                id,
                shape,
                domain,
                edges,
                image: ImageBox::EMPTY,
                surface,
                reversed: face.orientation == Orientation::Reversed,
            });
        }
        Ok(())
    }

    /// Which edges are smooth, which lie on a contour, and where the others
    /// cross one.
    fn judge_edges(&mut self, options: &ExactDrawingOptions) -> Result<(), ExactDrawingError> {
        let toward = self.view.frame.z;
        for k in 0..self.lines.len() {
            let line = &self.lines[k];
            if line.point {
                continue;
            }
            let track = &line.track;
            let at = |f: Scalar| track.curve.at(track.from + (track.to - track.from) * f);
            let mut kind = match line.faces.len() {
                0 | 1 => PieceKind::Boundary,
                2 => PieceKind::Smooth,
                _ => PieceKind::Sharp,
            };
            if kind == PieceKind::Smooth && line.faces[0] != line.faces[1] {
                for f in [0.03, 0.25, 0.5, 0.8, 0.97] {
                    let p = at(f)?;
                    let n = |face: usize| self.faces[face].outward(p);
                    let turn = match (n(line.faces[0]), n(line.faces[1])) {
                        (Some(m), Some(n)) => m.cross(n).length().atan2(m.dot(n)),
                        _ => Scalar::INFINITY,
                    };
                    if turn > options.smooth_angle {
                        kind = PieceKind::Sharp;
                    }
                }
            }
            let (mut along, mut events) = (false, Vec::new());
            for &face in &line.faces {
                let shape = self.faces[face].shape;
                let lean = |t| Ok(shape.normal(track.curve.at(t)?).dot(toward));
                let mut most: Scalar = 0.0;
                for i in 0..=16 {
                    let t = track.from + (track.to - track.from) * i as Scalar / 16.0;
                    most = most.max(Scalar::abs(lean(t)?));
                }
                if most <= TANGENT {
                    along = true;
                } else {
                    let samples = 96.max(4 * line.spans.len());
                    self.budget.step()?;
                    events.extend(roots(&lean, (track.from, track.to), samples, TANGENT)?);
                }
            }
            let line = &mut self.lines[k];
            line.kind = if along && kind == PieceKind::Smooth {
                PieceKind::Outline
            } else {
                kind
            };
            line.along = along;
            line.events = events;
        }
        Ok(())
    }

    fn add_contours(&mut self) -> Result<(), ExactDrawingError> {
        let toward = self.view.frame.z;
        for f in 0..self.faces.len() {
            let face = &self.faces[f];
            let (lo, hi) = face.domain.bounds();
            let margin = 1e-3 * (hi.y - lo.y);
            let found = face.shape.contours(toward, (lo.y - margin, hi.y + margin));
            // The boundary crosses a contour where it runs along the view.
            let mut stops: Vec<Point3> = Vec::new();
            for &e in &face.edges {
                let line = &self.lines[e];
                for t in line.events.iter().chain([&line.track.from, &line.track.to]) {
                    stops.push(line.track.curve.at(*t)?);
                }
            }
            for (curve, range) in found {
                let closed = !matches!(curve, DrawnCurve::Curve(Curve3::Line(_)));
                let mut cuts: Vec<Scalar> = Vec::new();
                for p in &stops {
                    let t = parameter(&curve, *p);
                    if (curve.at(t)? - *p).length() <= self.resolution {
                        cuts.push(t);
                    }
                }
                cuts.sort_by(Scalar::total_cmp);
                let (from, to) = match cuts.first() {
                    Some(&first) if closed => (first, first + core::f64::consts::TAU),
                    _ => (range.start, range.end),
                };
                for t in &mut cuts {
                    if closed {
                        *t = angle_from(from, *t);
                    }
                }
                let domain = &self.faces[f].domain;
                let edges = &self.faces[f].edges;
                let shape = &self.faces[f].shape;
                let inside = |t: Scalar| {
                    let p = curve.at(t)?;
                    let held = domain
                        .contains(shape.parameters(p))
                        .map_err(|_| ExactDrawingError::Evaluation)?;
                    if held == Some(false) {
                        return Ok(false);
                    }
                    // Where an edge runs along the contour, it is drawn instead.
                    for line in edges.iter().map(|e| &self.lines[*e]).filter(|l| l.along) {
                        if self.passes(line, p)? {
                            return Ok(false);
                        }
                    }
                    Ok(true)
                };
                let track = Track {
                    curve: curve.clone(),
                    from,
                    to,
                };
                let mut bisected = 0;
                let mut budget = Budget {
                    left: self.budget.left,
                };
                let parts = split(&track, cuts, &inside, &mut budget, &mut bisected)?;
                self.budget = budget;
                self.bisected += bisected;
                for (from, to, held) in parts {
                    if !held {
                        continue;
                    }
                    let track = Track {
                        curve: curve.clone(),
                        from,
                        to,
                    };
                    let spans = self.spans(&track)?;
                    let events = self.cusps(&track)?;
                    self.lines.push(Line {
                        body: self.faces[f].body,
                        source: PieceSource::Contour(self.faces[f].id),
                        kind: PieceKind::Outline,
                        track,
                        along: true,
                        point: false,
                        faces: vec![f],
                        image: ImageBox::of(&spans),
                        spans,
                        events,
                    });
                }
            }
        }
        Ok(())
    }

    /// Whether a line goes through a point in space, to the tolerance.
    fn passes(&self, line: &Line, p: Point3) -> Result<bool, ExactDrawingError> {
        let q = self.view.map(p);
        let mut waiting = line.spans.clone();
        while let Some(s) = waiting.pop() {
            let along = s.p[1] - s.p[0];
            let size = along.length_squared();
            let f = if size > 0.0 {
                ((q - s.p[0]).dot(along) / size).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let off = (q - s.p[0] - along * f).length();
            if off > s.stray + self.tolerance {
                continue;
            }
            if off + s.stray <= self.tolerance || s.stray <= self.grain {
                return Ok(true);
            }
            waiting.extend(line.track.halves(&self.view, &s)?);
        }
        Ok(false)
    }

    /// Where a torus's contour runs along the view direction itself: its image
    /// turns back there in a cusp, and it goes behind the torus or comes out.
    fn cusps(&self, track: &Track) -> Result<Vec<Scalar>, ExactDrawingError> {
        let DrawnCurve::TorusContour(contour) = &track.curve else {
            return Ok(Vec::new());
        };
        let shape = Shape::torus_of(contour);
        let toward = self.view.frame.z;
        let h = 1e-6;
        let sideways = |t: Scalar| {
            let step = contour.point(t + h) - contour.point(t - h);
            Ok(step.dot(shape.normal(contour.point(t)).cross(toward)) / h)
        };
        roots(&sideways, (track.from, track.to), 720, 0.0)
    }
}

impl SceneFace<'_> {
    /// The face's normal at a point of it.
    fn outward(&self, p: Point3) -> Option<Vec3> {
        let uv = self.shape.parameters(p);
        let n = normal(self.surface, uv.x, uv.y).ok()?;
        Some(if self.reversed { -n } else { n })
    }
}

fn parameter(curve: &DrawnCurve, p: Point3) -> Scalar {
    match curve {
        DrawnCurve::Curve(Curve3::Line(l)) => {
            (p - l.origin).dot(l.direction) / l.direction.length_squared()
        }
        DrawnCurve::Curve(Curve3::Circle(c)) => {
            let v = p - c.frame.origin;
            v.dot(c.frame.y).atan2(v.dot(c.frame.x))
        }
        DrawnCurve::TorusContour(c) => c.angle(p),
        // No contour is another curve.
        DrawnCurve::Curve(_) => 0.0,
    }
}

/// Cut a track at `cuts` into stretches with one answer to `ask` each.
///
/// Each stretch is asked at five places. Where they disagree, a change was
/// not named, and it is located by bisection.
pub(crate) fn split<T: Copy + PartialEq>(
    track: &Track,
    mut cuts: Vec<Scalar>,
    ask: &dyn Fn(Scalar) -> Result<T, ExactDrawingError>,
    budget: &mut Budget,
    bisected: &mut usize,
) -> Result<Vec<(Scalar, Scalar, T)>, ExactDrawingError> {
    let least = 1e-12 * (track.to - track.from);
    cuts.retain(|t| *t > track.from + least && *t < track.to - least);
    cuts.push(track.to);
    cuts.sort_by(Scalar::total_cmp);
    let mut out: Vec<(Scalar, Scalar, T)> = Vec::new();
    let mut add = |from: Scalar, to: Scalar, answer: T| match out.last_mut() {
        Some(last) if last.2 == answer => last.1 = to,
        _ => out.push((from, to, answer)),
    };
    let mut from = track.from;
    for to in cuts {
        if to - from <= least {
            continue;
        }
        let mut start = from;
        let mut last: Option<(Scalar, T)> = None;
        for f in [0.13, 0.31, 0.5, 0.71, 0.89] {
            budget.step()?;
            let t = from + (to - from) * f;
            let answer = ask(t)?;
            if let Some((before, was)) = last {
                if was != answer {
                    let (mut a, mut b) = (before, t);
                    for _ in 0..50 {
                        budget.step()?;
                        let m = 0.5 * (a + b);
                        if ask(m)? == was {
                            a = m;
                        } else {
                            b = m;
                        }
                    }
                    *bisected += 1;
                    add(start, b, was);
                    start = b;
                }
            }
            last = Some((t, answer));
        }
        if let Some((_, answer)) = last {
            add(start, to, answer);
        }
        from = to;
    }
    // Stretches too short to ask join the one before them.
    if let Some(last) = out.last_mut() {
        last.1 = track.to;
    }
    Ok(out)
}

pub(crate) fn unique(bodies: &[DrawnBody<'_>]) -> bool {
    let mut ids: Vec<BodyId> = bodies.iter().map(|b| b.id).collect();
    ids.sort();
    ids.windows(2).all(|p| p[0] != p[1])
}
