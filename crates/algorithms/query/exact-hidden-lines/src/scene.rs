//! The bodies of a drawing as faces and curves ready to be asked.

use axiolid_brep_boolean::section_edges;
use axiolid_core::{Point3, Scalar, Tolerance, Vec3};
use axiolid_curve::{Curve3, Line3};
use axiolid_evaluate::surface::normal;
use axiolid_measure::FaceDomain;
use axiolid_surface::Surface;
use axiolid_topology::{EdgeId, FaceId, Orientation};

use crate::lens::{sides, Lens, Side};
use crate::shape::{angle_from, Shape};
use crate::track::{Budget, Chord, Span, Track};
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

    pub(crate) const ALL: Self = Self {
        lo: [Scalar::NEG_INFINITY; 2],
        hi: [Scalar::INFINITY; 2],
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
    pub(crate) image: ImageBox,
    /// Where the edges round it go through a plane of the view.
    marks: Vec<Point3>,
    surface: &'a Surface,
    reversed: bool,
}

/// An edge of a body before the view leaves out parts of it.
struct RawEdge {
    body: usize,
    id: EdgeId,
    track: Track,
    chords: Vec<Chord>,
    faces: Vec<usize>,
}

/// A body as a whole.
pub(crate) struct SceneBody {
    id: BodyId,
    /// Its faces close, so a plane that cuts it leaves a cap.
    pub(crate) solid: bool,
    /// Its faces, as indices into [`Scene::faces`].
    pub(crate) faces: core::ops::Range<usize>,
    /// A box round its edges, which need not hold its curved faces.
    middle: Point3,
}

/// A curve that may be drawn, and where its visibility may change.
pub(crate) struct Line {
    pub(crate) body: usize,
    /// The second body of a line in which two cross.
    pub(crate) other: Option<usize>,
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

/// What a curve computed on a face is laid down as.
#[derive(Clone, Copy)]
struct Laid {
    source: PieceSource,
    kind: PieceKind,
    /// The plane of the view it lies in, as an index into [`Scene::sides`].
    plane: Option<usize>,
}

pub(crate) struct Scene<'a> {
    pub(crate) lens: Lens,
    /// The planes the view keeps one side of.
    pub(crate) sides: Vec<Side>,
    pub(crate) bodies: Vec<SceneBody>,
    pub(crate) faces: Vec<SceneFace<'a>>,
    pub(crate) lines: Vec<Line>,
    raw: Vec<RawEdge>,
    /// Extent of the bodies in space, the largest along the view's axes.
    size: Scalar,
    /// Extent of what is kept in the image.
    image_size: Scalar,
    pub(crate) tolerance: Scalar,
    /// Rounding of a point: closer is the same place.
    pub(crate) grain: Scalar,
    /// The same in the image.
    pub(crate) image_grain: Scalar,
    /// Within this a computed curve and an edge are at one place in space.
    pub(crate) joint: Scalar,
    pub(crate) resolution: Scalar,
    pub(crate) budget: Budget,
    pub(crate) bisected: usize,
}

/// Places along a curve cut into chords: `each` to a chord, or more where
/// there would be fewer than `least`. Chords are short where the curve bends,
/// however its parameter runs.
pub(crate) fn places(
    chords: impl ExactSizeIterator<Item = [Scalar; 2]>,
    least: usize,
    each: usize,
) -> Vec<Scalar> {
    let each = each.max(least.div_ceil(chords.len().max(1)));
    let mut out = Vec::new();
    let mut end = None;
    for [a, b] in chords {
        out.extend((0..each).map(|k| a + (b - a) * k as Scalar / each as Scalar));
        end = Some(b);
    }
    out.extend(end);
    out
}

/// Parameters where `f` is zero: sign changes between neighbouring places,
/// and lows between them that reach the other side or come within `zero`.
pub(crate) fn roots(
    f: &dyn Fn(Scalar) -> Result<Scalar, ExactDrawingError>,
    places: &[Scalar],
    zero: Scalar,
) -> Result<Vec<Scalar>, ExactDrawingError> {
    let at = |k: usize| places[k];
    let samples = places.len().saturating_sub(1);
    let values = places
        .iter()
        .map(|t| f(*t))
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
            lens: Lens::new(view, 1.0),
            sides: sides(view, options.tolerance)?,
            bodies: Vec::new(),
            faces: Vec::new(),
            lines: Vec::new(),
            raw: Vec::new(),
            size: 0.0,
            image_size: 0.0,
            tolerance: options.tolerance,
            grain: 0.0,
            image_grain: 0.0,
            joint: options.tolerance,
            resolution: options.tolerance,
            budget: Budget {
                left: options.max_steps,
            },
            bisected: 0,
        };
        let mut first = Vec::new();
        for (body, drawn) in bodies.iter().enumerate() {
            first.push(scene.raw.len());
            scene.add_edges(body, drawn)?;
        }
        scene.measure(bodies)?;
        first.push(scene.raw.len());
        for (body, drawn) in bodies.iter().enumerate() {
            let from = scene.faces.len();
            scene.add_faces(body, drawn, first[body])?;
            let edges = &scene.raw[first[body]..first[body + 1]];
            let ends = edges.iter().flat_map(|e| e.chords.iter().map(|c| c.at[0]));
            let count = ends.clone().count().max(1) as Scalar;
            scene.bodies.push(SceneBody {
                id: drawn.id,
                solid: !edges.is_empty() && edges.iter().all(|e| e.faces.len().is_multiple_of(2)),
                faces: from..scene.faces.len(),
                middle: ends.fold(Vec3::ZERO, |sum, p| sum + p / count),
            });
        }
        scene.keep_edges()?;
        scene.judge_edges(options)?;
        scene.add_sections()?;
        scene.add_contours()?;
        scene.add_cap_edges()?;
        if options.crossings {
            scene.add_crossings(bodies)?;
        }
        // Where the image ends or the far depth does, a face may go on
        // without a line to bound it.
        let bounded = view.region.is_none() && view.far.is_none();
        for face in 0..scene.faces.len() {
            let of = |l: &&Line| l.faces.contains(&face);
            let lines = scene.lines.iter().filter(of);
            scene.faces[face].image = if bounded {
                lines.fold(ImageBox::EMPTY, |b, l| b.join(&l.image))
            } else {
                ImageBox::ALL
            };
        }
        Ok(scene)
    }

    /// Whether the view keeps a point, to the tolerance.
    pub(crate) fn kept(&self, p: Point3) -> bool {
        self.sides.iter().all(|s| s.beyond(p) <= self.tolerance)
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
                    Track::new(
                        DrawnCurve::Curve(curve.clone()),
                        interval.start.min(interval.end),
                        interval.start.max(interval.end),
                    )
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
                    Track::new(DrawnCurve::Curve(Curve3::Line(line)), 0.0, 1.0)
                }
            };
            self.raw.push(RawEdge {
                body,
                id,
                track,
                chords: Vec::new(),
                faces: Vec::new(),
            });
        }
        Ok(())
    }

    /// Size the scene, set what rounding means in it, and cut the edges into
    /// chords.
    fn measure(&mut self, bodies: &[DrawnBody<'a>]) -> Result<(), ExactDrawingError> {
        let (mut lo, mut hi) = (
            Vec3::splat(Scalar::INFINITY),
            Vec3::splat(-Scalar::INFINITY),
        );
        let far = self.lens.view.frame.origin.abs().max_element();
        let far = bodies
            .iter()
            .flat_map(|b| b.brep.topology().vertices())
            .fold(far, |m, v| m.max(v.position.abs().max_element()));
        for edge in &self.raw {
            for c in edge.track.chords(Scalar::INFINITY, &mut self.budget)? {
                for p in c.at.map(|p| self.lens.view.local(p)) {
                    lo = lo.min(p - Vec3::splat(c.off));
                    hi = hi.max(p + Vec3::splat(c.off));
                }
            }
        }
        self.size = (hi - lo).max_element().max(0.0);
        self.grain = 1e-12 * self.size + 16.0 * Scalar::EPSILON * far.max(self.size);
        self.joint = self.tolerance.max(4.0 * (self.size * self.grain).sqrt());
        for k in 0..self.raw.len() {
            let track = self.raw[k].track.clone();
            self.raw[k].chords = self.chords(&track)?;
        }
        Ok(())
    }

    fn chords(&mut self, track: &Track) -> Result<Vec<Chord>, ExactDrawingError> {
        track.chords((self.size / 256.0).max(self.grain), &mut self.budget)
    }

    fn spans(&mut self, track: &Track) -> Result<Vec<Span>, ExactDrawingError> {
        track.spans(
            &self.lens,
            (self.image_size / 256.0).max(self.image_grain),
            &mut self.budget,
        )
    }

    /// Where a curve goes through the planes of the view, except `own`.
    fn plane_cuts(
        &self,
        track: &Track,
        chords: &[Chord],
        own: Option<usize>,
    ) -> Result<Vec<Scalar>, ExactDrawingError> {
        let mut out = Vec::new();
        if self.sides.is_empty() {
            return Ok(out);
        }
        let places = places(chords.iter().map(|c| c.t), 96, 4);
        for (k, side) in self.sides.iter().enumerate() {
            if own == Some(k) {
                continue;
            }
            let beyond = |t: Scalar| Ok(side.beyond(track.curve.at(t)?));
            // Certainly on one side, or in the plane all along.
            let clear = |sign: Scalar| {
                chords
                    .iter()
                    .all(|c| c.at.iter().all(|p| sign * side.beyond(*p) > c.off))
            };
            if clear(1.0) || clear(-1.0) {
                continue;
            }
            let mut most: Scalar = 0.0;
            for t in &places {
                most = most.max(Scalar::abs(beyond(*t)?));
            }
            if most > self.tolerance {
                out.extend(roots(&beyond, &places, self.grain)?);
            }
        }
        Ok(out)
    }

    /// The edges, without what the view leaves out.
    fn keep_edges(&mut self) -> Result<(), ExactDrawingError> {
        let raw = core::mem::take(&mut self.raw);
        let mut kept = Vec::new();
        for edge in &raw {
            let cuts = self.plane_cuts(&edge.track, &edge.chords, None)?;
            for t in &cuts {
                let p = edge.track.curve.at(*t)?;
                for &f in &edge.faces {
                    self.faces[f].marks.push(p);
                }
            }
            if self.sides.is_empty() {
                kept.push((edge, edge.track.from, edge.track.to));
                continue;
            }
            let ask = |t: Scalar| Ok(self.kept(edge.track.curve.at(t)?));
            let mut budget = Budget {
                left: self.budget.left,
            };
            let mut bisected = 0;
            let parts = split(
                &edge.track,
                cuts,
                &ask,
                &mut budget,
                self.joint,
                &mut bisected,
            )?;
            self.budget = budget;
            self.bisected += bisected;
            let held = parts.into_iter().filter(|p| p.2);
            kept.extend(held.map(|(from, to, _)| (edge, from, to)));
        }
        self.focus(&kept)?;
        for (edge, from, to) in kept {
            let track = edge.track.part(from, to);
            let spans = self.spans(&track)?;
            let ends = spans.iter().flat_map(|s| s.p);
            let first = spans.first().map_or(Vec3::ZERO, |s| s.p[0]);
            let point = ends
                .map(|p| crate::track::flat(p - first).length())
                .fold(0.0, Scalar::max)
                <= self.tolerance;
            self.lines.push(Line {
                body: edge.body,
                other: None,
                source: PieceSource::Edge(edge.id),
                kind: PieceKind::Boundary,
                track,
                along: false,
                point,
                faces: edge.faces.clone(),
                image: ImageBox::of(&spans),
                spans,
                events: Vec::new(),
            });
        }
        self.raw = raw;
        Ok(())
    }

    /// Set the image's distance, extent, rounding and resolution by what the
    /// view keeps of the edges.
    fn focus(&mut self, kept: &[(&RawEdge, Scalar, Scalar)]) -> Result<(), ExactDrawingError> {
        let mut points = Vec::new();
        for (edge, from, to) in kept {
            for f in 0..=16 {
                let t = from + (to - from) * Scalar::from(f) / 16.0;
                points.push(edge.track.curve.at(t)?);
            }
        }
        if self.lens.view.projection == crate::ExactProjection::Parallel {
            self.image_size = self.size;
            self.image_grain = self.grain;
        } else {
            let depths = points.iter().map(|p| -self.lens.view.local(*p).z);
            let far = depths.fold(0.0, Scalar::max);
            self.lens.screen = if far > 0.0 { far } else { 1.0 };
            let mut image = ImageBox::EMPTY;
            let mut scale: Scalar = 1.0;
            for p in &points {
                image = image.with(self.lens.image(*p), 0.0);
                scale = scale.max(self.lens.scale(*p));
            }
            let wide = (0..2).map(|k| image.hi[k] - image.lo[k]);
            self.image_size = wide.fold(0.0, Scalar::max);
            self.image_grain = self.grain * scale;
        }
        self.resolution = self
            .tolerance
            .max(4.0 * (self.image_size * self.image_grain).sqrt());
        Ok(())
    }

    fn add_faces(
        &mut self,
        body: usize,
        drawn: &DrawnBody<'a>,
        first_edge: usize,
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
            let domain = FaceDomain::new(brep, id, self.linear()?)
                .map_err(|_| refuse("its boundary does not enclose a domain"))?
                .ok_or(refuse("its domain cannot be read from its pcurves"))?;
            let at = self.faces.len();
            for bound in &face.bounds {
                let wire = topology
                    .loops()
                    .get(bound.loop_id.index())
                    .ok_or(refuse("a loop is not there"))?;
                for used in &wire.edges {
                    let known = self
                        .raw
                        .get_mut(first_edge + used.edge.index())
                        .ok_or(refuse("an edge is not there"))?;
                    known.faces.push(at);
                }
            }
            self.faces.push(SceneFace {
                body,
                id,
                shape,
                domain,
                image: ImageBox::EMPTY,
                marks: Vec::new(),
                surface,
                reversed: face.orientation == Orientation::Reversed,
            });
        }
        Ok(())
    }

    fn linear(&self) -> Result<Tolerance, ExactDrawingError> {
        Tolerance::new(self.tolerance, 1e-9)
            .map_err(|_| ExactDrawingError::Invalid("the tolerance must be positive"))
    }

    /// Whether a line runs along a contour of a face it lies on, and where it
    /// crosses one otherwise.
    fn leaning(
        &mut self,
        track: &Track,
        spans: &[Span],
        faces: &[usize],
    ) -> Result<(bool, Vec<Scalar>), ExactDrawingError> {
        let (mut along, mut events) = (false, Vec::new());
        for &face in faces {
            let shape = &self.faces[face].shape;
            let lean = |t| {
                let p = track.curve.at(t)?;
                Ok(shape.normal(p).dot(self.lens.toward(p)))
            };
            let mut most: Scalar = 0.0;
            for i in 0..=16 {
                let t = track.from + (track.to - track.from) * i as Scalar / 16.0;
                most = most.max(Scalar::abs(lean(t)?));
            }
            if most <= TANGENT {
                along = true;
            } else {
                self.budget.step()?;
                let places = places(spans.iter().map(|s| s.t), 96, 4);
                events.extend(roots(&lean, &places, TANGENT)?);
            }
        }
        Ok((along, events))
    }

    /// Which edges are smooth, which lie on a contour, and where the others
    /// cross one.
    fn judge_edges(&mut self, options: &ExactDrawingOptions) -> Result<(), ExactDrawingError> {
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
            let (track, spans, faces) = (track.clone(), line.spans.clone(), line.faces.clone());
            let (along, events) = self.leaning(&track, &spans, &faces)?;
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

    /// Where the planes of the view cut the faces.
    fn add_sections(&mut self) -> Result<(), ExactDrawingError> {
        for f in 0..self.faces.len() {
            for k in 0..self.sides.len() {
                let side = self.sides[k];
                let Some(by) = side.by else {
                    continue;
                };
                let face = &self.faces[f];
                let (lo, hi) = face.domain.bounds();
                let margin = (hi - lo) * 1e-3;
                let bounds = (lo - margin, hi + margin);
                let found = face
                    .shape
                    .sections(side.point, side.normal, bounds, self.grain)
                    .map_err(|why| self.refused(face, why))?;
                let laid = Laid {
                    source: PieceSource::Cut { face: face.id, by },
                    kind: PieceKind::Cut,
                    plane: Some(k),
                };
                self.lay(f, found, laid)?;
            }
        }
        Ok(())
    }

    fn add_contours(&mut self) -> Result<(), ExactDrawingError> {
        for f in 0..self.faces.len() {
            let face = &self.faces[f];
            let (lo, hi) = face.domain.bounds();
            let margin = (hi - lo) * 1e-3;
            let found = face
                .shape
                .contours(self.lens.sight(), (lo - margin, hi + margin))
                .map_err(|why| self.refused(face, why))?;
            let laid = Laid {
                source: PieceSource::Contour(face.id),
                kind: PieceKind::Outline,
                plane: None,
            };
            self.lay(f, found, laid)?;
        }
        Ok(())
    }

    fn refused(&self, face: &SceneFace<'_>, why: &'static str) -> ExactDrawingError {
        ExactDrawingError::Face {
            body: self.bodies[face.body].id,
            face: face.id,
            why,
        }
    }

    /// Add the stretches of curves computed on a face's surface that are on
    /// the face and kept, and not on a line already there.
    fn lay(
        &mut self,
        f: usize,
        found: Vec<(DrawnCurve, axiolid_core::Interval)>,
        laid: Laid,
    ) -> Result<(), ExactDrawingError> {
        if found.is_empty() {
            return Ok(());
        }
        // Lines a computed one may run along, which is then not drawn again.
        let mut beside = Vec::new();
        // The boundary crosses a contour where it runs along the view, and a
        // plane where it goes through it.
        let mut stops: Vec<Point3> = self.faces[f].marks.clone();
        for (at, line) in self.lines.iter().enumerate() {
            if !line.faces.contains(&f) {
                continue;
            }
            let mut ends = line.events.clone();
            ends.extend([line.track.from, line.track.to]);
            for t in ends {
                stops.push(line.track.curve.at(t)?);
            }
            let same = match laid.plane {
                None => line.along,
                Some(k) => {
                    let side = &self.sides[k];
                    let beyond = |s: &Span| {
                        let ends = s.chord.at.iter();
                        ends.fold(0.0, |m: Scalar, p| m.max(side.beyond(*p).abs()))
                    };
                    line.spans.iter().all(|s| beyond(s) <= self.tolerance)
                }
            };
            if same {
                beside.push(at);
            }
        }
        for (curve, range) in found {
            // A traced curve may close, but it does not go on after its end.
            let closed = !matches!(
                curve,
                DrawnCurve::Curve(Curve3::Line(_) | Curve3::ImplicitSection(_))
                    | DrawnCurve::Cone(_)
            );
            let whole = Track::new(curve.clone(), range.start, range.end);
            let chords = self.chords(&whole)?;
            let mut cuts: Vec<Scalar> = Vec::new();
            for p in &stops {
                let mut t = match &curve {
                    DrawnCurve::Curve(Curve3::ImplicitSection(_)) => {
                        match self.along(&whole, &chords, *p)? {
                            Some(t) => t,
                            None => continue,
                        }
                    }
                    _ => parameter(&curve, *p),
                };
                if matches!(curve, DrawnCurve::Cone(_)) {
                    t = angle_from(range.start, t);
                    if t > range.end {
                        continue;
                    }
                }
                if (curve.at(t)? - *p).length() <= self.joint {
                    cuts.push(t);
                }
            }
            cuts.extend(self.plane_cuts(&whole, &chords, laid.plane)?);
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
            let shape = &self.faces[f].shape;
            let inside = |t: Scalar| {
                let p = curve.at(t)?;
                if !self.kept(p) {
                    return Ok(false);
                }
                let held = domain
                    .contains(shape.parameters(p))
                    .map_err(|_| ExactDrawingError::Evaluation)?;
                if held == Some(false) {
                    return Ok(false);
                }
                // Where an edge runs along the curve, it is drawn instead.
                for &line in &beside {
                    if self.passes(&self.lines[line], p)? {
                        return Ok(false);
                    }
                }
                Ok(true)
            };
            let track = whole.part(from, to);
            let mut bisected = 0;
            let mut budget = Budget {
                left: self.budget.left,
            };
            let parts = split(
                &track,
                cuts,
                &inside,
                &mut budget,
                self.joint,
                &mut bisected,
            )?;
            self.budget = budget;
            self.bisected += bisected;
            for (from, to, held) in parts {
                if held {
                    let track = whole.part(from, to);
                    let body = self.faces[f].body;
                    self.push(track, laid.source, laid.kind, (body, None), vec![f])?;
                }
            }
        }
        Ok(())
    }

    /// Add a line the view keeps whole.
    fn push(
        &mut self,
        track: Track,
        source: PieceSource,
        kind: PieceKind,
        (body, other): (usize, Option<usize>),
        faces: Vec<usize>,
    ) -> Result<(), ExactDrawingError> {
        let spans = self.spans(&track)?;
        let (along, events) = if kind == PieceKind::Outline {
            (true, self.cusps(&track, &spans, &faces)?)
        } else {
            self.leaning(&track, &spans, &faces)?
        };
        let first = spans.first().map_or(Vec3::ZERO, |s| s.p[0]);
        let ends = spans.iter().flat_map(|s| s.p);
        let reach = ends
            .map(|p| crate::track::flat(p - first).length())
            .fold(0.0, Scalar::max);
        self.lines.push(Line {
            body,
            other,
            source,
            kind,
            track,
            along,
            point: kind != PieceKind::Outline && reach <= self.tolerance,
            faces,
            image: ImageBox::of(&spans),
            spans,
            events,
        });
        Ok(())
    }

    /// Where two planes of the view meet inside a solid, its caps meet.
    fn add_cap_edges(&mut self) -> Result<(), ExactDrawingError> {
        for body in 0..self.bodies.len() {
            if !self.bodies[body].solid {
                continue;
            }
            for j in 0..self.sides.len() {
                for k in j + 1..self.sides.len() {
                    let (a, b) = (self.sides[j], self.sides[k]);
                    let (Some(by), Some(and)) = (a.by, b.by) else {
                        continue;
                    };
                    let direction = a.normal.cross(b.normal);
                    let sine = direction.length();
                    if sine <= TANGENT {
                        continue;
                    }
                    let direction = direction / sine;
                    // From the middle of the body to both planes.
                    let middle = self.bodies[body].middle;
                    let (u, v) = (a.beyond(middle), b.beyond(middle));
                    let across = (b.normal.cross(direction) * u + direction.cross(a.normal) * v)
                        / a.normal.dot(b.normal.cross(direction));
                    let line = Line3 {
                        origin: middle - across,
                        direction,
                    };
                    self.cap_edge(body, line, PieceSource::CapEdge { by, and })?;
                }
            }
        }
        Ok(())
    }

    fn cap_edge(
        &mut self,
        body: usize,
        line: Line3,
        source: PieceSource,
    ) -> Result<(), ExactDrawingError> {
        let mut cuts = Vec::new();
        for f in self.bodies[body].faces.clone() {
            let hits = self.faces[f]
                .shape
                .hits(line.origin, line.direction, self.grain)?;
            for hit in hits {
                cuts.extend([hit.from, hit.to]);
            }
        }
        let reach = 4.0 * self.size;
        let track = Track::new(DrawnCurve::Curve(Curve3::Line(line)), -reach, reach);
        let chords = self.chords(&track)?;
        cuts.extend(self.plane_cuts(&track, &chords, None)?);
        let ask = |t: Scalar| {
            let p = line.origin + line.direction * t;
            Ok(self.kept(p) && self.place(p, body, self.tolerance)? == Place::Inside)
        };
        let mut bisected = 0;
        let mut budget = Budget {
            left: self.budget.left,
        };
        let parts = split(&track, cuts, &ask, &mut budget, self.joint, &mut bisected)?;
        self.budget = budget;
        self.bisected += bisected;
        for (from, to, held) in parts {
            if held {
                let track = track.part(from, to);
                self.push(track, source, PieceKind::Cut, (body, None), Vec::new())?;
            }
        }
        Ok(())
    }

    /// The lines in which the faces of two bodies cross.
    fn add_crossings(&mut self, bodies: &[DrawnBody<'a>]) -> Result<(), ExactDrawingError> {
        for i in 0..bodies.len() {
            for j in i + 1..bodies.len() {
                let (a, b) = (&bodies[i], &bodies[j]);
                let edges = section_edges(a.brep, b.brep, self.linear()?).map_err(|e| {
                    ExactDrawingError::Crossing {
                        bodies: [a.id, b.id],
                        why: e.to_string(),
                    }
                })?;
                for edge in edges {
                    // One that runs along an edge is drawn as that edge.
                    if edge.along_a || edge.along_b {
                        continue;
                    }
                    let find = |body: usize, id: FaceId| {
                        let mut faces = self.bodies[body].faces.clone();
                        faces.find(|f| self.faces[*f].id == id)
                    };
                    let faces = [find(i, edge.face_a), find(j, edge.face_b)];
                    let source = PieceSource::Crossing {
                        face: edge.face_a,
                        with: b.id,
                        at: edge.face_b,
                    };
                    let track = Track::new(
                        DrawnCurve::Curve(edge.curve),
                        edge.span.start.min(edge.span.end),
                        edge.span.start.max(edge.span.end),
                    );
                    let faces: Vec<usize> = faces.into_iter().flatten().collect();
                    for (from, to) in self.kept_parts(&track)? {
                        let track = track.part(from, to);
                        let kind = PieceKind::Crossing;
                        self.push(track, source, kind, (i, Some(j)), faces.clone())?;
                    }
                }
            }
        }
        Ok(())
    }

    /// The stretches of a curve the view keeps.
    fn kept_parts(&mut self, track: &Track) -> Result<Vec<(Scalar, Scalar)>, ExactDrawingError> {
        if self.sides.is_empty() {
            return Ok(vec![(track.from, track.to)]);
        }
        let chords = self.chords(track)?;
        let cuts = self.plane_cuts(track, &chords, None)?;
        let ask = |t: Scalar| Ok(self.kept(track.curve.at(t)?));
        let mut bisected = 0;
        let mut budget = Budget {
            left: self.budget.left,
        };
        let parts = split(track, cuts, &ask, &mut budget, self.joint, &mut bisected)?;
        self.budget = budget;
        self.bisected += bisected;
        let held = parts.into_iter().filter(|p| p.2);
        Ok(held.map(|(from, to, _)| (from, to)).collect())
    }

    /// Where a point is to a solid; within `slack` of the boundary is on it.
    pub(crate) fn place(
        &self,
        p: Point3,
        body: usize,
        slack: Scalar,
    ) -> Result<Place, ExactDrawingError> {
        let faces = &self.faces[self.bodies[body].faces.clone()];
        let holds = |face: &SceneFace<'_>, q: Point3, known: Option<axiolid_core::Point2>| {
            let uv = known.unwrap_or_else(|| face.shape.parameters(q));
            let held = face.domain.contains(uv);
            held.map_err(|_| ExactDrawingError::Evaluation)
        };
        for face in faces {
            if face.shape.distance(p).abs() <= slack && holds(face, p, None)? != Some(false) {
                return Ok(Place::On);
            }
        }
        // Rays in odd directions; one that runs into an edge is not asked.
        let mut votes = [0, 0];
        'rays: for d in ODD.map(Vec3::normalize) {
            let mut odd = false;
            for face in faces {
                for hit in face.shape.hits(p, d, self.grain)? {
                    if hit.from <= 0.0 {
                        continue;
                    }
                    match holds(face, p + d * hit.from, hit.uv)? {
                        Some(true) => odd = !odd,
                        Some(false) => {}
                        None => continue 'rays,
                    }
                }
            }
            votes[usize::from(odd)] += 1;
            if votes[usize::from(odd)] == 2 {
                break;
            }
        }
        Ok(if votes[1] > votes[0] {
            Place::Inside
        } else {
            Place::Outside
        })
    }

    /// Where a curve passes a point closer than the places on it are told
    /// apart, by halving the chords near it.
    fn along(
        &self,
        track: &Track,
        chords: &[Chord],
        p: Point3,
    ) -> Result<Option<Scalar>, ExactDrawingError> {
        let mut best: Option<(Scalar, Scalar)> = None;
        for c in chords {
            let [a, b] = c.at;
            let way = b - a;
            let f =
                ((p - a).dot(way) / way.length_squared().max(Scalar::MIN_POSITIVE)).clamp(0.0, 1.0);
            if (p - a - way * f).length() > c.off + self.joint {
                continue;
            }
            // The distance has one low on a chord this short.
            let off = |t: Scalar| Ok::<_, ExactDrawingError>((track.curve.at(t)? - p).length());
            let [mut lo, mut hi] = c.t;
            for _ in 0..60 {
                let (l, h) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if off(l)? <= off(h)? {
                    hi = h;
                } else {
                    lo = l;
                }
            }
            let t = 0.5 * (lo + hi);
            let gap = off(t)?;
            if gap <= self.joint && best.is_none_or(|b| gap < b.1) {
                best = Some((t, gap));
            }
        }
        Ok(best.map(|b| b.0))
    }

    /// Whether a line goes through a point in space, to the tolerance.
    fn passes(&self, line: &Line, p: Point3) -> Result<bool, ExactDrawingError> {
        let mut waiting = line.spans.clone();
        while let Some(s) = waiting.pop() {
            let [a, b] = s.chord.at;
            let along = b - a;
            let size = along.length_squared();
            let f = if size > 0.0 {
                ((p - a).dot(along) / size).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let off = (p - a - along * f).length();
            if off > s.chord.off + self.tolerance {
                continue;
            }
            if off + s.chord.off <= self.tolerance || s.chord.off <= self.grain {
                return Ok(true);
            }
            waiting.extend(line.track.halves(&self.lens, &s)?);
        }
        Ok(false)
    }

    /// Where a contour runs along the view direction itself: its image turns
    /// back there in a cusp, and it goes behind the surface or comes out. Lines
    /// and circles have none.
    fn cusps(
        &self,
        track: &Track,
        spans: &[Span],
        faces: &[usize],
    ) -> Result<Vec<Scalar>, ExactDrawingError> {
        let shape = match (&track.curve, faces) {
            (DrawnCurve::Torus(contour), _) => Shape::torus_of(contour),
            (DrawnCurve::Curve(Curve3::ImplicitSection(_)), &[f, ..]) => {
                self.faces[f].shape.clone()
            }
            _ => return Ok(Vec::new()),
        };
        let h = 1e-6;
        let sideways = |t: Scalar| {
            let (a, b) = match track.curve {
                // It goes on past its ends.
                DrawnCurve::Torus(_) => (t - h, t + h),
                _ => ((t - h).max(track.from), (t + h).min(track.to)),
            };
            let step = track.curve.at(b)? - track.curve.at(a)?;
            let p = track.curve.at(t)?;
            Ok(step.dot(shape.normal(p).cross(self.lens.toward(p))) / h)
        };
        let places = places(spans.iter().map(|s| s.t), 720, 4);
        roots(&sideways, &places, 0.0)
    }
}

/// Where a point is to a solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Place {
    Inside,
    /// On the boundary.
    On,
    Outside,
}

/// Unit directions along nothing in particular.
const ODD: [Vec3; 7] = [
    Vec3::new(
        0.480_384_461_415_260_6,
        0.640_512_615_220_347_5,
        0.599_051_209_061_842,
    ),
    Vec3::new(
        -0.267_261_241_912_424_4,
        0.801_783_725_737_273_2,
        -0.534_522_483_824_848_8,
    ),
    Vec3::new(
        0.703_526_470_681_448_4,
        -0.211_057_941_204_434_5,
        -0.678_609_413_201_063_3,
    ),
    Vec3::new(
        -0.571_661_410_538_137_3,
        -0.428_746_057_903_603,
        0.699_536_199_737_455_8,
    ),
    Vec3::new(
        0.151_515_151_515_151_5,
        -0.929_292_929_292_929_3,
        0.336_811_439_137_702,
    ),
    Vec3::new(
        -0.904_534_033_733_290_9,
        0.301_511_344_577_763_6,
        0.301_511_344_577_763_6,
    ),
    Vec3::new(
        0.862_068_965_517_241_4,
        0.379_310_344_827_586_2,
        -0.336_147_905_914_712_6,
    ),
];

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
        DrawnCurve::Curve(Curve3::Ellipse(e)) => {
            let v = p - e.frame.origin;
            (v.dot(e.frame.y) / e.semi_axis_y).atan2(v.dot(e.frame.x) / e.semi_axis_x)
        }
        DrawnCurve::Torus(c) => c.parameter(p),
        DrawnCurve::Cone(c) => c.parameter(p),
        // No contour or section is another curve.
        DrawnCurve::Curve(_) => 0.0,
    }
}

/// Cut a track at `cuts` into stretches with one answer to `ask` each.
///
/// Each stretch is asked at five places. Where they disagree, a change was
/// not named, and it is located by bisection. One within `joint` of a cut is
/// that cut, moved by the tolerance; the others are counted in `bisected`.
pub(crate) fn split<T: Copy + PartialEq>(
    track: &Track,
    mut cuts: Vec<Scalar>,
    ask: &dyn Fn(Scalar) -> Result<T, ExactDrawingError>,
    budget: &mut Budget,
    joint: Scalar,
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
                    let found = track.curve.at(b)?;
                    let mut named = false;
                    for end in [from, to] {
                        named |= (track.curve.at(end)? - found).length() <= joint;
                    }
                    *bisected += usize::from(!named);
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
