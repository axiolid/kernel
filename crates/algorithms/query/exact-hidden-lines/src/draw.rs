//! Which stretches of the curves of a scene can be seen.

use axiolid_core::{Interval, Point3, Scalar, Vec3};

use crate::lens::Side;
use crate::scene::{places, roots, split, unique, Line, Place, Scene, TANGENT};
use crate::track::{off_segment, Budget, Meets};
use crate::{
    DrawnBody, DrawnPiece, ExactDrawing, ExactDrawingError, ExactDrawingEvidence,
    ExactDrawingOptions, ExactView, PieceKind, PieceSource,
};

/// Draw the edges and contours of `bodies` in `view`.
///
/// All bodies hide each other and themselves. The [crate docs](crate) state
/// what is drawn, what visible means and how accurate it is.
///
/// # Errors
///
/// See [`ExactDrawingError`]. A body that cannot be drawn whole is refused; no
/// part of it is left out.
pub fn hidden_lines(
    bodies: &[DrawnBody<'_>],
    view: &ExactView,
    options: &ExactDrawingOptions,
) -> Result<ExactDrawing, ExactDrawingError> {
    check(bodies, view, options)?;
    let mut scene = Scene::new(bodies, view, options)?;
    let mut evidence = ExactDrawingEvidence {
        resolution: scene.resolution,
        ..ExactDrawingEvidence::default()
    };
    for line in &scene.lines {
        match line.source {
            PieceSource::Edge(_) => {
                evidence.edges += 1;
                evidence.point_edges += usize::from(line.point);
            }
            PieceSource::Contour(_) => evidence.contours += 1,
            PieceSource::Cut { .. } | PieceSource::CapEdge { .. } => evidence.cuts += 1,
            PieceSource::Crossing { .. } => evidence.crossings += 1,
        }
    }
    let mut pieces = Vec::new();
    for k in 0..scene.lines.len() {
        let line = &scene.lines[k];
        if line.point || (line.kind == PieceKind::Smooth && !options.smooth) {
            continue;
        }
        let cuts = scene.changes(k)?;
        let mut budget = Budget {
            left: scene.budget.left,
        };
        let mut bisected = 0;
        let line = &scene.lines[k];
        let ask = |t: Scalar| scene.seen(line, line.track.curve.at(t)?);
        let parts = split(
            &line.track,
            cuts,
            &ask,
            &mut budget,
            scene.joint,
            &mut bisected,
        )?;
        let parts = scene.absorb(line, parts, &mut evidence.absorbed)?;
        for (from, to, visible) in parts {
            if visible || options.hidden {
                pieces.push(DrawnPiece {
                    body: bodies[line.body].id,
                    source: line.source,
                    kind: line.kind,
                    visible,
                    curve: line.track.curve.clone(),
                    interval: Interval::new(from, to),
                });
            }
        }
        scene.budget = budget;
        scene.bisected += bisected;
    }
    let order = |p: &DrawnPiece| bodies.iter().position(|b| b.id == p.body);
    pieces.sort_by_key(order);
    evidence.bisected = scene.bisected;
    Ok(ExactDrawing {
        view: view.clone(),
        pieces,
        evidence,
    })
}

fn check(
    bodies: &[DrawnBody<'_>],
    view: &ExactView,
    options: &ExactDrawingOptions,
) -> Result<(), ExactDrawingError> {
    let positive = |v: Scalar| v.is_finite() && v > 0.0;
    if !positive(options.tolerance) {
        return Err(ExactDrawingError::Invalid("the tolerance must be positive"));
    }
    if !(options.smooth_angle.is_finite() && options.smooth_angle >= 0.0) {
        return Err(ExactDrawingError::Invalid(
            "the smooth angle must not be negative",
        ));
    }
    let (x, y, z) = (view.frame.x, view.frame.y, view.frame.z);
    let off = [
        x.dot(x) - 1.0,
        y.dot(y) - 1.0,
        z.dot(z) - 1.0,
        x.dot(y),
        y.dot(z),
        z.dot(x),
        x.cross(y).dot(z) - 1.0,
    ];
    if !view.frame.origin.is_finite() || !off.iter().all(|e| e.abs() <= 1e-9) {
        return Err(ExactDrawingError::Invalid(
            "the view's frame must be orthonormal and right-handed",
        ));
    }
    if !unique(bodies) {
        return Err(ExactDrawingError::Invalid("two bodies have the same id"));
    }
    Ok(())
}

impl Scene<'_> {
    /// Where the visibility of a line may change.
    fn changes(&mut self, k: usize) -> Result<Vec<Scalar>, ExactDrawingError> {
        let line = &self.lines[k];
        let mut out = line.events.clone();
        let meets = Meets {
            lens: &self.lens,
            reach: self.tolerance,
        };
        for (j, other) in self.lines.iter().enumerate() {
            if line.image.meets(&other.image, 2.0 * self.tolerance) {
                let (a, b) = (
                    (&line.track, &line.spans[..]),
                    (&other.track, &other.spans[..]),
                );
                meets.between(a, b, j == k, &mut self.budget, &mut out)?;
            }
        }
        // Bodies may overlap: a line goes through a face of another.
        for face in &self.faces {
            let own = face.body == line.body || Some(face.body) == line.other;
            if own || !line.image.meets(&face.image, self.tolerance) {
                continue;
            }
            self.budget.step()?;
            let track = &line.track;
            let off = |t| Ok(face.shape.distance(track.curve.at(t)?));
            let places = places(line.spans.iter().map(|s| s.t), 32, 2);
            out.extend(roots(&off, &places, self.grain)?);
        }
        Ok(out)
    }

    /// Whether nothing lies in front of a point of a line.
    fn seen(&self, line: &Line, p: Point3) -> Result<bool, ExactDrawingError> {
        let toward = self.lens.toward(p);
        let image = self.lens.image(p);
        for (k, face) in self.faces.iter().enumerate() {
            if !face.image.holds(image, self.image_grain) {
                continue;
            }
            let own = line.faces.contains(&k);
            let mut hits = face.shape.hits(p, toward, self.grain)?;
            // Hits the point itself is: it lies on the face there.
            let middle = |from: Scalar, to: Scalar| 0.5 * (from + to);
            // An edge lies on its faces within what the body was made to; a
            // contour is computed on its surface.
            let contour = matches!(line.source, PieceSource::Contour(_));
            let slack = if own && !contour {
                self.tolerance
            } else {
                self.grain
            };
            let itself = |s: Scalar| {
                face.shape.distance(p + toward * (0.5 * s)).abs() <= slack
                    && (own || face.shape.distance(p).abs() <= slack)
            };
            if own && !line.along {
                // The surface goes through the point once.
                let nearest = hits
                    .iter()
                    .map(|h| middle(h.from, h.to))
                    .enumerate()
                    .min_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
                if let Some((at, s)) = nearest {
                    if itself(s) {
                        hits.remove(at);
                    }
                }
            } else {
                hits.retain(|h| !itself(middle(h.from, h.to)));
            }
            for hit in hits {
                if hit.to <= self.tolerance {
                    continue;
                }
                let s = middle(hit.from.max(self.tolerance), hit.to);
                let q = p + toward * s;
                // A ray that leaves at a flat angle is soon beyond the plane,
                // though long within the tolerance of it.
                let out = |s: &Side| s.beyond(q) > s.beyond(p).max(self.grain);
                if self.sides.iter().any(out) {
                    continue;
                }
                let uv = hit.uv.unwrap_or_else(|| face.shape.parameters(q));
                let held = face
                    .domain
                    .contains(uv)
                    .map_err(|_| ExactDrawingError::Evaluation)?;
                // Undecided is on the boundary, which the face holds.
                if held != Some(false) {
                    return Ok(false);
                }
            }
        }
        if self.under_cap(line, p, toward)? {
            return Ok(false);
        }
        // A ray that runs in a face seen edge-on meets the lines round it.
        for other in &self.lines {
            if matches!(other.source, PieceSource::Edge(_) | PieceSource::Cut { .. })
                && !other.faces.is_empty()
                && other.image.holds(image, self.image_grain)
                && self.covers(other, image)?
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether a point looks to the viewer through a cap: where the ray leaves
    /// what the view keeps, it is in a solid the plane there cuts.
    fn under_cap(&self, line: &Line, p: Point3, toward: Vec3) -> Result<bool, ExactDrawingError> {
        let mut out = Scalar::INFINITY;
        for side in self.sides.iter().filter(|s| s.by.is_some()) {
            let rise = side.normal.dot(toward);
            if rise > TANGENT {
                out = out.min(-side.beyond(p) / rise);
            }
        }
        if !out.is_finite() || out <= self.tolerance {
            return Ok(false);
        }
        let q = p + toward * out;
        for (k, body) in self.bodies.iter().enumerate() {
            if !body.solid {
                continue;
            }
            // A cap is closed, as a face is. A contour leaves its own body so
            // slowly that it is on the boundary for a while.
            let leaves = k == line.body && matches!(line.source, PieceSource::Contour(_));
            match self.place(q, k, self.grain)? {
                Place::Inside => return Ok(true),
                Place::On if !leaves => return Ok(true),
                Place::On | Place::Outside => {}
            }
        }
        Ok(false)
    }

    /// Whether a line passes in front of an image point where a face of it is
    /// seen edge-on. Elsewhere the face itself is hit; near a contour an edge
    /// runs within rounding of it for a way without hiding it.
    fn covers(&self, line: &Line, p: Vec3) -> Result<bool, ExactDrawingError> {
        let lens = &self.lens;
        let front = lens.depth(p.z) + self.tolerance;
        let mut waiting = line.spans.clone();
        while let Some(s) = waiting.pop() {
            if lens.depth(s.p[0].z.max(s.p[1].z) + s.deep) <= front {
                continue;
            }
            let (off, f) = off_segment(p, &s.p);
            if off > s.stray + self.image_grain {
                continue;
            }
            if s.stray <= self.image_grain {
                let along = crate::track::flat(s.p[1] - s.p[0]).length();
                let key = if along <= self.image_grain {
                    // Seen end-on it covers through all its depth.
                    s.p[0].z.max(s.p[1].z)
                } else {
                    s.p[0].z + (s.p[1].z - s.p[0].z) * f
                };
                let at = line.track.curve.at(s.at(lens, f))?;
                let edge_on = |face: &usize| {
                    let lean = self.faces[*face].shape.normal(at).dot(lens.toward(at));
                    lean.abs() <= TANGENT
                };
                if lens.depth(key) > front && line.faces.iter().any(edge_on) {
                    return Ok(true);
                }
                continue;
            }
            waiting.extend(line.track.halves(lens, &s)?);
        }
        Ok(false)
    }

    /// Give stretches below the resolution to the longer neighbour.
    fn absorb(
        &self,
        line: &Line,
        parts: Vec<(Scalar, Scalar, bool)>,
        absorbed: &mut usize,
    ) -> Result<Vec<(Scalar, Scalar, bool)>, ExactDrawingError> {
        let mut parts = parts
            .into_iter()
            .map(|(a, b, seen)| Ok((a, b, seen, line.track.length(&self.lens, a, b)?)))
            .collect::<Result<Vec<_>, ExactDrawingError>>()?;
        while parts.len() > 1 {
            let shortest = (0..parts.len()).min_by(|a, b| parts[*a].3.total_cmp(&parts[*b].3));
            let Some(k) = shortest.filter(|k| parts[*k].3 <= self.resolution) else {
                break;
            };
            *absorbed += 1;
            // Neighbours answer differently, so those of one part agree.
            let from = k.saturating_sub(1);
            let to = (k + 1).min(parts.len() - 1);
            let seen = !parts[k].2;
            let length = parts[from..=to].iter().map(|p| p.3).sum();
            parts.splice(from..=to, [(parts[from].0, parts[to].1, seen, length)]);
        }
        Ok(parts
            .into_iter()
            .map(|(a, b, seen, _)| (a, b, seen))
            .collect())
    }
}
