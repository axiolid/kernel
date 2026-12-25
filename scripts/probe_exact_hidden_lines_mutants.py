"""Mutation probe for hidden lines of exact B-reps (#475, #570, ADR 0123).

Each mutant misplaces a contour, overlooks a place where the visibility changes, or decides a stretch wrongly, and must
turn a test red.
"""
import probe_lib

R = "crates/algorithms/query/exact-hidden-lines/src/"
SHAPE, CURVES, TRACK, SCENE, DRAW, LENS = (R + f + ".rs" for f in ("shape", "curves", "track", "scene", "draw", "lens"))
DOMAIN = "crates/algorithms/query/measure/src/exact_domain.rs"
TESTS = ["-p", "axiolid-exact-hidden-lines"]

MUTANTS = [
    # Contours.
    ("the oval's contour where its radius is square to the view", SHAPE, "let u = (-q.x * b).atan2(q.y * a);", "let u = (-q.x).atan2(q.y);"),
    ("a cone's contour as if it were a cylinder", SHAPE, "(lean / across).acos()", "FRAC_PI_2"),
    ("a cone seen from inside its mirror cone has rulings", SHAPE, "if lean.abs() >= across {", "if false {"),
    ("a ring from the side without its sections", SHAPE, "                    self.circle(centre, e, f.z, minor),\n", ""),
    # Rays.
    ("two crossings joined by their middle", SHAPE, "[0.25, 0.5, 0.75]", "[0.5]"),
    ("a touch is no hit", SHAPE, "if near(s) && !hits", "if false && !hits"),
    ("a face hides beyond its boundary", DRAW, "if held != Some(false) {", "if true || held.is_some() {"),
    ("a face hides nothing", DRAW, "if hit.to <= self.tolerance {", "if true || hit.to <= self.tolerance {"),
    ("the point's own place hides it", DRAW, "                hits.retain(|h| !itself(middle(h.from, h.to)));\n", ""),
    ("an edge drops every hit within the tolerance", DRAW, "if own && !line.along {", "if false {"),
    ("a contour is its surface's to the tolerance", DRAW, "let slack = if own && !contour {", "let slack = if own || !contour {"),
    ("a face seen edge-on hides nothing", DRAW, "&& self.covers(other, image)?", "&& false"),
    ("any edge hides a contour it touches", DRAW, "&& line.faces.iter().any(edge_on)", "&& !line.faces.is_empty()"),
    # Where it changes.
    ("crossings of images overlooked", TRACK, "        out.extend(crossings);\n", "        let _ = crossings;\n"),
    ("crossings left at their chords", TRACK, "Ok(if better { t } else { t0 })", "Ok(if better && t < Scalar::NEG_INFINITY { t } else { t0 })"),
    ("cusps overlooked", SCENE, "(true, self.cusps(&track, &spans, &faces)?)", "(true, Vec::new())"),
    ("an edge's crossings with its contour overlooked", SCENE, "events.extend(roots(", "drop(roots("),
    ("lines through other bodies overlooked", DRAW, "out.extend(roots(&off, &places, self.grain)?);", "roots(&off, &places, self.grain)?;"),
    ("changes between samples not located", SCENE, "if was != answer {", "if was != answer && t < Scalar::NEG_INFINITY {"),
    ("short stretches stay", DRAW, "while parts.len() > 1 {", "while false {"),
    # The eye.
    ("a cylinder seen from an eye as along a direction", SHAPE, "Family::Cylinder { r } => self.rulings(e.x / r, e.y / r, 1.0, v),", "Family::Cylinder { r } => self.rulings(e.x / r, e.y / r, 0.0, v),"),
    ("a cone's contour without the eye's height", SHAPE, "self.rulings(e.x, e.y, r + slope * e.z, v)", "self.rulings(e.x, e.y, r, v)"),
    ("a ball's contour through its centre", SHAPE, "self.circle(e * (r * r / (far * far)), x, d.cross(x), radius)", "self.circle(Vec3::ZERO, x, d.cross(x), radius)"),
    ("a ring's contour without the tube's radius", SHAPE, "[minor, 0.0],\n", "[0.0, 0.0],\n"),
    ("a ring seen from its axis as from beside", SHAPE, "if out <= ALONG * major => {", "if out < 0.0 => {"),
    ("the ray to the eye runs along the view", LENS, "Sight::From(eye) => (eye - p).normalize_or_zero(),", "Sight::From(_) => self.view.frame.z,"),
    ("the image's fraction taken for the curve's", LENS, "f * keys[1] / ((1.0 - f) * keys[0] + f * keys[1])", "f"),
    ("the image's distance bound without the slope", LENS, "self.screen * off * slope.hypot(1.0) / left", "0.01 * self.screen * off / left"),
    ("a chord at the eye has an image", LENS, "if near.is_nan() || left <= 0.5 * near {", "if near.is_nan() {"),
    # Curves of tori and cones.
    ("a figure eight only where it is smooth", CURVES, "let first = first.map(|f| f.clamp(-most, most));", "let first = first.map(|f| f.clamp(-1e300, 1e300));"),
    ("a root's slope bounded too low", CURVES, "let most = (0.5 * bend).sqrt();", "let most = (0.05 * bend).sqrt();"),
    ("the speed bound at a tenth", CURVES, "let by_speed = 0.5 * h", "let by_speed = 0.05 * h"),
    ("the bend bound at a tenth", CURVES, "let by_bend = 0.125 * h * h", "let by_bend = 0.0125 * h * h"),
    ("two curves that cross as two that turn back", CURVES, "if c[1] == 0.0 && (b * b - c[0] * c[0]).abs() <= 1e-14 * size {", "if false {"),
    ("the other half forgets to turn round", CURVES, "phase: phase + PI,", "phase,"),
    ("an oval on one side only", CURVES, "out.extend([1.0, -1.0].map(|side| {", "out.extend([1.0].map(|side| {"),
    # Sections.
    ("a plane along a pin's axis cuts an ellipse", SHAPE, "if m.z.abs() * tall <= grain || m.z.abs() <= ALONG {", "if false {"),
    ("an ellipse on its half diameters unturned", SHAPE, "let (sin, cos) = turn.sin_cos();\n        let (x, y)", "let (sin, cos) = (0.0 * turn, 1.0);\n        let (x, y)"),
    ("a cone cut through its tip in one ruling", SHAPE, "                self.ruling_at(phase - half, v),\n                self.ruling_at(phase + half, v),\n            ];\n        }\n        let (sin, cos)", "                self.ruling_at(phase + half, v),\n            ];\n        }\n        let (sin, cos)"),
    ("a hyperbola's arm on one side", SHAPE, "out.push(curve(-far, far));", "out.push(curve(0.0, far));"),
    ("a ring cut through its axis in one circle", SHAPE, "                    self.circle(-side * major, -e, self.frame.z, minor),\n", ""),
    # Planes.
    ("what lies beyond a plane is drawn", SCENE, "if !self.kept(p) {", "if false {"),
    ("what lies beyond a plane hides", DRAW, "if self.sides.iter().any(out) {", "if false {"),
    ("long within the tolerance of a plane still kept", DRAW, "s.beyond(q) > s.beyond(p).max(self.grain)", "s.beyond(q) > self.tolerance"),
    ("caps hide nothing", DRAW, "if self.under_cap(line, p, toward)? {", "if false {"),
    ("a contour hidden by the edge of its own cap", DRAW, "Place::On if !leaves => return Ok(true),", "Place::On => return Ok(true),"),
    ("an open body gets a cap", DRAW, "if !body.solid {", "if false {"),
    ("the far depth cuts as the near one", LENS, "add(f.origin + f.z * far, -f.z, None);", "add(f.origin + f.z * far, f.z, None);"),
    ("the region's border shows cuts", LENS, "add(f.origin + axis * hi, axis, None);", "add(f.origin + axis * hi, axis, Some(CutBy::Near));"),
    ("a face beyond the region's border has no image", SCENE, "ImageBox::ALL\n", "ImageBox::EMPTY\n"),
    ("caps meet in no edge", SCENE, "scene.add_cap_edges()?;", ""),
    ("a cap edge outside the body", SCENE, "Ok(self.kept(p) && self.place(p, body, self.tolerance)? == Place::Inside)", "Ok(self.kept(p))"),
    ("a cut along an edge drawn twice", SCENE, "line.spans.iter().all(|s| beyond(s) <= self.tolerance)", "false"),
    ("an eye without a near depth", LENS, "if perspective && view.near.is_none_or(|near| near > -8.0 * tolerance) {", "if false {"),
    # Crossings.
    ("crossings drawn unasked", SCENE, "if options.crossings {", "if true {"),
    ("a crossing drawn beyond a plane", SCENE, "for (from, to) in self.kept_parts(&track)? {", "for (from, to) in [(track.from, track.to)] {"),
    ("a crossing hidden by the second face it is on", SCENE, "let faces: Vec<usize> = faces.into_iter().flatten().collect();", "let faces: Vec<usize> = faces.into_iter().flatten().take(1).collect();"),
    # The seam of a face's domain.
    ("a wall has a gap at its seam", DOMAIN, "if hi - lo < period - slack || off.abs() > slack {", "if true || hi - lo < period - slack || off.abs() > slack {", ["-p", "axiolid-brep-boolean", "--test", "face_domain"]),
    # What is drawn.
    ("contours outside the face", SCENE, "if held == Some(false) {", "if false {"),
    ("a contour along an edge drawn twice", SCENE, "if self.passes(&self.lines[line], p)? {", "if false && self.passes(&self.lines[line], p)? {"),
    ("a smooth edge on the contour is no outline", SCENE, "line.kind = if along && kind == PieceKind::Smooth {", "line.kind = if false {"),
    ("every edge of two faces is smooth", SCENE, "if turn > options.smooth_angle {", "if false {"),
    ("point edges drawn", SCENE, "<= self.tolerance;\n            self.lines.push", "<= -1.0;\n            self.lines.push"),
    ("smooth edges always drawn", DRAW, "(line.kind == PieceKind::Smooth && !options.smooth)", "false"),
    ("the step limit ignored", TRACK, ".checked_sub(1)", ".checked_sub(0)"),
    ("two bodies of one id", DRAW, "if !unique(bodies) {", "if false {"),
    ("a mirrored view", DRAW, "        x.cross(y).dot(z) - 1.0,\n", ""),
]

probe_lib.main([m if len(m) == 5 else (*m, TESTS) for m in MUTANTS], timeout=600, reject_uncompiled=True, baseline=True)
