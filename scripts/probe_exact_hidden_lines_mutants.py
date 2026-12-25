"""Mutation probe for hidden lines of exact B-reps (#475, ADR 0123).

Each mutant misplaces a contour, overlooks a place where the visibility changes, or decides a stretch wrongly, and must
turn a test red.
"""
import probe_lib

R = "crates/algorithms/query/exact-hidden-lines/src/"
SHAPE, CONTOUR, TRACK, SCENE, DRAW = (R + f + ".rs" for f in ("shape", "contour", "track", "scene", "draw"))
TESTS = ["-p", "axiolid-exact-hidden-lines"]

MUTANTS = [
    # Contours.
    ("the oval's contour where its radius is square to the view", SHAPE, "let u = (-q.x * b).atan2(q.y * a);", "let u = (-q.x).atan2(q.y);"),
    ("a cone's contour as if it were a cylinder", SHAPE, "(lean / across).acos()", "FRAC_PI_2"),
    ("a cone seen from inside its mirror cone has rulings", SHAPE, "if lean.abs() >= across {", "if false {"),
    ("a ring from the side without its sections", SHAPE, "                    circle(centre, e, f.z, minor),\n", ""),
    ("the contour chord bound without the tube's turning", CONTOUR, "let bend = self.major + self.minor * (1.0 + 2.0 * first + first * first + second);", "let bend = self.major + self.minor;"),
    # Rays.
    ("two crossings joined by their middle", SHAPE, "[0.25, 0.5, 0.75]", "[0.5]"),
    ("a touch is no hit", SHAPE, "if near(s) && !hits", "if false && !hits"),
    ("a face hides beyond its boundary", DRAW, "if held != Some(false) {", "if true || held.is_some() {"),
    ("a face hides nothing", DRAW, "if hit.to <= self.tolerance {", "if true || hit.to <= self.tolerance {"),
    ("the point's own place hides it", DRAW, "                hits.retain(|h| !itself(middle(h.from, h.to)));\n", ""),
    ("an edge drops every hit within the tolerance", DRAW, "if own && !line.along {", "if false {"),
    ("a contour is its surface's to the tolerance", DRAW, "let slack = if own && edge {", "let slack = if own || edge {"),
    ("a face seen edge-on hides nothing", DRAW, "&& self.covers(other, image)?", "&& false"),
    ("any edge hides a contour it touches", DRAW, "&& line.faces.iter().any(edge_on)", "&& !line.faces.is_empty()"),
    # Where it changes.
    ("crossings of images overlooked", TRACK, "        out.extend(crossings);\n", "        let _ = crossings;\n"),
    ("crossings left at their chords", TRACK, "Ok(if better { t } else { t0 })", "Ok(if better && t < Scalar::NEG_INFINITY { t } else { t0 })"),
    ("cusps overlooked", SCENE, "let events = self.cusps(&track)?;", "let events = Vec::new();"),
    ("an edge's crossings with its contour overlooked", SCENE, "events.extend(roots(", "drop(roots("),
    ("lines through other bodies overlooked", DRAW, "out.extend(roots(&off, (track.from, track.to), samples, self.grain)?);", "roots(&off, (track.from, track.to), samples, self.grain)?;"),
    ("changes between samples not located", SCENE, "if was != answer {", "if was != answer && t < Scalar::NEG_INFINITY {"),
    ("short stretches stay", DRAW, "while parts.len() > 1 {", "while false {"),
    # What is drawn.
    ("contours outside the face", SCENE, "if held == Some(false) {", "if false {"),
    ("a contour along an edge drawn twice", SCENE, "if self.passes(line, p)? {", "if false && self.passes(line, p)? {"),
    ("a smooth edge on the contour is no outline", SCENE, "line.kind = if along && kind == PieceKind::Smooth {", "line.kind = if false {"),
    ("every edge of two faces is smooth", SCENE, "if turn > options.smooth_angle {", "if false {"),
    ("point edges drawn", SCENE, "<= self.tolerance;\n            line.image", "<= -1.0;\n            line.image"),
    ("smooth edges always drawn", DRAW, "(line.kind == PieceKind::Smooth && !options.smooth)", "false"),
    ("the step limit ignored", TRACK, ".checked_sub(1)", ".checked_sub(0)"),
    ("two bodies of one id", DRAW, "if !unique(bodies) {", "if false {"),
    ("a mirrored view", DRAW, "        x.cross(y).dot(z) - 1.0,\n", ""),
]

probe_lib.main([(*m, TESTS) for m in MUTANTS], timeout=600, reject_uncompiled=True, baseline=True)
