"""Mutation probe for hidden lines cut by planes lying any way (#476), one or several (#566).

Each mutant forgets the plane for one question, or asks it on the wrong side, and must turn a test red.

Not probed: on which side a corner on the near plane counts for the edge two caps share. A face in the near plane
that the clip plane cuts has that very line as its outline, which is taken out, so both ways draw the same. Nor that
visible faces skip the caps of a plane seen from its kept side: the rest of the solid is in front of them.
"""
import probe_lib

R = "crates/algorithms/discrete/hidden-lines/src/recipe.rs"
O = "crates/algorithms/discrete/hidden-lines/src/occlusion.rs"
C = "crates/algorithms/discrete/hidden-lines/src/caps.rs"
V = "crates/algorithms/discrete/hidden-lines/src/view.rs"
P = "crates/algorithms/discrete/hidden-lines/src/provider.rs"
K = "crates/algorithms/discrete/hidden-lines/src/cuts.rs"
L = "crates/algorithms/discrete/hidden-lines/src/faces/label.rs"
G = "crates/algorithms/discrete/hidden-lines/src/faces/segments.rs"
N = "crates/algorithms/discrete/hidden-lines/src/faces/side.rs"
F = "crates/algorithms/discrete/hidden-lines/src/faces.rs"
FACES = ["-p", "axiolid-hidden-lines", "--test", "faces_clip_plane"]
TESTS = ["-p", "axiolid-hidden-lines", "--test", "clip_plane"]

MUTANTS = [
    ("edges not cut", O, "    for clip in scene.clips {\n        out.push", "    for clip in &scene.clips[..0] {\n        out.push", TESTS),
    ("removed faces hide", O, "neg: clockwise != scene.perspective,\n        };\n        kept", "neg: clockwise == scene.perspective,\n        };\n        kept", TESTS),
    ("removed parts of walls seen edge-on hide", O, "let both = solver.intersect(&in_front, &reaches)?;", "drop(reaches);\n        let both = in_front;", TESTS),
    ("caps hide nothing", O, "scene.facing_clips().filter(|_| !fully_hidden)", "scene.facing_clips().filter(|_| fully_hidden)", TESTS),
    ("the near cap where the plane took it", C, "limits.push(scene.constraint(Kind::ClipNear { plane, near, neg }, false));\n    }\n    let plane = CapPlane {\n        caps: scene.caps,", "}\n    let plane = CapPlane {\n        caps: scene.caps,", TESTS),
    ("the plane's cap beyond the near depth", C, "        let neg = true;", "        let neg = false;", TESTS),
    ("parity on the wrong side", C, "        let neg = !clockwise;\n        Kind::ClipAt", "        let neg = clockwise;\n        Kind::ClipAt", TESTS),
    ("facing read off the other sign, parallel", V, "self.exact[2].value().sign() == Some(Sign::Positive)", "self.exact[2].value().sign() == Some(Sign::Negative)", TESTS),
    ("facing read off the wrong term, perspective", V, "self.exact[3].value().sign() == Some(Sign::Negative)", "self.exact[2].value().sign() == Some(Sign::Positive)", TESTS),
    ("the frame taken for orthonormal", V, "whole.mul(&dot(&normal, &from_eye))", "dot(&normal, &from_eye).add(&dot(&normal, &from_eye))", TESTS),
    ("segments kept by their start", R, "scaled(len2.mul(&start)).add(&along.mul(&end.sub(&start)))", "scaled(len2.mul(&start)).add(&along.mul(&start.sub(&start)))", TESTS),
    ("outlines left out", P, "cuts.outlines(&clip.caps, kind, source, &mut spent, options, &mut found)?;", "cuts.outlines(&[], kind, source, &mut spent, options, &mut found)?;", TESTS),
    ("edges of two caps left out", P, "        found.extend(edges);\n", "        drop(edges);\n", TESTS),
    ("a corner on the clip plane goes with its edge", K, "let kept = ordering(here.sign())? == Ordering::Greater;", "let kept = ordering(here.sign())?.then(ordering(cp.sign())?) == Ordering::Greater;", TESTS),
    ("an outline on the shared edge is drawn twice", K, "if a.in_line(first, last)? && b.in_line(first, last)? {", "if false && b.in_line(first, last)? {", TESTS),
    ("faces: removed triangles seen", L, "            kept = both(kept, not(signs, wrong));", "            let _ = (signs, wrong);", FACES),
    ("faces: the near cap where the plane took it", L, "        for (_, clip, wrong) in clips() {\n            let signs = signs_at(beside, &clip.below(near)", "        for (_, clip, wrong) in clips().take(0) {\n            let signs = signs_at(beside, &clip.below(near)", FACES),
    ("faces: the plane's cap beyond the near depth", L, "asked = both(asked, signs.map(|sign| sign == Ordering::Greater));", "let _ = signs;", FACES),
    ("faces: two caps in one plane", L, "asked = both(asked, signs.map(|sign| sign == Ordering::Greater));", "asked = both(asked, not(signs, Ordering::Less));", FACES),
    ("faces: the plane's cap beyond the far depth", L, "            let signs = signs_at(beside, &plane.above(far), &mut work.escalations)?;\n            asked = both(asked, not(signs, Ordering::Less));", "            let _ = far;", FACES),
    ("faces: no outline of the plane's caps", G, "clips.filter(move |(_, cut)| covers || cut[t])", "clips.filter(move |(_, cut)| covers || (cut[t] && false))", FACES),
    ("faces: triangles not cut", G, "clips.filter(move |(_, cut)| covers || cut[t])", "clips.filter(move |(_, cut)| (covers && false) || cut[t])", FACES),
    ("faces: caps do not end at the near depth", G, "near.into_iter().chain(far)", "near.into_iter().filter(|_| false).chain(far)", FACES),
    ("faces: caps do not end at the far depth", G, ".chain(far)", ".chain(far.filter(|_| false))", FACES),
    ("faces: a plane seen edge-on left out", F, "                faces.crop.push(Form::of_clip(row, faces.perspective));\n", "", FACES),
    ("faces: the plane's other sense", N, "sign => sign == Sign::Negative,", "sign => sign == Sign::Positive,", FACES),
    # Several planes.
    ("the caps of a plane where another took them", C, "        limits.push(scene.constraint(Kind::ClipOn { plane, other }, false));\n", "        let _ = other;\n", TESTS),
    ("another plane's side at a cap, parallel", R, "rest(&m, e).mul(&n[2]).sub(&m[2]", "rest(&m, e).mul(&n[2]).add(&m[2]", TESTS),
    ("another plane's side at a cap, perspective", R, "d.mul(&dot3(&m, &p)).sub(&e.mul(&dot3(&n, &p)))", "e.mul(&dot3(&n, &p)).sub(&d.mul(&dot3(&m, &p)))", TESTS),
    ("a triangle kept by the first plane alone", O, "    for clip in scene.facing_clips() {\n        let Some(span) = kept else { break };", "    for clip in scene.facing_clips().take(1) {\n        let Some(span) = kept else { break };", TESTS),
    ("a wall seen edge-on cut by the first plane alone", O, "for (plane, reaches) in reaches_clips {", "for (plane, reaches) in reaches_clips.into_iter().take(1) {", TESTS),
    ("edges shared with the first plane alone", P, "for (i, &(first, caps)) in planes.iter().enumerate() {", "for (i, &(first, caps)) in planes.iter().enumerate().take(1) {", TESTS),
    ("the same plane twice", V, "        along && (0..3)", "        false && along && (0..3)", TESTS),
    ("planes with opposite sides taken for one", V, "a[k].mul(b[k]).sign() == Some(Sign::Positive)", "a[k].mul(b[k]).sign() != Some(Sign::Zero)", TESTS),
    ("caps named by the planes that are left", "crates/algorithms/discrete/hidden-lines/src/prepare.rs", "            index,\n", "            index: clips.len() as u32,\n", TESTS),
    ("faces: the cap of a plane where another took it", L, "for (_, other, wrong) in clips().filter(|(other, ..)| *other != which) {", "for (_, other, wrong) in clips().filter(|(other, ..)| *other != which && false) {", FACES),
    ("faces: the near cap cut by the first plane alone", L, "        for (_, clip, wrong) in clips() {\n            let signs = signs_at(beside, &clip.below(near)", "        for (_, clip, wrong) in clips().take(1) {\n            let signs = signs_at(beside, &clip.below(near)", FACES),
    ("faces: caps of two planes do not end on each other", G, ".chain(far).chain(earlier)", ".chain(far).chain(earlier.take(0))", FACES),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
