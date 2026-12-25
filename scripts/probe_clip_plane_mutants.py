"""Mutation probe for hidden lines cut by a plane lying any way (#476).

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
    ("edges not cut", O, "    if let Some(clip) = scene.clip {\n", "    if let Some(clip) = scene.clip.filter(|_| false) {\n", TESTS),
    ("removed faces hide", O, "neg: clockwise != scene.perspective,\n    };", "neg: clockwise == scene.perspective,\n    };", TESTS),
    ("removed parts of walls seen edge-on hide", O, "let both = solver.intersect(&in_front, &reaches_clip)?;", "let both = in_front;", TESTS),
    ("caps hide nothing", O, "scene.facing_clip().filter(|_| !fully_hidden)", "scene.facing_clip().filter(|_| fully_hidden)", TESTS),
    ("the near cap where the plane took it", C, "limits.push(scene.constraint(Kind::ClipNear { plane, near, neg }, false));\n    }\n    let plane = CapPlane {\n        caps: scene.caps,", "}\n    let plane = CapPlane {\n        caps: scene.caps,", TESTS),
    ("the plane's cap beyond the near depth", C, "        let neg = true;", "        let neg = false;", TESTS),
    ("parity on the wrong side", C, "        let neg = !clockwise;\n        Kind::ClipAt", "        let neg = clockwise;\n        Kind::ClipAt", TESTS),
    ("facing read off the other sign, parallel", V, "== Some(Sign::Positive)", "== Some(Sign::Negative)", TESTS),
    ("facing read off the wrong term, perspective", V, "self.exact[3].value().sign() == Some(Sign::Negative)", "self.exact[2].value().sign() == Some(Sign::Positive)", TESTS),
    ("the frame taken for orthonormal", V, "whole.mul(&dot(&normal, &from_eye))", "dot(&normal, &from_eye).add(&dot(&normal, &from_eye))", TESTS),
    ("segments kept by their start", R, "scaled(len2.mul(&start)).add(&along.mul(&end.sub(&start)))", "scaled(len2.mul(&start)).add(&along.mul(&start.sub(&start)))", TESTS),
    ("outlines left out", P, "cuts.outlines(&clip.caps, kind, source, &mut spent, options, &mut found)?;", "cuts.outlines(&[], kind, source, &mut spent, options, &mut found)?;", TESTS),
    ("edges of two caps left out", P, "                found.extend(edges);\n", "                drop(edges);\n", TESTS),
    ("a corner on the clip plane goes with its edge", K, "let kept = ordering(here.sign())? == Ordering::Greater;", "let kept = ordering(here.sign())?.then(ordering(cp.sign())?) == Ordering::Greater;", TESTS),
    ("an outline on the shared edge is drawn twice", K, "if a.in_line(first, last)? && b.in_line(first, last)? {", "if false && b.in_line(first, last)? {", TESTS),
    ("faces: removed triangles seen", L, "            kept = both(kept, not(signs, wrong));", "            let _ = (signs, wrong);", FACES),
    ("faces: the near cap where the plane took it", L, "            asked = both(asked, not(signs, wrong));", "            let _ = (signs, wrong);", FACES),
    ("faces: the plane's cap beyond the near depth", L, "asked = both(asked, signs.map(|sign| sign == Ordering::Greater));", "let _ = signs;", FACES),
    ("faces: two caps in one plane", L, "asked = both(asked, signs.map(|sign| sign == Ordering::Greater));", "asked = both(asked, not(signs, Ordering::Less));", FACES),
    ("faces: the plane's cap beyond the far depth", L, "            let signs = signs_at(beside, &plane.above(far), &mut work.escalations)?;\n            asked = both(asked, not(signs, Ordering::Less));", "            let _ = far;", FACES),
    ("faces: no outline of the plane's caps", G, "faces.clip.filter(|_| covers || self.clip[t])", "faces.clip.filter(|_| covers)", FACES),
    ("faces: triangles not cut", G, "faces.clip.filter(|_| covers || self.clip[t])", "faces.clip.filter(|_| self.clip[t])", FACES),
    ("faces: caps do not end at the near depth", G, "        faces.near.map(|near| (faces.caps, Kind::BelowNear(near))),", "        None,", FACES),
    ("faces: caps do not end at the far depth", G, "        faces.far.map(|far| (&clip.caps[..], Kind::AboveFar(far))),", "        None,", FACES),
    ("faces: a plane seen edge-on left out", F, "                None => faces.crop.push(Form::of_clip(row, faces.perspective)),", "                None => {}", FACES),
    ("faces: the plane's other sense", N, "sign => sign == Sign::Negative,", "sign => sign == Sign::Positive,", FACES),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
