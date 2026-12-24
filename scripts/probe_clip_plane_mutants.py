"""Mutation probe for hidden lines cut by a plane lying any way (#476).

Each mutant forgets the plane for one question, or asks it on the wrong side, and must turn a test red.

Not probed: on which side a corner on the near plane counts for the edge two caps share. A face in the near plane
that the clip plane cuts has that very line as its outline, which is taken out, so both ways draw the same.
"""
import probe_lib

R = "crates/algorithms/discrete/hidden-lines/src/recipe.rs"
O = "crates/algorithms/discrete/hidden-lines/src/occlusion.rs"
C = "crates/algorithms/discrete/hidden-lines/src/caps.rs"
V = "crates/algorithms/discrete/hidden-lines/src/view.rs"
P = "crates/algorithms/discrete/hidden-lines/src/provider.rs"
K = "crates/algorithms/discrete/hidden-lines/src/cuts.rs"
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
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
