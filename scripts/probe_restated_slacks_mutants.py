"""Mutation probe for slacks and the rounding floor in lengths (#461, #457).

`axiolid-brep-boolean` reads two parameters as one point no further along the
curve than the tolerance or the floor (`slack_at`), narrows the floor to the
tolerance down to 64 units in the last place, looks for a hole's region from as
near as rounding allows, and `axiolid-measure` knows a straight-edged plane to
its points' rounding. Each mutant puts one of the old, wider readings back, or
goes below what the coordinates hold, and must turn a test red.

Not listed, as no fixture tells them apart (the old and the new reading give one
result on each; the new one is there so that no chart's origin decides):
- the slack at a traced section's ends, which starts its chart at zero;
- the gap between a loop's consecutive uses on a far plane: its uses are
  either one vertex or refused by the weld.
"""
import probe_lib

B = "crates/algorithms/construction/brep-boolean/src/"
S, P, R, L = B + "section.rs", B + "split.rs", B + "report.rs", B + "lib.rs"
D = "crates/algorithms/query/measure/src/exact_domain.rs"
SLAB = ["-p", "axiolid-mesh-compile", "--release", "--test", "flush_through_cut", "the_exact_compiler_cuts"]
FAR = ["-p", "axiolid-brep-boolean", "--release", "--test", "far_origin", "--test", "tangent_contact", "--test", "cone_apex",
       "--test", "curved_wall_openings"]
LIB = ["-p", "axiolid-brep-boolean", "--release", "--lib"]
ALL = [LIB, FAR, SLAB]

MUTANTS = [
    ("a slack as long as its parameter makes it", S,
     "        relative.min(reach / along).max(ulps)\n", "        relative.max(ulps)\n", ALL),
    ("a slack below the parameter's own rounding", S,
     "        relative.min(reach / along).max(ulps)\n", "        relative.min(1e-6 * reach / along)\n", ALL),
    ("a stretch half the tolerance past an edge is on it", S,
     "slack.min(0.25 * slack_at(curve, t, Scalar::MAX, tolerance))", "slack.min(slack_at(curve, t, Scalar::MAX, tolerance))", ALL),
    ("an edge split with its parameter's share", P,
     "crate::section::slack_at(&piece.curve, t, slack, tolerance)", "(slack, t, tolerance).0", ALL),
    ("a window end kept apart from a cut by the tolerance alone", S,
     "    let near = |c: Scalar, f: Scalar| (c - f).abs() <= share(c, f);", "    let near = |c: Scalar, f: Scalar| (c - f).abs() <= share(c, f).min(1e-6);", ALL),
    ("a hole's region looked for from afar only", P,
     "[1e-12, 1e-9, 1e-6]", "[1e-6; 3]", ALL),
    ("the floor wider than the tolerance", R,
     "        room.min(tolerance.linear()).max(needed)\n", "        room.max(needed)\n", ALL),
    ("the floor below what the coordinates hold", R,
     "        room.min(tolerance.linear()).max(needed)\n", "        room.min(tolerance.linear())\n", ALL),
    ("a retry keeps the first cut's floor", R,
     "                s.rounding = floor(s.extent, tolerance);\n                s.report = BooleanReport::default();\n                s.exceeded = false;\n                s.ends_within_tolerance = true;\n                s.merged_an_end = false;\n                s.finer = true;",
     "                s.report = BooleanReport::default();\n                s.exceeded = false;\n                s.ends_within_tolerance = true;\n                s.merged_an_end = false;\n                s.finer = true;", ALL),
    ("the report names the unnarrowed floor", R,
     "                        rounding: s.rounding,\n", "                        rounding: ROUNDING * s.extent,\n", ALL),
    ("no finer cut below the room for rounding", L,
     "            && finer.linear() > report::least_rounding()\n", "            && finer.linear() > report::rounding()\n", ALL),
    ("a straight-edged plane known no better than a curved face", D,
     "self.straight.unwrap_or(1e-9 * (1.0 + extent))", "self.straight.map_or(1e-9, |_| 1e-9) * (1.0 + extent)", ALL),
]

probe_lib.main(MUTANTS, timeout=1800, reject_uncompiled=True, baseline=True)
