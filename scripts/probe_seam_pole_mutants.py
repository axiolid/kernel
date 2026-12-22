"""Mutation probe for the seam planner's reading of a pole or apex (#379).

A loop that reaches a pole or apex jumps in u there, and the jump is not a
turn round the surface. Each mutant weakens one decision of
`crates/algorithms/construction/brep-boolean/src/seams.rs` (the joint rule,
the closing rule, the pole test, the whole-period snap) and must turn a test
of `poles.rs`, `quadrics.rs` or `seamless.rs` red. A build error counts as
killed.
"""
import probe_lib

S = "crates/algorithms/construction/brep-boolean/src/seams.rs"
X = "crates/algorithms/construction/brep-boolean/src/section.rs"
GRAZE = ["-p", "axiolid-brep-boolean", "--test", "poles", "cone"]
TESTS = [
    "-p", "axiolid-brep-boolean",
    "--test", "poles", "--test", "quadrics", "--test", "seamless",
]

MUTANTS = [
    ("joint pole not recognised", S,
     "        let u = if at_pole(surface, end) {\n            0.0",
     "        let u = if false {\n            0.0"),
    ("closing pole not recognised", S,
     "    let u = if at_pole(surface, last) {\n        0.0",
     "    let u = if false {\n        0.0"),
    ("pole test too loose", S,
     "su.length() <= 1e-9 * (1.0 + sv.length())",
     "su.length() <= 1e9 * (1.0 + sv.length())"),
    ("u snap dropped everywhere", S,
     "            (x / TAU).round() * TAU",
     "            0.0 * (x / TAU).round() * TAU"),
    # The other nappe of a cone (#472).
    ("a point past the apex is looked up on the face", X,
     "        if past_apex(surface, point) {\n", "        if false && past_apex(surface, point) {\n", GRAZE),
    ("a point before the apex is past it", X,
     "    cone.radius + height * slope < -64.0", "    cone.radius + height * slope > -64.0", GRAZE),
    ("every branch of a cone's section is on the far nappe", X,
     "            .is_ok_and(|point| past_apex(cone, point))\n", "            .is_ok()\n", GRAZE),
]

probe_lib.main(MUTANTS, tests=TESTS, timeout=1200)
