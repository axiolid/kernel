"""Mutation probe for centre-line rings and where sections lie (#541, #543).

Each mutant turns the ring inside out, reads an open path as a closed one or moves a section off the
origin its documentation states, and must turn a test red.
"""
import probe_lib

D = "crates/algorithms/construction/construct/src/"
L, P, S = D + "center_line.rs", D + "profile.rs", D + "section_lower.rs"
RINGS = ["-p", "axiolid-construct", "--test", "extrude_contour", "--lib"]
SOLID = ["-p", "axiolid-mesh-compile", "--test", "centre_line_extrusion"]
SECTIONS = ["-p", "axiolid-construct", "--test", "section_extrude"]

MUTANTS = [
    ("the ring walked clockwise", L, "    let mut outer = right;\n    outer.extend(left.into_iter().rev());", "    let mut outer = left;\n    outer.extend(right.into_iter().rev());", SOLID),
    ("a path back to its start taken as open", L, "    if (path[0] - path[path.len() - 1]).length() <= tolerance.linear() {", "    if (path[0] - path[path.len() - 1]).length() < 0.0 {", RINGS),
    ("an open path's end merged into its start", P, "    while closed\n        && out.len() > 1", "    while out.len() > 1", RINGS),
    ("an open path held to three points", P, '("path", 2)', '("path", 3)', SOLID),
    ("a Z as wide as its flanges say for a U", S, "        sharp(hw + flange_width, -hd),", "        sharp(flange_width, -hd),", SECTIONS),
    ("a trapezium about the middle of its bottom", S, "        sharp(0.0, 0.0),\n        sharp(bottom_x, 0.0),", "        sharp(-bottom_x / 2.0, 0.0),\n        sharp(bottom_x / 2.0, 0.0),", SECTIONS),
]

probe_lib.main(MUTANTS, timeout=600, reject_uncompiled=True, baseline=True)
