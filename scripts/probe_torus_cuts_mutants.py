"""Mutation probe for tori cut square to their axis and along it (#560).

Each mutant reads such planes wrongly or not at all, and must turn a test red.
"""
import probe_lib

S = "crates/algorithms/construction/brep-boolean/src/support.rs"
TESTS = ["-p", "axiolid-brep-boolean", "--test", "torus_cuts"]

MUTANTS = [
    ("square planes not read", S, "if normal.cross(axis).length() * reach <= residue {", "if normal.cross(axis).length() * reach < 0.0 * residue {", TESTS),
    ("circles always at the middle", S, "let centre = t.frame.origin + axis * up;", "let centre = t.frame.origin + axis * 0.0 * up;", TESTS),
    ("planes facing down on the other side", S, "off * normal.dot(axis).signum()", "off", TESTS),
    ("one circle twice", S, "ring(t.major_radius - half)", "ring(t.major_radius + half)", TESTS),
    ("tubes about the centre", S, "t.frame.origin + out * t.major_radius", "t.frame.origin + out * t.minor_radius", TESTS),
    ("planes beside the axis read as along it", S, "&& off.abs() <= residue {", "&& off.abs() >= 0.0 {", ["-p", "axiolid-brep-boolean"]),
]

probe_lib.main(MUTANTS, timeout=900, reject_uncompiled=True, baseline=True)
