"""Mutation probe for straight skeletons and sharp-cornered offsets (#134, ledger rows F2 and F3).

Each mutant misses an event, joins the outline wrongly or takes what is no polygon, and must turn a test
red.
"""
import probe_lib

K = "crates/algorithms/planar/overlay/src/skeleton.rs"
TESTS = ["-p", "axiolid-overlay", "--test", "skeleton"]

MUTANTS = [
    ("edges that vanish not seen", K, "if shrinks > 1e-14 {", "if shrinks > 1e14 {", TESTS),
    ("hollow corners meet nothing", K, "one.perp_dot(two) < -1e-12", "one.perp_dot(two) < -1e12", TESTS),
    ("edges met from behind", K, "gap < -self.near", "gap < -1e9 * self.near", TESTS),
    ("edges not divided where touched", K, "touched[c] = true;", "touched[c] = false;", TESTS),
    ("edges on each other left", K, "position(|q| q.ends == [b, a])", "position(|q| q.ends == [b, b])", TESTS),
    ("rings joined across a touch", K, "let angle = -back.angle_to(way);", "let angle = back.angle_to(way);", TESTS),
    ("corners too slow", K, "(-1.0 / turn)", "(-0.9 / turn)", TESTS),
    ("the offset not turned back outwards", K, "rings.iter_mut().for_each(|r| r.reverse());", "let _ = &mut rings;", TESTS),
    ("crossing edges taken", K, "distance(p, q, r, s) <= self.near", "distance(p, q, r, s) < -self.near", TESTS),
    ("holes elsewhere taken", K, "if !within(outer) || other {", "if other {", TESTS),
    ("holes in holes taken", K, "if !within(outer) || other {", "if !within(outer) {", TESTS),
]

probe_lib.main(MUTANTS, timeout=200, reject_uncompiled=True, baseline=True)
