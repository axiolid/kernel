"""Mutation probe for straight skeletons and sharp-cornered offsets (#134, #572, ledger rows F2 and F3).

Each mutant misses an event, joins the outline wrongly or takes what is no polygon, and must turn a test
red.
"""
import probe_lib

K = "crates/algorithms/planar/overlay/src/skeleton.rs"
TESTS = ["-p", "axiolid-overlay", "--test", "skeleton"]
WEIGHTED = ["-p", "axiolid-overlay", "--test", "weighted_skeleton"]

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
    ("corners as if both edges moved alike", K, "(two.inward * one.speed - one.inward * two.speed)", "(two.inward * two.speed - one.inward * one.speed)", WEIGHTED),
    ("where a slow edge is met taken for a fast one's", K, "- line.speed * self.time;", "- self.time;", WEIGHTED),
    ("how fast a slow edge is met", K, "let closes = line.speed - line.inward.dot(speed);", "let closes = 1.0 - line.inward.dot(speed);", WEIGHTED),
    ("unlike neighbours on one line go as the first", K, "} else if (one.speed - two.speed).abs() <= 1e-12 {", "} else if true {", WEIGHTED),
    ("the time not turned back", K, "skeleton.nodes.iter_mut().for_each(|n| n.1 /= fastest);", "", WEIGHTED),
    ("a face with a hole taken for undecided", K, "return Err(SkeletonError::Divided { edge });", "return Err(SkeletonError::Undecided);", WEIGHTED),
    ("an open rest taken for undecided", K, "return Err(self.left_open().unwrap_or(SkeletonError::Undecided));", "return Err(SkeletonError::Undecided);", WEIGHTED),
    ("speeds below zero taken", K, "!(s.is_finite() && *s >= 0.0)", "!s.is_finite()", WEIGHTED),
    ("surplus speeds taken", K, "bad.or((speeds.len() != count)", "bad.or((speeds.len() < count)", WEIGHTED),
    ("no speed at all taken", K, "if fastest == 0.0 {", "if false {", WEIGHTED),
]

probe_lib.main(MUTANTS, timeout=200, reject_uncompiled=True, baseline=True)
