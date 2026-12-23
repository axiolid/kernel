"""Mutation probe for the convex hull in space (#76, #158).

Each mutant winds a first face wrongly or keeps a face a point is outside of, and must turn a test
red.
"""
import probe_lib

H = "crates/algorithms/construction/construct/src/hull.rs"
TESTS = ["-p", "axiolid-construct", "--test", "convex_hull"]

MUTANTS = [
    ("first faces left as they are", H, "        Some(Sign::Negative) => [face[0], face[2], face[1]],", "        None => [face[0], face[2], face[1]],", TESTS),
    ("faces level with the point kept", H, "        if side == Some(Sign::Positive) {", "        if side != Some(Sign::Negative) {", TESTS),
    ("points on the hull taken in", H, "    if !sides.contains(&Some(Sign::Negative)) {", "    if sides.iter().all(|s| *s == Some(Sign::Positive)) {", TESTS),
    ("the hole's inner edges covered", H, "            if usage[&(u.min(v), u.max(v))] == 1 {", "            if usage[&(u.min(v), u.max(v))] >= 1 {", TESTS),
    ("in line seen from one side", H, "    (0..3).all(|axis| {", "    (0..1).all(|axis| {", TESTS),
]

probe_lib.main(MUTANTS, timeout=600, reject_uncompiled=True, baseline=True)
