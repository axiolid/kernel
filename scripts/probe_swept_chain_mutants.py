"""Mutation probe for exact swept disks along smooth chains (#122, ledger row C5).

Each mutant lays a wall or its edges elsewhere, or takes a chain that has no smooth wall, and must turn a
test red.
"""
import probe_lib

S = "crates/algorithms/construction/construct/src/swept_disk_chain.rs"
E = "crates/execution/compile/src/exact.rs"
TESTS = ["-p", "axiolid-construct", "--test", "swept_disk_chain"]
COMPILED = ["-p", "axiolid-mesh-compile", "--test", "exact_swept_chain"]

MUTANTS = [
    ("the carried direction not carried", S, "let aside = before.map_or(axis, |b| b.aside);", "let aside = before.map_or(axis, |_| axis);", TESTS),
    ("bends to the right taken to the left", S, "(axis * angle.signum()).normalize()", "axis.normalize()", TESTS),
    ("tori wound the other way", S, "Point2::new(way, bend.round - angle)", "Point2::new(way, bend.round + angle)", TESTS),
    ("side edges on the wrong circle", S, "radius: bend.radius + radius * cos,", "radius: bend.radius - radius * cos,", TESTS),
    ("bores facing in", S, "let outward = wall == radius;", "let outward = wall > 0.0;", TESTS),
    ("caps facing in", S, "let facing = if start {", "let facing = if !start {", TESTS),
    ("corners taken", S, "    if off > tolerance.linear() {\n        return Err(unsupported(\"exact swept disk along a chain with a corner\"));", "    if off > 1e9 * tolerance.linear() {\n        return Err(unsupported(\"exact swept disk along a chain with a corner\"));", TESTS),
    ("turns at joints not told", S, "self.centre.distance(other.centre) + radius * turn", "self.centre.distance(other.centre) + 0.0 * radius * turn", TESTS),
    ("loops that turn the disk taken", S, "        if off > tolerance.linear() {\n            return Err(unsupported(\n", "        if off > 1e9 * tolerance.linear() {\n            return Err(unsupported(\n", TESTS),
    ("disks over the axis taken", S, "if radius >= bend - tolerance.linear() {", "if radius >= 1e9 * bend {", TESTS),
    ("fillets forgotten", E, "let pieces = match *fillet_radius {", "let pieces = match fillet_radius.filter(|_| false) {", COMPILED),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
