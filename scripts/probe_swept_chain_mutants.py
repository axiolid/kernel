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
    ("the carried direction not carried", S, "let aside = before.map_or(axis, |b| b.carried(along));", "let aside = before.map_or(axis, |_| axis);", TESTS),
    ("the direction not turned at corners", S, "self.aside - both * (self.aside.dot(next) / whole)", "self.aside - 0.0 * both * (self.aside.dot(next) / whole)", TESTS),
    ("bends to the right taken to the left", S, "(axis * angle.signum()).normalize()", "axis.normalize()", TESTS),
    ("tori wound the other way", S, "Point2::new(way, bend.round - angle)", "Point2::new(way, bend.round + angle)", TESTS),
    ("side edges on the wrong circle", S, "radius: bend.radius + radius * cos,", "radius: bend.radius - radius * cos,", TESTS),
    ("bores facing in", S, "let outward = wall == radius;", "let outward = wall > 0.0;", TESTS),
    ("caps facing in", S, "let facing = if start {", "let facing = if !start {", TESTS),
    ("corners taken for smooth", S, "    if off <= tolerance.linear() {\n        *moved", "    if off <= 1e9 * tolerance.linear() {\n        *moved", TESTS),
    ("turns at joints not told", S, "let off = gap + radius * (one - two).length();", "let off = gap + 1e-3 * radius * (one - two).length();", TESTS),
    ("corners beside arcs taken", S, "if a.bend.is_some() || b.bend.is_some() {", "if a.bend.is_some() && b.bend.is_some() {", TESTS),
    ("mitres on the wrong side", S, "-radius * normal.dot(out) / normal.dot(at.along)", "radius * normal.dot(out) / normal.dot(at.along)", TESTS),
    ("ellipses begun elsewhere", S, "(Curve3::Ellipse(ellipse), -lean)", "(Curve3::Ellipse(ellipse), lean)", TESTS),
    ("mitres that meet taken", S, "far.mean - near.mean - rise <= tolerance.linear()", "far.mean - near.mean <= tolerance.linear()", TESTS),
    ("loops that turn the disk taken", S, "        if off > tolerance.linear() {\n            return Err(unsupported(\n", "        if off > 1e9 * tolerance.linear() {\n            return Err(unsupported(\n", TESTS),
    ("disks over the axis taken", S, "if radius >= bend - tolerance.linear() {", "if radius >= 1e9 * bend {", TESTS),
    ("fillets forgotten", E, "let pieces = match *fillet_radius {", "let pieces = match fillet_radius.filter(|_| false) {", COMPILED),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
