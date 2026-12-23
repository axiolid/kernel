"""Mutation probe for quadric simplification (#207, #208).

Each mutant orders or places collapses by the wrong error, takes a stale one, moves what is to be
kept, or answers with a result it has not measured. Each must turn `tests/simplify.rs` red.
"""
import probe_lib

S = "crates/algorithms/discrete/decimate/src/simplify.rs"
TESTS = ["-p", "axiolid-decimate", "--release", "--lib", "--test", "simplify"]

MUTANTS = [
    ("a deviation not enforced", S, "        if deviation <= bound {", "        if deviation <= bound * 20.0 {"),
    ("only one side of the deviation", S,
     "                .distance\n                .upper", "                .backward\n                .upper"),
    ("steps that always show enough", S, "        let deviation = if stepped <= bound {", "        let deviation = if stepped <= Scalar::INFINITY {"),
    ("a step without its heights", S, "        before + (high - low) + self.rim_step(h, at)", "        before + 0.0 * (high - low) + self.rim_step(h, at)"),
    ("a step that forgets those before", S, "        before + (high - low) + self.rim_step(h, at)", "        0.0 * before + (high - low) + self.rim_step(h, at)"),
    ("a step along the boundary without its sliver", S, "        2.0 * wide\n", "        0.0 * wide\n"),
    ("a step whose triangles do not all face one way", S,
     "            .all(|c| normal(c).dot(up) > 0.0)\n", "            .all(|c| normal(c).dot(up) > -1e300)\n"),
    ("steps never asked", S, "        let deviation = if stepped <= bound {", "        let deviation = if stepped < 0.0 {"),
    ("a stale collapse made", S,
     "!self.mesh.contains_halfedge(h) || next.ends != self.aged_ends(h)", "!self.mesh.contains_halfedge(h)"),
    ("an entry known by its ages alone", S,
     "        self.ends(h).map(|v| (v, self.ages[v.index()]))", "        self.ends(h).map(|v| (VertexId::new(0), self.ages[v.index()]))"),
    ("a merged vertex forgets the other's planes", S,
     "        self.quadrics[kept.index()].add(&other);\n", "        let _ = other;\n"),
    ("the dearest collapse first", S,
     "        other\n            .cost\n            .total_cmp(&self.cost)", "        self\n            .cost\n            .total_cmp(&other.cost)"),
    ("the solution on the other side", S,
     "            -(r1.cross(r2) * self.b.x", "            (r1.cross(r2) * self.b.x"),
    ("a vertex never off its edge", S,
     "            (Hold::Free, Hold::Free) => self.best(&both, a, b, both.least()),", "            (Hold::Free, Hold::Free) => self.best(&both, a, b, None),"),
    ("a triangle turned over", S,
     "            before.dot(after) > TURN * before.length() * after.length()\n                && ", "            before.dot(after).is_finite()\n                && "),
    ("a pinned boundary slides", S,
     "        if self.pin_boundary && self.mesh.is_boundary_vertex(v) {", "        if false && self.mesh.is_boundary_vertex(v) {"),
    ("a boundary is no line", S,
     "            if !bare && normals[0].dot(normals[1]) >= sharp {", "            if bare || normals[0].dot(normals[1]) >= sharp {"),
    ("a feature angle not asked", S,
     "        let sharp = options.feature_angle.map_or(-2.0, Scalar::cos);", "        let sharp = -2.0;"),
    ("a line lost when its sides merge", S,
     "                self.lines[edge] = line;\n", "                self.lines[edge] = line && false;\n"),
    ("a corner slides along its line", S,
     "            [a, b] if -a.dot(b) >= self.straight => Hold::Line,", "            [_, _] => Hold::Line,"),
    ("a line's vertex drawn off it", S,
     "            (Hold::Fixed | Hold::Line, Hold::Free) => a,", "            (Hold::Fixed | Hold::Line, Hold::Free) => b,"),
    ("a budget passed", S, "        while self.mesh.face_count() > budget {", "        while self.mesh.face_count() + 40 > budget {"),
    ("costs read about the origin", S, "        let middle = low.midpoint(high);", "        let middle = Point3::ZERO;"),
]

probe_lib.main(MUTANTS, tests=[TESTS], timeout=400, reject_uncompiled=True, baseline=True)
