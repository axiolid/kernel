"""Mutation probe for the locally maintained triangulation adjacency (#268),
the vertex at infinity that closes its hull (#299) and the merge of
coincident points (#300).

`axiolid-triangulate` keeps its twin pointers current by re-linking only the
halfedges a split or flip rewrites and their outside neighbours. Each
mutant drops or misdirects one of those links -- in the one-into-three
split, the two-into-four edge split, the Lawson flip after insertion and
the flip of constraint recovery and restoration -- or weakens the guard
that holds the local result to a full recomputation: the debug check
itself, its comparison, its refusal of a repeated directed edge, its size
limit, the check after each kind of update, and the claim that no full
recomputation maintains the mesh. The grid hint that starts point
location is probed too: ignored, trusted for a point on an edge, or
admitting the edge as inside. Each must turn the crate's unit tests
(`src/adjacency.rs`, `src/hint.rs`) or `tests/cdt.rs` red.

The vertex at infinity (#299) is probed in its symbolic predicates -- an
edge to it never flips, flips on the hull edge's line too, or a hull edge
flips toward it -- in the walk through ghost triangles, which must not
stop in a ghost whose hull edge it does not see strictly, in the first
triangle's orientation and ghost links, and in `finish`, which must drop
the ghosts. Each must turn `tests/hull.rs`, which holds every output
to `2n - 2 - h` triangles and the exact convex hull, or the unit tests red.

The merge of coincident points (#300) is probed by splitting them in
again, merging without recording it, recording a merged point as a
grid hint, carrying constraints over without the merge, and accepting a
constraint between coincident points; each must turn
`tests/duplicates.rs`, which checks the merge report against a brute
force, or the unit tests red.

Not probed: the order of independent `link` calls within one update (any
order of disjoint writes gives the same array) and the size limit's value
outside the unit tests (it only bounds debug-build cost downstream). A
stale per-vertex triangle for the hint would only lengthen a walk, so a
debug assertion holds it exact, and dropping its update after a flip is
probed.

Runs on the shared runner (`scripts/probe_lib.py`): each mutant in its own
process group under a timeout that kills the group, the file restored
whatever happens, and a missing or ambiguous anchor aborts the probe. Run
it in a worktree, never in a checkout others are building in.
"""
import probe_lib

TIMEOUT = 900
A = "crates/algorithms/planar/triangulate/src/adjacency.rs"
B = "crates/algorithms/planar/triangulate/src/build.rs"
R = "crates/algorithms/planar/triangulate/src/recover.rs"

UNIT = ["-p", "axiolid-triangulate", "--lib"]
CDT = ["-p", "axiolid-triangulate", "--test", "cdt"]
BOTH = [UNIT, CDT]


def drop(line):
    """Delete one whole line, kept unique by its indentation and comment."""
    return line, ""


H = "crates/algorithms/planar/triangulate/src/hint.rs"
HULL = ["-p", "axiolid-triangulate", "--test", "hull"]
DUP = ["-p", "axiolid-triangulate", "--test", "duplicates"]


MUTANTS = [
    # One into three.
    ("split: the old neighbour across b -> c is not re-pointed", B,
     *drop("        link(h, 3 * t1, across_bc);\n"), BOTH),
    ("split: the old neighbour across c -> a is not re-pointed", B,
     *drop("        link(h, 3 * t2, across_ca);\n"), BOTH),
    ("split: b -> v is paired with the wrong spoke", B,
     "        link(h, 3 * t + 1, (3 * t1 + 2) as u32); // b -> v | v -> b",
     "        link(h, 3 * t + 1, (3 * t2 + 2) as u32); // b -> v | v -> b", BOTH),
    ("split: c -> v is left unpaired", B,
     *drop("        link(h, 3 * t1 + 1, (3 * t2 + 2) as u32); // c -> v | v -> c\n"), BOTH),
    ("split: a -> v is left unpaired", B,
     *drop("        link(h, 3 * t2 + 1, (3 * t + 2) as u32); // a -> v | v -> a\n"), BOTH),
    # Two into four.
    ("edge split: x -> u keeps a stale twin", B,
     *drop("        link(h, 3 * t, across_xu);\n"), BOTH),
    ("edge split: y -> w keeps a stale twin", B,
     *drop("        link(h, 3 * ot, across_yw);\n"), BOTH),
    ("edge split: w -> x is not re-pointed", B,
     *drop("        link(h, 3 * t1, across_wx);\n"), BOTH),
    ("edge split: u -> y is not re-pointed", B,
     *drop("        link(h, 3 * t2, across_uy);\n"), BOTH),
    ("edge split: u -> v is paired with the wrong spoke", B,
     "        link(h, 3 * t + 1, (3 * t2 + 2) as u32); // u -> v | v -> u",
     "        link(h, 3 * t + 1, (3 * t1 + 2) as u32); // u -> v | v -> u", BOTH),
    ("edge split: w -> v is left unpaired", B,
     *drop("        link(h, 3 * ot + 1, (3 * t1 + 2) as u32); // w -> v | v -> w\n"), BOTH),
    # The flip after insertion.
    ("flip: p0 -> other keeps the old diagonal as its twin", B,
     *drop("            link(h, 3 * t + ti, across_p0_other);\n"), BOTH),
    ("flip: p1 -> apex keeps the old diagonal as its twin", B,
     *drop("            link(h, 3 * ot + oi, across_p1_apex);\n"), BOTH),
    ("flip: the new diagonal is left unpaired", B,
     *drop("            link(h, 3 * t + (ti + 1) % 3, (3 * ot + (oi + 1) % 3) as u32);\n"), BOTH),
    ("flip: p1 -> apex takes the wrong outside twin", B,
     "            let across_p1_apex = self.halfedges[3 * t + (ti + 1) % 3];",
     "            let across_p1_apex = self.halfedges[3 * ot + (oi + 1) % 3];", BOTH),
    # Recovery's flip.
    ("recovery flip: the new diagonal is left unpaired", R,
     *drop("    link(h, 3 * t, (3 * ot) as u32); // apex -> other | other -> apex\n"), BOTH),
    ("recovery flip: other -> b is not re-pointed", R,
     *drop("    link(h, 3 * t + 1, across_other_b);\n"), BOTH),
    ("recovery flip: b -> apex is not re-pointed", R,
     *drop("    link(h, 3 * t + 2, across_b_apex);\n"), BOTH),
    ("recovery flip: apex -> a is not re-pointed", R,
     *drop("    link(h, 3 * ot + 1, across_apex_a);\n"), BOTH),
    ("recovery flip: a -> other is not re-pointed", R,
     *drop("    link(h, 3 * ot + 2, across_a_other);\n"), BOTH),
    # The guard.
    ("the debug check never runs", A,
     "    if !cfg!(debug_assertions) || too_large {",
     "    if true || too_large {", [UNIT]),
    ("the comparison reports every array equal", A,
     "        Some(e) => Comparison::Differs(e),",
     "        Some(_) => Comparison::Equal,", [UNIT]),
    ("every triangle list counts as ambiguous", A,
     "    if !manifold {\n        return Comparison::Ambiguous;",
     "    if manifold || !manifold {\n        return Comparison::Ambiguous;", [UNIT]),
    ("a difference is skipped, not reported", A,
     '        Comparison::Differs(e) => panic!(',
     '        Comparison::Differs(e) => println!(', [UNIT]),
    ("the unit tests check only small meshes", A,
     "if cfg!(test) { None } else { Some(1024) }",
     "if cfg!(test) { Some(64) } else { Some(1024) }", [UNIT]),
    ("no check after a split", B,
     "        self.corner[v as usize] = t as u32;\n"
     "        note_update();\n        debug_check(&self.triangles, &self.halfedges);\n",
     "        self.corner[v as usize] = t as u32;\n"
     "        note_update();\n", [UNIT]),
    ("no check after an edge split", B,
     "            self.corner[vertex as usize] = tri as u32;\n        }\n"
     "        note_update();\n        debug_check(&self.triangles, &self.halfedges);\n",
     "            self.corner[vertex as usize] = tri as u32;\n        }\n"
     "        note_update();\n", [UNIT]),
    ("no check after a flip", B,
     "            note_update();\n            debug_check(&self.triangles, &self.halfedges);\n",
     "            note_update();\n", [UNIT]),
    ("no check after a recovery flip", R,
     "    note_update();\n    debug_check(&tri.triangles, &tri.halfedges);\n",
     "    note_update();\n", [UNIT]),
    ("a split recomputes adjacency in full again", B,
     "        link(h, 3 * t2 + 1, (3 * t + 2) as u32); // a -> v | v -> a\n",
     "        link(h, 3 * t2 + 1, (3 * t + 2) as u32); // a -> v | v -> a\n"
     "        *h = crate::adjacency::twins(&self.triangles);\n", [UNIT]),
    ("a recovery flip recomputes adjacency in full again", R,
     "    link(h, 3 * ot + 2, across_a_other);\n",
     "    link(h, 3 * ot + 2, across_a_other);\n"
     "    *h = crate::adjacency::twins(&tri.triangles);\n", [UNIT]),
    # Where the walk starts.
    ("the walk ignores the hint", B,
     "            t\n        });",
     "            last\n        });", [UNIT]),
    ("a hinted walk that ends on an edge is trusted", B,
     "                if self.strictly_inside(t, p) {",
     "                if true {", [UNIT]),
    ("a point on an edge counts as strictly inside", B,
     "decided(orient2d(u, w, p)) == Sign::Positive",
     "decided(orient2d(u, w, p)) != Sign::Negative", [UNIT]),
    ("the hint grid records no vertex", H,
     "            cells[y * *side + x] = v;",
     "            cells[y * *side + x] = v.max(EMPTY);", [UNIT]),
    ("a split leaves c's triangle stale", B,
     *drop("        self.corner[c as usize] = t1 as u32;\n"), [UNIT]),
    ("a flip leaves p1's triangle stale", B,
     *drop("            self.corner[p1 as usize] = ot as u32;\n"), [UNIT]),
    # The vertex at infinity (#299).
    ("an edge to infinity never flips after ∞ (the hull is not wrapped)", B,
     "            return turns_left(q(apex), q(p0), q(other));",
     "            return false;", [HULL]),
    ("an edge to infinity never flips before ∞", B,
     "            return turns_left(q(p1), q(apex), q(other));",
     "            return false;", [HULL]),
    ("an edge to infinity flips on the hull edge's line too", B,
     "            return turns_left(q(apex), q(p0), q(other));",
     "            return !turns_left(q(p0), q(apex), q(other));", [HULL]),
    ("an edge to infinity flips on the line too, before ∞", B,
     "            return turns_left(q(p1), q(apex), q(other));",
     "            return !turns_left(q(apex), q(p1), q(other));", [HULL]),
    ("a hull edge flips toward infinity", B,
     "        if other == g || apex == g {",
     "        if apex == g {", [HULL]),
    ("a walk stops in a ghost on its hull edge's line", B,
     "        if decided(orient2d(a, b, p)) == Sign::Positive {\n            None",
     "        if decided(orient2d(a, b, p)) != Sign::Negative {\n            None", [HULL]),
    ("a walk stops in any ghost", B,
     "        if decided(orient2d(a, b, p)) == Sign::Positive {\n            None",
     "        if true {\n            None", [HULL]),
    ("a hinted walk that ends in a ghost is trusted", B,
     "        self.ghost_slot(t).is_none()\n            && (0..3).all(|i| {",
     "        self.ghost_slot(t).is_some()\n            || (0..3).all(|i| {", [UNIT, HULL]),
    ("the first triangle may be clockwise", B,
     "        [a as u32, c as u32, b as u32]",
     "        [a as u32, b as u32, c as u32]", [HULL]),
    ("the first triangle's ghosts are linked crosswise", B,
     "        link(h, 4, 11); // a -> g | g -> a",
     "        link(h, 4, 8); // a -> g | g -> a", [UNIT, HULL]),
    ("finish keeps the ghosts", B,
     "            if !t.contains(&g) {",
     "            if t.contains(&g) || !t.contains(&g) {", [HULL]),
    # Coincident points (#300).
    ("a coincident point is split in, not merged", B,
     "        if self.ghost_slot(t).is_none() {\n            if let Some(&at)",
     "        if false {\n            if let Some(&at)", [DUP]),
    ("a coincident point is dropped without a report", B,
     *drop("                self.kept[v as usize] = at;\n"), [DUP]),
    ("a merged point is recorded as a grid hint", B,
     "                self.kept[v as usize] = at;\n                return Ok(());",
     "                self.kept[v as usize] = at;\n                self.hints.set(p, v);\n"
     "                return Ok(());", [DUP]),
    ("constraints are not carried over to the kept vertices", B,
     "                let (a, b) = (self.kept[c.a as usize], self.kept[c.b as usize]);",
     "                let (a, b) = (c.a, c.b);", [DUP]),
    ("a constraint between coincident points is accepted", B,
     "                if a == b && c.a != c.b {",
     "                if a == b && c.a == c.b && false {", [DUP]),
    ("the merge report lists the kept points instead", B,
     "                .filter(|&v| self.kept[v as usize] != v)",
     "                .filter(|&v| self.kept[v as usize] == v)", [DUP]),
    ("the debug check skips a repeated directed edge again", A,
     "        Comparison::Ambiguous => panic!(",
     "        Comparison::Ambiguous => println!(", [UNIT]),
]


probe_lib.main(MUTANTS, timeout=TIMEOUT, reject_uncompiled=True)
