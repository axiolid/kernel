"""Mutation probe for laying meshes flat (#130, ledger row D10).

Each mutant lays triangles wrongly, tells their stretch wrongly or takes what is no disc, and must turn a
test red.
"""
import probe_lib

F = "crates/algorithms/discrete/refine/src/flatten.rs"
TESTS = ["-p", "axiolid-refine", "--test", "flatten"]

MUTANTS = [
    ("the boundary the wrong way round", F, "        rim.reverse();", "        let _ = rim.len();", TESTS),
    ("the disc of another size", F, "(self.area / core::f64::consts::PI).sqrt()", "self.area.sqrt()", TESTS),
    ("the boundary not in the system", F, "right[row[from]] += places[to];", "right[row[from]] += places[to] * 0.5;", TESTS),
    ("triangles turned over kept so", F, "Vec2::new(form[0] + form[3], form[2] - form[1])", "Vec2::new(form[0] - form[3], form[2] + form[1])", TESTS),
    ("weights not by angles", F, "            triplets.push((one, one, w));\n                        if", "            triplets.push((one, one, 2.0 * w));\n                        if", TESTS),
    ("the greatest squeeze not told", F, "stretch.max(most).max(1.0 / least)", "stretch.max(1.0).min(most)", TESTS),
    ("rings taken for discs", F, "boundaries != 1 || euler != 1", "boundaries == 0 || euler > 1", TESTS),
    ("settled at once", F, "if moved <= 1e-6 * size {", "if moved <= 1e6 * size {", TESTS),
]

probe_lib.main(MUTANTS, timeout=200, reject_uncompiled=True, baseline=True)
