"""Mutation probe for Minkowski sums and differences of any solids (#158, ledger row H2).

Each mutant leaves out one of the bodies a sum is made of or takes a solid for another, and must
turn a test red.
"""
import probe_lib

S = "crates/algorithms/discrete/minkowski/src/solids.rs"
TESTS = ["-p", "axiolid-minkowski", "--test", "solids", "--lib"]

MUTANTS = [
    ("the subject itself left out", S, "            all.push(translated(subject, corner));", "            let _ = corner;", TESTS),
    ("the tool itself left out", S, "            all.push(translated(tool, corner));", "            let _ = corner;", TESTS),
    ("the tool's inside left out of a difference", S, "            out.push(translated(&tool, corner));", "            let _ = corner;", TESTS),
    ("the tool not mirrored", S, "        mesh.positions.iter().map(|&p| -p).collect(),", "        mesh.positions.clone(),", TESTS),
    ("every solid convex", S, "        let convex = shells.len() == 1 && triangles.iter().all(behind);", "        let convex = shells.len() == 1 || triangles.iter().all(behind);", TESTS),
    ("faces that fold joined", S, "|| normal.dot((e - d).cross(f - d)) <= 0.0", "|| normal.dot((e - d).cross(f - d)) == 0.0", TESTS),
    ("faces joined that are not convex", S, "    convex.then_some(ring)", "    (convex || n > 2).then_some(ring)", TESTS),
    ("the covered counted once only", S, ".solid(|w| w[0] > 0)", ".solid(|w| w[0] == 1)", TESTS),
    ("only the first few united", S, "    while bodies.len() > 1 {", "    while bodies.len() > TOGETHER {", TESTS),
]

probe_lib.main(MUTANTS, timeout=900, reject_uncompiled=True, baseline=True)
