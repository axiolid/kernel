"""Mutation probe for tetrahedral meshing (#127, ledger row E5).

Each mutant misses a tetrahedron over a bound, cuts the surface where it need not or keeps what lies
outside, and must turn a test red.
"""
import probe_lib

D = "crates/algorithms/discrete/tetrahedralize/src/"
M, C = D + "mesh.rs", D + "conform.rs"
TESTS = ["-p", "axiolid-tetrahedralize", "--test", "mesh"]

MUTANTS = [
    ("the radius not bounded", M, ".max(r / radius)", ".max(0.0 * r / radius)", TESTS),
    ("the ratio not bounded", M, "(r / short / ratio)", "(0.1 * r / short / ratio)", TESTS),
    ("the angle not bounded", M, ".max(angle / least_angle)", ".max(0.5 * angle / least_angle)", TESTS),
    ("faces' middles put beside creases", M, "if r >= least && !cut_near(middle) && ", "if r >= least && ", TESTS),
    ("cut without a least size", M, "if r < least || ", "if r < 0.0 * least || ", TESTS),
    ("the noise of a flat one's sphere used", M, "                middle = centre([p[0], p[1], p[2]]);", "                let _ = centre([p[0], p[1], p[2]]);", TESTS),
    ("cavities filled", M, ".filter(|&k| winding[k] > 0).collect();", ".filter(|&k| winding[k] >= 0).collect();", TESTS),
    ("those left not named", M, "over.into_iter().map(|(_, k, ..)| k).collect();", "over.into_iter().skip(1).map(|(_, k, ..)| k).collect();", TESTS),
]

probe_lib.main(MUTANTS, timeout=120, reject_uncompiled=True, baseline=True)
