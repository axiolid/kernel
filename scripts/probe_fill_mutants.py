"""Mutation probe for surfaces through curves (#124, ledger row B12).

Each mutant changes a curve on the way, blends or bends a surface wrongly, or drops a refusal, and
must turn a test red.
"""
import probe_lib

F = "crates/algorithms/parametric/nurbs/src/fill.rs"
L = "crates/algorithms/parametric/nurbs/src/fit.rs"
TESTS = ["-p", "axiolid-nurbs", "--test", "fill"]

MUTANTS = [
    ("smoothness lost or feigned by raising the degree", F, "let times = times + up;", "let times = times + 0 * up;", TESTS),
    ("weights not carried", F, "[p.x * weight(k), p.y * weight(k), p.z * weight(k), weight(k)]", "[p.x, p.y, p.z, 1.0]", TESTS),
    ("the corners counted twice", F, "along + across - (1.0 - y) * low - y * high", "along + across - 0.5 * (low + high)", TESTS),
    ("the crossings not taken off", F, "- both[j][i][k]", "- 0.999 * both[j][i][k]", TESTS),
    ("crossings not checked", F, "if apart > tolerance.linear() {", "if apart > 1e9 * tolerance.linear() {", TESTS),
    ("a corner in a plate's side taken", F, "*t as usize >= basis.degree", "*t as usize > basis.degree", TESTS),
    ("twist not counted", F, "2.0 * of(1, 1)", "0.0 * of(1, 1)", TESTS),
    ("slopes by the wrong length", F, "* (long / p as Scalar)", "* long", TESTS),
    ("a slope turned with its side forgotten", F, "if back != against {", "if against {", TESTS),
    ("slopes that contradict taken", F, "t.distance(wanted) > tolerance.linear()", "t.distance(wanted) > 1e9", TESTS),
    ("second derivatives by a wrong factor", F, "q as Scalar * values[low] / long", "(q + 1) as Scalar * values[low] / long", TESTS),
    ("held points not taken to the right side", F, "*to -= by * from;\n                        }\n                    }\n                }\n            }\n        }\n        for (k,", "*to -= 0.0 * by * from;\n                        }\n                    }\n                }\n            }\n        }\n        for (k,", TESTS),
    ("other knots taken for the first's", L, "section.knots != first.knots ||", "false && section.knots != first.knots ||", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
