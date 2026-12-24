"""Mutation probe for fair curves (#151, ledger row B16) and for points of laws in many pieces.

Each mutant loses a term of the energy or its derivatives, a way the curve is held, or a refusal, and
must turn a test red.
"""
import probe_lib

F = "crates/algorithms/parametric/nurbs/src/fair.rs"
A = "crates/algorithms/parametric/evaluate/src/arc_length.rs"
TESTS = ["-p", "axiolid-nurbs", "--test", "fair"]
R = "crates/algorithms/parametric/evaluate/src/frenet.rs"
PIECES = ["-p", "axiolid-evaluate", "--test", "many_pieces"]

MUTANTS = [
    ("the length's part of bending dropped", F, "Fairness::Bending => (bent, length, 2.0)", "Fairness::Bending => (0.5 * bent, length, 2.0)", TESTS),
    ("the length's part of variation dropped", F, "-bent / (length * length),", "0.0 * bent,", TESTS),
    ("tension not counted", F, "m[(l, right)] = -(slope + self.tension);", "m[(l, right)] = -slope;", TESTS),
    ("tension not scaled", F, "Fairness::Bending => scale * scale,", "Fairness::Bending => scale,", TESTS),
    ("the direction not carried over", F, "m.both(size + 2, t, -1.0);", "m.both(size + 2, t, 0.0);", TESTS),
    ("a loop's turn forgotten", F, "if k + 1 == count { self.turn } else { 0.0 }\n    }", "if k + 1 == count { 0.0 } else { 0.0 }\n    }", TESTS),
    ("end directions not held", F, "band.fix(2 * k);", "let _ = k;", TESTS),
    ("end curvatures not held", F, "band.fix(2 * k + 1);", "let _ = k;", TESTS),
    ("one coarse solve is enough", F, "<= 1e-6 * energy.abs() + 1e-15", "<= 1.0 * energy.abs() + 1e-15", TESTS),
    ("the way between nodes read wrongly", F, "(4.0 * b - 3.0 * a - c) / long", "(c - a) / long", TESTS),
    ("the heading not carried to the next piece", A, "heading = travel(piece, end - start, heading, at)?;", "heading = 0.0 * heading + travel(piece, end - start, 0.0, at)?;", PIECES),
    ("pieces not cut at the end", A, ".unwrap_or(span).min(span)", ".unwrap_or(span)", PIECES),
    ("the bend's pieces not followed", R, "            bend += 1;", "            break;", PIECES),
    ("the twist's pieces not followed", R, "            twist += 1;", "            break;", PIECES),
    ("pieces within pieces misplaced", R, "leaves(piece, from + start, out);", "leaves(piece, start, out);", PIECES),
]

probe_lib.main(MUTANTS, timeout=120, reject_uncompiled=True, baseline=True)
