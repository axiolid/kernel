"""Mutation probe for the closed, weighted, adaptive and scattered fits (#150, ledger row B11).

Each mutant loses a weight, the smooth closing, a knot rule or a refusal, or takes a grid's parameters
from the wrong way, and must turn a test red.
"""
import probe_lib

F = "crates/algorithms/parametric/nurbs/src/fitter.rs"
A = "crates/algorithms/parametric/nurbs/src/approximate.rs"
TESTS = ["-p", "axiolid-nurbs", "--test", "fitter"]

MUTANTS = [
    ("weights not taken", F, "let by = weight.sqrt();", "let by = weight.sqrt().max(1.0);", TESTS),
    ("scattered weights not taken", F, "let by = weight(row).sqrt();", "let by = weight(row).sqrt().max(1.0);", TESTS),
    ("points that weigh nothing counted", F, "weights.iter().filter(|w| **w > 0.0).count()", "weights.len()", TESTS),
    ("the round knots clamped", F, "+ k.div_euclid(spans) as Scalar", "+ 0.999 * k.div_euclid(spans) as Scalar", TESTS),
    ("knots everywhere", F, "deviation.max(0.5 * solved.max)", "deviation.max(0.0 * solved.max)", TESTS),
    ("no knots beside a span used up", F, "            if chosen.is_empty() {", "            if chosen.len() > spans.len() {", TESTS),
    ("the budget not kept", F, ".take(room)", ".take(room + 1000)", TESTS),
    ("closed ends left apart", F, "    out[end] = out[0];", "    out[end] = out[0] * 1.001;", TESTS),
    ("parameters not corrected", F, "let moved = *t - (at - *p).dot(way) / speed;", "let moved = *t + (at - *p).dot(way) / speed;", TESTS),
    ("smoothing left out of a curve", F, "by * self.smoothing.sqrt();", "by * self.smoothing.sqrt() * 1e-9;", TESTS),
    ("smoothing left out of a surface", F, "let by = held.smoothing.sqrt();", "let by = held.smoothing.sqrt() * 0.0;", TESTS),
    ("parameters out of the square taken", F, "(0.0..=1.0).contains(&p.x)", "(0.0..=2.0).contains(&p.x)", TESTS),
    ("the grid's u by its rows", A, "let along = parameters_for(&column, options.parameterisation)?;", "let along = parameters_for(&points[j.min(rows - 1)], options.parameterisation)?;", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
