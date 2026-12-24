"""Mutation probe for alpha wrapping (#128, ledger row E7).

Each mutant carves what it must not, stops at the wrong faces or leaves a surface that is no
manifold, and must turn a test red.
"""
import probe_lib

W = "crates/algorithms/discrete/tetrahedralize/src/wrap.rs"
TESTS = ["-p", "axiolid-tetrahedralize", "--test", "wrap"]

MUTANTS = [
    ("cells that touch the input carved", W, "if met.is_some() || input.touches(inner) {", "if met.is_some() {", TESTS),
    ("the offset crossed", W, "if met.is_some() || input.touches(inner) {", "if input.touches(inner) {", TESTS),
    ("every face let through", W, "        if radius > self.alpha {", "        if radius > 0.1 * self.alpha {", TESTS),
    ("holes closed that are wide enough", W, "        if radius > self.alpha {", "        if radius > 9.0 * self.alpha {", TESTS),
    ("not mended", W, "    carving.mend()?;", "", TESTS),
    ("apart where they touch", W, "way.is_none_or(|w| w == sign)", "(way.is_none_or(|w| w == sign) || true)", TESTS),
    ("faces of the skin turned inward", W, "[[b, c, d], [a, d, c], [a, b, d], [a, c, b]]", "[[b, d, c], [a, c, d], [a, d, b], [a, b, c]]", TESTS),
    ("points not checked", W, "                if self.all.points().len() >= most {", "                if most == 0 {", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
