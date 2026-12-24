"""Mutation probe for sewing and uniting (#137, ledger row C15).

Each mutant leaves a gap open or closes one too wide, turns a face the wrong way, or unites what is not
one, and must turn a test red.
"""
import probe_lib

M = "crates/algorithms/construction/brep-boolean/src/mend.rs"
A = "crates/algorithms/repair/brep-audit/src/lib.rs"
TESTS = ["-p", "axiolid-brep-boolean", "--features", "form", "--test", "mend"]

MUTANTS = [
    ("chains of corners welded", M, "            if apart > eps {", "            if apart > 1e9 * eps {", TESTS),
    ("short edges kept", M, "    parts.drop_short(eps)?;", "    parts.drop_short(-eps)?;", TESTS),
    ("slivers kept", M, "    parts.drop_slivers(eps)?;", "    parts.drop_slivers(-eps)?;", TESTS),
    ("edges not divided", M, "    parts.divide(eps)?;", "    let _ = Parts::divide;", TESTS),
    ("three edges alike taken", M, "if to.iter().flatten().any(|(t, _)| *t == q) {", "if to.is_empty() {", TESTS),
    ("faces not turned alike", M, "                        if same {\n                            self.patches[g].turn();", "                        if same && self.patches.is_empty() {\n                            self.patches[g].turn();", TESTS),
    ("a shell left inside out", M, "if measured.signed_volume < 0.0 {", "if measured.signed_volume < -1e9 {", TESTS),
    ("the gap not told", M, "    gap = gap.max(parts.join(eps)?);", "    parts.join(eps)?;\n    gap *= 0.0;", TESTS),
    ("faces of one surface left", M, "                if a != b && self.one_surface(a, b, tolerance) {", "                if a != b && a > b + 99 && self.one_surface(a, b, tolerance) {", TESTS),
    ("faces that turn a corner united", M, "along == (a.orientation == b.orientation) && same_support(&a.surface, &b.surface, tolerance)", "along == (a.orientation == b.orientation) || same_support(&a.surface, &b.surface, tolerance)", TESTS),
    ("edges of one curve left", M, "    parts.unite_edges(tolerance)?;", "    let _ = Parts::unite_edges;", TESTS),
    ("ends judged by a share of the edge", A, "                || near(lifted, end)\n", "                || (near(lifted, end) && false)\n", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
