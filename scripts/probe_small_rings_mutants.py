"""Mutation probe for triangles and rings smaller than the tolerance (#564).

Each mutant leaves small ones out, moves an outline by cleaning too soon, or lets a broken ring through, and must turn a
test red.

Not probed: that all corners left out are held to the new edge, not only the last. Each was the last one once, so no
outline was found where it matters; the test is there because it proves the bound.
"""
import probe_lib

P = "crates/algorithms/planar/project/src/lib.rs"
D = "crates/algorithms/planar/overlay/src/degenerate.rs"
L = "crates/algorithms/planar/overlay/src/lib.rs"
SLENDER = ["-p", "axiolid-project"]
SMALL = ["-p", "axiolid-overlay", "--test", "degenerate_drop"]

MUTANTS = [
    ("triangles below the tolerance left out", P, "if cross.abs() <= ROUNDING * reach * longest {", "if cross.abs() <= 2e-6 {", SLENDER),
    ("edge-on triangles kept", P, "if cross.abs() <= ROUNDING * reach * longest {", "if cross == 0.0 {", SLENDER),
    ("cleaned to the tolerance at once", P, "Tolerance::new(rounding.min(tolerance.linear()), tolerance.angular())", "Tolerance::new(tolerance.linear(), tolerance.angular())", SLENDER),
    ("rounding corners stay", P, "straighten(&mut ring.points, 0.5 * least.linear());", "straighten(&mut ring.points, 0.0);", SLENDER),
    ("corners straightened by the tolerance", P, "straighten(&mut ring.points, 0.5 * least.linear());", "straighten(&mut ring.points, 5.0 * tolerance.linear());", SLENDER),
    ("small rings not checked", L, "DegenerateRings::KeepSmall => degenerate::valid_but_small(ring, tolerance)?,", "DegenerateRings::KeepSmall => {}", SMALL),
    ("small operands not checked", D, "                if hole_outside(&polygon.outer, hole, tolerance) {\n                    return Err(OverlayError::HoleOutsideOuter);\n                }\n            }\n        }", "            }\n        }", SMALL),
    ("small rings refused", D, "Tolerance::new(f64::MIN_POSITIVE, tolerance.angular());", "Tolerance::new(tolerance.linear(), tolerance.angular());", SMALL),
]

probe_lib.main(MUTANTS, timeout=600, reject_uncompiled=True, baseline=True)
