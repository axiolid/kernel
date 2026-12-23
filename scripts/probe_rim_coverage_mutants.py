"""Mutation probe for flat regions that cover a piece up to their boundary (#468, ADR 0080).

Each mutant trusts a piece it must not, forgets the reach, or loses the coverage, and must
turn the unit tests of `certify::flat` red. Not probed: which of the two rims is tried first
(either is sound, and the narrow one only keeps the reach small), and the guard itself, a
few ulps that no fixture's rounding comes near.
"""
import probe_lib

F = "crates/execution/compile/src/certify/flat.rs"
TESTS = ["-p", "axiolid-mesh-compile", "--all-features", "--lib", "certify"]

MUTANTS = [
    ("pieces up to the boundary are not covered", F,
     "            for rim in RIMS {\n", "            for rim in [0.0; 0] {\n"),
    ("a shrunk piece across the boundary is covered", F,
     "                    && !touches(&shrunk, &region.boundary, GUARD * region.rounding)\n", ""),
    ("a shrunk piece off the region is covered", F,
     "                    && centred(&shrunk)\n", ""),
    ("the reach forgotten", F,
     "                let bound = bound + reach;\n", "                let bound = bound + 0.0 * reach;\n"),
    ("the reach is the rim", F,
     "    reach.is_finite().then_some((out, reach))\n", "    reach.is_finite().then_some((out, reach.min(rim)))\n"),
    ("a clockwise piece is grown", F,
     "    let turn = area.signum();\n", "    let turn = 1.0;\n"),
    ("one side not moved", F,
     "        if length <= rim {\n", "        if length <= rim || k == 1 {\n"),
    ("a wide rim alone", F,
     "const RIMS: [Scalar; 2] = [0.3125, 2.0];", "const RIMS: [Scalar; 2] = [1e6, 1e6];"),
]

probe_lib.main(MUTANTS, tests=[TESTS], timeout=900)
