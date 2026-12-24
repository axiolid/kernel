"""Mutation probe for as-rigid-as-possible deformation (#132, ledger row D13).

Each mutant weighs, turns or solves wrongly, or loses what is held, and must turn a test red.
"""
import probe_lib

D = "crates/algorithms/discrete/refine/src/deform.rs"
TESTS = ["-p", "axiolid-refine", "--test", "deform"]

MUTANTS = [
    ("weights by the angle beside, not across", D, "0.5 * (from.1 - apex.1).dot(to.1 - apex.1) / doubled", "0.5 * (to.1 - from.1).dot(apex.1 - from.1) / doubled", TESTS),
    ("rotations turned back", D, "let turn = [s(1, 2) - s(2, 1), s(2, 0) - s(0, 2), s(0, 1) - s(1, 0)];", "let turn = [s(2, 1) - s(1, 2), s(0, 2) - s(2, 0), s(1, 0) - s(0, 1)];", TESTS),
    ("the least rotation taken for the best", D, "if form[k][k] > form[b][b] { k } else { b }", "if form[k][k] < form[b][b] { k } else { b }", TESTS),
    ("the corner across not turned with its triangle", D, "let ways: Vec3 = [side.from, side.to, side.apex]", "let ways: Vec3 = [side.from, side.to, side.to]", TESTS),
    ("held places left out of the system", D, "places[other] * (3.0 * side.weight)", "places[other] * (2.0 * side.weight)", TESTS),
    ("pieces apart moved", D, "moves[v] && held[v].is_none()", "held[v].is_none()", TESTS),
    ("held vertices rounded", D, "        out.positions[vertex as usize] = place;", "        out.positions[vertex as usize] = place - middle * 1.0000001 + middle;", TESTS),
    ("settled at once", D, "settled = before - energy <= options.tolerance * before", "settled = before - energy <= before", TESTS),
    ("a vertex given twice taken", D, "if slot.replace(place).is_some() {", "if slot.replace(place).is_some() && count == 0 {", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
