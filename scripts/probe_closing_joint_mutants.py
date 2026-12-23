"""Mutation probe for trims of closed composites round their closing joint (#433, ADR 0101).

Each mutant takes the part the trim leaves out for one of the readers, loses the period a
window above is read by, or misplaces an end at the joint. Each must turn
`tests/closed_composite_trims.rs` red.
"""
import probe_lib

T = "crates/execution/compile/src/station/trim.rs"
B = "crates/execution/compile/src/station/basis.rs"
P = "crates/execution/compile/src/polyline.rs"
D = "crates/execution/compile/src/directrix.rs"
E = "crates/execution/compile/src/directrix/pieces.rs"
TESTS = ["-p", "axiolid-mesh-compile", "--release", "--test", "closed_composite_trims"]

MUTANTS = [
    ("a polyline keeps the part between the selectors", T,
     "            if !closed || (b > a) == sense {\n", "            if true || !closed || (b > a) == sense {\n"),
    ("an open composite goes round", T,
     "            if !closed || (b > a) == sense {\n", "            if (b > a) == sense {\n"),
    ("a station keeps the part between the selectors", B,
     "                            if a != b\n", "                            if false && a != b\n"),
    ("a station past the length is read round", B,
     "                                if x < -near || y > length + near {\n", "                                if false {\n"),
    ("a sampled sweep keeps the part between the selectors", D,
     "            if (b > a) != *sense_agreement && runs_along_composite(graph, *basis, 0) {\n",
     "            if false && (b > a) != *sense_agreement && runs_along_composite(graph, *basis, 0) {\n"),
    ("a sweep in pieces keeps the part between the selectors", E,
     "            if (b > a) != *sense_agreement && runs_along_composite(graph, *basis, 0) {\n",
     "            if false && (b > a) != *sense_agreement && runs_along_composite(graph, *basis, 0) {\n"),
    ("a sweep past the length is read round", D,
     "    if !(x >= -tolerance && y <= total + tolerance) {\n", "    if false {\n"),
    ("a sweep range replaces the trim", D,
     "        Some(range) => range_on_periodic_arc((lo, hi), total, range, tolerance),\n    }\n}\n\n/// The fallback",
     "        Some((s, e)) => Ok((s.min(e).max(0.0), s.max(e))),\n    }\n}\n\n/// The fallback"),
    ("a window on the trim has no period", T,
     "            Ok((round, (round.1 > hi).then_some(hi)))\n", "            Ok((round, None))\n"),
    ("a selector at the end does not name the joint", T,
     "        (false, true) => (0.0, x),\n", "        (false, true) => (y, length),\n"),
    ("a selector at the start does not name the joint", T,
     "        (true, false) => (y, length),\n", "        (true, false) => (0.0, y),\n"),
    ("the joint to itself is nothing", T,
     "        (true, true) => (0.0, length),\n", "        (true, true) => (0.0, 0.0),\n"),
    ("the pieces stop at the joint", T,
     "    pieces.extend(basis.pieces_between(0.0, hi - length)?);\n", ""),
    ("a span past the joint is cut before it", T,
     "        return basis.pieces_between((lo - length).max(0.0), hi - length);\n",
     "        return basis.pieces_between(0.0, hi - length);\n"),
    ("a cut past the joint is measured past the end", P,
     "    let along = |d: Scalar| if d > length { d - length } else { d };\n",
     "    let along = |d: Scalar| d;\n"),
]

probe_lib.main(MUTANTS, tests=[TESTS], timeout=900)
