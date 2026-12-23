"""Mutation probe for outlines and thinning of point sets (#495, ADR 0114).

Each mutant breaks one decision: the comparison of a triangle's circle with the
radius (its exact half, its filter's bound, the test at equality), the outline
(regions joined through points, rings not cut where they return, holes lost), the
simplification (the tolerance read off the last point only, a triangle that holds
another ring's point swept anyway, a ring worn below a triangle) or the thinning
 (the first point of a cell kept, the grid anchored elsewhere, the count or
the widened spacing misreported). Each must turn `axiolid-triangulate`'s or
`axiolid-spatial`'s tests red.

Not listed: the filter's early answer for corners further apart than the circle is
wide, which only saves the products.
"""
import probe_lib

A = "crates/algorithms/planar/triangulate/src/alpha.rs"
S = "crates/algorithms/planar/triangulate/src/simplify.rs"
H = "crates/algorithms/planar/triangulate/src/hint.rs"
T = "crates/algorithms/query/spatial/src/thin.rs"
OUTLINE = [
    ["-p", "axiolid-triangulate", "--lib", "alpha"],
    ["-p", "axiolid-triangulate", "--test", "alpha"],
]
HINTS = ["-p", "axiolid-triangulate", "--lib", "hint"]
THIN = ["-p", "axiolid-spatial", "--lib", "thin"]

MUTANTS = [
    ("a circle of exactly the radius does not fit", A,
     "    Some(expansion_sign(&difference) != Sign::Negative)\n",
     "    Some(expansion_sign(&difference) == Sign::Positive)\n", OUTLINE),
    ("the filter decides what its bound cannot", A,
     "    if (left - right).abs() > error {\n", "    if (left - right).abs() > 0.0 * error {\n", OUTLINE),
    ("the exact differences lose their tails", A,
     "            vec![lo, hi]\n", "            vec![hi]\n", OUTLINE),
    ("regions join through a point", A,
     "        match rings.iter_mut().find(|(r, _)| *r == region) {\n",
     "        match rings.iter_mut().find(|(r, _)| *r == region || true) {\n", OUTLINE),
    ("a ring that returns to a point is not cut", A,
     "        if let Some(&index) = at.get(&point) {\n",
     "        if let Some(&index) = at.get(&point).filter(|_| false) {\n", OUTLINE),
    ("points left out are not named", A,
     "        .filter(|&i| !used[i as usize])\n", "        .filter(|&i| used[i as usize] && false)\n", OUTLINE),
    ("only the point dropped is held to the tolerance", S,
     "            if limit > 0.0 {\n", "            if self.alive[k] && limit > 0.0 {\n", OUTLINE),
    ("a triangle that holds another point is swept", S,
     "            inside((p, q, r), turn, x)\n", "            inside((p, q, r), turn, x) && false\n", OUTLINE),
    ("a ring is worn down to nothing", S,
     "        if self.left[self.ring[node]] <= 3 {\n            return false;\n",
     "        if self.left[self.ring[node]] <= 1 {\n            return false;\n", OUTLINE),
    ("points far off a line count as on it", S,
     "&& decided(orient2d(a, b, p)) == Sign::Zero\n", "&& (true || decided(orient2d(a, b, p)) == Sign::Zero)\n", OUTLINE),
    ("early points find no vertex near them", H,
     "            (x, y) = (x / COARSER, y / COARSER);\n        }\n        None\n",
     "            (x, y) = (x / COARSER, y / COARSER);\n            break;\n        }\n        None\n", HINTS),
    ("a cell keeps its first point", T,
     "                if off < best.0 {\n", "                if false && off < best.0 {\n", THIN),
    ("a tie goes to the later point", T,
     "                if off < best.0 {\n", "                if off <= best.0 {\n", THIN),
    ("the heights cut a plan grid", T,
     "            ThinGrid::Plan => 2,\n", "            ThinGrid::Plan => 3,\n", THIN),
    ("the spacing asked for is reported, not the one used", T,
     "            return Ok(chosen(cells, widened(k)));\n", "            return Ok(chosen(cells, spacing));\n", THIN),
    ("the grid doubles where a step would do", T,
     "    for k in over + 1..under {\n", "    for k in under..under {\n", THIN),
    ("a spacing finer than the coordinates is taken", T,
     "            if along.is_nan() || along.abs() >= RESOLVED {\n", "            if along.is_nan() {\n", THIN),
]

probe_lib.main(MUTANTS, timeout=1200)
