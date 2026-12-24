"""Mutation probe for surfaces in tetrahedralizations (#126, ledger row E4).

Each mutant leaves a patch other than Delaunay, cuts in the wrong place or counts a winding number
wrongly, and must turn a test red.
"""
import probe_lib

C = "crates/algorithms/discrete/tetrahedralize/src/conform.rs"
TESTS = ["-p", "axiolid-tetrahedralize", "-p", "axiolid-mesh-arrangement", "--test", "conform", "--test", "tetrahedra"]

MUTANTS = [
    ("patches not kept Delaunay", C, "            if in_diametral_sphere(a, b, c, d).sign() == Some(Sign::Positive)", "            if in_diametral_sphere(a, b, c, d).sign().is_none()", TESTS),
    ("the diagonal the tetrahedra have not taken", C, "                if !edges.contains(&side) && !surface.crease(side) {", "                if !edges.contains(&side) && surface.crease(side) {", TESTS),
    ("creases only where the surface ends", C, "            (Some(p), Some(q), None) => p != q,", "            (Some(_), Some(_), None) => false,", TESTS),
    ("a quadrangle turned over that is not convex", C, "normal(t, points).dot(up) <= 0.0", "normal(t, points).dot(up) == 0.0", TESTS),
    ("a thin triangle's normal for its patch", C, "own.length_squared() > all.normals[start].length_squared()", "own.length_squared() < all.normals[start].length_squared()", TESTS),
    ("rounded corners not level", C, "            noise: 8.0\n", "            noise: 0.0\n", TESTS),
    ("points beside an edge left there", C, "const BESIDE: f64 = 0.02;", "const BESIDE: f64 = 0.0;", TESTS),
    ("creases not cut on shells", C, "    if (a < given) == (b < given) {", "    if (a < given) == (b < given) || given > 0 {", TESTS),
    ("a crease in the way not cut", C, "                if asked.insert(side) {\n                    cuts.push((side, patch));", "                if !asked.insert(side) {\n                    cuts.push((side, patch));", TESTS),
    ("a face crossed the wrong way", C, "== Sign::Positive {\n                    1", "== Sign::Negative {\n                    1", TESTS),
    ("points without an end", C, "            if delaunay.points().len() >= most {\n                return Err(refused(patch, &delaunay));", "            if most == 0 {\n                return Err(refused(patch, &delaunay));", TESTS),
    ("points given twice kept apart", C, "delaunay.vertex_of(k) as u32", "k as u32", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
