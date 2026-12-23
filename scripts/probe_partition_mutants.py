"""Mutation probe for convex partition, pixel snap rounding and simplified polylines (#135, ledger
rows F7, F9 and F10).

Each mutant cuts across a hole, rounds to the wrong pixel, or lets a line lose its ends, and must
turn a test red.
"""
import probe_lib

D = "crates/algorithms/planar/"
C = D + "overlay/src/convex_parts.rs"
P, N = D + "exact-arrangement/src/pixel.rs", D + "exact-arrangement/src/snap.rs"
S = D + "triangulate/src/simplify.rs"
CUT = ["-p", "axiolid-overlay", "--test", "convex_parts", "--lib"]
PIXEL = ["-p", "axiolid-exact-arrangement"]
CHAINS = ["-p", "axiolid-triangulate", "--test", "chains", "--test", "alpha"]

MUTANTS = [
    ("rings that touch inside a side", C, "        outer = noded(&outer, &all);\n        for hole in &mut holes {", "        for hole in &mut holes {", CUT),
    ("a hole's sides not noded", C, "            *hole = noded(hole, &all);", "            let _ = hole;", CUT),
    ("points along a side in no order", C, ".then(axis(p.y, q.y, a.y <= b.y))", ".then(axis(q.y, p.y, a.y <= b.y))", CUT),
    ("a touching hole bridged", C, "        if let Some((j, k)) = touch(&ring, hole) {", "        if let Some((j, k)) = touch(&ring, hole).filter(|_| false) {", CUT),
    ("an ear over a corner at its tip", C, "                    return k != ib\n", "                    return false && k != ib\n", CUT),
    ("pieces never merged", C, "    (convex_at(p.len() - 1) && convex_at(0)).then_some(out)", "    (convex_at(p.len() - 1) && convex_at(0) && n == 0).then_some(out)", CUT),
    ("a merge that bends inward", C, "    (convex_at(p.len() - 1) && convex_at(0)).then_some(out)", "    (convex_at(p.len() - 1) || convex_at(0)).then_some(out)", CUT),
    ("crossings not hot", P, "        .chain(ends.iter().flatten().copied())", "        .take(0)\n        .chain(ends.iter().flatten().copied())", PIXEL),
    ("a segment without a length forgotten", P, "        .chain(ends.iter().flatten().copied())", "", PIXEL),
    ("a pixel holding its right side", P, "            if past != Sign::Negative {", "            if past == Sign::Positive {", PIXEL),
    ("a segment meeting the pixel's right side", P, "        closed: [[true, false]; 2],", "        closed: [[true, true]; 2],", PIXEL),
    ("a segment missing the pixel's left side", P, "        closed: [[true, false]; 2],", "        closed: [[false, false]; 2],", PIXEL),
    ("the pixels in no order", P, "        sort_exact(&mut order, |l, r| compare_params(&found[l].1, &found[r].1))?;", "        let _ = (sort_exact::<usize>, compare_params);", PIXEL),
    ("the reach of a pixel too short", P, "    let wide = pixel + ", "    let wide = 0.25 * pixel + ", PIXEL),
    ("both bounds owned alike", N, "[usize::from(negate)]", "[0]", PIXEL),
    ("a line's ends dropped", S, "        if self.end[node] || a == c", "        if a == c", CHAINS),
    ("a ring's first point held", S, "!chain.closed && (k == 0 || k + 1 == ring.len())", "(k == 0 || k + 1 == ring.len())", CHAINS),
    ("the count not kept", S, "    while count > fewest {", "    while count > 0 {", CHAINS),
    ("a ring of two points", S, "        if self.closed {\n            3", "        if self.closed {\n            2", CHAINS),
]

probe_lib.main(MUTANTS, timeout=600, reject_uncompiled=True, baseline=True)
