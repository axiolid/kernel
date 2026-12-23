"""Mutation probe for the arrangement of triangle meshes (#156, #204, ledger row D17, ADR 0117).

Each mutant misses a meeting of two triangles, counts a winding number wrongly or reads off the
wrong cells, and must turn a test red.
"""
import probe_lib

D = "crates/algorithms/discrete/arrange/src/"
B, X, P, L, O, W = (D + f + ".rs" for f in ("build", "extract", "pairs", "planar", "pool", "winding"))
TESTS = ["-p", "axiolid-mesh-arrangement"]

MUTANTS = [
    ("zeros of two signs", B, "                *at += axiolid_core::Vec3::ZERO;\n", "", TESTS),
    ("two that share a side always apart", B, "            if side(&s.corners, apex)? != Sign::Zero {\n", "            if side(&s.corners, apex).is_ok() {\n", TESTS),
    ("overlap in a plane not seen", B, "                parent[a.max(b) as usize] = a.min(b);", "                let _ = (a, b);", TESTS),
    ("corners on a side of one beside not cut", B, "                            cuts[k].at.push(id);", "", TESTS),
    ("points touched not cut", B, "                        [a] if !own.ids.contains(&a) => cuts[k].at.push(a),\n", "", TESTS),
    ("a cut through a point not cut there", B, "                segments.push(Segment { ends: [a, p] });", "", TESTS),
    ("a made corner on the wrong height", B, ".sub(&slope);", ".add(&slope);", TESTS),
    ("cells past a triangle's side", B, "held && sheet.points.orient(a, b, p)? != Sign::Negative", "held && sheet.points.orient(a, b, p).is_ok()", TESTS),
    ("the cell's own triangles not counted", B, "above[k * n + mesh] + step(k, mesh);", "above[k * n + mesh] + 0 * step(k, mesh);", TESTS),
    ("a cell seen from behind taken as from the front", B, "if up_p == up_q {", "if up_p == up_q && false {", TESTS),
    ("a stretch run on over a third cell", B, "                let [(p, up_p), (q, up_q)] = edges[&[a.min(b), a.max(b)]][..] else {", "                let [(p, up_p), (q, up_q), ..] = edges[&[a.min(b), a.max(b)]][..] else {", TESTS),
    ("a corner on the plane forgotten", P, "                out.push(pool.flat(a)?);", "                let _ = pool.flat(a)?;", TESTS),
    ("a side through a corner forgotten", P, "                    _ => {}\n                }\n            }\n            if ways", "                    _ => ways = [true, true],\n                }\n            }\n            if ways", TESTS),
    ("a crossing between the wrong ends", P, "exact(b)?.mul(&ha).sub(&exact(a)?.mul(&hb))", "exact(a)?.mul(&ha).sub(&exact(b)?.mul(&hb))", TESTS),
    ("parted by one of the two only", P, "parted(s, t, axes[0])? || parted(t, s, axes[0])?", "parted(s, t, axes[0])?", TESTS),
    ("an edge fixed where it may not cross", L, "                None => crossed.push_back((a, b)),", "                None => {}", TESTS),
    ("the points inside not found again", O, "            if !other.flat && (0..3).all(same) {", "            if !other.flat && (0..3).all(same) && p[3].sign().is_none() {", TESTS),
    ("points taken for one by their rounding", O, "            if !other.flat && (0..3).all(same) {", "            if !other.flat && ((0..3).all(same) || true) {", TESTS),
    ("the ray through its own cell", W, "        if over.contains(&(index as u32)) {", "        if over.is_empty() {", TESTS),
    ("triangles behind counted", W, "        if side == opposite(way) {", "        if side != Sign::Zero {", TESTS),
    ("the ray straight through a side", W, "                    core::cmp::Ordering::Less => Sign::Negative,", "                    core::cmp::Ordering::Less => Sign::Positive,", TESTS),
    ("out counted as in", W, "if way == Sign::Positive { 1 } else { -1 }", "1", TESTS),
    ("a face kept as it was where the solid is above", X, "Some(([a, c, b], cover(false)))", "Some(([a, b, c], cover(false)))", TESTS),
    ("pieces run on over the cut", X, "                    if there.iter().any(|&(q, _)| others(q) != mine) {", "                    if there.is_empty() {", TESTS),
    ("a surface facing either way", X, "            (_, behind) if behind == cover.up => Place::With,", "            (_, behind) if behind => Place::With,", TESTS),
    ("a boundary taken for a solid", X, "    if sides.values().any(|&n| n != 0) {", "    if sides.values().any(|&n| n > 9) {", TESTS),
    ("the half-space turned", X, "    let up = u.cross(v).dot(normal) > 0.0;", "    let up = u.cross(v).dot(normal) < 0.0;", TESTS),
]

probe_lib.main(MUTANTS, timeout=600, reject_uncompiled=True, baseline=True)
