"""Mutation probe for sections on the binary64 grid (#435, ADR 0100).

Each mutant breaks one step of `crates/algorithms/reference/src/section/
settle.rs`: what counts as clear of an edge, what rounding changed, the classes
netted, the vertices a ring keeps, the chains read off the rings of a cut or
followed along a sheet, or a count. `tests/section_grid.rs` (independent
checks of whole sections in turned frames) or `section_request.rs` must fail.

Not listed, as equivalent: the plain-arithmetic check that nothing is close
(`Woven::clear`) never holding. It only saves the exact stage, which then finds
the same.
"""
import probe_lib

S = "crates/algorithms/reference/src/section/settle.rs"
P = "crates/algorithms/reference/src/section/plane_points.rs"
TESTS = ["-p", "axiolid-reference", "--test", "section_grid", "--test", "section_request"]

MUTANTS = [
    ("everything clear of everything", S,
     "                if beside && along.perp_dot(p - a).abs() <= apart {", "                if beside && along.perp_dot(p - a).abs() < 0.0 {", TESTS),
    ("a clearance below the rounding", S,
     "        let near = 16.0 * f64::EPSILON * largest;", "        let near = 0.01 * f64::EPSILON * largest;", TESTS),
    ("bent edges taken for straight", S,
     "        Ok((bent, changed || bent > 0))", "        Ok((bent, changed))", TESTS),
    ("vertices that meet not noticed", S,
     "changed |= !exact.same(known, node)?", "changed |= exact.same(known, node)?", TESTS),
    ("the cut of touching bodies netted as one", S,
     "    for group in &cut.nested.groups {", "    let all: Vec<Vec<usize>> = vec![(0..cut.transversal).collect()];\n    for group in &all {", TESTS),
    ("the regions of both sides cut twice", S,
     "        if group[0] >= cut.transversal {", "        if group[0] == usize::MAX {", TESTS),
    ("a ring loses its own straight vertices", S,
     "            .is_ok_and(|point| own.contains(&place(point)))", "            .is_ok_and(|point| own.contains(&place(point)) && false)", TESTS),
    ("a ring keeps every vertex on it", S,
     "            .is_ok_and(|point| own.contains(&place(point)))", "            .is_ok_and(|point| own.contains(&place(point)) || true)", TESTS),
    ("a region's edge taken for a cut segment", S,
     "                if !is_cut {", "                if !is_cut && false {", TESTS),
    ("a chain not ended where the region goes on", S,
     "                run.push(ends(half_edge)[0]);\n", "", TESTS),
    ("collapsed chains not counted", S,
     "    out.snapping.collapsed_chains += gone.count();\n", "    let _ = gone.count();\n", TESTS),
    ("collapsed regions not counted", S,
     "                out.snapping.collapsed_regions += usize::from(region_gone);\n", "", TESTS),
    ("a spur of a sheet's chain kept as a loop", S,
     "            if ring.len() > 2 {", "            if ring.len() > 1 {", TESTS),
    ("both-region output not among the cut regions", S,
     "    out.cut.extend(both);\n", "    drop(both);\n", TESTS),
    ("the regions left in the order they were traced", S,
     "        sides.then_with(|| sequence_order(&left.outer, &right.outer))", "        sides.then_with(|| sequence_order(&right.outer, &left.outer))", TESTS),
    ("one frame axis measured along the other", P,
     "            along(&self.local[1]),", "            along(&self.local[0]),", TESTS),
    ("no displacement reported", S,
     "        if !exact.on_grid(node)? {", "        if exact.on_grid(node)? {", TESTS),
]

probe_lib.main(MUTANTS, timeout=900, reject_uncompiled=True, baseline=True)
