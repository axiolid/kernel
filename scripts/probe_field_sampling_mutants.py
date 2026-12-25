"""Mutation probe for sampling a field row by row (#210).

Each mutant leaves out a cell a triangle is met at, puts rows in a wrong place or miscounts a crossing beyond the bounds, and must turn the comparison
with the reference red.

Not probed: the cell and the row more on either side, which stand for rounding no test brings about.
"""
import probe_lib

K = "crates/algorithms/sampled/field/src/sample.rs"
TESTS = ["-p", "axiolid-field-ops", "--test", "sampling_parity"]
THREADS = ["-p", "axiolid-field-ops", "--features", "parallel", "--test", "sampling_parity"]

MUTANTS = [
    ("sides met only on their lines", K, "(Even::new(grid, size, value), -limit)", "(Even::new(grid, size, value), limit)", TESTS),
    ("a side that falls bounds the row on the left", K, "if side.along_x > 0.0 {", "if side.along_x != 0.0 {", TESTS),
    ("a row beside a side along it met", K, "                if gap > side.rounding {\n                    return 0..0;\n                }\n", "                return 0..0;\n", TESTS),
    ("the plan's rows by two corners", K, "    for k in 0..3 {\n        let [(a, la)", "    for k in 0..2 {\n        let [(a, la)", TESTS),
    ("a plane's crossing beside the triangle counted", K, "        if matches!(met, Containment::Outside) {\n            return;\n        }\n        if w < grid.low || w > grid.high {\n            self.evidence.out_of_bounds_hits += 1;\n            return;\n        }\n", "        if w < grid.low || w > grid.high {\n            self.evidence.out_of_bounds_hits += 1;\n            return;\n        }\n        if matches!(met, Containment::Outside) {\n            return;\n        }\n", ["-p", "axiolid-field-ops", "--test", "coverage"]),
    ("rows of a later part numbered from the first", K, "made.push((y, row(first + y)));", "made.push((y, row(y)));", THREADS),
    ("rows in the order they are made", K, "        out[y] = Some(row);\n", "        let _ = y;\n        let free = out.iter().position(Option::is_none);\n        out[free.unwrap_or(0)] = Some(row);\n", THREADS),
    ("a field over its budget given", K, "if stored > budget.max_intervals {", "if false {", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
