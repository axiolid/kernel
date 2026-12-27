"""Mutation probe for sampling a field row by row (#210) and for masks (#21).

Each mutant leaves out a cell a triangle is met at, puts rows in a wrong place or miscounts a crossing beyond the bounds, and must turn the comparison
with the reference red. The masks' are compared with the disc cell by cell.

Not probed: the cell and the row more on either side, which stand for rounding no test brings about.
"""
import probe_lib

K = "crates/algorithms/sampled/field/src/sample.rs"
M = "crates/algorithms/sampled/field/src/morphology.rs"
MASKS = ["-p", "axiolid-field-ops", "--test", "morphology"]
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
    ("a field of single hits over its budget given", K, "                if stored > budget.max_intervals {", "                if false {", TESTS + ["budget"]),
    ("a field of many hits over its budget given", K, "            if stored > budget.max_intervals {\n                return Err(LayeredFieldError::SampleBudgetExceeded);\n            }\n            cells", "            if false {\n                return Err(LayeredFieldError::SampleBudgetExceeded);\n            }\n            cells", TESTS + ["budget"]),
    ("cells asked together numbered from the first", K, "self.hits.push((first + k, SurfaceHit::new(w, facing)));", "self.hits.push((cells.start + k, SurfaceHit::new(w, facing)));", TESTS),
    ("a contact with one side only counted", K, "a.abs().min(b.abs()).min(c.abs())", "a.abs().min(b.abs())", TESTS),
    ("the cells' middles taken for their corners", K, "((first + k) as Scalar + 0.5)", "((first + k) as Scalar)", TESTS),
    ("the disc's half-width left out", M, "*found |= way <= half;", "*found |= way < half;", MASKS),
    ("a row grows to one side only", M, "        *out = way.min(*out);", "        *out = way;", MASKS),
    ("beyond a row's end taken for set", M, "    let outside = if wanted { u32::MAX } else { 0 };", "    let outside = u32::MAX - u32::from(wanted && !wanted);", MASKS),
    ("beyond the first and last row taken for set", M, "                        found.fill(true);\n", "", MASKS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
