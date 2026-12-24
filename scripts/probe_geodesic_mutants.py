"""Mutation probe for shortest ways over meshes (#130, ledger row D11).

Each mutant loses a window or a bend, takes a way for shorter than it is, or misplaces a path, and must
turn a test red.
"""
import probe_lib

G = "crates/algorithms/query/measure/src/geodesic.rs"
TESTS = ["-p", "axiolid-measure", "--test", "geodesic"]

MUTANTS = [
    ("ways do not bend at a boundary", G, "            bends[corners[s]] = true;\n            bends[corners[next(s)]] = true;", "            let _ = s;", TESTS),
    ("ways do not bend at a saddle", G, "t > core::f64::consts::TAU + 1e-10", "t > 100.0 * core::f64::consts::TAU", TESTS),
    ("windows dropped too soon", G, "one + 1e-12 * (one + long) < other", "0.9 * one < other", TESTS),
    ("the far side of a corner dropped", G, "(to_left, to_right) = (passes <= there, passes >= there);", "(to_left, to_right) = (passes >= there, passes <= there);", TESTS),
    ("windows as near dropped by rounding", G, "other + 1e-12 * (other + long) < far", "other < far", TESTS),
    ("lines that miss a side sent to its near end", G, "            } else {\n                corner\n            }", "            } else {\n                long - corner\n            }", TESTS),
    ("the source on the wrong side", G, "Point2::new(long - apex.x, -apex.y)", "Point2::new(apex.x, -apex.y)", TESTS),
    ("a path that crosses edges elsewhere", G, "let share = x / self.net.long[w.side];", "let share = 1.0 - x / self.net.long[w.side];", TESTS),
    ("the reach not kept", G, "**d > reach", "**d > 1e9 * reach", TESTS),
    ("edges of three triangles taken", G, "return Err(GeodesicError::NotManifold { triangle });", "let _ = GeodesicError::NotManifold { triangle };", TESTS),
]

probe_lib.main(MUTANTS, timeout=200, reject_uncompiled=True, baseline=True)
