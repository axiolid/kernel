"""Mutation probe for hatching a region with a family of lines (#139, ledger row C20).

Each mutant counts a line past a corner on two sides or none, misplaces a stroke's end, cuts an
arc as its chord or on its other side, or shifts the pattern. Each must turn `tests/hatch.rs`
red, whose oracle is the angle the boundary sweeps round a point.
"""
import probe_lib

H = "crates/algorithms/planar/overlay/src/hatch.rs"
TESTS = ["-p", "axiolid-overlay", "--release", "--test", "hatch"]

MUTANTS = [
    ("a corner on a line on neither side", H,
     "                    spans.push((low + 1, high, edge));", "                    spans.push((low + 1, high.max(low + 1) - i64::from(high > low + 1), edge));"),
    ("the lower end's line counted too", H,
     "                    spans.push((low + 1, high, edge));", "                    spans.push((low, high, edge));"),
    ("a corner's line by rounding alone", H,
     "        while !past(line)? {\n            line -= 1.0;\n        }\n        while past(line + 1.0)? {",
     "        while !past(line)? && line.is_nan() {\n            line -= 1.0;\n        }\n        while past(line + 1.0)? && line.is_nan() {"),
    ("a line taken beyond the corner it runs through", H,
     "side == Sign::Zero || (side", "side != Sign::Zero && (side"),
    ("lines that step the other way", H,
     "(side == Sign::Positive) == (self.turn > 0.0)", "(side == Sign::Positive)"),
    ("an arc cut as its chord", H,
     "        if from.is_straight() || chord == Vec2::ZERO {", "        if true || from.is_straight() || chord == Vec2::ZERO {"),
    ("an arc that never turns back", H,
     "            if round > 0.0 && round < sweep.abs() {", "            if false && round > 0.0 && round < sweep.abs() {"),
    ("an arc met on its other side", H,
     "self.along * if ahead { half } else { -half }", "self.along * if ahead { -half } else { half }"),
    ("an arc's centre on the wrong side", H,
     "chord.perp() * ((1.0 - bulge * bulge) / (4.0 * bulge))", "chord.perp() * ((bulge * bulge - 1.0) / (4.0 * bulge))"),
    ("a shared edge read either way", H,
     "                let (a, b) = if (a.x, a.y) <= (b.x, b.y) {",
     "                let (a, b) = if true || (a.x, a.y) <= (b.x, b.y) {"),
    ("strokes not joined across a shared edge", H,
     "        while k + 1 < met.len() && met[k].line == end.line && met[k].along == end.along {", "        while false && k + 1 < met.len() {"),
    ("strokes joined across a gap", H,
     "met[k].line == end.line && met[k].along == end.along {", "met[k].line == end.line {"),
    ("a pattern that starts at the region", H,
     "        let first = (from.along / self.period).floor();", "        let first = (from.along / self.period).ceil();"),
    ("a pattern without the step along the lines", H,
     "            along: self.along.dot(at - start),", "            along: self.along.dot(at - self.family.origin),"),
    ("a dash past the region", H,
     "let (low, high) = (start.max(from.along), end.min(to.along));", "let (low, high) = (start.max(from.along), end);"),
    ("a dot left out", H, "                if low < high || dot {", "                if low < high || (dot && false) {"),
    ("strokes past the limit", H, "            if out.len() >= limit {", "            if out.len() > limit {"),
    ("lines counted without a limit", H,
     "    if meetings / 2 > limit as u64 {", "    if meetings / 2 > (limit as u64) << 40 {"),
    ("a step along the lines taken", H,
     "        if along == Vec2::ZERO || turn == 0.0 || !turn.is_finite() {", "        if along == Vec2::ZERO || turn.is_nan() {"),
    ("an odd pattern taken", H,
     "dashes.len().is_multiple_of(2) && ", ""),
]

probe_lib.main(MUTANTS, tests=[TESTS], timeout=300, reject_uncompiled=True, baseline=True)
