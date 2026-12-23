"""Mutation probe for the closed form of a plane along a plane section (#521).

Two planes on a cone or a cylinder meet it where their line does, in a quadratic
(`conic_roots.rs`). A root may be reported or left out only where it is certain; anything
else goes to the Rolle chain. Each mutant gets the quadratic, the place of a root on the
stretch or one refusal wrong, and must turn a unit test red, which compare it with the
chain on random sections and with closed forms past an apex.
"""
import probe_lib

C = "crates/algorithms/parametric/nurbs/src/conic_roots.rs"
UNIT = ["-p", "axiolid-nurbs", "--lib", "conic_roots"]

MUTANTS = [
    ("a cone's planes read from its reference circle, not its apex", C,
     "            e: wide(d[0]).add(wide(d[1]).mul(apex)).scale(-1.0),",
     "            e: wide(d[0]).scale(-1.0),"),
    ("a harmonic that changes along a cylinder accepted", C,
     "return (a[1].abs() <= pad && b[1].abs() <= pad).then(",
     "return true.then("),
    ("a cone's harmonic not checked against its radius", C,
     "expected.meets(wide(x[0])).then_some(from_slope)",
     "Some(from_slope)"),
    ("coefficients taken as exact", C,
     "        let wide = |x: Scalar| I::around(x, pad);",
     "        let wide = |x: Scalar| I::point(x);"),
    ("a curve with a bridge taken", C,
     "    if own.cells.iter().any(|cell| cell.bridge.is_some()) {",
     "    if false {"),
    ("an elliptic cone taken for a round one", C,
     "    if carrier.x_radius != carrier.y_radius && s != 0.0 {",
     "    if false {"),
    ("parallel planes left to the chain", C,
     "        return apart(&first, &second, far)?.then(Vec::new);",
     "        let _ = far;\n        return None;"),
    ("planes parallel to rounding always apart", C,
     "    Some(gap.excludes_zero() && gap.lo.abs().min(gap.hi.abs()) > 2.0 * tilt * far)",
     "    let _ = (gap, tilt, far);\n    Some(true)"),
    ("the tilt of nearly parallel planes left out", C,
     "gap.lo.abs().min(gap.hi.abs()) > 2.0 * tilt * far)",
     "2.0 * tilt * far >= 0.0)"),
    ("a discriminant of no certain sign read", C,
     "a.is_finite() && discriminant.excludes_zero()) {",
     "a.is_finite()) {"),
    ("the smaller of the two sums taken first", C,
     "    let sum = if b.mid() >= 0.0 {",
     "    let sum = if b.mid() < 0.0 {"),
    ("the second root dropped", C,
     "        Some(far) => {\n            if let Some(at) = place(carrier, own, line(q0, t, far))? {",
     "        Some(far) => {\n            if let Some(at) = place(carrier, own, line(q0, t, far))?.filter(|_| false) {"),
    ("a line along a ruling always missing elsewhere", C,
     "            if other.is_nan() || other <= 2.0 * height {",
     "            if false {"),
    ("a line along a ruling always refused", C,
     "            if other.is_nan() || other <= 2.0 * height {",
     "            if true {"),
    ("roots out of order", C,
     "    found.sort_by(Scalar::total_cmp);",
     "    found.sort_by(|a, b| b.total_cmp(a));"),
    ("a stretch longer than a turn read", C,
     "    if last - first > TAU + PLACED {",
     "    if false {"),
    ("a root read on its first turn only", C,
     "    let turn = ((first - angle) / TAU).floor();",
     "    let turn = 0.0;"),
    ("a root off the free range taken at its end", C,
     "            if free < lo - free_error || free > hi + free_error {",
     "            if false {"),
    ("a root's own error past an end left out", C,
     "            if free < lo - free_error || free > hi + free_error {",
     "            if free < lo + 1e-9 || free > hi - 1e-9 {"),
    ("every point at a free value on the curve", C,
     "            if miss <= 4.0 * slack {",
     "            if true {"),
    ("a point near the curve taken as off it", C,
     "            if miss <= APART * scale + 16.0 * slack {",
     "            if false {"),
    ("a place of any error taken", C,
     "            if slack.is_nan() || slack > PLACED * scale {",
     "            if false {"),
    ("a direction of any width taken", C,
     "    if width > PLACED {",
     "    if false {"),
    ("the parameter read without the cell's direction", C,
     "                    (inside - cell.from) / span",
     "                    (inside - lo) / span.abs()"),
]

probe_lib.main(MUTANTS, tests=UNIT, timeout=900, reject_uncompiled=True, baseline=True)
