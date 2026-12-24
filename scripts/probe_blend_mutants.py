"""Mutation probe for fillets and chamfers (#121, ledger rows C10 and C11) and for the readings of
surfaces that touch, on which they rest.

Each mutant makes a blend of the wrong size or place, takes one that does not fit, or reads a touch as
a crossing, and must turn a test red.
"""
import probe_lib

F = "crates/algorithms/construction/brep-boolean/src/blend.rs"
U = "crates/algorithms/construction/brep-boolean/src/support.rs"
X = "crates/algorithms/construction/brep-boolean/src/section.rs"
C = "crates/algorithms/construction/brep-boolean/src/contact.rs"
L = "crates/algorithms/construction/brep-boolean/src/lib.rs"
TESTS = ["-p", "axiolid-brep-boolean", "--features", "form", "--test", "blend"]
SECTION = ["-p", "axiolid-brep-boolean", "--lib", "section::"]
APEX = ["-p", "axiolid-brep-boolean", "--test", "cone_apex"]
FAR = ["-p", "axiolid-brep-boolean", "--test", "tangent_contact"]
ZERO = ["-p", "axiolid-mesh-compile", "--test", "exact_tangent_hole"]
UNIT = ["-p", "axiolid-brep-boolean", "--lib", "contact::"]

MUTANTS = [
    ("a tool's side that shows taken", F, "        if tags.contains(&Tag::Side) {", "        if tags.is_empty() {", TESTS),
    ("a blend past its face taken", F, "                if !joined {", "                if !joined && tags.is_empty() {", TESTS),
    ("smooth chains not followed", F, "            waiting.extend(around.goes_on(&along, end));", "            let _ = end;", TESTS),
    ("convex and concave mixed", F, "met.iter().any(|o| o.convex != along.convex)", "met.iter().any(|o| o.convex != along.convex && met.is_empty())", TESTS),
    ("hollow edges cut", F, "let operator = if along.convex {", "let operator = if along.convex || true {", TESTS),
    ("blends in a corner not mitred", F, "[other] if along.centre.is_some() =>", "[other] if along.centre.is_none() =>", TESTS),
    ("corners left without a ball", F, "    for ball in around.balls(&chosen)? {", "    for ball in around.balls(&chosen[..0])? {", TESTS),
    ("the ball on the wrong side of an arc", F, "out.length() + radius * out.dot(towards).signum()", "out.length() - radius * out.dot(towards).signum()", TESTS),
    ("an edge run on into a wall", F, "        let on = solid != along.convex || mitre.is_some();", "        let on = true;", TESTS),
    ("a touching torus traced", U, "    (far.abs() - radius).abs() <= residue\n}", "    (far.abs() - radius).abs() <= -residue\n}", TESTS),
    ("tubes that go on traced", X, "if reads && crate::support::go_on(", "if !reads && crate::support::go_on(", TESTS),
    ("equal pipes not told", U, "    (off <= hair_of(a, b)).then_some(ellipses)", "    (off <= -hair_of(a, b)).then_some(ellipses)", TESTS),
    ("ellipses not cut where they cross", X, "                    cuts.extend([quarter, 3.0 * quarter]);", "                    let _ = quarter;", TESTS),
    ("two crossings kept where a curve touches", X, "    Ok(on.then_some(middle))", "    Ok((on && a > b + 1e9).then_some(middle))", TESTS),
    ("an ellipse along an edge not told", X, "            Ok(along((a.frame.origin - b.frame.origin).length() + turned))", "            Ok(along(1.0 + (a.frame.origin - b.frame.origin).length() + turned))", SECTION),
    ("an arc cut beside the ruling", C, "    [foot - way * half, foot + way * half]", "    [foot, foot + way * half]", UNIT),
    ("the mitre's block too small", F, "(self.size() + far) / slant", "(self.size() + far)", TESTS),
    ("a short piece at an angle dropped", X, "one.cross(two).length() <= 1e-3 &&", "one.cross(two).length() <= 2.0 &&", APEX),
    ("touches read by the report's rounding, far out", U, "    128.0 * Scalar::EPSILON * at.abs().max_element().max(1.0)", "    crate::report::rounding().max(128.0 * Scalar::EPSILON * at.abs().max_element().max(1.0))", FAR),
    ("touches read at zero tolerance", X, "    tolerance.linear() > 0.0 && tolerance.angular() > 0.0\n}", "    tolerance.linear() >= 0.0\n}", ZERO),
]

probe_lib.main(MUTANTS, timeout=400, reject_uncompiled=True, baseline=True)
