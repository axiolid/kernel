"""Mutation probe for cuts that pass a pole within microns (#528), and section ends
read apart within the tolerance (#529).

Each mutant refuses a depth the sweeps cover, reports nothing where the
tolerance was used, or welds what a pole keeps apart, and must turn a test red.
"""
import probe_lib

B = "crates/algorithms/construction/brep-boolean/src/"
L, R, C, S = B + "lib.rs", B + "report.rs", B + "consistency.rs", B + "split.rs"
M = "crates/algorithms/query/measure/src/exact_face.rs"
TESTS = ["-p", "axiolid-brep-boolean", "-p", "axiolid-evaluate", "--release", "--lib", "--test", "cone_apex",
         "--test", "poles", "--test", "section_beside_pole", "--test", "curved", "--test", "quadrics",
         "--test", "split_faces", "--test", "openings"]
COMPILE = ["-p", "axiolid-mesh-compile", "--release", "--lib", "--test", "boolean_deviation", "--",
           "ring_groove", "loops_close"]

MUTANTS = [
    ("no cut that admits a residue", L, "                && session.retry_reading_what_is_refused(tolerance) =>", "                && session.retry_reading_what_is_refused(tolerance) && false =>"),
    ("a residue admitted by every cut", R, "s.borrow().as_ref().is_some_and(|s| s.reads_what_is_refused)", "s.borrow().as_ref().is_some_and(|s| s.reads_what_is_refused || true)"),
    ("a residue admitted and not said", C, "        && report::near(ToleranceDecisionKind::IncidentPoint, residue, tolerance);", "        && residue <= tolerance.linear();"),
    ("a stretch never measured from its own line", M, "strip.under_split(piece, a, b, reference)?", "return Err(crate::exact::NOT_CONVERGED)"),
    ("the strip between the lines left out", M, "            *slot += value;\n        }\n        Ok(sums)", "            *slot += 0.0 * value;\n        }\n        Ok(sums)"),
    ("ends joined by every cut", S, "    if report::reads_what_is_refused() {\n        join", "    if true {\n        join"),
    ("loose ends left loose", S, "            if !pieces[index].1 || met[loose] != 1 {", "            if true {"),
    ("ends that meet joined too", S, "            if !pieces[index].1 || met[loose] != 1 {", "            if !pieces[index].1 {"),
    ("a join not said", S, "                report::near(ToleranceDecisionKind::MergedPoints, gap, tolerance);\n                met[i] += 1;", "                met[i] += 1;"),
    ("ends joined at the pole itself", S, "PI * reach && (!at_pole || off.x <= 1e-7)", "PI * reach"),
    ("ends joined across the seam", S, "                if off.x < PI && along.x", "                if along.x"),
    ("the first vertex in reach, not the nearest", S, "nearest.is_some_and(|(best, _)| gap >= best)", "nearest.is_some()"),
    ("a loop's gap at the larger rate", "crates/execution/compile/src/deviation/boolean.rs", "Vec2::new(bounds.du * step.x, bounds.dv * step.y).length()", "bounds.du.max(bounds.dv) * step.length()"),
    ("a lone end left beside the pole", S, "        if alone || taken {", "        if taken {"),
    ("ends that meet sent to the pole", S, "        let alone = !met && (", "        let alone = (met || !met) && ("),
    ("a corner beside the pole passed over", S, " || corners.iter().any(beside);", ";"),
    ("a section's end not found past its last cell", "crates/algorithms/parametric/evaluate/src/curve.rs", "                    Some((distance, t)) if distance <= linear => Ok(t),", "                    Some((distance, t)) if distance < 0.0 => Ok(t),"),
    ("an end found however far off", "crates/algorithms/parametric/evaluate/src/curve.rs", "                    Some((distance, t)) if distance <= linear => Ok(t),", "                    Some((_, t)) => Ok(t),"),
]

probe_lib.main([(*m, COMPILE if m[1].startswith("crates/execution") else TESTS) for m in MUTANTS], timeout=2400, reject_uncompiled=True, baseline=True)
