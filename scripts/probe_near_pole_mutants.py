"""Mutation probe for cuts that pass a pole within microns (#528).

Each mutant refuses a depth the sweeps cover, reports nothing where the
tolerance was used, or welds what a pole keeps apart, and must turn a test red.
"""
import probe_lib

B = "crates/algorithms/construction/brep-boolean/src/"
L, R, C, S = B + "lib.rs", B + "report.rs", B + "consistency.rs", B + "split.rs"
M = "crates/algorithms/query/measure/src/exact_face.rs"
TESTS = ["-p", "axiolid-brep-boolean", "-p", "axiolid-evaluate", "--release", "--test", "cone_apex",
         "--test", "poles", "--test", "section_beside_pole", "--test", "curved", "--test", "quadrics"]

MUTANTS = [
    ("no cut that admits a residue", L, "if session.retry_admitting_residues(tolerance) => {", "if session.retry_admitting_residues(tolerance) && false => {"),
    ("a residue admitted by every cut", R, "s.borrow().as_ref().is_some_and(|s| s.admits_residues)", "s.borrow().as_ref().is_some_and(|s| s.admits_residues || true)"),
    ("a residue admitted and not said", C, "        && report::near(ToleranceDecisionKind::IncidentPoint, residue, tolerance);", "        && residue <= tolerance.linear();"),
    ("a stretch never measured from its own line", M, "strip.under_split(piece, a, b, reference)?", "return Err(crate::exact::NOT_CONVERGED)"),
    ("the strip between the lines left out", M, "            *slot += value;\n        }\n        Ok(sums)", "            *slot += 0.0 * value;\n        }\n        Ok(sums)"),
    ("ends a turn apart kept apart", S, "                && turned(p, *q)?", "                && turned(p, *q)? && false"),
    ("a weld about a pole not said", S, "                && report::near(ToleranceDecisionKind::MergedPoints, gap, tolerance)\n            {", "                && gap <= tolerance.linear()\n            {"),
    ("ends at the pole itself joined", S, "            if !near || away(end.y) * sv.length() <= report::rounding() {", "            if !near {"),
    ("ends far from a pole joined", S, "            let near = away(end.y) * sv.length() <= reach && su.length() <= reach;", "            let near = away(end.y) * sv.length() <= Scalar::MAX;"),
    ("ends across the seam joined", S, "if poles.is_empty() || (p.x - q.x).abs() >= PI {", "if poles.is_empty() {"),
    ("a lone end left beside the pole", S, "        if !met || taken {", "        if taken {"),
    ("ends that meet sent to the pole", S, "        if !met || taken {", "        if met || !met || taken {"),
    ("a corner beside the pole passed over", S, " || corners.iter().any(beside);", ";"),
    ("a section's end not found past its last cell", "crates/algorithms/parametric/evaluate/src/curve.rs", "                    Some((distance, t)) if distance <= linear => Ok(t),", "                    Some((distance, t)) if distance < 0.0 => Ok(t),"),
    ("an end found however far off", "crates/algorithms/parametric/evaluate/src/curve.rs", "                    Some((distance, t)) if distance <= linear => Ok(t),", "                    Some((_, t)) => Ok(t),"),
]

probe_lib.main([(*m, TESTS) for m in MUTANTS], timeout=2400, reject_uncompiled=True, baseline=True)
