"""Mutation probe for exact profiles along chains (#122, ledger row C5).

Each mutant lays the profile or a bend's axis elsewhere, keeps a cap where pieces meet, or takes an arc
whose walls twist, and must turn a test red.
"""
import probe_lib

F = "crates/execution/compile/src/exact/fixed_reference.rs"
X = "crates/algorithms/construction/construct/src/extrude_exact.rs"
TESTS = ["-p", "axiolid-mesh-compile", "--test", "exact_profile_chain"]

MUTANTS = [
    ("profiles turned over", F, "let y = along.cross(x);", "let y = x.cross(along);", TESTS),
    ("bends to the right taken to the left", F, "let axis = axis * angle.signum();", "let axis = axis * angle.signum().abs();", TESTS),
    ("the axis on the other side", F, "let to = centre - start;", "let to = start - centre;", TESTS),
    ("references a hair off not told", F, "read = read.max(reach * u.abs().min(v.abs()));", "read = read.max(0.0 * reach * u.abs().min(v.abs()));", TESTS),
    ("caps kept where pieces meet", F, "(v.position - at).dot(along).abs() <= tolerance.linear()", "(v.position - at).dot(along).abs() < 0.0", TESTS),
    ("loops left open", F, "path.closed || last.end_point().distance(first.start_point()) <= tolerance.linear()", "path.closed || last.end_point().distance(first.start_point()) <= -1.0", TESTS),
    ("hollow circles filled", X, "Profile::Circle(circle) if circle.thickness.is_some() => {", "Profile::Circle(circle) if circle.thickness.is_some_and(|t| t > 1.0) => {", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
