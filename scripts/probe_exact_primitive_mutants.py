"""Mutation probe for exact primitives (#559).

Each mutant builds a primitive elsewhere or otherwise than the mesh compiler, takes one that is no body, or
ends a cut a rounding past a cone's apex, and must turn a test red.
"""
import probe_lib

P = "crates/execution/compile/src/exact/primitive.rs"
S = "crates/algorithms/construction/brep-boolean/src/split.rs"
TESTS = ["-p", "axiolid-mesh-compile", "--test", "exact_primitive"]

MUTANTS = [
    ("a block on its base", P, "Vec3::Z * (-0.5 * z)", "Vec3::Z * (-0.0 * z)", TESTS),
    ("turns stood on their heads", P, "Mat3::from_cols(Vec3::X, Vec3::Z, -Vec3::Y)", "Mat3::from_cols(Vec3::X, -Vec3::Z, Vec3::Y)", TESTS),
    ("a torus about its tube", P, "Vec3::X * major", "Vec3::X * minor", TESTS),
    ("horn tori taken", P, "if minor >= major {", "if minor > 1e9 * major {", TESTS),
    ("negative sizes taken", P, "value.is_finite() && value > 0.0", "value.is_finite()", TESTS),
    ("tops turned over taken", P, "b.is_finite() && a <= b)", "b.is_finite())", TESTS),
    ("tapered corners in another order", P, "y[k % 4 / 2]", "y[k % 2]", TESTS),
    ("a ruling past the apex", S, "if there(p) { apex } else { p.y }", "if there(p) { p.y } else { p.y }", TESTS),
    ("a ruling to the apex as any other", S, "if there(from) || there(to) {", "if there(from) && there(to) {", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
