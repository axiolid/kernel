"""Mutation probe for form features (#152, ledger row C14).

Each mutant takes a feature for made that is not, gets an extent or a shape wrong, or misnames where
a face comes from, and must turn a test red.
"""
import probe_lib

F = "crates/algorithms/construction/brep-boolean/src/form.rs"
L = "crates/algorithms/construction/brep-boolean/src/lib.rs"
A = "crates/algorithms/construction/brep-boolean/src/assemble.rs"
S = "crates/algorithms/construction/brep-boolean/src/split.rs"
B = "crates/representations/brep/src/lib.rs"
TESTS = ["-p", "axiolid-brep-boolean", "--features", "form", "--test", "form"]

MUTANTS = [
    ("a covered mouth taken", F, "        return Err(FormError::Covered);", "        let _ = FormError::Covered;", TESTS),
    ("a side the body does not close taken", F, "Some(Role::Open)", "None", TESTS),
    ("a boss in the air taken", F, "    if solid.topology().solids().len() > body.topology().solids().len() {\n        return Err(FormError::Missed);", "    if solid.topology().solids().is_empty() {\n        return Err(FormError::Missed);", TESTS),
    ("the next wall not looked for", F, "Some(next) => end.midpoint(next.0),", "Some(next) => end + 10.0 * next.0,", TESTS),
    ("through ends at the far face", F, "Ok((lo - room, hi + room))", "Ok((lo - room, 0.9 * hi + 0.0 * room))", TESTS),
    ("a cone by its whole angle", F, "Ok((0.5 * angle).tan())", "Ok(angle.tan())", TESTS),
    ("a rib beside its plane", F, "(-0.5 * self.thickness)", "(20.0 * self.thickness)", TESTS),
    ("a path behind itself taken", F, "        if side == 0.0 ||", "        if side == 0.0 && ", TESTS),
    ("a left-handed frame taken", F, "|| axes.determinant() < 0.0", "|| axes.determinant() == 0.0", TESTS),
    ("operands swapped in the sources", L, "operand: if first {", "operand: if !first {", TESTS),
    ("cavities' faces not told", A, "            told(void);", "            let _ = void;", TESTS),
    ("cavities lost with their solid", B, "std::iter::once(&solid.outer).chain(&solid.voids)", "std::iter::once(&solid.outer).chain(&solid.voids[..0])", TESTS),
    ("a line there and back taken for a region (#553)", S, "area > 0.0 && !there_and_back(walk)", "area > 0.0", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
