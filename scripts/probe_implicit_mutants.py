"""Mutation probe for meshing smooth surfaces (#153, ledger row E6).

Each mutant misses a triangle over a bound, a part of the surface or a refusal, and must turn a test
red.
"""
import probe_lib

I = "crates/algorithms/discrete/tetrahedralize/src/implicit.rs"
TESTS = ["-p", "axiolid-tetrahedralize", "--test", "implicit"]

MUTANTS = [
    ("the radius not bounded", I, "(radius / self.size.radius)", "(0.2 * radius / self.size.radius)", TESTS),
    ("the angle not bounded", I, "self.size.angle.sin() / sine", "0.5 * self.size.angle.sin() / sine", TESTS),
    ("the deviation not bounded", I, "distance(place) / self.size.deviation", "distance(place) / self.size.deviation / 4.0", TESTS),
    ("inside and outside swapped", I, "            Ok(value < 0.0)", "            Ok(value > 0.0)", TESTS),
    ("the root left half found", I, "        while inside.distance(outside) > self.near {", "        while inside.distance(outside) > 1e6 * self.near {", TESTS),
    ("a surface that leaves the box taken", I, "                if there && rim {", "                if there && rim && n[0] == 0 {", TESTS),
    ("searched too coarsely for small parts", I, "    let count = (long / radius)", "    let count = (0.25 * long / radius)", TESTS),
    ("points not counted", I, "        if self.all.points().len() >= most {", "        if most == 0 {", TESTS),
    ("triangles turned inward", I, "[[b, c, d], [a, d, c], [a, b, d], [a, c, b]]", "[[b, d, c], [a, c, d], [a, d, b], [a, b, c]]", TESTS),
    ("the faces beside new cells not asked", I, "                    self.ask(next, back)?;", "                    let _ = (next, back);", TESTS),
    ("nearly flat cells by rounded numbers", I, "abs() > 1e-4 * long", "abs() > 0.0 * long", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
