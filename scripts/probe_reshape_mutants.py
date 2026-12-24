"""Mutation probe for offsets, shells and drafts (#123, ledger rows C12 and C13).

Each mutant moves or leans a face wrongly, loses a corner or edge, or takes a solid that has no room,
and must turn a test red.
"""
import probe_lib

R = "crates/algorithms/construction/brep-boolean/src/reshape.rs"
X = "crates/algorithms/construction/brep-boolean/src/split.rs"
TESTS = ["-p", "axiolid-brep-boolean", "--features", "form", "--test", "reshape"]

MUTANTS = [
    ("hollow faces moved the wrong way", R, "        let by = if self.out { by } else { -by };", "        let by = if self.out { by } else { by };", TESTS),
    ("a cone moved along its axis", R, "radius: c.radius + by / c.semi_angle.cos()", "radius: c.radius + by", TESTS),
    ("open faces kept shut", R, "            thickness\n        } else {\n            -thickness", "            -thickness\n        } else {\n            -thickness", TESTS),
    ("walls leaned the wrong way", R, "let z = n * cos + pull * (sin * outward);", "let z = n * cos - pull * (sin * outward);", TESTS),
    ("a hole leaned as a pin", R, "axis.dot(pull).signum() * if self.out { -1.0 } else { 1.0 }", "axis.dot(pull).signum() * if self.out { -1.0 } else { -1.0 }", TESTS),
    ("the plane that stays not kept", R, "p.frame.origin + pull * (neutral - p.frame.origin).dot(pull)", "p.frame.origin + pull * (0.5 * (neutral - p.frame.origin).dot(pull))", TESTS),
    ("corners between smooth faces let go", R, "                add((p - from).dot(way), way);", "                add(0.0 * (p - from).dot(way), way * 0.0);", TESTS),
    ("edges that turned over taken", R, "                if (to - from).dot(tangent) <= 0.0 {", "                if (to - from).dot(tangent) == 7.0 {", TESTS),
    ("a solid that runs through itself taken", R, "s.face_a != s.face_b && !(s.along_a && s.along_b)", "s.face_a != s.face_b && s.along_a && !s.along_a", TESTS),
    ("a seam left on one side", R, "if round { turns(now.x, then.x) } else { 0.0 }", "if round { 0.0 * turns(now.x, then.x) } else { 0.0 }", TESTS),
    ("a whole circle's way by rounding", X, "uv(tb, uv(0.5 * (t0 + t1), a)?)?", "uv(tb, a + Vec2::new(-1e-9, 0.0))?", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
