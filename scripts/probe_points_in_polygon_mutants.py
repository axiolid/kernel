"""Mutation probe for points in polygons (#548).

Each mutant counts a crossing wrongly, misses an edge or takes a ring that is no polygon, and must
turn a test red.
"""
import probe_lib

W = "crates/algorithms/planar/triangulate/src/within.rs"
TESTS = ["-p", "axiolid-triangulate", "--test", "within"]

MUTANTS = [
    ("a corner on the ray counted twice", W, "(a.y > p.y) != (b.y > p.y)", "(a.y >= p.y) != (b.y > p.y)", TESTS),
    ("points on an edge left out", W, "                return true;\n            }\n            odd ^= across", "                return false;\n            }\n            odd ^= across", TESTS),
    ("the wrong side of an edge", W, "(turn == Sign::Positive) == (b.y > a.y)", "(turn == Sign::Positive) != (b.y > a.y)", TESTS),
    ("edges to the right not counted", W, "                odd ^= across;\n                continue;", "                continue;", TESTS),
    ("an edge in its first strip only", W, "strip(s.lo().y)..=strip(s.hi().y)", "strip(s.lo().y)..=strip(s.lo().y)", TESTS),
    ("neighbours' corner taken for a crossing", W, "a.next != b.corner && b.next != a.corner", "a.next != b.corner", TESTS),
    ("rings that touch themselves taken", W, "                Meet::Touch => a.ring == b.ring", "                Meet::Touch => a.ring != b.ring && a.ring == b.ring", TESTS),
    ("edges along each other taken", W, "        } else {\n            Meet::Cross\n        };", "        } else {\n            Meet::Apart\n        };", TESTS),
    ("crossings looked for too near", W, "if all[j].lo().x > all[i].hi().x {", "if all[j].lo().x > all[i].lo().x {", TESTS),
    ("a corner repeated kept", W, "corners[k] != corners[(k + 1) % corners.len()]", "k < corners.len()", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
