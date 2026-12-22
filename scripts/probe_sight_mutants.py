"""Mutation probe for certified line of sight (#185, #516).

Each mutant weakens one side of the argument -- lets a shadow reach where the
blocker hides nothing, drops a part that is left over, or lets a witness ray
through a blocker -- and must turn a test red.

Not listed, deliberately: accepting a witness ray that only touches the target
triangle. The points tried are interior points of the triangle, so the ray
crosses its interior unless the triangle is seen edge-on, and then the plane
parameter is undefined and the point is refused anyway.
"""
import pathlib

import probe_lib

ROOT = pathlib.Path(__file__).resolve().parents[1]
S = "crates/algorithms/query/inspect/src/sight.rs"
TESTS = ["-p", "axiolid-inspect", "--test", "sight"]

MUTANTS = [
    ('a shadow reaches in front of its blocker', S,
     '        for &line in shadow {\n',
     '        for &line in &shadow[..3] {\n', TESTS),
    ('witness ignores blockers', S,
     '        .is_some_and(|near| walls.iter().all(|wall| !blocks(eye, p, wall, &near)))',
     '        .is_some_and(|near| walls.iter().all(|wall| true || !blocks(eye, p, wall, &near)))', TESTS),
    ('grazing a blocker edge does not block', S,
     '    if has_pos && has_neg {\n        return false;\n    }',
     '    if has_pos && has_neg || s.contains(&Sign::Zero) {\n        return false;\n    }', TESTS),
    ('blockers behind the target block', S,
     '    param.sign() != Sign::Negative && param.compare(near) != Sign::Positive',
     '    param.sign() != Sign::Negative', TESTS),
    ('a part cut off is dropped', S,
     '                left.push(self.clip(&inside, line, &sides, Sign::Negative));\n', '', TESTS),
    ('a shadow beside a part takes it', S,
     '                if !sides.contains(&Sign::Positive) {\n                    return None;\n                }\n',
     '                if !sides.contains(&Sign::Positive) {\n                    return Some(left);\n                }\n', TESTS),
    ('a blocker touching the plane of the target misses it', S,
     '        sides != [Sign::Zero; 3] && !sides.contains(&inner[k])\n',
     '        !sides.contains(&inner[k])\n', TESTS),
    ('one blocker alone is not tried', S,
     '        for group in groups.chain((!single).then_some(&shadows[..])) {\n',
     '        let _ = (groups, single);\n        for group in [&shadows[..]] {\n', TESTS),
    ('blockers are not combined', S,
     '        for group in groups.chain((!single).then_some(&shadows[..])) {\n',
     '        for group in groups.chain((!single).then_some(&shadows[..0])) {\n', TESTS),
    ('parts left over are not looked through', S,
     '        for part in &left {\n', '        for part in &left[..0] {\n', TESTS),
    ('the budget is ignored', S,
     '            if *spent > budget {\n', '            if false && *spent > budget {\n', TESTS),
]

probe_lib.main(MUTANTS, timeout=1200)
