"""Mutation probe for the certified boundary distance (#125, C18).

Each mutant weakens a guarantee -- a lower bound that could overshoot the
true distance, a witness that is not on the boundary, a pruning rule that
drops the nearest pair -- or the refinement that closes the interval, and
must turn a test red.

Not listed, as they cost steps and no bound: the gap read one way round along a
direction (the offset between two centres, and the three square axes of a flat
element, see the other way), and which of the heights two parallel round faces
share their touch is taken at (a half of either has it, if not the whole).
"""
import pathlib

import probe_lib

ROOT = pathlib.Path(__file__).resolve().parents[1]
D = "crates/algorithms/query/measure/src/exact_distance.rs"
M = "crates/algorithms/query/measure/src/exact_domain.rs"
T = "crates/algorithms/query/measure/src/exact_distance/touch.rs"
E = "crates/algorithms/parametric/evaluate/src/rounding.rs"
SOLIDS = ["-p", "axiolid-construct", "--test", "boundary_distance"]
UNIT = ["-p", "axiolid-measure", "--features", "exact", "--lib"]
BOTH = (SOLIDS, UNIT)

MUTANTS = [
    ('patch sphere halved', D, '    let radius = 0.5 * ((hi.x - lo.x).abs() * lu + (hi.y - lo.y).abs() * lv);', '    let radius = 0.25 * ((hi.x - lo.x).abs() * lu + (hi.y - lo.y).abs() * lv);', BOTH),
    ('cylinder u-rate ignores radius', E, '        Surface::Cylinder(c) => (c.radius.abs() * frame_scale(&c.frame), c.frame.z.length()),', '        Surface::Cylinder(c) => (frame_scale(&c.frame), c.frame.z.length()),', BOTH),
    ('trig range misses the peak', D, '    if reaches(peak) {\n        hi = amplitude;\n    }', '', BOTH),
    ('normal cone ignores spread', D, '    let angle = spread + aperture + 1e-9;', '    let angle = aperture + 1e-9;', BOTH),
    ('cone apex pruned', D, "            if !apex.is_finite() || (apex >= lo.y.min(hi.y) - 1e-9 && apex <= lo.y.max(hi.y) + 1e-9)\n            {\n                return None;\n            }", '', UNIT),
    ('witness without certification', D, '        let witness = if inside {', '        let witness = if true {', BOTH),
    ('outside patch kept as inside', D, '                        Some(false) => return Ok(None),', '                        Some(false) => inside = true,', BOTH),
    ('pole winding dropped', M, '            if pole > q.y {\n                total += winding;\n            }', '', UNIT),
    ('touch test trusts boxes', M, '        if inside(arc.a) || inside(arc.b) || depth >= 40 {', '        if true {', SOLIDS),
    ('touch trusts a nanometre gap', T, '    d <= FLOOR_EPSILONS * Scalar::EPSILON * (p.length() + q.length())', '    d <= 1e-6 * (p.length() + q.length())', UNIT),
    ('touch off the face trim', T, '        let on_face = inside\n            || match', '        let on_face = true\n            || match', UNIT),
    ('touch misses the crossing', T, '    let candidates = [crossing, Some(t0)', '    let candidates = [None, Some(t0)', UNIT),
    ('touch ignores edge pairs', T, '        (Shape::Edge { .. }, Shape::Edge { .. }) => edge_edge(side_a, a, side_b, b)?,', '        (Shape::Edge { .. }, Shape::Edge { .. }) => None,', UNIT),
    # Gaps along three axes together, and round faces that touch (#446).
    ('gaps along three axes add up', D, '            best = best.max(squares.sqrt());\n', '            best = best.max(squares.sqrt() * 1.8);\n', BOTH),
    ('gaps along three axes not taken together', D, '            best = best.max(squares.sqrt());\n', '', SOLIDS),
    ('an overlap counts as a gap', D, '                let gap = (b_lo - a_hi).max(a_lo - b_hi).max(0.0);\n', '                let gap = (b_lo - a_hi).max(a_lo - b_hi).abs();\n', BOTH),
    ('the axes are not square', D, '    let across = toward - first * first.dot(toward);\n    let Some(second) = across\n        .try_normalize()\n        .and_then(|d| (d - first * first.dot(d)).try_normalize())\n', '    let across = toward;\n    let Some(second) = across\n        .try_normalize()\n', BOTH),
    ('round faces show no touch', T, '        (Shape::Face { .. }, Shape::Face { .. }) => face_face(side_a, a, side_b, b)?,\n', '        (Shape::Face { .. }, Shape::Face { .. }) => None,\n', SOLIDS),
    ('a round face touches off its trim', T, '    if !on_face {\n        return Ok(None);\n    }\n    point_on(surface, at).map(Some)\n', '    let _ = on_face;\n    point_on(surface, at).map(Some)\n', BOTH),
    ('a round face touches at any gap', T, '        if within_rounding(p, q) {\n            return Ok(Some((p, q)));\n        }\n    }\n    Ok(None)\n}\n\n/// Parameters of the points of two round', '        return Ok(Some((p, q)));\n    }\n    Ok(None)\n}\n\n/// Parameters of the points of two round', SOLIDS),
    ('one round face inside another is not tried', T, '    [(1.0, -1.0), (1.0, 1.0), (-1.0, -1.0)]\n', '    [(1.0, -1.0)]\n', SOLIDS),
    ('crossed axes meet at their origins', T, '                ((s - turn * t) / square, (turn * s - t) / square)\n', '                (0.0 * s * square, 0.0 * t)\n', SOLIDS),
    ('an angle is left in another turn', T, '        at.x += ((0.5 * (lo.x + hi.x) - at.x) / TAU).round() * TAU;\n', '        let _ = TAU;\n', SOLIDS),
    ('clearance rounds to a verdict', D, '        } else if self.lower > limit {', '        } else if self.upper >= limit {', SOLIDS),
]

probe_lib.main(MUTANTS, timeout=1200)
