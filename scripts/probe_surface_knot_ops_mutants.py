"""Mutation probe for knot removal and degree change of curves and surfaces, and
iso-curves (#141, #202).

Each mutant accepts a lossy change the tolerance forbids, understates the
deviation bound, or builds the wrong surface or curve, and must turn a test
red.
"""
import pathlib

import probe_lib

ROOT = pathlib.Path(__file__).resolve().parents[1]
S = "crates/algorithms/parametric/nurbs/src/surface_ops.rs"
H = "crates/algorithms/parametric/nurbs/src/homogeneous.rs"
D = "crates/algorithms/parametric/nurbs/src/degree.rs"
T = "crates/algorithms/parametric/nurbs/src/transform.rs"
TESTS = ["-p", "axiolid-nurbs", "--test", "surface_knot_ops", "--test", "homogeneous_ops",
         "--test", "knot_removal", "--test", "degree_reduction"]

MUTANTS = [
    ('removal ignores the tolerance', S, '        if bound + step > tolerance {', '        if false && bound + step > tolerance {', TESTS),
    ('rational bound drops the weight term', H, 'size(d) + radius * (a[3] - b[3]).abs()', 'size(d) + 0.0 * radius', TESTS),
    ('rational bound ignores the least weight', H, '        worst / least_weight\n', '        worst\n', TESTS),
    ('polynomial bound halved', H, '            .map(|(a, b)| size([0, 1, 2].map(|k| a[k] - b[k])))', '            .map(|(a, b)| 0.5 * size([0, 1, 2].map(|k| a[k] - b[k])))', TESTS),
    ('a removal to no weight', H, '        if rational && removed.control_points', '        if false && removed.control_points', TESTS),
    ('any weight is one', H, '    w.is_finite() && w > 0.0', '    w.is_finite()', TESTS),
    ('one recurrence of two', H, '0.5 * (f[k] + b[k])', '0.0 * b[k] + f[k]', TESTS),
    ('weights left behind', H, '            [w * x, w * y, w * z, w]', '            [x, y, z, w]', TESTS),
    ('a knot at the end of the domain', H, '    if parameter <= lo || parameter >= hi {', '    if parameter < lo || parameter > hi {', TESTS),
    ('a broken spline joined', H, '.count() > usize::from(curve.degree) {', '.count() > usize::MAX - 1 {', TESTS),
    ('a broken curve split', T, '    if multiplicity(curve, parameter) > usize::from(curve.degree) {', '    if false {', TESTS),
    ('ends not clamped', T, '        while multiplicity(&full, end) < p {', '        while multiplicity(&full, end) > p + 1 {', TESTS),
    ('one end not clamped', T, '    for end in [lo, hi] {', '    for end in [lo] {', TESTS),
    ('points before the domain kept', T, '.next_back().map_or(0, |(i, _)| i - p);', '.next_back().map_or(0, |(i, _)| (i - p).saturating_sub(1));', TESTS),
    ('a curve removal ignores the tolerance', D, '    if deviation > tolerance {\n        return Err(GeomError::Degenerate(format!(\n            "knot', '    if false {\n        return Err(GeomError::Degenerate(format!(\n            "knot', TESTS),
    ('a curve reduction ignores the tolerance', D, '    if deviation > tolerance {\n        return Err(GeomError::Degenerate(format!(\n            "degree', '    if false {\n        return Err(GeomError::Degenerate(format!(\n            "degree', TESTS),
    ('removal count not limited by times', S, '    while removed < times && columns[0].knots.contains(&parameter) {', '    while columns[0].knots.contains(&parameter) {', TESTS),
    ('reduction ignores the tolerance', S, '    if bound > tolerance {', '    if false {', TESTS),
    ('iso-curve drops the weights', S, '            let w = surface.weights.as_ref().map_or(1.0, |rows| rows[i][v]);', '            let w = 1.0;', TESTS),
    ('iso-curve basis on the wrong span', S, '            let i = span - degree + k;', '            let i = (span - degree + k + 1).min(count - 1);', TESTS),
    ('iso-curve clamps outside the domain', S, '    if !(parameter >= lo && parameter <= hi) {', '    if parameter.is_nan() {', TESTS),
    ('transpose leaves the net unflipped', S, '        control_points: flip(&surface.control_points),', '        control_points: surface.control_points.clone(),', TESTS),
]

probe_lib.main(MUTANTS, timeout=1200, reject_uncompiled=True, baseline=True)
