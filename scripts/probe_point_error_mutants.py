"""Mutation probe for the stated rounding of evaluated points (#460, ADR 0074).

Each mutant leaves out a term an evaluated point is summed from, or the constant, or a
refusal, and must turn `tests/point_error.rs` red. Not listed, as the reference stays
within the bound without them: the radius and angle terms of the round families, which
overlap (a parameter of a few turns times the radius is more than the radius's own
term), and a B-spline's count of levels: the constants are derived, and 16 epsilons
leave room.
"""
import probe_lib

R = "crates/algorithms/parametric/evaluate/src/rounding.rs"
TESTS = ["-p", "axiolid-evaluate", "--test", "point_error"]

MUTANTS = [
    ("a hundredth of the epsilons", R,
     "pub const POINT_EPSILONS: Scalar = 16.0;", "pub const POINT_EPSILONS: Scalar = 0.16;"),
    ("a plane's origin left out", R,
     "        Surface::Plane(p) => p.frame.origin.length() + params,\n",
     "        Surface::Plane(_) => params,\n"),
    ("a plane's parameters left out", R,
     "        Surface::Plane(p) => p.frame.origin.length() + params,\n",
     "        Surface::Plane(p) => p.frame.origin.length() + 0.0 * params,\n"),
    ("a sphere's origin left out", R,
     "            s.frame.origin.length() + 3.0 * s.radius.abs() * frame_scale(&s.frame) + params\n",
     "            3.0 * s.radius.abs() * frame_scale(&s.frame) + params\n"),
    ("a line's parameter left out", R,
     "        Curve3::Line(line) => line.origin.length() + t * line.direction.length(),\n",
     "        Curve3::Line(line) => line.origin.length() + 0.0 * t * line.direction.length(),\n"),
    ("a circle's origin left out", R,
     "            c.frame.origin.length() + (2.0 + t) * c.radius.abs() * frame_scale(&c.frame)\n",
     "            (2.0 + t) * c.radius.abs() * frame_scale(&c.frame)\n"),
    ("a spline's weights left out", R,
     "    finite((degrees + 1.0) * ratio * largest)\n", "    finite((degrees + 1.0) * largest)\n"),
    ("a weight of zero is taken", R,
     "                if w.is_nan() || w <= 0.0 {\n", "                if w.is_nan() || w < 0.0 {\n"),
    ("weights of any spread are taken", R,
     "    if ratio > 1.0 / (64.0 * degrees.max(1.0) * Scalar::EPSILON) {\n", "    if false {\n"),
    ("a scale that overflows is a scale", R,
     "    if scale.is_finite() {\n", "    if true {\n"),
]

probe_lib.main(MUTANTS, tests=[TESTS], timeout=600)
