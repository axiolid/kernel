"""Mutation probe for revolutions about a slightly tilted axis (#470).

Such a revolution has walls a hair from a plane or a cylinder. Each mutant names a surface
its corners are not on, reads an edge as level without saying so or where it should not,
inverts a point on a near-flat cone by its height, or takes the square of its slope for the
size of an equation on it. Each must turn a unit test red; the certified grooves themselves
are in `boolean_deviation.rs`.
"""
import probe_lib

C = "crates/algorithms/construction/construct/src/revolve_contour.rs"
P = "crates/algorithms/construction/construct/src/revolve_partial.rs"
E = "crates/algorithms/construction/construct/src/revolve_exact.rs"
V = "crates/algorithms/parametric/evaluate/src/surface.rs"
I = "crates/representations/analytic/curve/src/implicit.rs"
O = "crates/algorithms/parametric/nurbs/src/implicit_ops.rs"
S = "crates/algorithms/construction/brep-boolean/src/split.rs"
REVOLVE = ["-p", "axiolid-construct", "--release", "--test", "revolve_axis_exact"]
INVERT = ["-p", "axiolid-evaluate", "--release", "--test", "invert"]
SECTION = ["-p", "axiolid-nurbs", "--release", "--test", "implicit_section"]
CARRIER = ["-p", "axiolid-curve", "--release", "--test", "vocabulary"]
SPLIT = ["-p", "axiolid-brep-boolean", "--release", "--test", "split_faces"]

MUTANTS = [
    ("an edge within tolerance is level", C,
     "    let one = |a: Scalar, b: Scalar| (a - b).abs() <= epsilon.min(EDGE_ROUNDING * magnitude);",
     "    let one = |a: Scalar, b: Scalar| (a - b).abs() <= epsilon.max(magnitude * 0.0);", REVOLVE),
    ("an edge is level only to the bit", C,
     "    let one = |a: Scalar, b: Scalar| (a - b).abs() <= epsilon.min(EDGE_ROUNDING * magnitude);",
     "    let one = |a: Scalar, b: Scalar| (a - b).abs() <= magnitude * 0.0;", REVOLVE),
    ("a partial turn reads a level edge as before", P,
     "            Segment::Line { .. } if straight(here, there, epsilon) == Straight::Annulus => {",
     "            Segment::Line { .. } if (here.height - there.height).abs() <= epsilon => {", REVOLVE),
    ("a steep cone's ends by their height", C,
     "        if run.abs() > rise.abs() {", "        if false {", REVOLVE),
    ("any slope carried", C,
     "    let carried = run.abs() <= STEEPEST * rise.abs();", "    let carried = true;", REVOLVE),
    ("a hair of rounding read", E,
     "    if edge.y > rounding && edge.x > STEEPEST * edge.y {",
     "    if edge.y > 0.0 * rounding && edge.x > STEEPEST * edge.y {", REVOLVE),
    ("an upright hair left", E,
     "    } else if edge.x > rounding && edge.y > STEEPEST * edge.x {", "    } else if false {", REVOLVE),
    ("a move that is not reported", E,
     "            self.along\n                .set(self.along.get() + off.abs() * spread(there.bulge));\n",
     "            let _ = (off, spread(there.bulge));\n", REVOLVE),
    ("moves that do not add up", E,
     "                .set(self.along.get() + off.abs() * spread(there.bulge));\n",
     "                .set(self.along.get().max(off.abs() * spread(there.bulge)));\n", REVOLVE),
    ("an exact solid not read again", E,
     "        Ok((_, hair)) => *hair,", "        Ok(_) => false,", REVOLVE),
    ("a point on a steep cone inverted by its height", V,
     "    if slope.abs() <= 1.0 || !slope.is_finite() {", "    if true {", INVERT),
    ("a steep carrier's parameters by the height", I,
     "                if k.slope.abs() <= 1.0 || k.x_radius != k.y_radius {",
     "                if true {", CARRIER),
    ("containment to the size of the coefficients", O,
     "other.value(p).abs() <= 1e-9 * other.scale_at(p).max(1.0)",
     "other.value(p).abs() <= 1e-9 * other.magnitude().max(1.0)", SECTION),
    ("a box's margin to the size of the coefficients", I,
     "coefficients.min(terms.max(1.0))", "coefficients.max(terms)", SECTION),
    ("the nappes of a flat cone traced on the plane", S,
     "    if nappes_nearly_touch(surface, other) {", "    if false {", SPLIT),
]

probe_lib.main(MUTANTS, tests=REVOLVE, timeout=1200, reject_uncompiled=True, baseline=True)
