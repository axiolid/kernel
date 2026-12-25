"""Mutation probe for visible faces seen from an eye (#387).

Each mutant reads a depth, a line or a cap as in a parallel view, or projects what is behind the eye, and must turn a
test red.

Not probed: the sign of a point made on the near plane, which the point store takes either way, and hints of undivided
coordinates, which it checks before use.
"""
import probe_lib

N = "crates/algorithms/discrete/hidden-lines/src/faces/side.rs"
L = "crates/algorithms/discrete/hidden-lines/src/faces/label.rs"
G = "crates/algorithms/discrete/hidden-lines/src/faces/segments.rs"
C = "crates/algorithms/discrete/hidden-lines/src/cuts.rs"
P = "crates/algorithms/discrete/hidden-lines/src/faces/provider.rs"
S = "crates/contracts/operations/mesh-hidden-lines/src/conformance/perspective.rs"
D = "crates/facade/axiolid-capi/src/drawing.rs"
TESTS = ["-p", "axiolid-hidden-lines", "--test", "faces_perspective"]
SUITE = ["-p", "axiolid-mesh-hidden-lines-contract", "--lib"]
CAPI = ["-p", "axiolid-capi", "--test", "drawing", "--test", "faces"]

MUTANTS = [
    ("the distance for its inverse", N, "[n_u, n_v, Enclosed::new(c.value().neg()), n_w]", "[n_u, n_v, n_w, c]", TESTS),
    ("the inverse distance growing away", N, "[n_u, n_v, Enclosed::new(c.value().neg()), n_w]", "[n_u, n_v, c, n_w]", TESTS),
    ("depth bounds not inverted", N, "let coeffs = if self.plane.perspective {", "let coeffs = if false {", TESTS),
    ("image lines of undivided vertices", N, "[minor(1, 3), minor(3, 0)]", "[c(p, 1).sub(c(q, 1)), c(q, 0).sub(c(p, 0))]", TESTS),
    ("the near cap counted on the eye's side", L, "            at_point(points, at, f64::NEG_INFINITY, near)\n", "            at_point(points, at, near, f64::INFINITY)\n", TESTS),
    ("a face in the near plane is no crossing", L, "                    not(signs, Ordering::Less)\n                } else {\n                    signs.map(|sign| sign == Ordering::Less)", "                    signs.map(|sign| sign == Ordering::Greater)\n                } else {\n                    signs.map(|sign| sign == Ordering::Less)", TESTS),
    ("the clip cap counted on the eye's side", L, "                        not(signs, Ordering::Greater)\n", "                        signs.map(|sign| sign == Ordering::Greater)\n", TESTS),
    ("lines projected from behind the eye", G, "        Some(near) => up_to(ends, near)?,", "        Some(_) => Some(ends),", TESTS),
    ("the other part of a line kept", C, "        (false, false) => Some([first, second]),\n        (true, true) => None,", "        (true, true) => Some([first, second]),\n        (false, false) => None,", TESTS),
    ("crossings left out", P, "        Some(lines) => lines.crossings(&faces, &mut points, &mut work, options, &mut segments)?,", "        Some(_) => {}", TESTS),
    ("clip lines left out", P, "        Some(lines) => lines.clips(&faces, &mut points, &mut work, options, &mut segments)?,", "        Some(_) => {}", TESTS),
    ("the suite takes any areas", S, "if !actual.iter().zip(&expected).all(same) {", "if false && !actual.iter().zip(&expected).all(same) {", SUITE),
    ("the suite takes any near depth", S, "                failures.push(PerspectiveConformanceFailure::VisibleFacesMissingRefusal { case });", "                let _ = case;", SUITE),
    ("C: perspective read as parallel", D, "        AXIOLID_PROJECTION_PERSPECTIVE => true,", "        AXIOLID_PROJECTION_PERSPECTIVE => false,", CAPI),
    ("C: a near depth without its flag", D, "has_near.then_some(view.near)", "Some(-1.0)", CAPI),
]

probe_lib.main(MUTANTS, timeout=900, reject_uncompiled=True, baseline=True)
