"""Mutation probe for ruled faces that reach a ruling of no length (#502, ADR 0112).

Each mutant weakens what counts as such a ruling, the reading of the surface with
its parameters exchanged, or the inversion at its pole, and must turn a test red.
The bound of a span into the pole is `probe_collapsed_spline_mutants.py`'s.

Not listed: the poles left out of the pcurve reading (`Read::of_relation` with an
apex), a surface no fixture has an accepted face on.
"""
import probe_lib

B = "crates/execution/compile/src/brep/"
S, I, X, V = B + "support.rs", B + "inversion.rs", B + "exchange.rs", B + "view.rs"
R = "crates/execution/compile/src/surface_relation/invert.rs"
TESTS = ["-p", "axiolid-mesh-compile", "--release", "--lib", "--test", "relation_edge_inversion"]

MUTANTS = [
    ("every ruling taken for a point", S, "((b - a).length() <= 1e-9 * size).then_some(a)", "((b - a).length() <= 1e9 * size).then_some(a)", TESTS),
    ("the last ruling not read", S, "    [0.0, 1.0].map(|u| {", "    [0.0, 0.0].map(|u| {", TESTS),
    ("no ruled surface read exchanged", X, "        (ends && !apex).then_some(Self::Relation)", "        (ends && apex).then_some(Self::Relation)", TESTS),
    ("the support not exchanged", V, "face_surface(graph, face)?.map(Support::exchanged)", "face_surface(graph, face)?", TESTS),
    ("the tangents not exchanged", S, "                Ok(swapped(exchanged, surface.tangents(u, v)?))", "                Ok(swapped(false, surface.tangents(u, v)?))", TESTS),
    ("the breaks not exchanged", S, "                let (u, v) = swapped(exchanged, (u, v));\n                [u, v]", "                [u, v]", TESTS),
    ("the first derivatives' bounds not exchanged", S, "                    du: b.dv,\n                    dv: b.du,\n", "", TESTS),
    ("the second derivatives' bounds not exchanged", S, "                    duu: b.dvv,\n                    dvv: b.duu,\n", "", TESTS),
    ("the interpolation's coefficients not exchanged", S, "interpolation: [vv, uv, uu],", "interpolation: [uu, uv, vv],", TESTS),
    ("a node read both ways one support", S, "std::ptr::eq(a, b) && x == y", "std::ptr::eq(a, b) && (x == y || true)", TESTS),
    ("the inverter's answer not turned", I, "inverter.invert(point).map(turned)", "inverter.invert(point)", TESTS),
    ("an edge's end at the point inverted", I, "(distance <= *tau).then_some(v)", "(distance < 0.0).then_some(v)", TESTS),
    ("a ruling between the ends named by its middle", R, "                if length.is_nan() || length <= self.tau {\n                    return Err(collapsed_ruling());", "                if length.is_nan() {\n                    return Err(collapsed_ruling());", TESTS),
]

probe_lib.main(MUTANTS, timeout=1800, reject_uncompiled=True, baseline=True)
