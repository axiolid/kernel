"""Mutation probe for the certified deviation report (#232).

Each mutant loosens a step a reported bound rests on: the flattener's
certified acceptance, a derivative or chord bound, the interpolation lemma
over a B-rep triangle, the trim lens, a vertex's offset, the branch and
bound's Taylor remainder or its corner test, a tube's frame derivatives, a
profile's or an instance's stretch, the revolution's turn share. Each must
turn a test red: `deviation_report.rs` samples the exact surfaces against
the compiled meshes and checks every reported bound covers them, and the
`bound`, `certify` and `deviation` unit tests sample the derivative,
chord and remainder bounds directly.

Not probed: dropping the weight term from the rational chord and
interpolation bounds. The proof needs it, but no counterexample turned up
(20000 random rational quadratics stayed under the numerator term alone),
so no test can tell the mutant apart. Nor is a boolean's bound taken for
both directions where its result has a face without a closed-form foot
(`back` in `deviation/boolean.rs`): only a free-form face has none, and the
exact compiler refuses every operand with one, so no boolean gets there.
"""
import pathlib

import probe_lib

ROOT = pathlib.Path(__file__).resolve().parents[1]
E = "crates/algorithms/parametric/evaluate/src/bound.rs"
C = "crates/algorithms/parametric/evaluate/src/bound/carrier.rs"
F = "crates/algorithms/parametric/evaluate/src/curve.rs"
B = "crates/execution/compile/src/brep.rs"
K = "crates/execution/compile/src/certify.rs"
P = "crates/execution/compile/src/deviation/paths.rs"
D = "crates/execution/compile/src/deviation.rs"
R = "crates/algorithms/construction/construct/src/profile.rs"
I = "crates/execution/compile/src/brep/inversion.rs"
W = "crates/execution/compile/src/deviation/boolean.rs"
TWO_SIDED = ["-p", "axiolid-mesh-compile", "--test", "two_sided"]
INVERSION = ["-p", "axiolid-mesh-compile", "--test", "edge_inversion"]
REPORT = ["-p", "axiolid-mesh-compile", "--test", "deviation_report"]
BOUND = ["-p", "axiolid-evaluate", "--lib", "bound"]
CERTIFY = ["-p", "axiolid-mesh-compile", "--lib"]

MUTANTS = [
    ('flattener accepts on the midpoint sagitta alone', F,
     'if sagitta(pa, pb, pm) <= tol && certified {',
     'if sagitta(pa, pb, pm) <= tol {', [BOUND, REPORT]),
    ('ellipse second derivative from the minor axis only', E,
     '    let main = beta2 + (alpha2 - beta2) * cos2;',
     '    let main = alpha2.min(beta2);', [BOUND, REPORT]),
    ('arc sagitta quartered', E,
     '(orthonormal && h <= core::f64::consts::PI).then(|| radius.abs() * (1.0 - (0.5 * h).cos()))',
     '(orthonormal && h <= core::f64::consts::PI).then(|| 0.25 * radius.abs() * (1.0 - (0.5 * h).cos()))',
     [BOUND, REPORT]),
    ('Taylor chord factor halved', E,
     '    h * h * 0.125 * second',
     '    h * h * 0.0625 * second', [BOUND, REPORT]),
    ('cylinder curvature halved', E,
     '                    duu: s * c.radius.abs(),',
     '                    duu: 0.5 * s * c.radius.abs(),', [BOUND, REPORT]),
    ('torus twist term dropped', C,
     '        s * r * max_abs_sin(v0, v1),\n        s * r,',
     '        0.0,\n        s * r,', [BOUND, REPORT]),
    ('B-rep interpolation lemma halved', B,
     '                best = best.min(0.5 * radius * radius);',
     '                best = best.min(0.25 * radius * radius);', [REPORT]),
    ('B-rep enclosing circle shrunk', B,
     '    ((ab * bc * ca).sqrt() / (2.0 * twice_area)).max(0.5 * longest.sqrt())',
     '    0.5 * longest.sqrt()', [CERTIFY, REPORT]),
    ('B-rep trim lens ignored', B,
     '            self.trimmed(g * d, 0.0);',
     '            self.trimmed(0.0 * g * d, 0.0);', [REPORT]),
    ('B-rep vertex offset ignored', B,
     '            self.interior = self.interior.max(interp + offset);',
     '            self.interior = self.interior.max(interp + 0.0 * offset);', [CERTIFY, REPORT]),
    ('branch and bound Taylor remainder halved', K,
     '    let e2 = 0.5 * (a * hx * hx + 2.0 * b * hx * hy + c * hy * hy);',
     '    let e2 = 0.25 * (a * hx * hx + 2.0 * b * hx * hy + c * hy * hy);', [CERTIFY, REPORT]),
    ('branch and bound reads the centre, not the corners', K,
     '                .map(|c| distances[c])\n                .fold(0.0, Scalar::max)',
     '                .map(|c| distances[c])\n                .fold(Scalar::INFINITY, Scalar::min)',
     [CERTIFY, REPORT]),
    ('tube frame curvature dropped', P,
     '            d2 + r * (m2 * m2 + b2 * b2).sqrt(),',
     '            d2,', [CERTIFY, REPORT]),
    ('end disk ring curvature dropped', P,
     '        Some([0.0, 1.0, rho.0.abs().max(rho.1.abs())])',
     '        Some([0.0, 1.0, 0.0])', [CERTIFY, REPORT]),
    ('revolution turn share dropped', P,
     '            proven(profile(*id, half)?, half),',
     '            proven(profile(*id, half)?, 0.0),', [REPORT]),
    ('derived profile stretch ignored', R,
     '.scaled(stretch2(transform))',
     '.scaled(1.0)', [REPORT]),
    ('instance stretch ignored', D,
     '        let factor = stretch(transform);',
     '        let factor = 1.0;', [REPORT]),
    # Both directions (#492).
    ('a certified tube reads as two-sided', P,
     '        _ => Deviation::one(path, detail, bound),',
     '        _ => Deviation::both_ways(path, detail, bound),', [TWO_SIDED]),
    ('a proof reads as one-sided', P,
     '        DeviationBound::Proven(_) => Deviation::both_ways(path, detail, bound),',
     '        DeviationBound::Proven(_) => Deviation::one(path, detail, bound),', [TWO_SIDED]),
    ('an uncertified direction is dropped, not kept', D,
     '            c.mesh_to_exact.map(|value| worst.max(value))',
     '            Some(c.mesh_to_exact.map_or(worst, |value| worst.max(value)))', [TWO_SIDED]),
    ('two-sided bound without the other direction', D,
     '                .map(|(a, b)| a.max(b)),\n            disagreement',
     '                .map(|(a, _)| a),\n            disagreement', [INVERSION]),
    ('a placement leaves the other direction unscaled', D,
     '                        .map(|value| grown(value, factor, rounding + frame)),',
     '                        .map(|value| grown(value, 3.0, rounding + frame)),', [TWO_SIDED]),
    ('an edge without a pcurve adds no chord the other way', I,
     '            self.trimmed(term, span.chord);\n        }',
     '            self.trimmed(term, 0.0);\n        }', [INVERSION]),
]

probe_lib.main(MUTANTS, timeout=1800)
