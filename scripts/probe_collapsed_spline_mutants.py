"""Mutation probe for B-spline faces that end in a point (#499, ADR 0112).

Each mutant weakens the pole kind of such a surface, the exchange of its
parameters, the inversion beside its pole, the bound of an edge into it, or the
derivative bounds a box is read with, and must turn a test red.

Not listed: the rest of the surface beside the band not searched. It tells a
point where another sheet of the surface passes within the strict tolerance of a
point beside the pole, and no fixture's surface comes back to its own pole.
"""
import probe_lib

B = "crates/execution/compile/src/brep/"
S, I, X, P, V = B + "support.rs", B + "inversion.rs", B + "exchange.rs", B + "pole.rs", B + "view.rs"
E = "crates/algorithms/parametric/evaluate/src/bound.rs"
TESTS = ["-p", "axiolid-mesh-compile", "--release", "--lib", "--test", "collapsed_spline_faces"]
BOUNDS = ["-p", "axiolid-evaluate", "--release", "--lib", "bound"]

MUTANTS = [
    ("a trim across a collapsed edge left open", P, "            across_pole(surface, end, start)\n", "            across_pole(surface, end, start) && false\n", TESTS),
    ("a face exchanged with half its pcurves", X, "            if pcurves.iter().any(|(_, curve)| curve.is_none()) {", "            if pcurves.iter().all(|(_, curve)| curve.is_none()) {", TESTS),
    ("a row of points taken for one point", S, "|p| (*p - first).length() <= 1e-9 * size", "|p| (*p - first).length() <= 1e9 * size", TESTS),
    ("the wrong end of v collapsed", S, "if last { u.last() } else { u.first() }", "if last { u.first() } else { u.last() }", TESTS),
    ("a collapsed edge along u left as it is", X, "            out.faces.insert(index);\n", "", TESTS),
    ("an exchanged graph face keeps its flag", V, "                (Some(_), Orientation::Forward) => Orientation::Reversed,", "                (Some(_), Orientation::Forward) => Orientation::Forward,", TESTS),
    ("the pcurves not exchanged", X, "    let vector = |p: Vec2| Vec2::new(p.y, p.x);", "    let vector = |p: Vec2| p;", TESTS),
    ("the weights not exchanged", X, "        (0..across).map(|j| row(j).collect()).collect()\n    });", "        (0..across).map(|j| row(j).map(|_| 1.0).collect()).collect()\n    });", TESTS),
    ("a trim leaving the pole line closed by a row", P, "            slants\n", "            slants && false\n", TESTS),
    ("no band beside the pole", I, "        let mut width = 4.0 * distance / speed;", "        let mut width = 4e9 * distance / speed;", TESTS),
    ("the band not stretched", I, "                    let scale = (u1 - u0) / width;", "                    let scale = 1.0;", TESTS),
    ("the band's v not brought back", I, "(start + v / scale).clamp(first, last)", "(start + v).clamp(first, last)", TESTS),
    ("an edge into the pole bounded by its chord", I, "                Some(near + self.collapsed_spread(pole_v, at.y, (0.0, far))?)", "                let _ = (far, self.collapsed_spread(pole_v, at.y, (0.0, far))?);\n                Some(0.0 * near)", TESTS),
    ("the slowest speed not lowered between samples", I, "                    slowest = slowest.min(speed - off);", "                    slowest = slowest.min(speed + 3.0 * off);", TESTS),
    ("the span's way in v halved", I, "        let dv = farthest - nearest;", "        let dv = 0.25 * (farthest - nearest);", TESTS),
    ("the box's bounds never read", E, "            if local[k] < whole[k] {", "            if local[k] < 0.0 {", BOUNDS),
    ("the box's bounds without the quotient's terms", E, "            (auu + 2.0 * wu * du + wuu * radius) / w_min,\n            (auv", "            auu / w_min,\n            (auv", BOUNDS),
    ("one piece of a box's spans read", E, "                    *slot = x.max(*slot);", "                    *slot = if *slot == 0.0 { x } else { *slot };", BOUNDS),
    ("the restriction to the box at one end", E, "let t = if step <= high { hi } else { lo };", "let t = if step <= high { 0.5 * (lo + hi) } else { lo };", BOUNDS),
    ("the rounding of a narrow box left out", E, "    let ulps = 16.0 * (p + q + 2) as Scalar * Scalar::EPSILON;", "    let ulps = 0.0 * (p + q + 2) as Scalar;", BOUNDS),
]

probe_lib.main(MUTANTS, timeout=1800, reject_uncompiled=True, baseline=True)
