"""Mutation probe for the mesh's feet on a curved exact result (#348, ADR 0080).

Each mutant weakens one step of `crates/execution/compile/src/deviation/
boolean/foot.rs`: the half-plane hull of a triangle (its lower side, the
direction it is taken in), the distances read from it, the ranges of the
feet, the part of the domain beside them and its even-odd test, the overhang
and its curvature term, the fallback to a point, and the search's stops. The
brute-force oracle of the module's tests or the fixtures of
`deviation/boolean/reverse.rs` must fail on it.

Not listed, as no fixture tells them apart:
- the slack, the rounding and the sag that widen a bound: each is below the
  oracle's 1e-9 and the fixtures' budgets at these sizes;
- the order the faces are tried in and the cap on the segments beside a
  piece: they change the search's cost, not its answer;
- the segments no longer than the slack left out of the half-planes: the
  exact compiler's loops have none.
"""
import probe_lib

F = "crates/execution/compile/src/deviation/boolean/foot.rs"
B = "crates/execution/compile/src/deviation/boolean.rs"

ORACLE = ["-p", "axiolid-mesh-compile", "--lib", "deviation::boolean::foot"]
FIXTURES = ["-p", "axiolid-mesh-compile", "--lib", "curved_result"]

MUTANTS = [
    ("the hull has no lower side", F,
     "Vec2::new(below, p.z)]",
     "Vec2::new(flat.length(), p.z)]", [ORACLE]),
    ("a triangle round the axis keeps clear of it", F,
     "            let below = axis.map_or(0.0, |(e, _)| e.dot(flat));\n",
     "            let below = axis.map_or(flat.length(), |(e, _)| e.dot(flat));\n", [ORACLE]),
    ("the least distance from a circle's centre left out", F,
     "                ((most - radius).max(radius - least), v)\n",
     "                ((most - radius).max(0.0 * (radius - least)), v)\n", [ORACLE]),
    ("the most distance from a circle's centre left out", F,
     "                ((most - radius).max(radius - least), v)\n",
     "                ((0.0 * (most - radius)).max(radius - least), v)\n", [ORACLE]),
    ("a line's distance read on one side only", F,
     "                let distance = hull\n                    .iter()\n                    .map(|q| (n.dot(*q) - d).abs())\n",
     "                let distance = hull\n                    .iter()\n                    .map(|q| n.dot(*q) - d)\n", [ORACLE]),
    ("a plane's distance left out", F,
     "        if matches!(self.section.shape, Shape::Plane) {\n            let distance = x.iter().map(|p| p.z.abs()).fold(0.0, Scalar::max);\n",
     "        if matches!(self.section.shape, Shape::Plane) {\n            let distance = x.iter().map(|p| 0.0 * p.z.abs()).fold(0.0, Scalar::max);\n", [ORACLE]),
    ("the overhang past a trim left out", F,
     "        let square = distance * distance + past * past * (1.0 + (distance + past) * kappa);\n",
     "        let square = distance * distance + 0.0 * past * past * (1.0 + (distance + past) * kappa);\n", [ORACLE]),
    ("the distance left out of the overhang", F,
     "        let square = distance * distance + past * past * (1.0 + (distance + past) * kappa);\n",
     "        let square = 0.0 * distance * distance + past * past * (1.0 + (distance + past) * kappa);\n", [ORACLE]),
    ("a part of the box outside the domain taken as inside", F,
     "            || !self.grid.inside(&domain.segments, middle)\n",
     "", [ORACLE]),
    ("the trims beside the feet not cut away", F,
     "            if self.inward[k] != Vec2::ZERO {\n",
     "            if false && self.inward[k] != Vec2::ZERO {\n", [ORACLE]),
    ("only the first range across a seam bounded", F,
     "        feet.hulls.iter().try_fold(",
     "        feet.hulls.iter().take(1).try_fold(", [ORACLE, FIXTURES]),
    ("the fallback measured from the nearest corner", F,
     "            .map(|p| p.distance(point) + self.section.rounding(*p))\n            .fold(0.0, Scalar::max);\n",
     "            .map(|p| p.distance(point) + self.section.rounding(*p))\n            .fold(Scalar::INFINITY, Scalar::min);\n", [ORACLE]),
    ("a face's box left unpadded by its sag and cut short", F,
     "        let step = (domain.hi - domain.lo) / BOX_GRID as Scalar;\n",
     "        let step = (domain.hi - domain.lo) / (2.0 * BOX_GRID as Scalar);\n", [ORACLE]),
    ("a settled piece forgotten", F,
     "        if bound <= settle {\n            settled = settled.max(bound);\n        } else {\n            open.push(Piece {\n                corners,\n                bound,\n                face,\n            });\n        }\n    }\n    let mut sampled",
     "        if bound <= settle {\n            settled = settled.max(0.0 * bound);\n        } else {\n            open.push(Piece {\n                corners,\n                bound,\n                face,\n            });\n        }\n    }\n    let mut sampled", [ORACLE]),
    ("the worst piece left out where the search stops", F,
     "            settled = settled.max(worst.bound);\n            break;\n",
     "            break;\n", [FIXTURES]),
    ("the search stopped above the budget it could meet", F,
     "(sampled > settle && worst.bound <= 1.1 * sampled)",
     "(worst.bound <= 1.1 * settle)", [FIXTURES]),
    ("the curved direction not measured", B,
     "            } else {\n                // The overhang past a trim",
     "            } else if false {\n                // The overhang past a trim", [FIXTURES]),
    # An elliptical cylinder's section (#514).
    ("an ellipse has no foot", F,
     "                Shape::Ellipse(Ellipse::new(c.semi_axis_x, c.semi_axis_y)?),\n",
     "                Shape::Ellipse(Ellipse::new(c.semi_axis_x, -c.semi_axis_y)?),\n", [ORACLE]),
    ("an ellipse's outside corners left out", F,
     "        Some((outside.max(inside) + 8.0", "        Some(((0.0 * outside).max(inside) + 8.0", [ORACLE]),
    ("an ellipse's inside depth left out", F,
     "        Some((outside.max(inside) + 8.0", "        Some((outside.max(0.0 * inside) + 8.0", [ORACLE]),
    ("the tangent of another ellipse", F,
     "            let support = (n * self.axes).length();\n",
     "            let support = self.axes.min_element();\n", [ORACLE]),
    ("only the corners' normals tried", F,
     "            .chain([q[1] - q[0], q[2] - q[1], q[0] - q[2]])\n",
     "            .chain([q[1] - q[1], q[2] - q[2], q[0] - q[0]])\n", [ORACLE]),
    ("only the sides' normals tried", F,
     "            .map(|u| self.along(u))\n            .into_iter()\n",
     "            .map(|u| 0.0 * self.along(u))\n            .into_iter()\n", [ORACLE]),
    ("a far foot taken for the nearest", F,
     "        if reach > least * least / most {\n", "        if false && reach > least * least / most {\n", [ORACLE]),
    ("the feet's range not shown", F,
     "        while !(clear(lo - room, 1.0) && clear(hi + room, -1.0)) {\n",
     "        while false && !(clear(lo - room, 1.0) && clear(hi + room, -1.0)) {\n", [ORACLE]),
    ("the long axis taken for the short", F,
     "        let wide = self.axes.x >= self.axes.y;\n", "        let wide = self.axes.x < self.axes.y;\n", [ORACLE]),
    ("a point on the long axis goes to its end", F,
     "            let x = if r > 1.0 { r * z.x / (r - 1.0) } else { 1.0 };\n",
     "            let x = 1.0_f64.max(r - r);\n", [ORACLE]),
]

probe_lib.main(MUTANTS)
