"""Mutation probe for how far from its operands' surfaces a boolean's mesh can be
wrong (#513, ADR 0080).

The comparison (`axiolid-inspect`'s `agreement.rs`): each mutant leaves out one
part of the argument (a result's surface let through, a point not compared, a
plane called covered at its rim or across its opening, a prism that is no
neighbourhood, a distance too small, a mesh that does not close) or turns a
crossing or an operator round. Each must turn `tests/agreement.rs` red.

The report (`axiolid-mesh-compile`): an operand's bound left out or not placed, a
half-space turned round, an operand without a bound let through, a boolean's own
value read off its contributions. Each must turn `tests/disagreement.rs` red.

Not listed, as no input within reach tells them apart: the overlap of the pieces
(it only matters at a rounding of the cut), the choice of the axis a box is
halved along and the number of triangles it is halved down to (work, not verdict),
and the rounding terms of a placed plane's normal and of the comparison's margin.
"""
import probe_lib

A = "crates/algorithms/query/inspect/src/agreement.rs"
O = "crates/execution/compile/src/deviation/operands.rs"
D = "crates/execution/compile/src/deviation.rs"
C = "crates/execution/compile/src/compiler.rs"
T = "crates/execution/compile/src/channels/transform.rs"
AGREE = [
    ["-p", "axiolid-inspect", "--lib", "agreement"],
    ["-p", "axiolid-inspect", "--test", "agreement"],
]
REPORT = ["-p", "axiolid-mesh-compile", "--test", "disagreement"]

MUTANTS = [
    ("a stray surface is let through", A,
     "            if let Some(at) = polygon.first() {\n",
     "            if let Some(at) = polygon.first().filter(|_| false) {\n", AGREE),
    ("the part beyond a prism's side is lost", A,
     "            out.extend(rest.part(Plane {\n", "            drop(rest.part(Plane {\n", AGREE),
    ("a cut's new face runs in no order", A,
     "    let along = y / (x.abs() + y.abs());\n",
     "    let along = (7.0 * y / (x.abs() + y.abs())).fract();\n", AGREE),
    ("no point is compared", A,
     "        if point.result != i32::from(self.expression.holds(&inside)) {\n",
     "        if false && point.result != i32::from(self.expression.holds(&inside)) {\n", AGREE),
    ("only one side of a flat area is judged", A,
     "        for sign in [1.0, -1.0] {\n            self.step(1)?;\n            let mut side",
     "        for sign in [1.0] {\n            self.step(1)?;\n            let mut side", AGREE),
    ("a plane is covered across its opening", A,
     "        covered.then_some(plane)\n", "        (covered || true).then_some(plane)\n", AGREE),
    ("a fin covers its plane", A,
     "            if along * *seen < 0.0\n", "            if false && along * *seen < 0.0\n", AGREE),
    ("a bent area is flat", A,
     "                    .any(|p| plane.over(*p).abs() > FLAT * self.reach)\n",
     "                    .any(|p| plane.over(*p).abs() > 1e3 * self.reach)\n", AGREE),
    ("prisms are half as thick", A,
     "                    .fold(Scalar::NEG_INFINITY, Scalar::max)\n                    + reach,\n",
     "                    .fold(Scalar::NEG_INFINITY, Scalar::max)\n                    + 0.2 * reach,\n", AGREE),
    ("a prism's corners are not measured", A,
     "        .map(|f| f.spread)\n        .fold((SLAB + FLAT) * reach, Scalar::max);\n",
     "        .map(|f| f.spread)\n        .fold((SLAB + FLAT) * reach, |m, _| m);\n", AGREE),
    ("a crossing counts the wrong way", A,
     "    Some(if start == Sign::Negative { 1 } else { -1 })\n",
     "    Some(if start == Sign::Negative { -1 } else { 1 })\n", AGREE),
    ("a difference is an intersection", A,
     "                    BooleanOperator::Difference => [false, false, true, false],\n",
     "                    BooleanOperator::Difference => [false, false, false, true],\n", AGREE),
    ("a union is a symmetric difference", A,
     "                    BooleanOperator::Union => [false, true, true, true],\n",
     "                    BooleanOperator::Union => [false, true, true, false],\n", AGREE),
    ("a boolean with no end is compared", A,
     "    if expression.beyond(&bodies)[1] {\n", "    if false && expression.beyond(&bodies)[1] {\n", AGREE),
    ("an open mesh is compared", A,
     "    if net.values().any(|&n| n != 0) {\n",
     "    if net.values().any(|&n| n > 99) {\n", AGREE),
    ("an operand wound twice is a body", A,
     "                (None, 0) => false,\n                (None, 1) => true,\n",
     "                (None, 0) => false,\n                (None, 1 | 2) => true,\n", AGREE),
    ("a half-space is its other side", A,
     "(point.at - *on).dot(*outward) < 0.0", "(point.at - *on).dot(*outward) > 0.0", AGREE),
    ("a reach within the rounding is taken", A,
     "    if margin.is_nan() || reach < 1e3 * margin {\n", "    if margin.is_nan() {\n", AGREE),
    ("the operands' own bound is left out", O,
     "            Some((bound + near).next_up())\n", "            Some((0.0 * bound + near).next_up())\n", REPORT),
    ("the lesser of two operands' bounds", O,
     "                    a.max(b),\n", "                    a.min(b),\n", REPORT),
    ("an operand without a bound is exact", O,
     "Some((BooleanOperand::Solid(mesh), (*bound)?))", "Some((BooleanOperand::Solid(mesh), bound.unwrap_or(0.0)))", REPORT),
    ("a placement does not stretch an operand's bound", O,
     "                stretch(transform),\n", "                0.0 * stretch(transform) + 1.0,\n", REPORT),
    ("a placed boolean forgets its own value's stretch", D,
     "            self.1.map(|value| grown(value, factor, rounding + frame)),\n",
     "            self.1.map(|value| grown(value, 0.5 * factor, rounding + frame)),\n", REPORT),
    ("a one-sided bound is a displacement", D,
     "            .zip(bound.value().zip(mesh_to_exact))\n            .map(|(worst, (a, b))| worst.max(a).max(b));\n",
     "            .zip(bound.value())\n            .map(|(worst, a)| worst.max(a));\n", REPORT),
    ("a collection takes its last member's", D,
     "        let disagreement = self.1.zip(other.disagreement()).map(|(a, b)| a.max(b));\n",
     "        let disagreement = self.1.zip(other.disagreement()).map(|(_, b)| b);\n", REPORT),
    ("a boolean reads its value off its contributions", C,
     "                built.deviation = built.deviation.with_disagreement(disagreement);\n",
     "                let _ = disagreement;\n", REPORT),
    ("a half-space keeps the side its flag denies", C,
     "                    let outward = if half_space.agreement {\n", "                    let outward = if !half_space.agreement {\n", REPORT),
    ("a mirrored mesh is inside out", T,
     "    let mut mesh = TriMesh::new(positions, source.indices.clone());\n    if transform.matrix3.determinant() < 0.0 {\n",
     "    let mut mesh = TriMesh::new(positions, source.indices.clone());\n    if false {\n", REPORT),
]

probe_lib.main(MUTANTS, timeout=1200)
