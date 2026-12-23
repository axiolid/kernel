"""Mutation probe for trims of a closed curve round its seam (#524, ADR 0101).

Each mutant takes the part the trim leaves out for one of the readers, loses the period a
window above is read by, reads an open curve as closed, or misplaces an end. Each must turn
`tests/closed_curve_trims.rs` red.
"""
import probe_lib

S = "crates/execution/compile/src/station/seam.rs"
T = "crates/execution/compile/src/station/trim.rs"
B = "crates/execution/compile/src/station/basis.rs"
L = "crates/execution/compile/src/station/selector.rs"
P = "crates/execution/compile/src/polyline.rs"
D = "crates/execution/compile/src/directrix.rs"
E = "crates/execution/compile/src/directrix/pieces.rs"
TESTS = ["-p", "axiolid-mesh-compile", "--release", "--test", "closed_curve_trims"]

MUTANTS = [
    ("the part between the selectors", S,
     "        if !self.passed((a, b), sense) {\n", "        if true {\n"),
    ("any curve is closed", S,
     "        (first.distance(last) <= near).then_some(Self {", "        (near > 0.0).then_some(Self {"),
    ("a parameter past the end is taken to it", S,
     "        if !(x >= self.start - slack && y <= self.end + slack) {\n", "        if false {\n"),
    ("the domain's start forgotten", S,
     "        Ok((lo + self.start, hi + self.start))\n", "        Ok((lo, hi))\n"),
    ("no lap past the seam", S,
     "            turn += 1.0;\n", "            break;\n"),
    ("a repeated first point swept twice", S,
     "            let to = (hi - base).min(self.back);\n", "            let to = (hi - base).min(self.end);\n"),
    ("a conic carried by a relation sorted", S,
     "        self.periodic || (b > a) != sense\n", "        !self.periodic && (b > a) != sense\n"),
    ("a surface curve not looked through", S,
     "            }) => Self::carried(graph, *curve_3d, depth + 1),\n", "            }) => None,\n"),
    ("a placed curve not looked through", S,
     "                Self::carried(graph, placed.source, depth + 1)\n", "                None\n"),
    ("a length against the sense from the start", S,
     "        Some(seam) if length < 0.0 => seam.end,\n", ""),
    ("a window on the trim has no period", T,
     "        Ok((own, round.or(carrier.period())))\n", "        let _ = round;\n        Ok((own, carrier.period()))\n"),
    ("a station in one piece", B,
     "                    let laps = seam.map_or_else(|| vec![(lo, hi)], |seam| seam.laps((lo, hi)));\n",
     "                    let laps = seam.map_or_else(|| vec![(lo, hi)], |seam| seam.laps((lo, hi))[..1].to_vec());\n"),
    ("a relation's arc length from its start", L,
     "            let from = super::seam::length_from(StationCurve::Three(&curve), length);\n",
     "            let from = 0.0;\n"),
    ("a polyline of the first part only", P,
     "            laps.len(),\n            |k, budget| compile(Some(laps[k]), budget),",
     "            1,\n            |k, budget| compile(Some(laps[k]), budget),"),
    ("a sampled sweep keeps the part between the selectors", D,
     "                laps_round_seam(graph, *basis, (a, b), *sense_agreement, range, options)?\n            {\n                let mut out",
     "                None::<Vec<(Scalar, Scalar)>>\n            {\n                let mut out"),
    ("a sweep range replaces the trim", D,
     "        Some(range) => crate::station::narrowed(span, seam.period_on(span), range, Some(slack))?,\n",
     "        Some(range) => (range.0.min(range.1), range.0.max(range.1)),\n"),
    ("a corner between two parameters left out", D,
     "    out.extend(inner.map(vertex));\n", "    let _ = inner;\n"),
    ("a placed part not placed", D,
     "                .map(|p| transform.transform_point3(p))\n                .collect())\n        }\n        Some(GeometryNode::Curve2(curve)) => {",
     "                .map(|p| if true { p } else { transform.transform_point3(p) })\n                .collect())\n        }\n        Some(GeometryNode::Curve2(curve)) => {"),
    ("a report of the part the trim leaves out", D,
     "                    _ => DirectrixKind::Other(\"trim round the seam of a closed directrix\"),\n",
     "                    _ => classified(curve, clamped_span(curve, Some((a, b)))?),\n"),
    ("a pinched seam read as its start", D,
     "        Ok(0.0) => Ok(0.0),\n        _ => Err(error),\n", "        _ => Ok(0.0),\n"),
    ("the seam named by a point refused", D,
     "        Ok(0.0) => Ok(0.0),\n        _ => Err(error),\n", "        _ => Err(error),\n"),
    ("a range on a loop sweeps the loop", E,
     "                if (d.start, d.end) != (natural.start, natural.end) {\n", "                if false {\n"),
]

probe_lib.main(MUTANTS, tests=[TESTS], timeout=900, reject_uncompiled=True, baseline=True)
