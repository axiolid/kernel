"""Mutation probe for node families, side tables and located refusals (#211, #212, ADR 0116).

Each mutant names a node wrongly, loses one on the way through a graph, mixes up
two graphs or says that a refusal arose elsewhere, and must turn a test red.
"""
import probe_lib

G = "crates/representations/modeling/graph/src/"
F, T, W = G + "family.rs", G + "table.rs", G + "graph.rs"
C = "crates/execution/compile/src/compiler.rs"
X = "crates/execution/compile/src/exact.rs"
TESTS = [
    ["-p", "axiolid-model", "--lib"],
    ["-p", "axiolid-mesh-compile", "--test", "node_families"],
]

MUTANTS = [
    ("two families of one name", F, 'OffsetSurface => "offset surface"', 'OffsetSurface => "offset curve"', TESTS),
    ("a relation taken for another", F, "Self::Trimmed { .. } => NodeFamily::TrimmedCurve", "Self::Trimmed { .. } => NodeFamily::OffsetCurve", TESTS),
    ("a node of another graph has a value", T, "        own.then(|| self.values.get(node.index())?.as_ref())\n            .flatten()", "        let _ = own;\n        self.values.get(node.index())?.as_ref()", TESTS),
    ("a node of another graph takes a place", T, "        if !node.belongs_to(*self.owner.get_or_insert(node.graph())) {", "        if !node.belongs_to(*self.owner.get_or_insert(node.graph())) && false {", TESTS),
    ("the values not in their places", T, "        Ok(self.values[node.index()].replace(value))", "        Ok(self.values[0].replace(value))", TESTS),
    ("the references of a node not followed", W, "                    reached[reference.index()] = true;\n", "                    let _ = reference;\n", TESTS),
    ("the roots of another graph taken for its own", W, "            if self.get(*root).is_some() {", "            if root.index() < self.nodes.len() {", TESTS),
    ("a node that is no body refused without its family", C, "                input: other.family().name(),\n            }),\n        }\n    }\n\n    /// Read", '                input: "node",\n            }),\n        }\n    }\n\n    /// Read', TESTS),
    ("a refusal said to be the root's", C, "            *at = key.id;\n", "            let _ = key;\n", TESTS),
    ("an exact refusal said to be the root's", X, "                Some(operand) => at = operand,", "                Some(_) => return at,", TESTS),
]

probe_lib.main(MUTANTS, timeout=1800, reject_uncompiled=True, baseline=True)
