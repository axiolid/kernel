"""Mutation probe for sections that meet themselves at a vertex (#479, ADR 0091).

Each mutant joins or parts the chains there otherwise than the rings of the cut do, loses
a run or the end of one, takes a sheet that passes through itself, or drops the point two
chains touch at. Each must turn the unit tests of the section modules or
`tests/section_request.rs` red, whose blocks and sheets of random heights compare every
chain with the rings and the curve's length. Not probed: that a pinch beside a region is
looked for before the rings are traced (`pinched`): without it they are traced always, for
the same chains and more work.
"""
import probe_lib

K = "crates/algorithms/reference/src/section/cut_regions.rs"
C = "crates/algorithms/reference/src/section/chains.rs"
Q = "crates/algorithms/reference/src/section/request.rs"
TESTS = [
    ["-p", "axiolid-reference", "--lib", "section"],
    ["-p", "axiolid-reference", "--test", "section_request"],
]

MUTANTS = [
    ("a solid's chains are joined without its rings", C,
     "    if ctx.role == SectionRole::Solid && (saddle || pinched(inputs)?) {\n",
     "    if false && ctx.role == SectionRole::Solid && (saddle || pinched(inputs)?) {\n"),
    ("a pinch beside a region joins the chain through it", C,
     "&& (saddle || pinched(inputs)?) {\n", "&& (saddle || (false && pinched(inputs)?)) {\n"),
    ("a region edge is no part of a pinch", C,
     "        .any(|&(from, _)| !leaving.insert(NodeKey::Vertex(from))))\n",
     "        .any(|&(from, _)| false && !leaving.insert(NodeKey::Vertex(from))))\n"),
    ("a run starts on its second node", K,
     "                if run.is_empty() {\n                    run.push(edge.from);\n                }\n", ""),
    ("runs along one ring are one chain", K,
     "            } else if !run.is_empty() {\n                runs.push((std::mem::take(&mut run), false));\n            }\n",
     "            } else if !run.is_empty() && index == region + count {\n                runs.push((std::mem::take(&mut run), false));\n            }\n"),
    ("a sheet's segments pair the other way round", K,
     "        let onward = &spokes[(index + count - 1) % count];\n        let (into, out)",
     "        let onward = &spokes[(index + 1) % count];\n        let (into, out)"),
    ("a sheet through itself is joined somehow", K,
     "        left == 0\n    };\n", "        true\n    };\n"),
    ("two may be left over at a sheet's boundary", K,
     "        left <= 1\n", "        left <= 0\n"),
    ("a chain of a sheet passes a vertex twice", C,
     "        if let Some(&at) = position.get(&node) {\n",
     "        if let Some(&at) = position.get(&node).filter(|_| false) {\n"),
    ("the point two chains touch at is dropped", C,
     "ctx.region_vertices.contains(&vertex) || ctx.saddles.contains(&vertex)",
     "ctx.region_vertices.contains(&vertex)"),
    ("two segments make a saddle", Q,
     "(count > 2).then_some(vertex)", "(count > 1).then_some(vertex)"),
]

probe_lib.main(MUTANTS, tests=TESTS, timeout=600)
