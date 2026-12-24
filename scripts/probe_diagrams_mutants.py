"""Mutation probe for alpha shapes in space and power diagrams (#128, ledger rows E7 and E8).

Each mutant cuts a cell in the wrong place, names the wrong neighbour or keeps the wrong tetrahedra,
and must turn a test red.
"""
import probe_lib

D = "crates/algorithms/discrete/tetrahedralize/src/"
G, A = D + "diagram.rs", D + "alpha.rs"
TESTS = ["-p", "axiolid-tetrahedralize", "--test", "diagrams"]

MUTANTS = [
    ("a cell in space cut by the wrong weight", G, "            cell.cut(way, far, other);", "            cell.cut(way, far + 0.01 * self.weights[site], other);", TESTS),
    ("a flat cell kept", G, "any(|k| past[*k] < 0.0)", "any(|k| past[*k] < 1.0)", TESTS),
    ("an edge cut for each of its faces", G, ".find(|(e, _)| *e == edge)", ".find(|(e, _)| *e == edge && false)", TESTS),
    ("the new face left off", G, "faces.push(CellFace {\n                    neighbour: Some(neighbour),", "drop(CellFace {\n                    neighbour: Some(neighbour),", TESTS),
    ("cells left about their sites", G, "                points.push(self.points[*k] + at);", "                points.push(self.points[*k] + 0.0 * at);", TESTS),
    ("far points too near", G, "        let height = 4.0 * spread", "        let height = 0.1 * spread", TESTS),
    ("sides named after the site before", G, "if past[j] > 0.0 { Some(other) } else { side }", "if past[j] > 0.0 { side } else { Some(other) }", TESTS),
    ("spheres measured by half", A, "T::from_f64(2.0)", "T::from_f64(4.0)", TESTS),
    ("a sphere as large as the radius left out", A, "!= Ok(Sign::Positive)", "== Ok(Sign::Negative)", TESTS),
    ("faces between two kept", A, "next.is_none_or(|next| !kept[next])", "next.is_none_or(|next| kept[next])", TESTS),
    ("faces turned inward", A, "[[b, c, d], [a, d, c], [a, b, d], [a, c, b]]", "[[b, d, c], [a, c, d], [a, d, b], [a, b, c]]", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
