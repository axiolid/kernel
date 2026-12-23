"""Mutation probe for the homotopy of paths on a mesh (#144, ledger row D20).

Each mutant misreads a path on the double cover, cuts the surface open wrongly, or solves the
word problem of the wrong group. Each must turn `tests/homotopy.rs` red, whose oracle is the
universal cover of grids and deformations on a double torus, or the unit test that holds
Dehn's algorithm against the isometries of the hyperbolic octagon.
"""
import probe_lib

H = "crates/algorithms/query/inspect/src/homotopy.rs"
TESTS = ["-p", "axiolid-inspect", "--lib", "--test", "homotopy"]

MUTANTS = [
    ("a lift that need not close", H,
     "        Ok(lifted == self.over[&start] && ", "        Ok((lifted == lifted) && "),
    ("a second path run forward", H,
     "        let back = second.iter().rev().skip(1);", "        let back = second.iter().skip(1);"),
    ("ends that differ compared", H,
     "        if first.first() != second.first() || first.last() != second.last() {",
     "        if first.last() != second.last() {"),
    ("a generator without its direction", H,
     "            Side::Generator(k) => word.push(2 * k + (step.get() & 1)),",
     "            Side::Generator(k) => word.push(2 * k),"),
    ("a diagonal read one way", H,
     "                let [from, to] = if forward { ends } else { [ends[1], ends[0]] };",
     "                let _ = forward;\n                let [from, to] = ends;"),
    ("a diagonal against the polygon not inverted", H,
     "word.extend(letters[to..from].iter().rev().map(|&l| inverse(l)));",
     "word.extend(letters[to..from].iter().rev());"),
    ("a diagonal against the polygon in its order", H,
     "word.extend(letters[to..from].iter().rev().map(|&l| inverse(l)));",
     "word.extend(letters[to..from].iter().map(|&l| inverse(l)));"),
    ("a triangle tree that crosses the vertex tree", H,
     "                if self.sides[edge] != Side::Tree && !reached[beside.index()] {",
     "                if !reached[beside.index()] {"),
    ("a surface with boundary cut as a closed one", H,
     "        let closed = !halfedges.iter().any(|&h| bare(&self.cover, h));",
     "        let closed = !halfedges.iter().any(|&h| bare(&self.cover, h) && false);"),
    ("a torus's group taken for free", H,
     "        } else if generators == 2 {\n            Group::Commutative",
     "        } else if generators == 2 {\n            Group::Free"),
    ("a double torus's group taken for commutative", H,
     "        } else if generators == 2 {", "        } else if generators >= 2 {"),
    ("a double torus's group taken for free", H,
     "        self.groups.push(if !closed || generators == 0 {",
     "        self.groups.push(if !closed || generators != 2 {"),
    ("letters round the polygon without their direction", H,
     "                letters.push(2 * k + (h.get() & 1));", "                letters.push(2 * k);"),
    ("a corner placed after its side", H,
     "                self.corner[h] = letters.len();", "                self.corner[h] = letters.len() + usize::from(h != root);"),
    ("a run that is not long enough", H, "            if 2 * run > n {", "            if run == n {"),
    ("the relator read forward only", H,
     "        for backward in [false, true] {", "        for backward in [false] {"),
    ("the rest of a relator not inverted", H,
     "(run..n).rev().map(|k| inverse(along(place, k, backward)));",
     "(run..n).map(|k| along(place, k, backward));"),
    ("a cover glued without turning over", H,
     "            let other = sheet ^ usize::from(along == against);", "            let other = sheet;"),
    ("the second sheet wound as the first", H,
     "            if sheet == 1 {", "            if sheet == 2 {"),
    ("a letter not cancelled", H,
     "        if out.last() == Some(&inverse(letter)) {", "        if out.is_empty() && out.last() == Some(&inverse(letter)) {"),
]

probe_lib.main(MUTANTS, tests=[TESTS], timeout=600, reject_uncompiled=True, baseline=True)
