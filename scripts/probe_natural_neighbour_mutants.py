"""Mutation probe for natural-neighbour interpolation (#143, ledger row H5).

Each mutant takes a cell from the wrong sites or with the wrong corners, answers where there is
no answer, or blends an interpolant wrongly. Each must turn `tests/natural.rs` red, whose oracle
is the Voronoi cells cut out by bisectors alone and the fields each interpolant reproduces.
"""
import probe_lib

N = "crates/algorithms/planar/triangulate/src/natural.rs"
TESTS = ["-p", "axiolid-triangulate", "--test", "natural"]

MUTANTS = [
    ("only the triangle the point is in", N,
     "                if in_circumcircle(a, b, c, at) {", "                if false && in_circumcircle(a, b, c, at) {"),
    ("a triangle's circle not asked", N,
     "                if in_circumcircle(a, b, c, at) {", "                if in_circumcircle(a, b, c, at) || triangles.len() < 5 {"),
    ("an old corner of the cell left out", N,
     "                corners.push(centre(a, b, c));\n                let twin", "                if corners.len() < 2 {\n                    corners.push(centre(a, b, c));\n                }\n                let twin"),
    ("shares not over their total", N, "            share.1 /= total;\n", "            share.1 /= total * 1.000_001;\n"),
    ("a point on the hull not on its edge", N,
     "            if lost || decided(orient2d(a, b, at)) == Sign::Zero {", "            if lost && decided(orient2d(a, b, at)) == Sign::Zero {"),
    ("the ends of a hull edge the other way round", N,
     "vec![(u, 1.0 - t), (v, t)]", "vec![(u, t), (v, 1.0 - t)]"),
    ("a site not alone on itself", N,
     "            return Ok(vec![(site, 1.0)]);\n", "            return Ok(vec![(site, 0.999)]);\n"),
    ("the outside of the hull answered", N,
     "                        return None;\n", "                        return Some(t);\n"),
    ("the areas read from far away", N,
     "        let near = |v: u32| self.site(v) - at;\n",
     "        let near = |v: u32| (self.site(v) + at * 1e6) - at * 1e6 - at;\n"),
    ("the areas about the corner that runs off", N,
     "            let about = corners[1];", "            let about = corners[0];"),
    ("a share below nothing given", N,
     "        shares.retain(|share| share.1 > 0.0 || share.1.is_nan());\n", ""),
    ("a point off the edge only by what f64 cannot tell", N,
     "            if lost || decided(", "            if lost && false || decided("),
    ("a share that misses its point answered", N,
     "        if error.is_nan() || error > REPRODUCED {", "        if false {"),
    ("a gradient by distance alone", N,
     "            let weight = share / d.dot(d);", "            let weight = share / share / d.dot(d);"),
    ("a gradient by share alone", N,
     "            let weight = share / d.dot(d);", "            let weight = share;"),
    ("neighbours of a hull site on one side", N,
     "            e = next(self.tri.halfedges[e] as usize);\n            out.push(self.edge(e)[1]);\n",
     "            e = next(self.tri.halfedges[e] as usize);\n"),
    ("the planes not blended", N,
     "        Ok((alpha * flat + square * planes / near) / (alpha + square))", "        Ok(planes / near + 0.0 * (alpha * flat + square))"),
    ("the blend the wrong way", N,
     "        Ok((alpha * flat + square * planes / near) / (alpha + square))", "        Ok((square * flat + alpha * planes / near) / (alpha + square))"),
    ("a merged site without a gradient", N,
     "            gradients[merged.input as usize] = gradients[merged.kept as usize];\n", "            let _ = merged;\n"),
    ("any number of values", N, "        if found == expected {", "        if found <= expected {"),
]

probe_lib.main(MUTANTS, tests=[TESTS], timeout=600, reject_uncompiled=True, baseline=True)
