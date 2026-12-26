"""Mutation probe for the octree and the level sets found with it (#206).

`axiolid_spatial::Octree` stores the full cells of a grid as blocks, and
`level_set_bounded` rules out blocks of cells by one value at their middle. Each
mutant rules out too much, too little or the wrong block, and must turn
the octree's or the extraction's tests red.

Runs on `scripts/probe_lib.py`: each mutant in its own process group under a
timeout that kills the group, the source always restored, and a missing or
ambiguous anchor aborts the probe. A mutant that does not compile counts as
BROKEN, not killed.
"""
import probe_lib

O = "crates/algorithms/query/spatial/src/octree.rs"
L = "crates/algorithms/sampled/levelset/src/lib.rs"
TREE = [["-p", "axiolid-spatial", "--test", "octree"]]
MESH = [["-p", "axiolid-levelset", "--test", "bounded"]]

MUTANTS = [
    ("blocks outside the grid are asked about", O,
     "                        if (0..3).all(|axis| part.corner[axis] < cells[axis]) {",
     "                        if (0..3).any(|axis| part.corner[axis] < cells[axis]) {", TREE),
    ("a cell looked up along swapped axes", O,
     "                    node = first + bit(0) + bit(1) + bit(2);",
     "                    node = first + 2 * bit(0) + bit(1) / 2 + bit(2);", TREE),
    ("a coarse level lists blocks that hold nothing", O,
     "                    Node::Split(_) if self.holds_any(node) => return Some(block),",
     "                    Node::Split(_) => return Some(block),\n"
     "                    #[allow(unreachable_patterns)]\n"
     "                    Node::Split(_) if self.holds_any(node) => return Some(block),", TREE),
    ("cells beyond the grid are counted", O,
     "                .map(|axis| block.size.min(self.cells[axis] - block.corner[axis]))",
     "                .map(|_| block.size)", TREE),
    ("a block's reach is that of its faces, not of its corners", L,
     "half * 3.0f64.sqrt();", "half;", MESH),
    ("the steepness is left out of the reach", L,
     "        let reach = steepness * edge_length", "        let reach = edge_length", MESH),
    ("an inside block at the shell is ruled out", L,
     "clear && (value > 0.0 || !shell)", "clear && (value > 0.0 || shell || !shell)", MESH),
    ("cells not in the grid's order", L,
     "    near.sort_unstable_by_key(|&[i, j, k]| (k, j, i));",
     "    near.sort_unstable();", MESH),
    ("nothing is ruled out", L,
     "            OctreeRefine::Empty\n", "            OctreeRefine::Split\n", MESH),
]

probe_lib.main(MUTANTS, timeout=900, reject_uncompiled=True)
