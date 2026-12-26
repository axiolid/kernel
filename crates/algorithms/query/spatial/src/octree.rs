//! A sparse octree over a box of unit cells (#206).
//!
//! [`crate::Bvh`] sorts objects and [`crate::PointIndex`] points. An octree sorts
//! space: which cells of a grid hold something, where most hold nothing. A
//! caller that can rule out a whole block of cells at once, as one can from a
//! single value of a distance function, never looks at the cells inside.
//!
//! [`Octree::refine`] starts from one block and asks about it: is it empty, is it
//! full, or is it to be split into eight? So the work and the memory go with the
//! boundary between empty and full, not with the grid. The first use is the
//! adaptive extraction of `axiolid-levelset`.

use core::convert::Infallible;

/// A cube of cells: those from `corner` on, `size` along each axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct OctreeBlock {
    /// The first cell along each axis.
    pub corner: [usize; 3],
    /// Cells along each axis, a power of two. The block may reach beyond the
    /// grid; cells there do not count.
    pub size: usize,
}

/// What a caller says of a block.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OctreeRefine {
    /// No cell of it holds anything.
    Empty,
    /// Every cell of it holds something.
    Full,
    /// Some may: ask about its eight halves. A single cell counts as full.
    Split,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Node {
    Empty,
    Full,
    /// Its eight children start here, x fastest.
    Split(usize),
}

/// The full cells of a grid, stored as blocks.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Octree {
    cells: [usize; 3],
    size: usize,
    nodes: Vec<Node>,
}

impl Octree {
    /// The octree over a grid of `cells`, by what `ask` says of its blocks.
    ///
    /// Blocks are asked about before the blocks in them, in an order that
    /// depends on the grid and the answers only, and never one wholly outside the
    /// grid.
    #[must_use]
    pub fn refine(cells: [usize; 3], mut ask: impl FnMut(OctreeBlock) -> OctreeRefine) -> Self {
        match Self::try_refine(cells, |block| Ok::<_, Infallible>(ask(block))) {
            Ok(tree) => tree,
            Err(never) => match never {},
        }
    }

    /// [`Self::refine`], ended by the first error `ask` answers with.
    ///
    /// # Errors
    ///
    /// That error.
    pub fn try_refine<E>(
        cells: [usize; 3],
        mut ask: impl FnMut(OctreeBlock) -> Result<OctreeRefine, E>,
    ) -> Result<Self, E> {
        // The largest power of two there is holds every grid's cells but those
        // of one longer than memory.
        let longest = cells.into_iter().max().unwrap_or(0);
        let size = longest
            .checked_next_power_of_two()
            .unwrap_or(1 << (usize::BITS - 1));
        let mut nodes = vec![Node::Empty];
        let root = OctreeBlock {
            corner: [0; 3],
            size,
        };
        let mut open = if cells.contains(&0) {
            Vec::new()
        } else {
            vec![(0, root)]
        };
        while let Some((at, block)) = open.pop() {
            nodes[at] = match ask(block)? {
                OctreeRefine::Empty => Node::Empty,
                OctreeRefine::Split if block.size > 1 => {
                    let first = nodes.len();
                    nodes.resize(first + 8, Node::Empty);
                    // The last pushed is asked first: child 0.
                    for child in (0..8).rev() {
                        let part = eighth(block, child);
                        if (0..3).all(|axis| part.corner[axis] < cells[axis]) {
                            open.push((first + child, part));
                        }
                    }
                    Node::Split(first)
                }
                OctreeRefine::Full | OctreeRefine::Split => Node::Full,
            };
        }
        Ok(Self { cells, size, nodes })
    }

    /// Cells of the grid along each axis.
    #[must_use]
    pub const fn dimensions(&self) -> [usize; 3] {
        self.cells
    }

    /// Whether the cell is full; one outside the grid is not.
    #[must_use]
    pub fn contains(&self, cell: [usize; 3]) -> bool {
        if (0..3).any(|axis| cell[axis] >= self.cells[axis]) {
            return false;
        }
        let (mut node, mut half) = (0, self.size / 2);
        loop {
            match self.nodes[node] {
                Node::Empty => return false,
                Node::Full => return true,
                Node::Split(first) => {
                    let bit = |axis: usize| usize::from(cell[axis] & half != 0) << axis;
                    node = first + bit(0) + bit(1) + bit(2);
                    half /= 2;
                }
            }
        }
    }

    /// The full blocks, each as large as it was found, in the order they were asked
    /// about.
    pub fn blocks(&self) -> impl Iterator<Item = OctreeBlock> + '_ {
        self.blocks_of(1)
    }

    /// The blocks of `size` cells that hold a full cell, and the larger ones that are
    /// full throughout: the tree at a coarser level of detail. `size` counts
    /// as the next power of two.
    pub fn blocks_of(&self, size: usize) -> impl Iterator<Item = OctreeBlock> + '_ {
        let least = size.checked_next_power_of_two().unwrap_or(self.size);
        let root = OctreeBlock {
            corner: [0; 3],
            size: self.size,
        };
        let mut open = vec![(0, root)];
        core::iter::from_fn(move || {
            while let Some((node, block)) = open.pop() {
                match self.nodes[node] {
                    Node::Empty => {}
                    Node::Full => return Some(block),
                    Node::Split(first) if block.size > least => {
                        open.extend((0..8).rev().map(|c| (first + c, eighth(block, c))));
                    }
                    Node::Split(_) if self.holds_any(node) => return Some(block),
                    Node::Split(_) => {}
                }
            }
            None
        })
    }

    fn holds_any(&self, node: usize) -> bool {
        match self.nodes[node] {
            Node::Empty => false,
            Node::Full => true,
            Node::Split(first) => (first..first + 8).any(|child| self.holds_any(child)),
        }
    }

    /// How many cells of the grid are full.
    #[must_use]
    pub fn cell_count(&self) -> usize {
        let within = |block: OctreeBlock| {
            (0..3)
                .map(|axis| block.size.min(self.cells[axis] - block.corner[axis]))
                .product::<usize>()
        };
        self.blocks().map(within).sum()
    }

    /// How many blocks the tree keeps, empty ones among them.
    #[must_use]
    pub fn node_count(&self) -> usize {
        self.nodes.len()
    }
}

fn eighth(block: OctreeBlock, child: usize) -> OctreeBlock {
    let size = block.size / 2;
    let at = |axis: usize| block.corner[axis] + size * (child >> axis & 1);
    OctreeBlock {
        corner: [at(0), at(1), at(2)],
        size,
    }
}
