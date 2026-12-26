//! The octree holds the cells a plain grid holds, and asks about few (#206).

use axiolid_spatial::{Octree, OctreeBlock, OctreeRefine};

/// Twice the squared distances from a point to the nearest and the farthest
/// middle of a cell of the block, in half cells.
fn spans(block: OctreeBlock, centre: [i64; 3]) -> (i64, i64) {
    (0..3).fold((0, 0), |(near, far), axis| {
        let low = 2 * block.corner[axis] as i64 + 1;
        let high = low + 2 * (block.size as i64 - 1);
        let (a, b) = (low - centre[axis], high - centre[axis]);
        let closest = if a <= 0 && b >= 0 {
            0
        } else {
            a.abs().min(b.abs())
        };
        (near + closest * closest, far + a.abs().max(b.abs()).pow(2))
    })
}

/// Cells whose middle lies between two spheres.
fn shell(cells: [usize; 3], centre: [i64; 3], (low, high): (i64, i64)) -> (Octree, usize) {
    let mut asked = 0;
    let tree = Octree::refine(cells, |block| {
        asked += 1;
        assert!((0..3).all(|axis| block.corner[axis] < cells[axis]));
        let (near, far) = spans(block, centre);
        // The nearest point is one of the block, not of a cell: a bound only.
        if near > high || far < low {
            OctreeRefine::Empty
        } else if near >= low && far <= high {
            OctreeRefine::Full
        } else if block.size == 1 {
            OctreeRefine::Empty
        } else {
            OctreeRefine::Split
        }
    });
    (tree, asked)
}

#[test]
fn it_holds_the_cells_of_the_plain_grid() {
    for (cells, centre, within) in [
        ([32, 32, 32], [31, 31, 31], (400, 700)),
        ([1, 1, 1], [1, 1, 1], (0, 5)),
        ([20, 7, 45], [10, 9, 60], (0, 900)),
        ([5, 64, 3], [4, 70, 2], (100, 3_000)),
        ([33, 2, 2], [60, 2, 2], (0, 40)),
    ] {
        let (tree, _) = shell(cells, centre, within);
        let mut count = 0;
        for z in 0..cells[2] + 1 {
            for y in 0..cells[1] + 1 {
                for x in 0..cells[0] + 1 {
                    let one = OctreeBlock {
                        corner: [x, y, z],
                        size: 1,
                    };
                    let (near, _) = spans(one, centre);
                    let inside = x < cells[0] && y < cells[1] && z < cells[2];
                    let wanted = inside && (within.0..=within.1).contains(&near);
                    assert_eq!(tree.contains([x, y, z]), wanted, "{cells:?} {x} {y} {z}");
                    count += usize::from(wanted);
                }
            }
        }
        assert_eq!(tree.cell_count(), count, "{cells:?}");
        assert!(count > 0);
        assert_eq!(tree.dimensions(), cells);
    }
}

#[test]
fn a_shell_is_found_by_asking_about_few_blocks() {
    let (tree, asked) = shell([256; 3], [256; 3], (60_000, 60_500));
    // Of 16.7 million cells, the shell takes some 190,000.
    assert!(asked < 600_000, "{asked}");
    assert!(tree.node_count() < 600_000);
    assert!(tree.cell_count() > 50_000);
}

#[test]
fn a_coarser_level_covers_the_finer_one() {
    let (tree, _) = shell([64; 3], [64; 3], (2_500, 3_000));
    let fine: Vec<OctreeBlock> = tree.blocks().collect();
    for size in [1, 4, 5, 8, 64, 200] {
        let coarse: Vec<OctreeBlock> = tree.blocks_of(size).collect();
        let least = usize::next_power_of_two(size).min(64);
        assert!(coarse.iter().all(|b| b.size >= least), "{size}");
        let holds = |b: &OctreeBlock, c: &[usize; 3]| {
            (0..3).all(|k| (b.corner[k]..b.corner[k] + b.size).contains(&c[k]))
        };
        // Every fine block in one coarse one, and none coarse without a fine one.
        for block in &fine {
            let round = coarse.iter().filter(|b| holds(b, &block.corner)).count();
            assert_eq!(round, 1, "{size}");
        }
        for block in &coarse {
            assert!(fine.iter().any(|f| holds(block, &f.corner)), "{size}");
        }
    }
    // Split down to nothing leaves nothing at any level.
    let none = Octree::refine([16; 3], |block| match block.size {
        1 => OctreeRefine::Empty,
        _ => OctreeRefine::Split,
    });
    assert_eq!((none.blocks().count(), none.blocks_of(8).count()), (0, 0));
}

#[test]
fn an_error_ends_it_and_an_empty_grid_asks_nothing() {
    let mut asked = 0;
    let ended = Octree::try_refine([8; 3], |_| {
        asked += 1;
        if asked == 4 {
            Err("enough")
        } else {
            Ok(OctreeRefine::Split)
        }
    });
    assert_eq!((ended, asked), (Err("enough"), 4));
    let empty = Octree::refine([4, 0, 4], |_| unreachable!("no cell to ask about"));
    assert_eq!((empty.cell_count(), empty.contains([0, 0, 0])), (0, false));
    assert_eq!(empty.blocks().count(), 0);
    // Split at a single cell is full.
    let all = Octree::refine([3, 2, 1], |_| OctreeRefine::Split);
    assert_eq!(all.cell_count(), 6);
}
