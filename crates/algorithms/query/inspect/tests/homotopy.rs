//! Homotopy of edge paths (#144).
//!
//! The oracle on grids glued into an annulus, a torus, a Möbius band or a Klein bottle is their
//! universal cover, the plane or a strip of it, written here from the gluing alone: a closed
//! path is contractible exactly where its lift closes. On a double torus it is what a homotopy
//! is made of: pushing a path across a triangle, or putting in or taking out a spur, changes no
//! answer.

use axiolid_core::Point3;
use axiolid_inspect::{topology, PathError, PathHomotopy, TopologyError};
use axiolid_mesh::TriMesh;

mod surfaces;
use surfaces::{glued_grid, projective_plane, slab_with_holes};

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 20) as usize % n
    }
}

/// [`glued_grid`] unrolled.
#[derive(Clone, Copy, Debug)]
struct Grid {
    n: i64,
    m: i64,
    twist: bool,
    close: bool,
}

type Lift = (i64, i64);

impl Grid {
    fn mesh(self) -> TriMesh {
        glued_grid(self.n as u32, self.m as u32, self.twist, self.close)
    }

    fn turned(self, copy: i64) -> bool {
        self.twist && copy.rem_euclid(2) == 1
    }

    /// The vertex under a point of the cover: each copy of the grid to the right of the
    /// first is glued on turned over where the grid is.
    fn under(self, (x, y): Lift) -> u32 {
        let mut y = if self.turned(x.div_euclid(self.n)) {
            self.m - y
        } else {
            y
        };
        if self.close {
            y = y.rem_euclid(self.m);
        }
        (y * self.n + x.rem_euclid(self.n)) as u32
    }

    fn beside(self, (x, y): Lift) -> Vec<Lift> {
        // The diagonals rise in a copy that is not turned over, and fall in one that is.
        let rise = |copy: i64| if self.turned(copy) { -1 } else { 1 };
        let (right, left) = (x.div_euclid(self.n), (x - 1).div_euclid(self.n));
        let mut out = vec![
            (x + 1, y),
            (x - 1, y),
            (x, y + 1),
            (x, y - 1),
            (x + 1, y + rise(right)),
            (x - 1, y - rise(left)),
        ];
        out.retain(|&(_, y)| self.close || (0..=self.m).contains(&y));
        out
    }

    /// A path of `steps` random steps from `from`, and then home to `home` where one is given.
    fn walk(self, rng: &mut Rng, from: Lift, steps: usize, home: Option<Lift>) -> Vec<Lift> {
        let mut path = vec![from];
        let mut at = from;
        for _ in 0..steps {
            let beside = self.beside(at);
            at = beside[rng.below(beside.len())];
            path.push(at);
        }
        while let Some(home) = home.filter(|&home| home != at) {
            at = if at.0 == home.0 || (at.1 != home.1 && rng.below(2) == 0) {
                (at.0, at.1 + (home.1 - at.1).signum())
            } else {
                (at.0 + (home.0 - at.0).signum(), at.1)
            };
            path.push(at);
        }
        path
    }

    fn below(self, path: &[Lift]) -> Vec<u32> {
        path.iter().map(|&at| self.under(at)).collect()
    }
}

const GRIDS: [Grid; 4] = [
    Grid {
        n: 6,
        m: 5,
        twist: false,
        close: true,
    },
    Grid {
        n: 6,
        m: 5,
        twist: true,
        close: true,
    },
    Grid {
        n: 6,
        m: 3,
        twist: false,
        close: false,
    },
    Grid {
        n: 7,
        m: 3,
        twist: true,
        close: false,
    },
];

#[test]
fn a_path_is_contractible_where_its_lift_closes() {
    let mut rng = Rng(0x0144_5EED);
    for grid in GRIDS {
        let paths = PathHomotopy::new(&grid.mesh()).unwrap();
        let start = (2, 1);
        // Every lift of the start within two copies: where a closed path may end.
        let lifts: Vec<Lift> = (-2 * grid.n..=3 * grid.n)
            .flat_map(|x| (-2 * grid.m..=3 * grid.m).map(move |y| (x, y)))
            .filter(|&(_, y)| grid.close || (0..=grid.m).contains(&y))
            .filter(|&at| grid.under(at) == grid.under(start))
            .collect();
        assert!(lifts.len() >= 5);
        let (mut closed, mut open) = (0, 0);
        for _ in 0..400 {
            let end = if rng.below(2) == 0 {
                start
            } else {
                lifts[rng.below(lifts.len())]
            };
            let steps = rng.below(40);
            let path = grid.walk(&mut rng, start, steps, Some(end));
            let answer = paths.contractible(&grid.below(&path)).unwrap();
            assert_eq!(answer, end == start, "{path:?}");
            if answer {
                closed += 1;
            } else {
                open += 1;
            }
        }
        assert!(closed > 150 && open > 100, "{closed} {open}");
    }
}

#[test]
fn paths_are_homotopic_where_their_lifts_end_together() {
    let mut rng = Rng(0x0144_BEEF);
    for grid in GRIDS {
        let paths = PathHomotopy::new(&grid.mesh()).unwrap();
        for _ in 0..200 {
            let start = (rng.below(6) as i64, rng.below(3) as i64);
            let steps = rng.below(30);
            let first = grid.walk(&mut rng, start, steps, None);
            let end = first[first.len() - 1];
            let second = grid.walk(&mut rng, start, 20, Some(end));
            let (first, second) = (grid.below(&first), grid.below(&second));
            assert_eq!(paths.homotopic(&first, &second), Ok(true));
            // Once more round the grid ends elsewhere, over the same vertex.
            let period = if grid.twist { 2 * grid.n } else { grid.n };
            let round = grid.walk(&mut rng, start, 20, Some((end.0 + period, end.1)));
            assert_eq!(paths.homotopic(&first, &grid.below(&round)), Ok(false));
        }
    }
}

/// Two of a Klein bottle's loops do not commute, whichever way round they are taken, though
/// they do in its homology.
#[test]
fn a_klein_bottle_is_no_torus() {
    let along = |grid: Grid, corners: &[Lift]| -> Vec<u32> {
        let mut path = vec![corners[0]];
        for &corner in corners {
            let mut at = path[path.len() - 1];
            while at != corner {
                at = (
                    at.0 + (corner.0 - at.0).signum(),
                    at.1 + if at.0 == corner.0 {
                        (corner.1 - at.1).signum()
                    } else {
                        0
                    },
                );
                path.push(at);
            }
        }
        grid.below(&path)
    };
    for (grid, commute) in [(GRIDS[0], true), (GRIDS[1], false)] {
        let paths = PathHomotopy::new(&grid.mesh()).unwrap();
        let (n, m) = (grid.n, grid.m);
        // Right, then up; and up, then right: over the same vertex on either grid.
        let first = along(grid, &[(0, 0), (n, 0), (n, m)]);
        let second = along(grid, &[(0, 0), (0, m), (n, m)]);
        assert_eq!(paths.homotopic(&first, &second), Ok(true));
        // The same loop up, from the right copy's own point of view.
        let mut up = along(grid, &[(0, 0), (n, 0)]);
        up.extend(&along(grid, &[(0, 0), (0, m)])[1..]);
        assert_eq!(paths.homotopic(&up, &second), Ok(commute));
    }
}

#[test]
fn a_loop_of_the_projective_plane_contracts_when_run_twice() {
    let mesh = projective_plane();
    let paths = PathHomotopy::new(&mesh).unwrap();
    let mut basis = topology(&mesh).unwrap().components[0]
        .homology_basis
        .clone()
        .unwrap();
    let mut once = basis.remove(0);
    once.push(once[0]);
    assert_eq!(paths.contractible(&once), Ok(false));
    let twice: Vec<u32> = once.iter().chain(&once[1..]).copied().collect();
    assert_eq!(paths.contractible(&twice), Ok(true));
}

fn at(mesh: &TriMesh, p: [i32; 3]) -> u32 {
    let wanted = Point3::new(f64::from(p[0]), f64::from(p[1]), f64::from(p[2]));
    let found = mesh.positions.iter().position(|&q| q == wanted);
    found.unwrap_or_else(|| panic!("no vertex at {p:?}")) as u32
}

/// The loop of corners `(x, y, z)` round a slab three wide and one thick, across it at `x`.
fn waist(mesh: &TriMesh, x: i32) -> Vec<u32> {
    let low = (0..=3).map(|y| [x, y, 0]);
    let high = (0..=3).rev().map(|y| [x, y, 1]);
    low.chain(high)
        .chain([[x, 0, 0]])
        .map(|p| at(mesh, p))
        .collect()
}

/// Change a path without changing its homotopy class: put in or take out a spur, or push an
/// edge across a triangle.
fn deform(mesh: &TriMesh, path: &mut Vec<u32>, rng: &mut Rng) {
    let triangles: Vec<[u32; 3]> = mesh.triangles().collect();
    let k = rng.below(path.len());
    if rng.below(3) == 0 {
        // A spur along any edge at the vertex.
        let v = path[k];
        let around: Vec<u32> = triangles
            .iter()
            .filter(|t| t.contains(&v))
            .flatten()
            .copied()
            .filter(|&w| w != v)
            .collect();
        path.splice(k..=k, [v, around[rng.below(around.len())], v]);
    }
    if k + 1 < path.len() {
        let (a, b) = (path[k], path[k + 1]);
        let over: Vec<u32> = triangles
            .iter()
            .filter(|t| t.contains(&a) && t.contains(&b))
            .flatten()
            .copied()
            .filter(|&c| c != a && c != b)
            .collect();
        path.insert(k + 1, over[rng.below(over.len())]);
    }
    // Now and then straighten what can be.
    if rng.below(2) == 0 {
        let mut k = 0;
        while k + 2 < path.len() {
            let [a, b, c] = [path[k], path[k + 1], path[k + 2]];
            if a == c {
                path.drain(k + 1..k + 3);
            } else if triangles
                .iter()
                .any(|t| [a, b, c].iter().all(|v| t.contains(v)))
            {
                path.remove(k + 1);
            } else {
                k += 1;
            }
        }
    }
}

#[test]
fn a_deformed_loop_on_a_double_torus_keeps_its_answer() {
    let mesh = slab_with_holes(5, &[1, 3]);
    let paths = PathHomotopy::new(&mesh).unwrap();
    let mut rng = Rng(0x0144_CAFE);
    let mut loops: Vec<(Vec<u32>, bool)> = vec![
        // A point.
        (vec![at(&mesh, [2, 0, 0])], true),
        // Round the waist between the holes, which bounds a half on either side.
        (waist(&mesh, 2), false),
    ];
    let mut basis = topology(&mesh).unwrap().components[0]
        .homology_basis
        .clone()
        .unwrap();
    assert_eq!(basis.len(), 4);
    for l in &mut basis {
        l.push(l[0]);
        loops.push((l.clone(), false));
    }
    for (start, want) in loops {
        for _ in 0..12 {
            let mut path = start.clone();
            for _ in 0..60 {
                deform(&mesh, &mut path, &mut rng);
            }
            assert_eq!(paths.contractible(&path), Ok(want), "{path:?}");
            if start.len() > 1 {
                assert_eq!(paths.homotopic(&path, &start), Ok(true));
                let twice: Vec<u32> = path.iter().chain(&path[1..]).copied().collect();
                assert_eq!(paths.contractible(&twice), Ok(false));
                let back: Vec<u32> = path
                    .iter()
                    .chain(start.iter().rev().skip(1))
                    .copied()
                    .collect();
                assert_eq!(paths.contractible(&back), Ok(true));
            }
        }
    }
}

/// The rim of a disc is contractible however large the disc: one grown over the surface until
/// it holds nearly every vertex runs beside each handle twice either way, so only the surface's one
/// relation shows it.
#[test]
fn the_rim_of_a_disc_over_the_whole_surface_contracts() {
    let mut rng = Rng(0x0144_D15C);
    for (holes, genus) in [(vec![1], 1), (vec![1, 3], 2), (vec![1, 3, 5], 3)] {
        let mesh = slab_with_holes(2 * genus + 1, &holes);
        let paths = PathHomotopy::new(&mesh).unwrap();
        let triangles: Vec<[u32; 3]> = mesh.triangles().collect();
        for _ in 0..20 {
            let first = triangles[rng.below(triangles.len())];
            let mut rim = first.to_vec();
            let mut held = std::collections::BTreeSet::from(first);
            // It may close in on a vertex before it takes it, so not quite all.
            for _ in 0..4000 {
                let k = rng.below(rim.len());
                let (a, b) = (rim[k], rim[(k + 1) % rim.len()]);
                // The triangle outside the disc runs its rim backwards.
                let outside = triangles.iter().find_map(|t| {
                    (0..3)
                        .find(|&i| t[i] == b && t[(i + 1) % 3] == a)
                        .map(|i| t[(i + 2) % 3])
                });
                let apex = outside.expect("a closed surface");
                if held.insert(apex) {
                    rim.insert(k + 1, apex);
                }
            }
            assert!(held.len() * 10 > mesh.positions.len() * 9, "{}", held.len());
            rim.push(rim[0]);
            assert_eq!(paths.contractible(&rim), Ok(true), "genus {genus}: {rim:?}");
        }
    }
}

/// The waist is null-homologous and separates the double torus. On a torus the loop across the
/// solid side of the slab is the same shape, and bounds a disc.
#[test]
fn a_waist_contracts_where_nothing_is_beyond_it() {
    // The hole is at x in 1..2, so beyond x = 3 is a cap.
    let torus = slab_with_holes(5, &[1]);
    let paths = PathHomotopy::new(&torus).unwrap();
    assert_eq!(paths.contractible(&waist(&torus, 3)), Ok(true));
    let double = slab_with_holes(5, &[1, 3]);
    let paths = PathHomotopy::new(&double).unwrap();
    assert_eq!(paths.contractible(&waist(&double, 5)), Ok(true));
    // Without a triangle of that cap it is a loop round a puncture.
    let mut open = double.clone();
    let cap: Vec<usize> = double
        .triangles()
        .enumerate()
        .filter(|(_, t)| t.iter().all(|&v| double.positions[v as usize].x == 5.0))
        .map(|(k, _)| k)
        .collect();
    assert_eq!(cap.len(), 6);
    open.indices.drain(cap[0] * 3..cap[0] * 3 + 3);
    let paths = PathHomotopy::new(&open).unwrap();
    assert_eq!(paths.contractible(&waist(&open, 5)), Ok(false));
    assert_eq!(paths.contractible(&waist(&open, 2)), Ok(false));
}

#[test]
fn a_path_that_is_none_is_refused_by_name() {
    // A torus and, apart from it, a triangle and a vertex nothing uses.
    let mut mesh = GRIDS[0].mesh();
    let n = mesh.positions.len() as u32;
    mesh.positions.extend([Point3::ZERO; 4]);
    mesh.indices.extend([n, n + 1, n + 2]);
    let paths = PathHomotopy::new(&mesh).unwrap();
    assert_eq!(paths.contractible(&[]), Err(PathError::Empty));
    assert_eq!(paths.homotopic(&[], &[0]), Err(PathError::Empty));
    assert_eq!(paths.contractible(&[4]), Ok(true));
    assert_eq!(paths.contractible(&[n, n + 1, n + 2, n]), Ok(true));
    let off = |vertex| Err(PathError::OffSurface { vertex });
    assert_eq!(paths.contractible(&[n + 3]), off(n + 3));
    assert_eq!(paths.contractible(&[0, 99, 0]), off(99));
    assert_eq!(
        paths.contractible(&[0, n, 0]),
        Err(PathError::NotAnEdge { from: 0, to: n })
    );
    assert_eq!(
        paths.contractible(&[0, 1]),
        Err(PathError::NotClosed { start: 0, end: 1 })
    );
    assert_eq!(
        paths.homotopic(&[0, 1], &[0, 1, 2]),
        Err(PathError::EndsDiffer)
    );
    assert_eq!(
        paths.homotopic(&[1, 0], &[2, 1, 0]),
        Err(PathError::EndsDiffer)
    );
    mesh.indices.extend([n, n + 1, 4, n, n + 1, 5]);
    assert!(matches!(
        PathHomotopy::new(&mesh),
        Err(TopologyError::NonManifold { .. })
    ));
}

/// What a closed path does to the cover of a grid: how it moves the vertex the grid's own
/// corner lies under, and whether it turns the cover over.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Move {
    x: i64,
    y: i64,
    turns: bool,
}

impl Grid {
    /// The move that carries the start of a lift to its end.
    fn moving(self, path: &[Lift]) -> Move {
        let ((x0, y0), (x1, y1)) = (path[0], path[path.len() - 1]);
        let turns = self.turned((x1 - x0) / self.n);
        // `(x, y)` goes to `(x + dx, dy + y)`, or `(x + dx, dy - y)`.
        Move {
            x: x1 - x0,
            y: if turns { y1 + y0 } else { y1 - y0 },
            turns,
        }
    }

    fn after(self, g: Move, h: Move) -> Move {
        let y = if g.turns { g.y - h.y } else { g.y + h.y };
        Move {
            x: g.x + h.x,
            y,
            turns: g.turns != h.turns,
        }
    }

    /// Whether some move of the group carries one to the other: `g a = b g`.
    fn conjugate(self, a: Move, b: Move) -> bool {
        let turned = |k: i64| self.turned(k);
        (-4..=4).any(|k| {
            (-24..=24).any(|l: i64| {
                if !self.close && l != 0 {
                    return false;
                }
                // The group's moves: the grid's corner to every vertex over it. A copy turned
                // over is glued on by `y -> m - y`.
                let up = if turned(k) { self.m } else { 0 };
                let g = Move {
                    x: k * self.n,
                    y: up + l * self.m,
                    turns: turned(k),
                };
                self.after(g, a) == self.after(b, g)
            })
        })
    }
}

/// Every pair of closed paths on the four grids against the moves of their covers, conjugated by
/// each other in turn: a torus, a Klein bottle, an annulus and a Moebius band.
#[test]
fn closed_paths_are_freely_homotopic_where_their_moves_are_conjugate() {
    let mut rng = Rng(0x0530_5EED);
    for grid in GRIDS {
        let paths = PathHomotopy::new(&grid.mesh()).unwrap();
        let closed = |rng: &mut Rng| {
            let start = (rng.below(6) as i64, rng.below(3) as i64);
            let lifts: Vec<Lift> = (-2 * grid.n..=3 * grid.n)
                .flat_map(|x| (-2 * grid.m..=3 * grid.m).map(move |y| (x, y)))
                .filter(|&(_, y)| grid.close || (0..=grid.m).contains(&y))
                .filter(|&at| grid.under(at) == grid.under(start))
                .collect();
            let end = lifts[rng.below(lifts.len())];
            let steps = rng.below(20);
            grid.walk(rng, start, steps, Some(end))
        };
        let (mut same, mut turning) = (0, 0);
        for _ in 0..1500 {
            let (first, second) = (closed(&mut rng), closed(&mut rng));
            let (a, b) = (grid.moving(&first), grid.moving(&second));
            let want = grid.conjugate(a, b);
            let answer = paths.freely_homotopic(&grid.below(&first), &grid.below(&second));
            assert_eq!(answer, Ok(want), "{grid:?} {a:?} {b:?}");
            same += usize::from(want);
            turning += usize::from(want && a.turns);
        }
        assert!(same > 40, "{grid:?}: {same}");
        assert!(!grid.twist || turning > 20, "{grid:?}: {turning}");
    }
}

/// On the double torus: a loop is itself wherever it starts and however it is deformed or dragged
/// round another, its own reverse never, and the basis's loops are four classes.
#[test]
fn a_loop_on_a_double_torus_is_freely_homotopic_to_what_it_becomes() {
    let whole = slab_with_holes(5, &[1, 3]);
    // And with a triangle less, and with two far apart less.
    let mut punctured = whole.clone();
    punctured.indices.truncate(whole.indices.len() - 3);
    let mut twice = punctured.clone();
    twice.indices.drain(0..3);
    let mut rng = Rng(0x0530_CAFE);
    for mesh in [whole, punctured, twice] {
        let paths = PathHomotopy::new(&mesh).unwrap();
        let mut basis = topology(&mesh).unwrap().components[0]
            .homology_basis
            .clone()
            .unwrap();
        for l in &mut basis {
            l.push(l[0]);
        }
        for (i, a) in basis.iter().enumerate() {
            let back: Vec<u32> = a.iter().rev().copied().collect();
            assert_eq!(paths.freely_homotopic(a, &back), Ok(false));
            for (j, b) in basis.iter().enumerate() {
                assert_eq!(
                    paths.freely_homotopic(a, b),
                    Ok(i == j),
                    "{i} {j} of {} faces",
                    mesh.indices.len() / 3
                );
            }
            for _ in 0..8 {
                // Another start, then a tail to there and back, all of it deformed.
                let mut path = a[..a.len() - 1].to_vec();
                let by = rng.below(path.len());
                path.rotate_left(by);
                path.push(path[0]);
                for _ in 0..40 {
                    deform(&mesh, &mut path, &mut rng);
                }
                let mut tail = vec![path[0]];
                for _ in 0..12 {
                    let v = tail[tail.len() - 1];
                    let beside: Vec<u32> = mesh
                        .triangles()
                        .filter(|t| t.contains(&v))
                        .flatten()
                        .filter(|&w| w != v)
                        .collect();
                    tail.push(beside[rng.below(beside.len())]);
                }
                let mut dragged: Vec<u32> = tail.iter().rev().copied().collect();
                dragged.extend(&path[1..]);
                dragged.extend(&tail[1..]);
                assert_eq!(
                    paths.freely_homotopic(a, &dragged),
                    Ok(true),
                    "{i} of {} faces: {dragged:?}",
                    mesh.indices.len() / 3
                );
                assert_eq!(paths.freely_homotopic(&back, &dragged), Ok(false));
                let round: Vec<u32> = path.iter().chain(&path[1..]).copied().collect();
                assert_eq!(paths.freely_homotopic(a, &round), Ok(false));
            }
        }
    }
}

/// Loops on two components are apart, a point is a loop, and the errors are those of a closed
/// path.
#[test]
fn free_homotopy_keeps_to_one_component_and_names_its_errors() {
    let mut mesh = GRIDS[0].mesh();
    let n = mesh.positions.len() as u32;
    mesh.positions.extend([Point3::ZERO; 3]);
    mesh.indices.extend([n, n + 1, n + 2]);
    let paths = PathHomotopy::new(&mesh).unwrap();
    assert_eq!(paths.freely_homotopic(&[0], &[7]), Ok(true));
    assert_eq!(paths.freely_homotopic(&[0], &[0, 1, 0]), Ok(true));
    assert_eq!(paths.freely_homotopic(&[0], &[n]), Ok(false));
    let rim = [n, n + 1, n + 2, n];
    assert_eq!(paths.freely_homotopic(&rim, &[n + 1]), Ok(true));
    assert_eq!(paths.freely_homotopic(&rim, &[0]), Ok(false));
    assert_eq!(paths.freely_homotopic(&[], &[0]), Err(PathError::Empty));
    assert_eq!(
        paths.freely_homotopic(&[0], &[0, 1]),
        Err(PathError::NotClosed { start: 0, end: 1 })
    );
    let sphere = slab_with_holes(3, &[]);
    let paths = PathHomotopy::new(&sphere).unwrap();
    assert_eq!(paths.freely_homotopic(&waist(&sphere, 1), &[0]), Ok(true));
    let mesh = projective_plane();
    let paths = PathHomotopy::new(&mesh).unwrap();
    let mut once = topology(&mesh).unwrap().components[0]
        .homology_basis
        .clone()
        .unwrap()
        .remove(0);
    once.push(once[0]);
    let back: Vec<u32> = once.iter().rev().copied().collect();
    assert_eq!(paths.freely_homotopic(&once, &back), Ok(true));
    assert_eq!(paths.freely_homotopic(&once, &[once[0]]), Ok(false));
    let twice: Vec<u32> = once.iter().chain(&once[1..]).copied().collect();
    assert_eq!(paths.freely_homotopic(&twice, &[once[0]]), Ok(true));
}

/// A cycle of the mesh through no vertex twice, by a walk that is cut wherever it comes back.
fn simple_cycle(mesh: &TriMesh, rng: &mut Rng) -> Vec<u32> {
    let mut path = vec![mesh.indices[rng.below(mesh.indices.len())]];
    loop {
        let v = path[path.len() - 1];
        let beside: Vec<u32> = mesh
            .triangles()
            .filter(|t| t.contains(&v))
            .flatten()
            .filter(|&w| w != v)
            .collect();
        let next = beside[rng.below(beside.len())];
        if let Some(back) = path.iter().position(|&w| w == next) {
            path.drain(..back);
            // Short ones mostly bound a disc.
            if path.len() >= 5 {
                path.push(next);
                return path;
            }
            path.truncate(1);
        } else {
            path.push(next);
        }
    }
}

/// Cycles that do not cross themselves stay simple however they are deformed, on every kind of
/// surface, and run twice they are not, but for one of a surface's that turns it over: that is the
/// boundary of a band.
#[test]
fn a_deformed_simple_cycle_is_homotopic_to_a_simple_one() {
    let mut klein = GRIDS[1].mesh();
    klein.indices.truncate(klein.indices.len() - 3);
    let mut punctured = slab_with_holes(5, &[1, 3]);
    punctured.indices.drain(0..3);
    let mut meshes: Vec<TriMesh> = GRIDS.iter().map(|g| g.mesh()).collect();
    meshes.extend([
        klein,
        punctured,
        slab_with_holes(5, &[1, 3]),
        slab_with_holes(7, &[1, 3, 5]),
        projective_plane(),
    ]);
    let mut rng = Rng(0x0530_0051);
    for (k, mesh) in meshes.iter().enumerate() {
        let paths = PathHomotopy::new(mesh).unwrap();
        let (mut essential, mut bands) = (0, 0);
        for _ in 0..300 {
            let mut path = simple_cycle(mesh, &mut rng);
            for _ in 0..30 {
                deform(mesh, &mut path, &mut rng);
            }
            assert_eq!(paths.homotopic_to_simple(&path), Ok(true), "{k}: {path:?}");
            if paths.contractible(&path).unwrap() {
                continue;
            }
            essential += 1;
            let mut round = path.clone();
            round.extend(&path[1..]);
            let twice = paths.homotopic_to_simple(&round).unwrap();
            bands += usize::from(twice);
            for _ in 0..2 {
                round.extend(&path[1..]);
            }
            let four = paths.homotopic_to_simple(&round).unwrap();
            assert_eq!(four, paths.contractible(&round).unwrap(), "{k}: {path:?}");
        }
        assert!(essential > 15, "{k}: {essential}");
        let turns = [1, 3, 4, 8].contains(&k);
        assert_eq!(bands > 0, turns, "{k}: {bands}");
    }
}

/// On the grids the moves say it: one that goes round nothing twice, and on the Klein bottle and
/// the Moebius band only the few classes there are.
#[test]
fn the_simple_classes_of_the_grids_are_the_known_ones() {
    let mut rng = Rng(0x0530_0066);
    let gcd = |mut a: i64, mut b: i64| {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a.abs()
    };
    let mut punctured = GRIDS[1].mesh();
    punctured.indices.truncate(punctured.indices.len() - 3);
    let punctured = PathHomotopy::new(&punctured).unwrap();
    for grid in GRIDS {
        let paths = PathHomotopy::new(&grid.mesh()).unwrap();
        let (mut yes, mut no) = (0, 0);
        for _ in 0..600 {
            let start = (1 + rng.below(4) as i64, 1);
            let lifts: Vec<Lift> = (-4 * grid.n..=5 * grid.n)
                .flat_map(|x| (-3 * grid.m..=4 * grid.m).map(move |y| (x, y)))
                .filter(|&(_, y)| grid.close || (0..=grid.m).contains(&y))
                .filter(|&at| grid.under(at) == grid.under(start))
                .collect();
            let end = lifts[rng.below(lifts.len())];
            let steps = rng.below(12);
            let path = grid.walk(&mut rng, start, steps, Some(end));
            let step = grid.moving(&path);
            let (x, y) = (
                step.x / grid.n,
                if step.turns { 1 } else { step.y / grid.m },
            );
            let want = match (grid.twist, grid.close) {
                // Torus, annulus, and the Moebius band, whose rim is twice round.
                (false, true) => gcd(x, y) <= 1,
                (false, false) => x.abs() <= 1,
                (true, false) => x.abs() <= 2,
                // Klein bottle: once across, twice across or once round; and what turns it over
                // is once across whatever it goes up by.
                (true, true) if step.turns => x.abs() == 1,
                (true, true) => matches!((x.abs(), y.abs()), (0, 0 | 1) | (2, 0)),
            };
            let below = grid.below(&path);
            assert_eq!(
                paths.homotopic_to_simple(&below),
                Ok(want),
                "{grid:?} {step:?}"
            );
            if grid.twist && grid.close {
                // One that is not simple on a surface is not with a triangle less.
                match punctured.homotopic_to_simple(&below) {
                    Ok(simple) => assert!(want || !simple, "{step:?}"),
                    // It runs along an edge that is gone, which none is.
                    Err(error) => panic!("{error}"),
                }
            }
            yes += usize::from(want);
            no += usize::from(!want);
        }
        assert!(yes > 40 && no > 40, "{grid:?}: {yes} {no}");
    }
}

/// A pair of pants has the loops round its three boundaries and no other simple one.
#[test]
fn a_pair_of_pants_has_three_simple_loops() {
    // A plate 5 by 3 with holes at (1, 1) and (3, 1).
    let at = |x: u32, y: u32| y * 6 + x;
    let mut indices = Vec::new();
    for y in 0..3 {
        for x in 0..5 {
            if y == 1 && (x == 1 || x == 3) {
                continue;
            }
            let (a, b, c, d) = (at(x, y), at(x + 1, y), at(x + 1, y + 1), at(x, y + 1));
            indices.extend([a, b, c, a, c, d]);
        }
    }
    let mesh = TriMesh::new(vec![Point3::ZERO; 24], indices);
    let paths = PathHomotopy::new(&mesh).unwrap();
    // From (2, 1), round the left hole and round the right one, both counterclockwise.
    let left = [at(2, 1), at(2, 2), at(1, 2), at(1, 1), at(2, 1)];
    let right = [
        at(2, 1),
        at(3, 1),
        at(4, 1),
        at(4, 2),
        at(3, 2),
        at(3, 1),
        at(2, 1),
    ];
    let of = |word: &[i32]| {
        let mut path = vec![left[0]];
        for &letter in word {
            let mut round = if letter.abs() == 1 {
                left.to_vec()
            } else {
                right.to_vec()
            };
            if letter < 0 {
                round.reverse();
            }
            path.extend(&round[1..]);
        }
        path
    };
    for simple in [
        &[1][..],
        &[-2],
        &[1, 2],
        &[-2, -1],
        &[2, 1],
        &[1, 2, -2],
        &[2, 1, -2],
    ] {
        assert_eq!(
            paths.homotopic_to_simple(&of(simple)),
            Ok(true),
            "{simple:?}"
        );
    }
    for crossing in [
        &[1, -2][..],
        &[1, 1],
        &[1, 2, 1, 2],
        &[1, 1, 2],
        &[1, 2, -1, -2],
        &[1, 2, 2],
    ] {
        assert_eq!(
            paths.homotopic_to_simple(&of(crossing)),
            Ok(false),
            "{crossing:?}"
        );
    }
}
