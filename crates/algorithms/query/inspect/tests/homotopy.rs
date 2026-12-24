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
#[derive(Clone, Copy)]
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
