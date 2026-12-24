//! Sums and differences of solids that are not convex, against ones counted on a grid.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{Point3, Tolerance, Transform3, Vec3};
use axiolid_exact_arrangement::PairBudget;
use axiolid_mesh::TriMesh;
use axiolid_minkowski::{difference_of_solids, sum_of_solids, MinkowskiError};

type Cube = [i32; 3];

/// The surface of unit cubes, given by their lowest corners.
fn surface(cubes: &BTreeSet<Cube>) -> TriMesh {
    let mut ids = BTreeMap::new();
    let mut mesh = TriMesh::new(Vec::new(), Vec::new());
    for &cube in cubes {
        for axis in 0..3 {
            for up in [0, 1] {
                let mut beside = cube;
                beside[axis] += 2 * up - 1;
                if cubes.contains(&beside) {
                    continue;
                }
                let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                let corner = |i: i32, j: i32| {
                    let mut at = cube;
                    at[axis] += up;
                    at[u] += i;
                    at[v] += j;
                    at
                };
                let mut ring = [corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)];
                if up == 0 {
                    ring.reverse();
                }
                let ring = ring.map(|at| {
                    *ids.entry(at).or_insert_with(|| {
                        mesh.positions.push(Point3::from(at.map(f64::from)));
                        mesh.positions.len() as u32 - 1
                    })
                });
                for k in [0, 1, 2, 0, 2, 3] {
                    mesh.indices.push(ring[k]);
                }
            }
        }
    }
    mesh
}

/// The unit cubes that boxes two wide about the sums or differences of cubes cover: `[i, i + 1]`
/// and `[j, j + 1]` add up to `[i + j, i + j + 2]`.
fn doubled(cubes: impl Iterator<Item = Cube>) -> HashSet<Cube> {
    cubes
        .flat_map(|at| {
            (0..8).map(move |k| [at[0] + (k & 1), at[1] + (k >> 1 & 1), at[2] + (k >> 2)])
        })
        .collect()
}

fn volume(mesh: &TriMesh) -> f64 {
    let at = |k: u32| mesh.positions[k as usize];
    let triangles = mesh.indices.as_chunks::<3>().0.iter();
    triangles
        .map(|&[a, b, c]| at(a).dot(at(b).cross(at(c))) / 6.0)
        .sum()
}

fn budget() -> PairBudget {
    PairBudget::new(500_000_000, "triangle pairs")
}

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::METRE)
}

struct Lcg(u64);

impl Lcg {
    fn below(&mut self, n: u64) -> i32 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 33) % n) as i32
    }

    /// Cubes grown one beside another, and with `apart` a second lot elsewhere.
    fn cubes(&mut self, count: usize, apart: bool) -> BTreeSet<Cube> {
        let mut all = BTreeSet::from([[0; 3]]);
        while all.len() < count {
            let from = *all
                .iter()
                .nth(self.below(all.len() as u64) as usize)
                .unwrap();
            let mut at = from;
            at[self.below(3) as usize] += 2 * self.below(2) - 1;
            all.insert(at);
        }
        if apart {
            all.insert([count as i32 + 2, 1, 0]);
        }
        all
    }
}

/// Whether the surface passes as a solid: none that touches itself in an edge does.
fn solid(cubes: &BTreeSet<Cube>) -> bool {
    let unit = surface(&BTreeSet::from([[0; 3]]));
    let tried = sum_of_solids(
        &surface(cubes),
        &unit,
        &mut PairBudget::new(0, "none"),
        &options(),
    );
    !matches!(tried, Err(MinkowskiError::NotASolid { .. }))
}

fn check(a: &BTreeSet<Cube>, b: &BTreeSet<Cube>) -> (usize, usize) {
    let sum = doubled(
        a.iter()
            .flat_map(|a| b.iter().map(move |b| [0, 1, 2].map(|k| a[k] + b[k]))),
    );
    let (mesh_a, mesh_b) = (surface(a), surface(b));
    let found = sum_of_solids(&mesh_a, &mesh_b, &mut budget(), &options()).unwrap();
    assert!(
        (volume(&found) - sum.len() as f64).abs() < 1e-9,
        "{a:?} {b:?}"
    );

    // The tool moved by `x` leaves the subject where a cube of it meets one outside.
    let (lo, hi) = (-14, 14);
    let grid = |at: i32| (lo..hi).flat_map(move |x| (lo..hi).map(move |y| [x, y, at]));
    let without = doubled(
        (lo..hi)
            .flat_map(grid)
            .filter(|c| !a.contains(c))
            .flat_map(|c| b.iter().map(move |b| [0, 1, 2].map(|k| c[k] - b[k] - 1))),
    );
    let kept = ((lo + 5)..(hi - 5))
        .flat_map(|z| {
            ((lo + 5)..(hi - 5)).flat_map(move |y| ((lo + 5)..(hi - 5)).map(move |x| [x, y, z]))
        })
        .filter(|c| !without.contains(c))
        .count();
    let found = difference_of_solids(&mesh_a, &mesh_b, &mut budget(), &options()).unwrap();
    assert!(
        (volume(&found) - kept as f64).abs() < 1e-9,
        "{a:?} {b:?}: {kept} {}",
        volume(&found)
    );
    (sum.len(), kept)
}

#[test]
fn random_solids_of_cubes_add_up_as_on_the_grid() {
    let mut rng = Lcg(158);
    let mut done = 0;
    while done < 12 {
        let (a, b) = (rng.cubes(6, done % 4 == 1), rng.cubes(3, done % 4 == 2));
        if solid(&a) && solid(&b) {
            check(&a, &b);
            done += 1;
        }
    }
}

/// A box with a cavity: a tool fits in its walls, and one with a cavity of its own round the
/// subject's inside.
#[test]
fn cavities_and_holes_count() {
    let block = |n: i32| -> BTreeSet<Cube> {
        (0..n * n * n)
            .map(|k| [k % n, k / n % n, k / n / n])
            .collect()
    };
    let mut hollow = block(7);
    for at in block(3) {
        hollow.remove(&at.map(|x| x + 2));
    }
    let (sum, kept) = check(&hollow, &block(1));
    // The cavity shrinks to two across and the walls leave room of one.
    assert_eq!((sum, kept), (512 - 8, 216 - 64));
    // A tool wider than the cavity closes it.
    assert_eq!(check(&hollow, &block(3)).0, 1000);

    let mut shell = block(3);
    shell.remove(&[1, 1, 1]);
    // The tool's own cavity makes no difference to a sum, but to where the tool fits.
    assert_eq!(check(&block(4), &shell).1, 1);
    let mut post = block(3);
    post.retain(|c| c[0] == 1 || c[1] != 1);
    check(&post, &shell);
}

/// Walls thicker than the other solid, or than its cavity: what lies in them meets no surface.
#[test]
fn a_solid_deep_inside_the_other_counts() {
    let ell = [[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [0, 0, 1]];
    let thick: BTreeSet<Cube> = ell
        .iter()
        .flat_map(|at| {
            (0..8).map(move |k| {
                [
                    2 * at[0] + (k & 1),
                    2 * at[1] + (k >> 1 & 1),
                    2 * at[2] + (k >> 2),
                ]
            })
        })
        .collect();
    let small = {
        let mesh = surface(&BTreeSet::from([[0; 3]]));
        TriMesh::new(
            mesh.positions.iter().map(|&p| p * 0.5).collect(),
            mesh.indices,
        )
    };
    let thick_mesh = surface(&thick);
    for (a, b) in [(&small, &thick_mesh), (&thick_mesh, &small)] {
        let found = sum_of_solids(a, b, &mut budget(), &options()).unwrap();
        // In halves of a cube: the solid is four thick and the other is one.
        let halves: HashSet<Cube> = thick
            .iter()
            .flat_map(|at| {
                (0..27).map(move |k| [2 * at[0] + k % 3, 2 * at[1] + k / 3 % 3, 2 * at[2] + k / 9])
            })
            .collect();
        assert!((volume(&found) - halves.len() as f64 / 8.0).abs() < 1e-9);
    }
    // A cavity the tool can swallow whole, nearer to some walls than to others.
    let mut block: BTreeSet<Cube> = (0..729).map(|k| [k % 9, k / 9 % 9, k / 81]).collect();
    block.remove(&[5, 4, 3]);
    assert!(check(&block, &thick).1 > 0);
}

/// Turned, a solid has faces square to nothing, and its sums' corners are rounded.
#[test]
fn a_turned_ell_adds_up_as_the_straight_one() {
    let ell = BTreeSet::from([[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [0, 0, 1]]);
    let hook = BTreeSet::from([[0, 0, 0], [0, 0, 1], [1, 0, 1]]);
    let (sum, _) = check(&ell, &hook);
    let by = Transform3::from_axis_angle(Vec3::new(1.0, 2.0, 0.5).normalize(), 0.8);
    let turned = |cubes: &BTreeSet<Cube>, size: f64| {
        let mesh = surface(cubes);
        let at = mesh
            .positions
            .iter()
            .map(|&p| by.transform_point3(p * size));
        TriMesh::new(at.collect(), mesh.indices.clone())
    };
    let (a, b) = (turned(&ell, 1.0), turned(&hook, 1.0));
    let found = sum_of_solids(&a, &b, &mut budget(), &options()).unwrap();
    assert!(
        (volume(&found) - sum as f64).abs() < 1e-9,
        "{}",
        volume(&found)
    );
    let small = turned(&hook, 0.25);
    let left = difference_of_solids(&a, &small, &mut budget(), &options()).unwrap();
    let straight = |cubes: &BTreeSet<Cube>, size: f64| {
        let mesh = surface(cubes);
        TriMesh::new(
            mesh.positions.iter().map(|&p| p * size).collect(),
            mesh.indices.clone(),
        )
    };
    let whole = difference_of_solids(
        &straight(&ell, 1.0),
        &straight(&hook, 0.25),
        &mut budget(),
        &options(),
    );
    assert!((volume(&left) - volume(&whole.unwrap())).abs() < 1e-9);
}

#[test]
fn what_does_not_fit_leaves_nothing_and_what_is_no_solid_is_refused() {
    let one = surface(&BTreeSet::from([[0; 3]]));
    let two = surface(&BTreeSet::from([[0; 3], [1, 0, 0], [1, 1, 0]]));
    let left = difference_of_solids(&one, &two, &mut budget(), &options()).unwrap();
    assert!(left.indices.is_empty());
    let mut open = two.clone();
    open.indices.truncate(12);
    for run in [sum_of_solids, difference_of_solids] {
        let refused = run(&one, &open, &mut budget(), &options());
        assert!(matches!(
            refused,
            Err(MinkowskiError::NotASolid {
                operand: "tool",
                ..
            })
        ));
        let refused = run(&two, &two, &mut PairBudget::new(10, "pairs"), &options());
        assert!(matches!(refused, Err(MinkowskiError::ArrangementFailed(_))));
    }
}
