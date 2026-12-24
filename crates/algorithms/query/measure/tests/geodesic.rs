//! Shortest ways over meshes (#130) against surfaces that can be laid flat, and against a search over
//! many points on the edges, which no way can beat by more than the points are apart.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::f64::consts::PI;

use axiolid_core::{Point2, Point3, Vec3};
use axiolid_measure::{geodesics, geodesics_within, GeodesicError, Geodesics};
use axiolid_mesh::TriMesh;

struct Numbers(u64);

impl Numbers {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 40) as f64 / 16_777_216.0
    }
}

/// A grid of squares, each cut one way or the other, its inner points moved about; `keep` says which
/// squares there are.
fn sheet(
    x: usize,
    y: usize,
    numbers: &mut Numbers,
    keep: impl Fn(usize, usize) -> bool,
    lift: impl Fn(f64, f64) -> Point3,
) -> TriMesh {
    let mut flat = Vec::new();
    for j in 0..=y {
        for i in 0..=x {
            let all = i > 0
                && j > 0
                && i < x
                && j < y
                && keep(i, j)
                && keep(i - 1, j)
                && keep(i, j - 1)
                && keep(i - 1, j - 1);
            let mut move_by = || {
                if all {
                    0.6 * (numbers.unit() - 0.5)
                } else {
                    0.0
                }
            };
            flat.push(Point2::new(i as f64 + move_by(), j as f64 + move_by()));
        }
    }
    let at = |i: usize, j: usize| (j * (x + 1) + i) as u32;
    let mut indices = Vec::new();
    for j in 0..y {
        for i in (0..x).filter(|&i| keep(i, j)) {
            let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            indices.extend(if numbers.unit() < 0.5 {
                [a, b, c, a, c, d]
            } else {
                [a, b, d, b, c, d]
            });
        }
    }
    TriMesh::new(flat.iter().map(|p| lift(p.x, p.y)).collect(), indices)
}

/// A way must be as long as said, and start and end where it should.
fn check_path(mesh: &TriMesh, ways: &Geodesics, from: u32, to: u32) {
    let path = ways.path(to);
    assert_eq!(path[0], mesh.positions[from as usize]);
    assert_eq!(path[path.len() - 1], mesh.positions[to as usize]);
    let long: f64 = path.windows(2).map(|p| p[0].distance(p[1])).sum();
    assert!(
        (long - ways.distance(to)).abs() < 1e-9 * (1.0 + long),
        "{from} to {to}: {long} {}",
        ways.distance(to)
    );
}

/// On a flat sheet the shortest way is the straight one, whatever the triangles.
#[test]
fn a_flat_sheet_has_straight_ways() {
    let mut numbers = Numbers(130);
    let turn = axiolid_core::Mat3::from_axis_angle(Vec3::new(1.0, 2.0, 3.0).normalize(), 1.0);
    let mesh = sheet(
        14,
        11,
        &mut numbers,
        |_, _| true,
        |x, y| turn * Point3::new(x, y, 0.0) + Vec3::splat(1e5),
    );
    for from in [0, 7, 88, 179] {
        let ways = geodesics(&mesh, &[from]).expect("ways");
        for to in 0..mesh.positions.len() as u32 {
            let want = mesh.positions[from as usize].distance(mesh.positions[to as usize]);
            assert!(
                (ways.distance(to) - want).abs() < 1e-9,
                "{from} to {to}: {} {want}",
                ways.distance(to)
            );
            check_path(&mesh, &ways, from, to);
        }
    }
}

/// Round a corner cut out of the sheet the way bends there.
#[test]
fn ways_bend_round_a_corner() {
    let mut numbers = Numbers(131);
    let mesh = sheet(
        10,
        10,
        &mut numbers,
        |i, j| i < 5 || j < 5,
        |x, y| Point3::new(x, y, 0.0),
    );
    let from = 10 * 11;
    let (start, bend) = (mesh.positions[from], Point3::new(5.0, 5.0, 0.0));
    let ways = geodesics(&mesh, &[from as u32]).expect("ways");
    let used: std::collections::HashSet<u32> = mesh.indices.iter().copied().collect();
    for &to in &used {
        let p = mesh.positions[to as usize];
        // Straight where the corner is not in between.
        let clear =
            (bend - start).truncate().perp_dot((p - start).truncate()) <= 1e-12 || p.x <= 5.0;
        let want = if clear {
            start.distance(p)
        } else {
            start.distance(bend) + bend.distance(p)
        };
        assert!(
            (ways.distance(to) - want).abs() < 1e-9,
            "{p}: {} {want}",
            ways.distance(to)
        );
        check_path(&mesh, &ways, from as u32, to);
    }
    // What no way leads to is infinitely far.
    let lost = (0..mesh.positions.len() as u32)
        .find(|v| !used.contains(v))
        .expect("a corner left out");
    assert!(ways.distance(lost).is_infinite() && ways.path(lost).is_empty());
}

/// A sheet rolled into a tube: the shorter way round, laid flat.
#[test]
fn a_tube_is_a_sheet_rolled_up() {
    let (round, high) = (16_usize, 9_usize);
    let side = 2.0 * (PI / round as f64).sin();
    let mut positions = Vec::new();
    for j in 0..=high {
        for i in 0..round {
            let a = 2.0 * PI * i as f64 / round as f64;
            positions.push(Point3::new(a.cos(), a.sin(), 0.3 * j as f64));
        }
    }
    let at = |i: usize, j: usize| (j * round + i % round) as u32;
    let mut indices = Vec::new();
    for j in 0..high {
        for i in 0..round {
            let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            indices.extend(if (i + j) % 3 == 0 {
                [a, b, c, a, c, d]
            } else {
                [a, b, d, b, c, d]
            });
        }
    }
    let mesh = TriMesh::new(positions, indices);
    let ways = geodesics(&mesh, &[0]).expect("ways");
    for j in 0..=high {
        for i in 0..round {
            let steps = i.min(round - i) as f64;
            let want = (steps * side).hypot(0.3 * j as f64);
            let got = ways.distance(at(i, j));
            assert!((got - want).abs() < 1e-9, "{i} {j}: {got} {want}");
            check_path(&mesh, &ways, 0, at(i, j));
        }
    }
}

/// A box of 1 by 1 by 2, whose far corner is not the farthest place: ways over two and three walls.
#[test]
fn over_the_walls_of_a_box() {
    let corners = [
        (0, 0, 0),
        (1, 0, 0),
        (1, 1, 0),
        (0, 1, 0),
        (0, 0, 2),
        (1, 0, 2),
        (1, 1, 2),
        (0, 1, 2),
    ];
    let positions: Vec<Point3> = corners
        .iter()
        .map(|&(x, y, z)| Point3::new(f64::from(x), f64::from(y), f64::from(z)))
        .collect();
    let walls: [[u32; 4]; 6] = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let indices = walls
        .iter()
        .flat_map(|w| [w[0], w[1], w[2], w[0], w[2], w[3]])
        .collect();
    let ways = geodesics(&TriMesh::new(positions, indices), &[0]).expect("ways");
    let want = [
        0.0,
        1.0,
        2.0_f64.sqrt(),
        1.0,
        2.0,
        5.0_f64.sqrt(),
        8.0_f64.sqrt(),
        5.0_f64.sqrt(),
    ];
    for (v, want) in want.into_iter().enumerate() {
        assert!(
            (ways.distance(v as u32) - want).abs() < 1e-12,
            "{v}: {}",
            ways.distance(v as u32)
        );
    }
}

/// The shortest ways through vertices and `cuts` points on every edge: never shorter than the true ones.
fn by_points(mesh: &TriMesh, from: usize, cuts: usize) -> Vec<f64> {
    let mut places = mesh.positions.clone();
    let mut on_edge: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    let mut around: Vec<Vec<usize>> = Vec::new();
    for t in mesh.indices.chunks(3) {
        let mut all: Vec<usize> = t.iter().map(|&v| v as usize).collect();
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            let points = on_edge.entry((a.min(b), a.max(b))).or_insert_with(|| {
                let (p, q) = (
                    mesh.positions[a.min(b) as usize],
                    mesh.positions[a.max(b) as usize],
                );
                let first = places.len();
                places.extend((1..=cuts).map(|k| p.lerp(q, k as f64 / (cuts + 1) as f64)));
                (first..places.len()).collect()
            });
            all.extend(points.iter());
        }
        around.push(all);
    }
    let mut of: Vec<Vec<usize>> = vec![Vec::new(); places.len()];
    around
        .iter()
        .enumerate()
        .for_each(|(t, all)| all.iter().for_each(|&p| of[p].push(t)));
    let mut far = vec![f64::INFINITY; places.len()];
    far[from] = 0.0;
    let mut waiting = BinaryHeap::from([Reverse((0_u64, from))]);
    while let Some(Reverse((_, p))) = waiting.pop() {
        for &q in of[p].iter().flat_map(|&t| &around[t]) {
            let there = far[p] + places[p].distance(places[q]);
            if there < far[q] {
                far[q] = there;
                waiting.push(Reverse((there.to_bits(), q)));
            }
        }
    }
    far.truncate(mesh.positions.len());
    far
}

/// Hills with ridges and passes: no way through points is shorter, none far longer; and there is as far
/// as back.
#[test]
fn over_hills_and_dales() {
    let mut numbers = Numbers(132);
    for height in [0.8, 3.0] {
        let mut hills = Vec::new();
        for _ in 0..200 {
            hills.push(height * numbers.unit());
        }
        let lift = |x: f64, y: f64| {
            let k = (x.floor() as usize * 7 + y.floor() as usize * 13) % 200;
            Point3::new(x, y, hills[k])
        };
        let mesh = sheet(11, 9, &mut numbers, |_, _| true, lift);
        let all: Vec<Geodesics> = [0_u32, 65, 119]
            .iter()
            .map(|&v| geodesics(&mesh, &[v]).expect("ways"))
            .collect();
        for (ways, from) in all.iter().zip([0_usize, 65, 119]) {
            let near = by_points(&mesh, from, 24);
            for (to, near) in near.iter().enumerate() {
                let got = ways.distance(to as u32);
                assert!(
                    got <= near + 1e-9 && got >= near * (1.0 - 4e-3),
                    "{height}: {from} to {to}: {got} {near}"
                );
                check_path(&mesh, ways, from as u32, to as u32);
            }
        }
        for (a, one) in all.iter().zip([0_u32, 65, 119]) {
            for (b, two) in all.iter().zip([0_u32, 65, 119]) {
                assert!((a.distance(two) - b.distance(one)).abs() < 1e-9);
            }
        }
        // From several at once, the nearest counts.
        let from_all = geodesics(&mesh, &[0, 65, 119]).expect("ways");
        for v in 0..mesh.positions.len() as u32 {
            let want = all
                .iter()
                .map(|w| w.distance(v))
                .fold(f64::INFINITY, f64::min);
            assert!((from_all.distance(v) - want).abs() < 1e-9);
        }
        let near = geodesics_within(&mesh, &[0], 4.0, 1_000_000).expect("ways");
        for v in 0..mesh.positions.len() as u32 {
            let want = all[0].distance(v);
            let got = near.distance(v);
            assert!(
                if want <= 4.0 {
                    (got - want).abs() < 1e-9
                } else {
                    got.is_infinite()
                },
                "{v}"
            );
        }
        assert_eq!(
            geodesics_within(&mesh, &[0], f64::INFINITY, 20).unwrap_err(),
            GeodesicError::TooManyWindows
        );
    }
}

#[test]
fn what_has_no_ways_is_refused() {
    let square = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
        .map(|(x, y)| Point3::new(x, y, 0.0))
        .to_vec();
    let refused = |positions: &[Point3], indices: &[u32], from: &[u32]| {
        geodesics(&TriMesh::new(positions.to_vec(), indices.to_vec()), from).unwrap_err()
    };
    assert_eq!(refused(&square, &[0, 1, 2], &[]), GeodesicError::NoSource);
    assert_eq!(refused(&square, &[0, 1, 2], &[9]), GeodesicError::NoSource);
    assert_eq!(
        refused(&square, &[0, 1, 1], &[0]),
        GeodesicError::DegenerateTriangle { triangle: 0 }
    );
    assert_eq!(
        refused(&square, &[0, 1, 7], &[0]),
        GeodesicError::DegenerateTriangle { triangle: 0 }
    );
    assert_eq!(
        refused(&square, &[0, 1, 2, 0, 1, 3], &[0]),
        GeodesicError::NotManifold { triangle: 1 }
    );
    let mut lost = square.clone();
    lost[1].x = f64::NAN;
    assert_eq!(refused(&lost, &[0, 1, 2], &[0]), GeodesicError::NonFinite);
}
