// SPDX-License-Identifier: MPL-2.0

//! Natural-neighbour coordinates and interpolation (#143).
//!
//! The coordinates are held against Voronoi cells cut out of a large square by the bisectors of
//! the sites alone, which know nothing of a triangulation, and the interpolants against the
//! fields they reproduce exactly.

use axiolid_core::{Point2, Scalar, Vec2};
use axiolid_triangulate::{NaturalNeighbourError, NaturalNeighbours, TriangulationError};

fn p(x: Scalar, y: Scalar) -> Point2 {
    Point2::new(x, y)
}

struct Rng(u64);

impl Rng {
    /// In `[0, 1)`.
    fn next(&mut self) -> Scalar {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as Scalar / (1u64 << 53) as Scalar
    }
}

fn scattered(count: usize, seed: u64) -> Vec<Point2> {
    let mut rng = Rng(seed);
    (0..count)
        .map(|_| p(10.0 * rng.next(), 10.0 * rng.next()))
        .collect()
}

/// The part of a convex polygon nearer to `a` than to `b`.
fn nearer(polygon: &[Point2], a: Point2, b: Point2) -> Vec<Point2> {
    let (middle, across) = (a.midpoint(b), b - a);
    let side = |q: Point2| (q - middle).dot(across);
    let mut out = Vec::new();
    for (k, &q) in polygon.iter().enumerate() {
        let r = polygon[(k + 1) % polygon.len()];
        let (s, t) = (side(q), side(r));
        if s <= 0.0 {
            out.push(q);
        }
        if (s < 0.0) != (t < 0.0) && s != t {
            out.push(q + (r - q) * (s / (s - t)));
        }
    }
    out
}

fn area(polygon: &[Point2]) -> Scalar {
    let twice: Scalar = (1..polygon.len().saturating_sub(1))
        .map(|k| (polygon[k] - polygon[0]).perp_dot(polygon[k + 1] - polygon[0]))
        .sum();
    0.5 * twice
}

/// What the cell of `at` takes from each site's, by clipping.
fn taken(sites: &[Point2], at: Point2) -> Vec<Scalar> {
    let far = 1e4;
    let square = [p(-far, -far), p(far, -far), p(far, far), p(-far, far)];
    let cell = sites
        .iter()
        .fold(square.to_vec(), |cell, &s| nearer(&cell, at, s));
    let total = area(&cell);
    sites
        .iter()
        .map(|&s| {
            let mine = sites
                .iter()
                .filter(|&&other| other != s)
                .fold(cell.clone(), |cell, &other| nearer(&cell, s, other));
            area(&mine) / total
        })
        .collect()
}

#[test]
fn the_shares_are_what_the_cell_takes() {
    let mut rng = Rng(0x0143);
    // Scattered, and a grid, whose circles hold four sites each.
    let grid: Vec<Point2> = (0..36)
        .map(|k| p(f64::from(k % 6) * 2.0, f64::from(k / 6) * 2.0))
        .collect();
    for sites in [scattered(40, 1), scattered(12, 2), grid] {
        let field = NaturalNeighbours::new(&sites).unwrap();
        let mut asked = 0;
        for _ in 0..200 {
            // Well inside the hull, where the cell does not reach the square.
            let at = p(2.5 + 5.0 * rng.next(), 2.5 + 5.0 * rng.next());
            let shares = match field.coordinates(at) {
                Ok(shares) => shares,
                Err(NaturalNeighbourError::Outside) => continue,
                Err(error) => panic!("{at}: {error:?}"),
            };
            asked += 1;
            assert!(shares.windows(2).all(|w| w[0].0 < w[1].0));
            let mut got = vec![0.0; sites.len()];
            for (v, share) in shares {
                assert!(share > 0.0, "{at}: {share} of {v}");
                got[v as usize] = share;
            }
            for (v, (got, want)) in got.iter().zip(taken(&sites, at)).enumerate() {
                assert!((got - want).abs() < 1e-9, "{at}: {got} for {want} of {v}");
            }
        }
        assert!(asked > 120, "{asked}");
    }
}

#[test]
fn a_linear_field_is_reproduced_everywhere_in_the_hull() {
    // Also a site a thousand kilometres out, whose coordinates have a tenth of a nanometre.
    for origin in [Point2::ZERO, p(1.0e6, -2.0e6)] {
        let sites: Vec<Point2> = scattered(60, 3).iter().map(|&s| s + origin).collect();
        let field = NaturalNeighbours::new(&sites).unwrap();
        let linear = |q: Point2| 3.0 - 0.5 * (q.x - origin.x) + 2.0 * (q.y - origin.y);
        let values: Vec<Scalar> = sites.iter().map(|&s| linear(s)).collect();
        let slopes = field.gradients(&values).unwrap();
        for slope in &slopes {
            assert!((*slope - Vec2::new(-0.5, 2.0)).length() < 1e-7, "{slope}");
        }
        let mut rng = Rng(9);
        let mut inside = 0;
        for _ in 0..500 {
            let at = origin + p(10.0 * rng.next(), 10.0 * rng.next());
            let Ok(shares) = field.coordinates(at) else {
                continue;
            };
            inside += 1;
            let sum: Scalar = shares.iter().map(|s| s.1).sum();
            assert!((sum - 1.0).abs() < 1e-12);
            for got in [
                field.interpolate(&values, at).unwrap(),
                field.interpolate_smooth(&values, &slopes, at).unwrap(),
            ] {
                assert!((got - linear(at)).abs() < 1e-7, "{at}: {got}");
            }
        }
        assert!(inside > 350, "{inside}");
    }
}

/// A site gives its own value, and an edge of the hull its two ends', which the shares near it
/// tend to, whatever the distance to it.
#[test]
fn a_point_on_a_site_or_the_hull_is_its_own() {
    let mut sites = vec![p(0.0, 0.0), p(8.0, 0.0), p(8.0, 6.0), p(0.0, 6.0)];
    sites.extend([p(3.0, 2.0), p(5.0, 4.0), p(4.0, 1.0)]);
    let field = NaturalNeighbours::new(&sites).unwrap();
    for (v, &s) in sites.iter().enumerate() {
        assert_eq!(field.coordinates(s), Ok(vec![(v as u32, 1.0)]));
    }
    assert_eq!(
        field.coordinates(p(2.0, 0.0)),
        Ok(vec![(0, 0.75), (1, 0.25)])
    );
    assert_eq!(
        field.coordinates(p(0.0, 1.5)),
        Ok(vec![(0, 0.75), (3, 0.25)])
    );
    for k in 0..320 {
        let height = 10.0_f64.powi(-k);
        let shares = field.coordinates(p(2.0, height)).unwrap();
        let of = |v: u32| shares.iter().find(|s| s.0 == v).map_or(0.0, |s| s.1);
        let off = (of(0) - 0.75).abs() + (of(1) - 0.25).abs();
        assert!(off <= 2.0 * height + 1e-15, "{height}: {shares:?}");
    }
}

/// Sibson's second interpolant and the fitted gradients are exact for a spherical field, which
/// the first interpolant is not.
#[test]
fn a_spherical_field_is_reproduced_with_its_gradients() {
    let sites = scattered(80, 5);
    let field = NaturalNeighbours::new(&sites).unwrap();
    let sphere = |q: Point2| 1.0 + 2.0 * q.x - q.y + 0.25 * q.dot(q);
    let slope = |q: Point2| Vec2::new(2.0, -1.0) + q * 0.5;
    let values: Vec<Scalar> = sites.iter().map(|&s| sphere(s)).collect();
    let exact: Vec<Vec2> = sites.iter().map(|&s| slope(s)).collect();
    let fitted = field.gradients(&values).unwrap();
    // Sites well inside have their neighbours all round.
    let deep = |q: Point2| (q - p(5.0, 5.0)).abs().max_element() < 3.0;
    let mut checked = 0;
    for (k, &s) in sites.iter().enumerate().filter(|(_, &s)| deep(s)) {
        assert!((fitted[k] - exact[k]).length() < 1e-9, "{s}: {}", fitted[k]);
        checked += 1;
    }
    assert!(checked > 15, "{checked}");
    let mut rng = Rng(11);
    let mut rough: Scalar = 0.0;
    for _ in 0..300 {
        let at = p(2.0 + 6.0 * rng.next(), 2.0 + 6.0 * rng.next());
        let got = field.interpolate_smooth(&values, &exact, at).unwrap();
        assert!((got - sphere(at)).abs() < 1e-10, "{at}: {got}");
        rough = rough.max((field.interpolate(&values, at).unwrap() - sphere(at)).abs());
    }
    assert!(rough > 1e-2, "{rough}");
}

/// On the hull a site has no cell all round, and its gradient is the least-squares one over all
/// its Delaunay neighbours by the inverse square of their distance, solved here from the
/// triangles: its residual there is square to both axes.
#[test]
fn a_hull_sites_gradient_is_fitted_to_all_its_neighbours() {
    let sites = scattered(40, 17);
    let field = NaturalNeighbours::new(&sites).unwrap();
    let mut rng = Rng(19);
    let values: Vec<Scalar> = sites.iter().map(|_| rng.next()).collect();
    let slopes = field.gradients(&values).unwrap();
    let tri = axiolid_triangulate::triangulate(&sites, &[]).unwrap();
    let triangles = tri.triangles().as_chunks::<3>().0;
    let mut hull = 0;
    for v in 0..sites.len() as u32 {
        let mut beside: Vec<u32> = triangles
            .iter()
            .filter(|t| t.contains(&v))
            .flatten()
            .copied()
            .filter(|&w| w != v)
            .collect();
        let corners = beside.len() / 2;
        beside.sort_unstable();
        beside.dedup();
        // Inside, as many neighbours as triangles; on the hull one more.
        if beside.len() == corners {
            continue;
        }
        hull += 1;
        let at = |w: u32| sites[w as usize];
        let residual: Vec2 = beside
            .iter()
            .map(|&w| {
                let d = at(w) - at(v);
                let off = values[w as usize] - values[v as usize] - slopes[v as usize].dot(d);
                d * (off / d.dot(d))
            })
            .sum();
        assert!(residual.length() < 1e-10, "{v}: {residual}");
    }
    assert!(hull >= 6, "{hull}");
}

#[test]
fn the_smooth_interpolant_takes_each_sites_gradient() {
    let sites = scattered(30, 7);
    let field = NaturalNeighbours::new(&sites).unwrap();
    let mut rng = Rng(13);
    let values: Vec<Scalar> = sites.iter().map(|_| rng.next()).collect();
    let slopes: Vec<Vec2> = sites
        .iter()
        .map(|_| Vec2::new(rng.next(), -rng.next()))
        .collect();
    let step = 1e-6;
    for (k, &s) in sites.iter().enumerate() {
        if (s - p(5.0, 5.0)).abs().max_element() > 2.5 {
            continue;
        }
        assert_eq!(field.interpolate_smooth(&values, &slopes, s), Ok(values[k]));
        for way in [Vec2::X, Vec2::Y, Vec2::new(-0.6, 0.8)] {
            let there = field
                .interpolate_smooth(&values, &slopes, s + way * step)
                .unwrap();
            let slope = (there - values[k]) / step;
            assert!(
                (slope - slopes[k].dot(way)).abs() < 1e-4,
                "{s} {way}: {slope}"
            );
        }
    }
}

#[test]
fn a_merged_site_stands_aside() {
    let sites = [
        p(0.0, 0.0),
        p(4.0, 0.0),
        p(0.0, 0.0),
        p(4.0, 4.0),
        p(0.0, 4.0),
        p(1.0, 2.0),
        p(4.0, 0.0),
    ];
    let field = NaturalNeighbours::new(&sites).unwrap();
    let merged: Vec<(u32, u32)> = field
        .merged_points()
        .iter()
        .map(|m| (m.input, m.kept))
        .collect();
    assert_eq!(merged, [(2, 0), (6, 1)]);
    let shares = field.coordinates(p(2.0, 2.5)).unwrap();
    assert!(shares.iter().all(|s| s.0 != 2 && s.0 != 6));
    let values = [0.0, 4.0, f64::NAN, 8.0, 4.0, 3.0, f64::NAN];
    let got = field.interpolate(&values, p(2.0, 2.5)).unwrap();
    assert!((got - 4.5).abs() < 1e-12, "{got}");
    let slopes = field.gradients(&values).unwrap();
    assert_eq!((slopes[2], slopes[6]), (slopes[0], slopes[1]));
}

#[test]
fn what_has_no_answer_is_refused_by_name() {
    let sites = [p(0.0, 0.0), p(4.0, 0.0), p(0.0, 4.0)];
    let field = NaturalNeighbours::new(&sites).unwrap();
    for outside in [p(-1e-300, 1.0), p(2.0 + 1e-12, 2.0 + 1e-12), p(1e9, 0.0)] {
        assert_eq!(
            field.coordinates(outside),
            Err(NaturalNeighbourError::Outside)
        );
    }
    assert_eq!(
        field.coordinates(p(f64::NAN, 1.0)),
        Err(NaturalNeighbourError::NonFinitePoint)
    );
    // The squares of these are out of range.
    let far = [p(0.0, 0.0), p(4e160, 0.0), p(4e160, 4e160), p(0.0, 4e160)];
    let far = NaturalNeighbours::new(&far).unwrap();
    assert!(matches!(
        far.coordinates(p(1e160, 2e160)),
        Err(NaturalNeighbourError::IllConditioned { .. })
    ));
    let short = NaturalNeighbourError::ValueCount {
        expected: 3,
        found: 2,
    };
    let at = p(1.0, 1.0);
    assert_eq!(field.interpolate(&[1.0, 2.0], at), Err(short.clone()));
    assert_eq!(field.gradients(&[1.0, 2.0]), Err(short.clone()));
    let values = [1.0, 2.0, 3.0];
    assert_eq!(
        field.interpolate_smooth(&values, &[Vec2::ZERO; 2], at),
        Err(short)
    );
    assert_eq!(
        NaturalNeighbours::new(&[p(0.0, 0.0), p(1.0, 1.0), p(2.0, 2.0)]).unwrap_err(),
        TriangulationError::AllPointsCollinear
    );
}
/// However near a point is to a site, an edge or the hull, its shares reproduce it to rounding,
/// on scattered sites and on ones squeezed to a millionth of their width.
#[test]
fn a_point_beside_anything_is_reproduced_to_rounding() {
    let mut rng = Rng(23);
    let mut asked = 0;
    for round in 0..600 {
        let squeeze = 10.0_f64.powi(-(round % 7));
        let sites: Vec<Point2> = scattered(4 + round as usize % 9, 100 + round as u64)
            .iter()
            .map(|q| p(q.x, q.y * squeeze))
            .collect();
        let field = NaturalNeighbours::new(&sites).unwrap();
        for _ in 0..60 {
            let mut some = || sites[(rng.next() * sites.len() as Scalar) as usize];
            let (a, b) = (some(), some());
            let beside = 10.0_f64.powi(-((rng.next() * 17.0) as i32));
            let t = if rng.next() < 0.5 { beside } else { rng.next() };
            let off = Vec2::new(rng.next() - 0.5, (rng.next() - 0.5) * squeeze);
            let at = a.lerp(b, t) + off * beside;
            let shares = match field.coordinates(at) {
                Ok(shares) => shares,
                Err(NaturalNeighbourError::Outside) => continue,
                Err(error) => panic!("{at} of {sites:?}: {error:?}"),
            };
            asked += 1;
            assert!(shares.iter().all(|s| s.1 > 0.0), "{shares:?}");
            let far = |&(v, _): &(u32, Scalar)| (sites[v as usize] - at).length();
            let reach = shares.iter().map(far).fold(0.0, Scalar::max);
            let missed: Vec2 = shares
                .iter()
                .map(|&(v, l)| (sites[v as usize] - at) * l)
                .sum();
            assert!(
                missed.length() <= 1e-11 * reach + 4e-15,
                "{at} of {sites:?}: {missed}"
            );
        }
    }
    assert!(asked > 20_000, "{asked}");
}
