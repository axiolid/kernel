//! A region's convex pieces (#135): convex, of its own vertices, and tiling it.

use std::collections::BTreeSet;

use axiolid_core::{Point2, Tolerance};
use axiolid_exact::{Arith, Dyadic};
use axiolid_guarantees::Sign;
use axiolid_overlay::{Polygon, Region, Ring};

struct Lcg(u64);

impl Lcg {
    fn below(&mut self, n: u64) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 33) % n) as f64
    }
}

/// The exact turn of `a b c`.
fn turn(a: Point2, b: Point2, c: Point2) -> Option<Sign> {
    let less = |p: f64, q: f64| {
        Dyadic::try_from_f64(p)
            .unwrap()
            .sub(&Dyadic::try_from_f64(q).unwrap())
    };
    let left = less(b.x, a.x).mul(&less(c.y, a.y));
    left.sub(&less(b.y, a.y).mul(&less(c.x, a.x))).sign()
}

fn tolerance() -> Tolerance {
    Tolerance::new(1e-9, 1e-9).unwrap()
}

fn region(points: Vec<Point2>) -> Region {
    let outer = Ring { points };
    Region::new(
        vec![Polygon {
            outer,
            holes: vec![],
        }],
        tolerance(),
    )
    .expect("a simple polygon")
}

fn area(ring: &Ring) -> f64 {
    let p = &ring.points;
    (0..p.len())
        .map(|i| p[i].perp_dot(p[(i + 1) % p.len()]))
        .sum::<f64>()
        / 2.0
}

fn key(p: Point2) -> [u64; 2] {
    [(p.x + 0.0).to_bits(), (p.y + 0.0).to_bits()]
}

/// Holes that touch the outer ring and each other: at corners of both, and with a corner inside the
/// other's side.
#[test]
fn holes_that_touch_are_cut_too() {
    let ring = |points: &[(f64, f64)]| Ring {
        points: points.iter().copied().map(Point2::from).collect(),
    };
    let outer = ring(&[(0.0, 0.0), (9.0, 0.0), (9.0, 6.0), (0.0, 6.0)]);
    let holes = vec![
        // Corners on two of the sides of the outer ring.
        ring(&[(0.0, 2.0), (1.0, 3.0), (2.0, 2.0), (1.0, 1.0)]),
        ring(&[(9.0, 4.0), (8.0, 3.0), (7.0, 4.0), (8.0, 5.0)]),
        // One on another's side, and one at another's corner.
        ring(&[(3.0, 1.0), (3.0, 5.0), (4.0, 5.0), (4.0, 1.0)]),
        ring(&[(4.0, 2.0), (5.0, 3.0), (6.0, 2.0), (5.0, 1.5)]),
        ring(&[(6.0, 2.0), (6.5, 3.0), (7.0, 2.0)]),
    ];
    let cut: f64 = holes.iter().map(area).sum::<f64>().abs();
    let whole = Region::new(vec![Polygon { outer, holes }], tolerance()).expect("they only touch");
    let parts = whole.convex_parts().expect("cut");
    let total: f64 = parts.iter().map(area).sum();
    assert!((total - (54.0 - cut)).abs() < 1e-12, "{total} {cut}");
    assert!(parts.iter().all(|p| area(p) > 0.0));
}

/// Unions of random boxes less others: corners in line, holes, and parts that touch.
#[test]
fn random_regions_are_tiled_by_convex_pieces_of_their_own_vertices() {
    let mut rng = Lcg(0xF7);
    let mut polygons = 0;
    let (mut cut, mut pieces, mut reflex, mut holes) = (0, 0, 0, 0);
    for case in 0..300 {
        let turned = case % 2 == 1;
        let place = |rng: &mut Lcg| {
            let (x, y) = (rng.below(12), rng.below(12));
            let (w, h) = (1.0 + rng.below(6), 1.0 + rng.below(6));
            let (s, c) = (if turned { 0.3 * rng.below(4) } else { 0.0 }).sin_cos();
            let at = |(u, v): (f64, f64)| Point2::new(x + u * c - v * s, y + u * s + v * c);
            region([(0.0, 0.0), (w, 0.0), (w, h), (0.0, h)].map(at).to_vec())
        };
        let mut whole = place(&mut rng);
        for _ in 0..5 {
            whole = whole.union(&place(&mut rng), tolerance()).unwrap();
        }
        for _ in 0..3 {
            whole = whole.difference(&place(&mut rng), tolerance()).unwrap();
        }
        let Some(parts) = whole.convex_parts() else {
            continue;
        };
        cut += 1;
        let own: BTreeSet<[u64; 2]> = whole
            .boundary_rings()
            .iter()
            .flat_map(|r| r.points.iter().map(|&p| key(p)))
            .collect();
        for part in &parts {
            let p = &part.points;
            let n = p.len();
            assert!(n >= 3 && p.iter().all(|&q| own.contains(&key(q))));
            for i in 0..n {
                let turn = turn(p[i], p[(i + 1) % n], p[(i + 2) % n]);
                assert_ne!(turn, Some(Sign::Negative), "{case}: {p:?}");
            }
            // Exactly more than nothing, which a sliver between corners nearly in line rounds away.
            assert!(area(part) > -1e-12, "{case}: {p:?}");
        }
        // As much as the region and none twice: they tile it.
        let total: f64 = whole.boundary_rings().iter().map(area).sum();
        assert!(
            (parts.iter().map(area).sum::<f64>() - total).abs() < 1e-9,
            "{case}"
        );
        let wide: Vec<&Ring> = parts.iter().filter(|p| area(p) > 1e-6).collect();
        for (i, a) in wide.iter().enumerate().take(12) {
            for b in &wide[i + 1..] {
                let both = region(a.points.clone())
                    .intersection(&region(b.points.clone()), tolerance())
                    .unwrap();
                let shared: f64 = both.boundary_rings().iter().map(area).sum();
                assert!(shared.abs() < 1e-9, "{case}: {shared}");
            }
        }
        pieces += parts.len();
        polygons += whole.polygons().len();
        holes += whole.boundary_rings().len() - whole.polygons().len();
        for ring in whole.boundary_rings() {
            let p = &ring.points;
            let n = p.len();
            let bends =
                |i: &usize| turn(p[*i], p[(i + 1) % n], p[(i + 2) % n]) == Some(Sign::Negative);
            reflex += (0..n).filter(bends).count();
        }
    }
    println!("{cut} cut into {pieces}, {reflex} reflex, {holes} holes");
    assert!(cut == 300 && holes > 20, "{cut} {holes}");
    // No diagonal is left that could go: at most two are needed at a reflex corner.
    assert!(pieces <= 2 * reflex + polygons, "{pieces} {reflex}");
}
