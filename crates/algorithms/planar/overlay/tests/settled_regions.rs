//! What an operation returns at a tolerance is a valid region at that
//! tolerance, and no hole of it is lost (#580).
//!
//! Settling repaired each output ring by itself, so two rings sharing a corner
//! could come to differ by the tolerance and overlap; a hole whose corners all lay
//! within the tolerance of the outline had no owner and was dropped.
//! `scripts/probe_weld_mutants.py` lists the faults these tests must catch.

use axiolid_core::{Frame2, Point2, Tolerance, Vec2};
use axiolid_overlay::{
    offset_polygons, overlay, total_area, union_soup, FillRule, JoinStyle, OverlayInput,
    OverlayOperation, Polygon, Region, Ring,
};

struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn within(&mut self, reach: f64) -> f64 {
        (2.0 * self.next() - 1.0) * reach
    }
}

fn ring(points: &[(f64, f64)]) -> Ring {
    Ring {
        points: points.iter().map(|&(x, y)| Point2::new(x, y)).collect(),
    }
}

fn at(linear: f64) -> Tolerance {
    Tolerance::new(linear, 1e-9).unwrap()
}

/// The rings that are valid alone at `t`.
fn valid(rings: Vec<Ring>, t: Tolerance) -> Vec<Ring> {
    let alone = |r: &Ring| Region::new(vec![polygon(r)], t).is_ok();
    rings.into_iter().filter(alone).collect()
}

fn polygon(ring: &Ring) -> Polygon {
    Polygon {
        outer: ring.clone(),
        holes: Vec::new(),
    }
}

fn outline(polygons: &[Polygon]) -> f64 {
    let length = |r: &Ring| {
        let next = r.points.iter().cycle().skip(1);
        r.points
            .iter()
            .zip(next)
            .map(|(a, b)| (*b - *a).length())
            .sum::<f64>()
    };
    let rings = polygons
        .iter()
        .flat_map(|p| std::iter::once(&p.outer).chain(&p.holes));
    rings.map(length).sum()
}

#[test]
fn two_triangles_with_a_short_common_edge_unite_to_a_region() {
    let rings = [
        ring(&[
            (21.50556807733031, 6.0280790789358125),
            (18.789268221013497, 8.744378929629459),
            (21.505568074811357, 6.0280790748869615),
        ]),
        ring(&[
            (21.505568074811357, 6.0280790748869615),
            (21.50556807733031, 6.0280790789358125),
            (18.789268224141342, 3.3117792257468435),
        ]),
    ];
    for linear in [1e-10, 1e-9] {
        let out = union_soup(&rings, at(linear)).unwrap();
        Region::new(out, at(linear)).unwrap_or_else(|e| panic!("{linear:e}: {e:?}"));
    }
}

/// The plan shadows of the upright triangles of a round wall whose corners
/// are up to 10 um off.
fn shadows(rng: &mut Lcg) -> Vec<Ring> {
    let n = 3 + (rng.next() * 12.0) as usize;
    let off = 10f64.powf(-9.0 + 4.0 * rng.next());
    let centre = Point2::new(rng.within(30.0), rng.within(30.0));
    let radius = 0.2 + 5.0 * rng.next();
    let (start, step) = (std::f64::consts::TAU * rng.next(), 0.02 + 1.5 * rng.next());
    let mut row = || -> Vec<Point2> {
        (0..=n)
            .map(|k| {
                let on = centre + Vec2::from_angle(start + step * k as f64) * radius;
                on + Vec2::new(rng.within(off), rng.within(off))
            })
            .collect()
    };
    let (low, high) = (row(), row());
    (0..n)
        .flat_map(|k| {
            [
                vec![low[k], low[k + 1], high[k]],
                vec![high[k], low[k + 1], high[k + 1]],
            ]
        })
        .map(|points| Ring { points })
        .collect()
}

#[test]
fn shadows_of_round_walls_unite_to_regions() {
    let mut rng = Lcg(580);
    for case in 0..1_500 {
        let rings = shadows(&mut rng);
        for linear in [1e-9, 1e-7] {
            let kept = valid(rings.clone(), at(linear));
            let out = union_soup(&kept, at(linear)).unwrap();
            Region::new(out, at(linear)).unwrap_or_else(|e| panic!("{case} at {linear:e}: {e:?}"));
        }
    }
}

/// Triangles whose corners lie within `spread` of nine points a metre apart, or
/// of one.
fn crowd(rng: &mut Lcg, count: usize, spread: f64, apart: bool) -> Vec<Ring> {
    (0..count)
        .map(|_| {
            let mut corner = || {
                let mut place = || {
                    if apart {
                        (3.0 * rng.next()).floor()
                    } else {
                        0.0
                    }
                };
                let (x, y) = (place(), place());
                Point2::new(x + rng.within(spread), y + rng.within(spread))
            };
            let mut points = vec![corner(), corner(), corner()];
            if (points[1] - points[0]).perp_dot(points[2] - points[0]) < 0.0 {
                points.reverse();
            }
            Ring { points }
        })
        .collect()
}

#[test]
fn crowded_corners_give_regions_and_move_no_farther_than_the_tolerance() {
    let (eps, t) = (1e-3, at(1e-3));
    let mut rng = Lcg(5801);
    let frame = Frame2 {
        origin: Point2::ZERO,
        x: Vec2::X,
        y: Vec2::Y,
    };
    for case in 0..500 {
        let spread = eps * [3.0, 8.0, 20.0, 100.0][case % 4];
        let count = 3 + (rng.next() * 25.0) as usize;
        let mut soup = || valid(crowd(&mut rng, count, spread, case % 3 != 0), t);
        let (a, b) = (soup(), soup());
        let region = |polygons: Vec<Polygon>, what: &str| {
            Region::new(polygons, t).unwrap_or_else(|e| panic!("{case} {what}: {e:?}"));
        };
        let one = union_soup(&a, t).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        region(one.clone(), "union");
        // Against the union with nothing moved: a lost hole is far more area
        // than a boundary moved by the tolerance.
        let still = union_soup(&a, at(1e-13)).unwrap();
        let off = (total_area(&one) - total_area(&still)).abs();
        assert!(off <= eps * outline(&still), "{case}: {off}");
        for distance in [2.5 * eps, -2.5 * eps] {
            let moved = offset_polygons(&one, distance, JoinStyle::Bevel, t).unwrap();
            region(moved.polygons, "offset");
        }
        let input = |rings: &[Ring]| OverlayInput {
            frame,
            polygons: rings.iter().map(polygon).collect(),
        };
        for operation in [
            OverlayOperation::Difference,
            OverlayOperation::Intersection,
            OverlayOperation::Xor,
        ] {
            let out = overlay(&input(&a), &input(&b), operation, FillRule::NonZero, t)
                .unwrap_or_else(|e| panic!("{case} {operation:?}: {e:?}"));
            region(out.polygons, "boolean");
        }
    }
}

#[test]
fn a_gap_wedged_between_three_walls_stays() {
    // Three thin triangles round a gap whose corners lie within a millimetre
    // of the outline.
    let rings = [
        ring(&[
            (1.999633379475183, 1.9990505639384448),
            (0.0022766860742652025, 0.0023912116258256355),
            (1.0010227475512035, 0.9989968721707301),
        ]),
        ring(&[
            (0.0021196316428325514, 0.00021297205261207463),
            (1.000571025074243, 1.9993172787784392),
            (1.0012702290047137, 2.002532970671221),
        ]),
        ring(&[
            (-0.000712671766132698, 1.001145360370731),
            (1.9988730660703171, -0.002798925703329379),
            (0.0006839043491530863, 2.002868970676685),
        ]),
    ];
    let area = |linear: f64| total_area(&union_soup(&rings, at(linear)).unwrap());
    assert!((area(1e-3) - area(1e-13)).abs() < 5e-3);
}
