//! Minkowski sums and erosions by a polygon, convex or not, and by a
//! region (#145), and disc morphology on a stated side (#163).
//!
//! Oracles written apart from the construction:
//! - a point is in `R + K` exactly when the polygon `x - K` meets `R`, and
//!   in `R - K` exactly when `x + K` lies within `R`, decided here by
//!   point-in-polygon and segment crossings on random points kept away
//!   from the result's boundary (for non-convex operands: the boundaries
//!   cross or a vertex of one lies in the other);
//! - for a disc, a point is in the exact dilation when its distance to `R`
//!   is at most `r`, and in the exact erosion when it lies in `R` at least
//!   `r` from its boundary; for convex polygons the areas are
//!   `A + L r + pi r^2` and `A - L r + r^2 sum cot(theta_i / 2)`.

use axiolid_core::Vec2;
use axiolid_core::{Point2, Tolerance};
use axiolid_overlay::{BoundSide, MinkowskiError, MorphologyMode, Polygon, Region, Ring};

fn tol() -> Tolerance {
    Tolerance::METRE
}

fn ring(points: &[(f64, f64)]) -> Ring {
    Ring {
        points: points.iter().map(|&(x, y)| Point2::new(x, y)).collect(),
    }
}

fn region(polygons: Vec<Polygon>) -> Region {
    Region::new(polygons, tol()).expect("a valid region")
}

/// A U-shaped block with a square hole in its base: non-convex, with a hole.
fn u_with_hole() -> Region {
    region(vec![Polygon {
        outer: ring(&[
            (0.0, 0.0),
            (6.0, 0.0),
            (6.0, 5.0),
            (4.0, 5.0),
            (4.0, 2.0),
            (2.0, 2.0),
            (2.0, 5.0),
            (0.0, 5.0),
        ]),
        holes: vec![ring(&[(0.5, 0.5), (1.5, 0.5), (1.5, 1.5), (0.5, 1.5)])],
    }])
}

/// A rectangle `w x h` about the origin, turned by `angle`.
fn rectangle(w: f64, h: f64, angle: f64) -> Vec<Point2> {
    let (s, c) = angle.sin_cos();
    [(-w, -h), (w, -h), (w, h), (-w, h)]
        .iter()
        .map(|&(x, y)| Point2::new(0.5 * (c * x - s * y), 0.5 * (s * x + c * y)))
        .collect()
}

fn in_ring(points: &[Point2], p: Point2) -> bool {
    let mut inside = false;
    let n = points.len();
    for i in 0..n {
        let (a, b) = (points[i], points[(i + 1) % n]);
        if (a.y > p.y) != (b.y > p.y) && p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x {
            inside = !inside;
        }
    }
    inside
}

fn in_region(region: &Region, p: Point2) -> bool {
    region.polygons().iter().any(|poly| {
        in_ring(&poly.outer.points, p) && !poly.holes.iter().any(|h| in_ring(&h.points, p))
    })
}

/// Edges of a region.
fn edges(region: &Region) -> Vec<(Point2, Point2)> {
    region
        .boundary_rings()
        .iter()
        .flat_map(|r| {
            let n = r.points.len();
            (0..n).map(move |i| (r.points[i], r.points[(i + 1) % n]))
        })
        .collect()
}

fn cross(a: Point2, b: Point2, c: Point2) -> f64 {
    (b - a).perp_dot(c - a)
}

fn segments_cross(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    let (d1, d2) = (cross(a, b, c), cross(a, b, d));
    let (d3, d4) = (cross(c, d, a), cross(c, d, b));
    (d1 > 0.0) != (d2 > 0.0) && (d3 > 0.0) != (d4 > 0.0)
}

/// Distance from `p` to a segment.
fn to_segment(p: Point2, a: Point2, b: Point2) -> f64 {
    let d = b - a;
    let t = ((p - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
    (a + d * t - p).length()
}

fn to_boundary(region: &Region, p: Point2) -> f64 {
    edges(region)
        .iter()
        .map(|&(a, b)| to_segment(p, a, b))
        .fold(f64::INFINITY, f64::min)
}

/// Whether the convex polygon `k` meets `region` (boundaries or either
/// inside the other).
fn meets(k: &[Point2], region: &Region) -> bool {
    let n = k.len();
    for &(a, b) in &edges(region) {
        for i in 0..n {
            if segments_cross(a, b, k[i], k[(i + 1) % n]) {
                return true;
            }
        }
        if in_ring(k, a) {
            return true;
        }
    }
    k.iter().any(|&q| in_region(region, q))
}

/// Whether the convex polygon `k` lies within `region`.
fn within(k: &[Point2], region: &Region) -> bool {
    let n = k.len();
    k.iter().all(|&q| in_region(region, q))
        && !edges(region).iter().any(|&(a, b)| {
            (0..n).any(|i| segments_cross(a, b, k[i], k[(i + 1) % n])) || in_ring(k, a)
        })
}

/// Deterministic points over a box.
fn samples(lo: Point2, hi: Point2, count: usize) -> Vec<Point2> {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..count)
        .map(|_| Point2::new(lo.x + (hi.x - lo.x) * next(), lo.y + (hi.y - lo.y) * next()))
        .collect()
}

#[test]
fn an_axis_rectangle_widens_a_frame_by_its_half_sides() {
    // [0, 4]^2 with the hole [1, 3]^2, plus [-1/4, 1/4] x [-1/10, 1/10]:
    // the outside grows to [-1/4, 17/4] x [-1/10, 41/10] and the hole
    // shrinks to [5/4, 11/4] x [11/10, 29/10].
    let frame = region(vec![Polygon {
        outer: ring(&[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]),
        holes: vec![ring(&[(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0)])],
    }]);
    let k = ring(&[(-0.25, -0.1), (0.25, -0.1), (0.25, 0.1), (-0.25, 0.1)]);
    let sum = frame.minkowski_sum(&k, tol()).unwrap();
    assert_eq!(sum.component_count(), 1);
    assert_eq!(sum.polygons()[0].holes.len(), 1);
    let want = 4.5 * 4.2 - 1.5 * 1.8;
    assert!(
        (sum.area() - want).abs() < 1e-12,
        "{} vs {want}",
        sum.area()
    );
    // And eroding it back by the same rectangle recovers the frame.
    let back = sum.minkowski_erosion(&k, tol()).unwrap();
    assert!(
        (back.area() - frame.area()).abs() < 1e-12,
        "{}",
        back.area()
    );
}

#[test]
fn a_turned_rectangle_summed_with_a_non_convex_region_with_a_hole() {
    let r = u_with_hole();
    for angle in [0.0, 0.3, 1.1] {
        let k = rectangle(0.8, 0.3, angle);
        let sum = r.minkowski_sum(&Ring { points: k.clone() }, tol()).unwrap();
        let mut checked = 0;
        for p in samples(Point2::new(-1.5, -1.5), Point2::new(7.5, 6.5), 3000) {
            if to_boundary(&sum, p) < 1e-6 {
                continue;
            }
            let moved: Vec<Point2> = k
                .iter()
                .map(|q| Point2::new(p.x - q.x, p.y - q.y))
                .collect();
            assert_eq!(
                in_region(&sum, p),
                meets(&moved, &r),
                "angle {angle}, point {p:?}"
            );
            checked += 1;
        }
        assert!(checked > 2500);
    }
}

#[test]
fn a_turned_rectangle_eroding_a_non_convex_region_with_a_hole() {
    let r = u_with_hole();
    for angle in [0.0, 0.4] {
        let k = rectangle(0.8, 0.3, angle);
        let eroded = r
            .minkowski_erosion(&Ring { points: k.clone() }, tol())
            .unwrap();
        assert!(!eroded.is_empty());
        for p in samples(Point2::new(-0.5, -0.5), Point2::new(6.5, 5.5), 3000) {
            if to_boundary(&eroded, p) < 1e-6 {
                continue;
            }
            let moved: Vec<Point2> = k
                .iter()
                .map(|q| Point2::new(p.x + q.x, p.y + q.y))
                .collect();
            assert_eq!(
                in_region(&eroded, p),
                within(&moved, &r),
                "angle {angle}, point {p:?}"
            );
        }
    }
}

/// The exact disc dilation and erosion, pointwise.
fn in_exact_dilation(r: &Region, p: Point2, radius: f64) -> bool {
    in_region(r, p) || to_boundary(r, p) <= radius
}

fn in_exact_erosion(r: &Region, p: Point2, radius: f64) -> bool {
    in_region(r, p) && to_boundary(r, p) >= radius
}

#[test]
fn inner_and_outer_discs_bracket_the_exact_morphology() {
    let convex = region(vec![Polygon {
        outer: ring(&[(0.0, 0.0), (5.0, 0.0), (6.0, 3.0), (2.0, 4.0)]),
        holes: vec![],
    }]);
    for r in [convex, u_with_hole()] {
        for radius in [0.2, 0.45] {
            let di = r.dilate_inner(radius, tol()).unwrap();
            let dout = r.dilate_outer(radius, tol()).unwrap();
            let ei = r.erode_inner(radius, tol()).unwrap();
            let eo = r.erode_outer(radius, tol()).unwrap();
            assert_eq!(di.bound().unwrap().side, BoundSide::Inner);
            assert_eq!(dout.bound().unwrap().side, BoundSide::Outer);
            assert_eq!(ei.bound().unwrap().side, BoundSide::Inner);
            assert_eq!(eo.bound().unwrap().side, BoundSide::Outer);
            for b in [di.bound(), dout.bound(), ei.bound(), eo.bound()] {
                // The 64-gon's deviation, about 0.12% of the radius, plus
                // the margin.
                let d = b.unwrap().deviation;
                assert!(d > 0.0 && d < 2e-3 * radius + 1e-5, "{d}");
            }
            assert!(r.dilate(radius, tol()).unwrap().bound().is_none());
            for p in samples(Point2::new(-1.0, -1.0), Point2::new(7.0, 6.0), 4000) {
                // Inner results lie within the exact one, the exact one
                // within the outer results.
                if in_region(&di, p) {
                    assert!(in_exact_dilation(&r, p, radius), "dilate_inner {p:?}");
                }
                if in_exact_dilation(&r, p, radius) {
                    assert!(in_region(&dout, p), "dilate_outer {p:?}");
                }
                if in_region(&ei, p) {
                    assert!(in_exact_erosion(&r, p, radius), "erode_inner {p:?}");
                }
                if in_exact_erosion(&r, p, radius) {
                    assert!(in_region(&eo, p), "erode_outer {p:?}");
                }
            }
            assert!(di.area() <= dout.area() && ei.area() <= eo.area());
        }
    }
}

#[test]
fn inner_and_outer_areas_bracket_the_exact_areas_on_convex_input() {
    // A convex quadrilateral: exact dilation area A + L r + pi r^2, exact
    // erosion area A - L r + r^2 sum cot(theta_i / 2) (for r below where
    // an edge vanishes).
    let pts = [(0.0, 0.0), (5.0, 0.0), (6.0, 3.0), (2.0, 4.0)];
    let convex = region(vec![Polygon {
        outer: ring(&pts),
        holes: vec![],
    }]);
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let n = p.len();
    let perimeter: f64 = (0..n).map(|i| (p[(i + 1) % n] - p[i]).length()).sum();
    let cot_sum: f64 = (0..n)
        .map(|i| {
            let (a, b, c) = (p[(i + n - 1) % n], p[i], p[(i + 1) % n]);
            let (u, v) = ((a - b).normalize(), (c - b).normalize());
            let theta = u.dot(v).clamp(-1.0, 1.0).acos();
            1.0 / (0.5 * theta).tan()
        })
        .sum();
    let area = convex.area();
    for radius in [0.1, 0.3, 0.6] {
        let dilation = area + perimeter * radius + core::f64::consts::PI * radius * radius;
        let erosion = area - perimeter * radius + radius * radius * cot_sum;
        let (di, dout) = (
            convex.dilate_inner(radius, tol()).unwrap(),
            convex.dilate_outer(radius, tol()).unwrap(),
        );
        let (ei, eo) = (
            convex.erode_inner(radius, tol()).unwrap(),
            convex.erode_outer(radius, tol()).unwrap(),
        );
        assert!(
            di.area() < dilation && dilation < dout.area(),
            "{} {dilation} {}",
            di.area(),
            dout.area()
        );
        assert!(
            ei.area() < erosion && erosion < eo.area(),
            "{} {erosion} {}",
            ei.area(),
            eo.area()
        );
        // And close: within the deviation times the boundary's length.
        let slack = 2.0
            * di.bound()
                .unwrap()
                .deviation
                .max(dout.bound().unwrap().deviation)
            * (perimeter + 7.0 * radius);
        assert!(
            dout.area() - di.area() < slack,
            "{} {}",
            dout.area() - di.area(),
            slack
        );
    }
}

// ---------------------------------------------------------------------
// Non-convex structuring polygons and regions (#145).
// ---------------------------------------------------------------------

/// The L-shape `[0, 2s] x [0, s]  union  [0, s] x [0, 2s]`.
fn l_shape(s: f64) -> Ring {
    ring(&[
        (0.0, 0.0),
        (2.0 * s, 0.0),
        (2.0 * s, s),
        (s, s),
        (s, 2.0 * s),
        (0.0, 2.0 * s),
    ])
}

/// An arrowhead pointing right, reflex at its back vertex, turned by
/// `angle` about its middle and moved to `centre`.
fn dart(angle: f64, centre: (f64, f64)) -> Ring {
    let (s, c) = angle.sin_cos();
    Ring {
        points: [(0.0, 0.0), (2.0, 1.0), (0.0, 2.0), (0.5, 1.0)]
            .iter()
            .map(|&(x, y)| {
                let (x, y) = (x - 1.0, y - 1.0);
                Point2::new(c * x - s * y + centre.0, s * x + c * y + centre.1)
            })
            .collect(),
    }
}

fn single(r: &Ring) -> Region {
    region(vec![Polygon {
        outer: r.clone(),
        holes: vec![],
    }])
}

/// The region reflected and moved to `x` (`x - B`), or moved by `x`
/// (`x + B`).
fn placed(b: &Region, x: Point2, reflect: bool) -> Region {
    let s = if reflect { -1.0 } else { 1.0 };
    let map = |r: &Ring| Ring {
        points: r
            .points
            .iter()
            .map(|q| Point2::new(x.x + s * q.x, x.y + s * q.y))
            .collect(),
    };
    Region::new(
        b.polygons()
            .iter()
            .map(|p| Polygon {
                outer: map(&p.outer),
                holes: p.holes.iter().map(map).collect(),
            })
            .collect(),
        tol(),
    )
    .unwrap()
}

/// Whether two regions meet: their boundaries cross, or a vertex of one
/// lies in the other (if the boundaries do not cross, an outer ring of
/// one lies inside the other). Exact enough away from touching.
fn regions_meet(a: &Region, b: &Region) -> bool {
    let (ea, eb) = (edges(a), edges(b));
    ea.iter()
        .any(|&(p, q)| eb.iter().any(|&(r, s)| segments_cross(p, q, r, s)))
        || ea.iter().any(|&(p, _)| in_region(b, p))
        || eb.iter().any(|&(p, _)| in_region(a, p))
}

/// Whether `inner` lies within `outer`: no crossing, every vertex of
/// `inner` in `outer`, no vertex of `outer` in `inner`.
fn region_within(inner: &Region, outer: &Region) -> bool {
    let (ei, eo) = (edges(inner), edges(outer));
    !ei.iter()
        .any(|&(p, q)| eo.iter().any(|&(r, s)| segments_cross(p, q, r, s)))
        && ei.iter().all(|&(p, _)| in_region(outer, p))
        && !eo.iter().any(|&(p, _)| in_region(inner, p))
}

/// Check a sum and an erosion against the definitions on sampled points
/// clear of the results' boundaries.
fn check_by_definition(
    r: &Region,
    k: &Region,
    sum: &Region,
    eroded: &Region,
    lo: Point2,
    hi: Point2,
) {
    let mut checked = (0, 0);
    for p in samples(lo, hi, 1500) {
        if to_boundary(sum, p) > 1e-6 {
            assert_eq!(
                in_region(sum, p),
                regions_meet(&placed(k, p, true), r),
                "sum at {p:?}"
            );
            checked.0 += 1;
        }
        if to_boundary(eroded, p) > 1e-6 {
            assert_eq!(
                in_region(eroded, p),
                region_within(&placed(k, p, false), r),
                "erosion at {p:?}"
            );
            checked.1 += 1;
        }
    }
    assert!(checked.0 > 1400 && checked.1 > 1400, "{checked:?}");
}

/// The area of the symmetric difference.
fn apart(a: &Region, b: &Region) -> f64 {
    a.difference(b, tol()).unwrap().area() + b.difference(a, tol()).unwrap().area()
}

/// The corners of a region, sorted: vertices where the boundary turns
/// (the result keeps vertices where pieces met on a straight edge). The
/// turn is exact for the small dyadic coordinates used here.
fn vertices(region: &Region) -> Vec<(f64, f64)> {
    let mut v: Vec<(f64, f64)> = region
        .boundary_rings()
        .iter()
        .flat_map(|r| {
            let n = r.points.len();
            (0..n)
                .filter(move |&i| {
                    cross(
                        r.points[(i + n - 1) % n],
                        r.points[i],
                        r.points[(i + 1) % n],
                    ) != 0.0
                })
                .map(move |i| (r.points[i].x, r.points[i].y))
        })
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    v
}

#[test]
fn a_rectangle_plus_an_l_shape_is_an_l_shape() {
    // [0, 4] x [0, 1] + L(1) = [0, 6] x [0, 2]  union  [0, 5] x [0, 3].
    let r = single(&ring(&[(0.0, 0.0), (4.0, 0.0), (4.0, 1.0), (0.0, 1.0)]));
    let sum = r.minkowski_sum(&l_shape(1.0), tol()).unwrap();
    assert_eq!(sum.area(), 17.0);
    assert_eq!(
        vertices(&sum),
        vec![
            (0.0, 0.0),
            (0.0, 3.0),
            (5.0, 2.0),
            (5.0, 3.0),
            (6.0, 0.0),
            (6.0, 2.0)
        ]
    );
}

#[test]
fn an_l_shape_plus_itself_is_a_staircase() {
    // The pieces' sums are [0, 4] x [0, 2], [0, 3]^2 and [0, 2] x [0, 4].
    let l = l_shape(1.0);
    let sum = single(&l).minkowski_sum(&l, tol()).unwrap();
    assert_eq!(sum.area(), 13.0);
    assert_eq!(
        vertices(&sum),
        vec![
            (0.0, 0.0),
            (0.0, 4.0),
            (2.0, 3.0),
            (2.0, 4.0),
            (3.0, 2.0),
            (3.0, 3.0),
            (4.0, 0.0),
            (4.0, 2.0)
        ]
    );
}

#[test]
fn a_hole_stays_open_or_closes_with_the_operand_size() {
    // [0, 10]^2 with the hole [3, 7]^2, plus L(s): the outside becomes
    // [0, 10 + 2s] x [0, 10 + s]  union  [0, 10 + s] x [0, 10 + 2s], and a
    // point x stays in the hole while the box of x - L(s), [x - 2s, x]^2,
    // fits inside it: the hole [3 + 2s, 7]^2 while 2s < 4.
    let frame = region(vec![Polygon {
        outer: ring(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]),
        holes: vec![ring(&[(3.0, 3.0), (7.0, 3.0), (7.0, 7.0), (3.0, 7.0)])],
    }]);
    let outer = |s: f64| 2.0 * (10.0 + 2.0 * s) * (10.0 + s) - (10.0 + s) * (10.0 + s);
    for (s, hole) in [(0.5, 3.0), (1.0, 2.0), (1.5, 1.0), (2.5, 0.0), (4.0, 0.0)] {
        let sum = frame.minkowski_sum(&l_shape(s), tol()).unwrap();
        assert_eq!(sum.component_count(), 1);
        let holes = sum.polygons()[0].holes.len();
        assert_eq!(holes, usize::from(hole > 0.0), "s = {s}");
        assert_eq!(sum.area(), outer(s) - hole * hole, "s = {s}");
        if hole > 0.0 {
            let corners = vertices(&single(&sum.polygons()[0].holes[0]));
            let (a, b) = (3.0 + 2.0 * s, 7.0);
            assert_eq!(corners, vec![(a, a), (a, b), (b, a), (b, b)]);
        }
    }
}

#[test]
fn non_convex_sums_and_erosions_match_the_definition() {
    let r = u_with_hole();
    let (lo, hi) = (Point2::new(-2.5, -2.5), Point2::new(8.5, 7.5));
    for angle in [0.0, 0.7, 2.3] {
        // About the origin, and off it (an erosion must not assume the
        // origin lies in the polygon).
        for centre in [(0.0, 0.0), (0.7, -0.5)] {
            let k = dart(angle, centre);
            let k = Ring {
                points: k
                    .points
                    .iter()
                    .map(|p| Point2::new(p.x * 0.6, p.y * 0.6))
                    .collect(),
            };
            let sum = r.minkowski_sum(&k, tol()).unwrap();
            let eroded = r.minkowski_erosion(&k, tol()).unwrap();
            assert!(!eroded.is_empty());
            check_by_definition(&r, &single(&k), &sum, &eroded, lo, hi);
        }
    }
    let k = l_shape(0.4);
    check_by_definition(
        &r,
        &single(&k),
        &r.minkowski_sum(&k, tol()).unwrap(),
        &r.minkowski_erosion(&k, tol()).unwrap(),
        lo,
        hi,
    );
}

#[test]
fn a_region_with_a_hole_as_the_structuring_shape() {
    // Two components, one a square ring: the region's own hole shows
    // through where neither reaches.
    let k = region(vec![
        Polygon {
            outer: ring(&[(0.0, 0.0), (1.2, 0.0), (1.2, 1.2), (0.0, 1.2)]),
            holes: vec![ring(&[(0.3, 0.3), (0.9, 0.3), (0.9, 0.9), (0.3, 0.9)])],
        },
        Polygon {
            outer: ring(&[(1.5, -0.5), (2.0, -0.5), (1.75, 0.2)]),
            holes: vec![],
        },
    ]);
    let r = u_with_hole();
    let sum = r.minkowski_sum_region(&k, tol()).unwrap();
    let eroded = r.minkowski_erosion_region(&k, tol()).unwrap();
    assert!(!eroded.is_empty());
    check_by_definition(
        &r,
        &k,
        &sum,
        &eroded,
        Point2::new(-3.0, -3.0),
        Point2::new(9.0, 8.0),
    );
    // Erosion by nothing would be the whole plane.
    assert_eq!(
        r.minkowski_erosion_region(&Region::empty(), tol()),
        Err(MinkowskiError::EmptyStructuring)
    );
    assert!(r
        .minkowski_sum_region(&Region::empty(), tol())
        .unwrap()
        .is_empty());
}

#[test]
fn swapping_the_operands_gives_the_same_sum() {
    // Each call cuts the other operand into convex pieces.
    let l = l_shape(1.0);
    let d = dart(0.4, (0.3, 0.2));
    let ld = single(&l).minkowski_sum(&d, tol()).unwrap();
    let dl = single(&d).minkowski_sum(&l, tol()).unwrap();
    assert!(apart(&ld, &dl) < 1e-12, "{}", apart(&ld, &dl));
    assert!((ld.area() - dl.area()).abs() < 1e-12);
    // With holes and several components, through the region form.
    let r = u_with_hole();
    let k = single(&l_shape(0.3))
        .union(&single(&dart(0.4, (2.0, -1.0))), tol())
        .unwrap();
    let rk = r.minkowski_sum_region(&k, tol()).unwrap();
    let kr = k.minkowski_sum_region(&r, tol()).unwrap();
    assert_eq!(rk, kr);
    // The region form cuts the smaller operand, the ring form the ring.
    let ring_form = single(&l_shape(0.3).clone())
        .minkowski_sum_region(&r, tol())
        .unwrap();
    let cut_region = r.minkowski_sum(&l_shape(0.3), tol()).unwrap();
    assert!(apart(&ring_form, &cut_region) < 1e-12);
}

#[test]
fn translating_an_operand_translates_the_sum() {
    let r = u_with_hole();
    let k = l_shape(0.5);
    let t = Vec2::new(3.0, -2.0);
    let sum = r.minkowski_sum(&k, tol()).unwrap();
    // Coordinates are dyadic, so every vertex is exact and the corners
    // match bit for bit (straight-edge vertices may differ).
    let same = |a: &Region, b: &Region| {
        assert_eq!(vertices(a), vertices(b));
        assert_eq!(a.area(), b.area());
        assert_eq!(a.component_count(), b.component_count());
    };
    let moved = r.translate(t).unwrap().minkowski_sum(&k, tol()).unwrap();
    same(&moved, &sum.translate(t).unwrap());
    let k_moved = Ring {
        points: k.points.iter().map(|p| *p + t).collect(),
    };
    same(
        &r.minkowski_sum(&k_moved, tol()).unwrap(),
        &sum.translate(t).unwrap(),
    );
    let eroded = r.minkowski_erosion(&k, tol()).unwrap();
    assert!(!eroded.is_empty());
    same(
        &r.minkowski_erosion(&k_moved, tol()).unwrap(),
        &eroded.translate(-t).unwrap(),
    );
    same(
        &r.translate(t)
            .unwrap()
            .minkowski_erosion(&k, tol())
            .unwrap(),
        &eroded.translate(t).unwrap(),
    );
}

#[test]
fn eroding_by_a_polygon_off_the_origin() {
    // [0, 1] x [0, 10] eroded by [5, 5.5] x [0, 1]: x + K lies inside
    // for x in [-5, -4.5] x [0, 9], away from the region itself. Before
    // 0.3.10 the erosion was also cut to the region, and came out empty.
    let strip = single(&ring(&[(0.0, 0.0), (1.0, 0.0), (1.0, 10.0), (0.0, 10.0)]));
    let k = ring(&[(5.0, 0.0), (5.5, 0.0), (5.5, 1.0), (5.0, 1.0)]);
    let eroded = strip.minkowski_erosion(&k, tol()).unwrap();
    assert_eq!(
        vertices(&eroded),
        vec![(-5.0, 0.0), (-5.0, 9.0), (-4.5, 0.0), (-4.5, 9.0)]
    );
}

/// FNV-1a over the bits of every vertex.
fn digest(regions: &[Region]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    for region in regions {
        for p in region
            .boundary_rings()
            .iter()
            .flat_map(|r| r.points.clone())
        {
            for b in
                p.x.to_bits()
                    .to_le_bytes()
                    .into_iter()
                    .chain(p.y.to_bits().to_le_bytes())
            {
                h = (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
            }
        }
        h = (h ^ 0xff).wrapping_mul(0x0100_0000_01b3);
    }
    h
}

#[test]
fn the_convex_path_is_unchanged_bit_for_bit() {
    // A digest of results as axiolid-overlay 0.3.9 gave them, before
    // non-convex polygons were accepted: convex polygons holding the
    // origin, and the disc morphology built on them.
    let r = u_with_hole();
    let mut out = Vec::new();
    for angle in [0.0, 0.3, 1.1] {
        let k = Ring {
            points: rectangle(0.8, 0.3, angle),
        };
        out.push(r.minkowski_sum(&k, tol()).unwrap());
        out.push(r.minkowski_erosion(&k, tol()).unwrap());
    }
    let off = ring(&[(0.1, 0.1), (0.9, 0.2), (0.3, 0.7)]);
    out.push(r.minkowski_sum(&off, tol()).unwrap());
    for radius in [0.2, 0.45] {
        out.push(r.dilate_inner(radius, tol()).unwrap());
        out.push(r.dilate_outer(radius, tol()).unwrap());
        out.push(r.erode_inner(radius, tol()).unwrap());
        out.push(r.erode_outer(radius, tol()).unwrap());
    }
    let about = ring(&[(-0.1, -0.1), (0.9, 0.2), (0.3, 0.7)]);
    out.push(r.minkowski_erosion(&about, tol()).unwrap());
    assert_eq!(digest(&out), 13_114_369_021_911_355_074);
}

/// The room of #323: 4.5 m by 5 m, its two long walls carrying `teeth`
/// teeth of `depth` each.
fn toothed_room(teeth: u32, depth: f64, t: Tolerance) -> Region {
    let (w, h) = (4.5, 5.0);
    let n = 2 * teeth;
    let at = |k: u32| w * f64::from(k) / f64::from(n);
    let tooth = |k: u32| if k % 2 == 1 { depth } else { 0.0 };
    let mut points: Vec<Point2> = (0..=n).map(|k| Point2::new(at(k), tooth(k))).collect();
    points.extend((0..=n).map(|k| Point2::new(w - at(k), h - tooth(k))));
    Region::new(
        vec![Polygon {
            outer: Ring { points },
            holes: vec![],
        }],
        t,
    )
    .unwrap()
}

#[test]
fn a_toothed_room_erodes_as_before_and_within_the_bracket() {
    // Erosions of the room of #323, 102 corners, by a 0.75 m disc: the
    // digest is that of axiolid-overlay 0.3.15, before the edge hulls were
    // merged and trimmed, and the results bracket the exact erosion.
    let t = Tolerance::new(1e-9, 1e-9).unwrap();
    let room = toothed_room(25, 5e-4, t);
    let inner = room.erode_inner(0.75, t).unwrap();
    let outer = room.erode_outer(0.75, t).unwrap();
    assert_eq!(
        digest(&[inner.clone(), outer.clone()]),
        13_049_825_630_976_000_310
    );
    for p in samples(Point2::new(0.0, 0.0), Point2::new(4.5, 5.0), 4000) {
        if in_region(&inner, p) {
            assert!(in_exact_erosion(&room, p, 0.75), "erode_inner {p:?}");
        }
        if in_exact_erosion(&room, p, 0.75) {
            assert!(in_region(&outer, p), "erode_outer {p:?}");
        }
    }
    // With the corners exactly collinear the room is the plain rectangle.
    let flat = toothed_room(25, 0.0, t);
    let plain = Region::new(
        vec![Polygon {
            outer: ring(&[(0.0, 0.0), (4.5, 0.0), (4.5, 5.0), (0.0, 5.0)]),
            holes: vec![],
        }],
        t,
    )
    .unwrap();
    assert_eq!(
        flat.erode_inner(0.75, t).unwrap().polygons(),
        plain.erode_inner(0.75, t).unwrap().polygons()
    );
}

/// Footprints of #331, synthetic: three corners of a wall along a side of
/// the 64-gon the disc morphology works with, the middle one off the line
/// through the others by an ulp -- outwards in the first two (the second
/// along another side), inwards in the third. The chord across that corner
/// is proved to lie in the set, and the edge hulls it spans trim to
/// slivers of next to no area.
const PARALLEL_WALLS: [[(f64, f64); 5]; 3] = [
    [
        (1.000_147_203_022_991_2, 1.997_003_613_631_385),
        (1.0, 2.0),
        (0.999_901_864_651_339_1, 2.001_997_590_912_41),
        (-0.023_427_428_718_893_285, 2.452_327_644_684_508),
        (0.001_351_746_817_966_015_3, 1.947_935_939_300_970_5),
    ],
    [
        (0.998_212_902_086_515_5, 2.002_409_622_594_436_6),
        (1.0, 2.0),
        (1.001_191_398_608_989_8, 1.998_393_584_937_042_2),
        (2.102_248_582_335_269_2, 2.192_489_123_692_456),
        (1.801_420_433_565_373_6, 2.598_108_927_089_279),
    ],
    [
        (1.000_147_203_022_973_2, 1.997_003_613_631_384),
        (0.999_999_999_999_999_9, 2.0),
        (0.999_901_864_651_351_1, 2.001_997_590_912_411),
        (-0.023_427_428_716_179_297, 2.452_327_644_690_649),
        (0.001_351_746_817_653_598_5, 1.947_935_939_306_962_4),
    ],
];

#[test]
fn a_wall_along_a_side_of_the_disc_polygon_dilates_and_erodes_as_before() {
    // axiolid-overlay 0.3.16 refused 15 of these 36 results with
    // `ZeroArea` (#331): a sliver the chord left was taken as a term. The
    // digest is that of 0.3.15, before the edge hulls were merged and
    // trimmed.
    let t = Tolerance::new(1e-9, 1e-9).unwrap();
    let mut out = Vec::new();
    for footprint in PARALLEL_WALLS {
        let room = Region::new(
            vec![Polygon {
                outer: ring(&footprint),
                holes: vec![],
            }],
            t,
        )
        .unwrap();
        for radius in [0.0005, 0.001, 0.002] {
            out.push(room.dilate_inner(radius, t).unwrap());
            out.push(room.dilate_outer(radius, t).unwrap());
            out.push(room.erode_inner(radius, t).unwrap());
            out.push(room.erode_outer(radius, t).unwrap());
        }
    }
    assert_eq!(digest(&out), 1_896_521_490_611_984_927);
}

/// The ring of [`toothed_room`], `teeth` teeth of 0.5 mm per long wall.
fn toothed_ring(teeth: u32) -> Vec<Point2> {
    let t = Tolerance::new(1e-9, 1e-9).unwrap();
    toothed_room(teeth, 5e-4, t).polygons()[0]
        .outer
        .points
        .clone()
}

/// The disc morphology in the given mode: erode or dilate, inner or
/// outer.
fn morphology(
    r: &Region,
    erode: bool,
    outer: bool,
    radius: f64,
    mode: MorphologyMode,
) -> Result<Region, axiolid_overlay::OverlayError> {
    let t = Tolerance::new(1e-9, 1e-9).unwrap();
    match (erode, outer) {
        (true, true) => r.erode_outer_with(radius, t, mode),
        (true, false) => r.erode_inner_with(radius, t, mode),
        (false, true) => r.dilate_outer_with(radius, t, mode),
        (false, false) => r.dilate_inner_with(radius, t, mode),
    }
}

/// #330's shapes: the toothed room, and its ring as a hole in a room 1.5 m
/// larger all round.
fn rooms_and_holes(teeth: u32) -> Vec<(&'static str, Region)> {
    let t = Tolerance::new(1e-9, 1e-9).unwrap();
    let ring = toothed_ring(teeth);
    let around = vec![
        Point2::new(-1.5, -1.5),
        Point2::new(6.0, -1.5),
        Point2::new(6.0, 6.5),
        Point2::new(-1.5, 6.5),
    ];
    let hole = Region::new(
        vec![Polygon {
            outer: Ring { points: around },
            holes: vec![Ring {
                points: ring.iter().rev().copied().collect(),
            }],
        }],
        t,
    )
    .unwrap();
    vec![("room", toothed_room(teeth, 5e-4, t)), ("hole", hole)]
}

#[test]
fn the_exact_mode_is_the_default_bit_for_bit() {
    // The modes' entry points in `MorphologyMode::Exact` give what the
    // plain ones do, bit for bit, the toothed room's pinned digest too.
    let t = Tolerance::new(1e-9, 1e-9).unwrap();
    let room = toothed_room(25, 5e-4, t);
    let exact = MorphologyMode::default();
    assert_eq!(exact, MorphologyMode::Exact);
    let inner = room.erode_inner_with(0.75, t, exact).unwrap();
    let outer = room.erode_outer_with(0.75, t, exact).unwrap();
    assert_eq!(digest(&[inner, outer]), 13_049_825_630_976_000_310);
    for r in [room, u_with_hole()] {
        for erode in [false, true] {
            for side in [false, true] {
                let a = morphology(&r, erode, side, 0.3, exact).unwrap();
                let plain = match (erode, side) {
                    (true, true) => r.erode_outer(0.3, t),
                    (true, false) => r.erode_inner(0.3, t),
                    (false, true) => r.dilate_outer(0.3, t),
                    (false, false) => r.dilate_inner(0.3, t),
                }
                .unwrap();
                assert_eq!(a, plain);
                assert_eq!(a.excess(), None);
            }
        }
    }
}

#[test]
fn the_fast_mode_lies_on_the_certified_side_within_its_deviation() {
    // #330's rooms and holes, 402 corners, by a 0.4 m disc in the fast
    // mode: an inner result lies within the exact disc morphology and holds
    // every point the exact one holds by the deviation's margin, an outer
    // one the other way round; the deviation carries the excess. Most
    // samples lie in bands about the toothed walls' offsets, where the
    // filled notches change the result.
    let radius = 0.4;
    let budget = 1e-3;
    let slack = 1e-7;
    let mut points = samples(Point2::new(-1.6, -1.6), Point2::new(6.1, 6.6), 2000);
    for centre in [-radius, radius, 5.0 - radius, 5.0 + radius] {
        for half in [1e-3, 3e-4] {
            points.extend(samples(
                Point2::new(0.3, centre - half),
                Point2::new(4.2, centre + half),
                1000,
            ));
        }
    }
    for (name, r) in rooms_and_holes(100) {
        for erode in [false, true] {
            for outer in [false, true] {
                let what = format!("{name}, erode {erode}, outer {outer}");
                let exact = morphology(&r, erode, outer, radius, MorphologyMode::Exact).unwrap();
                let fast =
                    morphology(&r, erode, outer, radius, MorphologyMode::fast(budget)).unwrap();
                let (bound, exact_bound) = (fast.bound().unwrap(), exact.bound().unwrap());
                assert_eq!(bound.side, exact_bound.side, "{what}");
                let excess = fast.excess().expect("a fast result's excess");
                // About the square of the teeth's spacing over 8 t, t about
                // half the radius: 0.0225^2 / 1.6.
                assert!(excess > 3e-4 && excess <= budget, "{what}: {excess}");
                assert!(
                    bound.deviation >= exact_bound.deviation + 0.99 * excess
                        && bound.deviation <= exact_bound.deviation + excess + 1e-12,
                    "{what}: {} against {}",
                    bound.deviation,
                    exact_bound.deviation
                );
                let d = bound.deviation + slack;
                let (mut inside, mut checked) = (0, 0);
                for &p in &points {
                    let held = in_region(&fast, p);
                    inside += usize::from(held);
                    let (sure, near) = if erode {
                        let rule = |s: f64| in_exact_erosion(&r, p, s);
                        if outer {
                            (rule(radius), rule(radius - d))
                        } else {
                            (rule(radius + d), rule(radius))
                        }
                    } else {
                        let rule = |s: f64| in_exact_dilation(&r, p, s);
                        if outer {
                            (rule(radius), rule(radius + d))
                        } else {
                            (rule(radius - d), rule(radius))
                        }
                    };
                    // `sure`: the result must hold it; outside `near` it
                    // must not.
                    assert!(!sure || held, "{what}: {p:?} left out");
                    assert!(!held || near, "{what}: {p:?} taken");
                    checked += usize::from(sure != near);
                }
                assert!(inside > 100 && checked > 100, "{what}: {inside}, {checked}");
            }
        }
    }
}

#[test]
fn the_fast_mode_without_a_notch_to_fill_is_the_exact_one() {
    // With a budget below every notch's excess, or on a plain rectangle,
    // no notch is filled: the exact result bit for bit, its excess zero.
    let t = Tolerance::new(1e-9, 1e-9).unwrap();
    let plain = region(vec![Polygon {
        outer: ring(&[(0.0, 0.0), (4.5, 0.0), (4.5, 5.0), (0.0, 5.0)]),
        holes: vec![],
    }]);
    for (r, budget) in [
        (toothed_room(100, 5e-4, t), 1e-4),
        (toothed_room(100, 5e-4, t), 0.0),
        (plain, 1e-3),
    ] {
        for erode in [false, true] {
            for outer in [false, true] {
                let exact = morphology(&r, erode, outer, 0.4, MorphologyMode::Exact).unwrap();
                let fast = morphology(&r, erode, outer, 0.4, MorphologyMode::fast(budget)).unwrap();
                assert_eq!(fast.excess(), Some(0.0));
                assert_eq!(fast.polygons(), exact.polygons());
                assert_eq!(fast.bound(), exact.bound());
            }
        }
    }
}

#[test]
fn a_fast_budget_must_be_finite_and_nonnegative() {
    let r = u_with_hole();
    for budget in [-1e-3, f64::NAN, f64::INFINITY] {
        for erode in [false, true] {
            for outer in [false, true] {
                assert_eq!(
                    morphology(&r, erode, outer, 0.3, MorphologyMode::fast(budget)),
                    Err(axiolid_overlay::OverlayError::InvalidOffsetDistance)
                );
            }
        }
    }
}

#[test]
fn a_hole_its_notches_would_close_keeps_its_ring() {
    // A rhombus hole 0.2 mm high: the chords across it from either side
    // would leave a ring of two corners. The ring keeps its notches, and
    // the fast dilation is the exact one.
    let h = 1e-4;
    let r = region(vec![Polygon {
        outer: ring(&[(-1.0, -1.0), (2.0, -1.0), (2.0, 1.0), (-1.0, 1.0)]),
        holes: vec![ring(&[(0.0, 0.0), (0.5, h), (1.0, 0.0), (0.5, -h)])],
    }]);
    for outer in [false, true] {
        let exact = morphology(&r, false, outer, 0.3, MorphologyMode::Exact).unwrap();
        let fast = morphology(&r, false, outer, 0.3, MorphologyMode::fast(1e-3)).unwrap();
        assert_eq!(fast.excess(), Some(0.0));
        assert_eq!(fast.polygons(), exact.polygons());
    }
}

/// #340's shape: the room of #323 with needles `depth` deep on its long
/// walls, and a square column of 0.4 m in it.
fn needle_room_with_column(teeth: u32, depth: f64) -> Region {
    let t = Tolerance::new(1e-9, 1e-9).unwrap();
    let room = toothed_room(teeth, depth, t);
    let outer = room.polygons()[0].outer.clone();
    Region::new(
        vec![Polygon {
            outer,
            holes: vec![ring(&[(2.0, 2.3), (2.0, 2.7), (2.4, 2.7), (2.4, 2.3)])],
        }],
        t,
    )
    .unwrap()
}

#[test]
fn the_fast_mode_fills_the_notches_between_needles() {
    // Needles 0.05 m deep, 500 corners (the exact route takes 5 s at 2,002
    // in a release build, and this test runs in debug), by a 0.4 m disc (`t` 0.2 m): deeper than `t / 16`, which
    // #330's proposals did not reach. The fast mode fills them (an excess
    // within the budget, well under the depth) and lies on the certified
    // side within its deviation of the exact result, sampled in bands about
    // the walls' offsets, outward and inward, at the tips and the valleys.
    let (radius, budget, slack, depth) = (0.4, 1e-3, 1e-7, 0.05);
    let r = needle_room_with_column(124, depth);
    let mut points = samples(Point2::new(-0.5, -0.5), Point2::new(5.0, 5.5), 1500);
    let broad = points.len();
    for centre in [
        radius,
        5.0 - radius,
        -radius,
        5.0 + radius,
        depth + radius,
        5.0 - depth - radius,
    ] {
        points.extend(samples(
            Point2::new(0.3, centre - 1e-2),
            Point2::new(4.2, centre + 1e-2),
            1500,
        ));
        points.extend(samples(
            Point2::new(0.3, centre - 0.06),
            Point2::new(4.2, centre + 0.06),
            1500,
        ));
    }
    for erode in [false, true] {
        for outer in [false, true] {
            let what = format!("erode {erode}, outer {outer}");
            let exact = morphology(&r, erode, outer, radius, MorphologyMode::Exact).unwrap();
            let fast = morphology(&r, erode, outer, radius, MorphologyMode::fast(budget)).unwrap();
            let (bound, exact_bound) = (fast.bound().unwrap(), exact.bound().unwrap());
            assert_eq!(bound.side, exact_bound.side, "{what}");
            let excess = fast.excess().expect("a fast result's excess");
            assert!(excess > 0.0 && excess <= budget, "{what}: {excess}");
            assert!(
                bound.deviation <= exact_bound.deviation + excess + 1e-12,
                "{what}: {} against {}",
                bound.deviation,
                exact_bound.deviation
            );
            let d = bound.deviation + slack;
            let mut checked = 0;
            for (i, &p) in points.iter().enumerate() {
                let held = in_region(&fast, p);
                let (sure, near) = if erode {
                    let rule = |s: f64| in_exact_erosion(&r, p, s);
                    if outer {
                        (rule(radius), rule(radius - d))
                    } else {
                        (rule(radius + d), rule(radius))
                    }
                } else {
                    let rule = |s: f64| in_exact_dilation(&r, p, s);
                    if outer {
                        (rule(radius), rule(radius + d))
                    } else {
                        (rule(radius - d), rule(radius))
                    }
                };
                assert!(!sure || held, "{what}: {p:?} left out");
                assert!(!held || near, "{what}: {p:?} taken");
                // A point of the bands that both rules decide, not one in
                // their gap.
                checked += usize::from(i >= broad && (sure || !near));
            }
            assert!(checked > 100, "{what}: {checked} points checked");
            // The notches are filled: far fewer corners than the needles.
            let corners: usize = fast.polygons().iter().map(|p| p.outer.points.len()).sum();
            assert!(corners < 100, "{what}: {corners} corners");
        }
    }
}

/// #345's floor: a square of 3 m with `corners` corners, its bottom and
/// top sides carrying teeth 0.5 mm deep.
fn toothed_floor(corners: u32) -> Region {
    let n = corners / 2 - 1;
    let at = |k: u32| 3.0 * f64::from(k) / f64::from(n);
    let tooth = |k: u32| if k % 2 == 1 { 5e-4 } else { 0.0 };
    let mut points: Vec<Point2> = (0..=n).map(|k| Point2::new(at(k), tooth(k))).collect();
    points.extend((0..=n).map(|k| Point2::new(3.0 - at(k), 3.0 - tooth(k))));
    let t = Tolerance::new(1e-9, 1e-9).unwrap();
    Region::new(
        vec![Polygon {
            outer: Ring { points },
            holes: vec![],
        }],
        t,
    )
    .unwrap()
}

#[test]
fn the_fast_mode_on_a_floor_of_sub_budget_teeth_keeps_its_side() {
    // #345: 10,000 and 10,002 corners (the two parities of the teeth, one
    // tooth per 0.6 mm) by a disc of 1.4 m, 0.1 m short of closing the
    // floor. The fast mode fills each wall's teeth (an excess within the
    // budget, the result a few corners) and lies on the certified side
    // within its deviation of the true morphology, sampled in bands about
    // the offsets of the walls, about the result's own edges (2 mm either
    // way), and over the whole plane.
    let (radius, budget, slack) = (1.4, 1e-3, 1e-7);
    let mut bands = Vec::new();
    for centre in [-radius, radius, 3.0 - radius, 3.0 + radius] {
        bands.extend(samples(
            Point2::new(-1.6, centre - 1e-2),
            Point2::new(4.6, centre + 1e-2),
            600,
        ));
        bands.extend(samples(
            Point2::new(centre - 1e-2, -1.6),
            Point2::new(centre + 1e-2, 4.6),
            600,
        ));
    }
    let broad = samples(Point2::new(-1.6, -1.6), Point2::new(4.6, 4.6), 600);
    for corners in [10_000, 10_002] {
        let r = toothed_floor(corners);
        for (erode, outer) in [(true, false), (true, true), (false, false), (false, true)] {
            let what = format!("{corners} corners, erode {erode}, outer {outer}");
            let fast = morphology(&r, erode, outer, radius, MorphologyMode::fast(budget)).unwrap();
            let bound = fast.bound().unwrap();
            let excess = fast.excess().expect("a fast result's excess");
            assert!(excess > 0.0 && excess <= budget, "{what}: {excess}");
            assert_eq!(
                bound.side,
                if outer {
                    BoundSide::Outer
                } else {
                    BoundSide::Inner
                },
                "{what}"
            );
            let corners_out: usize = fast
                .polygons()
                .iter()
                .flat_map(|p| std::iter::once(&p.outer).chain(&p.holes))
                .map(|ring| ring.points.len())
                .sum();
            assert!(corners_out < 100, "{what}: {corners_out} corners");
            // Bands about the result's own edges, 2 mm either way, so that
            // a sub-millimetre error of its side shows.
            let (mut lo, mut hi) = (
                Point2::new(f64::MAX, f64::MAX),
                Point2::new(f64::MIN, f64::MIN),
            );
            for p in fast.polygons().iter().flat_map(|q| &q.outer.points) {
                lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
                hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
            }
            let mut own = Vec::new();
            for y in [lo.y, hi.y] {
                own.extend(samples(
                    Point2::new(lo.x, y - 2e-3),
                    Point2::new(hi.x, y + 2e-3),
                    300,
                ));
            }
            for x in [lo.x, hi.x] {
                own.extend(samples(
                    Point2::new(x - 2e-3, lo.y),
                    Point2::new(x + 2e-3, hi.y),
                    300,
                ));
            }
            let d = bound.deviation + slack;
            let mut checked = 0;
            for &p in own.iter().chain(&bands).chain(&broad) {
                let held = in_region(&fast, p);
                let (sure, near) = if erode {
                    let rule = |s: f64| in_exact_erosion(&r, p, s);
                    if outer {
                        (rule(radius), rule(radius - d))
                    } else {
                        (rule(radius + d), rule(radius))
                    }
                } else {
                    let rule = |s: f64| in_exact_dilation(&r, p, s);
                    if outer {
                        (rule(radius), rule(radius + d))
                    } else {
                        (rule(radius - d), rule(radius))
                    }
                };
                assert!(!sure || held, "{what}: {p:?} left out");
                assert!(!held || near, "{what}: {p:?} taken");
                checked += usize::from(sure || !near);
            }
            assert!(checked > 100, "{what}: {checked} points checked");
        }
    }
}

/// The pointwise side check of the fast mode against the definition: an
/// inner result within the exact morphology and holding what lies the
/// deviation inside it, an outer one the other way round. Returns how many
/// points both rules decide.
fn check_fast_side(
    r: &Region,
    fast: &Region,
    erode: bool,
    outer: bool,
    radius: f64,
    points: &[Point2],
    what: &str,
) -> usize {
    let d = fast.bound().unwrap().deviation + 1e-7;
    let mut checked = 0;
    for &p in points {
        let held = in_region(fast, p);
        let (sure, near) = if erode {
            let rule = |s: f64| in_exact_erosion(r, p, s);
            if outer {
                (rule(radius), rule(radius - d))
            } else {
                (rule(radius + d), rule(radius))
            }
        } else {
            let rule = |s: f64| in_exact_dilation(r, p, s);
            if outer {
                (rule(radius), rule(radius + d))
            } else {
                (rule(radius - d), rule(radius))
            }
        };
        assert!(!sure || held, "{what}: {p:?} left out");
        assert!(!held || near, "{what}: {p:?} taken");
        checked += usize::from(sure != near);
    }
    checked
}

#[test]
fn the_fast_mode_fills_needles_deeper_than_the_disc() {
    // #428: #340's room with needles 0.25 and 0.5 m deep, deeper than `t`
    // (0.2 m for a 0.4 m disc), tips 36 mm apart. Each wall is one chord
    // along its valleys; the excess is one needle's slab bound,
    // sqrt(t^2 + g^2 / 4) - t for g = 4.5 / 124 m, within the 1 mm budget.
    let (radius, budget) = (0.4, 1e-3);
    let t = 0.2_f64;
    let g = 4.5 / 124.0;
    let slab = 0.25 * g * g / ((t * t + 0.25 * g * g).sqrt() + t);
    for depth in [0.25, 0.5] {
        let r = needle_room_with_column(124, depth);
        let mut points = samples(Point2::new(-0.5, -0.5), Point2::new(5.0, 5.5), 1500);
        for centre in [
            radius,
            5.0 - radius,
            -radius,
            5.0 + radius,
            depth + radius,
            5.0 - depth - radius,
        ] {
            points.extend(samples(
                Point2::new(0.3, centre - 1e-2),
                Point2::new(4.2, centre + 1e-2),
                1500,
            ));
            points.extend(samples(
                Point2::new(0.3, centre - 2e-3),
                Point2::new(4.2, centre + 2e-3),
                1500,
            ));
        }
        for erode in [false, true] {
            for outer in [false, true] {
                let what = format!("depth {depth}, erode {erode}, outer {outer}");
                let exact = morphology(&r, erode, outer, radius, MorphologyMode::Exact).unwrap();
                let fast =
                    morphology(&r, erode, outer, radius, MorphologyMode::fast(budget)).unwrap();
                let (bound, exact_bound) = (fast.bound().unwrap(), exact.bound().unwrap());
                assert_eq!(bound.side, exact_bound.side, "{what}");
                let excess = fast.excess().expect("a fast result's excess");
                assert!(
                    excess >= slab && excess <= slab * (1.0 + 1e-6),
                    "{what}: {excess} {slab}"
                );
                assert!(
                    bound.deviation <= exact_bound.deviation + excess + 1e-12,
                    "{what}"
                );
                let checked = check_fast_side(&r, &fast, erode, outer, radius, &points, &what);
                assert!(checked > 100, "{what}: {checked}");
                let corners: usize = fast
                    .boundary_rings()
                    .iter()
                    .map(|ring| ring.points.len())
                    .sum();
                let exact_corners: usize = exact
                    .boundary_rings()
                    .iter()
                    .map(|ring| ring.points.len())
                    .sum();
                assert!(
                    corners < 100 && exact_corners > 400,
                    "{what}: {corners} against {exact_corners}"
                );
            }
        }
    }
}

#[test]
fn a_needle_wall_of_mixed_mouths_states_its_widest_needle() {
    // #428: needles 0.5 m deep whose mouths are 0.2 mm and 120 mm in turn,
    // by a 0.4 m disc with a 1 cm budget: the wall is one chord, and its
    // excess is the wide needles' slab bound (8.8 mm for `t` 0.2 m), not
    // the narrow ones'. Below a wide needle's mouth the filled sum reaches
    // about 4.5 mm farther than the room's.
    let (radius, budget) = (0.4, 1e-2);
    let mut points = vec![Point2::new(0.0, 0.0)];
    let mut x = 0.0;
    for k in 0..17 {
        let mouth = if k % 2 == 0 { 2e-4 } else { 0.12 };
        points.push(Point2::new(x + 0.5 * mouth, 0.5));
        x += mouth;
        points.push(Point2::new(x, 0.0));
    }
    points.extend([Point2::new(x, 1.5), Point2::new(0.0, 1.5)]);
    let r = Region::new(
        vec![Polygon {
            outer: Ring { points },
            holes: vec![],
        }],
        tol(),
    )
    .unwrap();
    let mut probe = samples(Point2::new(-0.6, -0.6), Point2::new(x + 0.6, 2.1), 1500);
    for centre in [-radius, 0.5 + radius, 0.5 - radius] {
        probe.extend(samples(
            Point2::new(0.0, centre - 6e-3),
            Point2::new(x, centre + 6e-3),
            4000,
        ));
    }
    let t = 0.5 * radius;
    let wide = 0.25 * 0.12 * 0.12 / ((t * t + 0.25 * 0.12 * 0.12_f64).sqrt() + t);
    for erode in [false, true] {
        for outer in [false, true] {
            let what = format!("erode {erode}, outer {outer}");
            let fast = morphology(&r, erode, outer, radius, MorphologyMode::fast(budget)).unwrap();
            let excess = fast.excess().unwrap();
            assert!(excess <= budget, "{what}: {excess}");
            if !erode {
                assert!(excess >= wide, "{what}: {excess} {wide}");
            }
            let checked = check_fast_side(&r, &fast, erode, outer, radius, &probe, &what);
            assert!(checked > 100, "{what}: {checked}");
        }
    }
}

/// #428, in the style of #345's fuzz family: seeded rooms and holes whose
/// walls carry needles of random depth and spacing, many deeper than `t`,
/// by random discs, budgets and operations. Every fast result lies on its
/// side within its deviation, sampled over the plane and about its own
/// edges, and the needles are filled.
#[test]
fn the_fast_mode_on_seeded_needle_walls_keeps_its_side() {
    assert!(seeded_needle_walls(false) <= CORNERS_428);
}

/// The same walls turned by any angle and written to a micrometre, so that their
/// valleys lie on a line only up to that (#483).
#[test]
fn the_fast_mode_on_seeded_needle_walls_turned_and_rounded_keeps_its_side() {
    let corners = seeded_needle_walls(true);
    assert!(corners <= CORNERS_483, "{corners} corners");
}

/// The corners of all the results.
fn seeded_needle_walls(turned: bool) -> usize {
    let mut state = 0x0428_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let (mut cases, mut corners) = (0, 0);
    for seed in 0..CASES_428 {
        let (w, h) = (0.2 + 1.3 * next(), 1.0 + 2.0 * next());
        let teeth = 20 + (next() * 100.0) as usize;
        let deepest = [0.05_f64, 0.3, 0.8][(next() * 3.0) as usize].min(0.45 * h);
        let both = next() < 0.5;
        let step = w / (2 * teeth) as f64;
        let mut xs: Vec<f64> = (0..=2 * teeth).map(|k| step * k as f64).collect();
        for x in &mut xs[1..2 * teeth] {
            *x += (next() - 0.5) * 0.4 * step;
        }
        let mut wall: Vec<Point2> = (0..=2 * teeth)
            .map(|k| {
                Point2::new(
                    xs[k],
                    if k % 2 == 1 {
                        deepest * (0.3 + 0.7 * next())
                    } else {
                        0.0
                    },
                )
            })
            .collect();
        if both {
            let top: Vec<Point2> = (0..=2 * teeth)
                .map(|k| {
                    Point2::new(
                        w - xs[k],
                        if k % 2 == 1 {
                            h - deepest * (0.3 + 0.7 * next())
                        } else {
                            h
                        },
                    )
                })
                .collect();
            wall.extend(top);
        } else {
            wall.extend([Point2::new(w, h), Point2::new(0.0, h)]);
        }
        let polygon = if next() < 0.4 {
            Polygon {
                outer: ring(&[
                    (-1.5, -1.5),
                    (w + 1.5, -1.5),
                    (w + 1.5, h + 1.5),
                    (-1.5, h + 1.5),
                ]),
                holes: vec![Ring {
                    points: wall.iter().rev().copied().collect(),
                }],
            }
        } else {
            Polygon {
                outer: Ring { points: wall },
                holes: vec![],
            }
        };
        let radius = 0.15 + next();
        let budget = [1e-4, 1e-3, 1e-2][(next() * 3.0) as usize];
        let (erode, outer) = (next() < 0.5, next() < 0.5);
        let (s, c) = if turned {
            (1.0 + 6.0 * f64::from(seed as u32)).sin_cos()
        } else {
            (0.0, 1.0)
        };
        let place = |p: Point2| Point2::new(p.x * c - p.y * s, p.x * s + p.y * c);
        let written = |r: &Ring| Ring {
            points: r
                .points
                .iter()
                .map(|&p| (place(p) * 1e6).round() / 1e6)
                .collect(),
        };
        let polygon = if turned {
            Polygon {
                outer: written(&polygon.outer),
                holes: polygon.holes.iter().map(written).collect(),
            }
        } else {
            polygon
        };
        let Ok(r) = Region::new(vec![polygon], tol()) else {
            continue;
        };
        let what =
            format!("seed {seed}, erode {erode}, outer {outer}, radius {radius}, budget {budget}");
        let fast = morphology(&r, erode, outer, radius, MorphologyMode::fast(budget)).unwrap();
        let mut points = samples(
            Point2::new(-2.0, -2.0),
            Point2::new(w + 2.0, h + 2.0),
            POINTS_428,
        );
        points.iter_mut().for_each(|p| *p = place(*p));
        for edges in fast.boundary_rings() {
            let n = edges.points.len();
            for i in 0..n {
                let (a, b) = (edges.points[i], edges.points[(i + 1) % n]);
                let normal = (b - a).perp().normalize_or_zero();
                for k in 0..6 {
                    let q = a + (b - a) * ((k as f64 + 0.5) / 6.0);
                    for d in [-3e-3, -3e-4, 3e-4, 3e-3] {
                        points.push(q + normal * d);
                    }
                }
            }
        }
        check_fast_side(&r, &fast, erode, outer, radius, &points, &what);
        cases += 1;
        corners += fast
            .boundary_rings()
            .iter()
            .map(|r| r.points.len())
            .sum::<usize>();
    }
    assert!(cases > CASES_428 * 9 / 10, "{cases} valid cases");
    println!("{cases} cases, {corners} corners, turned {turned}");
    corners
}

const CASES_428: usize = 60;
const POINTS_428: usize = 800;
const CORNERS_428: usize = 3_000;
const CORNERS_483: usize = 3_000;
