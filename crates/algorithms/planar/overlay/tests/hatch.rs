//! Hatching (#139): the strokes of a line family inside a region.
//!
//! The oracle asks each point of a line whether it is in the region by the angle the boundary
//! sweeps round it, arcs included, which knows no line and pairs nothing: a point is under a
//! stroke exactly where it is inside.

use core::f64::consts::{FRAC_PI_4, TAU};

use axiolid_core::{Point2, Scalar, Tolerance, Vec2};
use axiolid_overlay::{
    hatch, hatch_region, ArcPolygon, ArcRing, ArcVertex, HatchError, HatchFamily, HatchStroke,
    Polygon, Region, Ring,
};

const LIMIT: usize = 100_000;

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

/// The turns an arc ring makes round a point, and how near it comes to it, by dense chords.
fn winding(ring: &ArcRing, at: Point2) -> (Scalar, Scalar) {
    let n = ring.vertices.len();
    let (mut angle, mut near) = (0.0, Scalar::INFINITY);
    for k in 0..n {
        let (a, b) = (ring.vertices[k], ring.vertices[(k + 1) % n]);
        let steps = if a.is_straight() { 1 } else { 256 };
        let point = |i: i32| {
            // Half the angle at the chord's end that the point sees: an arc's own parameter.
            let t = Scalar::from(i) / Scalar::from(steps);
            if a.is_straight() {
                return a.point.lerp(b.point, t);
            }
            let half = 2.0 * a.bulge.atan();
            let chord = b.point - a.point;
            // The chord from `a` over `t` of the sweep, turned from the whole chord.
            let long = (half * t).sin() / half.sin();
            a.point + Vec2::from_angle(-half * (1.0 - t)).rotate(chord) * long
        };
        for i in 0..steps {
            let (u, v) = (point(i) - at, point(i + 1) - at);
            angle += u.angle_to(v);
            let along = ((-u).dot(v - u) / (v - u).length_squared()).clamp(0.0, 1.0);
            near = near.min((u + (v - u) * along).length());
        }
    }
    (angle / TAU, near)
}

/// Whether a point is inside, `None` within `margin` of the boundary.
fn inside(polygons: &[ArcPolygon], at: Point2, margin: Scalar) -> Option<bool> {
    let mut odd = false;
    for ring in polygons
        .iter()
        .flat_map(|q| core::iter::once(&q.outer).chain(&q.holes))
    {
        let (turns, near) = winding(ring, at);
        if near < margin {
            return None;
        }
        odd ^= turns.round() as i64 % 2 != 0;
    }
    Some(odd)
}

/// Every stroke is on its line, they are in order, and they cover what is inside.
fn assert_hatched(
    polygons: &[ArcPolygon],
    family: &HatchFamily,
    rng: &mut Rng,
) -> Vec<HatchStroke> {
    let strokes = hatch(polygons, family, LIMIT).unwrap();
    let along = family.direction.normalize();
    let place =
        |line: i64, q: Point2| (q - family.origin - family.step * line as Scalar).dot(along);
    for s in &strokes {
        let off = |q: Point2| (q - family.origin - family.step * s.line as Scalar).perp_dot(along);
        assert!(
            off(s.start).abs() < 1e-9 && off(s.end).abs() < 1e-9,
            "{s:?}"
        );
        assert!(place(s.line, s.start) < place(s.line, s.end), "{s:?}");
    }
    for w in strokes.windows(2) {
        let ordered = w[0].line < w[1].line
            || (w[0].line == w[1].line
                && place(w[0].line, w[0].end) < place(w[1].line, w[1].start));
        assert!(ordered, "{w:?}");
    }
    let vertices = polygons.iter().flat_map(|q| &q.outer.vertices);
    let reach = |q: Point2| (q - family.origin).dot(along);
    let (low, high) = vertices.fold((Scalar::INFINITY, -Scalar::INFINITY), |(a, b), v| {
        (a.min(reach(v.point) - 3.0), b.max(reach(v.point) + 3.0))
    });
    let lines: Vec<i64> = strokes.iter().map(|s| s.line).collect();
    let (first, last) = (lines[0] - 1, lines[lines.len() - 1] + 1);
    let mut asked = [0; 2];
    for _ in 0..600 {
        let line = first + (rng.next() * (last - first + 1) as Scalar) as i64;
        let at = low + (high - low) * rng.next();
        let start = family.origin + family.step * line as Scalar;
        let point = start + along * (at - (start - family.origin).dot(along));
        let Some(want) = inside(polygons, point, 1e-3) else {
            continue;
        };
        let here = place(line, point);
        let under = strokes
            .iter()
            .any(|s| s.line == line && place(line, s.start) <= here && here <= place(line, s.end));
        assert_eq!(under, want, "{point} on line {line}");
        asked[usize::from(want)] += 1;
    }
    assert!(asked.iter().all(|&n| n > 40), "{asked:?}");
    strokes
}

/// A star of `n` corners about the origin with every other edge an arc, and an island in it.
fn star(n: usize, rng: &mut Rng) -> ArcPolygon {
    let ring = |radius: Scalar, wobble: Scalar, back: bool, rng: &mut Rng| {
        let mut vertices: Vec<ArcVertex> = (0..n)
            .map(|k| {
                let angle = TAU * k as Scalar / n as Scalar;
                let r = radius + wobble * rng.next();
                let bulge = if k % 2 == 0 {
                    0.5 * (rng.next() - 0.5)
                } else {
                    0.0
                };
                ArcVertex::bulged(
                    Vec2::from_angle(if back { -angle } else { angle }) * r,
                    bulge,
                )
            })
            .collect();
        if back {
            for v in &mut vertices {
                v.bulge = -v.bulge.abs() * 0.2;
            }
        }
        ArcRing::new(vertices)
    };
    ArcPolygon {
        outer: ring(4.0, 1.5, false, rng),
        holes: vec![ring(1.2, 0.4, true, rng)],
    }
}

#[test]
fn strokes_cover_what_is_inside() {
    let mut rng = Rng(0x0139);
    for n in [6, 8, 12, 14] {
        let polygon = star(n, &mut rng);
        for _ in 0..4 {
            let origin = p(rng.next(), rng.next());
            let direction = Vec2::from_angle(TAU * rng.next()) * (0.1 + 5.0 * rng.next());
            // A step with a part along the lines, to either side of them.
            let step = direction.perp().normalize() * (0.2 + 0.3 * rng.next()) + direction * 0.7;
            let step = if rng.next() < 0.5 { step } else { -step };
            let family = HatchFamily::new(origin, direction, step);
            assert_hatched(core::slice::from_ref(&polygon), &family, &mut rng);
        }
    }
}

/// A circle's strokes are its chords.
#[test]
fn a_circle_is_cut_to_its_chords() {
    let centre = p(3.0, -2.0);
    let circle = ArcPolygon {
        outer: ArcRing::circle(centre, 2.0),
        holes: vec![ArcRing::circle(centre, 0.5)],
    };
    for angle in [0.0, 0.3, FRAC_PI_4, 2.0] {
        // Lines 0.25 off the centre and every half beyond.
        let family =
            HatchFamily::at_angle(centre + Vec2::from_angle(angle).perp() * 0.25, angle, 0.5);
        let strokes = hatch(core::slice::from_ref(&circle), &family, LIMIT).unwrap();
        assert_eq!(strokes.len(), 8 + 2);
        let along = Vec2::from_angle(angle);
        for s in &strokes {
            let off = 0.25 + 0.5 * s.line as Scalar;
            let half = |r: Scalar| (r * r - off * off).max(0.0).sqrt();
            let want = half(2.0) - half(0.5) + if off.abs() > 0.5 { half(2.0) } else { 0.0 };
            assert!((s.start.distance(s.end) - want).abs() < 1e-12, "{s:?}");
            assert!((s.end - s.start).dot(along) > 0.0);
        }
    }
}

/// Lines through corners and along edges, on a grid where most of them are: each piece is there
/// once, and of two rooms that share a wall line a stroke along it is one's.
#[test]
fn a_line_through_corners_or_along_an_edge_is_paired_exactly() {
    let ring = |points: &[(i32, i32)]| Ring {
        points: points
            .iter()
            .map(|&(x, y)| p(Scalar::from(x), Scalar::from(y)))
            .collect(),
    };
    let region = |points: &[(i32, i32)]| {
        let outer = ring(points);
        Region::new(
            vec![Polygon {
                outer,
                holes: vec![],
            }],
            Tolerance::METRE,
        )
        .unwrap()
    };
    let family = HatchFamily::at_angle(Point2::ZERO, 0.0, 1.0);
    let on = |region: &Region, line: i64| -> Vec<(Scalar, Scalar)> {
        hatch_region(region, &family, LIMIT)
            .unwrap()
            .iter()
            .filter(|s| s.line == line)
            .map(|s| (s.start.x, s.end.x))
            .collect()
    };
    // A diamond: the widest line runs through two corners, the others end on edges.
    let diamond = region(&[(0, -2), (2, 0), (0, 2), (-2, 0)]);
    assert_eq!(on(&diamond, 0), [(-2.0, 2.0)]);
    assert_eq!(on(&diamond, 1), [(-1.0, 1.0)]);
    // A hair before the lowest corner a line misses, and before the highest it meets the two
    // sides in one point.
    assert_eq!(on(&diamond, -2), []);
    assert_eq!(on(&diamond, 2), []);
    // A comb: line 2 runs along its teeth's shoulders and the notch's floor, and is the back's
    // below them; line 3 along the teeth's tips.
    let comb = region(&[
        (0, 0),
        (6, 0),
        (6, 3),
        (4, 3),
        (4, 2),
        (2, 2),
        (2, 3),
        (0, 3),
    ]);
    assert_eq!(on(&comb, 0), []);
    assert_eq!(on(&comb, 1), [(0.0, 6.0)]);
    assert_eq!(on(&comb, 2), [(0.0, 6.0)]);
    assert_eq!(on(&comb, 3), [(0.0, 2.0), (4.0, 6.0)]);
    // The rooms below and above the line y = 2: it is the lower one's.
    let below = region(&[(0, 0), (5, 0), (5, 2), (0, 2)]);
    let above = region(&[(0, 2), (5, 2), (5, 4), (0, 4)]);
    assert_eq!((on(&below, 2), on(&above, 2)), (vec![(0.0, 5.0)], vec![]));
    // And the upper one's of lines that step down.
    let down = HatchFamily::at_angle(Point2::ZERO, 0.0, -1.0);
    let strokes = |region: &Region| hatch_region(region, &down, LIMIT).unwrap();
    assert!(strokes(&below).iter().all(|s| s.line != -2));
    assert!(strokes(&above).iter().any(|s| s.line == -2));
    // Side by side as one hatching, a stroke runs on across the shared wall line.
    let polygon = |x: Scalar| ArcPolygon {
        outer: ArcRing::from_points(&[p(x, 0.0), p(x + 1.7, 0.0), p(x + 1.7, 3.0), p(x, 3.0)]),
        holes: vec![],
    };
    let family = HatchFamily::at_angle(p(0.1, 0.2), 0.7, 0.31);
    let both = hatch(&[polygon(0.0), polygon(1.7)], &family, LIMIT).unwrap();
    let mut lines: Vec<i64> = both.iter().map(|s| s.line).collect();
    lines.dedup();
    assert_eq!(lines.len(), both.len());
}

/// A corner exactly on a line is on it though `f64` puts it a rounding off: a rectangle has the
/// line along its far side and not the one along its near side, whatever numbers they are.
#[test]
fn a_corner_on_a_line_is_told_exactly() {
    const FINE: Scalar = (1_u64 << 40) as Scalar;
    let mut rng = Rng(0x0139_E4AC);
    let mut rounded = 0;
    for _ in 0..200 {
        // On a grid fine enough that products do not fit `f64` and coarse enough that the
        // corners do.
        let mut grid = |span: Scalar| (rng.next() * span * FINE).round() / FINE;
        let origin = p(grid(9.0), grid(9.0));
        let direction = Vec2::new(1.0 + grid(3.0), grid(3.0));
        let step = Vec2::new(-grid(2.0), 1.0 + grid(2.0));
        let (first, last) = (3.0 + grid(4.0).floor(), 9.0 + grid(4.0).floor());
        let corner = |line: Scalar, along: Scalar| origin + step * line + direction * along;
        let points = [
            corner(first, 0.0),
            corner(first, 4.0),
            corner(last, 4.0),
            corner(last, 0.0),
        ];
        let turn = direction.perp_dot(step);
        let reach = |q: Point2| direction.perp_dot(q - origin) / turn;
        rounded += usize::from(
            points
                .iter()
                .any(|&q| reach(q) != first && reach(q) != last),
        );
        let polygon = ArcPolygon {
            outer: ArcRing::from_points(&points),
            holes: vec![],
        };
        let strokes = hatch(
            &[polygon],
            &HatchFamily::new(origin, direction, step),
            LIMIT,
        )
        .unwrap();
        let lines: Vec<i64> = strokes.iter().map(|s| s.line).collect();
        let want: Vec<i64> = (first as i64 + 1..=last as i64).collect();
        assert_eq!(lines, want);
    }
    assert!(rounded > 50, "{rounded}");
}

/// Corners a rounding off the lines, at a site's coordinates: every line still pairs.
#[test]
fn a_rotated_grid_far_out_loses_no_stroke() {
    let site = p(450_012.0, 5_599_993.0);
    for angle in [0.1, 0.7, 1.3] {
        let (x, y) = (Vec2::from_angle(angle), Vec2::from_angle(angle).perp());
        // A staircase whose treads lie on the lines but for rounding.
        let mut corners = vec![(0.0, 0.0), (8.0, 0.0)];
        for k in 0..8 {
            let k = Scalar::from(k);
            corners.extend([(8.0 - k, k + 1.0), (7.0 - k, k + 1.0)]);
        }
        let points: Vec<Point2> = corners.iter().map(|&(a, b)| site + x * a + y * b).collect();
        let polygon = ArcPolygon {
            outer: ArcRing::from_points(&points),
            holes: vec![],
        };
        let family = HatchFamily::new(site, x, y);
        let strokes = hatch(&[polygon], &family, LIMIT).unwrap();
        // Each line is in the step above its tread or the one below, by the rounding.
        for line in 1..7_i64 {
            let on: Vec<Scalar> = strokes
                .iter()
                .filter(|s| s.line == line)
                .map(|s| s.start.distance(s.end))
                .collect();
            let wide = 8.0 - line as Scalar;
            let total: Scalar = on.iter().sum();
            assert!(
                (wide - 1e-6..=wide + 1.0 + 1e-6).contains(&total),
                "{angle} {line}: {on:?}"
            );
        }
    }
}

#[test]
fn dashes_start_at_each_lines_own_point() {
    let square = ArcPolygon {
        outer: ArcRing::from_points(&[p(0.0, 0.0), p(10.0, 0.0), p(10.0, 2.0), p(0.0, 2.0)]),
        holes: vec![],
    };
    // Bricks: two long, half a one on with every row, a joint of a quarter.
    let family =
        HatchFamily::new(p(0.0, 0.5), Vec2::X, Vec2::new(1.0, 1.0)).with_dashes(vec![1.75, 0.25]);
    let strokes = hatch(core::slice::from_ref(&square), &family, LIMIT).unwrap();
    let row = |line: i64| -> Vec<(Scalar, Scalar)> {
        strokes
            .iter()
            .filter(|s| s.line == line)
            .map(|s| (s.start.x, s.end.x))
            .collect()
    };
    assert_eq!(
        row(0),
        [
            (0.0, 1.75),
            (2.0, 3.75),
            (4.0, 5.75),
            (6.0, 7.75),
            (8.0, 9.75)
        ]
    );
    assert_eq!(
        row(1),
        [
            (0.0, 0.75),
            (1.0, 2.75),
            (3.0, 4.75),
            (5.0, 6.75),
            (7.0, 8.75),
            (9.0, 10.0)
        ]
    );
    // Dash, dot.
    let family =
        HatchFamily::new(p(-3.0, 1.0), Vec2::X, Vec2::Y).with_dashes(vec![2.0, 1.0, 0.0, 1.0]);
    let strokes = hatch(&[square], &family, LIMIT).unwrap();
    let row: Vec<(Scalar, Scalar)> = strokes
        .iter()
        .filter(|s| s.line == 0)
        .map(|s| (s.start.x, s.end.x))
        .collect();
    assert_eq!(
        row,
        [
            (0.0, 0.0),
            (1.0, 3.0),
            (4.0, 4.0),
            (5.0, 7.0),
            (8.0, 8.0),
            (9.0, 10.0)
        ]
    );
}

/// Two rooms hatched apart match across their wall: the dashes are where one hatching of both
/// has them.
#[test]
fn a_pattern_does_not_depend_on_the_region() {
    let room = |a: Scalar, b: Scalar| ArcPolygon {
        outer: ArcRing::from_points(&[p(a, 0.0), p(b, 0.0), p(b, 4.0), p(a, 4.0)]),
        holes: vec![],
    };
    let family = HatchFamily::at_angle(p(0.3, 0.1), 0.4, 0.3).with_dashes(vec![0.5, 0.2]);
    let whole = hatch(&[room(0.0, 7.0)], &family, LIMIT).unwrap();
    let parts = [room(0.0, 3.0), room(3.0, 7.0)].map(|r| hatch(&[r], &family, LIMIT).unwrap());
    let length = |strokes: &[HatchStroke]| -> Scalar {
        strokes.iter().map(|s| s.start.distance(s.end)).sum()
    };
    assert!((length(&whole) - length(&parts[0]) - length(&parts[1])).abs() < 1e-9);
    // Those clear of the wall are the same strokes.
    let clear = |s: &&HatchStroke| (s.start.x - 3.0) * (s.end.x - 3.0) > 1e-9;
    let near = |a: &HatchStroke, b: &HatchStroke| {
        a.line == b.line && a.start.distance(b.start) + a.end.distance(b.end) < 1e-9
    };
    for s in whole.iter().filter(clear) {
        assert!(parts.iter().flatten().any(|t| near(s, t)), "{s:?}");
    }
}

#[test]
fn what_is_no_hatching_is_refused_by_name() {
    let square = || ArcPolygon {
        outer: ArcRing::from_points(&[p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)]),
        holes: vec![],
    };
    let ask = |family: &HatchFamily, limit| hatch(&[square()], family, limit).map(|s| s.len());
    let level = |spacing| HatchFamily::at_angle(p(0.0, 0.05), 0.0, spacing);
    assert_eq!(ask(&level(0.1), 10), Ok(10));
    assert_eq!(ask(&level(0.1), 9), Err(HatchError::TooMany { limit: 9 }));
    assert_eq!(
        ask(&level(1e-9), 1000),
        Err(HatchError::TooMany { limit: 1000 })
    );
    assert_eq!(ask(&level(1e-300), 1000), Err(HatchError::OutOfRange));
    // One line of five dashes.
    let five = level(2.0).with_dashes(vec![0.1, 0.1]);
    assert_eq!(ask(&five, 5), Ok(5));
    assert_eq!(ask(&five, 4), Err(HatchError::TooMany { limit: 4 }));
    let dashed = |dashes: &[Scalar]| level(0.1).with_dashes(dashes.to_vec());
    assert_eq!(
        ask(&dashed(&[1e-9, 1e-9]), 1000),
        Err(HatchError::TooMany { limit: 1000 })
    );
    for bad in [&[1.0][..], &[1.0, -0.1], &[0.0, 0.0]] {
        assert_eq!(ask(&dashed(bad), 10), Err(HatchError::InvalidDashes));
    }
    assert_eq!(
        ask(&dashed(&[Scalar::NAN, 1.0]), 10),
        Err(HatchError::NonFinite)
    );
    // No direction, no spacing, and a step along the lines, given and only to the last digit.
    let slant = Vec2::new(0.1, 0.3);
    for (direction, step) in [
        (Vec2::ZERO, Vec2::Y),
        (Vec2::X, Vec2::ZERO),
        (slant, slant * 2.0),
    ] {
        let family = HatchFamily::new(Point2::ZERO, direction, step);
        assert_eq!(ask(&family, 10), Err(HatchError::NoSpacing));
    }
    let mut broken = square();
    broken.outer.vertices[1].bulge = Scalar::INFINITY;
    assert_eq!(
        hatch(&[broken], &level(0.1), 10),
        Err(HatchError::NonFinite)
    );
    assert_eq!(hatch(&[], &level(0.1), 0), Ok(vec![]));
}
