//! Surfaces through curves (#124): lofts, Coons patches, Gordon surfaces and plates, each checked by
//! `axiolid_evaluate` against surfaces known.

use axiolid_contracts::GeomError;
use axiolid_core::{Frame3, Point2, Point3, Tolerance, Vec3};
use axiolid_curve::{BSplineCurve3, KnotSpec};
use axiolid_evaluate::curve::bspline_jet3;
use axiolid_evaluate::surface::bspline_jet;
use axiolid_numeric::{Lu, Matrix};
use axiolid_nurbs::{
    compatible_curves3, coons_surface, elevate_degree3, gordon_surface, insert_knot3,
    loft_sections, loft_surface, Plate,
};
use axiolid_surface::BSplineSurface;

const TOL: Tolerance = Tolerance::METRE;

fn curve(degree: u16, points: &[Point3], inner: &[f64]) -> BSplineCurve3 {
    let mut knots = vec![0.0];
    knots.extend_from_slice(inner);
    knots.push(1.0);
    let mut multiplicities = vec![u32::from(degree) + 1];
    multiplicities.extend(vec![1; inner.len()]);
    multiplicities.push(u32::from(degree) + 1);
    BSplineCurve3 {
        degree,
        control_points: points.to_vec(),
        knots,
        multiplicities,
        weights: None,
        knot_spec: KnotSpec::Unspecified,
        closed: false,
        self_intersect: None,
    }
}

/// The cubic that a polynomial of degree three is.
fn cubic(f: impl Fn(f64) -> Point3) -> BSplineCurve3 {
    let [a, b, c, d] = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].map(f);
    let p = (b * 18.0 - a * 5.0 - c * 9.0 + d * 2.0) / 6.0;
    let q = (c * 18.0 - d * 5.0 - b * 9.0 + a * 2.0) / 6.0;
    curve(3, &[a, p, q, d], &[])
}

fn at(curve: &BSplineCurve3, t: f64) -> Point3 {
    let (from, to) = (curve.knots[0], curve.knots[curve.knots.len() - 1]);
    bspline_jet3(curve, from + (to - from) * t)
        .expect("a place")
        .point
}

fn on(surface: &BSplineSurface, u: f64, v: f64) -> Point3 {
    bspline_jet(surface, u, v).expect("a place").point
}

fn places() -> impl Iterator<Item = f64> {
    (0..=24).map(|k| f64::from(k) / 24.0)
}

fn quarter(radius: f64, z: f64) -> BSplineCurve3 {
    let half = 0.5_f64.sqrt();
    let points = [
        Point3::new(radius, 0.0, z),
        Point3::new(radius, radius, z),
        Point3::new(0.0, radius, z),
    ];
    BSplineCurve3 {
        weights: Some(vec![1.0, half, 1.0]),
        ..curve(2, &points, &[])
    }
}

/// Unlike curves come out alike and unchanged, rational ones too, and one over a domain of its own.
#[test]
fn compatible_curves_are_the_same_curves() {
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let bent = curve(
        1,
        &[p(0.0, 0.0, 0.0), p(1.0, 2.0, 0.0), p(3.0, 2.0, 1.0)],
        &[0.3],
    );
    let smooth = curve(
        3,
        &[
            p(0.0, 0.0, 1.0),
            p(1.0, 1.0, 1.0),
            p(2.0, 0.0, 2.0),
            p(3.0, 1.0, 1.0),
            p(4.0, 0.0, 1.0),
        ],
        &[0.6],
    );
    let mut elsewhere = insert_knot3(&smooth, 0.25).expect("a knot");
    elsewhere.knots.iter_mut().for_each(|k| *k = 7.0 + 3.0 * *k);
    let given = [bent, smooth, elsewhere, quarter(2.0, 0.0)];
    let alike = compatible_curves3(&given).expect("compatible");
    for (a, b) in given.iter().zip(&alike) {
        assert_eq!(
            (b.degree, &b.knots, &b.multiplicities),
            (alike[0].degree, &alike[0].knots, &alike[0].multiplicities)
        );
        assert_eq!(a.weights.is_some(), b.weights.is_some());
        for t in places() {
            assert!(at(a, t).distance(at(b, t)) < 1e-13, "{t}");
        }
    }
    // The least that holds them: the corner's knot three times, the others once.
    assert_eq!(alike[0].knots, [0.0, 0.25, 0.3, 0.6, 1.0]);
    assert_eq!(alike[0].multiplicities, [4, 1, 3, 1, 4]);
}

/// A loft contains sections of unlike degree and knots, arcs among them.
#[test]
fn a_loft_contains_unlike_sections() {
    let line = curve(
        1,
        &[Point3::new(3.0, 0.0, 2.0), Point3::new(0.0, 3.0, 2.0)],
        &[],
    );
    let raised =
        elevate_degree3(&insert_knot3(&quarter(2.0, 3.0), 0.4).expect("a knot")).expect("raised");
    let sections = [quarter(1.0, 0.0), line, raised, quarter(1.5, 5.0)];
    let made = loft_sections(&sections).expect("a loft");
    let us: Vec<f64> = {
        // Where each section lies: by height, which runs with u.
        let height = |u: f64| on(&made, u, 0.5).z;
        sections
            .iter()
            .map(|s| {
                let z = at(s, 0.5).z;
                let (mut lo, mut hi) = (0.0, 1.0);
                for _ in 0..80 {
                    let half = 0.5 * (lo + hi);
                    if height(half) < z {
                        lo = half
                    } else {
                        hi = half
                    }
                }
                0.5 * (lo + hi)
            })
            .collect()
    };
    for (section, u) in sections.iter().zip(us) {
        for v in places() {
            assert!(on(&made, u, v).distance(at(section, v)) < 1e-9, "{u} {v}");
        }
    }
    // Between two arcs about one axis lies the cone.
    let cone = loft_sections(&[quarter(1.0, 0.0), quarter(3.0, 2.0)]).expect("a cone");
    for u in places() {
        for v in places() {
            let p = on(&cone, u, v);
            assert!((p.truncate().length() - 1.0 - p.z).abs() < 1e-12);
        }
    }
    // The plain loft takes no knots for others.
    let plain = curve(
        2,
        &[
            Point3::ZERO,
            Point3::X,
            Point3::new(1.0, 1.0, 0.0),
            Point3::Y,
        ],
        &[0.5],
    );
    let mut other = plain.clone();
    other.knots[1] = 0.25;
    other.control_points.iter_mut().for_each(|p| p.z = 1.0);
    assert!(matches!(
        loft_surface(&[plain.clone(), other.clone()]),
        Err(GeomError::InvalidInput(_))
    ));
    let made = loft_sections(&[plain, other.clone()]).expect("a loft");
    assert!(places().all(|v| on(&made, 1.0, v).distance(at(&other, v)) < 1e-13));
}

/// Four sides, whichever way each is given, lie on their patch; it is the one by the formula.
#[test]
fn a_patch_has_its_curves_for_sides() {
    let south = curve(
        3,
        &[
            Point3::ZERO,
            Point3::new(1.0, 0.5, 1.0),
            Point3::new(2.0, -0.5, 0.0),
            Point3::new(4.0, 0.0, 0.0),
        ],
        &[],
    );
    let east = curve(
        1,
        &[
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(5.0, 1.0, 1.0),
            Point3::new(4.0, 3.0, 1.0),
        ],
        &[0.4],
    );
    let north = curve(
        2,
        &[
            Point3::new(4.0, 3.0, 1.0),
            Point3::new(2.0, 4.0, 3.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(0.0, 3.0, 0.0),
        ],
        &[0.7],
    );
    let west = curve(1, &[Point3::new(0.0, 3.0, 0.0), Point3::ZERO], &[]);
    let turn = |c: &BSplineCurve3| {
        let mut c = c.clone();
        c.control_points.reverse();
        c.knots.reverse();
        c.knots.iter_mut().for_each(|k| *k = 1.0 - *k);
        c.multiplicities.reverse();
        c
    };
    let round = [south.clone(), east.clone(), north.clone(), west.clone()];
    for flips in 0..16_u32 {
        let given: Vec<BSplineCurve3> = round
            .iter()
            .enumerate()
            .map(|(k, c)| {
                if flips >> k & 1 == 1 {
                    turn(c)
                } else {
                    c.clone()
                }
            })
            .collect();
        let patch = coons_surface(&given, TOL).expect("a patch");
        for s in places() {
            assert!(on(&patch, s, 0.0).distance(at(&south, s)) < 1e-13);
            assert!(on(&patch, 1.0, s).distance(at(&east, s)) < 1e-13);
            assert!(on(&patch, 1.0 - s, 1.0).distance(at(&north, s)) < 1e-13);
            assert!(on(&patch, 0.0, 1.0 - s).distance(at(&west, s)) < 1e-13);
            let (u, v) = (s, 0.3);
            let (north, west) = (|u: f64| at(&north, 1.0 - u), |v: f64| at(&west, 1.0 - v));
            let ruled =
                at(&south, u) * (1.0 - v) + north(u) * v + west(v) * (1.0 - u) + at(&east, v) * u;
            let corners = (at(&south, 0.0) * (1.0 - u) + at(&south, 1.0) * u) * (1.0 - v)
                + (north(0.0) * (1.0 - u) + north(1.0) * u) * v;
            assert!(on(&patch, u, v).distance(ruled - corners) < 1e-13);
        }
    }
    // Three sides close in a point, and two in two.
    let back = curve(
        2,
        &[
            Point3::new(4.0, 3.0, 1.0),
            Point3::new(1.0, 3.0, 2.0),
            Point3::ZERO,
        ],
        &[],
    );
    let three = coons_surface(&[south.clone(), east, back], TOL).expect("a patch");
    assert!(places().all(|v| on(&three, 0.0, v).length() < 1e-13));
    assert!(places().all(|u| on(&three, u, 0.0).distance(at(&south, u)) < 1e-13));
    let over = curve(
        2,
        &[
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(2.0, 3.0, 0.0),
            Point3::ZERO,
        ],
        &[],
    );
    let two = coons_surface(&[south.clone(), over.clone()], TOL).expect("a patch");
    assert!(places().all(|u| on(&two, 1.0 - u, 1.0).distance(at(&over, u)) < 1e-13));
}

/// A network taken from a surface of the third degree gives that back; any network is contained.
#[test]
fn a_network_lies_on_its_surface() {
    let bent = |u: f64, v: f64| {
        Point3::new(
            4.0 * u + v * v,
            3.0 * v - u * v,
            u * u * u - 2.0 * u * v * v + v * v * v,
        )
    };
    let (us, vs) = ([0.0, 0.2, 0.7, 1.0], [0.0, 0.3, 0.45, 0.8, 1.0]);
    let along: Vec<_> = vs.iter().map(|&v| (v, cubic(|u| bent(u, v)))).collect();
    let across: Vec<_> = us.iter().map(|&u| (u, cubic(|v| bent(u, v)))).collect();
    let made = gordon_surface(&along, &across, TOL).expect("a surface");
    for u in places() {
        for v in places() {
            assert!(on(&made, u, v).distance(bent(u, v)) < 1e-11, "{u} {v}");
        }
    }
    // Curves that wave between their crossings, unlike each other.
    let wave = |k: usize, t: f64| 0.3 * (t * (t - 0.5) * (t - 1.0)) * (k as f64 + 1.0);
    let quartic = |f: &dyn Fn(f64) -> Point3| {
        let c = cubic(f);
        insert_knot3(&elevate_degree3(&c).expect("raised"), 0.35).expect("a knot")
    };
    let three = [0.0, 0.5, 1.0];
    let along: Vec<_> = three
        .iter()
        .enumerate()
        .map(|(k, &v)| (v, cubic(|u| Point3::new(u, v, wave(k, u)))))
        .collect();
    let across: Vec<_> = three
        .iter()
        .enumerate()
        .map(|(k, &u)| (u, quartic(&|v| Point3::new(u, v, -wave(k, v)))))
        .collect();
    let made = gordon_surface(&along, &across, TOL).expect("a surface");
    for s in places() {
        for (v, c) in &along {
            assert!(on(&made, s, *v).distance(at(c, s)) < 1e-12);
        }
        for (u, c) in &across {
            assert!(on(&made, *u, s).distance(at(c, s)) < 1e-12);
        }
    }
    let mut apart = across.clone();
    apart[1]
        .1
        .control_points
        .iter_mut()
        .for_each(|p| p.z += 0.1);
    assert!(matches!(
        gordon_surface(&along, &apart, TOL),
        Err(GeomError::InvalidInput(_))
    ));
}

fn square(f: impl Fn(f64, f64) -> Point3) -> [BSplineCurve3; 4] {
    [
        cubic(|t| f(t, 0.0)),
        cubic(|t| f(1.0, t)),
        cubic(|t| f(1.0 - t, 1.0)),
        cubic(|t| f(0.0, 1.0 - t)),
    ]
}

/// The bending of a height over the unit square, by differences.
fn bending(surface: &BSplineSurface) -> f64 {
    let n = 200;
    let h = 1.0 / f64::from(n);
    let z: Vec<Vec<f64>> = (0..=n)
        .map(|i| {
            (0..=n)
                .map(|j| on(surface, f64::from(i) * h, f64::from(j) * h).z)
                .collect()
        })
        .collect();
    let mut sum = 0.0;
    for i in 1..n as usize {
        for j in 1..n as usize {
            let uu = (z[i - 1][j] - 2.0 * z[i][j] + z[i + 1][j]) / (h * h);
            let vv = (z[i][j - 1] - 2.0 * z[i][j] + z[i][j + 1]) / (h * h);
            let uv = (z[i + 1][j + 1] - z[i + 1][j - 1] - z[i - 1][j + 1] + z[i - 1][j - 1])
                / (4.0 * h * h);
            sum += (uu * uu + 2.0 * uv * uv + vv * vv) * h * h;
        }
    }
    sum
}

/// With its sides and slopes from a height that bends as plates do, a plate is that.
#[test]
fn a_plate_with_slopes_is_the_plate_known() {
    // Biharmonic, of the third degree.
    let height = |u: f64, v: f64| u * u * u - 3.0 * u * v * v + 0.5 * u * u + 0.25 * v * v * v;
    let f = |u: f64, v: f64| Point3::new(u, v, height(u, v));
    let du = |u: f64, v: f64| Vec3::new(1.0, 0.0, 3.0 * u * u - 3.0 * v * v + u);
    let dv = |u: f64, v: f64| Vec3::new(0.0, 1.0, -6.0 * u * v + 0.75 * v * v);
    let sides = square(f);
    let slopes = [
        cubic(|t| dv(t, 0.0)),
        cubic(|t| -du(1.0, t)),
        cubic(|t| -dv(1.0 - t, 1.0)),
        cubic(|t| du(0.0, 1.0 - t)),
    ];
    let mut plate = Plate::new(&sides).pieces(5);
    for (k, slope) in slopes.iter().enumerate() {
        plate = plate.slope(k, slope.clone());
    }
    let made = plate.solve(TOL).expect("a plate");
    for u in places() {
        for v in places() {
            assert!(
                on(&made, u, v).distance(f(u, v)) < 1e-10,
                "{u} {v}: {}",
                on(&made, u, v).distance(f(u, v))
            );
        }
    }
    // The same with a side the other way round and its slope along it.
    let mut turned = sides.clone();
    turned[1] = cubic(|t| f(1.0, 1.0 - t));
    let mut plate = Plate::new(&turned).pieces(5);
    for (k, slope) in slopes.iter().enumerate() {
        plate = plate.slope(
            k,
            if k == 1 {
                cubic(|t| -du(1.0, 1.0 - t))
            } else {
                slope.clone()
            },
        );
    }
    let made = plate.solve(TOL).expect("a plate");
    assert!(on(&made, 0.6, 0.3).distance(f(0.6, 0.3)) < 1e-10);
}

/// The polynomial of the fourth degree that a function is.
fn quartic(f: impl Fn(f64) -> Point3) -> BSplineCurve3 {
    let choose = [1.0, 4.0, 6.0, 4.0, 1.0];
    let bernstein = |k: usize, t: f64| choose[k] * t.powi(k as i32) * (1.0 - t).powi(4 - k as i32);
    let system = Matrix::from_fn(5, 5, |row, k| bernstein(k, row as f64 / 4.0));
    let system = Lu::new(&system).expect("regular");
    let axis = |a: usize| {
        let side: Vec<f64> = (0..5).map(|row| f(f64::from(row) / 4.0)[a]).collect();
        system.solve(&side).expect("solved").x
    };
    let [x, y, z] = [0, 1, 2].map(axis);
    let points: Vec<Point3> = (0..5).map(|k| Point3::new(x[k], y[k], z[k])).collect();
    curve(4, &points, &[])
}

/// And of the fourth degree, where bending and twist hold each other: along sides of unlike length too, the
/// plate being nearly flat, so that its sides are as long as its plan's.
#[test]
fn a_plate_weighs_twist_against_bending() {
    for (long, low) in [(1.0, 1.0), (2.5, 1e-5)] {
        let height = |x: f64, y: f64| low * (x.powi(4) - 6.0 * x * x * y * y + y.powi(4));
        let f = |u: f64, v: f64| Point3::new(long * u, v, height(long * u, v));
        let du = |u: f64, v: f64| {
            let x = long * u;
            Vec3::new(long, 0.0, low * long * (4.0 * x.powi(3) - 12.0 * x * v * v))
        };
        let dv = |u: f64, v: f64| {
            let x = long * u;
            Vec3::new(0.0, 1.0, low * (4.0 * v.powi(3) - 12.0 * x * x * v))
        };
        let sides = [
            quartic(|t| f(t, 0.0)),
            quartic(|t| f(1.0, t)),
            quartic(|t| f(1.0 - t, 1.0)),
            quartic(|t| f(0.0, 1.0 - t)),
        ];
        let slopes = [
            quartic(|t| dv(t, 0.0)),
            quartic(|t| -du(1.0, t)),
            quartic(|t| -dv(1.0 - t, 1.0)),
            quartic(|t| du(0.0, 1.0 - t)),
        ];
        let mut plate = Plate::new(&sides).pieces(4);
        for (k, slope) in slopes.iter().enumerate() {
            plate = plate.slope(k, slope.clone());
        }
        let made = plate.solve(TOL).expect("a plate");
        let off = places()
            .flat_map(|u| places().map(move |v| (u, v)))
            .map(|(u, v)| on(&made, u, v).distance(f(u, v)))
            .fold(0.0, f64::max);
        assert!(off < 1e-7 * low, "{long}: {off}");
    }
}

/// A plate's sides are the boundary, it goes through its points, and no other surface of its kind with
/// the same sides and points bends less: moved by any other plate that is flat there, it bends more.
#[test]
fn a_plate_bends_least() {
    let f = |u: f64, v: f64| Point3::new(u, v, 0.4 * u * (1.0 - u) * (v - 0.5) + 0.2 * v * v);
    let (one, two) = (Point2::new(0.3, 0.4), Point2::new(0.75, 0.6));
    let (p, q) = (Point3::new(0.3, 0.4, 0.5), Point3::new(0.75, 0.6, -0.1));
    let made = Plate::new(&square(f))
        .through(one, p)
        .through(two, q)
        .solve(TOL)
        .expect("a plate");
    assert!(
        on(&made, one.x, one.y).distance(p) < 1e-12 && on(&made, two.x, two.y).distance(q) < 1e-12
    );
    for t in places() {
        for (u, v) in [(t, 0.0), (1.0, t), (t, 1.0), (0.0, t)] {
            assert!(on(&made, u, v).distance(f(u, v)) < 1e-12);
        }
    }
    let least = bending(&made);
    let flat = square(|u, v| Point3::new(u, v, 0.0));
    let hump = |x: f64, y: f64| {
        Plate::new(&flat)
            .through(Point2::new(x, y), Point3::new(x, y, 1.0))
            .through(one, Point3::new(one.x, one.y, 0.0))
            .through(two, Point3::new(two.x, two.y, 0.0))
            .solve(TOL)
            .expect("a hump")
    };
    for (x, y) in [(0.5, 0.5), (0.2, 0.8), (0.6, 0.2)] {
        let hump = hump(x, y);
        for by in [0.02, -0.02] {
            let mut other = made.clone();
            for (row, theirs) in other.control_points.iter_mut().zip(&hump.control_points) {
                for (p, h) in row.iter_mut().zip(theirs) {
                    p.z += by * h.z;
                }
            }
            assert!(bending(&other) > least, "{x} {y} {by}");
        }
    }
    // In a flat boundary of any outline, three sides too, it is flat.
    let frame = Frame3 {
        origin: Point3::new(1.0, 2.0, 3.0),
        x: Vec3::new(0.6, 0.8, 0.0),
        y: Vec3::Z,
        z: Vec3::new(0.8, -0.6, 0.0),
    };
    let lay = |x: f64, y: f64| frame.origin + frame.x * x + frame.y * y;
    let three = [
        curve(2, &[lay(0.0, 0.0), lay(1.0, -0.5), lay(3.0, 0.0)], &[]),
        curve(2, &[lay(3.0, 0.0), lay(3.0, 2.0), lay(1.0, 2.0)], &[]),
        curve(1, &[lay(1.0, 2.0), lay(0.0, 0.0)], &[]),
    ];
    let made = Plate::new(&three).solve(TOL).expect("a plate");
    for u in places() {
        assert!(places().all(|v| (on(&made, u, v) - frame.origin).dot(frame.z).abs() < 1e-12));
    }
}

#[test]
fn what_makes_no_surface_is_refused() {
    let f = |u: f64, v: f64| Point3::new(u, v, 0.0);
    let sides = square(f);
    let refused = |r: Result<BSplineSurface, GeomError>| {
        assert!(matches!(r, Err(GeomError::InvalidInput(_))), "{r:?}")
    };
    refused(coons_surface(&sides[..1], TOL));
    refused(coons_surface(&sides[..3], TOL));
    refused(coons_surface(
        &[
            sides[0].clone(),
            sides[2].clone(),
            sides[1].clone(),
            sides[3].clone(),
        ],
        TOL,
    ));
    refused(coons_surface(
        &[
            quarter(1.0, 0.0),
            sides[1].clone(),
            sides[2].clone(),
            sides[3].clone(),
        ],
        TOL,
    ));
    refused(loft_sections(&sides[..1]));
    assert!(matches!(
        loft_sections(&[sides[0].clone(), sides[0].clone()]),
        Err(GeomError::Degenerate(_))
    ));
    let family = |places: [f64; 2]| places.map(|v| (v, cubic(|u| f(u, v)))).to_vec();
    refused(gordon_surface(
        &family([0.0, 0.9]),
        &family([0.0, 1.0]),
        TOL,
    ));
    refused(gordon_surface(
        &family([1.0, 0.0]),
        &family([0.0, 1.0]),
        TOL,
    ));

    let plate = Plate::new(&sides);
    let up = |p: &Plate, x: f64| {
        p.clone()
            .through(Point2::new(x, 0.5), Point3::new(x, 0.5, 1.0))
    };
    refused(up(&plate, 1.5).solve(TOL));
    assert!(matches!(
        up(&up(&plate, 0.5), 0.5).solve(TOL),
        Err(GeomError::Degenerate(_))
    ));
    assert!(matches!(
        up(&plate, 1.0).solve(TOL),
        Err(GeomError::Degenerate(_))
    ));
    refused(plate.clone().slope(4, cubic(|_| Vec3::Y)).solve(TOL));
    // Upward along one side, against the sides beside it.
    refused(plate.clone().slope(0, cubic(|_| Vec3::Z)).solve(TOL));
    assert!(plate
        .clone()
        .slope(0, cubic(|_| Vec3::Y))
        .solve(TOL)
        .is_ok());
    refused(
        plate
            .clone()
            .slope(0, cubic(|_| Vec3::Y))
            .slope(0, cubic(|_| Vec3::Y))
            .solve(TOL),
    );
    assert!(matches!(
        plate.pieces(80).solve(TOL),
        Err(GeomError::BudgetExceeded { .. })
    ));
    let mut corner = sides.clone();
    corner[0] = curve(
        1,
        &[Point3::ZERO, Point3::new(0.5, -0.2, 0.0), Point3::X],
        &[0.5],
    );
    refused(Plate::new(&corner).solve(TOL));
}
