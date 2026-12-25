//! Lines against B-spline surfaces (#569): graphs `z = h(x, y)` of polynomials
//! held as Bezier patches, so where a line meets one is a polynomial's root
//! found without the spline.

use axiolid_core::{Point2, Point3, Vec3};
use axiolid_curve::{BSplineSurface, KnotSpec};
use axiolid_nurbs::SurfaceRays;

/// `sum c[i][j] x^i y^j` over the square of side 4 about the origin.
struct Graph {
    c: [[f64; 4]; 4],
}

impl Graph {
    fn height(&self, x: f64, y: f64) -> f64 {
        let row = |r: &[f64; 4]| r[0] + y * (r[1] + y * (r[2] + y * r[3]));
        let [a, b, c, d] = [0, 1, 2, 3].map(|i| row(&self.c[i]));
        a + x * (b + x * (c + x * d))
    }

    /// Bezier control heights by blossoming: the polar form at corner counts.
    fn surface(&self) -> BSplineSurface {
        let polar = |k: usize| -> [f64; 4] {
            // Arguments: k of them 2, the others -2; elementary symmetric
            // means of them.
            let a = [0, 1, 2].map(|i| if i < k { 2.0 } else { -2.0 });
            [
                1.0,
                (a[0] + a[1] + a[2]) / 3.0,
                (a[0] * a[1] + a[1] * a[2] + a[2] * a[0]) / 3.0,
                a[0] * a[1] * a[2],
            ]
        };
        let control = (0..4).map(|i| {
            (0..4)
                .map(|j| {
                    let (x, y) = (polar(i), polar(j));
                    let terms = (0..4).flat_map(|a| (0..4).map(move |b| (a, b)));
                    let z: f64 = terms.map(|(a, b)| self.c[a][b] * x[a] * y[b]).sum();
                    Point3::new(x[1], y[1], z)
                })
                .collect()
        });
        BSplineSurface {
            u_degree: 3,
            v_degree: 3,
            control_points: control.collect(),
            u_knots: vec![-2.0, 2.0],
            u_multiplicities: vec![4, 4],
            v_knots: vec![-2.0, 2.0],
            v_multiplicities: vec![4, 4],
            weights: None,
            u_closed: false,
            v_closed: false,
            knot_spec: KnotSpec::Unspecified,
            self_intersect: None,
        }
    }

    /// Where the line crosses, by a dense scan and bisection.
    fn scan(&self, o: Point3, d: Vec3) -> Vec<f64> {
        let off = |s: f64| {
            let p = o + d * s;
            p.z - self.height(p.x, p.y)
        };
        let on = |s: f64| {
            let p = o + d * s;
            p.x.abs() <= 2.0 && p.y.abs() <= 2.0
        };
        let n = 60_000;
        let at = |k: i32| -15.0 + 30.0 * f64::from(k) / f64::from(n);
        let mut out = Vec::new();
        for k in 0..n {
            let (mut a, mut b) = (at(k), at(k + 1));
            if (off(a) < 0.0) == (off(b) < 0.0) {
                continue;
            }
            let below = off(a) < 0.0;
            for _ in 0..80 {
                let m = 0.5 * (a + b);
                if (off(m) < 0.0) == below {
                    a = m;
                } else {
                    b = m;
                }
            }
            if on(a) {
                out.push(a);
            }
        }
        out
    }
}

struct Numbers(u64);

impl Numbers {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 32) as f64 / 4_294_967_296.0
    }

    fn even(&mut self) -> f64 {
        2.0 * self.unit() - 1.0
    }
}

fn graphs() -> Vec<Graph> {
    let mut numbers = Numbers(569);
    let mut out = vec![Graph {
        // A saddle with straight lines in it.
        c: [[0.0; 4], [0.0, 0.5, 0.0, 0.0], [0.0; 4], [0.0; 4]],
    }];
    for _ in 0..6 {
        let mut c = [[0.0; 4]; 4];
        for (i, row) in c.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                *v = numbers.even()
                    * 0.9f64.powi(3 * (i + j) as i32)
                    * if i + j > 3 { 0.1 } else { 0.8 };
            }
        }
        out.push(Graph { c });
    }
    out
}

const GRAIN: f64 = 1e-12;

#[test]
fn lines_meet_a_graph_where_its_polynomial_says() {
    let mut numbers = Numbers(7);
    let (mut met, mut many) = (0, 0);
    for (g, graph) in graphs().iter().enumerate() {
        let rays = SurfaceRays::new(&graph.surface()).expect("a surface");
        for k in 0..400 {
            let o = Point3::new(1.9 * numbers.even(), 1.9 * numbers.even(), numbers.even());
            // Many of them flat, to meet it more than once.
            let d = Vec3::new(numbers.even(), numbers.even(), 0.4 * numbers.even()).normalize();
            let hits = rays.hits(o, d, GRAIN).expect("an end");
            let want = graph.scan(o, d);
            assert_eq!(
                hits.len(),
                want.len(),
                "{g} {k}: {o} {d}: {hits:?} {want:?}"
            );
            for (hit, s) in hits.iter().zip(&want) {
                assert!(
                    (hit.from - s).abs() < 1e-9 && (hit.to - s).abs() < 1e-9,
                    "{hit:?} {s}"
                );
                let p = o + d * *s;
                assert!(
                    (hit.uv - Point2::new(p.x, p.y)).length() < 1e-9,
                    "{hit:?} {p}"
                );
            }
            met += want.len();
            many += usize::from(want.len() > 1);
        }
    }
    assert!(met > 1500 && many > 300, "{met} {many}");
}

/// Tangent lines, and ones lifted off by a little: a touch, two crossings close
/// together, or none.
#[test]
fn lines_along_a_graph_touch_it_once() {
    let mut numbers = Numbers(11);
    let mut told = [0; 3];
    for (g, graph) in graphs().iter().enumerate().skip(1) {
        let rays = SurfaceRays::new(&graph.surface()).expect("a surface");
        for k in 0..200 {
            let (x, y) = (1.5 * numbers.even(), 1.5 * numbers.even());
            let h = 1e-5;
            let slope = |dx: f64, dy: f64| {
                (graph.height(x + h * dx, y + h * dy) - graph.height(x - h * dx, y - h * dy))
                    / (2.0 * h)
            };
            let (gx, gy) = (slope(1.0, 0.0), slope(0.0, 1.0));
            let turn = 6.3 * numbers.unit();
            let (dy, dx) = turn.sin_cos();
            let d = Vec3::new(dx, dy, gx * dx + gy * dy).normalize();
            let normal = Vec3::new(-gx, -gy, 1.0).normalize();
            let p = Point3::new(x, y, graph.height(x, y));
            // How the graph bends along the line.
            let w = 1e-3;
            let bend = (graph.height(x + w * dx, y + w * dy)
                + graph.height(x - w * dx, y - w * dy)
                - 2.0 * graph.height(x, y))
                / (w * w);
            if bend.abs() < 0.05 {
                continue;
            }
            let near = |lift: f64| {
                let hits = rays.hits(p + normal * lift, d, 1e-9).expect("an end");
                hits.into_iter()
                    .filter(|h| h.from.abs().min(h.to.abs()) < 0.02)
                    .collect::<Vec<_>>()
            };
            let what = format!("{g} {k}: {p} {d} {bend}");
            let touch = near(0.0);
            assert_eq!(touch.len(), 1, "{what}: {touch:?}");
            assert!(
                touch[0].from <= 1e-6 && touch[0].to >= -1e-6,
                "{what}: {touch:?}"
            );
            told[0] += 1;
            // Into the hollow side: two crossings. Out of it: none.
            let side = bend.signum() * 1e-6;
            let two = near(side);
            assert_eq!(two.len(), 2, "{what}: {two:?}");
            told[1] += 1;
            assert!(near(-side).is_empty(), "{what}");
            told[2] += 1;
        }
    }
    assert!(told.iter().all(|n| *n > 900), "{told:?}");
}

#[test]
fn a_line_in_the_surface_is_no_hit() {
    let saddle = SurfaceRays::new(&graphs()[0].surface()).expect("a surface");
    // z = x y / 2 holds the line y = 1, z = x / 2.
    let d = Vec3::new(1.0, 0.0, 0.5).normalize();
    assert_eq!(
        saddle.hits(Point3::new(0.0, 1.0, 0.0), d, 1e-12),
        Some(Vec::new())
    );
}

#[test]
fn the_nearest_point_is_on_the_surface_and_none_is_nearer() {
    let mut numbers = Numbers(23);
    for graph in graphs() {
        let rays = SurfaceRays::new(&graph.surface()).expect("a surface");
        for _ in 0..60 {
            let (x, y) = (1.99 * numbers.even(), 1.99 * numbers.even());
            let p = Point3::new(x, y, graph.height(x, y));
            let own = rays.nearest(p, f64::INFINITY).expect("a point");
            assert!((own.point - p).length() < 1e-13, "{own:?} {p}");
            assert!((own.uv - Point2::new(x, y)).length() < 1e-10, "{own:?} {p}");
            // Off the surface, and beside it.
            let p = p + Vec3::new(numbers.even(), numbers.even(), numbers.even());
            let found = rays.nearest(p, f64::INFINITY).expect("a point");
            let off = (found.point - p).length();
            assert!((found.point.z - graph.height(found.uv.x, found.uv.y)).abs() < 1e-12);
            for i in 0..=80 {
                for j in 0..=80 {
                    let (u, v) = (f64::from(i) / 20.0 - 2.0, f64::from(j) / 20.0 - 2.0);
                    let other = Point3::new(u, v, graph.height(u, v));
                    assert!(
                        (other - p).length() >= off - 1e-12,
                        "{p}: {found:?} {other}"
                    );
                }
            }
            assert_eq!(rays.nearest(p, 0.99 * off), None);
            assert!(rays.nearest(p, 1.01 * off).is_some());
        }
    }
}

/// A quarter of a pipe is a weighted surface, and what meets it is known.
#[test]
fn lines_meet_a_quarter_pipe_as_they_meet_its_cylinder() {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let row = |x: f64, y: f64| vec![Point3::new(x, y, 0.0), Point3::new(x, y, 3.0)];
    let pipe = BSplineSurface {
        u_degree: 2,
        v_degree: 1,
        control_points: vec![row(2.0, 0.0), row(2.0, 2.0), row(0.0, 2.0)],
        u_knots: vec![0.0, 1.0],
        u_multiplicities: vec![3, 3],
        v_knots: vec![0.0, 3.0],
        v_multiplicities: vec![2, 2],
        weights: Some(vec![vec![1.0; 2], vec![half; 2], vec![1.0; 2]]),
        u_closed: false,
        v_closed: false,
        knot_spec: KnotSpec::Unspecified,
        self_intersect: None,
    };
    let rays = SurfaceRays::new(&pipe).expect("a surface");
    let mut numbers = Numbers(31);
    let mut met = [0; 3];
    for _ in 0..2000 {
        let o = Point3::new(
            1.5 * numbers.even(),
            1.5 * numbers.even(),
            1.5 + 2.0 * numbers.even(),
        );
        let d = Vec3::new(numbers.even(), numbers.even(), 0.5 * numbers.even()).normalize();
        let (a, b) = (d.x * d.x + d.y * d.y, o.x * d.x + o.y * d.y);
        let root = (b * b - a * (o.x * o.x + o.y * o.y - 4.0)).sqrt();
        let on = |s: &f64| {
            let p = o + d * *s;
            p.x > 0.0 && p.y > 0.0 && (0.0..=3.0).contains(&p.z)
        };
        let want: Vec<f64> = [(-b - root) / a, (-b + root) / a]
            .into_iter()
            .filter(on)
            .collect();
        let hits = rays.hits(o, d, GRAIN).expect("an end");
        assert_eq!(hits.len(), want.len(), "{o} {d}: {hits:?} {want:?}");
        for (hit, s) in hits.iter().zip(&want) {
            assert!((hit.from - s).abs() < 1e-10, "{hit:?} {s}");
        }
        met[want.len()] += 1;
        // Out from the axis the nearest point is straight ahead.
        let own = Point3::new(
            numbers.unit() + 0.1,
            numbers.unit() + 0.1,
            3.0 * numbers.unit(),
        );
        let out = Vec3::new(own.x, own.y, 0.0).normalize();
        let found = rays.nearest(own, 9.0).expect("a point");
        let there = out * 2.0 + Vec3::Z * own.z;
        assert!((found.point - there).length() < 1e-7, "{own}: {found:?}");
        assert!(found.normal.dot(out).abs() > 1.0 - 1e-12);
    }
    assert!(met.iter().all(|n| *n > 4), "{met:?}");
    // Along the pipe it is seen edge-on: its side is a line of touches.
    assert_eq!(
        rays.hits(Point3::new(half * 2.0, half * 2.0, 1.0), Vec3::Z, GRAIN),
        Some(Vec::new())
    );
}

/// Where patches meet a line is in two of them, or four.
#[test]
fn a_line_through_the_border_of_patches_meets_the_surface_once() {
    let place = |i: usize, j: usize| Point3::new(i as f64, j as f64, 0.1 * (i * j) as f64);
    let quilt = BSplineSurface {
        u_degree: 1,
        v_degree: 1,
        control_points: (0..3)
            .map(|i| (0..3).map(|j| place(i, j)).collect())
            .collect(),
        u_knots: vec![0.0, 1.0, 2.0],
        u_multiplicities: vec![2, 1, 2],
        v_knots: vec![0.0, 1.0, 2.0],
        v_multiplicities: vec![2, 1, 2],
        weights: None,
        u_closed: false,
        v_closed: false,
        knot_spec: KnotSpec::Unspecified,
        self_intersect: None,
    };
    let rays = SurfaceRays::new(&quilt).expect("a surface");
    let d = Vec3::new(0.3, -0.2, -1.0).normalize();
    for at in [
        place(1, 1),
        Point3::new(1.0, 0.4, 0.04),
        Point3::new(1.6, 1.0, 0.16),
        place(0, 0),
    ] {
        let hits = rays.hits(at - d * 2.0, d, GRAIN).expect("an end");
        assert_eq!(hits.len(), 1, "{at}: {hits:?}");
        assert!((hits[0].from - 2.0).abs() < 1e-12, "{at}: {hits:?}");
    }
}
