//! The row sampler against the reference that asks every triangle at every cell
//! (#210): the same field and the same evidence, to the last bit.

use axiolid_core::{Frame3, Point3, Tolerance, Vec3};
use axiolid_field_ops::{
    sample_triangles_cpu, sample_triangles_linear, FieldBounds, FieldConfig, FieldEvidence,
    FieldResourceBudget, LayeredFieldError, Triangle3,
};

struct Numbers(u64);

impl Numbers {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn even(&mut self) -> f64 {
        2.0 * self.unit() - 1.0
    }

    fn vec(&mut self) -> Vec3 {
        Vec3::new(self.even(), self.even(), self.even())
    }
}

fn frame(origin: Point3, z: Vec3, roll: f64) -> Frame3 {
    let z = z.normalize();
    let x = z.any_orthonormal_vector();
    let y = z.cross(x);
    let (s, c) = roll.sin_cos();
    Frame3 {
        origin,
        x: x * c + y * s,
        y: y * c - x * s,
        z,
    }
}

fn config(frame: Frame3, half: Vec3, cell: f64) -> FieldConfig {
    let bounds = FieldBounds::new(Point3::ZERO - half, Point3::ZERO + half).unwrap();
    let budget = FieldResourceBudget::new(1 << 22, 1 << 24);
    FieldConfig::new(frame, bounds, cell, Tolerance::MILLIMETRE, budget).unwrap()
}

fn same(what: &str, config: &FieldConfig, triangles: &[Triangle3]) -> FieldEvidence {
    let (fast, slow) = (
        sample_triangles_cpu(config, triangles),
        sample_triangles_linear(config, triangles),
    );
    match (fast, slow) {
        (Ok(fast), Ok(slow)) => {
            assert_eq!(fast.evidence(), slow.evidence(), "{what}");
            for (k, (a, b)) in fast.cells().iter().zip(slow.cells()).enumerate() {
                let bits = |c: &axiolid_field_ops::LayeredCell| -> Vec<_> {
                    c.surfaces()
                        .iter()
                        .map(|h| (h.w().to_bits(), h.facing()))
                        .collect()
                };
                assert_eq!(bits(a), bits(b), "{what}: cell {k}");
            }
            slow.evidence()
        }
        (a, b) => {
            assert_eq!(a.err(), b.err(), "{what}");
            FieldEvidence::default()
        }
    }
}

#[test]
fn random_triangles_give_the_same_field() {
    let mut n = Numbers(210);
    let mut seen = FieldEvidence::default();
    for case in 0..240 {
        // Some in site coordinates, some flat along the frame, some steep.
        let far = if case % 5 == 4 {
            Vec3::new(450_000.0, 5_600_000.0, 120.0)
        } else {
            Vec3::ZERO
        };
        let plain = case % 3 == 0;
        let axis = if plain { Vec3::Z } else { n.vec() };
        let frame = frame(
            Point3::ZERO + far,
            axis,
            if plain { 0.0 } else { 6.0 * n.unit() },
        );
        let half = Vec3::new(3.0, 2.0 + n.unit(), if case % 4 == 1 { 0.4 } else { 4.0 });
        let config = config(frame, half, [0.25, 0.1, 0.37][case % 3]);
        let triangles: Vec<Triangle3> = (0..30)
            .map(|k| {
                let size = [0.05, 0.6, 3.0, 40.0][k % 4];
                let near = Point3::ZERO + far + n.vec() * 3.0;
                let mut corner = || {
                    let mut p = n.vec() * size;
                    match k % 5 {
                        // Nearly in the sampling plane, or nearly upright.
                        1 => p -= frame.z * (p.dot(frame.z) * (1.0 - 1e-5)),
                        2 => p -= frame.x * (p.dot(frame.x) * (1.0 - 1e-3)),
                        _ => {}
                    }
                    let p = near + p;
                    // On the lattice, where cells lie right on sides.
                    if plain && k % 3 == 0 {
                        let grid = |v: f64, o: f64| ((v - o) * 8.0).round() / 8.0 + o;
                        Point3::new(grid(p.x, far.x), grid(p.y, far.y), grid(p.z, far.z))
                    } else {
                        p
                    }
                };
                Triangle3 {
                    a: corner(),
                    b: corner(),
                    c: corner(),
                }
            })
            .collect();
        let e = same(&format!("case {case}"), &config, &triangles);
        seen.surface_hits += e.surface_hits;
        seen.out_of_bounds_hits += e.out_of_bounds_hits;
        seen.boundary_contacts += e.boundary_contacts;
        seen.coincident_hits_merged += e.coincident_hits_merged;
    }
    assert!(seen.surface_hits > 100_000, "{seen:?}");
    assert!(seen.out_of_bounds_hits > 10_000, "{seen:?}");
    assert!(seen.boundary_contacts > 1_000, "{seen:?}");
    assert!(seen.coincident_hits_merged > 3, "{seen:?}");
}

/// Rows enough for several parts, and work enough to be shared out to threads.
#[test]
fn a_tall_field_is_the_same() {
    let mut n = Numbers(2100);
    let axes = frame(Point3::ZERO, Vec3::Z, 0.0);
    let config = config(axes, Vec3::new(0.5, 30.0, 4.0), 0.1);
    let triangles: Vec<Triangle3> = (0..500)
        .map(|_| {
            let near = Point3::ZERO + axes.x * n.even() + axes.y * (30.0 * n.even());
            Triangle3 {
                a: near + n.vec(),
                b: near + n.vec(),
                c: near + n.vec(),
            }
        })
        .collect();
    assert_eq!(config.dimensions(), (10, 600));
    assert!(same("tall", &config, &triangles).surface_hits > 3_000);
}

#[test]
fn a_single_row_or_column_and_an_empty_scene_are_the_same() {
    let flat = frame(Point3::ZERO, Vec3::Z, 0.0);
    let one = Triangle3 {
        a: Point3::new(-1.0, -1.0, 0.0),
        b: Point3::new(1.0, -1.0, 0.1),
        c: Point3::new(0.0, 1.0, 0.0),
    };
    for half in [
        Vec3::new(1.0, 0.05, 1.0),
        Vec3::new(0.05, 1.0, 1.0),
        Vec3::new(0.05, 0.05, 1.0),
    ] {
        let config = config(flat, half, 0.1);
        assert!(same("narrow", &config, &[one]).surface_hits > 0);
        assert_eq!(same("empty", &config, &[]).surface_hits, 0);
    }
}

#[test]
fn both_refuse_alike() {
    let flat = frame(Point3::ZERO, Vec3::Z, 0.0);
    let bounds = FieldBounds::new(Point3::splat(-1.0), Point3::splat(1.0)).unwrap();
    let small = FieldResourceBudget::new(1 << 12, 10);
    let tight = FieldConfig::new(flat, bounds, 0.1, Tolerance::MILLIMETRE, small).unwrap();
    let wide = Triangle3 {
        a: Point3::new(-9.0, -9.0, 0.0),
        b: Point3::new(9.0, -9.0, 0.0),
        c: Point3::new(0.0, 9.0, 0.0),
    };
    let over = Err(LayeredFieldError::SampleBudgetExceeded);
    assert_eq!(sample_triangles_cpu(&tight, &[wide]).map(|_| ()), over);
    assert_eq!(sample_triangles_linear(&tight, &[wide]).map(|_| ()), over);
    let mut lost = wide;
    lost.b.x = f64::NAN;
    let bad = Err(LayeredFieldError::NonFiniteGeometry);
    assert_eq!(sample_triangles_cpu(&tight, &[lost]).map(|_| ()), bad);
    assert_eq!(sample_triangles_linear(&tight, &[lost]).map(|_| ()), bad);
}

#[test]
fn the_budget_is_met_to_the_last_hit() {
    // 20 by 20 cells under one, two and three layers.
    let flat = frame(Point3::ZERO, Vec3::Z, 0.0);
    let bounds = FieldBounds::new(Point3::splat(-1.0), Point3::splat(1.0)).unwrap();
    let layer = |w: f64| Triangle3 {
        a: Point3::new(-9.0, -9.0, w),
        b: Point3::new(9.0, -9.0, w),
        c: Point3::new(0.0, 9.0, w),
    };
    let layers = [layer(-0.5), layer(0.0), layer(0.5)];
    for count in 1..=3 {
        for (budget, fits) in [(400 * count, true), (400 * count - 1, false)] {
            let budget = FieldResourceBudget::new(1 << 12, budget);
            let config =
                FieldConfig::new(flat, bounds, 0.1, Tolerance::MILLIMETRE, budget).unwrap();
            for sample in [sample_triangles_cpu, sample_triangles_linear] {
                let made =
                    sample(&config, &layers[..count]).map(|field| field.evidence().surface_hits);
                let over = Err(LayeredFieldError::SampleBudgetExceeded);
                assert_eq!(made, if fits { Ok(400 * count) } else { over });
            }
        }
    }
}
