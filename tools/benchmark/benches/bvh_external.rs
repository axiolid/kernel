//! `axiolid_spatial::Bvh` beside the `bvh` crate, one core each (#205).
//!
//! Three sets of 50,000 boxes: `sparse`, small ones spread evenly; `dense`, a crowd in which each meets
//! dozens; and `adversarial`, long slivers across clusters that shrink towards a corner, a thirtieth of them
//! about one centre, which a split at the median cannot part. Each is built, and asked 2,000 boxes, rays
//! and nearest neighbours, and for all pairs that overlap. What both find is compared before anything is
//! timed. The other crate splits by surface area and is built without its threads and SIMD, as ours has
//! neither. Its `traverse` is asked, not its iterator, whose stack of fixed size does not hold the tree of
//! the `adversarial` set.
//!
//! ```bash
//! cargo bench -p axiolid-benchmark --bench bvh_external
//! ```

use std::hint::black_box;
use std::ops::ControlFlow;

use axiolid_core::{Aabb, Point3, Ray3, Vec3};
use axiolid_spatial::{Bvh, SpatialIndex, SpatialItem};
use bvh::aabb::{Aabb as OtherBox, Bounded};
use bvh::bounding_hierarchy::BHShape;
use bvh::bvh::Bvh as Other;
use bvh::point_query::PointDistance;
use bvh::ray::Ray;
use criterion::{criterion_group, criterion_main, Criterion};
use nalgebra::{Point3 as OtherPoint, Vector3};

const BOXES: usize = 50_000;
const ASKED: usize = 2_000;

/// A box as the other crate takes it: it keeps the node it is in with it.
#[derive(Clone)]
struct Shape {
    bounds: OtherBox<f64, 3>,
    node: usize,
}

impl Bounded<f64, 3> for Shape {
    fn aabb(&self) -> OtherBox<f64, 3> {
        self.bounds
    }
}

impl BHShape<f64, 3> for Shape {
    fn set_bh_node_index(&mut self, node: usize) {
        self.node = node;
    }

    fn bh_node_index(&self) -> usize {
        self.node
    }
}

impl PointDistance<f64, 3> for Shape {
    fn distance_squared(&self, p: OtherPoint<f64>) -> f64 {
        self.bounds.min_distance_squared(p)
    }
}

fn point(p: Vec3) -> OtherPoint<f64> {
    OtherPoint::new(p.x, p.y, p.z)
}

fn boxed(b: &Aabb) -> OtherBox<f64, 3> {
    OtherBox::with_bounds(point(b.min), point(b.max))
}

struct Numbers(u64);

impl Numbers {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn place(&mut self) -> Vec3 {
        Vec3::new(self.unit(), self.unit(), self.unit()) * 100.0
    }
}

fn about(centre: Vec3, half: Vec3) -> Aabb {
    let mut out = Aabb::from_point(Point3::from(centre - half));
    out.extend(Point3::from(centre + half));
    out
}

fn sets() -> [(&'static str, Vec<Aabb>); 3] {
    let mut n = Numbers(205);
    let sparse = (0..BOXES)
        .map(|_| about(n.place(), Vec3::splat(0.3)))
        .collect();
    let dense = (0..BOXES)
        .map(|_| {
            let half = Vec3::new(n.unit(), n.unit(), n.unit()) * 4.0;
            about(n.place(), half)
        })
        .collect();
    let adversarial = (0..BOXES)
        .map(|k| {
            // Ever smaller clusters towards the corner, slivers any way through them.
            let shrink = 0.5_f64.powi((k % 24) as i32);
            let mut half = Vec3::splat(0.02 * shrink);
            half[k % 3] = 30.0 * shrink * n.unit();
            let centre = if k % 30 == 0 {
                Vec3::splat(50.0) + n.place() * 1e-6
            } else {
                n.place() * shrink
            };
            about(centre, half)
        })
        .collect();
    [
        ("sparse", sparse),
        ("dense", dense),
        ("adversarial", adversarial),
    ]
}

struct Case {
    boxes: Vec<Aabb>,
    ours: Bvh<usize>,
    shapes: Vec<Shape>,
    other: Other<f64, 3>,
    probes: Vec<Aabb>,
    rays: Vec<(Vec3, Vec3)>,
}

fn items(boxes: &[Aabb]) -> Vec<SpatialItem<usize>> {
    let item = |(k, b): (usize, &Aabb)| SpatialItem::new(k, *b);
    boxes.iter().enumerate().map(item).collect()
}

impl Case {
    fn new(boxes: Vec<Aabb>) -> Self {
        let mut n = Numbers(2050);
        let mut shapes: Vec<Shape> = boxes
            .iter()
            .map(|b| Shape {
                bounds: boxed(b),
                node: 0,
            })
            .collect();
        let probes = (0..ASKED)
            .map(|_| about(n.place(), Vec3::splat(1.5)))
            .collect();
        let rays = (0..ASKED)
            .map(|_| (n.place(), (n.place() - n.place()).normalize()))
            .collect();
        Self {
            ours: Bvh::build(items(&boxes)),
            other: Other::build(&mut shapes),
            boxes,
            shapes,
            probes,
            rays,
        }
    }

    fn boxes_ours(&self) -> usize {
        let mut count = 0;
        for probe in &self.probes {
            self.ours.visit_aabb(probe, &mut |_| {
                count += 1;
                ControlFlow::Continue(())
            });
        }
        count
    }

    fn boxes_other(&self) -> usize {
        let each = self.probes.iter().map(boxed);
        each.map(|p| self.other.traverse(&p, &self.shapes).len())
            .sum()
    }

    fn rays_ours(&self) -> usize {
        let mut count = 0;
        for (origin, direction) in &self.rays {
            let ray = Ray3 {
                origin: Point3::from(*origin),
                direction: *direction,
            };
            self.ours.visit_ray(&ray, &mut |_| {
                count += 1;
                ControlFlow::Continue(())
            });
        }
        count
    }

    fn rays_other(&self) -> usize {
        let each = self.rays.iter();
        each.map(|(o, d)| {
            let ray = Ray::new(point(*o), Vector3::new(d.x, d.y, d.z));
            self.other.traverse(&ray, &self.shapes).len()
        })
        .sum()
    }

    /// Its hits in order of distance, as ours come.
    fn sorted_rays_other(&self) -> usize {
        let each = self.rays.iter();
        each.map(|(o, d)| {
            let ray = Ray::new(point(*o), Vector3::new(d.x, d.y, d.z));
            let found = self.other.nearest_traverse_iterator(&ray, &self.shapes);
            found.count()
        })
        .sum()
    }

    /// The sum of the distances to the nearest box from each ray's origin.
    fn nearest_ours(&self) -> f64 {
        let each = self.rays.iter();
        each.map(|(o, _)| {
            let query = Aabb::from_point(Point3::from(*o));
            let found = self.ours.nearest_to(&query, |_| true);
            found.expect("a box").lower_bound
        })
        .sum()
    }

    fn nearest_other(&self) -> f64 {
        let each = self.rays.iter();
        each.map(|(o, _)| {
            let found = self.other.nearest_to(point(*o), &self.shapes);
            found.expect("a box").1
        })
        .sum()
    }

    fn pairs_ours(&self) -> usize {
        self.ours.overlap_pairs(0.0).pairs.len()
    }

    /// The other crate joins no tree with itself: each box asks for those after it.
    fn pairs_other(&self) -> usize {
        let first = self.shapes.as_ptr();
        let after = |k: usize, s: &Shape| std::ptr::from_ref(s) > first.wrapping_add(k);
        let each = self.shapes.iter().enumerate();
        each.map(|(k, s)| {
            let met = self.other.traverse(&s.bounds, &self.shapes);
            met.iter().filter(|m| after(k, m)).count()
        })
        .sum()
    }

    fn check(&self, name: &str) {
        assert_eq!(self.boxes_ours(), self.boxes_other(), "{name}: boxes");
        assert_eq!(self.rays_ours(), self.rays_other(), "{name}: rays");
        assert_eq!(
            self.rays_ours(),
            self.sorted_rays_other(),
            "{name}: sorted rays"
        );
        assert_eq!(self.pairs_ours(), self.pairs_other(), "{name}: pairs");
        let (a, b) = (self.nearest_ours(), self.nearest_other());
        assert!((a - b).abs() < 1e-9 * (1.0 + a), "{name}: {a} {b}");
    }
}

fn beside(c: &mut Criterion) {
    for (name, boxes) in sets() {
        let case = Case::new(boxes);
        case.check(name);
        let mut group = c.benchmark_group(format!("bvh/{name}"));
        group.sample_size(10);
        group.bench_function("build/ours", |b| {
            b.iter_batched(
                || items(&case.boxes),
                |items| black_box(Bvh::build(items)),
                criterion::BatchSize::LargeInput,
            );
        });
        group.bench_function("build/other", |b| {
            b.iter_batched(
                || case.shapes.clone(),
                |mut shapes| black_box(Other::build(&mut shapes)),
                criterion::BatchSize::LargeInput,
            );
        });
        group.bench_function("boxes/ours", |b| b.iter(|| black_box(case.boxes_ours())));
        group.bench_function("boxes/other", |b| b.iter(|| black_box(case.boxes_other())));
        group.bench_function("rays/ours", |b| b.iter(|| black_box(case.rays_ours())));
        group.bench_function("rays/other", |b| b.iter(|| black_box(case.rays_other())));
        group.bench_function("rays/other in order", |b| {
            b.iter(|| black_box(case.sorted_rays_other()));
        });
        group.bench_function("nearest/ours", |b| {
            b.iter(|| black_box(case.nearest_ours()))
        });
        group.bench_function("nearest/other", |b| {
            b.iter(|| black_box(case.nearest_other()))
        });
        group.bench_function("pairs/ours", |b| b.iter(|| black_box(case.pairs_ours())));
        group.bench_function("pairs/other", |b| b.iter(|| black_box(case.pairs_other())));
        group.finish();
    }
}

criterion_group!(benches, beside);
criterion_main!(benches);
