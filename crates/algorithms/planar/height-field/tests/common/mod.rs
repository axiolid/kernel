//! Shared scenes and an independent reading of a height field.
#![allow(dead_code)]

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{Point2, Point3, Tolerance, Vec2};
use axiolid_height_field::{
    HeightArrangement, HeightDomain, HeightField, HeightFieldError, HeightLimits, PlanePatch,
};
use axiolid_mesh::TriMesh;

pub fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::new(1e-6, 1e-9).expect("a tolerance"))
}

pub fn limits() -> HeightLimits {
    HeightLimits::new(1 << 20, 1 << 28)
}

pub fn build(fields: &[HeightField<'_>]) -> Result<HeightArrangement, HeightFieldError> {
    HeightArrangement::build(fields, None, limits(), &options())
}

pub fn build_in(
    fields: &[HeightField<'_>],
    outer: &[Point2],
    holes: &[Vec<Point2>],
) -> Result<HeightArrangement, HeightFieldError> {
    let domain = HeightDomain { outer, holes };
    HeightArrangement::build(fields, Some(domain), limits(), &options())
}

pub fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

pub fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point2> {
    vec![p2(x0, y0), p2(x1, y0), p2(x1, y1), p2(x0, y1)]
}

/// The plane through `(0, 0, c)` rising by `(a, b)`, over `region`.
pub fn plane(c: f64, a: f64, b: f64, region: Vec<Point2>) -> PlanePatch {
    PlanePatch {
        origin: Point3::new(0.0, 0.0, c),
        gradient: Vec2::new(a, b),
        region,
    }
}

pub struct Lcg(pub u64);

impl Lcg {
    pub fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }

    pub fn unit(&mut self) -> f64 {
        self.next() as f64 / (1u64 << 31) as f64
    }
}

/// A jittered terrain of `cells x cells` unit cells from `(x0, y0)`, heights
/// in `[0, relief]`; every other triangle is given clockwise.
pub fn terrain(rng: &mut Lcg, cells: usize, (x0, y0): (f64, f64), relief: f64) -> TriMesh {
    let n = cells + 1;
    let mut positions = Vec::new();
    for j in 0..n {
        for i in 0..n {
            let jitter = if i == 0 || j == 0 || i == cells || j == cells {
                0.0
            } else {
                0.4
            };
            positions.push(Point3::new(
                x0 + i as f64 + jitter * (rng.unit() - 0.5),
                y0 + j as f64 + jitter * (rng.unit() - 0.5),
                relief * rng.unit(),
            ));
        }
    }
    let mut indices = Vec::new();
    for j in 0..cells {
        for i in 0..cells {
            let at = |i: usize, j: usize| (j * n + i) as u32;
            let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            if rng.next().is_multiple_of(2) {
                indices.extend([a, b, c, a, d, c]);
            } else {
                indices.extend([a, d, b, b, c, d]);
            }
        }
    }
    TriMesh::new(positions, indices)
}

/// The heights of the mesh's triangles over `(x, y)`, by barycentric
/// interpolation in `f64`: an independent reading, good to rounding, for
/// points away from every edge. `margin` is the least barycentric weight that
/// counts as inside; `None` when the point is too close to an edge to say.
pub fn read(mesh: &TriMesh, x: f64, y: f64, margin: f64) -> Option<Vec<(usize, f64)>> {
    let mut found = Vec::new();
    for (index, t) in mesh.indices.chunks(3).enumerate() {
        let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
        let area = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
        if area == 0.0 {
            continue;
        }
        let v = ((x - a.x) * (c.y - a.y) - (y - a.y) * (c.x - a.x)) / area;
        let w = ((b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x)) / area;
        let least = v.min(w).min(1.0 - v - w);
        if least > margin {
            found.push((index, a.z + v * (b.z - a.z) + w * (c.z - a.z)));
        } else if least > -margin {
            return None;
        }
    }
    Some(found)
}
