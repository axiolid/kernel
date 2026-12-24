//! Meshes whose surface is known by construction, for the topology and homotopy suites.
#![allow(dead_code)]

use std::collections::{BTreeMap, BTreeSet};

use axiolid_core::Point3;
use axiolid_mesh::TriMesh;

/// Welds integer points into indexed positions.
#[derive(Default)]
struct Builder {
    index: BTreeMap<[i64; 3], u32>,
    positions: Vec<Point3>,
    indices: Vec<u32>,
}

impl Builder {
    fn vertex(&mut self, p: [i64; 3]) -> u32 {
        let next = self.positions.len() as u32;
        *self.index.entry(p).or_insert_with(|| {
            self.positions
                .push(Point3::new(p[0] as f64, p[1] as f64, p[2] as f64));
            next
        })
    }

    /// A quad as two triangles, wound `a b c d`.
    fn quad(&mut self, corners: [[i64; 3]; 4]) {
        let [a, b, c, d] = corners.map(|p| self.vertex(p));
        self.indices.extend_from_slice(&[a, b, c, a, c, d]);
    }

    fn finish(self) -> TriMesh {
        TriMesh::new(self.positions, self.indices)
    }
}

/// The outward boundary of a set of unit voxels.
pub fn voxels(cells: &[[i64; 3]]) -> TriMesh {
    let set: BTreeSet<[i64; 3]> = cells.iter().copied().collect();
    let mut b = Builder::default();
    for &cell in cells {
        for axis in 0..3 {
            let (u, w) = ((axis + 1) % 3, (axis + 2) % 3);
            for high in [false, true] {
                let mut neighbour = cell;
                neighbour[axis] += if high { 1 } else { -1 };
                if set.contains(&neighbour) {
                    continue;
                }
                let mut base = cell;
                if high {
                    base[axis] += 1;
                }
                let at = |du: i64, dw: i64| {
                    let mut p = base;
                    p[u] += du;
                    p[w] += dw;
                    p
                };
                // e_u x e_w = e_axis, so this order faces +axis.
                let mut corners = [at(0, 0), at(1, 0), at(1, 1), at(0, 1)];
                if !high {
                    corners.reverse();
                }
                b.quad(corners);
            }
        }
    }
    b.finish()
}

/// A flat mesh over unit squares of the plane z = 0.
pub fn pixels(cells: &[[i64; 2]]) -> TriMesh {
    let mut b = Builder::default();
    for &[x, y] in cells {
        b.quad([[x, y, 0], [x + 1, y, 0], [x + 1, y + 1, 0], [x, y + 1, 0]]);
    }
    b.finish()
}

/// A grid of `n x m` quads with the sides glued: `twist_u` glues the right
/// edge to the left one reversed (a Möbius band), `close_v` glues the top
/// to the bottom. Positions are placeholders; only the gluing matters.
pub fn glued_grid(n: u32, m: u32, twist_u: bool, close_v: bool) -> TriMesh {
    let rows = if close_v { m } else { m + 1 };
    let vertex = |i: u32, j: u32| -> u32 {
        let (mut i, mut j) = (i, j);
        if close_v {
            j %= m;
        }
        if i == n {
            i = 0;
            if twist_u {
                j = if close_v { (m - j) % m } else { m - j };
            }
        }
        j * n + i
    };
    let positions = (0..n * rows)
        .map(|k| Point3::new(f64::from(k % n), f64::from(k / n), 0.0))
        .collect();
    let mut indices = Vec::new();
    for i in 0..n {
        for j in 0..m {
            let (a, b, c, d) = (
                vertex(i, j),
                vertex(i + 1, j),
                vertex(i + 1, j + 1),
                vertex(i, j + 1),
            );
            indices.extend_from_slice(&[a, b, c, a, c, d]);
        }
    }
    TriMesh::new(positions, indices)
}

/// A ring of voxels around `holes` missing cells of a `w x 3` slab.
pub fn slab_with_holes(w: i64, holes: &[i64]) -> TriMesh {
    let mut cells = Vec::new();
    for x in 0..w {
        for y in 0..3 {
            if !(y == 1 && holes.contains(&x)) {
                cells.push([x, y, 0]);
            }
        }
    }
    voxels(&cells)
}

/// The 6-vertex, 10-triangle minimal triangulation of the real projective
/// plane: the icosahedron's faces and vertices, identified with their
/// antipodes (a hemi-icosahedron). Closed and non-orientable, `chi = 1`.
pub fn projective_plane() -> TriMesh {
    let mut b = Builder::default();
    // Positions are placeholders (a regular pentagon's five vertices plus
    // its centre); only the face/vertex incidence matters.
    let p = |i: i64| -> [i64; 3] {
        if i == 5 {
            [0, 0, 1]
        } else {
            [i, i * i % 5, 0]
        }
    };
    let faces: [[i64; 3]; 10] = [
        [0, 1, 4],
        [0, 1, 5],
        [0, 2, 3],
        [0, 2, 4],
        [0, 3, 5],
        [1, 2, 3],
        [1, 2, 5],
        [1, 3, 4],
        [2, 4, 5],
        [3, 4, 5],
    ];
    for [x, y, z] in faces {
        let [a, c, d] = [p(x), p(y), p(z)];
        let (a, c, d) = (b.vertex(a), b.vertex(c), b.vertex(d));
        b.indices.extend_from_slice(&[a, c, d]);
    }
    b.finish()
}
