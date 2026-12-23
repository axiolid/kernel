//! Meshes read off an arrangement.

use std::collections::HashMap;

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult};
use axiolid_core::{Aabb, Point3, Vec3};
use axiolid_exact_arrangement::PairBudget;
use axiolid_mesh::TriMesh;

use crate::build::edges;
use crate::{CellView, Cover, MeshArrangement};

/// A mesh made of cells.
#[derive(Debug, Clone, PartialEq)]
pub struct Extracted {
    /// The mesh; corners at one place are one.
    pub mesh: TriMesh,
    /// Per triangle one of the input that covers it: its mesh and its number there.
    pub sources: Vec<[u32; 2]>,
    /// The cells left out because corners rounded to one place.
    pub collapsed: usize,
}

/// Where a cell of one mesh lies to another, closed one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Place {
    /// With the solid on both sides.
    Inside,
    /// With the solid on neither side.
    Outside,
    /// On its surface, facing the way it faces.
    With,
    /// On its surface, facing the other way.
    Against,
}

/// What [`clip`] keeps.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Side {
    /// What lies in the solid, with what lies on its surface.
    Inside,
    /// What lies out of the solid, without what lies on its surface.
    Outside,
}

impl MeshArrangement {
    fn gather(&self, cells: impl Iterator<Item = ([u32; 3], Cover)>) -> Extracted {
        let mut places: HashMap<[u64; 3], u32> = HashMap::new();
        let mut out = Extracted {
            mesh: TriMesh::new(Vec::new(), Vec::new()),
            sources: Vec::new(),
            collapsed: 0,
        };
        for (corners, cover) in cells {
            let at = corners.map(|id| self.points[id as usize]);
            if at[0] == at[1] || at[1] == at[2] || at[2] == at[0] {
                out.collapsed += 1;
                continue;
            }
            for p in at {
                let positions = &mut out.mesh.positions;
                let index = *places
                    .entry([p.x, p.y, p.z].map(|v| (v + 0.0).to_bits()))
                    .or_insert_with(|| {
                        positions.push(p);
                        positions.len() as u32 - 1
                    });
                out.mesh.indices.push(index);
            }
            out.sources.push([cover.mesh, cover.triangle]);
        }
        out
    }

    /// The closed surface about the points whose winding numbers, one per mesh, `inside` picks,
    /// turning counter-clockwise from outside.
    ///
    /// The union of two solids is `|w| w[0] > 0 || w[1] > 0`, their difference
    /// `|w| w[0] > 0 && w[1] <= 0`. Every mesh must be closed, and `inside` false for points no mesh
    /// winds round. Solids that touch along an edge leave an edge with four triangles.
    pub fn solid(&self, inside: impl Fn(&[i32]) -> bool) -> Extracted {
        self.gather(self.cells().filter_map(|cell| {
            let [a, b, c] = cell.corners;
            // The triangle named is one that faces the same way, if there is one.
            let cover = |up: bool| {
                let same = cell.covers.iter().find(|cover| cover.up == up);
                *same.unwrap_or(&cell.covers[0])
            };
            match (inside(cell.above), inside(cell.below)) {
                (false, true) => Some(([a, b, c], cover(true))),
                (true, false) => Some(([a, c, b], cover(false))),
                _ => None,
            }
        }))
    }

    /// The part of one mesh whose cells `keep` picks, each triangle turning as it did. A cell two
    /// triangles of the mesh cover comes twice.
    pub fn part(&self, mesh: u32, keep: impl Fn(CellView<'_>, Cover) -> bool) -> Extracted {
        self.gather(self.cells().flat_map(|cell| {
            let own = cell.covers.iter().filter(|cover| cover.mesh == mesh);
            let kept = own.filter(|&&cover| keep(cell, cover));
            let [a, b, c] = cell.corners;
            kept.map(move |&cover| (if cover.up { [a, b, c] } else { [a, c, b] }, cover))
                .collect::<Vec<_>>()
        }))
    }

    /// One mesh taken apart: the parts of it that hang together over edges no other mesh runs along,
    /// in the order of their first triangles.
    #[must_use]
    pub fn pieces(&self, mesh: u32) -> Vec<Extracted> {
        let own = |k: u32| self.cells[k as usize].covers.iter().any(|c| c.mesh == mesh);
        // The other meshes over a cell: a mesh in the plane of this one cuts it along its outline.
        let others = |k: u32| {
            let covers = self.cells[k as usize].covers.iter();
            let mut all: Vec<u32> = covers.map(|c| c.mesh).filter(|&m| m != mesh).collect();
            all.sort_unstable();
            all.dedup();
            all
        };
        let edges = edges(&self.cells);
        let mut group = vec![u32::MAX; self.cells.len()];
        let mut count = 0;
        for start in 0..self.cells.len() as u32 {
            if group[start as usize] != u32::MAX || !own(start) {
                continue;
            }
            group[start as usize] = count;
            let mut pending = vec![start];
            while let Some(k) = pending.pop() {
                let corners = self.cells[k as usize].corners;
                let mine = others(k);
                for i in 0..3 {
                    let (a, b) = (corners[i], corners[(i + 1) % 3]);
                    let there = &edges[&[a.min(b), a.max(b)]];
                    if there.iter().any(|&(q, _)| others(q) != mine) {
                        continue;
                    }
                    for &(q, _) in there {
                        if group[q as usize] == u32::MAX && own(q) {
                            group[q as usize] = count;
                            pending.push(q);
                        }
                    }
                }
            }
            count += 1;
        }
        (0..count)
            .map(|which| {
                let cells = self.cells().zip(&group).filter(|(_, g)| **g == which);
                self.gather(cells.flat_map(|(cell, _)| {
                    let [a, b, c] = cell.corners;
                    let own = cell.covers.iter().filter(|cover| cover.mesh == mesh);
                    own.map(move |&cover| (if cover.up { [a, b, c] } else { [a, c, b] }, cover))
                }))
            })
            .collect()
    }
}

impl CellView<'_> {
    /// Where the cell, facing as `cover` does, lies to the closed mesh `solid`.
    #[must_use]
    pub fn place(&self, cover: Cover, solid: u32) -> Place {
        let (above, below) = (
            self.above[solid as usize] > 0,
            self.below[solid as usize] > 0,
        );
        match (above, below) {
            (true, true) => Place::Inside,
            (false, false) => Place::Outside,
            // It faces out where the solid lies behind it.
            (_, behind) if behind == cover.up => Place::With,
            _ => Place::Against,
        }
    }
}

/// Take `mesh` apart along `cutter`, either open or closed. A cutter that ends inside the mesh cuts
/// as far as it reaches, which may leave the mesh in one piece.
///
/// # Errors
///
/// As [`MeshArrangement::new`].
pub fn split(
    mesh: &TriMesh,
    cutter: &TriMesh,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> GeomResult<Vec<Extracted>> {
    Ok(MeshArrangement::new(&[mesh, cutter], budget, options)?.pieces(0))
}

/// The part of `mesh`, open or closed, on one side of the surface of the closed `solid`. The cut is
/// left open: [`MeshArrangement::solid`] closes it.
///
/// # Errors
///
/// As [`MeshArrangement::new`], and refuses a `solid` with a boundary.
pub fn clip(
    mesh: &TriMesh,
    solid: &TriMesh,
    side: Side,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> GeomResult<Extracted> {
    closed(solid)?;
    let all = MeshArrangement::new(&[mesh, solid], budget, options)?;
    Ok(all.part(0, |cell, cover| {
        (cell.place(cover, 1) == Place::Outside) == (side == Side::Outside)
    }))
}

/// `mesh` without its self-intersections: the closed surface about the points it winds round at
/// least once. Where a solid overlaps itself the overlap counts once, and a part that is turned
/// inside out goes.
///
/// # Errors
///
/// As [`MeshArrangement::new`], and refuses a mesh with a boundary.
pub fn resolve(
    mesh: &TriMesh,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> GeomResult<Extracted> {
    closed(mesh)?;
    Ok(MeshArrangement::new(&[mesh], budget, options)?.solid(|w| w[0] > 0))
}

/// Refuse a mesh whose triangles' sides do not cancel, by their corners' places.
fn closed(mesh: &TriMesh) -> GeomResult<()> {
    let place = |k: u32| {
        let p = mesh
            .positions
            .get(k as usize)
            .copied()
            .unwrap_or(Point3::NAN);
        [p.x, p.y, p.z].map(|v| (v + 0.0).to_bits())
    };
    let mut sides: HashMap<[[u64; 3]; 2], i64> = HashMap::new();
    for t in mesh.indices.as_chunks::<3>().0 {
        let t = [place(t[0]), place(t[1]), place(t[2])];
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            if a < b {
                *sides.entry([a, b]).or_default() += 1;
            } else if b < a {
                *sides.entry([b, a]).or_default() -= 1;
            }
        }
    }
    if sides.values().any(|&n| n != 0) {
        return Err(GeomError::NotManifold(
            "a mesh taken as a solid has a boundary".into(),
        ));
    }
    Ok(())
}

/// A tetrahedron that has in it all of `about` on the side of a plane that `normal` points away
/// from: [`clip`] and [`split`] take it for the half-space.
///
/// Its face in the plane is as near to it as the coordinates of three points far apart, rounded,
/// allow.
///
/// # Errors
///
/// Refuses what is not finite and a normal without length.
pub fn half_space(through: Point3, normal: Vec3, about: &Aabb) -> GeomResult<TriMesh> {
    let normal = normal
        .try_normalize()
        .filter(|_| through.is_finite() && about.min.is_finite() && about.max.is_finite())
        .ok_or_else(|| GeomError::InvalidInput("a plane needs a point and a direction".into()))?;
    let middle = about.min.midpoint(about.max);
    let reach = about.min.distance(about.max) + middle.distance(through) + f64::MIN_POSITIVE;
    let at = middle - normal * (middle - through).dot(normal);
    let (u, v) = normal.any_orthonormal_pair();
    // A triangle whose circle within has the radius `r`, over a corner far below its middle.
    let r = 4.0 * reach;
    let corner = |x: f64, y: f64| at + u * (x * r) + v * (y * r);
    let positions = vec![
        corner(-2.0, -1.0),
        corner(2.0, -1.0),
        corner(0.0, 3.0),
        at - normal * (8.0 * r),
    ];
    // `u`, `v` and the normal are right-handed or not, by the pair.
    let up = u.cross(v).dot(normal) > 0.0;
    let faces = [[0, 1, 2], [1, 0, 3], [2, 1, 3], [0, 2, 3]];
    let turned = |[a, b, c]: [u32; 3]| if up { [a, b, c] } else { [a, c, b] };
    Ok(TriMesh::new(
        positions,
        faces.into_iter().flat_map(turned).collect(),
    ))
}
