//! The closed solids between two fields.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult};
use axiolid_core::{Point2, Point3};
use axiolid_exact::{Arith, Dyadic};
use axiolid_exact_arrangement::{canonical_rotation, round_ratio, VertexId};
use axiolid_mesh::{EdgeAdjacency, TriMesh};

use crate::cut::Cut;
use crate::error::HeightFieldError;
use crate::overlay::{inconsistent, HeightArrangement};
use crate::{HeightSolid, HeightSolids, PlanRegion, SolidFace};

/// Where a vertex of a solid stands.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum Level {
    Lower,
    Upper,
    /// On the outline, where the two fields have one height.
    Seam,
}

/// A solid's mesh while it is built, its vertices keyed by the snapped vertex
/// and the level.
#[derive(Default)]
struct Builder {
    mesh: TriMesh,
    faces: Vec<SolidFace>,
    vertices: HashMap<(usize, Level), u32>,
}

impl Builder {
    fn vertex(&mut self, vertex: usize, level: Level, at: Point2, z: f64) -> u32 {
        let next = self.mesh.positions.len() as u32;
        let index = *self.vertices.entry((vertex, level)).or_insert(next);
        if index == next {
            self.mesh.positions.push(Point3::new(at.x, at.y, z));
        }
        index
    }

    fn triangle(&mut self, corners: [u32; 3], face: SolidFace) {
        self.mesh.indices.extend(corners);
        self.faces.push(face);
    }
}

impl HeightArrangement {
    /// The solids between field `lower` and field `upper`, wherever the first
    /// lies strictly below the second.
    ///
    /// There is one solid per edge-connected part of the plan where that
    /// holds, in the order of the arrangement. Its boundary is the upper field
    /// seen from above, the lower one seen from below, and vertical walls
    /// where the part ends at the edge of a field's support or of the domain
    /// with the two still apart. It is closed, consistently oriented and faces
    /// outwards.
    ///
    /// # Errors
    ///
    /// [`HeightFieldError::NoSuchPair`] for an unknown field or twice the
    /// same one, a budget or cancellation refusal, and `Degenerate` if the
    /// result did not close.
    pub fn between(
        &self,
        lower: usize,
        upper: usize,
        options: &ExecutionOptions,
    ) -> Result<HeightSolids, HeightFieldError> {
        if lower == upper || lower.max(upper) >= self.field_count {
            return Err(HeightFieldError::NoSuchPair { lower, upper });
        }
        // The part of the plan each face belongs to, by its smallest face.
        let mut part: Vec<Option<usize>> = vec![None; self.faces.count()];
        for (face, part) in part.iter_mut().enumerate().skip(1) {
            if let (Some(a), Some(b)) = (self.over(face, lower), self.over(face, upper)) {
                if self.order(face, a, b)? == Ordering::Less {
                    *part = Some(face);
                }
            }
        }
        for piece in 0..self.arrangement.pieces.len() {
            let [left, right] = self.sides(piece);
            if part[left].is_some() && part[right].is_some() {
                let (a, b) = (root(&mut part, left), root(&mut part, right));
                part[a.max(b)] = Some(a.min(b));
            }
        }
        for face in 0..part.len() {
            if part[face].is_some() {
                part[face] = Some(root(&mut part, face));
            }
        }

        let bottom = |face: usize| Some((part[face]?, self.over(face, lower)?));
        let top = |face: usize| Some((part[face]?, self.over(face, upper)?));
        let changes = |a: usize, b: usize| bottom(a) != bottom(b) || top(a) != top(b);
        let mut cut = Cut::new(self, changes, options)?;
        let outlines = cut.boundaries(|face| part[face])?;
        let bottoms = cut.boundaries(bottom)?;
        let tops = cut.boundaries(top)?;
        let mut found = HeightSolids {
            solids: Vec::with_capacity(outlines.len()),
            collapsed: 0,
            snap: cut.evidence(),
        };
        // One rule for the outline, the bottom and the top, so that a vertex
        // of one on the outline is a vertex of all.
        let keep = cut.kept(
            outlines.iter().map(|(_, half_edges)| half_edges).chain(
                bottoms
                    .iter()
                    .chain(&tops)
                    .map(|(_, half_edges)| half_edges),
            ),
        )?;
        let of = |classes: &[((usize, usize), Vec<_>)], part: usize| {
            let first = classes.partition_point(|((p, _), _)| *p < part);
            let last = classes.partition_point(|((p, _), _)| *p <= part);
            first..last
        };
        for (part, outline) in &outlines {
            options.check_cancelled()?;
            if outline.is_empty() {
                found.collapsed += 1;
                continue;
            }
            let traced = cut.rings(outline, &keep, options)?;
            let (rings, regions) = &traced;
            let mut builder = Builder::default();

            // The seam: outline vertices where both fields have one height.
            let mut heights: BTreeMap<usize, [f64; 2]> = BTreeMap::new();
            for class in [&bottoms, &tops].into_iter().enumerate() {
                let (level, classes) = class;
                for ((_, piece), half_edges) in &classes[of(classes, *part)] {
                    for half_edge in half_edges {
                        for end in cut.snapped.arrangement.pieces[half_edge.piece.0].ends {
                            heights.entry(end.0).or_insert([f64::NAN; 2])[level] =
                                cut.height(end.0, *piece)?;
                        }
                    }
                }
            }
            let mut on_outline: HashMap<usize, bool> = HashMap::new();
            for vertex in rings.iter().flat_map(|ring| &ring.vertices) {
                let [a, b] = *heights.get(&vertex.0).ok_or_else(inconsistent)?;
                if a.is_nan() || b.is_nan() {
                    return Err(HeightFieldError::from(inconsistent()));
                }
                on_outline.insert(vertex.0, a == b);
            }
            let level = |vertex: usize, own: Level| {
                if on_outline.get(&vertex) == Some(&true) {
                    Level::Seam
                } else {
                    own
                }
            };

            for (classes, own) in [(&bottoms, Level::Lower), (&tops, Level::Upper)] {
                for ((_, piece), half_edges) in &classes[of(classes, *part)] {
                    let traced = cut.rings(half_edges, &keep, options)?;
                    let source = cut.source(*piece);
                    for corners in cut.fill(&traced)? {
                        let mut at = [0; 3];
                        for (at, vertex) in at.iter_mut().zip(corners) {
                            let z = cut.height(vertex, *piece)?;
                            *at = builder.vertex(vertex, level(vertex, own), cut.at(vertex)?, z);
                        }
                        // The bottom faces down.
                        let [a, b, c] = at;
                        match own {
                            Level::Lower => builder.triangle([a, c, b], SolidFace::Lower(source)),
                            _ => builder.triangle([a, b, c], SolidFace::Upper(source)),
                        }
                    }
                }
            }
            // Walls along the outline, which runs with the part on its left.
            for ring in rings {
                let count = ring.vertices.len();
                for k in 0..count {
                    let (from, to) = (ring.vertices[k].0, ring.vertices[(k + 1) % count].0);
                    let mut corner = |vertex: usize, own: Level| -> GeomResult<u32> {
                        let z = heights[&vertex][usize::from(own == Level::Upper)];
                        Ok(builder.vertex(vertex, level(vertex, own), cut.at(vertex)?, z))
                    };
                    let (a, b) = (corner(from, Level::Lower)?, corner(to, Level::Lower)?);
                    let (d, c) = (corner(from, Level::Upper)?, corner(to, Level::Upper)?);
                    if b != c {
                        builder.triangle([a, b, c], SolidFace::Wall);
                    }
                    if a != d {
                        builder.triangle([a, c, d], SolidFace::Wall);
                    }
                }
            }
            if !EdgeAdjacency::build(&builder.mesh).is_closed_two_manifold() {
                return Err(HeightFieldError::from(GeomError::Degenerate(
                    "a solid between two height fields did not close".into(),
                )));
            }
            let positions = |ring: usize| -> GeomResult<Vec<Point2>> {
                let points = rings[ring]
                    .vertices
                    .iter()
                    .map(|&VertexId(vertex)| cut.at(vertex))
                    .collect::<GeomResult<Vec<_>>>()?;
                Ok(canonical_rotation(points))
            };
            let plan = regions
                .iter()
                .map(|region| {
                    Ok(PlanRegion {
                        outer: positions(region.outer)?,
                        holes: region
                            .holes
                            .iter()
                            .map(|&hole| positions(hole))
                            .collect::<GeomResult<_>>()?,
                    })
                })
                .collect::<GeomResult<_>>()?;
            found.solids.push(HeightSolid {
                plan,
                volume: volume(&builder.mesh)?,
                mesh: builder.mesh,
                faces: builder.faces,
            });
        }
        Ok(found)
    }
}

fn root(part: &mut [Option<usize>], mut face: usize) -> usize {
    while let Some(up) = part[face].filter(|&up| up != face) {
        part[face] = part[up];
        face = up;
    }
    face
}

/// The volume a closed mesh encloses: the exact sum over its triangles,
/// rounded once.
fn volume(mesh: &TriMesh) -> GeomResult<f64> {
    let d = |p: Point3| [p.x, p.y, p.z].map(Dyadic::from_f64);
    let mut six = Dyadic::zero();
    for corners in mesh.indices.as_chunks::<3>().0 {
        let [a, b, c] = corners.map(|k| d(mesh.positions[k as usize]));
        // Twice the plan area times the sum of the heights is six times the
        // signed volume of the column below the triangle.
        let area = b[0]
            .sub(&a[0])
            .mul(&c[1].sub(&a[1]))
            .sub(&b[1].sub(&a[1]).mul(&c[0].sub(&a[0])));
        six = six.add(&area.mul(&a[2].add(&b[2]).add(&c[2])));
    }
    round_ratio(&six, &Dyadic::from_f64(6.0)).ok_or_else(inconsistent)
}
