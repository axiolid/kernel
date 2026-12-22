//! The lower and upper envelope, and the curves where its field changes.

use std::collections::{BTreeMap, HashMap};

use axiolid_contracts::{ExecutionOptions, GeomResult};
use axiolid_core::Point3;
use axiolid_exact_arrangement::{HalfEdge, PieceId};
use axiolid_mesh::TriMesh;

use crate::cut::Cut;
use crate::error::HeightFieldError;
use crate::overlay::{inconsistent, HeightArrangement};
use crate::{CurveKind, Envelope, EnvelopeSurface, SwitchCurve};

impl HeightArrangement {
    /// The lowest or highest field over each face, by its piece. Fields
    /// with one plane over a face tie, and the first of them is taken.
    fn frontier(&self, which: Envelope) -> GeomResult<(Vec<Option<usize>>, usize)> {
        let mut tied = 0;
        let mut best = vec![None; self.faces.count()];
        for (face, best) in best.iter_mut().enumerate().skip(1) {
            let mut ties = false;
            for field in 0..self.field_count {
                let Some(piece) = self.over(face, field) else {
                    continue;
                };
                let Some(current) = *best else {
                    *best = Some(piece);
                    continue;
                };
                let order = self.order(face, piece, current)?;
                if order == which.wins() {
                    *best = Some(piece);
                    ties = false;
                } else {
                    ties |= order.is_eq();
                }
            }
            tied += usize::from(ties);
        }
        Ok((best, tied))
    }

    /// The lower or upper envelope of all fields.
    ///
    /// Over every point of the plan it has the height of the lowest (highest)
    /// field there. It ends where every field does. Each triangle lies on one
    /// triangle or patch of one field, which [`EnvelopeSurface::sources`]
    /// names, and faces up.
    pub fn envelope(
        &self,
        which: Envelope,
        options: &ExecutionOptions,
    ) -> Result<EnvelopeSurface, HeightFieldError> {
        let (best, tied_faces) = self.frontier(which)?;
        let mut cut = Cut::new(self, |left, right| best[left] != best[right], options)?;
        let classes = cut.boundaries(|face| best[face])?;
        let keep = cut.kept(classes.iter().map(|(_, half_edges)| half_edges))?;
        let mut mesh = TriMesh::default();
        let mut sources = Vec::new();
        // One vertex per position and height: a field that ends above another
        // leaves the surface torn there.
        let mut vertices: HashMap<(usize, u64), u32> = HashMap::new();
        for (count, (piece, half_edges)) in classes.iter().enumerate() {
            if count % 256 == 0 {
                options.check_cancelled()?;
            }
            let traced = cut.rings(half_edges, &keep, options)?;
            for corners in cut.fill(&traced)? {
                for vertex in corners {
                    let z = cut.height(vertex, *piece)?;
                    let next = mesh.positions.len() as u32;
                    let index = *vertices.entry((vertex, z.to_bits())).or_insert(next);
                    if index == next {
                        let at = cut.at(vertex)?;
                        mesh.positions.push(Point3::new(at.x, at.y, z));
                    }
                    mesh.indices.push(index);
                }
                sources.push(cut.source(*piece));
            }
        }
        let curves = cut.switches(&classes, &keep)?;
        Ok(EnvelopeSurface {
            mesh,
            sources,
            curves,
            tied_faces,
            snap: cut.evidence(),
        })
    }
}

impl Cut<'_> {
    /// The curves along which the field of a frontier changes, given the net
    /// boundary of what each piece wins.
    fn switches(
        &self,
        classes: &[(usize, Vec<HalfEdge>)],
        keep: &[bool],
    ) -> GeomResult<Vec<SwitchCurve>> {
        // The piece of a field left and right of every snapped edge.
        let mut beside: BTreeMap<PieceId, [Option<usize>; 2]> = BTreeMap::new();
        for (piece, half_edges) in classes {
            for half_edge in half_edges {
                beside.entry(half_edge.piece).or_default()[usize::from(!half_edge.forward)] =
                    Some(*piece);
            }
        }
        // Per pair of fields and kind, its pieces as directed edges with the
        // smaller field on the left.
        type Key = ([usize; 2], CurveKind);
        let mut graphs: BTreeMap<Key, BTreeMap<usize, Vec<(usize, usize)>>> = BTreeMap::new();
        for (piece, sides) in &beside {
            let [Some(left), Some(right)] = *sides else {
                continue;
            };
            let fields = [left, right].map(|piece| self.whole.pieces[piece].field);
            if fields[0] == fields[1] {
                continue;
            }
            let ends = self.snapped.arrangement.pieces[piece.0].ends;
            let mut crossing = true;
            for end in ends {
                crossing &= self.height(end.0, left)? == self.height(end.0, right)?;
            }
            let kind = if crossing {
                CurveKind::Crossing
            } else {
                CurveKind::Rim
            };
            let (fields, from, to, on) = if fields[0] < fields[1] {
                (fields, ends[0].0, ends[1].0, left)
            } else {
                ([fields[1], fields[0]], ends[1].0, ends[0].0, right)
            };
            graphs
                .entry((fields, kind))
                .or_default()
                .entry(from)
                .or_default()
                .push((to, on));
        }
        let mut curves = Vec::new();
        for ((fields, kind), mut next) in graphs {
            let mut entering: BTreeMap<usize, usize> = BTreeMap::new();
            for edges in next.values() {
                for &(to, _) in edges {
                    *entering.entry(to).or_default() += 1;
                }
            }
            let through = |vertex: usize, next: &BTreeMap<usize, Vec<(usize, usize)>>| {
                next.get(&vertex).map_or(0, Vec::len) == 1
                    && entering.get(&vertex).copied().unwrap_or(0) == 1
            };
            // Open curves start where the pieces do not simply run through;
            // what is left then are closed ones.
            let simple: Vec<(usize, bool)> = next
                .keys()
                .map(|&vertex| (vertex, through(vertex, &next)))
                .collect();
            for open in [true, false] {
                for &(start, runs_through) in &simple {
                    if runs_through == open {
                        continue;
                    }
                    while let Some(first) = next.get_mut(&start).and_then(Vec::pop) {
                        let mut path = vec![(start, first.1), first];
                        loop {
                            let at = path[path.len() - 1].0;
                            let stop = at == start
                                || simple
                                    .binary_search_by_key(&at, |&(vertex, _)| vertex)
                                    .map_or(true, |k| !simple[k].1);
                            if stop {
                                break;
                            }
                            let step = next
                                .get_mut(&at)
                                .and_then(Vec::pop)
                                .ok_or_else(inconsistent)?;
                            path.push(step);
                        }
                        let closed = path[path.len() - 1].0 == start;
                        if closed {
                            path.pop();
                        }
                        let last = path.len() - 1;
                        let mut points = Vec::with_capacity(path.len());
                        for (k, &(vertex, on)) in path.iter().enumerate() {
                            if keep[vertex] || (!closed && (k == 0 || k == last)) {
                                let at = self.at(vertex)?;
                                points.push(Point3::new(at.x, at.y, self.height(vertex, on)?));
                            }
                        }
                        curves.push(SwitchCurve {
                            fields,
                            kind,
                            points,
                            closed,
                        });
                    }
                }
            }
        }
        Ok(curves)
    }
}
