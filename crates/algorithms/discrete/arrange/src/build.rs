//! From triangles to cells.

use std::collections::{BTreeMap, HashMap};

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult, Sign};
use axiolid_core::Point2;
use axiolid_exact::Arith;
use axiolid_exact_arrangement::{arrange, ExactPoints, PairBudget, PointId, Segment};
use axiolid_mesh::TriMesh;
use axiolid_spatial::{Bvh, SpatialItem};

use crate::pairs::{box_of, holds, main_axis, meet, seen, side, turn, Meet};
use crate::planar::Planar;
use crate::pool::{exact, inconsistent, Homogeneous, Pool};
use crate::winding::{beyond, inside};
use crate::{Cell, Cover, MeshArrangement, Triangle};

/// What cuts one triangle, by points of the pool.
#[derive(Debug, Clone, Default)]
struct Cuts {
    along: Vec<[u32; 2]>,
    at: Vec<u32>,
}

/// The triangles that have an inside, and how many have none.
fn read(meshes: &[&TriMesh], pool: &mut Pool) -> GeomResult<(Vec<Triangle>, usize)> {
    let mut triangles = Vec::new();
    let mut flat = 0;
    for (mesh, source) in meshes.iter().enumerate() {
        if source.indices.len() % 3 != 0 {
            return Err(GeomError::InvalidInput(format!(
                "mesh {mesh} has a triangle with too few corners"
            )));
        }
        for (index, corners) in source.indices.as_chunks::<3>().0.iter().enumerate() {
            let mut at = [axiolid_core::Point3::ZERO; 3];
            for (at, &corner) in at.iter_mut().zip(corners) {
                *at = *source.positions.get(corner as usize).ok_or_else(|| {
                    GeomError::InvalidInput(format!(
                        "mesh {mesh} names corner {corner}, which it has not"
                    ))
                })?;
                // One zero, so that equal coordinates are the same.
                *at += axiolid_core::Vec3::ZERO;
                if !at.is_finite() {
                    return Err(GeomError::InvalidInput(format!(
                        "corner {corner} of mesh {mesh} is not finite"
                    )));
                }
            }
            let Some(axis) = main_axis(&at)? else {
                flat += 1;
                continue;
            };
            triangles.push(Triangle {
                corners: at,
                ids: [pool.flat(at[0])?, pool.flat(at[1])?, pool.flat(at[2])?],
                axis,
                mesh: mesh as u32,
                index: index as u32,
            });
        }
    }
    Ok((triangles, flat))
}

fn root(parent: &mut [u32], mut k: u32) -> u32 {
    while parent[k as usize] != k {
        parent[k as usize] = parent[parent[k as usize] as usize];
        k = parent[k as usize];
    }
    k
}

/// Cut every triangle where it meets another, and gather those that overlap in one plane.
fn cut(
    triangles: &[Triangle],
    tree: &Bvh<u32>,
    pool: &mut Pool,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> GeomResult<(Vec<Cuts>, Vec<Vec<u32>>)> {
    let mut cuts = vec![Cuts::default(); triangles.len()];
    let mut parent: Vec<u32> = (0..triangles.len() as u32).collect();
    let pairs = tree.overlap_pairs(0.0).pairs;
    budget.charge(pairs.len())?;
    for (step, pair) in pairs.iter().enumerate() {
        if step % 1024 == 0 {
            options.check_cancelled()?;
        }
        let (i, j) = (pair.a as usize, pair.b as usize);
        let (s, t) = (&triangles[i], &triangles[j]);
        // Two that share a side and lie in two planes meet there only.
        let mut apex = t
            .ids
            .iter()
            .zip(t.corners)
            .filter(|(id, _)| !s.ids.contains(id));
        if let (Some((_, apex)), None) = (apex.next(), apex.next()) {
            if side(&s.corners, apex)? != Sign::Zero {
                continue;
            }
        }
        match meet(&s.corners, &t.corners, [s.axis, t.axis], pool)? {
            Meet::Apart => {}
            Meet::Overlap => {
                let (a, b) = (root(&mut parent, pair.a), root(&mut parent, pair.b));
                parent[a.max(b) as usize] = a.min(b);
            }
            Meet::Beside => {
                for (own, other, k) in [(s, t, i), (t, s, j)] {
                    for (&id, corner) in other.ids.iter().zip(other.corners) {
                        if !own.ids.contains(&id) && holds(&own.corners, own.axis, corner)? {
                            cuts[k].at.push(id);
                        }
                    }
                }
            }
            Meet::At(points) => {
                for (own, k) in [(s, i), (t, j)] {
                    match points[..] {
                        [a, b] if own.ids.contains(&a) && own.ids.contains(&b) => {}
                        [a, b] => cuts[k].along.push([a, b]),
                        [a] if !own.ids.contains(&a) => cuts[k].at.push(a),
                        _ => {}
                    }
                }
            }
        }
    }
    let mut groups: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for k in 0..triangles.len() as u32 {
        groups.entry(root(&mut parent, k)).or_default().push(k);
    }
    Ok((cuts, groups.into_values().collect()))
}

/// The third coordinate of a point of the plane of `t` seen along `axis` at `[u, v, w]`.
fn raised(
    t: &Triangle,
    [u, v, w]: &[axiolid_exact::Dyadic; 3],
) -> GeomResult<Homogeneous<axiolid_exact::Dyadic>> {
    let axis = t.axis;
    let from = |p: axiolid_core::Point3, k: usize| -> GeomResult<_> {
        Ok(exact(p[k])?.sub(&exact(t.corners[0][k])?))
    };
    let normal = |k: usize| -> GeomResult<_> {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        let [_, b, c] = t.corners;
        Ok(from(b, i)?
            .mul(&from(c, j)?)
            .sub(&from(b, j)?.mul(&from(c, i)?)))
    };
    let (iu, iv) = ((axis + 1) % 3, (axis + 2) % 3);
    let (nu, nv, nt) = (normal(iu)?, normal(iv)?, normal(axis)?);
    let less = |x: &axiolid_exact::Dyadic, k: usize| -> GeomResult<_> {
        Ok(x.sub(&exact(t.corners[0][k])?.mul(w)))
    };
    // `n . (p - a) = 0`, times the weights.
    let slope = nu.mul(&less(u, iu)?).add(&nv.mul(&less(v, iv)?));
    let height = exact(t.corners[0][axis])?.mul(&nt).mul(w).sub(&slope);
    let mut out = [height.clone(), height.clone(), height, w.mul(&nt)];
    out[iu] = u.mul(&nt);
    out[iv] = v.mul(&nt);
    Ok(out)
}

/// The points of one plane, by their numbers here and in the pool.
struct Sheet {
    axis: usize,
    points: ExactPoints,
    of_pool: HashMap<u32, PointId>,
    to_pool: HashMap<PointId, u32>,
}

impl Sheet {
    fn point(&mut self, id: u32, pool: &Pool) -> GeomResult<PointId> {
        if let Some(&here) = self.of_pool.get(&id) {
            return Ok(here);
        }
        let spot = &pool.spots[id as usize];
        let here = if spot.flat {
            self.points.push_flat(seen(spot.rounded, self.axis))?
        } else {
            let (u, v) = ((self.axis + 1) % 3, (self.axis + 2) % 3);
            let p = &spot.exact;
            self.points
                .push([p[u].clone(), p[v].clone(), p[3].clone()])?
        };
        self.of_pool.insert(id, here);
        self.to_pool.insert(here, id);
        Ok(here)
    }
}

/// The cells of triangles in one plane.
fn cells(
    group: &[u32],
    triangles: &[Triangle],
    cuts: &[Cuts],
    pool: &mut Pool,
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> GeomResult<Vec<Cell>> {
    let first = &triangles[group[0] as usize];
    let axis = first.axis;
    let mut covers = Vec::with_capacity(group.len());
    for &k in group {
        let t = &triangles[k as usize];
        covers.push(Cover {
            mesh: t.mesh,
            triangle: t.index,
            up: turn(&t.corners, axis)? == Sign::Positive,
        });
    }
    let whole = |ids: [u32; 3], up: bool| if up { ids } else { [ids[0], ids[2], ids[1]] };
    if let [only] = *group {
        let own = &cuts[only as usize];
        if own.along.is_empty() && own.at.is_empty() {
            return Ok(vec![Cell {
                corners: whole(first.ids, covers[0].up),
                axis: axis as u8,
                over: vec![only],
                covers,
            }]);
        }
    }

    let mut sheet = Sheet {
        axis,
        points: ExactPoints::new(),
        of_pool: HashMap::new(),
        to_pool: HashMap::new(),
    };
    let mut segments = Vec::new();
    let mut dots = Vec::new();
    for &k in group {
        let [a, b, c] = triangles[k as usize].ids;
        let own = &cuts[k as usize];
        for [p, q] in [[a, b], [b, c], [c, a]]
            .into_iter()
            .chain(own.along.iter().copied())
        {
            segments.push(Segment {
                ends: [sheet.point(p, pool)?, sheet.point(q, pool)?],
            });
        }
        for &p in &own.at {
            dots.push(sheet.point(p, pool)?);
        }
    }
    dots.sort_unstable();
    dots.dedup();
    // A segment through a point is cut there by a second one that ends in it.
    for k in 0..segments.len() {
        let [a, b] = segments[k].ends;
        for &p in &dots {
            if p != a
                && p != b
                && sheet.points.orient(a, b, p)? == Sign::Zero
                && sheet.points.strictly_between(a, p, b)?
            {
                segments.push(Segment { ends: [a, p] });
            }
        }
    }
    let planar = arrange(&mut sheet.points, &segments, budget, 0, options)?;
    for vertex in &planar.vertices {
        if !sheet.to_pool.contains_key(&vertex.point) {
            let id = pool.exact(raised(first, sheet.points.exact(vertex.point))?)?;
            sheet.to_pool.insert(vertex.point, id);
        }
    }

    // One triangle is its own frame; several lie in a large one, whose corners stay outside.
    let mut frame = Vec::new();
    let start = if group.len() == 1 {
        let ids = whole(first.ids, covers[0].up);
        [
            sheet.of_pool[&ids[0]],
            sheet.of_pool[&ids[1]],
            sheet.of_pool[&ids[2]],
        ]
    } else {
        let corners = group.iter().flat_map(|&k| triangles[k as usize].corners);
        let bounds = corners
            .map(|p| seen(p, axis))
            .fold(None, |b: Option<(Point2, Point2)>, p| {
                Some(b.map_or((p, p), |(lo, hi)| (lo.min(p), hi.max(p))))
            });
        let (lo, hi) = bounds.ok_or_else(|| inconsistent("a plane without triangles"))?;
        let size = (hi - lo).max_element();
        for (x, y) in [(-4.0, -3.0), (4.0, -3.0), (0.0, 5.0)] {
            let at = lo + Point2::new(x, y) * size + (hi - lo) * 0.5;
            if !at.is_finite() {
                return Err(GeomError::Degenerate(
                    "a plane's triangles are too large".into(),
                ));
            }
            frame.push(sheet.points.push_flat(at)?);
        }
        [frame[0], frame[1], frame[2]]
    };
    let mut plan = Planar::new(&sheet.points, start);
    for vertex in &planar.vertices {
        plan.insert(vertex.point)?;
    }
    for &dot in &dots {
        plan.insert(dot)?;
    }
    for piece in &planar.pieces {
        let [a, b] = piece.ends.map(|v| planar.vertices[v.0].point);
        plan.fix(a, b)?;
    }

    let mut out = Vec::new();
    for corners in plan.triangles() {
        if corners.iter().any(|p| frame.contains(p)) {
            continue;
        }
        let mut over = Vec::new();
        let mut own = Vec::new();
        for (&k, cover) in group.iter().zip(&covers) {
            let ids = whole(triangles[k as usize].ids, cover.up);
            let mut held = true;
            for i in 0..3 {
                let (a, b) = (sheet.of_pool[&ids[i]], sheet.of_pool[&ids[(i + 1) % 3]]);
                for p in corners {
                    held = held && sheet.points.orient(a, b, p)? != Sign::Negative;
                }
            }
            if held {
                over.push(k);
                own.push(*cover);
            }
        }
        if !over.is_empty() {
            out.push(Cell {
                corners: corners.map(|p| sheet.to_pool[&p]),
                axis: axis as u8,
                over,
                covers: own,
            });
        }
    }
    Ok(out)
}

/// The cells at each edge, and whether each runs along it from the lower corner to the higher.
pub(crate) fn edges(cells: &[Cell]) -> HashMap<[u32; 2], Vec<(u32, bool)>> {
    let mut out: HashMap<[u32; 2], Vec<(u32, bool)>> = HashMap::with_capacity(cells.len() * 3 / 2);
    for (k, cell) in cells.iter().enumerate() {
        for i in 0..3 {
            let (a, b) = (cell.corners[i], cell.corners[(i + 1) % 3]);
            out.entry([a.min(b), a.max(b)])
                .or_default()
                .push((k as u32, a < b));
        }
    }
    out
}

pub(crate) fn build(
    meshes: &[&TriMesh],
    budget: &mut PairBudget,
    options: &ExecutionOptions,
) -> GeomResult<MeshArrangement> {
    let mut pool = Pool::default();
    let (triangles, flat) = read(meshes, &mut pool)?;
    let items = triangles.iter().enumerate().map(|(key, t)| SpatialItem {
        key: key as u32,
        bounds: box_of(t.corners),
    });
    let tree = Bvh::build(items);
    let (cuts, groups) = cut(&triangles, &tree, &mut pool, budget, options)?;
    let mut all = Vec::with_capacity(triangles.len());
    for group in &groups {
        options.check_cancelled()?;
        all.extend(cells(group, &triangles, &cuts, &mut pool, budget, options)?);
    }

    // Round one cell of each stretch no third cell touches, and over the stretch from there.
    let n = meshes.len();
    let edges = edges(&all);
    let mut above = vec![0i32; all.len() * n];
    let mut below = above.clone();
    let mut known = vec![false; all.len()];
    let mut pending = Vec::new();
    for start in 0..all.len() {
        if known[start] {
            continue;
        }
        options.check_cancelled()?;
        let cell = &all[start];
        let corners = cell.corners.map(|id| &pool.spots[id as usize].exact);
        let at = inside(corners)?;
        let past = beyond(&at, cell.axis as usize, &cell.over, &triangles, &tree, n)?;
        above[start * n..][..n].copy_from_slice(&past);
        known[start] = true;
        pending.push(start);
        while let Some(k) = pending.pop() {
            let step = |k: usize, mesh: usize| -> i32 {
                let of = all[k].covers.iter().filter(|c| c.mesh as usize == mesh);
                of.map(|c| if c.up { 1 } else { -1 }).sum()
            };
            for mesh in 0..n {
                below[k * n + mesh] = above[k * n + mesh] + step(k, mesh);
            }
            for i in 0..3 {
                let (a, b) = (all[k].corners[i], all[k].corners[(i + 1) % 3]);
                let [(p, up_p), (q, up_q)] = edges[&[a.min(b), a.max(b)]][..] else {
                    continue;
                };
                let next = if p as usize == k { q } else { p } as usize;
                if known[next] {
                    continue;
                }
                known[next] = true;
                for mesh in 0..n {
                    // Where both run the same way along it, one is seen from behind.
                    above[next * n + mesh] = if up_p == up_q {
                        below[k * n + mesh]
                    } else {
                        above[k * n + mesh]
                    };
                }
                pending.push(next);
            }
        }
    }
    Ok(MeshArrangement {
        meshes: n,
        points: pool.spots.iter().map(|spot| spot.rounded).collect(),
        cells: all,
        above,
        below,
        flat,
    })
}
