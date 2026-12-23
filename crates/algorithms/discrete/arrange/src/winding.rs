//! How often each mesh winds round a point beside a cell.

use axiolid_contracts::{GeomError, GeomResult, Sign};
use axiolid_core::{Aabb, Point3};
use axiolid_exact::{Arith, Dyadic};
use axiolid_exact_arrangement::round_ratio;
use axiolid_spatial::Bvh;

use crate::pairs::{box_of, opposite, seen, turn, Corners};
use crate::pool::{enclose, exact, inconsistent, Homogeneous};
use crate::Triangle;

/// A point inside a triangle of three points, off its middle, where scenes on grids line up.
pub(crate) fn inside(corners: [&Homogeneous<Dyadic>; 3]) -> GeomResult<Homogeneous<Dyadic>> {
    let weights = [exact(0.375)?, exact(0.3125)?, exact(0.3125)?];
    let [a, b, c] = corners.map(|p| &p[3]);
    let others = [b.mul(c), c.mul(a), a.mul(b)];
    let mut sum = [
        Dyadic::zero(),
        Dyadic::zero(),
        Dyadic::zero(),
        a.mul(&others[0]),
    ];
    for k in 0..3 {
        let by = weights[k].mul(&others[k]);
        for axis in 0..3 {
            sum[axis] = sum[axis].add(&corners[k][axis].mul(&by));
        }
    }
    Ok(sum)
}

/// The turn of `a b q`, seen along `axis`.
fn turn_to<T: Arith>(a: Point3, b: Point3, q: &Homogeneous<T>, axis: usize) -> Option<Sign> {
    let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
    let (a, b) = (seen(a, axis), seen(b, axis));
    let less = |k: usize, from: f64| q[k].sub(&T::from_f64(from).mul(&q[3]));
    let along = [(b.x, a.x), (b.y, a.y)].map(|(to, from)| T::from_f64(to).sub(&T::from_f64(from)));
    along[0]
        .mul(&less(v, a.y))
        .sub(&along[1].mul(&less(u, a.x)))
        .sign()
}

/// The side of the plane of `t` that `q` is on, as [`crate::pairs::side`].
fn side_of<T: Arith>(t: &Corners, q: &Homogeneous<T>) -> Option<Sign> {
    let from = |p: Point3| [0, 1, 2].map(|k| T::from_f64(p[k]).sub(&T::from_f64(t[0][k])));
    let (u, v) = (from(t[1]), from(t[2]));
    let w = [0, 1, 2].map(|k| q[k].sub(&T::from_f64(t[0][k]).mul(&q[3])));
    let minor = |i: usize, j: usize| u[i].mul(&v[j]).sub(&u[j].mul(&v[i]));
    minor(1, 2)
        .mul(&w[0])
        .add(&minor(2, 0).mul(&w[1]))
        .add(&minor(0, 1).mul(&w[2]))
        .sign()
}

fn undecided() -> GeomError {
    GeomError::Degenerate("an exact sign could not be decided".into())
}

/// How often each of `meshes` winds round the points just past `at` along `axis`, by the triangles
/// a ray that way goes out through and in through. Those `over` hold `at` themselves.
///
/// The ray leaves a hair aside, by one infinitesimal in the next axis and its square in the one
/// after, so it meets no side of a triangle; no triangle but those `over` is that near to `at`.
pub(crate) fn beyond(
    at: &Homogeneous<Dyadic>,
    axis: usize,
    over: &[u32],
    triangles: &[Triangle],
    tree: &Bvh<u32>,
    meshes: usize,
) -> GeomResult<Vec<i32>> {
    let near = enclose(at);
    let mut lo = Point3::ZERO;
    for k in 0..3 {
        lo[k] = round_ratio(&at[k], &at[3])
            .ok_or_else(|| GeomError::Degenerate("a point overflows".into()))?;
    }
    let mut hi = lo.map(f64::next_up);
    lo = lo.map(f64::next_down);
    hi[axis] = f64::MAX;
    let mut found = Vec::new();
    tree.query_aabb(&Aabb { min: lo, max: hi }, &mut found);
    let mut out = vec![0; meshes];
    'found: for index in found {
        let t = &triangles[index];
        if over.contains(&(index as u32)) {
            continue;
        }
        let bounds = box_of(t.corners);
        if !(bounds.max.cmpge(lo).all() && bounds.min.cmple(hi).all()) {
            continue;
        }
        let way = turn(&t.corners, axis)?;
        if way == Sign::Zero {
            continue;
        }
        for k in 0..3 {
            let (a, b) = (t.corners[k], t.corners[(k + 1) % 3]);
            let mut turned = turn_to(a, b, &near, axis)
                .or_else(|| turn_to(a, b, at, axis))
                .ok_or_else(undecided)?;
            if turned == Sign::Zero {
                let (a, b) = (seen(a, axis), seen(b, axis));
                let aside = a.y.total_cmp(&b.y).then(b.x.total_cmp(&a.x));
                turned = match aside {
                    core::cmp::Ordering::Greater => Sign::Positive,
                    core::cmp::Ordering::Less => Sign::Negative,
                    core::cmp::Ordering::Equal => {
                        return Err(inconsistent("a side without length"))
                    }
                };
            }
            if turned != way {
                continue 'found;
            }
        }
        let side = side_of(&t.corners, &near)
            .or_else(|| side_of(&t.corners, at))
            .ok_or_else(undecided)?;
        if side == Sign::Zero {
            return Err(inconsistent("a triangle through the inside of a cell"));
        }
        if side == opposite(way) {
            out[t.mesh as usize] += if way == Sign::Positive { 1 } else { -1 };
        }
    }
    Ok(out)
}
