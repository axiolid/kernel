//! Where two triangles meet, exactly.

use axiolid_contracts::{Certified, GeomError, GeomResult, Sign};
use axiolid_core::{Aabb, Point2, Point3};
use axiolid_exact::{Arith, Dyadic};
use axiolid_predicates::{orient2d, orient3d};

use crate::pool::{exact, inconsistent, Homogeneous, Pool};

/// Corners of a triangle whose corners are not in line.
pub(crate) type Corners = [Point3; 3];

/// The box about three corners.
pub(crate) fn box_of([a, b, c]: Corners) -> Aabb {
    Aabb {
        min: a.min(b).min(c),
        max: a.max(b).max(c),
    }
}

/// How two triangles meet.
pub(crate) enum Meet {
    Apart,
    /// In one plane, and their insides overlap.
    Overlap,
    /// In one plane, along their sides at most.
    Beside,
    /// In a point or a segment, by points of the pool.
    At(Vec<u32>),
}

pub(crate) fn decided(certified: Certified) -> GeomResult<Sign> {
    certified
        .sign()
        .ok_or_else(|| GeomError::Degenerate("an exact sign could not be decided".into()))
}

pub(crate) const fn opposite(sign: Sign) -> Sign {
    match sign {
        Sign::Positive => Sign::Negative,
        Sign::Negative => Sign::Positive,
        _ => Sign::Zero,
    }
}

/// Which side of the plane of `t` a point is on: positive where its corners turn counter-clockwise.
pub(crate) fn side(t: &Corners, p: Point3) -> GeomResult<Sign> {
    Ok(opposite(decided(orient3d(t[0], t[1], t[2], p))?))
}

/// The point without coordinate `axis`, so that `axis` points at the viewer.
pub(crate) fn seen(p: Point3, axis: usize) -> Point2 {
    match axis {
        0 => Point2::new(p.y, p.z),
        1 => Point2::new(p.z, p.x),
        _ => Point2::new(p.x, p.y),
    }
}

/// How the corners turn, seen along `axis`.
pub(crate) fn turn(t: &Corners, axis: usize) -> GeomResult<Sign> {
    let [a, b, c] = t.map(|p| seen(p, axis));
    decided(orient2d(a, b, c))
}

/// The axis a triangle's normal leans to most among those it is not square to; `None` where its
/// corners are in line.
pub(crate) fn main_axis(t: &Corners) -> GeomResult<Option<usize>> {
    let normal = (t[1] - t[0]).cross(t[2] - t[0]).abs();
    let mut axes = [0, 1, 2];
    axes.sort_by(|&i, &j| normal[j].total_cmp(&normal[i]));
    for axis in axes {
        if turn(t, axis)? != Sign::Zero {
            return Ok(Some(axis));
        }
    }
    Ok(None)
}

/// The determinant of `orient3d`, exactly, negated: how far above the plane of `t`, in no unit.
fn height(t: &Corners, p: Point3) -> GeomResult<Dyadic> {
    let less = |q: Point3| -> GeomResult<[Dyadic; 3]> {
        Ok([
            exact(q.x)?.sub(&exact(t[0].x)?),
            exact(q.y)?.sub(&exact(t[0].y)?),
            exact(q.z)?.sub(&exact(t[0].z)?),
        ])
    };
    let (u, v, w) = (less(t[1])?, less(t[2])?, less(p)?);
    let minor = |i: usize, j: usize| u[i].mul(&v[j]).sub(&u[j].mul(&v[i]));
    Ok(minor(1, 2)
        .mul(&w[0])
        .add(&minor(2, 0).mul(&w[1]))
        .add(&minor(0, 1).mul(&w[2])))
}

/// Where the edge `a b` meets `t`, whose plane it crosses inside.
fn crossing(t: &Corners, a: Point3, b: Point3) -> GeomResult<Homogeneous<Dyadic>> {
    let (ha, hb) = (height(t, a)?, height(t, b)?);
    let along =
        |a: f64, b: f64| -> GeomResult<Dyadic> { Ok(exact(b)?.mul(&ha).sub(&exact(a)?.mul(&hb))) };
    Ok([
        along(a.x, b.x)?,
        along(a.y, b.y)?,
        along(a.z, b.z)?,
        ha.sub(&hb),
    ])
}

/// Whether the closed `t` holds `p`, a point of its plane.
pub(crate) fn holds(t: &Corners, axis: usize, p: Point3) -> GeomResult<bool> {
    let way = turn(t, axis)?;
    let p = seen(p, axis);
    for k in 0..3 {
        let (a, b) = (seen(t[k], axis), seen(t[(k + 1) % 3], axis));
        if decided(orient2d(a, b, p))? == opposite(way) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The points where the sides of `s` meet the closed `t`; `off` are its corners' sides of the plane
/// of `t`.
fn sides_through(
    s: &Corners,
    off: [Sign; 3],
    t: &Corners,
    axis: usize,
    pool: &mut Pool,
    out: &mut Vec<u32>,
) -> GeomResult<()> {
    for k in 0..3 {
        let (a, b) = (s[k], s[(k + 1) % 3]);
        if off[k] == Sign::Zero {
            if holds(t, axis, a)? {
                out.push(pool.flat(a)?);
            }
        } else if off[(k + 1) % 3] == opposite(off[k]) {
            // On one side of the line of each side, or on it.
            let mut ways = [false; 2];
            for i in 0..3 {
                match decided(orient3d(a, b, t[i], t[(i + 1) % 3]))? {
                    Sign::Positive => ways[0] = true,
                    Sign::Negative => ways[1] = true,
                    _ => {}
                }
            }
            if ways != [true, true] {
                out.push(pool.exact(crossing(t, a, b)?)?);
            }
        }
    }
    Ok(())
}

/// Whether a side of `s` has all of `t` on its outer side or on itself, both in one plane.
fn parted(s: &Corners, t: &Corners, axis: usize) -> GeomResult<bool> {
    let way = turn(s, axis)?;
    'sides: for k in 0..3 {
        let (a, b) = (seen(s[k], axis), seen(s[(k + 1) % 3], axis));
        for &p in t {
            if decided(orient2d(a, b, seen(p, axis)))? == way {
                continue 'sides;
            }
        }
        return Ok(true);
    }
    Ok(false)
}

/// Where `s` and `t` meet, whose main axes are `axes`.
pub(crate) fn meet(
    s: &Corners,
    t: &Corners,
    axes: [usize; 2],
    pool: &mut Pool,
) -> GeomResult<Meet> {
    let sides = |s: &Corners, t: &Corners| -> GeomResult<[Sign; 3]> {
        Ok([side(t, s[0])?, side(t, s[1])?, side(t, s[2])?])
    };
    let one_side = |off: [Sign; 3]| off[0] != Sign::Zero && off[1] == off[0] && off[2] == off[0];
    let of_s = sides(s, t)?;
    if one_side(of_s) {
        return Ok(Meet::Apart);
    }
    if of_s == [Sign::Zero; 3] {
        return Ok(if parted(s, t, axes[0])? || parted(t, s, axes[0])? {
            Meet::Beside
        } else {
            Meet::Overlap
        });
    }
    let of_t = sides(t, s)?;
    if one_side(of_t) {
        return Ok(Meet::Apart);
    }
    let mut at = Vec::new();
    sides_through(s, of_s, t, axes[1], pool, &mut at)?;
    sides_through(t, of_t, s, axes[0], pool, &mut at)?;
    at.sort_unstable();
    at.dedup();
    // Each is an end of what they share, which is convex and lies in a line.
    if at.len() > 2 {
        return Err(inconsistent("two triangles that meet in three points"));
    }
    Ok(if at.is_empty() {
        Meet::Apart
    } else {
        Meet::At(at)
    })
}
