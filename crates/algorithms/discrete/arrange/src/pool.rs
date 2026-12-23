//! Exact points in space, each once.

use std::collections::HashMap;

use axiolid_contracts::{GeomError, GeomResult, Sign};
use axiolid_core::Point3;
use axiolid_exact::{Arith, Dyadic, Interval};
use axiolid_exact_arrangement::round_ratio;

/// `[x, y, z, w]` for the point `(x, y, z) / w`, `w > 0`.
pub(crate) type Homogeneous<T> = [T; 4];

pub(crate) fn exact(value: f64) -> GeomResult<Dyadic> {
    Dyadic::try_from_f64(value)
        .ok_or_else(|| GeomError::Degenerate("a coordinate overflows".into()))
}

pub(crate) fn inconsistent(what: &str) -> GeomError {
    GeomError::Degenerate(format!("the mesh arrangement is inconsistent: {what}"))
}

pub(crate) fn lift(p: Point3) -> GeomResult<Homogeneous<Dyadic>> {
    Ok([exact(p.x)?, exact(p.y)?, exact(p.z)?, exact(1.0)?])
}

pub(crate) fn enclose(p: &Homogeneous<Dyadic>) -> Homogeneous<Interval> {
    [0, 1, 2, 3].map(|k| p[k].enclosure())
}

/// A point, exactly and rounded once per coordinate.
#[derive(Debug, Clone)]
pub(crate) struct Spot {
    pub(crate) exact: Homogeneous<Dyadic>,
    pub(crate) rounded: Point3,
    /// Whether the rounded point is the exact one.
    pub(crate) flat: bool,
}

/// The points of an arrangement, found again by what they round to.
#[derive(Debug, Default)]
pub(crate) struct Pool {
    pub(crate) spots: Vec<Spot>,
    by_rounding: HashMap<[u64; 3], Vec<u32>>,
}

fn key(p: Point3) -> [u64; 3] {
    // One key for either zero.
    [p.x, p.y, p.z].map(|v| (v + 0.0).to_bits())
}

impl Pool {
    pub(crate) fn flat(&mut self, p: Point3) -> GeomResult<u32> {
        let slot = self.by_rounding.entry(key(p)).or_default();
        if let Some(&id) = slot.iter().find(|&&id| self.spots[id as usize].flat) {
            return Ok(id);
        }
        let id = self.spots.len() as u32;
        slot.push(id);
        self.spots.push(Spot {
            exact: lift(p)?,
            rounded: p,
            flat: true,
        });
        Ok(id)
    }

    /// The point of homogeneous coordinates whose weight is not zero.
    pub(crate) fn exact(&mut self, mut p: Homogeneous<Dyadic>) -> GeomResult<u32> {
        match p[3].sign() {
            Some(Sign::Positive) => {}
            Some(Sign::Negative) => p = p.map(|v| v.neg()),
            _ => return Err(inconsistent("a point at infinity")),
        }
        let mut rounded = Point3::ZERO;
        let mut flat = true;
        for k in 0..3 {
            let value = round_ratio(&p[k], &p[3])
                .ok_or_else(|| GeomError::Degenerate("a crossing overflows".into()))?;
            rounded[k] = value;
            flat &= exact(value)?.mul(&p[3]) == p[k];
        }
        if flat {
            return self.flat(rounded);
        }
        let slot = self.by_rounding.entry(key(rounded)).or_default();
        for &id in slot.iter() {
            let other = &self.spots[id as usize];
            let same = |k: usize| other.exact[k].mul(&p[3]) == p[k].mul(&other.exact[3]);
            if !other.flat && (0..3).all(same) {
                return Ok(id);
            }
        }
        let id = self.spots.len() as u32;
        slot.push(id);
        self.spots.push(Spot {
            exact: p,
            rounded,
            flat,
        });
        Ok(id)
    }
}
