//! A triangulation of exact points in the plane that keeps given edges.
//!
//! Its triangles are held as directed edges, each naming the corner across. Every decision that
//! makes it valid is an exact turn; which of two diagonals stays, where either may, goes by the
//! triangles' shapes in rounded numbers and only so far as each swap makes the worse one better, so
//! that it ends.

use std::collections::{HashMap, HashSet};

use axiolid_contracts::{GeomResult, Sign};
use axiolid_core::Point2;
use axiolid_exact_arrangement::{ExactPoints, PointId};

use crate::pool::inconsistent;

pub(crate) struct Planar<'a> {
    points: &'a ExactPoints,
    /// The corner across each directed edge, the triangle on its left.
    across: HashMap<(PointId, PointId), PointId>,
    fixed: HashSet<(PointId, PointId)>,
    last: (PointId, PointId),
}

/// Where a point lies.
enum Found {
    Corner,
    Edge(PointId, PointId),
    Inside(PointId, PointId, PointId),
}

fn sorted(a: PointId, b: PointId) -> (PointId, PointId) {
    (a.min(b), a.max(b))
}

impl<'a> Planar<'a> {
    /// One triangle, counter-clockwise.
    pub(crate) fn new(points: &'a ExactPoints, [a, b, c]: [PointId; 3]) -> Self {
        let mut one = Self {
            points,
            across: HashMap::new(),
            fixed: HashSet::new(),
            last: (a, b),
        };
        one.add(a, b, c);
        one
    }

    fn turn(&self, a: PointId, b: PointId, c: PointId) -> GeomResult<Sign> {
        self.points.orient(a, b, c)
    }

    fn left(&self, a: PointId, b: PointId, c: PointId) -> GeomResult<bool> {
        Ok(self.turn(a, b, c)? == Sign::Positive)
    }

    fn add(&mut self, a: PointId, b: PointId, c: PointId) {
        for (p, q, r) in [(a, b, c), (b, c, a), (c, a, b)] {
            self.across.insert((p, q), r);
        }
        self.last = (a, b);
    }

    /// The triangles, each from its first corner, in order.
    pub(crate) fn triangles(&self) -> Vec<[PointId; 3]> {
        let mut out: Vec<[PointId; 3]> = self
            .across
            .iter()
            .filter(|(&(a, b), &c)| a < b && a < c)
            .map(|(&(a, b), &c)| [a, b, c])
            .collect();
        out.sort_unstable();
        out
    }

    fn locate(&self, p: PointId) -> GeomResult<Found> {
        let (mut a, mut b) = self.last;
        // A walk may go round in circles where triangles are bad: then all are asked.
        for _ in 0..4 * self.across.len() + 4 {
            let c = self.across[&(a, b)];
            let turns = [
                self.turn(a, b, p)?,
                self.turn(b, c, p)?,
                self.turn(c, a, p)?,
            ];
            let edges = [(a, b), (b, c), (c, a)];
            if let Some(found) = self.held([a, b, c], turns, p)? {
                return Ok(found);
            }
            let beyond = (0..3).find(|&k| {
                turns[k] == Sign::Negative && self.across.contains_key(&(edges[k].1, edges[k].0))
            });
            let Some(k) = beyond else {
                break;
            };
            (a, b) = (edges[k].1, edges[k].0);
        }
        for [a, b, c] in self.triangles() {
            let turns = [
                self.turn(a, b, p)?,
                self.turn(b, c, p)?,
                self.turn(c, a, p)?,
            ];
            if let Some(found) = self.held([a, b, c], turns, p)? {
                return Ok(found);
            }
        }
        Err(inconsistent("a point outside its triangles"))
    }

    fn held(
        &self,
        [a, b, c]: [PointId; 3],
        turns: [Sign; 3],
        p: PointId,
    ) -> GeomResult<Option<Found>> {
        if turns.contains(&Sign::Negative) {
            return Ok(None);
        }
        for corner in [a, b, c] {
            if self.points.same(corner, p)? {
                return Ok(Some(Found::Corner));
            }
        }
        Ok(Some(match turns.iter().position(|&t| t == Sign::Zero) {
            Some(0) => Found::Edge(a, b),
            Some(1) => Found::Edge(b, c),
            Some(_) => Found::Edge(c, a),
            None => Found::Inside(a, b, c),
        }))
    }

    /// Make `p` a corner. One that is there already is left.
    pub(crate) fn insert(&mut self, p: PointId) -> GeomResult<()> {
        let ring = match self.locate(p)? {
            Found::Corner => return Ok(()),
            Found::Inside(a, b, c) => vec![(a, b), (b, c), (c, a)],
            Found::Edge(a, b) => {
                let c = self.across[&(a, b)];
                let mut ring = vec![(b, c), (c, a)];
                self.across.remove(&(a, b));
                if let Some(d) = self.across.remove(&(b, a)) {
                    ring.extend([(a, d), (d, b)]);
                }
                ring
            }
        };
        for &(a, b) in &ring {
            self.add(a, b, p);
        }
        self.improve(ring)
    }

    /// How even a triangle is, in rounded numbers: one number from whichever corner it is given, or
    /// swaps could go round for ever.
    fn shape(&self, mut corners: [PointId; 3]) -> f64 {
        let first = (0..3).min_by_key(|&k| corners[k]).unwrap_or(0);
        corners.rotate_left(first);
        let [a, b, c] = corners.map(|p| {
            let [x0, y0, x1, y1] = self.points.bounds(p);
            Point2::new(0.5 * (x0 + x1), 0.5 * (y0 + y1))
        });
        let sides = (b - a).length_squared() + (c - b).length_squared() + (a - c).length_squared();
        (b - a).perp_dot(c - a) / sides
    }

    /// Swap `a b` for the diagonal across it, if the quadrangle about it allows that.
    fn swap(&mut self, a: PointId, b: PointId) -> GeomResult<Option<(PointId, PointId)>> {
        let (Some(&c), Some(&d)) = (self.across.get(&(a, b)), self.across.get(&(b, a))) else {
            return Ok(None);
        };
        if !(self.left(a, d, c)? && self.left(d, b, c)?) {
            return Ok(None);
        }
        self.across.remove(&(a, b));
        self.across.remove(&(b, a));
        self.add(a, d, c);
        self.add(d, b, c);
        Ok(Some((c, d)))
    }

    fn improve(&mut self, mut pending: Vec<(PointId, PointId)>) -> GeomResult<()> {
        while let Some((a, b)) = pending.pop() {
            if self.fixed.contains(&sorted(a, b)) {
                continue;
            }
            let (Some(&c), Some(&d)) = (self.across.get(&(a, b)), self.across.get(&(b, a))) else {
                continue;
            };
            let now = self.shape([a, b, c]).min(self.shape([b, a, d]));
            let then = self.shape([a, d, c]).min(self.shape([d, b, c]));
            if then > now && self.swap(a, b)?.is_some() {
                pending.extend([(a, d), (d, b), (b, c), (c, a)]);
            }
        }
        Ok(())
    }

    /// Whether `a b` and `c d` cross inside both.
    fn cross(&self, (a, b): (PointId, PointId), (c, d): (PointId, PointId)) -> GeomResult<bool> {
        let apart = |s: Sign, t: Sign| s != Sign::Zero && t != Sign::Zero && s != t;
        Ok(apart(self.turn(a, b, c)?, self.turn(a, b, d)?)
            && apart(self.turn(c, d, a)?, self.turn(c, d, b)?))
    }

    /// Make the corners `from` and `to` ends of an edge, which stays. No corner lies on it, and it
    /// crosses no other such edge.
    pub(crate) fn fix(&mut self, from: PointId, to: PointId) -> GeomResult<()> {
        self.fixed.insert(sorted(from, to));
        if self.across.contains_key(&(from, to)) || self.across.contains_key(&(to, from)) {
            return Ok(());
        }
        // The edges it crosses, from the first corner on.
        let mut first = None;
        for (&(a, b), &c) in &self.across {
            if c == from && self.cross((a, b), (from, to))? {
                first = Some((a, b));
                break;
            }
        }
        let mut at = first.ok_or_else(|| inconsistent("an edge that leaves no corner"))?;
        let mut crossed = std::collections::VecDeque::new();
        loop {
            crossed.push_back(at);
            let (a, b) = at;
            let next = *self
                .across
                .get(&(b, a))
                .ok_or_else(|| inconsistent("an edge that leaves the triangles"))?;
            if next == to {
                break;
            }
            // `a b` runs with `from` on its left, so the next triangle's corner is across `b a`.
            at = if self.cross((a, next), (from, to))? {
                (a, next)
            } else {
                (next, b)
            };
        }
        // Swap them away, each when the quadrangle about it is convex (Sloan 1993).
        let mut left = 64 + 4 * crossed.len() * crossed.len();
        let mut swapped = Vec::new();
        while let Some((a, b)) = crossed.pop_front() {
            left = left
                .checked_sub(1)
                .ok_or_else(|| inconsistent("an edge that cannot be made"))?;
            match self.swap(a, b)? {
                None => crossed.push_back((a, b)),
                Some((c, d)) => {
                    let ends = [from, to];
                    if !ends.contains(&c) && !ends.contains(&d) && self.cross((c, d), (from, to))? {
                        crossed.push_back((c, d));
                    } else {
                        swapped.push((c, d));
                    }
                }
            }
        }
        self.improve(swapped)
    }
}
