//! The input's feature lines, for vertices that slide along them.
//!
//! A line runs along protected edges from corner to corner: a corner is a
//! vertex where one, three or more protected edges meet, or where two meet
//! at more than [`TURN`]. A line without a corner is closed.

use axiolid_core::{Point3, Scalar};
use axiolid_mesh::{EdgeId, HalfedgeMesh, VertexId};

/// The sharpest turn of a line that is not a corner, and the sharpest a
/// line may be left with where vertices of it are merged: 45 degrees.
pub(super) const TURN: Scalar = core::f64::consts::FRAC_PI_4;

/// No line: the edge is not protected.
pub(super) const NONE: u32 = u32::MAX;

#[derive(Debug, Clone, Default)]
pub(super) struct Lines {
    /// Per input edge its line.
    pub(super) of: Vec<u32>,
    /// Per input vertex whether it is a corner.
    pub(super) corner: Vec<bool>,
    /// Per line the segments of the input.
    segments: Vec<Vec<[Point3; 2]>>,
}

impl Lines {
    pub(super) fn new(mesh: &HalfedgeMesh, protected: &[bool]) -> Self {
        let on = |v: VertexId| -> Vec<EdgeId> {
            let mut edges: Vec<EdgeId> = mesh
                .outgoing_halfedges(v)
                .map(|h| mesh.edge(h))
                .filter(|e| protected[e.index()])
                .collect();
            edges.sort_unstable();
            edges
        };
        let mut corner = vec![false; mesh.positions().len()];
        for v in mesh.vertices() {
            corner[v.index()] = match on(v)[..] {
                [] => false,
                [x, y] => {
                    let other = |e: EdgeId| {
                        let [a, b] = mesh.edge_vertices(e);
                        mesh.position(if a == v { b } else { a })
                    };
                    turn(other(x), mesh.position(v), other(y)) > TURN
                }
                _ => true,
            };
        }
        let mut of = vec![NONE; protected.len()];
        let mut segments = Vec::new();
        for start in mesh.edges().filter(|e| protected[e.index()]) {
            if of[start.index()] != NONE {
                continue;
            }
            let id = segments.len() as u32;
            let mut own = Vec::new();
            let mut stack = vec![start];
            of[start.index()] = id;
            while let Some(e) = stack.pop() {
                let ends = mesh.edge_vertices(e);
                own.push(ends.map(|v| mesh.position(v)));
                for v in ends.into_iter().filter(|v| !corner[v.index()]) {
                    for next in on(v) {
                        if of[next.index()] == NONE {
                            of[next.index()] = id;
                            stack.push(next);
                        }
                    }
                }
            }
            segments.push(own);
        }
        Self {
            of,
            corner,
            segments,
        }
    }

    /// The closest point of a line.
    pub(super) fn closest(&self, line: u32, point: Point3) -> Point3 {
        let mut best = (Scalar::INFINITY, point);
        for &[a, b] in &self.segments[line as usize] {
            let along = b - a;
            let part = ((point - a).dot(along) / along.length_squared()).clamp(0.0, 1.0);
            let on = a + along * part;
            let far = on.distance_squared(point);
            if far < best.0 {
                best = (far, on);
            }
        }
        best.1
    }
}

/// By how much a line turns at `at`.
pub(super) fn turn(from: Point3, at: Point3, to: Point3) -> Scalar {
    (at - from).angle_between(to - at)
}
