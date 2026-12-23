//! Removing faces and vertices (#140).
//!
//! Taking faces out opens holes. A vertex of the structure lies on at most one, so a removal
//! that would leave a vertex between two fans of faces is refused whole: the mesh would have a
//! pinch it cannot represent.

use super::edit::{EditResult, HalfedgeEditError};
use super::{FaceId, HalfedgeMesh, VertexId, NONE};

impl HalfedgeMesh {
    /// Remove a face, which leaves a hole or widens the one beside it. An edge with no face
    /// left goes with it; a vertex with no edge left stays, isolated.
    ///
    /// The Euler characteristic falls by one where the face had neighbours all round, and
    /// changes with the edges and vertices that go otherwise.
    ///
    /// # Errors
    ///
    /// As [`HalfedgeMesh::remove_faces`].
    pub fn remove_face(&mut self, f: FaceId) -> EditResult<()> {
        self.remove_faces(&[f])
    }

    /// Remove several faces at once, as [`HalfedgeMesh::remove_face`] each. Only the mesh that
    /// is left has to be a manifold: faces can go together that could not one by one. A face
    /// named twice goes once.
    ///
    /// # Errors
    ///
    /// [`HalfedgeEditError::RemovedElement`], and [`HalfedgeEditError::WouldPinch`] naming the
    /// first vertex the faces left would meet at in more than one fan. Nothing is removed then.
    pub fn remove_faces(&mut self, faces: &[FaceId]) -> EditResult<()> {
        let mut gone = faces.to_vec();
        gone.sort_unstable();
        gone.dedup();
        for &f in &gone {
            self.require_face(f)?;
        }
        let mut corners: Vec<VertexId> = gone.iter().flat_map(|&f| self.face_vertices(f)).collect();
        corners.sort_unstable();
        corners.dedup();
        for &v in &corners {
            if self.fans_without(v, &gone) > 1 {
                return Err(HalfedgeEditError::WouldPinch { vertex: v });
            }
        }
        // Read round each corner while the links are whole.
        let around: Vec<Vec<u32>> = corners
            .iter()
            .map(|&v| self.outgoing_halfedges(v).map(|h| h.0).collect())
            .collect();
        for &f in &gone {
            let sides: Vec<u32> = self.face_halfedges(f).map(|h| h.0).collect();
            for h in sides {
                self.links[h as usize].face = NONE;
            }
            self.drop_face(f.0);
        }
        for &h in around.iter().flatten() {
            let bare = |h: u32| self.links[h as usize].face == NONE;
            if self.edge_live[(h / 2) as usize] && bare(h) && bare(h ^ 1) {
                self.drop_edge(h / 2);
            }
        }
        for (v, around) in corners.iter().zip(&around) {
            let left = |h: &&u32| self.edge_live[(**h / 2) as usize];
            let bare = |h: u32| self.links[h as usize].face == NONE;
            let out = around.iter().filter(left).copied().find(|&h| bare(h));
            let into = around.iter().filter(left).map(|h| h ^ 1).find(|&h| bare(h));
            if let (Some(into), Some(out)) = (into, out) {
                self.link(into, out);
            }
            // Every corner of a face that went lies on a hole, or on nothing.
            self.vertex_out[v.index()] = out.unwrap_or(NONE);
        }
        Ok(())
    }

    /// Remove a vertex with every face around it, which leaves a hole there. An isolated vertex
    /// just goes.
    ///
    /// # Errors
    ///
    /// As [`HalfedgeMesh::remove_faces`], for its faces.
    pub fn remove_vertex(&mut self, v: VertexId) -> EditResult<()> {
        if !self.contains_vertex(v) {
            return Err(HalfedgeEditError::RemovedElement {
                element: "vertex",
                index: v.0,
            });
        }
        let faces: Vec<FaceId> = self.vertex_faces(v).collect();
        self.remove_faces(&faces)?;
        debug_assert!(self.is_isolated(v));
        self.drop_vertex(v.0);
        Ok(())
    }

    /// How many fans the faces around `v` make without the sorted faces `gone`, one of which is
    /// there: the runs of faces left, going round, each after a gap.
    fn fans_without(&self, v: VertexId, gone: &[FaceId]) -> usize {
        let kept: Vec<bool> = self
            .outgoing_halfedges(v)
            .map(|h| {
                self.face(h)
                    .is_some_and(|f| gone.binary_search(&f).is_err())
            })
            .collect();
        let n = kept.len();
        (0..n)
            .filter(|&k| kept[k] && !kept[(k + n - 1) % n])
            .count()
    }
}
