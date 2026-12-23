//! Whether edge paths on a triangle mesh deform into each other (#144).
//!
//! A path of mesh edges is *contractible* when it shrinks to a point on the surface, and two
//! paths with the same ends are *homotopic* when one slides onto the other with its ends held.
//! Neither is a question of homology: a loop round the waist of a double torus bounds half of
//! it, so [`topology`](fn@crate::topology)'s basis does not see it, and yet no deformation
//! shrinks it.
//!
//! # Method
//!
//! A component that cannot be wound consistently is read on its double cover, whose triangles
//! are the mesh's, each once either way up. The cover is orientable, a path has one lift from
//! each point over its start, and it is contractible exactly when its lift closes and is.
//!
//! An orientable component is cut open. Along a spanning tree of its vertices and the edges
//! that neither the tree nor a spanning tree of its triangles holds, it is one polygon, whose
//! sides are those edges, the generators of the fundamental group once the vertex tree is
//! shrunk to a point; any other edge is a diagonal and is worth the sides on either side of it.
//! A path is so a word in the generators, and it is contractible when the word is the identity:
//!
//! - on a sphere, always;
//! - on a component with boundary, whose triangles all collapse from it, when the word cancels
//!   to nothing: the group is free;
//! - on a torus, when each generator cancels in sum: the group is commutative;
//! - on a surface of genus two or more, when Dehn's algorithm empties it. The one relator is the
//!   polygon's boundary, `4g` sides long, and two of its rotations and their inverses share at
//!   most one side, less than a sixth of it, so a word that is the identity has more than half of
//!   a relator in it (Greendlinger), and replacing that by the shorter rest ends at nothing.
//!
//! Everything is combinatorial, so the answers are exact, and positions are never read.
//!
//! Not provided: *free* homotopy, where a closed path may leave its start, and whether a path
//! deforms into one that does not cross itself.

use std::collections::{BTreeMap, VecDeque};

use axiolid_core::Point3;
use axiolid_mesh::{ElementMap, FaceId, HalfedgeId, HalfedgeMesh, TriMesh, VertexId};
use thiserror::Error;

use crate::topology::{topology, TopologyError};

/// Why a path could not be read.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[non_exhaustive]
pub enum PathError {
    /// A path without a vertex.
    #[error("the path has no vertex")]
    Empty,
    /// No triangle uses the vertex.
    #[error("the path's vertex {vertex} is not on the surface")]
    OffSurface {
        /// The vertex.
        vertex: u32,
    },
    /// Two consecutive vertices are not joined by an edge.
    #[error("the path goes from vertex {from} to vertex {to}, which no edge joins")]
    NotAnEdge {
        /// The first of the two.
        from: u32,
        /// The second.
        to: u32,
    },
    /// The path does not end where it starts.
    #[error("the path starts at vertex {start} and ends at vertex {end}")]
    NotClosed {
        /// Its first vertex.
        start: u32,
        /// Its last.
        end: u32,
    },
    /// The two paths do not share their ends.
    #[error("the paths do not start and end at the same vertices")]
    EndsDiffer,
}

/// A generator or its inverse: `2k`, and `2k + 1` for the inverse.
type Letter = u32;

const fn inverse(letter: Letter) -> Letter {
    letter ^ 1
}

/// The fundamental group of a component of the cover.
#[derive(Debug, Clone)]
enum Group {
    /// On its generators, with no relation.
    Free,
    /// Two generators that commute.
    Commutative,
    /// One relator: its letters, and where in it each letter is.
    Relator(Vec<Letter>, BTreeMap<Letter, usize>),
}

/// What an edge is worth in the group.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    /// In the vertex tree: nothing.
    Tree,
    /// Crossed by the triangle tree: a diagonal.
    Crossed,
    /// A generator, run forward by the edge's first halfedge.
    Generator(u32),
}

/// A mesh prepared for questions about paths on it.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_inspect::PathHomotopy;
/// use axiolid_mesh::TriMesh;
///
/// // An annulus of six triangles: 0, 1, 2 round the hole, 3, 4, 5 round the rim.
/// let ring = TriMesh::new(
///     vec![Point3::ZERO; 6],
///     vec![0, 3, 1, 1, 3, 4, 1, 4, 2, 2, 4, 5, 2, 5, 0, 0, 5, 3],
/// );
/// let paths = PathHomotopy::new(&ring)?;
/// assert_eq!(paths.contractible(&[0, 1, 2, 0]), Ok(false));
/// assert_eq!(paths.contractible(&[0, 1, 4, 3, 0]), Ok(true));
/// assert_eq!(paths.homotopic(&[0, 1, 2], &[0, 3, 4, 5, 2]), Ok(true));
/// assert_eq!(paths.homotopic(&[0, 1, 2], &[0, 2]), Ok(false));
/// # Ok::<(), axiolid_inspect::TopologyError>(())
/// ```
#[derive(Debug, Clone)]
pub struct PathHomotopy {
    /// Both sheets of the double cover.
    cover: HalfedgeMesh,
    /// The mesh's vertex under each of the cover's.
    under: Vec<u32>,
    /// One of the cover's vertices over each of the mesh's.
    over: BTreeMap<u32, VertexId>,
    sides: Vec<Side>,
    /// Per corner of a face, by its halfedge: how many letters of its polygon lie before it.
    corner: ElementMap<HalfedgeId, usize>,
    /// Per face: its polygon, and its component.
    face: Vec<(usize, usize)>,
    /// The letters round each polygon.
    polygons: Vec<Vec<Letter>>,
    groups: Vec<Group>,
}

impl PathHomotopy {
    /// Prepare a two-manifold triangle mesh, whatever its components are.
    ///
    /// # Errors
    ///
    /// As [`topology`](fn@crate::topology).
    pub fn new(mesh: &TriMesh) -> Result<Self, TopologyError> {
        topology(mesh)?;
        let (cover, under) = double_cover(mesh);
        let mut over = BTreeMap::new();
        for (v, &base) in under.iter().enumerate() {
            over.entry(base).or_insert(VertexId::new(v as u32));
        }
        let mut this = Self {
            sides: vec![Side::Crossed; cover.edge_count()],
            corner: ElementMap::new(0),
            face: vec![(usize::MAX, usize::MAX); cover.face_count()],
            polygons: Vec::new(),
            groups: Vec::new(),
            cover,
            under,
            over,
        };
        let faces: Vec<FaceId> = this.cover.faces().collect();
        for seed in faces {
            if this.face[seed.index()].1 == usize::MAX {
                this.cut_open(seed);
            }
        }
        Ok(this)
    }

    /// Whether a closed path, each vertex joined to the next by an edge and the last the first
    /// again, shrinks to a point. A single vertex does.
    ///
    /// # Errors
    ///
    /// A path that is none, or not closed ([`PathError`]).
    pub fn contractible(&self, path: &[u32]) -> Result<bool, PathError> {
        let (&start, &end) = path.first().zip(path.last()).ok_or(PathError::Empty)?;
        let (word, lifted, group) = self.word(path)?;
        if start != end {
            return Err(PathError::NotClosed { start, end });
        }
        Ok(lifted == self.over[&start] && group.is_none_or(|group| group.is_identity(word)))
    }

    /// Whether two paths with the same ends deform into each other with their ends held.
    ///
    /// # Errors
    ///
    /// A path that is none, and two whose ends differ ([`PathError`]).
    pub fn homotopic(&self, first: &[u32], second: &[u32]) -> Result<bool, PathError> {
        for path in [first, second] {
            self.word(path)?;
        }
        if first.first() != second.first() || first.last() != second.last() {
            return Err(PathError::EndsDiffer);
        }
        let back = second.iter().rev().skip(1);
        let round: Vec<u32> = first.iter().chain(back).copied().collect();
        self.contractible(&round)
    }

    /// A path's word, where its lift ends, and the group they are read in, none for a path that
    /// stays at its start.
    fn word(&self, path: &[u32]) -> Result<(Vec<Letter>, VertexId, Option<&Group>), PathError> {
        let start = *path.first().ok_or(PathError::Empty)?;
        let mut at = *self
            .over
            .get(&start)
            .ok_or(PathError::OffSurface { vertex: start })?;
        let mut word = Vec::new();
        let mut group = None;
        for pair in path.windows(2) {
            let [from, to] = [pair[0], pair[1]];
            if !self.over.contains_key(&to) {
                return Err(PathError::OffSurface { vertex: to });
            }
            // The edges over one of the mesh lead to different vertices.
            let step = self
                .cover
                .outgoing_halfedges(at)
                .find(|&h| self.under[self.cover.target(h).index()] == to)
                .ok_or(PathError::NotAnEdge { from, to })?;
            group = Some(&self.groups[self.append(step, &mut word)]);
            at = self.cover.target(step);
        }
        Ok((word, at, group))
    }

    /// Append what a halfedge is worth, and say which component it is on.
    fn append(&self, step: HalfedgeId, word: &mut Vec<Letter>) -> usize {
        // A diagonal is read in a face beside it, where its ends are two of the polygon's
        // corners: it is worth the sides from the one to the other.
        let cover = &self.cover;
        let (inside, forward) = match cover.face(step) {
            Some(_) => (step, true),
            None => (cover.opposite(step), false),
        };
        let face = cover.face(inside).expect("an edge has a face");
        let (polygon, component) = self.face[face.index()];
        match self.sides[cover.edge(step).index()] {
            Side::Tree => {}
            Side::Generator(k) => word.push(2 * k + (step.get() & 1)),
            Side::Crossed => {
                let ends = [self.corner[inside], self.corner[cover.next(inside)]];
                let [from, to] = if forward { ends } else { [ends[1], ends[0]] };
                let letters = &self.polygons[polygon];
                if from <= to {
                    word.extend(&letters[from..to]);
                } else {
                    word.extend(letters[to..from].iter().rev().map(|&l| inverse(l)));
                }
            }
        }
        component
    }

    /// Cut the component of the face `seed` open into polygons: one where it is closed, and one
    /// hanging from the boundary by each edge its triangles collapse from where it is not.
    fn cut_open(&mut self, seed: FaceId) {
        let component = self.groups.len();
        let mut members = vec![seed];
        self.face[seed.index()].1 = component;
        let mut next = 0;
        while next < members.len() {
            for beside in self.cover.face_faces(members[next]).flatten() {
                if self.face[beside.index()].1 == usize::MAX {
                    self.face[beside.index()].1 = component;
                    members.push(beside);
                }
            }
            next += 1;
        }
        self.plant_vertex_tree(self.cover.source(self.cover.face_halfedge(seed)));

        // The triangle tree, breadth first from the boundary, or from any triangle where there
        // is none. An edge it does not cross and the vertex tree does not hold is a generator.
        let halfedges: Vec<HalfedgeId> = members
            .iter()
            .flat_map(|&f| self.cover.face_halfedges(f))
            .collect();
        let bare = |mesh: &HalfedgeMesh, h: HalfedgeId| mesh.is_boundary_halfedge(mesh.opposite(h));
        let closed = !halfedges.iter().any(|&h| bare(&self.cover, h));
        let mut crossed: BTreeMap<usize, bool> = BTreeMap::new();
        let mut reached = vec![false; self.face.len()];
        let mut queue = VecDeque::new();
        let mut roots = Vec::new();
        if closed {
            reached[seed.index()] = true;
            queue.push_back(seed);
        }
        for &h in halfedges.iter().filter(|&&h| bare(&self.cover, h)) {
            let face = self.cover.face(h).expect("a side of a face");
            let edge = self.cover.edge(h).index();
            if self.sides[edge] != Side::Tree && !reached[face.index()] {
                reached[face.index()] = true;
                crossed.insert(edge, true);
                roots.push(h);
                queue.push_back(face);
            }
        }
        while let Some(face) = queue.pop_front() {
            let around: Vec<HalfedgeId> = self.cover.face_halfedges(face).collect();
            for h in around {
                let edge = self.cover.edge(h).index();
                let Some(beside) = self.cover.face(self.cover.opposite(h)) else {
                    continue;
                };
                if self.sides[edge] != Side::Tree && !reached[beside.index()] {
                    reached[beside.index()] = true;
                    crossed.insert(edge, true);
                    queue.push_back(beside);
                }
            }
        }
        let mut generators = 0;
        for &h in &halfedges {
            let edge = self.cover.edge(h).index();
            if self.sides[edge] == Side::Crossed && !crossed.contains_key(&edge) {
                self.sides[edge] = Side::Generator(generators);
                generators += 1;
            }
        }

        if closed {
            // From any side of the polygon; there is one, for the vertex tree has an edge.
            let side = halfedges
                .iter()
                .copied()
                .find(|&h| self.sides[self.cover.edge(h).index()] != Side::Crossed)
                .expect("a polygon has a side");
            roots.push(side);
        }
        for root in roots {
            self.walk_polygon(root);
        }
        self.groups.push(if !closed || generators == 0 {
            Group::Free
        } else if generators == 2 {
            Group::Commutative
        } else {
            let relator = self.polygons[self.polygons.len() - 1].clone();
            let places = relator.iter().enumerate().map(|(k, &l)| (l, k)).collect();
            Group::Relator(relator, places)
        });
    }

    /// Mark a spanning tree of the vertices reached from `root`.
    fn plant_vertex_tree(&mut self, root: VertexId) {
        let mut seen = std::collections::BTreeSet::from([root]);
        let mut queue = VecDeque::from([root]);
        while let Some(v) = queue.pop_front() {
            for h in self.cover.outgoing_halfedges(v) {
                if seen.insert(self.cover.target(h)) {
                    self.sides[self.cover.edge(h).index()] = Side::Tree;
                    queue.push_back(self.cover.target(h));
                }
            }
        }
    }

    /// Walk the polygon `root` is a side of once round, from just after it, and place each
    /// corner of its triangles between the letters. The side the polygon hangs from is no
    /// letter.
    fn walk_polygon(&mut self, root: HalfedgeId) {
        let polygon = self.polygons.len();
        let mut letters = Vec::new();
        let mut h = root;
        loop {
            // Round the corner at the end of `h`, over the diagonals that end there.
            h = self.cover.next(h);
            loop {
                self.corner[h] = letters.len();
                let face = self.cover.face(h).expect("the polygon is faces");
                self.face[face.index()].0 = polygon;
                let diagonal = self.sides[self.cover.edge(h).index()] == Side::Crossed;
                if h == root || !diagonal {
                    break;
                }
                h = self.cover.next(self.cover.opposite(h));
            }
            if let Side::Generator(k) = self.sides[self.cover.edge(h).index()] {
                letters.push(2 * k + (h.get() & 1));
            }
            if h == root {
                break;
            }
        }
        self.polygons.push(letters);
    }
}

impl Group {
    fn is_identity(&self, word: Vec<Letter>) -> bool {
        match self {
            Self::Free => cancelled(word).is_empty(),
            Self::Commutative => {
                let mut sums: BTreeMap<u32, i64> = BTreeMap::new();
                for letter in word {
                    *sums.entry(letter / 2).or_default() += 1 - 2 * i64::from(letter & 1);
                }
                sums.values().all(|&sum| sum == 0)
            }
            Self::Relator(relator, places) => dehn(cancelled(word), relator, places),
        }
    }
}

/// A word with each letter beside its inverse taken out.
fn cancelled(word: Vec<Letter>) -> Vec<Letter> {
    let mut out: Vec<Letter> = Vec::with_capacity(word.len());
    for letter in word {
        if out.last() == Some(&inverse(letter)) {
            out.pop();
        } else {
            out.push(letter);
        }
    }
    out
}

/// Dehn's algorithm: whether a freely reduced word is the identity in the group of `relator`,
/// in which every letter and its inverse occur once, at `places`.
fn dehn(mut word: Vec<Letter>, relator: &[Letter], places: &BTreeMap<Letter, usize>) -> bool {
    let n = relator.len();
    // The letter `k` after the one at `place`, along the relator or along its inverse.
    let along = |place: usize, k: usize, backward: bool| {
        if backward {
            inverse(relator[(place + n - k % n) % n])
        } else {
            relator[(place + k) % n]
        }
    };
    let mut at = 0;
    while at < word.len() {
        let mut shorter = None;
        for backward in [false, true] {
            let first = if backward {
                inverse(word[at])
            } else {
                word[at]
            };
            let place = places[&first];
            let run = word[at..]
                .iter()
                .take(n)
                .enumerate()
                .take_while(|&(k, &letter)| along(place, k, backward) == letter)
                .count();
            if 2 * run > n {
                // The relator is the run and the rest: the run is the rest's inverse.
                let rest = (run..n).rev().map(|k| inverse(along(place, k, backward)));
                shorter = Some((run, rest.collect::<Vec<_>>()));
                break;
            }
        }
        if let Some((run, rest)) = shorter {
            word.splice(at..at + run, rest);
            word = cancelled(word);
            // A run through the change may start up to a relator before it.
            at = 0;
        } else {
            at += 1;
        }
    }
    word.is_empty()
}

/// The orientation double cover of a two-manifold mesh, and the vertex under each of its own:
/// face `2t` is triangle `t` as it is wound and `2t + 1` the other way up, glued across each
/// edge to the one that runs it the other way.
fn double_cover(mesh: &TriMesh) -> (HalfedgeMesh, Vec<u32>) {
    let triangles: Vec<[u32; 3]> = mesh.triangles().collect();
    // Per undirected edge: each use of it, a triangle's side, and which way it runs.
    type Use = (usize, usize, bool);
    let mut uses: BTreeMap<(u32, u32), Vec<Use>> = BTreeMap::new();
    for (t, corners) in triangles.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (corners[k], corners[(k + 1) % 3]);
            uses.entry((a.min(b), a.max(b)))
                .or_default()
                .push((t, k, a < b));
        }
    }
    let slot = |t: usize, k: usize, sheet: usize| (3 * t + k % 3) * 2 + sheet;
    let mut parent: Vec<usize> = (0..triangles.len() * 6).collect();
    for around in uses.values() {
        let [(t, k, along), (s, l, against)] = around[..] else {
            continue;
        };
        for sheet in 0..2 {
            // Two that run the edge the same way meet with one of them turned over.
            let other = sheet ^ usize::from(along == against);
            // The side's ends, which the two name in opposite order unless they run alike.
            let ends = if along == against {
                [(k, l), (k + 1, l + 1)]
            } else {
                [(k, l + 1), (k + 1, l)]
            };
            for (mine, theirs) in ends {
                crate::topology::union(&mut parent, slot(t, mine, sheet), slot(s, theirs, other));
            }
        }
    }
    let mut under = Vec::new();
    let mut names: BTreeMap<usize, u32> = BTreeMap::new();
    let mut faces: Vec<[u32; 3]> = Vec::with_capacity(triangles.len() * 2);
    for (t, corners) in triangles.iter().enumerate() {
        for sheet in 0..2 {
            let mut face = [0, 1, 2].map(|k| {
                let root = crate::topology::find(&mut parent, slot(t, k, sheet));
                *names.entry(root).or_insert_with(|| {
                    under.push(corners[k]);
                    under.len() as u32 - 1
                })
            });
            if sheet == 1 {
                face.swap(1, 2);
            }
            faces.push(face);
        }
    }
    let cover = HalfedgeMesh::from_faces(vec![Point3::ZERO; under.len()], &faces)
        .expect("the orientation cover of a two-manifold is an oriented one");
    (cover, under)
}

#[cfg(test)]
mod tests {
    use super::*;

    type Matrix = [[f64; 4]; 2];

    /// Complex `2 x 2` matrices, as rows of real and imaginary parts.
    fn times(a: &Matrix, b: &Matrix) -> Matrix {
        let mut out = [[0.0; 4]; 2];
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    let (x, y) = (&a[i][2 * k..2 * k + 2], &b[k][2 * j..2 * j + 2]);
                    out[i][2 * j] += x[0] * y[0] - x[1] * y[1];
                    out[i][2 * j + 1] += x[0] * y[1] + x[1] * y[0];
                }
            }
        }
        out
    }

    /// The translation of the hyperbolic disc that carries a side of the regular octagon of
    /// angle `pi / 4` to the opposite one, turned by `k` eighths of a turn.
    fn pairing(k: f64) -> Matrix {
        // `cosh` of half the length is `cot(pi / 8)`.
        let c = 1.0 / (core::f64::consts::PI / 8.0).tan();
        let s = (c * c - 1.0).sqrt();
        let (sin, cos) = (k * core::f64::consts::FRAC_PI_4).sin_cos();
        [[c, 0.0, s * cos, s * sin], [s * cos, -s * sin, c, 0.0]]
    }

    /// Dehn's algorithm against the group itself: the side pairings of a regular octagon, whose
    /// eight corners meet in one, generate the group of the double torus as isometries, and a
    /// word is the identity where its isometry is.
    #[test]
    fn dehn_agrees_with_the_isometries_of_the_octagon() {
        // g0 g1' g2 g3' g0' g1 g2' g3, each letter and its inverse once.
        let relator: Vec<Letter> = vec![0, 3, 4, 7, 1, 2, 5, 6];
        let places = relator.iter().enumerate().map(|(k, &l)| (l, k)).collect();
        let of = |word: &[Letter]| {
            word.iter()
                .fold([[1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]], |m, &l| {
                    times(&m, &pairing(f64::from(l / 2) + 4.0 * f64::from(l & 1)))
                })
        };
        // Up to a sign.
        let identity = |m: &Matrix| {
            m[0][1].abs() + m[0][2].hypot(m[0][3]) < 1e-6 && (m[0][0].abs() - 1.0).abs() < 1e-6
        };
        assert!(identity(&of(&relator)));
        let mut state = 0x0144_u64;
        let mut random = |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 20) as usize % n
        };
        let mut trivial = 0;
        for case in 0..4000 {
            // Products of rotated relators and their inverses, conjugated, and half the time
            // spoiled by a letter: words near the identity.
            let mut word: Vec<Letter> = Vec::new();
            for _ in 0..1 + random(3) {
                let (turn, by) = (random(8), random(8) as Letter);
                let mut cell: Vec<Letter> = (0..8).map(|k| relator[(k + turn) % 8]).collect();
                if random(2) == 0 {
                    cell = cell.iter().rev().map(|&l| inverse(l)).collect();
                }
                let at = random(word.len() + 1);
                word.splice(at..at, cell);
                let at = random(word.len() + 1);
                word.splice(at..at, [by, inverse(by)]);
            }
            match case % 4 {
                0 => {
                    let at = random(word.len());
                    word.remove(at);
                }
                1 => word.swap(0, 3),
                _ => {}
            }
            let want = identity(&of(&word));
            trivial += usize::from(want);
            assert_eq!(
                dehn(cancelled(word.clone()), &relator, &places),
                want,
                "{word:?}"
            );
        }
        assert!((1500..3500).contains(&trivial), "{trivial}");
    }
}
