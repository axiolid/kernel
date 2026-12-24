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
//! Two closed paths are *freely* homotopic when one slides onto the other with nothing held,
//! which is when their words are conjugate (#530). For that question a torus less a disc is glued
//! to each boundary, which makes every component closed and no two paths homotopic that were
//! not. On a sphere any two are, on a torus two of equal sums, and on a surface of genus two or
//! more those with one canonical walk (`quads.rs`). On a component that cannot be wound consistently
//! a path that keeps its side is compared with both lifts of the other, and two that turn it over by
//! their squares, but on the Klein bottle, where a square has many roots.
//!
//! A path deforms into one that does not cross itself when it goes round nothing twice and no two
//! of the lines that lie over it in the surface's universal cover cross, which is when the ends of
//! one do not lie across the other's. On genus two and more that is read off the canonical walks. On
//! a component that cannot be wound consistently the lines are those of both lifts, and a path that
//! turns it over is asked twice round.

use std::collections::{BTreeMap, VecDeque};

use axiolid_core::Point3;
use axiolid_mesh::{ElementMap, FaceId, HalfedgeId, HalfedgeMesh, TriMesh, VertexId};
use thiserror::Error;

use crate::quads::{turned_alike, Quads};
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
pub(crate) type Letter = u32;

pub(crate) const fn inverse(letter: Letter) -> Letter {
    letter ^ 1
}

/// The fundamental group of a component of the cover.
#[derive(Debug, Clone)]
enum Group {
    /// On its generators, with no relation.
    Free,
    /// Two generators that commute.
    Commutative,
    /// One relator: its letters, where in it each letter is, and the quads it makes.
    Relator(Vec<Letter>, BTreeMap<Letter, usize>, Quads),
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
    /// The two of the cover's vertices over each of the mesh's.
    over: BTreeMap<u32, [VertexId; 2]>,
    sides: Vec<Side>,
    /// Per corner of a face, by its halfedge: how many letters of its polygon lie before it.
    corner: ElementMap<HalfedgeId, usize>,
    /// Per face: its polygon, and its component.
    face: Vec<(usize, usize)>,
    /// The letters round each polygon.
    polygons: Vec<Vec<Letter>>,
    groups: Vec<Group>,
    /// The mesh with a torus less a disc on each boundary, where it has one.
    capped: Option<Box<PathHomotopy>>,
}

/// A lift of a path.
struct Lift {
    word: Vec<Letter>,
    component: usize,
    /// Whether it ends where it starts.
    closes: bool,
}

impl PathHomotopy {
    /// Prepare a two-manifold triangle mesh, whatever its components are.
    ///
    /// # Errors
    ///
    /// As [`topology`](fn@crate::topology).
    pub fn new(mesh: &TriMesh) -> Result<Self, TopologyError> {
        topology(mesh)?;
        let mut this = Self::cut(mesh);
        this.capped = capped(mesh).map(|closed| Box::new(Self::cut(&closed)));
        Ok(this)
    }

    fn cut(mesh: &TriMesh) -> Self {
        let (cover, under) = double_cover(mesh);
        let mut over = BTreeMap::new();
        for (v, &base) in under.iter().enumerate() {
            let v = VertexId::new(v as u32);
            over.entry(base).or_insert([v; 2])[1] = v;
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
            capped: None,
        };
        let faces: Vec<FaceId> = this.cover.faces().collect();
        for seed in faces {
            if this.face[seed.index()].1 == usize::MAX {
                this.cut_open(seed);
            }
        }
        this
    }

    /// Whether a closed path, each vertex joined to the next by an edge and the last the first
    /// again, shrinks to a point. A single vertex does.
    ///
    /// # Errors
    ///
    /// A path that is none, or not closed ([`PathError`]).
    pub fn contractible(&self, path: &[u32]) -> Result<bool, PathError> {
        let (&start, &end) = path.first().zip(path.last()).ok_or(PathError::Empty)?;
        let lift = self.lift(path, 0)?;
        if start != end {
            return Err(PathError::NotClosed { start, end });
        }
        Ok(lift.closes && self.groups[lift.component].is_identity(lift.word))
    }

    /// Whether two paths with the same ends deform into each other with their ends held.
    ///
    /// # Errors
    ///
    /// A path that is none, and two whose ends differ ([`PathError`]).
    pub fn homotopic(&self, first: &[u32], second: &[u32]) -> Result<bool, PathError> {
        for path in [first, second] {
            self.lift(path, 0)?;
        }
        if first.first() != second.first() || first.last() != second.last() {
            return Err(PathError::EndsDiffer);
        }
        let back = second.iter().rev().skip(1);
        let round: Vec<u32> = first.iter().chain(back).copied().collect();
        self.contractible(&round)
    }

    /// Whether two closed paths deform into each other with nothing held: each may leave the
    /// vertex it starts at. They are walked the way they are given, and on two components of the
    /// surface they never do.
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
    /// assert_eq!(paths.freely_homotopic(&[0, 1, 2, 0], &[4, 5, 3, 4]), Ok(true));
    /// assert_eq!(paths.freely_homotopic(&[0, 1, 2, 0], &[4, 3, 5, 4]), Ok(false));
    /// # Ok::<(), axiolid_inspect::TopologyError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A path that is none, or not closed ([`PathError`]).
    pub fn freely_homotopic(&self, first: &[u32], second: &[u32]) -> Result<bool, PathError> {
        for path in [first, second] {
            self.contractible(path)?;
        }
        let space = self.capped.as_deref().unwrap_or(self);
        let one = space.lift(first, 0)?;
        let others = [space.lift(second, 0)?, space.lift(second, 1)?];
        let mut others = others.into_iter();
        let group = &space.groups[one.component];
        if one.closes {
            // Over a path that keeps its side lie two, which the cover's turn exchanges.
            return Ok(others.any(|other| {
                other.closes
                    && other.component == one.component
                    && group.conjugate(&one.word, &other.word)
            }));
        }
        let Some(other) = others.find(|o| !o.closes && o.component == one.component) else {
            return Ok(false);
        };
        Ok(match group {
            // The projective plane has one class that turns over.
            Group::Free => true,
            Group::Commutative => space.klein_conjugate(first, second)?,
            // A glide has one root of each order, so the paths are conjugate where they are
            // twice round, and those lifts close.
            Group::Relator(..) => {
                let twice = |path: &[u32]| [path, &path[1..]].concat();
                debug_assert!(!other.closes);
                let one = space.lift(&twice(first), 0)?;
                let other = space.lift(&twice(second), 0)?;
                group.conjugate(&one.word, &other.word)
            }
        })
    }

    /// Whether a closed path deforms, with nothing held, into one that does not cross or touch
    /// itself. A path that shrinks to a point does.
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
    /// // Once round, over an edge there and back; and twice round.
    /// assert_eq!(paths.homotopic_to_simple(&[0, 1, 4, 1, 2, 0]), Ok(true));
    /// assert_eq!(paths.homotopic_to_simple(&[0, 1, 2, 0, 1, 2, 0]), Ok(false));
    /// # Ok::<(), axiolid_inspect::TopologyError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A path that is none, or not closed ([`PathError`]).
    pub fn homotopic_to_simple(&self, path: &[u32]) -> Result<bool, PathError> {
        if self.contractible(path)? {
            return Ok(true);
        }
        let space = self.capped.as_deref().unwrap_or(self);
        // One that turns the surface over is simple where the boundary of the band about it is,
        // which goes round twice and lies on the cover.
        let once = space.lift(path, 0)?;
        let twice = [path, &path[1..]].concat();
        let path = if once.closes { path } else { &twice };
        let one = space.lift(path, 0)?;
        let other = space.lift(path, 1)?;
        let turns = other.component == one.component;
        Ok(match &space.groups[one.component] {
            // One that does not shrink, of the projective plane.
            Group::Free => true,
            // A line of the plane that covers it is straight, and carried by the cover's turn to
            // one that meets it unless they run one way or opposite ways.
            Group::Commutative => {
                let (a, b) = (sums(&one.word), sums(&other.word));
                common([a[0], 0], [a[1], 0])[0].abs() == 1
                    && (!turns || a == b || a == b.map(|x| -x))
            }
            Group::Relator(_, _, quads) => {
                let walk = quads.canonical(&one.word);
                !Quads::repeats(&walk)
                    && !quads.crosses(&walk, &walk)
                    && !(turns && quads.crosses(&walk, &quads.canonical(&other.word)))
            }
        })
    }

    /// Whether two closed paths of a Klein bottle that turn it over are freely homotopic.
    ///
    /// A square there has many roots. With `x` and `y` over the paths' starts and `p` a path of
    /// the cover, a torus, from `x` to `y`, going round by the first, by `p` as the turn `r` of
    /// the cover carries it, back by the second and back by `p` is a closed path `d`. Conjugating the
    /// first by a loop `h` of the torus moves `d` by `h - r(h)`, so they are conjugate where `d`
    /// is one of these; conjugating by a loop that turns over is by one of the torus after the first
    /// path itself.
    fn klein_conjugate(&self, first: &[u32], second: &[u32]) -> Result<bool, PathError> {
        let (x, y) = (self.over[&first[0]][0], self.over[&second[0]][0]);
        let worth = |step: HalfedgeId| {
            let mut word = Vec::new();
            self.append(step, &mut word);
            sums(&word)
        };
        // The step over the same edge of the mesh, on the other sheet.
        let turned = |step: HalfedgeId| {
            let (from, to) = (self.cover.source(step), self.cover.target(step));
            let base = self.under[from.index()];
            let [a, b] = self.over[&base];
            let other = if a == from { b } else { a };
            let to = self.under[to.index()];
            self.step(other, to)
                .expect("the cover's turn keeps its edges")
        };
        // `h - r(h)` of every loop `h`: along a tree, and round by each other edge.
        let mut reached: BTreeMap<VertexId, ([i64; 2], Option<HalfedgeId>)> = BTreeMap::new();
        reached.insert(x, ([0; 2], None));
        let mut queue = VecDeque::from([x]);
        let mut moved = [0i64; 2];
        while let Some(v) = queue.pop_front() {
            for step in self.cover.outgoing_halfedges(v) {
                let (there, back) = (worth(step), worth(turned(step)));
                let to = [0, 1].map(|k| reached[&v].0[k] + there[k] - back[k]);
                let next = self.cover.target(step);
                if let Some((known, _)) = reached.get(&next) {
                    moved = common(moved, [0, 1].map(|k| to[k] - known[k]));
                } else {
                    reached.insert(next, (to, Some(step)));
                    queue.push_back(next);
                }
            }
        }
        let mut between = vec![self.under[y.index()]];
        let mut at = y;
        while let Some(step) = reached[&at].1 {
            at = self.cover.source(step);
            between.push(self.under[at.index()]);
        }
        // `between` runs from the second path's start to the first's.
        let mut round = first.to_vec();
        round.extend(between.iter().rev().skip(1));
        round.extend(second.iter().rev().skip(1));
        round.extend(between.iter().skip(1));
        let round = self.lift(&round, 0)?;
        debug_assert!(round.closes);
        let sum = sums(&round.word);
        Ok(match (0..2).find(|&k| moved[k] != 0) {
            None => sum == [0; 2],
            Some(k) => {
                let times = sum[k] / moved[k];
                sum == moved.map(|m| m * times)
            }
        })
    }

    /// The step of the cover from `at` to a vertex over `to`, one at most: the edges over one of
    /// the mesh lead to different vertices.
    fn step(&self, at: VertexId, to: u32) -> Option<HalfedgeId> {
        self.cover
            .outgoing_halfedges(at)
            .find(|&h| self.under[self.cover.target(h).index()] == to)
    }

    /// The lift of a path from one of the two points over its start.
    fn lift(&self, path: &[u32], sheet: usize) -> Result<Lift, PathError> {
        let start = *path.first().ok_or(PathError::Empty)?;
        let from = self
            .over
            .get(&start)
            .ok_or(PathError::OffSurface { vertex: start })?[sheet];
        let mut at = from;
        let mut word = Vec::new();
        // Any face at the start is on its component.
        let face = self
            .cover
            .outgoing_halfedges(at)
            .find_map(|h| self.cover.face(h));
        let mut component = self.face[face.expect("a vertex has a face").index()].1;
        for pair in path.windows(2) {
            let [from, to] = [pair[0], pair[1]];
            if !self.over.contains_key(&to) {
                return Err(PathError::OffSurface { vertex: to });
            }
            let step = self.step(at, to).ok_or(PathError::NotAnEdge { from, to })?;
            component = self.append(step, &mut word);
            at = self.cover.target(step);
        }
        Ok(Lift {
            word,
            component,
            closes: at == from,
        })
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
            let quads = Quads::new(&relator);
            Group::Relator(relator, places, quads)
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
            Self::Relator(relator, places, _) => dehn(cancelled(word), relator, places),
        }
    }

    /// Whether two words are conjugate, in the group of a closed surface.
    fn conjugate(&self, first: &[Letter], second: &[Letter]) -> bool {
        match self {
            // A sphere's: nothing but the identity.
            Self::Free => true,
            Self::Commutative => {
                let back = second.iter().rev().map(|&l| inverse(l));
                self.is_identity(first.iter().copied().chain(back).collect())
            }
            Self::Relator(_, _, quads) => {
                turned_alike(&quads.canonical(first), &quads.canonical(second))
            }
        }
    }
}

/// How often each of two generators is in a word, its inverse counted off.
fn sums(word: &[Letter]) -> [i64; 2] {
    let mut sum = [0; 2];
    for letter in word {
        sum[(letter / 2) as usize] += 1 - 2 * i64::from(letter & 1);
    }
    sum
}

/// What two parallel vectors are both multiples of, the longest such.
fn common(mut a: [i64; 2], mut b: [i64; 2]) -> [i64; 2] {
    while let Some(k) = (0..2).find(|&k| b[k] != 0) {
        let times = a[k] / b[k];
        (a, b) = (b, [0, 1].map(|i| a[i] - times * b[i]));
    }
    a
}

/// The mesh with a torus less a disc glued to each boundary, none where it has no boundary.
///
/// The old surface's paths deform into each other on the new one exactly where they did: a
/// boundary that is not shrunk is not shrunk by it, and one that bounded a disc still does.
/// So every component is closed, and there is one way to decide free homotopy.
fn capped(mesh: &TriMesh) -> Option<TriMesh> {
    let mut uses: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for t in mesh.triangles() {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let mut beside: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (&(a, b), _) in uses.iter().filter(|&(_, &count)| count == 1) {
        beside.entry(a).or_default().push(b);
        beside.entry(b).or_default().push(a);
    }
    let mut closed = mesh.clone();
    while let Some((&start, _)) = beside.iter().next() {
        // Each vertex of a boundary has two edges of it.
        let mut rim = vec![start];
        let mut from = start;
        let mut at = beside[&start][0];
        while at != start {
            rim.push(at);
            let next = beside[&at].iter().copied().find(|&v| v != from);
            (from, at) = (at, next.expect("a boundary goes on"));
        }
        for v in &rim {
            beside.remove(v);
        }
        // The torus on seven vertices, less the triangle 0, 1, 3, and a collar to it.
        let base = closed.positions.len() as u32;
        closed.positions.extend([Point3::ZERO; 7]);
        for i in 0..7u32 {
            let around = |by: u32| base + (i + by) % 7;
            if i != 0 {
                closed.indices.extend([around(0), around(1), around(3)]);
            }
            closed.indices.extend([around(0), around(3), around(2)]);
        }
        let hole = [base, base + 1, base + 3];
        let count = rim.len();
        let nearest = |i: usize| hole[(i % count) * 3 / count];
        for i in 0..count {
            let next = rim[(i + 1) % count];
            closed.indices.extend([rim[i], next, nearest(i)]);
            if nearest(i) != nearest(i + 1) {
                closed.indices.extend([next, nearest(i + 1), nearest(i)]);
            }
        }
    }
    (closed.positions.len() > mesh.positions.len()).then_some(closed)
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

    /// The canonical walks against the group itself: all words of up to three letters, and every
    /// conjugate of each by up to three letters among them, as isometries. Two have one walk exactly
    /// where some chain of those conjugations joins them.
    #[test]
    fn a_walk_is_shared_by_the_conjugate_isometries_only() {
        let relator: Vec<Letter> = vec![0, 3, 4, 7, 1, 2, 5, 6];
        let quads = Quads::new(&relator);
        let of = |word: &[Letter]| {
            word.iter()
                .fold([[1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]], |m, &l| {
                    times(&m, &pairing(f64::from(l / 2) + 4.0 * f64::from(l & 1)))
                })
        };
        // The isometry, which is a matrix up to its sign, to a few digits.
        let key = |m: &Matrix| {
            let digits = [m[0][0], m[0][1], m[0][2], m[0][3]].map(|x| (x * 1e4).round() as i64);
            digits.max(digits.map(|x| -x))
        };
        let mut words: Vec<Vec<Letter>> = vec![vec![]];
        let mut from = 0;
        for _ in 0..3 {
            let to = words.len();
            for k in from..to {
                for letter in 0..8 {
                    let word = [&words[k][..], &[letter]].concat();
                    if cancelled(word.clone()).len() == word.len() {
                        words.push(word);
                    }
                }
            }
            from = to;
        }
        assert_eq!(words.len(), 1 + 8 + 56 + 392);
        let isometries: Vec<Matrix> = words.iter().map(|w| of(w)).collect();
        let mut named: BTreeMap<[i64; 4], usize> = BTreeMap::new();
        for (k, m) in isometries.iter().enumerate() {
            named.entry(key(m)).or_insert(k);
        }
        let mut parent: Vec<usize> = (0..words.len()).collect();
        for (k, m) in isometries.iter().enumerate() {
            crate::topology::union(&mut parent, k, named[&key(m)]);
            for by in &words {
                let back: Vec<Letter> = by.iter().rev().map(|&l| inverse(l)).collect();
                let moved = times(&times(&of(by), m), &of(&back));
                if let Some(&other) = named.get(&key(&moved)) {
                    crate::topology::union(&mut parent, k, other);
                }
            }
        }
        let walks: Vec<Vec<usize>> = words.iter().map(|w| quads.canonical(w)).collect();
        let mut classes = std::collections::BTreeSet::new();
        for i in 0..words.len() {
            let class = crate::topology::find(&mut parent, i);
            classes.insert(class);
            for j in 0..i {
                let one = class == crate::topology::find(&mut parent, j);
                let alike = turned_alike(&walks[i], &walks[j]);
                assert_eq!(alike, one, "{:?} {:?}", words[i], words[j]);
            }
        }
        assert!(classes.len() > 100, "{}", classes.len());
    }

    /// Crossing lines against the geodesics of the hyperbolic disc: the lines over a closed walk
    /// are the axes of its isometry's conjugates, and two cross where their ends are apart on the
    /// circle.
    #[test]
    fn lines_cross_where_the_axes_do() {
        let relator: Vec<Letter> = vec![0, 3, 4, 7, 1, 2, 5, 6];
        let quads = Quads::new(&relator);
        let of = |word: &[Letter]| {
            word.iter()
                .fold([[1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]], |m, &l| {
                    times(&m, &pairing(f64::from(l / 2) + 4.0 * f64::from(l & 1)))
                })
        };
        let back =
            |word: &[Letter]| -> Vec<Letter> { word.iter().rev().map(|&l| inverse(l)).collect() };
        // Where `z -> (a z + b) / (b* z + a*)` ends: `z = (i Im a +- sqrt(|b|^2 - Im a^2)) / b*`.
        let ends = |m: &Matrix| {
            let (im, b) = (m[0][1], (m[0][2], m[0][3]));
            let root = (b.0 * b.0 + b.1 * b.1 - im * im).max(0.0).sqrt();
            [root, -root].map(|r| (r * b.1 + im * b.0).atan2(r * b.0 - im * b.1))
        };
        let mut ball: Vec<Vec<Letter>> = vec![vec![]];
        ball.extend((0..8).map(|l| vec![l]));
        ball.extend((0..64).map(|k| vec![k / 8, k % 8]));
        let mut state = 0x0531_u64;
        let mut random = |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 20) as usize % n
        };
        let (mut crossing, mut apart) = (0, 0);
        for case in 0..4000 {
            let word: Vec<Letter> = if case < 456 {
                // Every word of up to three letters.
                let mut k = case;
                let mut word = Vec::new();
                for length in 1..=3 {
                    let count = 8usize.pow(length);
                    if k < count {
                        word = (0..length)
                            .map(|d| (k / 8usize.pow(d) % 8) as Letter)
                            .collect();
                        break;
                    }
                    k -= count;
                }
                word
            } else {
                (0..4 + random(5)).map(|_| random(8) as Letter).collect()
            };
            let walk = quads.canonical(&word);
            if walk.is_empty() {
                continue;
            }
            // The shortest word there is, by its spokes, so that its axis stays near.
            let short: Vec<Letter> = walk
                .chunks(2)
                .flat_map(|c| {
                    let (from, to) = (c[0], c[1]);
                    let run = (to + 8 - from) % 8;
                    if run <= 4 {
                        (0..run)
                            .map(|k| relator[(from + k) % 8])
                            .collect::<Vec<_>>()
                    } else {
                        (0..8 - run)
                            .map(|k| inverse(relator[(from + 7 - k) % 8]))
                            .collect()
                    }
                })
                .collect();
            let m = of(&short);
            let axis = ends(&m);
            let want = (0..short.len()).any(|i| {
                (0..short.len()).any(|j| {
                    ball.iter().any(|b| {
                        let g = [&short[..i], b, &back(&short[..j])].concat();
                        let other = ends(&times(&times(&of(&g), &m), &of(&back(&g))));
                        let turn = core::f64::consts::TAU;
                        let between = |x: f64| {
                            (x - axis[0]).rem_euclid(turn) < (axis[1] - axis[0]).rem_euclid(turn)
                        };
                        let near = |x: f64| {
                            axis.iter().any(|a| {
                                let d = (x - a).rem_euclid(turn);
                                d.min(turn - d) < 1e-5
                            })
                        };
                        !near(other[0]) && !near(other[1]) && between(other[0]) != between(other[1])
                    })
                })
            });
            assert_eq!(quads.crosses(&walk, &walk), want, "{word:?}: {walk:?}");
            let reverse = quads.canonical(&back(&word));
            assert_eq!(
                quads.crosses(&walk, &reverse),
                want,
                "{word:?}: {reverse:?}"
            );
            crossing += usize::from(want);
            apart += usize::from(!want);
        }
        assert!(crossing > 2000 && apart > 300, "{crossing} {apart}");
    }
}
