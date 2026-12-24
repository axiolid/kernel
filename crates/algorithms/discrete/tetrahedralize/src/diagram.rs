//! Voronoi and power diagrams in space and in the plane (#128).
//!
//! The cell of a site `p` of weight `w` is where `|x - p|^2 - w` is least; with equal weights that is
//! where `p` is the nearest site. Which cells touch is read off the exact regular triangulation, whose
//! edges join them, so a cell is cut by its own neighbours only. Its corners are rounded.
//!
//! In the plane the sites are lifted into space with four points far above and below them, farther
//! than any place asked for is from its site: the edges between sites are then those of the planar
//! triangulation.

use axiolid_core::{Aabb, Point2, Point3, Vec3};

use crate::delaunay::{Delaunay3, Delaunay3Error};
use crate::regular::{Regular3, Regular3Error};

/// Which sites have cells that touch.
#[derive(Debug, Clone)]
struct Neighbours {
    /// Per site from where its neighbours are listed.
    first: Vec<usize>,
    all: Vec<usize>,
    shown: Vec<bool>,
}

impl Neighbours {
    fn new(count: usize, tetrahedra: &[[usize; 4]]) -> Self {
        let mut pairs = Vec::with_capacity(12 * tetrahedra.len());
        for t in tetrahedra {
            for &a in t {
                pairs.extend(t.iter().filter(|&&b| b != a).map(|&b| (a, b)));
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
        let mut first = vec![0; count + 1];
        for &(a, _) in &pairs {
            first[a + 1] += 1;
        }
        for k in 0..count {
            first[k + 1] += first[k];
        }
        Self {
            shown: (0..count).map(|k| first[k + 1] > first[k]).collect(),
            first,
            all: pairs.into_iter().map(|(_, b)| b).collect(),
        }
    }

    fn of(&self, site: usize) -> &[usize] {
        &self.all[self.first[site]..self.first[site + 1]]
    }
}

/// The power diagram of sites with weights in space, a Voronoi diagram without.
///
/// ```
/// use axiolid_core::{Aabb, Point3};
/// use axiolid_tetrahedralize::PowerDiagram3;
///
/// let sites = [[0.0; 3], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]].map(Point3::from);
/// let diagram = PowerDiagram3::voronoi(&sites)?;
/// let within = Aabb { min: Point3::splat(-1.0), max: Point3::splat(3.0) };
/// // The first site has the places nearer than one to it along each axis.
/// let cell = diagram.cell(0, &within).expect("a cell in the box");
/// assert_eq!(cell.volume(), 8.0);
/// # Ok::<(), axiolid_tetrahedralize::Regular3Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct PowerDiagram3 {
    sites: Vec<Point3>,
    weights: Vec<f64>,
    neighbours: Neighbours,
}

impl PowerDiagram3 {
    /// The diagram in which each place belongs to the nearest site. Of sites at one place the first
    /// has the cell.
    ///
    /// # Errors
    ///
    /// Those of [`Delaunay3::from_points`].
    pub fn voronoi(sites: &[Point3]) -> Result<Self, Regular3Error> {
        let all = Delaunay3::from_points(sites)?;
        Ok(Self {
            neighbours: Neighbours::new(sites.len(), &all.tetrahedra().tetrahedra),
            sites: sites.to_vec(),
            weights: vec![0.0; sites.len()],
        })
    }

    /// The diagram in which each place `x` belongs to the site with the least `|x - p|^2 - w`.
    ///
    /// # Errors
    ///
    /// Those of [`Regular3::from_points`].
    pub fn new(sites: &[Point3], weights: &[f64]) -> Result<Self, Regular3Error> {
        let all = Regular3::from_points(sites, weights)?;
        Ok(Self {
            neighbours: Neighbours::new(sites.len(), &all.tetrahedra().tetrahedra),
            sites: sites.to_vec(),
            weights: weights.to_vec(),
        })
    }

    /// The sites whose cells touch that of `site`, ascending. None for one without a cell.
    ///
    /// # Panics
    ///
    /// If `site` is no site.
    #[must_use]
    pub fn neighbours(&self, site: usize) -> &[usize] {
        self.neighbours.of(site)
    }

    /// The part of a site's cell in a box; `None` where it has none.
    ///
    /// # Panics
    ///
    /// If `site` is no site.
    #[must_use]
    pub fn cell(&self, site: usize, within: &Aabb) -> Option<PowerCell> {
        if !self.neighbours.shown[site] || !within.is_finite() || within.is_empty() {
            return None;
        }
        let at = self.sites[site];
        // About the site, so that places near it are exact to its scale and not the world's.
        let mut cell = PowerCell::cuboid(within.min - at, within.max - at);
        for &other in self.neighbours.of(site) {
            let way = self.sites[other] - at;
            let far = 0.5 * (way.length_squared() - self.weights[other] + self.weights[site]);
            cell.cut(way, far, other);
            if cell.faces.is_empty() {
                return None;
            }
        }
        cell.close(at);
        Some(cell)
    }
}

/// A face of a [`PowerCell`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CellFace {
    /// The site on the other side, or `None` where the box ends the cell.
    pub neighbour: Option<usize>,
    /// Its corners in [`PowerCell::points`], counter-clockwise from outside.
    pub ring: Vec<usize>,
}

/// A convex cell of a [`PowerDiagram3`].
#[derive(Debug, Clone, PartialEq)]
pub struct PowerCell {
    points: Vec<Point3>,
    faces: Vec<CellFace>,
}

impl PowerCell {
    /// Its corners.
    #[must_use]
    pub fn points(&self) -> &[Point3] {
        &self.points
    }

    /// Its faces; each edge is one of two faces, run both ways.
    #[must_use]
    pub fn faces(&self) -> &[CellFace] {
        &self.faces
    }

    /// Its volume.
    #[must_use]
    pub fn volume(&self) -> f64 {
        let from = self.points[0];
        let fan = |face: &CellFace| -> f64 {
            let at = |k: usize| self.points[face.ring[k]] - from;
            (1..face.ring.len() - 1)
                .map(|k| at(0).dot(at(k).cross(at(k + 1))))
                .sum()
        };
        self.faces.iter().map(fan).sum::<f64>() / 6.0
    }

    fn cuboid(lo: Vec3, hi: Vec3) -> Self {
        let at = |k: usize| {
            let pick = |axis: usize| {
                if k >> axis & 1 == 1 {
                    hi[axis]
                } else {
                    lo[axis]
                }
            };
            Point3::new(pick(0), pick(1), pick(2))
        };
        let faces = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ];
        Self {
            points: (0..8).map(at).collect(),
            faces: faces
                .map(|ring| CellFace {
                    neighbour: None,
                    ring: ring.to_vec(),
                })
                .to_vec(),
        }
    }

    /// Keep what is not past the plane `way . x = far`.
    ///
    /// Each corner is judged once, and each edge cut once for the two faces it is in, so the cell
    /// stays closed however its corners were rounded.
    fn cut(&mut self, way: Vec3, far: f64, neighbour: usize) {
        let past: Vec<f64> = self.points.iter().map(|p| way.dot(*p) - far).collect();
        let used = |k: &usize| past[*k] > 0.0;
        if !self.faces.iter().flat_map(|face| &face.ring).any(used) {
            return;
        }
        // What is left with no corner before the plane is flat, and no cell.
        if !self
            .faces
            .iter()
            .flat_map(|face| &face.ring)
            .any(|k| past[*k] < 0.0)
        {
            self.faces.clear();
            return;
        }
        let mut made: Vec<([usize; 2], usize)> = Vec::new();
        // The new face runs from where each old one is left to where it is entered again.
        let mut rim: Vec<(usize, usize)> = Vec::new();
        let mut faces = Vec::with_capacity(self.faces.len() + 1);
        for face in &self.faces {
            let mut ring = Vec::with_capacity(face.ring.len() + 1);
            let (mut left, mut entered) = (Vec::new(), Vec::new());
            for (i, &a) in face.ring.iter().enumerate() {
                let b = face.ring[(i + 1) % face.ring.len()];
                if past[a] <= 0.0 {
                    ring.push(a);
                }
                if (past[a] > 0.0) == (past[b] > 0.0) {
                    continue;
                }
                let edge = [a.min(b), a.max(b)];
                let at = made.iter().find(|(e, _)| *e == edge).map(|&(_, at)| at);
                let at = at.unwrap_or_else(|| {
                    let [low, high] = edge;
                    let part = past[low] / (past[low] - past[high]);
                    self.points
                        .push(self.points[low].lerp(self.points[high], part));
                    made.push((edge, self.points.len() - 1));
                    self.points.len() - 1
                });
                ring.push(at);
                if past[b] > 0.0 {
                    left.push((ring.len() - 1, at));
                } else {
                    entered.push((ring.len() - 1, at));
                }
            }
            // From each place it is left the ring runs straight on to the next one entered.
            for &(i, at) in &left {
                let next = entered.iter().find(|(j, _)| *j > i).or(entered.first());
                if let Some(&(_, next)) = next {
                    rim.push((next, at));
                }
            }
            if ring.len() > 2 {
                faces.push(CellFace {
                    neighbour: face.neighbour,
                    ring,
                });
            }
        }
        while let Some((start, mut at)) = rim.pop() {
            let mut ring = vec![start];
            while at != start {
                ring.push(at);
                let Some(k) = rim.iter().position(|(from, _)| *from == at) else {
                    break;
                };
                at = rim.swap_remove(k).1;
            }
            if ring.len() > 2 {
                faces.push(CellFace {
                    neighbour: Some(neighbour),
                    ring,
                });
            }
        }
        self.faces = faces;
    }

    /// Drop the corners no face has and move the others to where the site is.
    fn close(&mut self, at: Point3) {
        let mut name = vec![usize::MAX; self.points.len()];
        let mut points = Vec::new();
        for k in self.faces.iter_mut().flat_map(|face| &mut face.ring) {
            if name[*k] == usize::MAX {
                name[*k] = points.len();
                points.push(self.points[*k] + at);
            }
            *k = name[*k];
        }
        self.points = points;
    }
}

/// The power diagram of sites with weights in the plane, a Voronoi diagram without.
///
/// ```
/// use axiolid_core::Point2;
/// use axiolid_tetrahedralize::PowerDiagram2;
///
/// let within = [Point2::ZERO, Point2::new(4.0, 2.0)];
/// let sites = [Point2::new(1.0, 1.0), Point2::new(3.0, 1.0)];
/// let halves = PowerDiagram2::voronoi(&sites, within)?;
/// assert_eq!(halves.cell(0).expect("a cell").area(), 4.0);
/// // The heavier site takes more.
/// let parts = PowerDiagram2::new(&sites, &[0.0, 2.0], within)?;
/// assert_eq!(parts.cell(0).expect("a cell").area(), 3.0);
/// # Ok::<(), axiolid_tetrahedralize::Regular3Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct PowerDiagram2 {
    sites: Vec<Point2>,
    weights: Vec<f64>,
    within: [Point2; 2],
    neighbours: Neighbours,
}

/// A convex cell of a [`PowerDiagram2`].
#[derive(Debug, Clone, PartialEq)]
pub struct PowerCell2 {
    /// Its corners, counter-clockwise.
    pub points: Vec<Point2>,
    /// Per corner the site past the side that starts there, or `None` where the box ends the cell.
    pub neighbours: Vec<Option<usize>>,
}

impl PowerCell2 {
    /// Its area.
    #[must_use]
    pub fn area(&self) -> f64 {
        let from = self.points[0];
        let at = |k: usize| self.points[k] - from;
        (1..self.points.len() - 1)
            .map(|k| at(k).perp_dot(at(k + 1)))
            .sum::<f64>()
            / 2.0
    }
}

impl PowerDiagram2 {
    /// The diagram of the nearest site, in the box from the first corner of `within` to the second.
    ///
    /// # Errors
    ///
    /// As [`PowerDiagram2::new`].
    pub fn voronoi(sites: &[Point2], within: [Point2; 2]) -> Result<Self, Regular3Error> {
        Self::new(sites, &vec![0.0; sites.len()], within)
    }

    /// The diagram in which each place `x` of the box belongs to the site with the least
    /// `|x - p|^2 - w`. Any number of sites will do, one or all in a line too.
    ///
    /// # Errors
    ///
    /// Those of [`Regular3::from_points`]: a site or a corner of the box that is not finite or out of
    /// range, a number of weights other than of sites, and a weight that is not finite. No sites at
    /// all are no points.
    pub fn new(
        sites: &[Point2],
        weights: &[f64],
        within: [Point2; 2],
    ) -> Result<Self, Regular3Error> {
        if sites.is_empty() {
            return Err(Delaunay3Error::NotFullDimensional { dimension: None }.into());
        }
        if weights.len() != sites.len() {
            return Err(Regular3Error::WeightCount {
                weights: weights.len(),
            });
        }
        let all = sites.iter().chain(&within);
        let (lo, hi) = all.fold((within[0], within[0]), |(lo, hi), p| {
            (lo.min(*p), hi.max(*p))
        });
        let weight = |pick: fn(f64, f64) -> f64| weights.iter().copied().fold(weights[0], pick);
        // Past the reach of any site from any place in the box.
        let spread = (hi - lo).length_squared() + (weight(f64::max) - weight(f64::min));
        let height = 4.0 * spread.sqrt().max(f64::MIN_POSITIVE.sqrt());
        let middle = lo.midpoint(hi);
        let mut points: Vec<Point3> = sites.iter().map(|p| p.extend(0.0)).collect();
        for (x, y, z) in [
            (1.0, 0.0, 1.0),
            (-1.0, 0.0, 1.0),
            (0.0, 1.0, -1.0),
            (0.0, -1.0, -1.0),
        ] {
            points.push(Point3::new(
                middle.x + x * height,
                middle.y + y * height,
                z * height,
            ));
        }
        // Weights count by their differences; the far points weigh as much as the lightest.
        let least = weight(f64::min);
        let mut raised = weights.to_vec();
        raised.resize(points.len(), least);
        let all = Regular3::from_points(&points, &raised)?;
        Ok(Self {
            neighbours: Neighbours::new(points.len(), &all.tetrahedra().tetrahedra),
            sites: sites.to_vec(),
            weights: weights.to_vec(),
            within,
        })
    }

    /// The part of a site's cell in the box; `None` where it has none.
    ///
    /// # Panics
    ///
    /// If `site` is no site.
    #[must_use]
    pub fn cell(&self, site: usize) -> Option<PowerCell2> {
        let at = self.sites[site];
        if !self.neighbours.shown[site] {
            return None;
        }
        let [lo, hi] = self.within.map(|p| p - at);
        let corners = [lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)];
        let mut ring: Vec<(Point2, Option<usize>)> = corners.map(|p| (p, None)).to_vec();
        for &other in self.neighbours.of(site) {
            let Some(&there) = self.sites.get(other) else {
                continue;
            };
            let way = there - at;
            let far = 0.5 * (way.length_squared() - self.weights[other] + self.weights[site]);
            let past: Vec<f64> = ring.iter().map(|(p, _)| way.dot(*p) - far).collect();
            if past.iter().all(|&past| past >= 0.0) {
                return None;
            }
            let mut next = Vec::with_capacity(ring.len() + 1);
            for (i, &(p, side)) in ring.iter().enumerate() {
                let j = (i + 1) % ring.len();
                if past[i] <= 0.0 {
                    next.push((p, side));
                }
                if (past[i] > 0.0) != (past[j] > 0.0) {
                    let cut = p.lerp(ring[j].0, past[i] / (past[i] - past[j]));
                    // Leaving, the new side starts; entering, this one goes on.
                    next.push((cut, if past[j] > 0.0 { Some(other) } else { side }));
                }
            }
            ring = next;
            if ring.len() < 3 {
                return None;
            }
        }
        let (points, neighbours) = ring.into_iter().map(|(p, side)| (p + at, side)).unzip();
        Some(PowerCell2 { points, neighbours })
    }
}
