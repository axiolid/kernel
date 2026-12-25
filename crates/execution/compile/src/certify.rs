//! Certify how far a parameterised exact surface lies from a mesh (#232).
//!
//! Used where no construction proof exists and no per-triangle argument
//! applies: a disk swept along a B-spline or an ellipse: the mesh's stations are
//! placed on frames read from the sampled path, so its vertices are not at
//! known surface parameters. The bound is computed against the exact
//! surface alone, by branch and bound over its parameter domain:
//!
//! - A cell `X` with centre `x_c` and half-widths `h` maps into
//!   `T(x_c) + DT(x_c) [-h, h] + B(e2)`, a parallelogram grown by a ball,
//!   by Taylor's theorem with `e2 = 1/2 (A h_x^2 + 2 B h_x h_y + C h_y^2)`
//!   and `A, B, C` certified bounds on `|T_xx|, |T_xy|, |T_yy|` over `X`.
//! - The distance to the mesh is 1-Lipschitz, and the distance to one
//!   triangle is convex, so over a piece of the parallelogram it is at most
//!   the largest of its corners' distances to any one triangle. Taking the
//!   best triangle per piece and the worst piece bounds the distance from
//!   every point of the parallelogram to the mesh; adding `e2` bounds it
//!   over `T(X)`.
//! - The exact distance from `T(x_c)` to the mesh is a sample of the true
//!   maximum, so it bounds that maximum from below.
//!
//! Cells are split, worst upper bound first, until the worst is within 10%
//! of the best lower bound (or a tenth of the target, below which the gap
//! does not matter), or below a level the caller says is enough
//! (`certify_within`), or the work budget runs out. A bound within 10% of
//! the lower bound but over the level, while the lower bound is under it,
//! is not settled: the level decides. The returned value is
//! the worst upper bound over all cells, so stopping early only loosens it.
//!
//! A long tube's mesh (#252) is long, thin quads, each split along a
//! diagonal and slightly twisted, and a cell is only covered once it lies
//! in one triangle or one flat region: cut across its longer side every
//! time, every cell along every quad edge shrinks to the bound's size in
//! both directions and the work cap runs out first. `certify_thin_quads`
//! joins quads twisted by up to a given thickness as flat regions (the
//! thickness is added to the bound, as for any region) and cuts each cell
//! both ways, keeping the cut whose halves are clearly lower together
//! (within an aspect ratio of [`MAX_ASPECT`]), so a cell across a long
//! edge is cut across it only.
//!
//! A patch may be trimmed (a face of an exact B-rep, #235): it then says
//! how each cell lies against its domain ([`Coverage`]). A cell certainly
//! outside is dropped; one that may meet the domain's boundary is bounded
//! whole, which covers its part inside, but its centre does not raise the
//! lower bound, since it may lie off the face.
//!
//! Bounded whole, a boundary cell counts its overhang past the trim, so
//! the bound shrinks only with the cells' size. Where the patch is affine
//! (second-derivative bounds exactly zero, a plane, #314) it may instead
//! give convex pieces holding the cell's part in the domain
//! ([`Patch::clip`]); the image of a piece is the piece mapped by the jet,
//! and the distance to one triangle is convex, so the corners' largest
//! distance bounds it, as for the parallelogram's pieces. When every patch
//! is affine ([`certify_affine`]) the search has no target: it stops
//! within 10% of the best lower bound, at the mesh's rounding, or at the
//! work cap, and at the budget only once the lower bound shows a real
//! deviation (far above the rounding).
//!
//! Besides single triangles, a piece may be covered by a flat region of
//! the mesh (edge-connected coplanar triangles, [`flat`]): without that,
//! every edge inside a planar face or a cylinder facet would have to be
//! resolved down to the bound's own size. A piece that ends where the region
//! does, as every piece along a trim does, is covered up to there (#468), so a
//! mesh that is the exact result settles at once.
//!
//! Where the patch says how a triangle lies over its surface ([`Patch::over`]), a cell
//! under the feet of the triangles about it is bounded by their distance alone,
//! however many they are and however the surface bends ([`cover`], #563). A cell
//! then need not shrink to a facet's edges, only to where the triangles end.
//!
//! The patches need not be a surface: they may be a mesh's triangles and the
//! target a witness mesh built on an exact result, which bounds the mesh's
//! distance to that result ([`certify_affine_capped`], #329).

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use axiolid_core::{Point2, Point3, Scalar, Vec3};
use axiolid_mesh::TriMesh;

mod cover;
mod flat;

pub(crate) use cover::Over;

/// A parameterised piece of the exact surface.
pub(crate) trait Patch {
    /// Point and first partials at `(x, y)`; `None` where undefined.
    fn jet(&self, x: Scalar, y: Scalar) -> Option<(Point3, Vec3, Vec3)>;
    /// Certified `sup |T_xx|, |T_xy|, |T_yy|` over the box.
    fn second(&self, x: (Scalar, Scalar), y: (Scalar, Scalar)) -> Option<[Scalar; 3]>;
    /// Where the box lies against the patch's domain. A patch whose domain
    /// is the whole box (the default) covers every cell; a trimmed face
    /// ([`crate::deviation`]'s boolean results) drops a cell only when it is
    /// certainly outside.
    fn coverage(&self, _x: (Scalar, Scalar), _y: (Scalar, Scalar)) -> Coverage {
        Coverage::Inside
    }
    /// Convex polygons in parameters whose union holds every point of the
    /// box that may lie in the patch's domain (#314), or `None` (the
    /// default) to bound the box whole. Asked only of a
    /// [`Coverage::Boundary`] cell whose second-derivative bounds are
    /// exactly zero: the patch is affine there, so its image is the
    /// polygons mapped by its jet, with no Taylor remainder.
    fn clip(&self, _x: (Scalar, Scalar), _y: (Scalar, Scalar)) -> Option<Vec<Vec<Point2>>> {
        None
    }

    /// How a mesh triangle lies over the surface, where each of its points has
    /// one foot there and the feet turn the same way ([`cover`]).
    fn over(&self, _triangle: &[Point3; 3]) -> Option<Over> {
        None
    }
}

/// Where a cell lies against its patch's domain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Coverage {
    /// Every point of the cell is in the domain.
    Inside,
    /// The cell may meet the domain's boundary: it is kept and bounded
    /// whole, which covers its part in the domain, but its centre is not a
    /// certain domain point, so it does not raise the lower bound.
    Boundary,
    /// No point of the cell is in the domain: the cell is dropped.
    Outside,
}

/// One parameter box of one patch.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Cell {
    pub patch: usize,
    pub x: (Scalar, Scalar),
    pub y: (Scalar, Scalar),
}

/// Cell evaluations before the search stops and reports what it has.
const MAX_CELLS: usize = 1 << 19;
/// Stop once the worst upper bound is within this factor of the best
/// lower bound.
const TIGHT: Scalar = 1.1;
/// A cell whose image is this small relative to the target is not split.
const SMALLEST: Scalar = 1e-4;

struct Scored {
    upper: Scalar,
    cell: Cell,
}

impl PartialEq for Scored {
    fn eq(&self, other: &Self) -> bool {
        self.upper.total_cmp(&other.upper) == Ordering::Equal
    }
}
impl Eq for Scored {}
impl PartialOrd for Scored {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Scored {
    fn cmp(&self, other: &Self) -> Ordering {
        self.upper.total_cmp(&other.upper)
    }
}

/// A certified upper bound on the distance from every point of the
/// patches' cells to the mesh; `None` when a patch cannot be bounded
/// somewhere (an undefined point, an unbounded derivative) or the mesh has
/// no triangle.
#[cfg(test)]
pub(crate) fn certify(
    patches: &[&dyn Patch],
    cells: Vec<Cell>,
    mesh: &TriMesh,
    target: Scalar,
) -> Option<Scalar> {
    certify_within(patches, cells, mesh, target, 0.0)
}

/// [`certify`], also settling as soon as the worst upper bound is at most
/// `enough`: a caller that only needs to know the bound is within a budget
/// stops there instead of tightening it to the sampled maximum.
pub(crate) fn certify_within(
    patches: &[&dyn Patch],
    cells: Vec<Cell>,
    mesh: &TriMesh,
    target: Scalar,
    enough: Scalar,
) -> Option<Scalar> {
    certify_with(patches, cells, mesh, target, enough, Search::default())
}

/// [`certify_within`] for a curved mesh of long, thin, slightly twisted
/// quads, such as a long tube's (#252): flat regions may be up to
/// `flatness` thick ([`flat::Flat::with_flatness`]), and each cell is
/// split the way that lowers its halves more (within [`MAX_ASPECT`]), so a
/// cell across a quad's long edge is cut across it rather than shrunk
/// along it as well.
pub(crate) fn certify_thin_quads(
    patches: &[&dyn Patch],
    cells: Vec<Cell>,
    mesh: &TriMesh,
    target: Scalar,
    enough: Scalar,
    flatness: Scalar,
) -> Option<Scalar> {
    let search = Search {
        flatness,
        best_split: true,
        ..Search::default()
    };
    certify_with(patches, cells, mesh, target, enough, search)
}

/// [`certify`] for patches that are all affine over their domains (an
/// exact result whose faces are all planes, #314): boundary cells are
/// bounded over their [`Patch::clip`] pieces, so the bound converges to the
/// measured distance, and the search runs to within [`TIGHT`] of the
/// sampled maximum or to the mesh's rounding; [`MAX_CELLS`] still caps it.
///
/// `enough` settles it too, but only once a real deviation is shown,
/// above [`DEVIATING`] times the rounding: by the sampled lower bound, or
/// by `shown`, one the caller adds to the result anyway (a warped
/// operand's slab width, #266). A mesh off the exact result stops once it
/// fits the budget, as [`certify_within`] does, while one at rounding is
/// never stopped by the budget, which would report just under it.
pub(crate) fn certify_affine(
    patches: &[&dyn Patch],
    cells: Vec<Cell>,
    mesh: &TriMesh,
    enough: Scalar,
    shown: Scalar,
) -> Option<Scalar> {
    let search = Search {
        affine: true,
        shown,
        ..Search::default()
    };
    certify_with(patches, cells, mesh, 0.0, enough, search)
}

/// [`certify_affine`] that stops after `max_cells` cell evaluations rather
/// than [`MAX_CELLS`], reporting the worst bound it has then (#329).
pub(crate) fn certify_affine_capped(
    patches: &[&dyn Patch],
    cells: Vec<Cell>,
    mesh: &TriMesh,
    enough: Scalar,
    shown: Scalar,
    max_cells: usize,
) -> Option<Scalar> {
    let search = Search {
        affine: true,
        shown,
        max_cells: Some(max_cells),
        ..Search::default()
    };
    certify_with(patches, cells, mesh, 0.0, enough, search)
}

/// How many times the rounding an affine search's sampled lower bound must
/// exceed before the budget may settle it ([`certify_affine`]). A sample is
/// a point-to-triangle distance from a point evaluated on the exact
/// surface. It errs only upward, by up to a few `1e-12` on the sliver
/// triangles of a union's faces (#376), which stays below the rounding; a
/// mesh that is the exact result usually samples within a few ulps of its
/// scale (`2e-14` for the 3.67 m wall of #314, where the rounding is
/// `1.2e-12`): three decades above the rounding is no rounding, and still
/// six below a millimetre budget at that scale, so every deviation a
/// budget could be met with is seen as one.
const DEVIATING: Scalar = 1e3;

fn certify_with(
    patches: &[&dyn Patch],
    cells: Vec<Cell>,
    mesh: &TriMesh,
    target: Scalar,
    enough: Scalar,
    search: Search,
) -> Option<Scalar> {
    let index = TriangleIndex::with_flatness(mesh, search.flatness, enough)?;
    let mut lower: Scalar = 0.0;
    let mut heap = BinaryHeap::with_capacity(cells.len());
    let mut work = 0_usize;
    for cell in cells {
        let patch = patches[cell.patch];
        let coverage = patch.coverage(cell.x, cell.y);
        if coverage == Coverage::Outside {
            continue;
        }
        let (upper, sample) = evaluate(patch, &cell, coverage, &index)?;
        if coverage == Coverage::Inside {
            lower = lower.max(sample);
        }
        heap.push(Scored { upper, cell });
        work += 1;
    }
    // An affine search (#314) has no budget or target to stop at: it
    // tightens to the sampled maximum, or to the rounding of the mesh's
    // coordinates, below which neither bound nor sample means anything.
    let (stop, smallest) = if search.affine {
        (index.rounding, index.rounding)
    } else {
        ((0.1 * target).max(enough), SMALLEST * target)
    };
    while let Some(top) = heap.pop() {
        // Within TIGHT of the lower bound is tight enough, unless the
        // budget falls inside that gap: a worst case under the budget
        // whose bound is just over it is a miss only by the search's slack,
        // so it tightens until the budget settles it (#378).
        let straddles = lower <= enough && enough < top.upper;
        let settled = top.upper <= stop
            || (top.upper <= TIGHT * lower && !straddles)
            || (search.affine && top.upper <= enough && lower.max(search.shown) > DEVIATING * stop);
        let cell = top.cell;
        let patch = patches[cell.patch];
        let (_, du, dv) = patch.jet(mid(cell.x), mid(cell.y))?;
        let extent_x = du.length() * (cell.x.1 - cell.x.0);
        let extent_y = dv.length() * (cell.y.1 - cell.y.0);
        let tiny = extent_x.max(extent_y) <= smallest;
        if settled || tiny || work >= search.max_cells.unwrap_or(MAX_CELLS) {
            return Some(top.upper * (1.0 + 1e-9));
        }
        let along_x = split(&cell, true);
        let along_y = split(&cell, false);
        let floor = smallest;
        // Where the surface is straight one way, facets are long strips that
        // way, and only cuts across the strips lower a bound (#563). A tube's
        // search has a rule of its own for that.
        let ruled = !search.best_split
            && patch
                .second(cell.x, cell.y)
                .is_some_and(|[a, _, c]| (a == 0.0) != (c == 0.0));
        let both_ways = search.best_split || ruled;
        let halves = if !both_ways || extent_x <= floor || extent_y <= floor {
            // One side is already at the resolution floor: cut the other.
            let across_x = if both_ways {
                extent_y <= floor
            } else {
                extent_x >= extent_y
            };
            scored(patch, if across_x { along_x } else { along_y }, &index)?
        } else {
            // Both ways, keeping the pair whose halves are lower together:
            // a cell across a long edge of thin triangles is cut across
            // it into one clean half and one still across, where a cut
            // along it leaves both halves across and no lower (#252).
            work += 2;
            let a = scored(patch, along_x, &index)?;
            let b = scored(patch, along_y, &index)?;
            let better = |other: &Halves, usual: &Halves| {
                if !ruled {
                    let total = |pair: &Halves| pair.iter().flatten().map(|s| s.0).sum::<Scalar>();
                    return total(other) < CLEARLY_BETTER * total(usual);
                }
                // By what the worse half has left above a sampled distance,
                // below which no cut takes a bound: of the whole bound a good
                // cut gains little near the end (#563). Not by both halves'
                // sum: along a trim, a cut that settles one half and leaves
                // the other as it was has the lower one time after time.
                let known = certain_samples(other, usual).fold(lower, Scalar::max);
                let left = |pair: &Halves| {
                    let left = pair.iter().flatten().map(|s| (s.0 - known).max(0.0));
                    left.fold(0.0, Scalar::max)
                };
                // Nor by the usual cut alone, which may raise one half before the
                // next cut lowers it: a cut that leaves the cell's own bound as it
                // was leads nowhere.
                let own = (top.upper - known).max(0.0);
                left(other) < CLEARLY_BETTER * left(usual).min(own)
            };
            // The usual cut (across the longer side) unless the other is
            // clearly better: a marginal gain is no reason to keep
            // shrinking one side of a cell that also needs the other cut.
            let (usual, other) = if extent_x >= extent_y { (a, b) } else { (b, a) };
            // Never thinner than `MAX_ASPECT` to one: a sliver along an
            // edge that also crosses a vertex needs its long side cut.
            let (long, short) = (extent_x.max(extent_y), extent_x.min(extent_y));
            if long < MAX_ASPECT * 0.5 * short && better(&other, &usual) {
                other
            } else {
                usual
            }
        };
        for (upper, sample, half, coverage) in halves.into_iter().flatten() {
            if coverage == Coverage::Inside {
                lower = lower.max(sample);
            }
            heap.push(Scored { upper, cell: half });
            work += 1;
        }
    }
    Some(0.0)
}

/// The cut across a cell's shorter side is taken only when its worse half
/// is below this fraction of the usual cut's.
const CLEARLY_BETTER: Scalar = 0.9;

/// Largest metric aspect ratio the best-split search cuts a cell to.
const MAX_ASPECT: Scalar = 256.0;

/// How the search refines.
#[derive(Debug, Clone, Copy, Default)]
struct Search {
    /// Thickest flat region joined ([`flat::Flat::with_flatness`]).
    flatness: Scalar,
    /// Split each cell both ways and keep the better pair, instead of
    /// across its longer side.
    best_split: bool,
    /// Every patch is affine ([`certify_affine`]): stop within [`TIGHT`]
    /// of the sampled maximum or at the mesh's rounding, and at the budget
    /// only once a real deviation is shown.
    affine: bool,
    /// A deviation the caller adds to the bound anyway: shown, like a
    /// sampled one.
    shown: Scalar,
    /// Cell evaluations before the search stops; [`MAX_CELLS`] when `None`.
    max_cells: Option<usize>,
}

/// The two halves of `cell`, cut across `x` or across `y`.
fn split(cell: &Cell, across_x: bool) -> [Cell; 2] {
    if across_x {
        let m = mid(cell.x);
        [
            Cell {
                x: (cell.x.0, m),
                ..*cell
            },
            Cell {
                x: (m, cell.x.1),
                ..*cell
            },
        ]
    } else {
        let m = mid(cell.y);
        [
            Cell {
                y: (cell.y.0, m),
                ..*cell
            },
            Cell {
                y: (m, cell.y.1),
                ..*cell
            },
        ]
    }
}

/// Each half's `(upper, centre sample, cell, coverage)`, `None` for a
/// half certainly outside its patch's domain.
type Halves = [Option<(Scalar, Scalar, Cell, Coverage)>; 2];

/// Score both halves of a cut; see [`Halves`].
fn scored(patch: &dyn Patch, halves: [Cell; 2], index: &TriangleIndex) -> Option<Halves> {
    let mut out = [None, None];
    for (slot, half) in out.iter_mut().zip(halves) {
        let coverage = patch.coverage(half.x, half.y);
        if coverage == Coverage::Outside {
            continue;
        }
        let (upper, sample) = evaluate(patch, &half, coverage, index)?;
        *slot = Some((upper, sample, half, coverage));
    }
    Some(out)
}

/// The centre samples of the halves certainly inside their domains.
fn certain_samples<'a>(a: &'a Halves, b: &'a Halves) -> impl Iterator<Item = Scalar> + 'a {
    let scored = a.iter().chain(b).flatten();
    scored
        .filter(|half| half.3 == Coverage::Inside)
        .map(|half| half.1)
}

fn mid(range: (Scalar, Scalar)) -> Scalar {
    0.5 * (range.0 + range.1)
}

/// Pieces per side the parallelogram is cut into.
const PIECES: usize = 2;

/// The corners of a piece in the lattice of `PIECES + 1` points a side. With
/// two pieces a side the lattice's middle is a corner of each.
fn piece_corners(piece: usize) -> [usize; 4] {
    let side = PIECES + 1;
    let (i, j) = (piece / PIECES, piece % PIECES);
    let at = |i: usize, j: usize| i * side + j;
    [at(i, j), at(i + 1, j), at(i, j + 1), at(i + 1, j + 1)]
}

/// `(upper bound over the cell, exact distance at its centre)`.
fn evaluate(
    patch: &dyn Patch,
    cell: &Cell,
    coverage: Coverage,
    index: &TriangleIndex,
) -> Option<(Scalar, Scalar)> {
    let (q, du, dv) = patch.jet(mid(cell.x), mid(cell.y))?;
    let [a, b, c] = patch.second(cell.x, cell.y)?;
    let (hx, hy) = (0.5 * (cell.x.1 - cell.x.0), 0.5 * (cell.y.1 - cell.y.0));
    let e2 = 0.5 * (a * hx * hx + 2.0 * b * hx * hy + c * hy * hy);
    let reach = du.length() * hx + dv.length() * hy;
    let centre = index.nearest(q);
    if !(e2.is_finite() && reach.is_finite() && centre.is_finite()) {
        return None;
    }
    let candidates = index.within(q, centre + 2.0 * reach);
    // An affine cell across its domain's boundary (#314): only its part in
    // the domain is bounded, so the overhang past a trim edge does not
    // count.
    if coverage == Coverage::Boundary && [a, b, c] == [0.0; 3] {
        if let Some(pieces) = patch.clip(cell.x, cell.y) {
            let origin = Point2::new(mid(cell.x), mid(cell.y));
            let image = |p: Point2| q + du * (p.x - origin.x) + dv * (p.y - origin.y);
            let mut worst: Scalar = 0.0;
            for piece in &pieces {
                let corners: Vec<Point3> = piece.iter().map(|&p| image(p)).collect();
                worst = worst.max(piece_bound(&corners, &candidates, index));
            }
            // The image is the jet's, evaluated in floating point: its
            // rounding at the cell's coordinates.
            let rounding = 8.0 * Scalar::EPSILON * (q.abs().max_element() + reach);
            let upper = worst + rounding;
            return upper.is_finite().then_some((upper, centre));
        }
    }
    // Under the feet of the triangles about it a cell is within their distance,
    // whatever its size ([`cover`], #563).
    if [a, b, c] != [0.0; 3] {
        let origin = Point2::new(mid(cell.x), mid(cell.y));
        let image = |p: Point2| q + du * (p.x - origin.x) + dv * (p.y - origin.y);
        let whole = || {
            let (x, y) = (cell.x, cell.y);
            vec![[(x.0, y.0), (x.1, y.0), (x.1, y.1), (x.0, y.1)]
                .map(Point2::from)
                .to_vec()]
        };
        let pieces = match coverage {
            Coverage::Boundary => patch.clip(cell.x, cell.y).unwrap_or_else(whole),
            _ => whole(),
        };
        let pieces: Vec<Vec<Point3>> = pieces
            .iter()
            .map(|piece| piece.iter().map(|&p| image(p)).collect())
            .collect();
        let around = cover::Around {
            patch: cell.patch,
            centre: q,
            reach,
            stray: e2,
            normal: du.cross(dv).normalize_or_zero(),
            pieces: &pieces,
            candidates: &candidates,
        };
        if let Some(upper) = index.cover.bound(index, &around, |t| patch.over(t)) {
            return Some((upper, centre));
        }
    }
    // The lattice of the pieces' corners.
    let side = PIECES + 1;
    let mut points = Vec::with_capacity(side * side);
    for i in 0..side {
        for j in 0..side {
            let sx = -1.0 + 2.0 * i as Scalar / PIECES as Scalar;
            let sy = -1.0 + 2.0 * j as Scalar / PIECES as Scalar;
            points.push(q + du * (sx * hx) + dv * (sy * hy));
        }
    }
    // Each piece's best triangle, by its corners' largest distance. Every
    // piece has the middle for a corner, so a triangle no nearer to it than
    // the pieces' bounds are is none's best, and its other distances are not
    // asked for. From the one nearest the middle, few others are left (#563).
    let middles: Vec<Scalar> = candidates.iter().map(|&t| index.distance(q, t)).collect();
    let first = (0..candidates.len()).min_by(|&a, &b| middles[a].total_cmp(&middles[b]));
    let mut bests = [Scalar::INFINITY; PIECES * PIECES];
    for k in first.into_iter().chain(0..candidates.len()) {
        if middles[k] >= bests.iter().copied().fold(0.0, Scalar::max) {
            continue;
        }
        let distances: Vec<Scalar> = points
            .iter()
            .map(|&p| index.distance(p, candidates[k]))
            .collect();
        for (piece, best) in bests.iter_mut().enumerate() {
            let farthest = piece_corners(piece)
                .into_iter()
                .map(|c| distances[c])
                .fold(0.0, Scalar::max);
            *best = best.min(farthest);
        }
    }
    let mut worst: Scalar = 0.0;
    for (piece, &best) in bests.iter().enumerate() {
        let corners = piece_corners(piece);
        // A flat region may cover the piece where no one triangle does.
        let around = [corners[0], corners[1], corners[3], corners[2]].map(|c| points[c]);
        let best = index.flat.bound(&around, &candidates, best);
        worst = worst.max(best);
    }
    let upper = worst + e2;
    upper.is_finite().then_some((upper, centre))
}

/// A bound on the distance to the mesh over the convex polygon `corners`
/// (in order around it): the best one triangle by its corners' largest
/// distance (the distance to one triangle is convex), or a flat region.
fn piece_bound(corners: &[Point3], candidates: &[usize], index: &TriangleIndex) -> Scalar {
    let best = candidates
        .iter()
        .map(|&t| {
            corners
                .iter()
                .map(|&p| index.distance(p, t))
                .fold(0.0, Scalar::max)
        })
        .fold(Scalar::INFINITY, Scalar::min);
    index.flat.bound(corners, candidates, best)
}

/// Triangles of a mesh in a bounding-volume hierarchy, for exact nearest
/// distances and range queries.
pub(crate) struct TriangleIndex {
    triangles: Vec<[Point3; 3]>,
    nodes: Vec<Node>,
    order: Vec<usize>,
    flat: flat::Flat,
    cover: cover::Cover,
    /// The rounding of the mesh's coordinates, [`ROUNDING_ULPS`] of its
    /// scale: an affine search ([`certify_affine`]) stops there.
    rounding: Scalar,
}

/// Ulps of the mesh's scale an affine search settles at: above the flat
/// regions' own rounding (`64` ulps, [`flat`]), so a piece a region covers
/// settles at once.
const ROUNDING_ULPS: Scalar = 1024.0;

struct Node {
    lo: Vec3,
    hi: Vec3,
    /// Leaf: `order[start..end]`; inner: children `start` and `end`.
    start: usize,
    end: usize,
    leaf: bool,
}

const LEAF: usize = 8;

impl TriangleIndex {
    #[cfg(test)]
    pub(crate) fn new(mesh: &TriMesh) -> Option<Self> {
        Self::with_flatness(mesh, 0.0, 0.0)
    }

    /// [`Self::new`] with flat regions up to `flatness` thick, and cells covered
    /// by triangles up to `enough` off their surface ([`cover`]).
    fn with_flatness(mesh: &TriMesh, flatness: Scalar, enough: Scalar) -> Option<Self> {
        let (triangles, ids): (Vec<[Point3; 3]>, Vec<[u32; 3]>) = mesh
            .indices
            .as_chunks::<3>()
            .0
            .iter()
            .filter_map(|t| {
                let corners = [0, 1, 2].map(|k| mesh.positions.get(t[k] as usize).copied());
                match corners {
                    [Some(a), Some(b), Some(c)] => Some(([a, b, c], [t[0], t[1], t[2]])),
                    _ => None,
                }
            })
            .filter(|(t, _)| t.iter().all(|p| p.is_finite()))
            .unzip();
        if triangles.is_empty() {
            return None;
        }
        let flat = flat::Flat::with_flatness(&triangles, &ids, flatness);
        let (lo, hi) = triangles.iter().flatten().fold(
            (
                Vec3::splat(Scalar::INFINITY),
                Vec3::splat(Scalar::NEG_INFINITY),
            ),
            |(lo, hi), p| (lo.min(*p), hi.max(*p)),
        );
        let scale = (hi - lo)
            .length()
            .max(lo.abs().max_element())
            .max(hi.abs().max_element());
        let mut index = Self {
            order: (0..triangles.len()).collect(),
            triangles,
            nodes: Vec::new(),
            flat,
            cover: cover::Cover::new(&ids, enough, 64.0 * Scalar::EPSILON * scale),
            rounding: ROUNDING_ULPS * Scalar::EPSILON * scale,
        };
        let count = index.order.len();
        index.build(0, count);
        Some(index)
    }

    fn bounds(&self, range: &[usize]) -> (Vec3, Vec3) {
        let mut lo = Vec3::splat(Scalar::INFINITY);
        let mut hi = Vec3::splat(Scalar::NEG_INFINITY);
        for &t in range {
            for p in self.triangles[t] {
                lo = lo.min(p);
                hi = hi.max(p);
            }
        }
        (lo, hi)
    }

    fn build(&mut self, start: usize, end: usize) -> usize {
        let (lo, hi) = self.bounds(&self.order[start..end]);
        let id = self.nodes.len();
        self.nodes.push(Node {
            lo,
            hi,
            start,
            end,
            leaf: true,
        });
        if end - start <= LEAF {
            return id;
        }
        let extent = hi - lo;
        let axis = if extent.x >= extent.y && extent.x >= extent.z {
            0
        } else if extent.y >= extent.z {
            1
        } else {
            2
        };
        let key = |t: &[Point3; 3]| (t[0][axis] + t[1][axis] + t[2][axis]) / 3.0;
        let triangles = &self.triangles;
        self.order[start..end].sort_by(|&a, &b| key(&triangles[a]).total_cmp(&key(&triangles[b])));
        let middle = start + (end - start) / 2;
        let left = self.build(start, middle);
        let right = self.build(middle, end);
        self.nodes[id] = Node {
            lo,
            hi,
            start: left,
            end: right,
            leaf: false,
        };
        id
    }

    fn box_distance(node: &Node, p: Point3) -> Scalar {
        let d = (node.lo - p).max(p - node.hi).max(Vec3::ZERO);
        d.length()
    }

    /// Exact distance from `p` to triangle `t`.
    pub(crate) fn distance(&self, p: Point3, t: usize) -> Scalar {
        point_triangle_distance(p, self.triangles[t])
    }

    /// Exact distance from `p` to the nearest triangle.
    pub(crate) fn nearest(&self, p: Point3) -> Scalar {
        let mut best = Scalar::INFINITY;
        let mut stack = vec![0_usize];
        while let Some(id) = stack.pop() {
            let node = &self.nodes[id];
            if Self::box_distance(node, p) >= best {
                continue;
            }
            if node.leaf {
                for &t in &self.order[node.start..node.end] {
                    best = best.min(self.distance(p, t));
                }
            } else {
                let (a, b) = (node.start, node.end);
                let (da, db) = (
                    Self::box_distance(&self.nodes[a], p),
                    Self::box_distance(&self.nodes[b], p),
                );
                if da <= db {
                    stack.push(b);
                    stack.push(a);
                } else {
                    stack.push(a);
                    stack.push(b);
                }
            }
        }
        best
    }

    /// Every triangle whose box is within `radius` of `p`.
    pub(crate) fn within(&self, p: Point3, radius: Scalar) -> Vec<usize> {
        let mut out = Vec::new();
        let mut stack = vec![0_usize];
        while let Some(id) = stack.pop() {
            let node = &self.nodes[id];
            if Self::box_distance(node, p) > radius {
                continue;
            }
            if node.leaf {
                out.extend_from_slice(&self.order[node.start..node.end]);
            } else {
                stack.push(node.start);
                stack.push(node.end);
            }
        }
        out
    }
}

/// Distance from `p` to a triangle (Ericson, Real-Time Collision Detection
/// 5.1.5); a triangle with no area is measured as its three edges.
pub(crate) fn point_triangle_distance(p: Point3, [a, b, c]: [Point3; 3]) -> Scalar {
    let (ab, ac, ap) = (b - a, c - a, p - a);
    let area = ab.cross(ac).length_squared();
    let scale = ab.length_squared().max(ac.length_squared());
    if area <= 1e-24 * scale * scale || area.is_nan() {
        return segment_distance(p, a, b)
            .min(segment_distance(p, b, c))
            .min(segment_distance(p, c, a));
    }
    let (d1, d2) = (ab.dot(ap), ac.dot(ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return ap.length();
    }
    let bp = p - b;
    let (d3, d4) = (ab.dot(bp), ac.dot(bp));
    if d3 >= 0.0 && d4 <= d3 {
        return bp.length();
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return (p - (a + ab * v)).length();
    }
    let cp = p - c;
    let (d5, d6) = (ab.dot(cp), ac.dot(cp));
    if d6 >= 0.0 && d5 <= d6 {
        return cp.length();
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return (p - (a + ac * w)).length();
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return (p - (b + (c - b) * w)).length();
    }
    let denom = 1.0 / (va + vb + vc);
    let (v, w) = (vb * denom, vc * denom);
    (p - (a + ab * v + ac * w)).length()
}

fn segment_distance(p: Point3, a: Point3, b: Point3) -> Scalar {
    let ab = b - a;
    let len = ab.length_squared();
    let t = if len > 0.0 {
        ((p - a).dot(ab) / len).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - (a + ab * t)).length()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cylinder of radius `r` about z, in angle and height.
    struct Cylinder(Scalar);

    impl Patch for Cylinder {
        fn jet(&self, phi: Scalar, z: Scalar) -> Option<(Point3, Vec3, Vec3)> {
            let (s, c) = phi.sin_cos();
            Some((
                Point3::new(self.0 * c, self.0 * s, z),
                Vec3::new(-self.0 * s, self.0 * c, 0.0),
                Vec3::Z,
            ))
        }

        fn second(&self, _x: (Scalar, Scalar), _y: (Scalar, Scalar)) -> Option<[Scalar; 3]> {
            Some([self.0, 0.0, 0.0])
        }
    }

    /// The face of a circumscribed prism tangent at angle 0: the parallelogram
    /// of the cell lies in it, every corner at distance zero, so the whole
    /// bound is the Taylor remainder, and the exact surface curves away
    /// from the face by `r (1 - cos h)` at the cell's edge.
    #[test]
    fn the_taylor_remainder_carries_a_cell_whose_corners_touch_the_mesh() {
        let r = 1.0;
        // One triangle of the face covers the whole cell, so no piece of
        // the parallelogram straddles a diagonal.
        let face = TriMesh::new(
            vec![
                Point3::new(r, -1.0, -1.0),
                Point3::new(r, 1.0, -1.0),
                Point3::new(r, 0.0, 3.0),
            ],
            vec![0, 1, 2],
        );
        let h = 0.2;
        let cell = Cell {
            patch: 0,
            x: (-h, h),
            y: (0.2, 0.8),
        };
        let bound = certify(&[&Cylinder(r)], vec![cell], &face, 1e3).unwrap();
        let measured = r * (1.0 - h.cos());
        assert!(bound >= measured, "{bound} below the edge's {measured}");
        assert!(bound <= 1.1 * 0.5 * r * h * h, "{bound}");
    }

    /// Two faces of a circumscribed prism meeting over angle 0: the exact
    /// surface is furthest from them there, at the cell's centre, and only
    /// the corner furthest from each face covers it.
    #[test]
    fn a_cell_over_a_prism_edge_is_bounded_by_its_far_corners() {
        let r = 1.0;
        let half = core::f64::consts::PI / 12.0;
        let big = r / half.cos();
        let at = |angle: Scalar, z: Scalar| Point3::new(big * angle.cos(), big * angle.sin(), z);
        let prism = TriMesh::new(
            vec![
                at(-2.0 * half, 0.0),
                at(0.0, 0.0),
                at(2.0 * half, 0.0),
                at(-2.0 * half, 1.0),
                at(0.0, 1.0),
                at(2.0 * half, 1.0),
            ],
            vec![0, 1, 4, 0, 4, 3, 1, 2, 5, 1, 5, 4],
        );
        let h = 0.1;
        let cell = Cell {
            patch: 0,
            x: (-h, h),
            y: (0.2, 0.8),
        };
        let bound = certify(&[&Cylinder(r)], vec![cell], &prism, 1e3).unwrap();
        let measured = r * (1.0 - half.cos());
        assert!(bound >= measured, "{bound} below the centre's {measured}");
    }

    #[test]
    fn point_triangle_distance_matches_brute_force() {
        let t = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.2, 0.1),
            Point3::new(0.3, 1.1, -0.2),
        ];
        for i in 0..20 {
            for j in 0..20 {
                let p = Point3::new(-0.5 + 0.1 * i as Scalar, -0.5 + 0.1 * j as Scalar, 0.37);
                let mut brute = Scalar::INFINITY;
                for u in 0..=200 {
                    for v in 0..=(200 - u) {
                        let (u, v) = (u as Scalar / 200.0, v as Scalar / 200.0);
                        let q = t[0] + (t[1] - t[0]) * u + (t[2] - t[0]) * v;
                        brute = brute.min((p - q).length());
                    }
                }
                let exact = point_triangle_distance(p, t);
                assert!(
                    exact <= brute + 1e-12 && brute - exact < 0.02,
                    "{exact} vs {brute}"
                );
            }
        }
    }
}
