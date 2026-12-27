//! Deterministic scalar CPU triangle coverage.
//!
//! Coverage emits [`SurfaceHit`]s only. A triangle has no thickness, so it can
//! never produce an occupancy span here; occupancy is a separate, explicit
//! construction over a closed shell (see [`LayeredField::derive_occupancy`]).

use core::ops::Range;

use axiolid_core::{Point3, Scalar, Vec3};

use crate::{
    FieldConfig, FieldEvidence, LayeredCell, LayeredField, LayeredFieldBuilder, LayeredFieldError,
    SurfaceFacing, SurfaceHit,
};

// Re-exported rather than redefined: this crate used to carry its own
// `Triangle3`, which made the most reusable 3D primitive in the kernel
// reachable only by depending on field sampling. The type now lives in
// `axiolid_core` beside the other primitives, and this alias keeps the
// existing `axiolid_field_ops::Triangle3` path working for consumers.
pub use axiolid_core::Triangle3;

/// Rows made before their hits are counted against the budget.
const ROWS: usize = 256;

/// The scalar reference provider for triangle coverage.
///
/// Traversal order is row-major over `(x, y)` and input order within a cell, so
/// repeated runs on identical input produce byte-identical fields.
#[derive(Debug, Clone, Copy, Default)]
pub struct CpuCoverageProvider;

impl CpuCoverageProvider {
    /// Construct the provider. It holds no state, no pool, and no global config.
    pub const fn new() -> Self {
        Self
    }

    /// Sample every cell centre against every triangle.
    pub fn sample(
        &self,
        config: &FieldConfig,
        triangles: &[Triangle3],
    ) -> Result<LayeredField, LayeredFieldError> {
        sample_triangles_cpu(config, triangles)
    }
}

/// Deterministic scalar triangle coverage over a validated configuration.
///
/// Every triangle is asked only at the cells its plan can reach, row by row, so
/// the work goes with the triangles' own sizes and not with their number times
/// the cells. The field and its evidence are those of
/// [`sample_triangles_linear`], to the last bit.
///
/// With the `parallel` feature the rows are shared out to the cores.
///
/// # Errors
///
/// A coordinate that is not finite, and more layers than the budget.
pub fn sample_triangles_cpu(
    config: &FieldConfig,
    triangles: &[Triangle3],
) -> Result<LayeredField, LayeredFieldError> {
    let (prepared, evidence) = prepare(config, triangles)?;
    let grid = Grid::new(config);
    let reach: Vec<Reach> = prepared.iter().map(|p| Reach::new(&grid, p)).collect();
    // The triangles each row may meet.
    let mut met: Vec<Vec<usize>> = vec![Vec::new(); grid.height];
    for (k, reach) in reach.iter().enumerate() {
        met[reach.rows.clone()].iter_mut().for_each(|r| r.push(k));
    }
    let row = |y: usize| {
        let mut row = Row::new();
        for &k in &met[y] {
            row.ask_all(&grid, &prepared[k], reach[k].cells(&grid, y), y);
        }
        row
    };
    let made = |some| rows(some, met.len().max(prepared.len()), &row);
    assemble(config, evidence, &made)
}

/// The same field by asking every triangle at every cell: the reference the
/// faster [`sample_triangles_cpu`] is compared with.
///
/// # Errors
///
/// As there.
pub fn sample_triangles_linear(
    config: &FieldConfig,
    triangles: &[Triangle3],
) -> Result<LayeredField, LayeredFieldError> {
    let (prepared, evidence) = prepare(config, triangles)?;
    let grid = Grid::new(config);
    let row = |y: usize| {
        let mut row = Row::new();
        for item in &prepared {
            for x in 0..grid.width {
                row.ask(&grid, item, x, y);
            }
        }
        row
    };
    assemble(config, evidence, &|some| some.map(&row).collect())
}

/// Some rows, in order.
#[cfg(not(feature = "parallel"))]
fn rows(some: Range<usize>, _work: usize, row: &(dyn Fn(usize) -> Row + Sync)) -> Vec<Row> {
    some.map(row).collect()
}

/// Some rows, in order, whichever thread makes them.
#[cfg(feature = "parallel")]
fn rows(some: Range<usize>, work: usize, row: &(dyn Fn(usize) -> Row + Sync)) -> Vec<Row> {
    let (first, height) = (some.start, some.len());
    let threads = std::thread::available_parallelism().map_or(1, usize::from);
    // Starting threads takes longer than a small field.
    if threads < 2 || height < 2 || work.saturating_mul(height) < 1 << 16 {
        return some.map(row).collect();
    }
    let next = core::sync::atomic::AtomicUsize::new(0);
    let mut out: Vec<Option<Row>> = (0..height).map(|_| None).collect();
    let made: Vec<Vec<(usize, Row)>> = std::thread::scope(|scope| {
        let worker = || {
            let mut made = Vec::new();
            loop {
                let y = next.fetch_add(1, core::sync::atomic::Ordering::Relaxed);
                if y >= height {
                    return made;
                }
                made.push((y, row(first + y)));
            }
        };
        let workers: Vec<_> = (0..threads.min(height))
            .map(|_| scope.spawn(worker))
            .collect();
        workers
            .into_iter()
            .map(|w| w.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
            .collect()
    });
    for (y, row) in made.into_iter().flatten() {
        out[y] = Some(row);
    }
    out.into_iter().flatten().collect()
}

/// The triangles that can be crossed, with what is the same at every cell.
fn prepare(
    config: &FieldConfig,
    triangles: &[Triangle3],
) -> Result<(Vec<Prepared>, FieldEvidence), LayeredFieldError> {
    if triangles
        .iter()
        .any(|t| !t.a.is_finite() || !t.b.is_finite() || !t.c.is_finite())
    {
        return Err(LayeredFieldError::NonFiniteGeometry);
    }
    let linear = config.tolerance().linear();
    let direction = config.frame().z;
    let mut prepared = Vec::with_capacity(triangles.len());
    let mut evidence = FieldEvidence::default();
    for triangle in triangles {
        let normal = triangle.normal();
        // Area scales as |normal| / 2; reject slivers using the linear tolerance.
        if !normal.is_finite() || normal.length() <= linear * linear {
            evidence.degenerate_triangles += 1;
            continue;
        }
        let denominator = normal.dot(direction);
        if denominator.abs() <= linear.max(Scalar::EPSILON) {
            evidence.parallel_triangles_skipped += 1;
            continue;
        }
        prepared.push(Prepared {
            triangle: *triangle,
            normal,
            denominator,
        });
    }
    Ok((prepared, evidence))
}

/// What the cells have in common.
struct Grid<'c> {
    config: &'c FieldConfig,
    direction: Vec3,
    linear: Scalar,
    /// Where along the normal hits are kept, the tolerance included.
    low: Scalar,
    high: Scalar,
    width: usize,
    height: usize,
}

impl<'c> Grid<'c> {
    fn new(config: &'c FieldConfig) -> Self {
        let span = config.bounds().normal_span();
        let linear = config.tolerance().linear();
        let (width, height) = config.dimensions();
        Self {
            config,
            direction: config.frame().z,
            linear,
            low: span.start - linear,
            high: span.end + linear,
            width,
            height,
        }
    }

    /// Where the line through a cell's centre crosses a triangle's plane.
    fn crossing(&self, item: &Prepared, x: usize, y: usize) -> (Point3, Scalar) {
        let origin = self.config.cell_center(x, y);
        let offset = item.triangle.a - origin;
        (origin, item.normal.dot(offset) / item.denominator)
    }
}

/// The hits of one row before they are merged, and what was met on the way.
struct Row {
    /// Each with its cell, in the order met.
    hits: Vec<(usize, SurfaceHit)>,
    evidence: FieldEvidence,
}

impl Row {
    fn new() -> Self {
        Self {
            hits: Vec::new(),
            evidence: FieldEvidence::default(),
        }
    }

    /// Ask one triangle at one cell, step by step: what [`Self::ask_all`] is compared
    /// with.
    fn ask(&mut self, grid: &Grid<'_>, item: &Prepared, x: usize, y: usize) {
        let (origin, w) = grid.crossing(item, x, y);
        if !w.is_finite() {
            return;
        }
        let point = origin + grid.direction * w;
        let met = classify(&item.triangle, item.normal, point, grid.linear);
        if matches!(met, Containment::Outside) {
            return;
        }
        if w < grid.low || w > grid.high {
            self.evidence.out_of_bounds_hits += 1;
            return;
        }
        if matches!(met, Containment::Boundary) {
            self.evidence.boundary_contacts += 1;
        }
        self.hits
            .push((x, SurfaceHit::new(w, facing_of(item.denominator))));
    }
}

/// Cells asked together.
const LANES: usize = 32;

impl Row {
    /// [`Self::ask`] at each of `cells`, to the last bit.
    ///
    /// What is the same at every cell is worked out once, and the rest number by
    /// number over a run of cells, without a branch, which every compiler turns into
    /// the vector instructions it may assume (#21). The hits come after.
    fn ask_all(&mut self, grid: &Grid<'_>, item: &Prepared, cells: Range<usize>, y: usize) {
        // Too few to be worth the setting up.
        if cells.len() < 4 {
            cells.for_each(|x| self.ask(grid, item, x, y));
            return;
        }
        let t = &item.triangle;
        let (n, d) = (item.normal, grid.direction);
        let length = n.length();
        let scale = if length > 0.0 { length } else { 1.0 };
        let limit = grid.linear.max(Scalar::EPSILON) * scale.max(1.0);
        let sides = [(t.a, t.b), (t.b, t.c), (t.c, t.a)].map(|(from, to)| (from, to - from));
        let facing = facing_of(item.denominator);
        let (frame, bounds) = (grid.config.frame(), grid.config.bounds());
        let size = grid.config.cell_size();
        // As `FieldConfig::cell_center` has it, in its order.
        let along_y = frame.y * (bounds.min().y + (y as Scalar + 0.5) * size);
        let start = bounds.min().x;
        let mut first = cells.start;
        while first < cells.end {
            let count = LANES.min(cells.end - first);
            let mut ws = [0.0; LANES];
            let mut least = [0.0; LANES];
            let mut nearest = [0.0; LANES];
            for k in 0..count {
                let along = start + ((first + k) as Scalar + 0.5) * size;
                let origin = frame.origin + frame.x * along + along_y;
                let w = n.dot(t.a - origin) / item.denominator;
                let point = origin + d * w;
                let [a, b, c] = sides.map(|(from, side)| side.cross(point - from).dot(n) / scale);
                ws[k] = w;
                // One that is no number is below no limit and near none, as in
                // `classify`: `min` leaves it out.
                least[k] = a.min(b).min(c);
                nearest[k] = a.abs().min(b.abs()).min(c.abs());
            }
            for k in 0..count {
                let w = ws[k];
                if !w.is_finite() || least[k] < -limit {
                    continue;
                }
                if w < grid.low || w > grid.high {
                    self.evidence.out_of_bounds_hits += 1;
                    continue;
                }
                self.evidence.boundary_contacts += usize::from(nearest[k] <= limit);
                self.hits.push((first + k, SurfaceHit::new(w, facing)));
            }
            first += count;
        }
    }
}

/// A value over the cells that changes evenly along both ways, and how far one
/// computed at a cell may lie from that.
#[derive(Clone, Copy)]
struct Even {
    first: Scalar,
    along_x: Scalar,
    along_y: Scalar,
    rounding: Scalar,
}

impl Even {
    /// From the values at three corners of the grid. The rounding is far more
    /// than what a dozen steps on numbers of that size can come to.
    fn new(grid: &Grid<'_>, size: Scalar, at: impl Fn(usize, usize) -> Scalar) -> Self {
        let (last_x, last_y) = (grid.width.max(2) - 1, grid.height.max(2) - 1);
        let first = at(0, 0);
        Self {
            first,
            along_x: (at(last_x, 0) - first) / last_x as Scalar,
            along_y: (at(0, last_y) - first) / last_y as Scalar,
            rounding: 1e-12 * size,
        }
    }

    fn at(&self, x: Scalar, y: usize) -> Scalar {
        self.first + self.along_x * x + self.along_y * y as Scalar
    }
}

/// Where a triangle has to be asked: its three sides, each at least so much where
/// the triangle may be met.
struct Reach {
    sides: [(Even, Scalar); 3],
    /// Rows its plan may reach.
    rows: Range<usize>,
}

impl Reach {
    fn new(grid: &Grid<'_>, item: &Prepared) -> Self {
        let t = &item.triangle;
        let length = item.normal.length();
        // The largest number a crossing is computed from.
        let corners = [
            (0, 0),
            (grid.width - 1, 0),
            (0, grid.height - 1),
            (grid.width - 1, grid.height - 1),
        ];
        let far = |p: Point3| p.abs().max_element();
        let place = corners
            .iter()
            .map(|&(x, y)| far(grid.config.cell_center(x, y)))
            .chain([far(t.a), far(t.b), far(t.c)])
            .fold(1.0, Scalar::max);
        let steep = (length / item.denominator.abs()).max(1.0);
        let size = place * steep;
        // As `classify` has it: each side against the same limit.
        let limit = grid.linear.max(Scalar::EPSILON) * length.max(1.0);
        let sides = [(t.a, t.b), (t.b, t.c), (t.c, t.a)].map(|(from, to)| {
            let side = to - from;
            let size = side.length().max(1e-300) * size * steep;
            let value = |x: usize, y: usize| {
                let (origin, w) = grid.crossing(item, x, y);
                let point = origin + grid.direction * w;
                side.cross(point - from).dot(item.normal) / length
            };
            (Even::new(grid, size, value), -limit)
        });
        Self {
            rows: plan_rows(grid, &sides).unwrap_or(0..grid.height),
            sides,
        }
    }

    /// The cells of a row at which the triangle may be met.
    fn cells(&self, grid: &Grid<'_>, y: usize) -> Range<usize> {
        let (mut from, mut to) = (0.0, grid.width as Scalar);
        for (side, least) in &self.sides {
            // `at + along_x x >= least`, given a little.
            let gap = least - side.rounding - side.at(0.0, y);
            if side.along_x.abs() * grid.width as Scalar <= side.rounding {
                if gap > side.rounding {
                    return 0..0;
                }
                continue;
            }
            let x = gap / side.along_x;
            if side.along_x > 0.0 {
                from = x.max(from);
            } else {
                to = x.min(to);
            }
        }
        // A cell more on either side than the line says.
        let from = (from.floor() - 1.0).max(0.0) as usize;
        let to = ((to.ceil() + 2.0).max(0.0) as usize).min(grid.width);
        from.min(to)..to
    }
}

/// The rows between the corners of the plan, its sides moved out as far as they
/// count; `None` where two of them all but run along each other.
fn plan_rows(grid: &Grid<'_>, sides: &[(Even, Scalar); 3]) -> Option<Range<usize>> {
    let (mut low, mut high) = (Scalar::INFINITY, Scalar::NEG_INFINITY);
    for k in 0..3 {
        let [(a, la), (b, lb)] = [sides[k], sides[(k + 1) % 3]];
        let (ga, gb) = (la - a.rounding - a.first, lb - b.rounding - b.first);
        let turn = a.along_x * b.along_y - a.along_y * b.along_x;
        let size = a.along_x.hypot(a.along_y) * b.along_x.hypot(b.along_y);
        if turn.is_nan() || turn.abs() <= 1e-9 * size {
            return None;
        }
        let y = (a.along_x * gb - b.along_x * ga) / turn;
        (low, high) = (low.min(y), high.max(y));
    }
    // A row more on either side than the corners say.
    let count = grid.height as Scalar;
    let from = (low.floor() - 1.0).clamp(0.0, count) as usize;
    let to = (high.ceil() + 2.0).clamp(0.0, count) as usize;
    Some(from..to.max(from))
}

/// The field from its rows, in order: hits merged, counted and checked against
/// the budget cell by cell.
fn assemble(
    config: &FieldConfig,
    mut evidence: FieldEvidence,
    made: &dyn Fn(Range<usize>) -> Vec<Row>,
) -> Result<LayeredField, LayeredFieldError> {
    let linear = config.tolerance().linear();
    let budget = config.budget();
    let (width, height) = config.dimensions();
    let mut cells = LayeredFieldBuilder::new(width, height)?;
    let mut stored = 0usize;
    // Some rows at a time, so a field over its budget ends before all are made.
    let parts = (0..height).step_by(ROWS);
    let rows = parts.flat_map(|from| made(from..(from + ROWS).min(height)));
    for (y, mut row) in rows.enumerate() {
        evidence.out_of_bounds_hits += row.evidence.out_of_bounds_hits;
        evidence.boundary_contacts += row.evidence.boundary_contacts;
        evidence.cells_sampled += width;
        evidence.empty_cells += width;
        // Stable, so a cell's hits stay in the order met.
        row.hits.sort_by_key(|&(x, _)| x);
        for of_cell in row.hits.chunk_by(|left, right| left.0 == right.0) {
            let x = of_cell[0].0;
            if let [(_, hit)] = of_cell {
                evidence.surface_hits += 1;
                evidence.empty_cells -= 1;
                stored += 1;
                if stored > budget.max_intervals {
                    return Err(LayeredFieldError::SampleBudgetExceeded);
                }
                cells.push((x, y), LayeredCell::with_surface(*hit)?)?;
                continue;
            }
            let mut hits: Vec<SurfaceHit> = of_cell.iter().map(|&(_, hit)| hit).collect();
            // Two facets sharing an edge both report a crossing when the
            // sampling line passes through that edge. Collapse same-facing
            // crossings that agree within the linear tolerance: they describe
            // one surface. Distinct facings are never merged, because an
            // enter/exit pair at the same coordinate is a real thin feature.
            hits.sort_by(|left, right| {
                left.w()
                    .total_cmp(&right.w())
                    .then_with(|| left.facing().cmp(&right.facing()))
            });
            let before = hits.len();
            hits.dedup_by(|right, left| {
                left.facing() == right.facing() && (right.w() - left.w()).abs() <= linear
            });
            evidence.coincident_hits_merged += before - hits.len();
            evidence.surface_hits += hits.len();
            evidence.empty_cells -= 1;
            if hits.len() > 1 {
                evidence.multi_layer_cells += 1;
            }
            stored = stored
                .checked_add(hits.len())
                .ok_or(LayeredFieldError::SampleBudgetExceeded)?;
            if stored > budget.max_intervals {
                return Err(LayeredFieldError::SampleBudgetExceeded);
            }
            cells.push((x, y), LayeredCell::with_layers(hits, Vec::new())?)?;
        }
    }
    Ok(cells.finish(evidence))
}

struct Prepared {
    triangle: Triangle3,
    normal: Vec3,
    denominator: Scalar,
}

enum Containment {
    Interior,
    Boundary,
    Outside,
}

/// A crossing whose triangle normal opposes the sampling direction enters the
/// solid; the opposite sign exits it. This is winding, not semantics.
fn facing_of(denominator: Scalar) -> SurfaceFacing {
    if denominator < 0.0 {
        SurfaceFacing::AgainstNormal
    } else {
        SurfaceFacing::WithNormal
    }
}

/// Edge-function containment scaled by the triangle's own size, so the
/// tolerance means the same thing for large and small triangles.
fn classify(triangle: &Triangle3, normal: Vec3, point: Point3, linear: Scalar) -> Containment {
    let length = normal.length();
    let scale = if length > 0.0 { length } else { 1.0 };
    let edges = [
        (triangle.b - triangle.a)
            .cross(point - triangle.a)
            .dot(normal)
            / scale,
        (triangle.c - triangle.b)
            .cross(point - triangle.b)
            .dot(normal)
            / scale,
        (triangle.a - triangle.c)
            .cross(point - triangle.c)
            .dot(normal)
            / scale,
    ];
    let limit = linear.max(Scalar::EPSILON) * scale.max(1.0);
    if edges.iter().any(|value| *value < -limit) {
        return Containment::Outside;
    }
    if edges.iter().any(|value| value.abs() <= limit) {
        return Containment::Boundary;
    }
    Containment::Interior
}
