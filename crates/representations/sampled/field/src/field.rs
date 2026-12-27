//! Sparse row-major grid of layered cells plus its sampling evidence.

use std::sync::OnceLock;

use axiolid_core::Tolerance;

use crate::{FieldConfig, LayeredCell, LayeredFieldError};

/// Structured facts about one sampling run.
///
/// Evidence is reported, never used to silently alter the result.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct FieldEvidence {
    /// Cells visited by the sampler.
    pub cells_sampled: usize,
    /// Surface crossings stored across all cells.
    pub surface_hits: usize,
    /// Occupancy spans stored across all cells.
    pub occupancy_spans: usize,
    /// Cells holding no layer at all.
    pub empty_cells: usize,
    /// Cells holding more than one surface crossing.
    pub multi_layer_cells: usize,
    /// Triangles skipped because they are parallel to the sampling direction.
    pub parallel_triangles_skipped: usize,
    /// Crossings discarded because they fell outside the local `w` bounds.
    pub out_of_bounds_hits: usize,
    /// Crossings that landed on a triangle edge or vertex within tolerance.
    pub boundary_contacts: usize,
    /// Coincident crossings collapsed because adjacent facets share an edge.
    ///
    /// A sampling line through a shared edge meets both facets, but the two
    /// reports describe one surface. They are merged and counted here rather
    /// than stored twice or dropped silently.
    pub coincident_hits_merged: usize,
    /// Triangles rejected as degenerate before sampling.
    pub degenerate_triangles: usize,
}

/// Row-major cells over a fixed grid, of which only those with a layer are
/// stored (#576).
///
/// An empty cell costs two bits, so a field over a whole site costs what its
/// buildings do. A bit for each cell says whether it is filled, and a count for each 64
/// cells how many come before, so [`Self::cell`] finds a cell in one step.
#[derive(Clone)]
pub struct LayeredField {
    width: usize,
    height: usize,
    /// A bit for each cell, set where it holds a layer.
    filled: Vec<u64>,
    /// How many filled cells come before each word of `filled`.
    before: Vec<usize>,
    /// The filled cells in row-major order.
    stored: Vec<LayeredCell>,
    evidence: FieldEvidence,
    /// Every cell, for [`Self::cells`] alone.
    dense: OnceLock<Vec<LayeredCell>>,
}

/// What [`LayeredField::cell`] answers for a cell without a layer.
static EMPTY: LayeredCell = LayeredCell::empty();

impl PartialEq for LayeredField {
    fn eq(&self, other: &Self) -> bool {
        self.dimensions() == other.dimensions()
            && self.evidence == other.evidence
            && self.filled == other.filled
            && self.stored == other.stored
    }
}

impl core::fmt::Debug for LayeredField {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("LayeredField")
            .field("width", &self.width)
            .field("height", &self.height)
            .field("filled", &self.filled().collect::<Vec<_>>())
            .field("evidence", &self.evidence)
            .finish()
    }
}

impl LayeredField {
    /// Allocate an empty field from a validated configuration.
    pub fn with_config(config: &FieldConfig) -> Result<Self, LayeredFieldError> {
        let (width, height) = config.dimensions();
        Self::empty(width, height)
    }

    /// Allocate an empty field with explicit dimensions.
    pub fn empty(width: usize, height: usize) -> Result<Self, LayeredFieldError> {
        Self::from_filled(width, height, [], FieldEvidence::default())
    }

    /// Cell dimensions.
    pub const fn dimensions(&self) -> (usize, usize) {
        (self.width, self.height)
    }

    /// Number of cells of the grid, empty ones included.
    pub const fn cell_count(&self) -> usize {
        self.width * self.height
    }

    /// Row-major address for `(x, y)`, or `None` when outside the field.
    pub fn linear_index(&self, x: usize, y: usize) -> Option<usize> {
        (x < self.width && y < self.height).then_some(y * self.width + x)
    }

    /// Borrow the cell at `(x, y)`.
    pub fn cell(&self, x: usize, y: usize) -> Option<&LayeredCell> {
        let index = self.linear_index(x, y)?;
        let (word, bit) = (self.filled[index / 64], 1u64 << (index % 64));
        if word & bit == 0 {
            return Some(&EMPTY);
        }
        let earlier = (word & (bit - 1)).count_ones() as usize;
        Some(&self.stored[self.before[index / 64] + earlier])
    }

    /// The cells that hold a layer, with their places, in row-major order.
    ///
    /// Takes time for these and the grid's words, not for every cell.
    pub fn filled(&self) -> impl Iterator<Item = ((usize, usize), &LayeredCell)> {
        let places = self.filled.iter().enumerate().flat_map(|(k, &word)| {
            let mut rest = word;
            core::iter::from_fn(move || {
                let bit = (rest != 0).then(|| rest.trailing_zeros() as usize)?;
                rest &= rest - 1;
                Some(64 * k + bit)
            })
        });
        places
            .map(|index| (index % self.width, index / self.width))
            .zip(&self.stored)
    }

    /// Cells in row-major order, empty ones included.
    ///
    /// The first call builds a list of them all, which the field then keeps: for a
    /// large, mostly empty field ask [`Self::filled`] or [`Self::cell`].
    pub fn cells(&self) -> &[LayeredCell] {
        self.dense.get_or_init(|| {
            let mut all = vec![LayeredCell::empty(); self.cell_count()];
            for ((x, y), cell) in self.filled() {
                all[y * self.width + x] = cell.clone();
            }
            all
        })
    }

    /// Structured sampling facts.
    pub const fn evidence(&self) -> FieldEvidence {
        self.evidence
    }

    /// Build a field from a complete row-major cell buffer and sampling evidence.
    ///
    /// The constructor rejects empty, overflowing, or length-mismatched storage;
    /// callers cannot construct a partially initialized field.
    pub fn from_cells(
        width: usize,
        height: usize,
        cells: Vec<LayeredCell>,
        evidence: FieldEvidence,
    ) -> Result<Self, LayeredFieldError> {
        let expected = width
            .checked_mul(height)
            .ok_or(LayeredFieldError::InvalidDimensions)?;
        if expected == 0 || cells.len() != expected {
            return Err(LayeredFieldError::DimensionMismatch);
        }
        let placed = cells.into_iter().enumerate();
        Self::from_filled(
            width,
            height,
            placed.map(|(k, cell)| ((k % width, k / width), cell)),
            evidence,
        )
    }

    /// Build a field from the cells that hold a layer, each with its place, in
    /// row-major order. Every other cell is empty, as is one given without a layer.
    ///
    /// # Errors
    ///
    /// [`LayeredFieldError::InvalidDimensions`] for a grid without cells or too large
    /// to count, and [`LayeredFieldError::NodeOutsideField`] for a cell outside it,
    /// given twice, or out of order.
    pub fn from_filled(
        width: usize,
        height: usize,
        cells: impl IntoIterator<Item = ((usize, usize), LayeredCell)>,
        evidence: FieldEvidence,
    ) -> Result<Self, LayeredFieldError> {
        let mut builder = LayeredFieldBuilder::new(width, height)?;
        for (place, cell) in cells {
            builder.push(place, cell)?;
        }
        Ok(builder.finish(evidence))
    }

    /// Derive occupancy spans in every cell from its crossing sequence.
    ///
    /// Requires closed, consistently wound input: an unbalanced column is
    /// reported rather than repaired.
    pub fn derive_occupancy(&self, tolerance: Tolerance) -> Result<Self, LayeredFieldError> {
        // A cell of occupancy alone has no crossings to derive any from.
        let derived = self
            .filled()
            .map(|(place, cell)| Ok((place, cell.derive_occupancy(tolerance)?)))
            .collect::<Result<Vec<_>, LayeredFieldError>>()?;
        let mut evidence = self.evidence;
        evidence.occupancy_spans = derived.iter().map(|(_, c)| c.occupancy().len()).sum();
        Self::from_filled(self.width, self.height, derived, evidence)
    }
}

/// A field under construction, cell by cell in row-major order: what
/// [`LayeredField::from_filled`] does, for a caller that can fail between two cells or
/// knows the evidence only at the end.
#[derive(Debug, Clone)]
pub struct LayeredFieldBuilder {
    width: usize,
    height: usize,
    filled: Vec<u64>,
    stored: Vec<LayeredCell>,
    /// The least place the next cell may have.
    next: usize,
}

impl LayeredFieldBuilder {
    /// A field of this size with no cell filled yet.
    ///
    /// # Errors
    ///
    /// [`LayeredFieldError::InvalidDimensions`] for a grid without cells or too large
    /// to count.
    pub fn new(width: usize, height: usize) -> Result<Self, LayeredFieldError> {
        let count = width
            .checked_mul(height)
            .filter(|&count| count > 0)
            .ok_or(LayeredFieldError::InvalidDimensions)?;
        Ok(Self {
            width,
            height,
            filled: vec![0; count.div_ceil(64)],
            stored: Vec::new(),
            next: 0,
        })
    }

    /// Fill the cell at `(x, y)`; one without a layer stays empty.
    ///
    /// # Errors
    ///
    /// [`LayeredFieldError::NodeOutsideField`] for a cell outside the grid, or not after
    /// the last one given.
    pub fn push(
        &mut self,
        (x, y): (usize, usize),
        cell: LayeredCell,
    ) -> Result<(), LayeredFieldError> {
        if x >= self.width || y >= self.height || y * self.width + x < self.next {
            return Err(LayeredFieldError::NodeOutsideField);
        }
        let index = y * self.width + x;
        self.next = index + 1;
        if !cell.is_empty() {
            self.filled[index / 64] |= 1 << (index % 64);
            self.stored.push(cell);
        }
        Ok(())
    }

    /// The field, with what is known of how it was made.
    #[must_use]
    pub fn finish(mut self, evidence: FieldEvidence) -> LayeredField {
        // What growing left over is given back where it is much.
        if self.stored.capacity() > self.stored.len() + self.stored.len() / 4 {
            self.stored.shrink_to_fit();
        }
        let before = self
            .filled
            .iter()
            .scan(0, |sum, word| {
                let before = *sum;
                *sum += word.count_ones() as usize;
                Some(before)
            })
            .collect();
        LayeredField {
            width: self.width,
            height: self.height,
            filled: self.filled,
            before,
            stored: self.stored,
            evidence,
            dense: OnceLock::new(),
        }
    }
}
