//! Which points lie in a polygon, for many points (#548).
//!
//! A point is inside where a ray from it crosses the rings an odd number of times, so a ring in
//! another is a hole and one in a hole an island. A point on a ring is inside. Whether a point is
//! left of an edge or on it is decided exactly, so the answer depends on the points and corners
//! alone. The edges are kept by strips of the plan, and a point asks those of its own strip.

use axiolid_core::Point2;
use axiolid_guarantees::Sign;
use axiolid_predicates::orient2d;

use crate::decided;

/// Why points were not classified.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PolygonError {
    /// A point is not finite.
    NonFinitePoint {
        /// Its index.
        index: usize,
    },
    /// A corner of a ring is not finite.
    NonFiniteCorner {
        /// The ring.
        ring: usize,
        /// The corner.
        corner: usize,
    },
    /// A ring has fewer than three corners, one repeated right after itself counted once.
    TooFewCorners {
        /// The ring.
        ring: usize,
    },
    /// Two edges cross, lie along each other or, of one ring, touch, so that inside is not what the
    /// drawing shows. Different rings may touch in single points.
    Crossing {
        /// The ring of one edge and the corner it starts at.
        first: (usize, usize),
        /// Those of the other.
        second: (usize, usize),
    },
}

impl core::fmt::Display for PolygonError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NonFinitePoint { index } => write!(f, "point {index} is not finite"),
            Self::NonFiniteCorner { ring, corner } => {
                write!(f, "corner {corner} of ring {ring} is not finite")
            }
            Self::TooFewCorners { ring } => write!(f, "ring {ring} has fewer than three corners"),
            Self::Crossing { first, second } => write!(
                f,
                "the edges at corner {} of ring {} and corner {} of ring {} meet",
                first.1, first.0, second.1, second.0
            ),
        }
    }
}

impl core::error::Error for PolygonError {}

/// An edge from corner to corner, and where it is from.
#[derive(Debug, Clone, Copy)]
struct Side {
    from: Point2,
    to: Point2,
    ring: usize,
    corner: usize,
    /// The corner it ends at.
    next: usize,
}

impl Side {
    fn lo(&self) -> Point2 {
        self.from.min(self.to)
    }

    fn hi(&self) -> Point2 {
        self.from.max(self.to)
    }

    /// The side of its line a point is on.
    fn turn(&self, p: Point2) -> Sign {
        decided(orient2d(self.from, self.to, p))
    }

    /// Whether a point is on it.
    fn holds(&self, p: Point2) -> bool {
        p.cmpge(self.lo()).all() && p.cmple(self.hi()).all() && self.turn(p) == Sign::Zero
    }
}

/// How two edges meet.
enum Meet {
    Apart,
    /// In one point that is an end of one of them.
    Touch,
    /// Inside both, or along each other.
    Cross,
}

fn meet(a: &Side, b: &Side) -> Meet {
    if a.lo().cmpgt(b.hi()).any() || b.lo().cmpgt(a.hi()).any() {
        return Meet::Apart;
    }
    let (p, q) = (a.turn(b.from), a.turn(b.to));
    let (r, s) = (b.turn(a.from), b.turn(a.to));
    if p == Sign::Zero && q == Sign::Zero {
        // On one line: along each other, or end to end.
        let (lo, hi) = (a.lo().max(b.lo()), a.hi().min(b.hi()));
        return if lo.cmpgt(hi).any() {
            Meet::Apart
        } else if lo == hi {
            Meet::Touch
        } else {
            Meet::Cross
        };
    }
    if p == q || r == s {
        return Meet::Apart;
    }
    if [p, q, r, s].contains(&Sign::Zero) {
        return if a.holds(b.from) || a.holds(b.to) || b.holds(a.from) || b.holds(a.to) {
            Meet::Touch
        } else {
            Meet::Apart
        };
    }
    Meet::Cross
}

/// The edges of rings, checked.
fn sides(rings: &[&[Point2]]) -> Result<Vec<Side>, PolygonError> {
    let mut all: Vec<Side> = Vec::new();
    for (ring, corners) in rings.iter().enumerate() {
        if let Some(corner) = corners.iter().position(|p| !p.is_finite()) {
            return Err(PolygonError::NonFiniteCorner { ring, corner });
        }
        // A corner repeated, as the first often is at the end, makes no edge.
        let kept: Vec<usize> = (0..corners.len())
            .filter(|&k| corners[k] != corners[(k + 1) % corners.len()])
            .collect();
        if kept.len() < 3 {
            return Err(PolygonError::TooFewCorners { ring });
        }
        for (k, &corner) in kept.iter().enumerate() {
            let next = kept[(k + 1) % kept.len()];
            all.push(Side {
                from: corners[corner],
                to: corners[next],
                ring,
                corner,
                next,
            });
        }
    }
    let mut order: Vec<usize> = (0..all.len()).collect();
    order.sort_by(|&i, &j| all[i].lo().x.total_cmp(&all[j].lo().x).then(i.cmp(&j)));
    for (at, &i) in order.iter().enumerate() {
        for &j in &order[at + 1..] {
            let (a, b) = (&all[i.min(j)], &all[i.max(j)]);
            if all[j].lo().x > all[i].hi().x {
                break;
            }
            let wrong = match meet(a, b) {
                Meet::Apart => false,
                Meet::Cross => true,
                // Neighbours share the corner between them, and nothing else by not crossing.
                Meet::Touch => a.ring == b.ring && a.next != b.corner && b.next != a.corner,
            };
            if wrong {
                return Err(PolygonError::Crossing {
                    first: (a.ring, a.corner),
                    second: (b.ring, b.corner),
                });
            }
        }
    }
    Ok(all)
}

/// The points that lie in a polygon or on its outline, by index, ascending.
///
/// `rings` are its outline and holes in any order and turning either way; the first corner may be
/// repeated at the end. A ring in a ring is a hole and one in a hole an island; rings beside each
/// other are parts. A point on any ring counts as inside, on a hole's too.
///
/// Everything is decided exactly. Checking the rings compares their edges with each other, and each
/// point is compared with the edges at its height.
///
/// ```
/// use axiolid_core::Point2;
/// use axiolid_triangulate::points_in_polygon;
///
/// let ring = [(0.0, 0.0), (4.0, 1.0), (3.0, 5.0), (-1.0, 4.0)].map(Point2::from);
/// let points = [(1.0, 1.0), (4.0, 4.9), (2.0, 0.5), (-2.0, 4.0)].map(Point2::from);
/// // The third lies on the edge from the first corner.
/// assert_eq!(points_in_polygon(&points, &[&ring])?, [0, 2]);
/// # Ok::<(), axiolid_triangulate::PolygonError>(())
/// ```
///
/// # Errors
///
/// [`PolygonError`] for a point or corner that is not finite, a ring of fewer than three corners, one
/// that crosses or touches itself, and rings that cross or run along each other. No rings hold no
/// points.
pub fn points_in_polygon(
    points: &[Point2],
    rings: &[&[Point2]],
) -> Result<Vec<usize>, PolygonError> {
    let sides = sides(rings)?;
    if let Some(index) = points.iter().position(|p| !p.is_finite()) {
        return Err(PolygonError::NonFinitePoint { index });
    }
    let Some(first) = sides.first() else {
        return Ok(Vec::new());
    };
    let (lo, hi) = sides.iter().fold((first.from, first.from), |(lo, hi), s| {
        (lo.min(s.from), hi.max(s.from))
    });
    // Strips of one height, a few for each edge. A height's strip is a rounded number, but never
    // less for a greater height, so an edge is in the strip of every height it has.
    let strips = (4 * sides.len()).min(1 << 16);
    let scale = strips as f64 / (hi.y - lo.y);
    let strip = |y: f64| (((y - lo.y) * scale) as usize).min(strips - 1);
    let mut starts = vec![0_usize; strips + 1];
    let range = |s: &Side| strip(s.lo().y)..=strip(s.hi().y);
    for side in &sides {
        for k in range(side) {
            starts[k + 1] += 1;
        }
    }
    for k in 0..strips {
        starts[k + 1] += starts[k];
    }
    let mut filled = starts.clone();
    let mut held = vec![0_u32; starts[strips]];
    for (index, side) in sides.iter().enumerate() {
        for k in range(side) {
            held[filled[k]] = index as u32;
            filled[k] += 1;
        }
    }
    let inside = |p: Point2| {
        if !(p.cmpge(lo).all() && p.cmple(hi).all()) {
            return false;
        }
        let k = strip(p.y);
        let mut odd = false;
        for &index in &held[starts[k]..starts[k + 1]] {
            let side = &sides[index as usize];
            let (a, b) = (side.from, side.to);
            // Beside the ray's way to the right: no crossing, and not on it either.
            if a.x.max(b.x) < p.x || a.y.max(b.y) < p.y || a.y.min(b.y) > p.y {
                continue;
            }
            // Of the edge's two ends the upper one counts, so a corner on the ray counts once.
            let across = (a.y > p.y) != (b.y > p.y);
            if a.x.min(b.x) > p.x {
                odd ^= across;
                continue;
            }
            let turn = side.turn(p);
            if turn == Sign::Zero {
                // On its line and in its box.
                return true;
            }
            odd ^= across && (turn == Sign::Positive) == (b.y > a.y);
        }
        odd
    };
    Ok((0..points.len()).filter(|&k| inside(points[k])).collect())
}
