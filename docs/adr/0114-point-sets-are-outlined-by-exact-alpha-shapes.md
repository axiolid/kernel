# 0114 — Point sets are outlined by exact alpha shapes and thinned on a fixed grid

- **Status:** Accepted
- **Date:** 2026-12-23
- **Deciders:** kernel maintainers
- **Supersedes:** —

## Context

A planning tool turns captured point clouds into drawing elements: a footprint
from the points between two heights, and ground from the points classified as
ground (#495). It needs a point set thinned to a spacing and a count, and the
outline of a planar point set for a radius, simplified within a tolerance it can
state. The kernel had neither (ledger rows E7, F10 and G3), only the constrained
Delaunay triangulation both build on.

## Decision

**The outline is the regularised alpha shape.** `axiolid_triangulate::alpha_shape`
keeps the Delaunay triangles whose circumscribed circle has radius at most `r` and
returns the boundary of their union: regions joined through edges, each one outer
ring and its holes, every ring simple, rings touching at points where the region
meets itself (ADR 0104's convention). Whether a circle fits is the sign of `4 r^2
c^2 - l1 l2 l3` (`l` the squared sides, `c` twice the area), read in `f64` with an
error bound and from exact expansions where that cannot tell. Cocircular points
have one circle however they are triangulated, so the shape belongs to the points.
Its corners are input points and are returned as indices: nothing is rounded.
Points outside every kept triangle are named. A radius that keeps no triangle is
refused (`NoRegion`), as are fewer than three points, points on one line and
coordinates that are not finite.

**Simplification keeps the tolerance and the topology.** `simplify_rings` drops a
point when every point its ring once had between the two neighbours lies within
the tolerance of the segment that replaces them, which bounds the distance both
ways, and when the triangle it sweeps holds no other point of any ring, decided
exactly, so no ring comes to cross another. At a tolerance of zero only points
exactly on a segment go.

**Thinning keeps input points on a grid that stands still.**
`axiolid_spatial::thin_points` keeps, in each cell of a plan or a space grid, the
point nearest the cell's centre. The grid is anchored at the origin, so
overlapping tiles of a scan are thinned alike. Where more cells are occupied than
the count allows, the grid widens in steps of `2^(1/8)` and the result says what
it widened to.

Selecting the points of a height band or a class is the caller's: both functions
take the points and answer in their indices.

## Alternatives considered

| Option | Why not |
| --- | --- |
| Convex or concave hull by k nearest neighbours | No definition the result can be checked against; courtyards and separate buildings are lost. |
| Alpha shapes with single edges and points (the general form) | They bound no area, and a footprint is an area. The points left out are named instead. |
| Average or snapped points per cell | A point nobody measured. A kept point keeps its height, its class and its error. |
| Refuse when the count is exceeded | The person states a spacing and the format a limit; the least coarser grid that fits both, reported, saves a search. |
| A crate for point sets | Both build on what `axiolid-triangulate` and `axiolid-spatial` hold and add no dependency. |

## Consequences

**Positive**

- A footprint's corners are surveyed points, and its tolerance is a bound.
- Scans of a million points are in reach: the triangulation's point location now
  looks for its starting triangle in coarser cells too, as the first quarter of the
  points found none near them. Its output is unchanged.

**Negative / costs**

- The alpha shape triangulates every point. A caller with many more points than
  its radius resolves should thin them first, to well under the radius.
- A radius comparison whose products leave the range expansions hold in (sides
  about `1e30` times smaller than the radius) is refused as `OutOfRange`.

**Follow-ups / risks to watch**

- Alpha shapes in space and alpha wrapping (#128), normals, outliers and smoothing
  (#133).

## Relation to existing code

- `crates/algorithms/planar/triangulate/src/alpha.rs`, `src/simplify.rs`,
  `src/hint.rs`; `tests/alpha.rs`.
- `crates/algorithms/query/spatial/src/thin.rs`.
- `scripts/probe_point_outline_mutants.py`.

## Amendment: polylines and a count (#135)

`simplify_chains` takes polylines beside the rings, whose ends stay, and stops at a count of points
where one is given. A polyline is a ring that is not closed, so the same two rules hold: the
distance both ways, and no point of any chain swept. `simplify_rings` is the case of rings, with
the same result as before. The count is not a promise: a tolerance or a neighbour in the way can
leave more, and the function returns how many are left.
