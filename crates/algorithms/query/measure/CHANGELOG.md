# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.3.23] - 2026-12-25

### Fixed

- `FaceDomain::contains` answered `Some(false)` for a point within rounding of the seam of a face that
  goes all the way round, as the wall of a pin does (#570).
- `FaceDomain` cut a face off below an edge that turns right in the middle of its B-spline or lifted pcurve, as a
  symmetric arch does: its bounds and the points it held were wrong there (#569).

## [0.3.22] - 2026-12-24

### Added

- `geodesics`: the shortest ways over a triangle mesh from some of its vertices to all others, exact but
  for rounding, with their paths; `geodesics_within` stops at a distance or a number of windows (#130).

## [0.3.21] - 2026-12-24

### Changed

- `cycle_volume_properties` measures a mesh that is closed by triangles without area, as exporters
  close a straight edge with a vertex in it. It refused them. Requires `axiolid-mesh` 0.3.8 (#545).

## [0.3.20] - 2026-12-23

### Changed

- `FaceDomain` decides points beside the edge of a plane trimmed by straight lines to within the
  rounding of its coordinates, where it was undecided within a billionth of the face's size (#457).

## [0.3.19] - 2026-12-23

### Fixed

- `exact_properties` converges on a face whose trim turns within microns of a cone's apex. The
  trim's points are rounded by more than a step along it there, and that noise was multiplied by
  the whole face under it; such a stretch is now measured from a line at its own start (#528).

## [0.3.18] - 2026-12-23

### Changed

- The rounding of evaluated boundary points is read from `axiolid-evaluate` (#460).
  No result changes.
- Requires `axiolid-evaluate` 0.3.27, which states that rounding.

## [0.3.17] - 2026-12-23

### Fixed

- The exact boundary distance closes where it ran to its step budget (#446):
  cylinders and spheres that touch each other or a plane, at a site's coordinates
  too, end on the point their axes name, and boxes a hair apart along an edge or
  at a corner bound at their diagonal gap.

## [0.3.16] - 2026-12-22

### Fixed

- Plan overlap, face domains (`FaceDomain`) and the layout of a body's items are
  decided at georeferenced coordinates as at the origin. Their slacks were a part
  in 1e9 of where the geometry sits, millimetres at a site's coordinates, and are
  now that part of its own size plus the rounding of its coordinates (#440).
- `closest_points_on_triangles`, and the mesh distances built on it, decide by
  exact orientation signs whether an edge passes through the other's face. Flush
  triangles whose corners a turn had rounded off one plane could be answered 0
  while lying apart (#517). The crate now depends on `axiolid-predicates` and
  `axiolid-guarantees`.

## [0.3.15] - 2026-11-13

### Changed

- `DistanceBounds::upper` (all distance and clearance queries, plan and body
  variants) is at least the distance between the boundary points the
  witnesses stand for, not their computed distance: it adds their evaluation
  rounding, 16 ulps of each side's witness scale. A plan overlap still
  reports `[0, 0]` (#439).

### Fixed

- At georeferenced coordinates `Clearance::Below` could be claimed within
  about `1e-8` of a limit the distance does not go below (#439).
- The exact Hausdorff lower bound takes off its witness's rounding (a face
  charted from far away but lying near the origin raised it up to about
  `1e-9` past the distance), and a point query's upper adds its nearest
  point's (#439).
- B-spline witnesses are padded by the de Boor evaluation's rounding, a
  bound that counts the degrees and the weights' spread (#439). A B-spline
  face whose weight ratio exceeds `1 / (64 L eps)` (`L` the sum of its
  degrees, about `3.5e13` for a bilinear patch) is refused with
  `ExactMeasureError::NonPlanarFace`, since that bound is first order.
- The exact Hausdorff upper bound about a B-spline patch's witness adds the
  distance from the witness to the centre of the patch's enclosing sphere
  (the control net's box midpoint), which it left out and so could report an
  upper bound below the distance (#459).
- The exact boundary distance and Hausdorff distance carry rounding margins
  derived from the magnitudes their numbers are computed from, in ulps of the
  coordinates, instead of `1e-12` of them. At georeferenced coordinates
  (450000, 5600000) the old margins left an interval about `1e-5` wide that
  never closed to the accuracy asked; a search now settles at a floor of
  128 ulps of its scale, about `3.2e-7` there and `6e-14` at unit scale, and
  an accuracy below the floor is never reported as met (#318).
- The distance search closes gaps along a planar face's normal on certified
  foot witnesses (the foot of a witness on a planar face, the closest points
  of two line edges) instead of waiting for patch centres to line up, and
  the point queries of the Hausdorff search pop equal bounds first in, first
  out (#318).
- The margin for taking two boundary points as touching is 128 ulps of their
  magnitudes, not `1e-12` of them: items of one body apart by more than that
  are measured instead of refused as `ItemsNearlyShareFace`, and at unit scale
  a `1e-13` gap is now a gap (#318).
- The sphere and torus branches of a projected range carried no rounding pad
  at all (#318).
- The Hausdorff matched bound, a translate's re-charted surface and cone pole,
  and the displacement gate use the same derived margins, and a plane,
  cylinder or elliptical cylinder is Lipschitz by its axes rather than
  `1 + |v|` times as steep, which had inflated the bound of patches charted
  in world coordinates (#318).

## [0.3.14] - 2026-11-04

### Added

- `cycle_volume_properties` measures the signed volume and centroid of a mesh
  that is a closed oriented cycle (every edge used equally often in each
  direction), such as shells that share an edge. It is bit-identical to
  `volume_properties` on two-manifold input and refuses anything open with
  `CycleVolumeError` (#416).
- `select_by_normal` and `extent_along` select the faces of a mesh whose normal
  lies in a `NormalCone` (the tolerance's angular part is slack on the
  half-angle) and measure their area and their extent along a direction.
  Selecting every face reproduces `surface_properties` area bit for bit
  (#417).

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

## [0.3.13] - 2026-10-28

### Changed

- The package metadata names rheonda UG (haftungsbeschränkt) as author, and commercial
  licences are available from rheonda UG (haftungsbeschränkt) (`LICENSE-COMMERCIAL`, ADR 0089).

## [0.3.12] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.3.11] - 2026-10-20

### Fixed

- `exact_properties` measures a solid far from the world origin correctly
  (#343). Its cone fields were integrated about the world origin, so on a
  national grid each term grew with the cube of a `5.6e6` m reach and the
  noise floor of every curved-face integral was set from that reach: a
  `0.57 m^3` box at `(6.0e5, 5.6e6, 204.5)` measured `0.544` to
  `0.664 m^3` depending on the last bits of its placement, a wall less
  flush openings up to 5 % off, each without an error. The solid is now
  moved to the centre of its vertices' bounding box and integrated there,
  and the centroid and second moments (still about the world origin) are
  shifted back by the parallel-axis terms. Such a solid measures its
  closed form to its input's own grid (`9.3e-10` m at `5.6e6`); one at
  the origin measures as before up to rounding. A B-rep the translation
  refuses (an elevated or banked alignment curve) is integrated in place
  about the same point: a curved face far out may then be refused as not
  converged, never measured looser.
- `second_moments` (and so `MeshMeasure`'s `second_moment_diagonal`) sums
  about the mesh's first vertex and shifts the moments back to the origin
  by the parallel-axis terms, as `volume_properties` already did (#343).
  About the world origin each term grew with the fifth power of the
  distance: a unit box at `(6.0e5, 5.6e6, 204.5)` measured
  `360016800160` against `360016800196.08` and lost its central moments
  entirely. It now matches the closed form to rounding.

## [0.3.10] - 2026-10-09

### Changed

- `boundary_distance`, `boundary_clearance` and the `body_*` distance and
  clearance in space stop as soon as the two boundaries are shown to meet
  (#273): a pair the search pops with a lower bound of zero is first asked
  for a point of each element that the two share -- the closest points of
  two line edges, or a point of a line edge and the point of a planar face
  at the same place, the face's certified by its domain. Two such points
  within the rounding margin the lower bounds carry give `[0, d]` with
  them as the witnesses, the interval the refinement would only converge
  to. Touching or crossing elements no longer refine round the contact
  until the accuracy or the step budget: two boxes sharing a face or
  crossing stop within a few steps, and on the `boundary_distance`
  benchmark a wall standing on a slab under a general placement measures
  in about 35 us instead of about 0.3 s (where the old search also ran out
  of budget at `[0, 1e-3]`), two crossing walls in about 55 us instead of
  27 ms. A gap wider than the rounding margin is never taken for a touch,
  and boundaries that are apart measure bit for bit as before. Curved faces
  and circle or ellipse edges show no touch this way and are refined as
  before.

## [0.3.9] - 2026-10-03

### Added

- Plan distance, clearance and overlap between bodies of several exact
  solids (#237): `body_plan_boundary_distance`,
  `body_plan_boundary_clearance` and `body_plan_overlap` take a
  `PlacedBody` (or a slice of items) per side, as the `body_*` queries in
  space. The plan distance is the least over item pairs of the distance
  between their shadows on the XY plane, by one shared search, so far
  pairs are never refined; it is zero where an item's shadow overlaps or
  lies inside one of the other body's, and the witnesses name their items
  (`BodyDistance`). `body_plan_overlap` answers `BodyPlanOverlap`: an
  overlap of positive area with the two items that show it, a certified
  gap, or undecided. Items of one body may overlap or touch freely in
  plan, so no layout is checked. The placement is applied before
  projecting along the world's `z`: a body turned about `z` measures as
  its plan turned, and a tilted body casts its tilted items' shadows.

### Fixed

- `plan_overlap` no longer leaves undecided an overlap that two level
  planar faces show when their shadows overlap only in part (a block over
  part of a column's disc): when the distance search shows neither an
  overlap nor a gap -- its budget taken by walls and edges whose shadows
  merely cross, or its run ended by a plan distance of zero met between
  two boundary points -- a second search over patches of planar faces
  that are not vertical alone, coarsest pair first, looks for one.

## [0.3.8] - 2026-10-03

### Added

- Boundary distance and Hausdorff distance between bodies of several
  exact solids (#229), one `ExactBRep` per item in a slice:
  `body_boundary_distance` and `body_boundary_clearance` (the least
  distance over item pairs, by one shared branch and bound, so far pairs
  are never refined), `body_boundary_hausdorff_distance`,
  `one_sided_body_boundary_hausdorff` and its `_with_budget` form (the
  Hausdorff distance between the boundaries of the unions). Witnesses name
  their items (`BodyDistance`, `BodyHausdorffBounds`, `BodyHausdorff`).
  The Hausdorff queries first show every pair of items of a body apart (a
  plane with a certified positive gap between them, or boundaries
  certainly apart with neither inside the other), touching without a
  shared patch of face (a plane between them within rounding where one of
  them has no face), or in exact face contact. Items in face contact (a
  column on its footing, blocks sharing a wall, stacked steps) share a
  patch that is interior to their union: each face in contact is cut down
  to its free region by an exact arrangement of the faces' boundaries on
  their common plane (`axiolid-overlay`'s `ArcArrangement`, now an
  optional dependency under `exact`), and the union's boundary is
  measured. Contact is exact when both faces lie, in the B-rep's own
  numbers, on one plane normal to a coordinate axis, which a placement
  turning about that axis keeps. A gap is never glued: two items a
  sub-millimetre apart are measured as apart, both facing faces on the
  boundary, whatever the tolerance (gluing and widening the interval by
  the gap would not be sound: a lifted column's base disc is a whole
  radius from the glued boundary). Anything else is refused by name in
  the new `BodyMeasureError`: `ContactPlaneNotAxisNormal` (items touching
  on a plane no coordinate axis is normal to, such as walls turned in
  plan), `ItemsNearlyShareFace` with the gap (items interpenetrating by
  no more than the caller's tolerance, or faces on axis planes at
  coordinates differing below rounding), `ItemsShareFace` (a face in
  contact that cannot be cut: a B-spline face, an elliptical edge) and
  `ItemsOverlap`.
  Every `body_*` query takes each side as a `PlacedBody`: the items in the
  body's own frame and one rigid placement (a slice, vector or array of
  items converts with the identity). Contact is found and cut in the
  body's frame, where an IFC body's extruded items stand on axis-normal
  planes, and the placement then moves the cut boundary, so a body turned
  in any direction keeps its contact cut; witnesses are in the world.
  Items turned against each other within the body's frame are still
  refused as `ContactPlaneNotAxisNormal`, and a placement that is not
  rigid as `Placement`.
  Distance needs no such check. A translated multi-item body closes as
  fast as one solid: faces match across items, a free region is bounded
  through the face it was cut from (so a cut that falls out differently
  in the last bit for the moved copy still closes at once), and each
  item's own support point seeds the lower bound. Ten stacked steps
  turned in plan and moved close both ways at 1e-9 in about 0.14 s.

## [0.3.7] - 2026-10-02

### Added

- `one_sided_boundary_hausdorff_with_budget` (#227): the one-sided
  boundary Hausdorff distance with the caller's cap on the splits, so a
  consumer bounds the work per pair. The interval is sound at any budget,
  only wider when it runs out.

### Fixed

- `boundary_hausdorff_distance` took its matched fast path only for faces
  with identical pcurves (#227). Prisms from `boolean_arc_prisms_exact`
  are trimmed in world coordinates, so two of them a translation apart
  were treated as unmatched and closed at first order: [1.0, 1.59] mm at
  accuracy 1e-4 after the whole 200k-split budget. Faces are now also
  matched as translates, independently of how the B-rep was built: same
  family, axes and shape (radius, semi-axes, angle, a cone's apex), and
  trims equal after the parameter shift the translation induces (for a
  plane the shift across its axes, for a cylinder, elliptical cylinder or
  cone along its axis only), to within a gate of 1e-9 relative. The other
  face is re-charted by the shift and bounded as before, the measured trim
  residue folded in, so the bound is `|t|`; a turned or resized face, by
  however little, is never matched this way. The lower bound is seeded
  with the support point against each matched displacement, exactly `|t|`
  from a translate's boundary. Those prisms, square, round or with an arc
  in the section, moved by 1 mm or 0.2 m in any direction, now close to
  1e-6 without a split.

## [0.3.6] - 2026-10-02

### Added

- Certified Hausdorff distance between exact boundaries (#224), behind the
  `exact` feature. `boundary_hausdorff_distance` returns
  `BoundaryHausdorff`: intervals certain to contain the two-sided
  Hausdorff distance between the boundaries of two `ExactBRep`s and both
  one-sided ones, refined to a requested absolute accuracy;
  `one_sided_boundary_hausdorff` measures one direction. Each interval is a
  `HausdorffBounds`, as for meshes, with witnesses: a point certainly on
  the measured boundary realising the lower bound, and its nearest point
  found on the other. Lower bounds are such points' distances bounded below
  by the certified distance search; upper bounds come from branch and bound
  over face patches, each bounded by a matched face of the other boundary
  (same family, same trim: `|S_A - S_B|` over the patch, exact for a
  translation) or by the 1-Lipschitz distance about a point. Copies offset
  by a translation and identical copies close in a few dozen splits at any
  accuracy (two columns 0.1 mm apart to 1e-6, an arched opening moved
  0.2 m, a re-export within the accuracy); other pairs close at first order
  in the patch size. A fixed budget can end refinement early; the interval
  stays sound, only wider.

## [0.3.5] - 2026-09-30

### Added

- Certified mesh Hausdorff distance (#148). `hausdorff_distance` returns
  `MeshHausdorff`: intervals certain to contain the two-sided Hausdorff
  distance between two triangle-mesh surfaces and both one-sided ones,
  refined to a requested absolute accuracy; `one_sided_hausdorff` measures
  one direction. Each `HausdorffBounds` carries witnesses: the sample
  realising the lower bound and its nearest point on the other mesh. Lower
  bounds are sampled points' distances bounded below through each
  triangle's support function; upper bounds come from branch and bound over
  subdivided triangles (the distance to a triangle is convex, so a piece's
  maximum is at a corner) with a best-first BVH, and flat convex patches of
  the target (edge pairs, closed fans) bound pieces across seams with a
  certified hull excess. Rounding is accounted for with explicit margins,
  including the drift of rounded subdivision midpoints. Open, non-manifold
  and degenerate meshes are measured; empty meshes, bad indices, non-finite
  positions and invalid accuracies are refused with `HausdorffError`.
- Hausdorff distance between polylines (#147), one-sided and two-sided,
  in 2D and 3D: `polyline_hausdorff_distance`,
  `one_sided_polyline_hausdorff_distance` and their `_2d` forms. The
  supremum over a segment of the distance to the other polyline is found
  among its ends and the points where two features of the other polyline
  -- vertices, segment interiors -- are equally near, since the distance
  to one feature is convex along a line.
- `frechet_decide_certified` and `frechet_decide_certified_2d` answer
  whether the Fréchet distance is at most `eps` only when rounding cannot
  change the answer: `FrechetDecision::AtMost`, `MoreThan`, or
  `Undecided` within the error margin of the floating-point decision.

## [0.3.4] - 2026-09-30

### Added

- Plan relations between exact bodies (#217). `plan_boundary_distance`
  and `plan_boundary_clearance` certify the distance between the bodies'
  projections onto the XY plane, with the contract of `boundary_distance`:
  the interval contains the distance, and the witnesses lie on the
  boundaries with their projections `upper` apart. A shadow is its
  boundary's, so the same search runs with horizontal gaps, directions and
  enclosing discs; the result is zero where the shadows overlap, including
  a body standing inside another's footprint. `plan_overlap` returns
  `PlanOverlap::Overlapping` with a plan point inside both shadows when two
  planar faces, not vertical, share an open patch in plan (a column on a
  slab), `Disjoint` with a certified gap, or `Undecided`.

## [0.3.3] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

## [0.3.2] - 2026-09-27

### Added

- Fréchet distance between polylines (#147): `frechet_distance` (the
  continuous distance: the least critical value of the free space that the
  Alt-Godau decision accepts), `discrete_frechet_distance` (Eiter-Mannila,
  `O(nm)` time, `O(m)` memory) and the decision `frechet_at_most`, each
  with a `_2d` form. Empty polylines, non-finite points and an invalid
  leash are `FrechetError`s. Floating point, not certified.

## [0.3.1] - 2026-09-27

### Added

- Face domains trimmed by pair sections of two B-splines: the section's
  nodes are kept as breaks, where its parameter speed changes.
- Face domains for B-spline and lifted pcurves. Turning points come from a
  dense scan of the derivative's signs with bisection, and a B-spline's
  knots are kept as breaks.

- Turning points of `Curve2::Implicit` pcurves, isolated with interval
  bounds, so faces trimmed by them get a certified domain.

### Fixed

- `FaceDomain::contains` counts winding -1 as inside (a face whose loops
  run clockwise in its parameters). It also moves a point by whole periods
  of a torus's second angle into the face's box.
- Face integrals split an implicit pcurve at its cell boundaries, where
  its parameter's speed jumps, so adaptive quadrature converges there.

- `FaceDomain::contains` decides a point whose ray passes through a
  boundary vertex or along a boundary piece, by simulation of simplicity
  (the ray runs just right of the point), instead of answering `None`. The
  centre of a diamond, whose every axis ray meets a corner, used to be
  undecidable.

### Added

- `FaceDomain` (#167): an exact face's parameter domain, answering whether
  a point lies in the face with a certificate or not at all; a point outside
  the domain's box in a coordinate that does not wrap is decided at once.
- `boundary_distance` and `boundary_clearance` (#125, ADR 0074): an
  interval certain to contain the distance between the boundaries of two
  exact B-reps, with witness points on both, and a comparison with a limit
  that answers `Clearance::Below`, `Above` or `Indeterminate`. Branch and
  bound over face patches and edge spans; lower bounds from Lipschitz
  spheres and exact projection ranges, upper bounds only from points
  certified on the boundary.

- `exact_properties` measures curved faces (#125, ADR 0073): cylinders,
  cones, spheres, tori, elliptical cylinders, B-spline faces, and planar
  faces bounded by arcs or ellipses. Each face is integrated over its own
  parameter domain by Green's theorem round its pcurves, with adaptive
  Gauss-Kronrod quadrature held to a relative error of 1e-13; nothing is
  tessellated. Seams, poles and apexes, and torus faces bounded by meridians
  are handled; a boundary that encloses nothing in the surface's parameters
  is refused.

### Changed

- `ExactMeasureError` is unchanged in shape (exhaustive, four variants), so
  this is a patch release. A face the module cannot integrate -- a surface
  family it has no integral for, pcurves that bound no domain, a surface it
  cannot evaluate there, an integral short of its error bound -- is
  `NonPlanarFace`, whose name predates curved faces, with the reason. The
  display text reads "cannot integrate a face (reason)".
- The `exact` feature now also enables `axiolid-evaluate` and
  `axiolid-curve`.

### Fixed

- `FaceDomain` and the certified distance read a point on a periodic face
  with a negative angle as outside it (#167): the whole-period shifts tried
  had the wrong sign, so `-0.2` was tried at `-0.2 - 2 pi`, not at
  `2 pi - 0.2`. Faces reaching a pole hid it, since the pole adds its own
  crossing.

- A planar face with a hole reported the hole's area added to its own: the
  fan summed triangle magnitudes. Areas are now summed as vectors, so a hole
  subtracts (a 4 x 4 plate with a 2 x 2 hole read 20 per cap, not 12).

- `exact_properties` honours face, shell-use and bound orientation. It
  read loop winding alone, which is only right for faces used forward; a
  `Reversed` cap off the plane `z = 0` added its volume instead of
  subtracting it (a unit cube at `2 <= z <= 3` measured 7/3). Every
  solid tested before sat on `z = 0`, where the error vanishes.
