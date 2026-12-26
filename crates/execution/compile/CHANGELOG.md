# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.3.72] - 2026-12-26

### Fixed

- A node of the graph that the compiled root does not reach no longer changes its mesh, or refuses it. A placed copy of the
  first of several flush cuts ended their chain, and the next cut was refused as a tangent void (#581). A cut
  that a further cut reads and something else as well is built for each, also between the roots of one call.
- How far the search for oblique curved faces and the reading of nested half-space intersections go no longer depends on nodes
  elsewhere in the graph.

### Added

- `CachedMeshCompiler`, with the `cache` feature: a compiler that keeps its meshes from one call to the next, by the
  content of the nodes, so that after an edit only the changed node and what stands on it are built. The
  results are those of `ReferenceMeshCompiler` to the last bit. In a building of 200 walls with 1,000 openings an edited wall
  takes 19 ms, a compilation afresh 3.6 s. Each call lists the nodes it built with the time and triangles of each, and
  those it kept (#213).

## [0.3.71] - 2026-12-25

### Added

- Sections and parts at stations along a chain in the plane, as a rail alignment with cubic transitions, carry a certified
  deviation, and their folds are decided. They were unbounded by name (#394).

## [0.3.70] - 2026-12-25

### Fixed

- A run of sections at stations, solid or sheet, that meets itself far away is refused as invalid input: more than a turn on
  the flat, a ramp that does not clear itself in a turn, a later leg through an earlier one. The mesh compiler
  built such bodies with walls through each other (#407).

## [0.3.69] - 2026-12-25

### Changed

- The deviation of a boolean's mesh is found from the closed-form distance of its triangles to the exact surfaces wherever
  they cover it. Reports take a third to a sixth of the time, by the same rules as before: a block less a sphere of 0.5 m
  1.3 s instead of 7.7 s, two cylinders crossing at 60 degrees 3.0 s instead of 17.5 s, a block less a cylinder 0.4 s
  instead of 1.0 s (1 mm, development profile, #563).
- A boolean with a large torus now says how far its bodies agree, where the comparison ran out of work.

## [0.3.68] - 2026-12-24

### Changed

- Deviation reports of booleans are faster: a block less a cylinder at a millimetre takes 0.5 s for 3.3 s, as its
  search cuts long facets across alone (#563). Bounds of faces straight one way may differ within the
  search's slack; they are certified as before.

## [0.3.67] - 2026-12-24

### Added

- `ReferenceExactCompiler` compiles fixed-reference sweeps of profiles along chains of segments and arcs
  whose planes hold the reference or are square to it: handrails, curbs, ring beams (#122).
- `ReferenceExactCompiler` compiles extrusions of hollow circles.
- `ReferenceExactCompiler` compiles disks swept along chains of segments and arcs: bent bars, stirrups,
  angled pipes, and polylines with a fillet radius or without (#122). A corner beside an arc stays refused.

## [0.3.66] - 2026-12-24

### Added

- `ReferenceExactCompiler` compiles primitives: block, cylinder, cone, sphere, torus, pyramid and wedge,
  alone, under rigid placements and as operands of booleans (#559).

### Changed

- The deviation report of a mesh cut from primitives is measured against their exact boolean, as for
  extruded and revolved operands, where it had no bound. That takes time where faces are doubly curved:
  a block less a sphere of 0.6 m took 13 s within a millimetre, for a mesh made in 35 ms. Meshes without
  a report cost what they did.

## [0.3.65] - 2026-12-24

### Changed

- Needs `axiolid-brep-boolean` 0.1.22 and `axiolid-brep` 0.3.9. Older ones gave wrong solids, without an
  error, for operands with a cavity from a profile with a hole turned all the way round (#137), and
  could find two equal cylinders that cross to share nothing (#121).

## [0.3.64] - 2026-12-24

### Fixed

- An extruded centre-line profile meshes as a closed solid that faces out, and a straight one of
  two points is taken. Requires `axiolid-construct` 0.4.5 (#543).

## [0.3.63] - 2026-12-23

### Added

- A B-rep face on a ruled surface whose sides meet at an end closes there, with or without
  pcurves, with a certified deviation: two arcs with the same ends bound a face, for one. An edge
  into such an end was refused as running into a collapsed ruling. A ruling of no length between
  the ends is refused as before (#502).
- `ReferenceMeshCompiler::compile_mesh_located` and `ReferenceExactCompiler::compile_exact_located`:
  a refusal with the node of the graph it arose at (#211, ADR 0116).

### Changed

- Every node either compiler does not compile is refused as `UnsupportedInput` with the name of its
  family (`axiolid_model::NodeFamily`). The mesh compiler refused one that is no body as
  `Unsupported`, with the operation alone, and the exact compiler named every curve or surface
  relation alike (#212).
- Requires `axiolid-model` 0.3.20, whose `NodeFamily` names a node.

## [0.3.62] - 2026-12-23

### Changed

- Requires `axiolid-brep-boolean` 0.1.19, `axiolid-measure` 0.3.20 and `axiolid-nurbs` 0.3.14.

### Fixed

- The exact compiler cuts a flush slab whose openings were round-tripped through world coordinates
  at every tolerance from 1e-3 to 1e-13. It refused it at 1e-8 and wherever the 9.3e-10 the round
  trip moved the openings by are features of their own (#457).
- A region of two half-spaces that meet in a slab thinner than the tolerance cuts its subject, at
  zero tolerance, where the cut at the tolerance is refused. It was refused as met only within the
  tolerance, and still is where the cut at zero tolerance is refused too (#457).
- A point within a millimetre of the end of a B-spline patch without pcurves is named on it, where
  some ran out of search work (#499).
- More booleans far from the origin have an exact result for their mesh to be measured against
  (#461).

## [0.3.61] - 2026-12-23

### Added

- A curved face on a B-spline surface that ends in a point (a degenerate patch, as STEP files
  round a corner with) is tessellated with a certified bound, whichever parameter the collapsed
  edge runs along, with and without pcurves (#499, ADR 0112).
- A curved face between two poles of its surface whose edges carry no pcurves (a lune, half a ball)
  is meshed on the side its loop has on its left. A reversed one needs a reversed planar face in
  the same B-rep to say which way its producer walks such loops, and is refused without (#500, ADR
  0115).

### Changed

- B-spline faces are certified with fewer triangles: a rational octant of a ball within 1e-3
  takes 3,156 where it took 8,380 (#499).
- An edge without a pcurve on any face is sampled closely only where it needs it. Quarter arcs
  ruled 1:0.03 take 9,134 triangles where they took 49,366, and 10:0.03, which ran out of
  vertices after 220 s, are certified in 0.65 s (#497, ADR 0110).
- A curved face whose edges carry no pcurves is certified within the chord budget: it reported up
  to 1.7 times it, its edges having taken all of it (#497).
- Requires `axiolid-brep-boolean` 0.1.18, which cuts a wall by a slightly tilted ring (#529) and
  blocks microns past a cone's apex (#528), and `axiolid-evaluate` 0.3.29 for the tighter bounds.

### Fixed

- A reversed planar face of a graph B-rep whose loop runs about the face's normal, as STEP and IFC
  write it (`SameSense = .F.`), is no longer meshed inside out, and a reversed bound turns its loop
  and not a curved face. Solids with such faces came out inverted or `OpenSolid` (#531, ADR 0115).
- A face round the rest of a sphere from a loop at its pole, with no seam, is refused by name. It
  was meshed as the region the loop encloses (#500).
- A wall less a ring turned about an axis 2e-8 to 1e-6 rad off its normal is certified. A gap in
  an exact face's loop is measured along each parameter at the surface's own rate there, not at
  the larger of the two, which made a gap along a tube's height as many times longer as its
  radius (#529).

## [0.3.60] - 2026-12-23

### Added

- A trim of a composite, a trim, a placed curve or a surface curve reads point and
  arc-length selectors, for a polyline, a station and a sweep alike (#432, ADR 0101).
- A trim of a polyline reads point selectors, and a sweep range on a closed polyline cuts it
  open. Both were refused (#524).

### Fixed

- A trim of a closed polyline or B-spline whose selectors run against its sense goes round
  through the curve's seam, as a trim of a circle does. It kept the part the trim leaves out,
  and reported nothing. A curve is closed where its ends meet, whatever it is flagged as
  (#524, ADR 0101).
- A sweep along a trim across the seam of a circle or an ellipse that a surface curve or a
  placement carries runs along that arc, not its complement (#524).
- A solid cut by a revolution about an axis tilted by up to a hundredth has an exact result, and
  its mesh a certified bound. The boolean refused it, for its operand's corners were off their
  own surfaces by up to the tolerance (#470).

### Changed

- Requires `axiolid-construct` 0.4.3 and `axiolid-brep-boolean` 0.1.17, and with them
  `axiolid-curve` 0.3.13, `axiolid-evaluate` 0.3.28 and `axiolid-nurbs` 0.3.12, which the exact
  results of slightly tilted revolutions rest on.

## [0.3.59] - 2026-12-23

### Added

- Runs of sections, placements at stations and folds are certified along elevated and
  banked curves under a vertical clothoid and over a chain plan, which were unbounded by
  name (#522).

### Fixed

- A trim of a closed composite curve whose selectors run against its sense goes round
  through the closing joint, as a trim of a circle goes through its seam. A sweep and a
  station took the part the trim leaves out, and the polyline compiler refused it (#433,
  ADR 0101).

### Changed

- The deviation report of a boolean whose result has only plane faces takes a small part of
  the time it took, at the same or a tighter bound: a face or triangle that ends where the
  other side does is bounded at once. One with curved faces is compared with its operands
  in about half the work (#468; `benches/boolean_deviation.rs`).
- Requires `axiolid-reference` 0.3.22 and with it `axiolid-evaluate` 0.3.27, whose frame laws,
  chord bounds and tables these results rest on.

## [0.3.58] - 2026-12-23

### Fixed

- A faceted operand whose corners are no binary fractions, or lie a rounding off the
  planes its faces name, has an exact boolean to be measured against again (#519).
- An opening flush with a round wall along arcs given by three points leaves no skins
  across it (#520).
- The distance from a mesh to its exact result no longer misses faces whose loop
  keeps a slit, and says so where a face cannot be triangulated (#523).

## [0.3.57] - 2026-12-23

### Added

- Faces over swept and ruled surfaces whose edges carry no pcurves are certified
  where they end at or cross a corner of the swept curve. They were unbounded by
  name (#498, ADR 0110).
- Holes that reach a pole of a curved face are cut out of it, where they were
  refused by name (#501, ADR 0112).

### Fixed

- A face with a pole, a seam and a hole is a manifold: the triangles between two
  samples of the seam and the pole are gone (#501).

### Changed

- A boolean of two curved operands meshes both by the angle they meet at, so pipe
  tees and oblique branches keep to the chord budget; they missed it by up to three
  times and have about twice the triangles now (#505, ADR 0080).

## [0.3.56] - 2026-12-23

### Added

- `DeviationReport::disagreement`: how far from the operands' surfaces the mesh
  and the exact solid can disagree about a point. It needs no exact result, so
  booleans the exact compiler refuses and ones with B-spline faces have it too
  (#513).
- `DeviationReport::two_sided` for booleans whose exact result has elliptical
  cylinders, as a round opening extruded obliquely leaves (#514).

## [0.3.55] - 2026-12-23

### Added

- A rectangular trim of a surface of revolution, of linear extrusion or of a
  ruled surface compiles as an open sheet with a certified bound, where only an
  atomic surface was trimmed (#455).
- The exact compiler revolves a profile whose axis, or whose contact with it, is
  off by rounding only, and reports the move as a `RevolutionAxis` reading. It
  refused such input (#465).
- A swept disk along an elevated or banked curve under a vertical clothoid is
  certified. It was unbounded by name, its heights carrying no error (#481).

### Changed

- A union whose result holds a crack thinner than its coordinates' rounding,
  between faces that should have fused, is decided by the exact compiler or
  refused as `SKIN_WITHIN_ROUNDING`, as a difference is. It was returned as a
  Solid where the exact compiler refused (#434).
- A rectangular trim's grid runs along the surface's creases (a B-spline's knot
  of full multiplicity, a corner of a swept curve), so a creased patch is
  certified instead of unbounded by name. A trim past a surface's parameter
  range is refused as such (#455).

## [0.3.54] - 2026-12-22

### Changed

- A boolean of placed operands is cut in its subject's frame whatever turn the
  tool is placed by, and one turn composed two ways is read as one (#458, #504,
  ADR 0096). A hole tangent to a beam's flange, a door flush with its wall or a
  corbel on a turned column no longer depends on the turn or on the distance
  from the origin, where some turns were refused as tangent contacts, and is
  not handed to the exact compiler, so attribute channels are kept. Meshes of
  booleans whose operands are turned against each other differ in their last
  bits.

### Fixed

- A run of sections with a longitudinal offset is cut at a mitre by the plane
  its mitred section stands in, the seam's plane moved by that offset. Rows were
  tested against the seam's own plane, so a run with a row between the two was
  meshed and reported unbounded, and one with a row clear of the moved plane
  could be refused (#484).
- A curved B-rep face with a hole or a curved trim is refined until its bound is
  within the chord budget. The bound adds the worst lens between a trim and its
  chords to the worst triangle, and each had the whole budget: a hole in a
  cylinder's wall was reported at 1.24e-3 to 1.73e-3 of a budget of 1e-3. A
  lens now takes at most half, and the triangles get what the trims leave
  (#462).
- A curved B-rep face over a surface with a corner inside it (a revolution,
  extrusion or ruled surface of a curve with a kink, a B-spline surface with a
  knot of full multiplicity) is sampled and meshed along the corner. Triangles
  across it were bounded to first order only: a kinked revolution stopped at
  262,144 triangles with a bound of 4.5e-2, and now meets 1e-3 with 2,080 (#466).
- A trim is sampled at its pcurve's own breaks too, and one with no chord bound is
  reported by its family and the reason (#436).

## [0.3.53] - 2026-12-22

### Added

- A boolean whose exact result has cylinders, cones, spheres or tori among its
  faces is bounded from the mesh to the exact result as well
  (`MESH_TO_EXACT`), and `DeviationReport::two_sided` is certified there (#348).
  `bound` covers this direction, so a mesh with material left in a curved cut,
  a round window not cut, now fails `meets_requested()`. A result with an
  elliptical or B-spline face keeps the one-sided bound (#514).

### Fixed

- A boolean whose operands lie flush along a curved face is decided by the exact
  compiler. The mesh cut left a skin thinner than the chord budget over a
  niche whose front lies on a round wall's face, and gaps round a plug that
  fills its round hole, because the two operands facet the shared surface at
  different angles (#348).
- `ReferenceExactCompiler` evaluates its bodies from an explicit stack, as the
  mesh compiler does, so a chain of clips, booleans or placements of any depth
  compiles instead of overflowing the thread's stack (#485; it took about 3,000
  clips on 8 MiB). A refused node is refused once per compilation.

## [0.3.52] - 2026-12-22

### Fixed

- A planar B-rep face's bound is measured at the mesh vertices its triangles
  use. A vertex that a curved neighbour's pcurve had placed within its slack
  was read where the topology has it, so the bound could be too small (#453).
- A measured boolean's search leaves room for the readings and the rounding
  floor its bound is widened by, so `meets_requested()` no longer fails by a
  reading a finer search could have absorbed (#469).
- An exact B-rep's curved face takes its side from the way its outer loop
  runs, as the topology audit and mass properties read it. A revolved section
  with a falling profile segment (a ring, a partial cylinder or cone) was
  tessellated with that wall or sector inside out and not reported a solid
  (#503).

### Changed

- A compiled polyline of a chain, or of an elevated or banked curve over a
  measured plan, builds its position table once instead of at every span
  (#487).

## [0.3.51] - 2026-12-22

### Added

- `DeviationReport::two_sided` bounds the distance between the exact shape
  and the mesh in both directions, so it also covers material the mesh has
  and the exact shape lacks; `DeviationContribution::mesh_to_exact` is each
  part's own other direction (#492, ADR 0080). `two_sided` is `None` where
  one direction is not certified: a boolean whose exact result has a curved
  face (#348), a tube along an ellipse, a B-spline or an elevated or banked
  curve, and a corner mitred beside an arc. `bound` and `meets_requested()`
  are unchanged. Around a B-rep face with edges that have no pcurve
  `two_sided` can be larger than `bound`.

## [0.3.50] - 2026-11-16

### Changed

- A boolean's curved operand is meshed at its chord budget times the sine of
  the smallest angle at which it meets a plane face of the other operand
  along their section (a plane against a cylinder, cone, sphere or torus, in
  closed form over the face's parameter box; at least a quarter, rounded down
  to a multiple of 1/256), so the cut of its facets stays within the budget
  where the faces meet obliquely (#380, ADR 0080). The factors come from the
  graph on every compile, so a mesh never depends on a report being asked for.
  The box intersected with the bent tube of #378 reports 9.9992e-4 where it
  reported 1.0216e-3 against a budget of 1e-3, and a column clipped by a
  roof plane 60 degrees from its axis 9.996e-4 where it reported 1.93e-3. The
  meshes of such booleans have more triangles (2212 where there were 792 for
  the bent tube: `mesh/oblique` in the release bench takes 19.1 ms where it
  took 6.8 ms, with its report 704 ms where it took 616 ms), those of
  booleans with no such pair are unchanged, and a boolean of operands that
  are certainly planar reads nothing from the graph (`mesh/planar` and
  `mesh/curved` are unchanged within noise). Under nested booleans a leaf is
  meshed at the least of their factors, not their product. This is an
  accuracy measure, not a certificate: the report still measures, and a pair
  of curved faces, an elliptical cylinder, a B-spline, an authored mesh or a
  contact grazing below 14.5 degrees can still miss the budget and report so.
  A plane that only touches a face, or that the face reaches across by no
  more than the cut's tolerance (a hole tangent to a flange, #243, wherever
  it is placed) is no section and keeps its chord; the reach is the face's
  greatest distance to the shallower side of the plane, so a slanted plane
  cutting through a thin pipe, or a plane tangent to a tube that also
  crosses it elsewhere, is a section. A torus face is read over its tube as
  well as its axis.

## [0.3.49] - 2026-11-16

### Added

- A curved B-rep face that reaches a pole of its surface is tessellated
  instead of refused (#463, ADR 0112): a sphere's poles and a cone's apex,
  and on surface relations a revolution whose profile reaches its axis and
  a ruled surface with an apex side, with or without pcurves. The pole is a
  vertex with no edge along the pole line (ADR 0059); the face's ring is
  closed there by a row of samples welded to the pole's vertex. An edge's
  end at a pole is not inverted: its `v` is the pole's and its `u` its
  neighbouring sample's, and its span into the pole is bounded along the
  meridians (rulings), as are spans near a pole whose lens cannot be had.
  A face that is a lattice with a pole row is meshed in fans, one per cell,
  bounded over the cell's quad by the bilinear interpolation bound and
  split only at their edge opposite the pole; a row whose cells' bound
  across it misses the budget, and a face that is no lattice, take the
  nominal triangles and the triangle bound. Between two poles the pcurves
  name the side of the meridians a face covers (of a sphere's two halves
  between the meridians at `u = 0` and `pi`, the second runs from `pi` to
  `2 pi`, not back to `0`); without pcurves only a full turn, one seam
  used once each way, is determined. Refused by name: a trim closing across a collapsed
  edge of a surface without such poles (a B-spline's degenerate edge,
  #499), a face between two poles without pcurves that is not a full turn
  (#500), a pole row wider than a period (`InvalidInput`), a hole reaching
  a pole (#501), and as before an edge that runs through a pole between
  its ends and a sample on a collapsed ruling (#502). The refusal `a curved
  B-rep face whose trim closes across a sphere pole or a cone apex` is
  gone.

## [0.3.48] - 2026-11-14

### Added

- An edge use without a pcurve on a B-rep face over a
  `SurfaceRelation::Revolution`, `LinearExtrusion` or `Ruled` is inverted
  onto the relation instead of refused (#454, ADR 0110), as IFC and Revit
  write most such faces. Each sample is located along the swept parameter
  by a certified one-dimensional search on its distance from the generating
  circle, line or ruling, required to have one connected minimiser (across
  a swept conic's seam), and checked against the linear tolerance; the
  other parameter is read in closed form. The face then meshes and is
  bounded as one over an atomic surface without pcurves is, sharing its
  edges' samples with its neighbours. Refused by name: a sample within the
  tolerance of the axis of revolution, of a ruled apex or on a collapsed
  ruling (`Degenerate`), off the surface with a certified floor, without
  unique parameters (a surface covered twice, an edge across a closed
  swept B-spline's seam, a fold, generators turning about the sample), a
  line extruded along itself (`Degenerate`), non-finite input or
  arithmetic (`InvalidInput`), and a search past its work cap
  (`BudgetExceeded`). The refusal `an edge use without a pcurve on a face
  over a surface relation` is gone. Faces without pcurves report up to 1.6
  times the budget on the tested fixtures, as atomic ones do, and an edge
  whose surface's speed varies by orders of magnitude along it (a ruling
  pivoting about a slow rim) is sampled finely throughout and can run into
  the curved-face vertex budget (ADR 0110, #497).

### Changed

- The arc length bound of an edge span without a pcurve, which sizes the
  lens's box, is `|C'(m)| h + sup|C''| h^2 / 4` where that is below the
  curve's speed bound times `h`. A conic's speed bound is its largest
  semi-axis over any span, so an elliptic edge over its flat side was
  sampled and refined far past its budget: an extruded 1.2 x 0.1 ellipse
  over its vertex meshes in 4,096 triangles instead of 32,768. The bound is
  only tightened, on atomic faces too (#454).
## [0.3.47] - 2026-11-14

### Changed

- Stationed spines, sectioned surfaces and open-section runs with turned
  sections, or along ellipses, B-splines and offsets beside them, have their
  folds decided exactly (#406, ADR 0082 amendment): a fold, or a touch within
  rounding and the frames' certified error, is refused as `InvalidInput`
  ("station-placed sections fold") by the mesh and the exact compiler alike,
  where it was reported `Unbounded` (`FOLD_NOT_EXCLUDED`); a clear run is
  certified. A section turned to face backwards along its basis is refused by
  the same rule. Only a span whose frames or turn cannot be bounded, or that
  crosses a curvature break of a frame read by quadrature, is still checked
  conservatively and reported unbounded by name where that cannot clear it.

## [0.3.46] - 2026-11-14

### Changed

- Flattening a 2D chain is narrowed (`axiolid_reference::bound`, #438): a
  chain with a sinusoid or two-point polyline parametric piece is no longer
  claimed. Curve-bounded boundaries and profile segments over such chains
  go from proven to unbounded, and a compiled polyline of such a chain is
  refused (`UnsupportedInput`, "an arc-length chain with a piece no
  certified position table reads"). An elevated curve over one was already
  unclaimed in 0.3.45 (#393). A claimed family whose chord
  bound is missing on a span is refined and, at the depth limit, refused,
  never accepted on the midpoint's sagitta; a chain with a fast intrinsic
  piece, whose evaluated ends are centimetres off, can reach
  `BudgetExceeded` below a tolerance its ends' gap exceeds.
- A swept disk along an elevated or banked curve over a chain plan is no
  longer unbounded by name (#438; 0.3.45 reported
  `UNCERTIFIED_DIRECTRIX_POINTS` for it, #393): see Fixed. Under an intrinsic
  profile it stays unbounded (`TODO(#481)`).

### Fixed

- A swept disk along an elevated curve over a chain plan (a line, a cubic
  transition and an arc) is certified against the exact tube (#438): the
  centre line, its tangent and its second derivative are read from the
  `ElevatedPositionTable` over the chain, and the bound charges their
  errors (`wall_jet_charge`, held against adversarially perturbed jets in
  a unit test). The evaluator's points were taken as exact there: the
  arc-length inverse's tolerance and every placement before a piece carry
  into them. A 0.3 m disk along such a plan over `[5, 95]` at 1 mm is
  certified at 1 mm and the exact tube lies within the reported bound. A
  swept disk along a chain with a sinusoid or two-point polyline piece was
  certified in 0.3.44 from the evaluator's points; it is now unbounded, by
  the generic reason ("the directrix could not be bounded"), since no
  certified arc length exists for such a piece.

## [0.3.45] - 2026-11-13

### Added

- `SKIN_WITHIN_ROUNDING`: the start of the `Degenerate` message a difference
  or an intersection is refused with when its result holds a skin thinner
  than its coordinates' rounding and the exact referee cannot decide it
  (#400, ADR 0102).

- B-rep faces on a `SurfaceRelation::Revolution`, `LinearExtrusion` or
  `Ruled` mesh when every edge use carries a pcurve (#411, ADR 0103), under
  the families `surface of revolution`, `surface of linear extrusion` and
  `ruled surface`, with a certified deviation. The tessellator reads a face's
  surface through a crate-private support view, and the three relations
  evaluate and bound their derivatives in closed form from the swept curve
  or the two sides, a line, circle, ellipse or B-spline (rational too). A
  B-spline is read only inside its domain and a ruled surface inside its
  unit square. Exact compilation of such a face stays refused.
  A boolean with such a B-rep operand now meshes, reported unbounded by name
  (`exact boolean over a B-rep operand with a face that is neither a plane
  with straight edges nor a warped face without a surface`); it was refused
  at tessellation before.

- `deviation::MESH_TO_EXACT`: the detail of the other direction of a measured
  boolean, how far any point of the mesh lies from the exact compiler's
  result (#329).

- Stationed runs, placements and section folds along a banked curve over an
  intrinsic plan (a canted alignment, #396) are certified where they were
  unbounded by name: the frame law bounds the roll from the cant law and
  compares every frame read with the exact rolled section. A fold inside a
  canted transition is found between the stations and refused ("sections
  fold"); it was checked conservatively and never refused. A canted run over
  a chain plan stays unbounded by name (`TODO(#394)`).
- A certified bound for the cells beside a mitre of a run of sections at
  stations, on a curved piece, with a changing section or a seam inside the
  cell (#335, ADR 0082). The exact solid at a mitre is each side extruded
  along its end tangent to the mitre plane (moved by the longitudinal offset)
  plus the planar faces between the two sides' cuts; the bound is closed form
  per cell and the mesh is unchanged. The openbimrs/ifc#443 deck, unbounded
  by name in 0.3.44, reports `Certified(4.88e-4)`, within its 1e-3 request.
- `deviation::EMPTY_RESULT`: the detail of a boolean whose exact result is
  empty and whose mesh is too, certified at `0` (#326).

### Changed

- A swept disk along an elevated or banked curve over a chain plan, or under
  an intrinsic (vertical clothoid) profile, is reported unbounded by name
  (`UNCERTIFIED_DIRECTRIX_POINTS`, "the directrix's points have no certified
  error") where it was reported certified (#393). The certificate read the
  evaluator's points, which have no certified error. `TODO(#438)` lifts it
  for chain plans, `TODO(#481)` for intrinsic profiles.
- An elevated curve over a chain plan is no longer claimed certified for
  flattening (`axiolid_reference::bound::certifies_flattening3`, #393,
  `TODO(#438)`): its chord bound under-reported the evaluated ends, so its
  polylines and curve-bounded boundaries are reported unbounded by name
  where they were reported proven.

- A flush slab whose openings were round-tripped through world coordinates
  (their sides moved by `9.3e-10`) is refused by name, `SKIN_WITHIN_ROUNDING`
  with the referee's reason, where 0.3.44 returned it with every opening
  lidded; the exact compiler cannot classify below that feature (#457). The
  same slab placed, or with exactly turned openings, now opens every opening
  where 0.3.44 returned a self-intersecting mesh (#400, ADR 0102).

- A B-rep face on a surface relation other than a revolution, a linear
  extrusion or a ruled surface is refused as `a B-rep face on a surface
  relation other than a revolution, a linear extrusion or a ruled surface`
  (it was `a B-rep face on a surface relation`).
- An edge use without a pcurve on a face over one of those relations is
  refused as `an edge use without a pcurve on a face over a surface relation`
  before any meshing, and a swept curve that is not a line, circle, ellipse
  or B-spline is refused as `a swept curve other than a line, circle,
  ellipse or B-spline` (`a swept curve that is not an atomic 3D curve` for
  a node of another kind); a zero axis or direction is invalid input (#411).
- An exact boolean whose result has a vertex off its edge's curve beyond
  what its report allows is refused by name (#445). It needs
  `axiolid-brep-boolean` with `BooleanError::VertexOffCurve`.
- An intersection of half-spaces (read through instances) is the tool of a
  difference or an intersection in both compilers, and so is a single
  half-space on the left of an intersection with a solid, which commutes
  (#326). Each further half-space's stand-in is sized by the stand-in so
  far, so a region of one is the single clip it was, bit for bit. The mesh
  stand-in of two or more passes the snap perturbations of cutting them
  together (`SNAPPED_OPERANDS`) into the result's deviation. A region is cut
  in its subject's frame too (ADR 0102), each leaf relative to it.
- A half-space on its own, or in a boolean that is no clip, is refused by
  name in the mesh compiler as `UnsupportedInput` (`half-space without a
  subject to size it by: ...`, `boolean of a half-space that is not a
  clip: ...`), where it was `Unsupported` with no input. The exact compiler
  names the new cases: `exact intersection of half-spaces without a
  subject: ...` and `exact symmetric difference with a half-space, which is
  unbounded`. A symmetric difference's refusal now comes after the empty
  operands' identities, so an operand's own refusal comes first.

- A cell beside a mitre that 0.3.44 reported unbounded ("a cell beside a
  mitred seam on a curved piece, or with a section that changes across it")
  is bounded, or named by one of two reasons refinement splits: "a cell
  beside a mitre does not advance across the mitre plane fast enough to bound
  the plane's cut" (a corner too sharp for the piece's turning over the cell)
  and "a cell between two mitres, on a curved piece or with a changing
  section, is too short to split". Runs that were unbounded there are refined
  near their mitres and report a bound (#335).

### Fixed

- A swept disk along an elevated or banked curve over an intrinsic plan
  (a clothoid) is certified against the exact tube (#393): the centre line
  is read from an `ElevatedPositionTable` built at a thousandth of the
  budget, whose error the bound carries, where the evaluator's own point
  was taken as exact. Only a plan under a fast curvature law is far off:
  a 0.3 m disk along a plan of curvature `0.002 sin(50 s)` over `[95, 98]`
  at 1 mm was reported certified at 1.20e-3, and the exact tube lay 2.84e-3
  from its mesh. On a clothoid the difference is about `1e-12`, within the
  table's error.

- A measured boolean whose exact result is all planar reports the other
  direction too (#329), as its own `DeviationPath::Boolean` contribution
  under `MESH_TO_EXACT`, widened like the boolean's own bound by the
  flattening, the readings and the rounding floor: the mesh's triangles
  searched against a welded, outward-oriented triangulation of the exact
  faces. Material the mesh has and the exact result lacks, connected to the
  body, now shows: an uncut full-width clip reports 4.76 where it reported
  0.175, and the strip of #325 at most 1.2 times 238.549 mm where it
  reported 175 mm. Consumers that read "the" boolean contribution now see
  one more. A skin authored within the tolerance that the exact compiler
  read away shows too, and may fail `meets_requested`. Curved results keep
  the one-sided bound (#348). The coordinates are taken relative to the
  result's own extent, so a wall far from the origin is bounded as tightly
  as one at it. The report of the two-door wall takes 1.4 to 1.6 times as
  long in the release bench (492 ms on main; 644 ms and 783 ms in two runs
  with the change), and a three-opening wall four million metres from the
  origin takes 6.8 s in a debug test, forward and reverse.

- A half-space clip is cut in its subject's frame, so a wall turned by a
  placement no longer comes back as a `Solid` with a lid thinner than
  rounding across a slot the clip opens (#400, ADR 0102). A difference or
  intersection whose result still holds such a skin is decided by the exact
  referee, bounded half-space tools included, where it reads nothing above
  the rounding reach, and refused by name otherwise.

- A sectioned surface and an open-section run (`SurfaceRelation::SectionedSurface`,
  `OpenSectionsAtStations`) whose section planes stop advancing are refused
  as invalid input, as a stationed spine is since #361 (#407). The same
  decision applies: exact for unturned sections on closed-form bend frames,
  a touch within rounding included (such a sheet was refused as a collapsed
  triangle before, now as a fold); conservative for turned sections and
  frames read by quadrature, never refusing and reporting the sheet
  unbounded by name when a fold cannot be excluded. A sheet that meets
  itself far away is not detected yet. The refusal reads 'station-placed
  sections fold' for spines too.
- A curved face's pcurve may walk a shared edge at another pace than the
  pcurve the edge was sampled through (#413). Each cached sample is located
  on the use's own pcurve: the parameter whose surface image is nearest the
  sample, searched with Brent's method between the sample before and a
  guess scaled by the pcurve's pace, so the parameters stay strictly
  monotone. A sample with no place on the pcurve, or further from it than
  the chord budget, is refused (`a shared edge sample is not located on a
  neighbouring pcurve`), where the pcurves were compared at uniform
  parameters before and a rim whose wall and cap circle differ in pace (a
  traced section of an exact union, an IFC pcurve) was refused as
  disagreeing in 3D. A located parameter within a thousandth of a step of
  its uniform parameter is put there, so a pcurve at the sampling use's
  pace triangulates as before. The deviation bound takes the chord bounds
  over the located spans, across a break piecewise (each piece's bound
  plus the break's distance from the span's chord, where a span with a
  break inside had none), and the samples' offsets from the surface once,
  in the triangles. The edge pass halves its spans until the located spans
  of every other use meet the budget, up to the segment cap. An exact
  result closes a pcurve's end onto its vertex within the smaller of its
  boolean's reading and the tolerance (and never less than the chord
  budget); the disagreement is part of the bound.

- A boolean with a face reaching a cone's apex or a sphere's pole is
  measured (#379). The deviation oracle no longer refuses the pole gap of
  such a face's loop ("an exact face's loops do not close in its
  parameters"): a loop that leaves the pole at the height it reached it
  closes there, whatever the jump in u. A cone's box ends at its apex,
  where its derivative bound is undefined, so the face is no longer
  reported unbounded ("cannot be bounded over its domain"). A partial cone
  keeping its apex, cut from a box, is certified within the budget.
- The B-rep tessellator refuses a curved face whose trim closes across a
  sphere pole or a cone apex by name, as `UnsupportedInput` ("a curved
  B-rep face whose trim closes across a sphere pole or a cone apex"). It
  used to exhaust the refinement depth after seconds (`BudgetExceeded`) or
  fail with "ring folds back"; the pole row of samples is `TODO(#463)`.

- The certified bound of a straight cell beside a mitre no longer assumes the
  mesh's mitre row lies on each side's own cut (#335). It does not where the
  two sides' cuts differ: a turn on a grade in the section frame, which 0.3.44
  reported `Certified(0.0987)` while the exact walls stray 0.1007 (now
  0.2236), and a longitudinal offset at the mitre, which it reported at 3.6e-11
  while the exact walls stray 0.5 (now 0.5). Both may stop meeting the
  requested chord error.
- A boolean with an operand that leaves nothing (a clip that misses its
  subject, an intersection of disjoint solids) is decided by an identity in
  both compilers (`S - 0 = S`, `0 - T = 0`, `S & 0 = 0`, `S | 0 = S`;
  #326). It was refused as `tool: mesh has no triangles` or `subject: mesh
  has no triangles` (mesh), or as `Degenerate` (exact). The exact compiler
  still refuses an empty root, `Degenerate`, since an `ExactBRep` cannot be
  empty; the mesh compiler returns an empty mesh, `MeshClosure::Solid`, as
  before. A skin a subject has pending (#400) passes through an identity to
  the root of its chain, where the referee decides it. An emptiness the
  general boolean reads only within the tolerance (operands overlapping by
  less than it) is not an identity: it is refused as `Degenerate`, as
  before, since the other operand would pass through with an exact report
  and the cavity dropped. The stand-ins a region builds are the exception:
  a meeting read within the tolerance there can be a touch at their margin,
  so the result at zero tolerance is taken, and a tool whose box lies
  wholly apart from the subject's envelope leaves nothing of the region
  there, decided exactly before the cut. A boolean whose exact result and mesh are both
  empty reports `EMPTY_RESULT` at `0`, widened by the report's readings and
  rounding floor, and unbounded when the empty result is that of flattened
  operands; an empty exact result against a mesh with triangles, or the
  reverse, is unbounded by name.
- A region, or a union with one, of tens of thousands of nested
  intersections no longer overflows the stack: whether a node is a region is
  decided on demand, iteratively, and remembered for the compilation or the
  batch, so a chain of n clips costs O(n) in all and a batch of roots does
  not pay the graph once per root (#326).

## [0.3.44] - 2026-11-03

### Added

- `PolylineCompiler` compiles a trim of a trim, of an offset, of a placed
  curve and of a composite (#424, ADR 0101). A trim reads its basis's
  parameter, an offset its basis's, a placed curve its source's and a
  composite its 3D arc length, as a swept directrix does: a window a trim
  above keeps narrows the inner trim's span, modulo the period on a closed
  conic. A trim of a composite is cut through the station flattening, each
  piece flattened between the native parameters a station reads, and the
  bound adds the certified error of a cut inside an ellipse or B-spline
  piece. Refused by name: a point or arc-length selector on a relation
  (#432), a trim across a closed composite's closing joint (#433), a trim of
  a composite measured in plan distance, holding an instanced or parameter
  curve, or ending inside an offset segment, and an offset of a trimmed
  composite cut inside a quadrature piece. Requires `axiolid-evaluate` 0.3.20.

- `station::placement_accuracy`, `PlacementAccuracy` and `PlacementBound`
  (#405): how far a node placed at a station lies from its exact
  placement, `Exact` on a line, `Certified` with the error of the
  placement's point and of each axis (`PlacementBound::displacement` for a
  local point), or `Unbounded` by name. Requires `axiolid-evaluate` 0.3.20.
- `SurfaceRelation::Ruled` (#402) compiles to an open sheet
  (`MeshClosure::Surface`) with a certified deviation, the new
  `DeviationPath::RuledSurface`. A side is a line, circle, ellipse or
  B-spline (rational too) over an oriented interval, or an apex point; the
  bound is the sides' curve term plus the rulings' twist term, derived in
  `ruled.rs`. A side on another curve family, a conic over more than one
  turn, a B-spline interval outside its domain and sides that coincide are
  refused by name.

- A union whose operands are placed by linear parts that differ in a bit,
  and whose contact the mesh cut cannot settle, is decided by the exact
  compiler (#391, ADR 0098): the union node is compiled exactly and the
  exact result tessellated through a resolved view of its own catalogs and
  pcurve intervals. The trigger is geometry: faces of the two operands that
  nearly share a plane within the linear tolerance
  (`axiolid_inspect::near_coplanar`), or a pinch (#194) or
  `UNMERGED_UNION_CONTACT` refusal. The result is accepted only as a closed
  solid that passes both guards, and is reported under the new details
  `deviation::REFEREED_UNION` and `deviation::REFEREED_UNION_EXACT`, with
  `COINCIDENT_OPERANDS` where the exact compiler read a feature within the
  tolerance. Its operands' attribute channels are dropped by name,
  `ProviderLimitation`.

- A stationed spine whose sections are different curved profiles that pair
  segment for segment (lines, circular and elliptic arcs: a disk growing, a
  rounded rectangle whose corners grow, an ellipse becoming a disk) reports
  a `Certified` deviation instead of `Unbounded` (#361, ADR 0082): the
  profiles are flattened together by `paired_profile_rings`, so the bound of
  the flattening holds for every interpolated section, and it is the
  profile's share and the fold margin. A polyline or B-spline segment or a
  different segment structure stays unbounded by name, and the exact
  compiler still refuses a curved section that changes. Requires
  `axiolid-construct` with `paired_profile_rings`.

- `deviation::TOLERANCE_READINGS` and `deviation::BOOLEAN_ROUNDING_FLOOR`
  (#421): the details under which a boolean measured against its exact
  result names the furthest any kind of reading within tolerance moved a
  feature, and the report's rounding floor.
- `deviation::REFEREED_DIFFERENCE`, `REFEREED_DIFFERENCE_EXACT`,
  `REFEREED_INTERSECTION` and `REFEREED_INTERSECTION_EXACT` (#423): the
  details of a difference or an intersection the exact compiler decided.

### Changed

- A station on a trim of a trim (or of a trim placed at a station) reads
  the outer trim's parameter selectors in the inner trim's basis's
  parameter, as a swept directrix and a polyline do (#424, the ADR 0082
  amendment of 2026-11-06), no longer as a distance along the inner trim.
  A nested trim's outer selectors that were distances along the inner trim
  name the basis's parameters now, so the point of every station on one
  moves, through `station::resolve`, `station::curve_path` and every run
  on it. Selectors other than parameters on such a trim are refused by name
  (#432). A window may lie past the inner trim by the linear tolerance along
  the curve (the tolerance over a certified upper bound of the carrier's
  speed, in parameter units; for a station basis, which has no options, by
  `1e-12 * max(1, |x|)`, the evaluator's rule for a distance); by more it is
  `InvalidInput`.

- A node placed at a station on a circle, a polyline, an elevated or
  banked curve over a line or a circle, an intrinsic plan alone or under a
  closed-form profile, or a composite of them reports its placement
  certified (#405), where it was unbounded on every basis but a line: the
  frame's error `F` grows every contribution of the instance, as the
  placement's rounding does, and is named once as a certified
  `StationPlacement` contribution. The source is re-meshed with room for
  the rounding and `F` when they would carry it over the budget. Frames
  read by quadrature, chains, a basis itself placed inexactly and a station
  beside a seam it is not read on stay unbounded, now with their reasons
  named; the exact compiler still refuses every basis but a line.
- The B-rep tessellator reads its supports through a resolved view, an
  edge's 3D curve, a use's pcurve with its parameter span and a face's
  surface, instead of looking each handle up in the graph (#412). A handle
  that does not resolve to a node of its kind (an edge curve, a pcurve or a
  face surface) is now refused up front by name with
  `GeomError::InvalidInput`, whether or not any face reads the handle. A
  shelled planar face whose edge use carries a pcurve handle to a Curve3
  node, or whose edge curve handle points at a Surface node, was meshed (or
  reported Unbounded) before and is refused now. A B-rep with broken
  topology is still reported as such first.
- A B-rep face whose support is a surface relation (a ruled, swept or
  revolved surface) is refused as `UnsupportedInput` for `Tessellation`
  (`a B-rep face on a surface relation`), no longer as `InvalidInput`; it
  was never a malformed graph (#402).
- A curve-bounded surface over a surface relation, and a sweep whose
  reference surface is one, are refused as `UnsupportedInput` for
  `SurfaceEvaluation` (`a curve-bounded surface over a surface relation`,
  `a surface relation as a reference surface`), no longer as `InvalidInput`
  (#402).

- A union of differently composed turns that was refused by name
  (`UNMERGED_UNION_CONTACT` or a pinch) now fuses where the exact compiler
  fuses it, and one that came back as a body with sub-rounding wedge cracks
  is replaced by the exact union's tessellation. Where the exact compiler
  refuses too, the refusal keeps its message and ends with "; the exact
  referee refused: {reason}"; an unsettled but valid mesh result is
  returned as before. Mesh operands are never refereed.

- An edge curve without a p-curve is sampled at its derivative breaks first
  (#342): a polyline's corners, a B-spline's full-multiplicity knots and a
  closed curve's seam are samples, with uniform power-of-two spans inside
  each piece between them, shared by the faces using the edge. A straight
  polyline piece is one span with a chord bound of zero, so a sharp polyline
  edge no longer exhausts the segment cap and fails with `BudgetExceeded`
  at a tight budget (a closed square compiles at 1e-4 and 1e-6 with its
  four corners and its vertex, and a zero bound). An edge some use runs
  through a p-curve is sampled whole, uniformly, as before.
- The exact referee decides a difference or an intersection whose mesh
  holds a void the exact result lacks, bounded by skins within rounding of
  each other (#423, ADR 0098): a flush door cutter placed with its wall no
  longer leaves the cut-out void. It fires only when faces of the operands
  nearly share a plane within the linear tolerance, the mesh has more
  than one component and more shells than the exact result, and the exact
  compiler read the operands' faces no further than their rounding. The
  mesh is then the tessellation of the exact result, accepted only as a
  closed solid, or empty, with no pinch and no two bodies within the
  tolerance. Otherwise the mesh result stands and a measured deviation
  names the extra shell as unbounded (#392). A skin or void thinner than
  the tolerance but above rounding stays as authored (ADR 0096, D7, #291),
  and a half-space tool is not refereed. Unions keep their trigger.
- A measured boolean is `Unbounded` ("boolean: the mesh has more shells
  than the exact result") when its mesh has more connected components,
  with bit-equal positions taken as one vertex, than the exact result has
  shells (#392). The measured distance is one-sided and cannot see an extra
  shell; fewer components are no refusal.

### Fixed

- A trim of a full-turn trim of a closed conic kept the wrong arc when an
  outer selector landed on the seam: `trim(trim(circle, 0, 2 pi), pi, 2 pi)`
  was the near half `[0, pi]`, and a swept directrix's `parameter_range` on
  a full-turn trim read the same way (#424). An end that lands on the start
  of a full turn is its end when it is the larger one asked. The window of a
  nested trim and the sweep range of a directrix on a trimmed conic or a
  trim of a trim are read to the linear tolerance along the curve (the
  tolerance over a certified upper bound of the carrier's speed: `1/r` of a
  circle, `1/|d|` of a line, `1/max semi-axis` of an ellipse, the evaluator's
  derivative bound of a B-spline, `1` of a composite's arc length), as the
  tolerance a length is accepted to, no longer to the linear tolerance taken
  as a parameter. Where no speed bound is known the window is read to
  `1e-12 * max(1, |x|)`, failing closed.

- A station-placed spine whose section planes fold is refused as invalid
  input, by the mesh and the exact compiler alike (#361). A section vertex
  on the inner side of a bend at or past its centre of curvature (the plan
  arc's radius against the section's lateral extent, a vertical arc's
  against its up extent in the section frame), or one receding along the
  tangent faster than the basis advances, makes the sections cross: the
  loft was meshed into a self-intersecting shell and reported certified.
  The check is exact where the frame law has a closed-form bend (unturned
  sections along a line, circle, polyline, elevated or banked curve over
  those, or an intrinsic curve; a touch within rounding is refused too) and
  conservative elsewhere (a turned section, a frame read by quadrature):
  there it never refuses and reports the run unbounded by name when a fold
  cannot be excluded. A fold between two far-apart parts of the run is not
  detected.

- An extrusion of a polyline profile with runs of collinear vertices avoids
  degenerate cap triangles whatever its placement whenever a triangulation
  avoids them, and a cap triangle that is a sliver and flat to rounding is
  refused by name (#415, in `axiolid-construct`).

- A run of sections along a curve that is itself placed at a station whose
  frame is not exact is unbounded by name (#408), where it was certified
  against the read placement rather than the exact one, a run of 130 or
  more sections included. Its folds are still decided, on the frames as
  read, and refused. Requires `axiolid-evaluate` 0.3.20 for
  `FrameLaw::atomic_placed` and `FrameLaw::with_placements_read_as_exact`.
- A boolean's deviation report (and the exact union referee's, #391) covers
  the boolean of the operands as read (#421), each moved by at most the
  named readings, which may change the topology against the operands as
  given: the furthest any kind of
  reading within tolerance moved a feature (an angle turned counts as a
  distance over the operands' extent) and the report's rounding floor are
  added to the measured distance, not combined with it by worst, and are
  named as contributions of their own next to the coincident supports'. A
  report whose merged points, contacts or incident points moved further
  than its coincident supports no longer yields a bound below the move.
  The bound of a boolean measured against an exact result grows by those
  two terms.

- A closed B-spline edge whose span crosses the seam past a C0 knot such as
  0.1, 0.2 or 1/3 keeps its chord bound: the copy of the knot one period on
  is mapped back to the knot exactly, not by `(t + period) - period`, which
  left the piece ending an ulp past the knot (#426).

- A curved face's Delaunay flips (#425) visit interior edges in key order, not
  in a `HashMap`'s: compiling the same B-rep twice gave different triangles
  (a cap bounded by a circle, whose corners are cocircular) or the same
  triangles in a different order (a unique triangulation), from call to call
  and process to process. Each flip's decision is unchanged.

## [0.3.43] - 2026-11-03

### Fixed

- A mesh union whose result holds two bodies within the linear tolerance of
  each other (faces in contact under a general rotation, or a gap smaller
  than the tolerance) is refused by name, `GeomError::Degenerate` starting
  with `UNMERGED_UNION_CONTACT`, instead of returned as two disjoint solids
  (#356, #357). A union whose operand already holds two shells within the
  tolerance is refused too.
- A boolean of operands placed by the same linear part (a rotation and
  uniform scale) is cut in their shared frame and the result placed, so
  faces in contact under a general rotation merge (#356), and a flush
  opening under a turned placement shared with its wall cuts through; the
  world-frame cut remains the fallback. A snap in that frame is reported
  with the placement's rounding added.

### Changed

- Depends on `axiolid-inspect` (`surface_gap`) in production (ADR 0096).
- A union reads its operands as touching within the linear tolerance: faces
  of the two operands on a shared axis-aligned plane within the tolerance
  are set onto each other, so such a union fuses into one body, adding at
  most the tolerance of material. The move is reported under
  `SNAPPED_OPERANDS` (#357, ADR 0096). Differences and intersections keep
  the rounding reach (#291).

## [0.3.42] - 2026-11-03

### Added

- Runs of sections at stations along an intrinsic plan report a certified
  deviation (#361): a clothoid, or lines, arcs and transitions in one
  piecewise law, alone, level in space or under an elevation (a gradient
  curve), in the section and the plan frame. The bound rests on the
  curvature law's closed-form derivative suprema and a certified position
  table (`axiolid-evaluate` 0.3.19). A 5 km alignment at a 1 mm chord error
  compiles and certifies in about 370 ms. The `UNCERTIFIED_FRAMES` text no
  longer names intrinsic curves in general: chains, banked curves over an
  intrinsic plan, intrinsic space curves with torsion or tilted, and
  offsets beside intrinsic curves stay unbounded by name.

## [0.3.41] - 2026-11-03

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

### Fixed

- A box less a torus whose tube leaves through its top face (#381), and a
  column united with a revolved bend whose cap lies in its foot (#382),
  compile exactly at a micrometre; requires `axiolid-brep-boolean` 0.1.13.

## [0.3.40] - 2026-10-29

### Changed

- The exact boolean takes any operand the exact compiler compiles exactly,
  as subject or as tool, read through its placements: an extrusion, a
  revolution (its cylinders, cones and tori), another boolean, or whatever
  else it compiles exactly, instead of refusing all but a placed extrusion
  ("exact boolean operand that is not an extrusion", "exact boolean tool that
  is not a placed extrusion"). A box united with a quarter-turn revolution of
  a circle is certified by `compile_mesh_with_deviation` within the budget;
  its difference and intersection are measured like an extrusion's, and an
  oblique cut of faceted operands can exceed the budget (#380). The
  measurement covers the torus faces as it does planes and cylinders. An operand the exact
  compiler refuses is refused with its own family named ("primitive",
  "tapered revolution", "polygon mesh", "half-space", a full-turn profile
  touching the axis). A tool that is a boolean is exact now too: the
  tool is compiled exactly, and what cannot be compiled is refused by name
  (#326's triage decision). Its half-space-intersection example is still
  refused by `compile_clip` (#378).
- The deviation search no longer stops at 10% above its lower bound when
  that gap straddles the requested budget: it keeps tightening while the
  bound straddles the budget, within the cell cap and the resolution floor
  (it can still stop above the budget), so a mesh whose true deviation is
  within the budget is usually certified within it (a torus' tessellation at `1e-3` measured `0.95e-3`
  and was reported `1.004e-3`) (#378).

## [0.3.39] - 2026-10-29

### Changed

- The exact compiler builds the union and the intersection of placed
  extrusions (and of placed booleans, as subjects), as it did the
  difference, through the general boolean; the deviation report certifies
  their meshes against that result like a difference's, the same measured
  bound, instead of `Unbounded("exact union or intersection of placed
  operands")`, so a circular column united with a box at chord `1e-3`
  reports a Certified bound within the budget. A tool that is itself a boolean
  is still refused by name (#326). An intersection that leaves nothing
  is `Degenerate` naming its operator, no longer "difference" (a union
  cannot leave nothing). A symmetric difference of placed operands is
  refused by name (#376).

## [0.3.38] - 2026-10-29

### Fixed

- A fixed-reference sweep along a chain that ends at its start with a
  corner is refused by name instead of being swept open with crossing end
  caps (#375).

## [0.3.37] - 2026-10-29

### Added

- A fixed-reference sweep along a tangent-continuous chain of segments and
  circular arcs, open or closed, is proven within the chord budget (the
  profile's share plus half the budget for the walls, none along one
  segment) when the reference is normal to the plane of every arc or lies
  in it; the twist of a reference that only nearly is comes out of the
  walls' half, so the sum stays within the budget; the deviation report
  names it "segments and arcs" (#122). An arc whose twist is more than an
  eighth of the budget (oblique to the reference) is still swept as sampled
  and reported unbounded.

### Changed

- A fixed-reference sweep refuses a corner in its directrix by name, as the
  format requires a tangent-continuous directrix (#122). A closed chain
  proven by the segment and arc path is swept without caps; a twisting one
  is still swept as sampled and capped. The deviation detail of a proven
  segment or arc is now "segments and arcs".

### Fixed

- A swept disk wider than the bend of a lone arc it follows is refused
  instead of meshed into a tube that folds through the bend's axis (#122).
- A fixed-reference sweep along a circle whose frame is not orthonormal
  (an ellipse in all but name) is reported unbounded, where it was reported
  proven although it is swept as sampled (#122).

## [0.3.36] - 2026-10-28

### Fixed

- A mesh `Revolution` of a contour with an arc ending on the axis (a half-
  or quarter-disc) compiles closed with one vertex per pole, in a full and
  a partial turn, instead of being refused as a pinch (#365); the flattened
  profile now ends segments at their exact joints (`axiolid-construct`).

## [0.3.35] - 2026-10-28

### Changed

- A mesh `Revolution` whose profile touches the axis now compiles to a
  closed mesh instead of failing with `UnsupportedInput` (#363, from
  `axiolid-construct`), unless a full turn touches the axis at an isolated
  vertex, which pinches the solid and stays `UnsupportedInput`; a `TaperedRevolution` touching the axis is still
  refused (#364).

## [0.3.34] - 2026-10-28

### Changed

- The package metadata names rheonda UG (haftungsbeschränkt) as author, and commercial
  licences are available from rheonda UG (haftungsbeschränkt) (`LICENSE-COMMERCIAL`, ADR 0089).

## [0.3.33] - 2026-10-28

### Fixed

- A mesh `Revolution` or `TaperedRevolution` whose profile crosses the axis
  now fails with `InvalidInput` instead of compiling a self-intersecting
  solid, and one touching it with `UnsupportedInput` instead of compiling a
  degenerate solid, for full and partial turns alike (#351, from
  `axiolid-construct`; proper meshing of touching profiles is tracked in
  #363).

## [0.3.32] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

### Fixed

- An edge without a p-curve that leaves its B-spline face's surface by more
  than the linear tolerance is refused by name ("leaves its B-spline face's
  surface"), where the certified search ran out of budget refining toward
  the parameter resolution and reported `BudgetExceeded` (#320, ADR 0086
  amendment). A sample whose strict search overruns its budget is retried at
  the model tolerance and accepted when that pass proves it unique.

## [0.3.31] - 2026-10-20

### Changed

- A B-rep face without a surface reports its slab width whenever its
  corners are not exactly coplanar (#343, ADR 0080 amendment
  2026-10-20). Within the linear tolerance of its fit plane it reported a
  proven `0`, so faceted IFC walls whose faces lie up to `4e-10` m off
  their plane read as exact. Coplanarity is now decided in exact
  arithmetic on the stored corners (certified `orient3d`), and a face that
  fails it reports `Certified(w)` under `"non-planar face without a
  surface"`, the width #261 computes, however small; `0` now means
  planar. An exactly coplanar face, tilted or not, still reports `0`; a
  face warped beyond the tolerance reports what it did, and authored
  polygon faces keep their tolerance rule.

## [0.3.30] - 2026-10-20

### Added

- B-rep edges without a p-curve whose B-spline or polyline curve does not
  already run from vertex to vertex are trimmed at their vertices (#333),
  which were refused by name. A B-spline locates each vertex by the
  certified global projection (`axiolid_nurbs::project_curve3_certified`,
  at a thousandth of the tolerance), its minimiser cover refined to a
  fixed parameter resolution by certified speed bounds, and requires that
  cover to be one connected interval: a vertex whose certified distance
  lower bound exceeds the tolerance is refused as off the curve, one the
  curve passes more than once as ambiguous. A polyline locates each vertex
  on its segments exactly, under the same uniqueness rule. On a closed
  curve (a closed polyline, a B-spline whose closed seam verifies) the
  edge runs forward from its start vertex across the seam where it must,
  and is the whole curve from a single vertex; two vertices at one point
  are refused as ambiguous. Section curves stay refused by name. A span
  over a polyline corner, a B-spline's full-multiplicity knot or a closed
  curve's seam is now bounded piecewise, the split points' distance from
  the span's chord added, where its chord bound was missing before.

### Changed

- The "result touches itself" refusal (#194) is shown to refuse only true
  contacts (#328, #327); no code path changes. Chains of half-space
  intersections, each plane through an edge an earlier cut left, compile
  to their analytic volume under placements, and a seeded sweep of such
  chains is never refused. The refusal openbimrs/ifc met is a non-convex
  subject: a wall notched by a sloped clip, cut by a plane through the
  notch's corner, is two solids meeting along the corner line; the same
  strip cut with its prism's walls first compiles to its analytic volume.
  The box tangent to a curved wall's inner face (#327) touches it along a
  ruling of the chorded face exactly on the tangent plane; a unit in the
  last place past it, the box crosses the ruling by under `1e-15` and the
  slit that opens, about `1e-13` wide, is returned closed: both stay
  refused. `tests/half_space_chain_contact.rs` pins the chains and the
  notch; probe `scripts/probe_pinch_mutants.py` (7/7 killed).

### Fixed

- A boolean's deviation measurement admits an exact face whose pcurve
  loops close only within the readings the exact boolean took (#334), up
  to the largest linear one it reported (`BooleanReport::linear`), never
  beyond the caller's linear tolerance, in parameters by the surface's
  largest first derivative. It refused such faces by name ("an exact
  face's loops do not close in its parameters"), so a flat wall whose
  openings' faces coincide with its own or each other's within `1e-8`
  was left unbounded. The slack holds the gap measured, so the bound
  stays sound, and loops that close exactly keep their rounding gap: the
  all-planar bound of #314 is unchanged. A synthetic wall `5 x 0.25 x 3`
  less a door and windows whose caps and shared side are `1e-8` and
  `3e-8` off is certified at about its readings (`2e-8`, `6e-8`), its
  exact volume checked; at `0` it stays at rounding (`1.3e-12`). Probe
  `scripts/probe_closing_reading_mutants.py` (5/5 killed).

- A B-rep whose planar face shares a straight edge with a curved face
  closes (#336): a D-shaped half cylinder (a half-cylinder wall and a
  planar face sharing two rulings, with two half-disk caps) compiled open,
  since the wall sampled each ruling in pieces and the planar face took
  only its endpoints. Every edge a curved face uses is now sampled once,
  before any face, from the strictest requirement of all the faces using
  it (the largest of their power-of-two span counts), and every face takes
  those samples, a planar face's straight edges included. The mesh no
  longer depends on the order the shell lists its faces in. A planar face
  that takes samples adds their distance off its plane and off their edge
  to its bound.

## [0.3.29] - 2026-10-18

### Fixed

- Requires `axiolid-reference` 0.3.9, and through it `axiolid-evaluate`
  0.3.17, whose certified frame laws and intrinsic positions 0.3.28 uses.
  0.3.28 accepted `axiolid-reference` 0.3.8, which accepts any
  `axiolid-evaluate` from 0.3.12, so a lockfile holding an older one did
  not build.

## [0.3.28] - 2026-10-18

### Added

- `PolylineCompiler` compiles trimmed, composite, offset and intrinsic
  curves (#317), which it refused by name, so an `OpenProfile` whose path
  is such a relation compiles too. A trim of an atomic 2D or 3D curve is
  the basis flattened between the trim parameters with its own chord
  bounds, the parameters read as a station basis reads them (a closed
  conic wrapped from the start selector by the trim's sense, across its
  seam), in the trim's sense; a parameter past a non-periodic basis's
  domain is refused. A composite is its segments compiled to the budget in
  their senses, each joint one shared vertex (the earlier segment's end,
  and the first vertex where it closes), the bound the worst segment's
  plus the largest joint gap within the linear tolerance (the segments
  compiled once more within the budget less the gap when that misses it);
  a larger gap is refused by name. A constant offset (2D: the left normal;
  3D: `V x T`) of an atomic curve, a trim or a composite takes its basis's
  parameter, offsets piece by piece on the side each piece's direction
  gives, and is bounded by `h^2 / 8 sup |P''|` from the basis's derivative
  bounds through the unit-vector rule of the certified station lengths
  (#294, #307), cut where the basis is not `C^2`. A 2D intrinsic curve,
  and a 3D one whose torsion law is identically zero, is bounded by its
  curvature law (`h^2 / 8 sigma sup |k|`), across seams of a piecewise law,
  and its vertices are certified positions (`bound::IntrinsicPositions`,
  an eighth of the budget, the largest vertex error added to the bound),
  never the evaluator's quadrature estimate; an offset beside a 2D one is
  cut at its seams and read the same way. Still refused by name:
  implicit and banked curves, a 3D intrinsic curve with torsion, a trim of
  a relation or a placed curve, an offset of an offset, of a placed curve,
  of a chain, implicit or 3D intrinsic curve or across a corner of its
  basis, a 3D offset without a reference direction, offsets by stations,
  and surface and parameter curves.
- `FINER_FACTOR`, re-exported from `axiolid-brep-boolean` with the
  report it describes (`BooleanReport::finer`, #332).
- Certified deviations for runs of sections at stations whose frames are
  read by quadrature (#316): along an ellipse, a B-spline, and an offset
  beside a line, a circle, an ellipse or a B-spline, constant or by
  distances. Such a run reported `Unbounded(UNCERTIFIED_FRAMES)`; its
  cells are now bounded against the exact frame law
  (`axiolid_reference::station::FrameLaw`, its quadratures certified to a
  thousandth of the run's budget), each vertex charged the read's
  certified distance error, point error and axis error on top of the
  chord bound (the `station::bound` module documentation). Runs along the
  openbimrs/ifc#443 deck's offset beside an ellipse, a tapered run along a
  B-spline and runs along an ellipse and its offset are certified within
  a millimetre request, and a dense sampling of the exact solid, framed
  independently of the kernel, stays within the bound
  (`tests/station_bound_quadrature.rs`). The deck's own run, which
  crosses the corner its widening law makes at station 2, is still
  unbounded by `MITRED_SECTIONS`: a cell beside a mitre on a curved piece
  is not bounded. Intrinsic curves, chains and offsets beside them,
  skewed circles and steep tangents stay `UNCERTIFIED_FRAMES`, whose
  message now names them.

### Fixed

- An edge without a p-curve is bounded by its vertices, not by its
  curve's domain (#319). Each vertex is located on a line, circle or
  ellipse by closed-form inversion, its residual checked against the
  linear tolerance: a line is the segment between the two parameters (an
  `IfcLine` with a unit-length vector no longer refuses with "ends 1.999e0
  from its vertex"), a circle or ellipse the arc forward along the curve
  from the start vertex to the end vertex, and the whole turn from an
  edge's one vertex, wherever the curve's own parameter starts. The shared
  samples and the deviation report cover that span only. A vertex off its
  curve, two distinct vertices at one point of a closed curve, and any
  other family whose domain does not already run from vertex to vertex
  (a B-spline, say) are refused by name. The edge runs in its curve's
  sense from `Edge::start` to `Edge::end`: an exchange format's edge that
  runs against its curve (IFC `SameSense = .F.`) is that edge with its
  vertices swapped, used the other way.
- Curved walls whose openings abut, one's side reaching a few
  micrometres or just under the tolerance past its neighbour's, are
  certified (#332): the general boolean refused the cut, so the deviation
  report left the boolean unbounded; it now cuts it again at a finer
  tolerance (`axiolid-brep-boolean`). A wall of radii `6` to `6.25` less
  five wedge openings, abutting by `15 um` and `0.6 mm`, is certified
  within the millimetre requested, its exact result at the closed-form
  volume.
- A box touching a curved wall's inner cylinder along a ruling compiles
  exactly at the closed-form volume (#327). Its mesh, whose material is as
  thin as nothing along the contact, stays refused as a result touching
  itself (#194) on the tangent plane and a unit in the last place past
  it; a unit short of it, the box is certified.
- A piece of a composite basis after an ellipse, a B-spline or a numerical
  offset carried no error for where its start truly lies: the kernel sums
  the estimated lengths before it, and the run's measure now adds that
  sum's distance from the certified joint (#316).

## [0.3.27] - 2026-10-16

### Added

- `deviation::COINCIDENT_OPERANDS` (#324): a boolean whose exact result
  read faces of its two operands as one surface within tolerance reports
  how far that reading moved an operand, as a certified contribution of
  the boolean path next to its measured one, as a snap's move is
  reported. Such booleans now carry two contributions instead of one.
- Bounded half-spaces along their placement's `z` (#321,
  `SolidOperation::BoundedHalfSpaceAlongZ`), in both compilers: the kept
  side of the plane within the prism of the boundary along the placement's
  `z`, at any angle to the plane, the boundary at `placement * (u, v, 0)` as
  written. The mesh compiler builds the oblique slab (its boundary chorded
  within the budget over the frame's longest axis); the exact compiler builds the
  prism in the boundary's own plane, a margin past the subject's envelope
  both ways, and intersects it with the plane's side over the envelope, so
  an arc is a cylinder wall the plane cuts in an ellipse, and the mesh's
  deviation is certified against it. The IFC2X3 gable wall of
  openbimrs/ifc#515 (four sloped planes over vertical prisms) is
  49.999912042537 m³ exactly, IfcOpenShell's volume
  (`tests/bounded_half_space_prism_axis.rs`). An axis within the angular
  tolerance of the plane and a degenerate placement are refused by name in
  both. Under a sheared placement, whose `z` leans off the boundary's
  plane, a boundary with arcs sweeps elliptical cylinders, which the exact
  general boolean may refuse to sew, by name.

### Fixed

- The mesh compiler refuses a bounded half-space with no subject to size
  it by (#325) -- a root, a union or exclusive-or operand, a collection
  member -- as `GeomError::UnsupportedInput { input: "bounded half-space
  without a subject to size it by: ..." }`, as the exact compiler already
  did. It used to mesh a slab twice its boundary's extent deep, an
  arbitrary stand-in for a solid unbounded on its kept side: silently
  wrong output, now refused by name, as #295's refusal was.
- A curved wall less a niche flush with its inner face, or one unit in
  the last place inside it (#324), is certified: the general boolean's
  refusal ("exact boolean whose kept faces do not sew into a solid") left
  the deviation unbounded. A quarter ring of radii `4.8` to `5` less a
  niche of `10` degrees reports `0.99973 mm` at a `1 mm` request, as the
  niche placed well inside does, with the coincidence reported (at most
  `4e-15`), and the exact result measures to the annular sectors' volume.
- A bounded half-space's slab is sized by the subject it meets (#325),
  along either axis: the tool of a difference or an intersection, read
  through any instances above it (their placements composed, the subject
  brought into the tool's frame), reaches past the subject's farthest
  point on the kept side by a tenth of its span. It was a slab twice the
  boundary's extent deep, so a small boundary over a tall subject (a
  0.5 m square over a 20 m column) cut it too little, or kept too little,
  with no error. An unbounded half-space's tool is now read through
  instances too. The IFC2X3 gable wall compiles to 49.999912042537 m³ in
  the mesh compiler as well, certified against the exact result
  (`tests/bounded_half_space_subject_depth.rs`,
  `tests/bounded_half_space_prism_axis.rs`).
- A bounded half-space's placement is read whole (#322), in both
  compilers and along either axis. Along the plane normal the mesh
  compiler normalised the placement's axes and rebuilt `y` from the
  normal, so a scaled frame cut its boundary at unit scale, a sheared one
  unsheared and a left-handed (mirrored) one its mirror image, with no
  error; the exact compiler did the same. Now the boundary keeps the
  frame's scale, shear and handedness (`BoundaryPrism::along_plane_normal`),
  and only a degenerate frame (parallel or zero axes) is refused by name. A
  right-handed unit frame, even one whose `z` points against the normal,
  reads as before. In the exact compiler a profile boundary under a scaling
  or mirroring frame is a derived profile, its arcs exact under a
  similarity and refused by name as ellipses otherwise
  (`tests/bounded_half_space_whole_frame.rs`).

## [0.3.26] - 2026-10-14

### Added

- `ReferenceMeshCompiler` implements `PolylineCompiler` (#311): a `Curve3`,
  a `Curve2` (lifted to `z = 0`), an `OpenProfile` and an `Instance` of
  any of them, or an `InstanceAtStation` on a line basis, compile to a 3D
  polyline. Each smooth piece of the curve (cut where it may not be `C^1`)
  is bisected until every span's certified chord bound, the exact sagitta
  of a circular arc or `h^2 / 8 sup |c''|` from certified derivative
  bounds, fits the chord budget; the largest is the reported bound, so a
  dense sampling of the exact curve never lies farther from the polyline.
  A placement compiles its source to the budget shrunk by its stretch and
  grows the bound by it, as an instance's mesh deviation does. Refused by
  name: unbounded lines, families whose flattening is not certified
  (intrinsic, implicit, banked), curve relations, collections, and curves
  at numerically resolved stations. `compile_mesh` still refuses curve
  nodes with `CurveEvaluation`.
- Surfaces trimmed by a parameter rectangle
  (`SurfaceRelation::RectangularTrimmed` over a plane, cylinder, elliptical
  cylinder, cone, sphere, torus or B-spline surface) compile through
  `compile_mesh` as sheets reported `MeshClosure::Surface` (#311),
  facing the trimmed surface's normal (turned round when exactly one sense
  runs against the basis), wrapping past the seam of a periodic
  parameter. A uniform grid of exact surface
  points, each cell within `1/8 ((A + B) h_u^2 + (C + B) h_v^2)` of its
  triangles from the surface's certified interpolation bounds over it,
  sized to the chord budget; `compile_mesh_with_deviation` reports it under
  `DeviationPath::TrimmedSurface` (new), the surface family as the detail,
  and a cell a B-spline crease crosses as unbounded by name. Refused by
  name: a trim of a surface relation, an empty range, one longer than a
  period, one against its sense on a parameter that does not wrap. An
  atomic `Surface` node is unbounded and still refused.
- A B-rep of faces that belong to no shell or solid compiles as one
  surface model (#311, `MeshClosure::Surface`), each face as authored; a
  B-rep with no face at all is still refused.
- `DeviationPath::Placement`, `deviation::PLACEMENT_ROUNDING`,
  `deviation::PLACEMENT_EPSILONS` and
  `deviation::BUDGET_BELOW_PLACEMENT_ROUNDING` (#295): the rounding of
  placing an instance's vertices, named in the report, and the input
  family a budget below it is refused with.
- Curved B-rep faces whose edges carry only 3D curves compile (#310,
  ADR 0086); they were refused with `Unsupported { Tessellation }`. As
  IFC writes them (`IfcEdgeCurve` without an `IfcPcurve`), the face's
  parameter boundary comes from inverting the edge's shared 3D samples
  onto its surface: in closed form on planes, cylinders, elliptical
  cylinders, cones, spheres and tori, and by `axiolid-nurbs`'s certified
  inversion on B-spline surfaces. Shared edges keep one set of vertices,
  periodic parameters unwrap along the ring, and the deviation report adds
  each span's chord bound, the surface image of its parameter chord and
  the lens between them. Refused by name: a sample at or within tolerance
  of a cone apex or sphere pole, an edge that turns a quarter period
  between samples, a sample off the surface or without unique B-spline
  parameters, and an edge curve whose domain does not run between its
  vertices. Edges with pcurves keep their path. As on the pcurve path, a
  face's report adds its triangle bound and its trim terms, so the report
  may exceed the request; check `meets_requested`. The crate now depends
  on `axiolid-nurbs`.
- Planar B-rep faces bounded by curved edges without pcurves compile
  (#310): a face on a declared plane with an edge that follows a curve
  (an IFC cap bounded by a circle or an ellipse) is meshed as a curved
  face on its plane, its boundary the edges' shared samples inverted onto
  the plane with a residual check, so a cap and the wall across its rim
  share the rim's vertices by index. Its report is the edges' chord
  bounds plus each sample's distance from the plane, where it was chorded
  vertex to vertex and unbounded (or refused, for a rim of one vertex).
  A closed cylinder written as an IFC advanced B-rep (a seamed wall and
  two capped rims, no pcurve anywhere) now compiles as a watertight
  `MeshClosure::Solid`.

### Changed

- An all-planar boolean's measured deviation is reported near rounding,
  not near the request (#314). The search over the exact result stopped
  once its worst cell was within the budget, and a cell across a trim
  edge was bounded whole, overhang past the edge included, so the bound
  only shrank with the cell's size: the wall `3.65 x 0.25 x 3.67` less two
  doors reported `9.96e-4` at a `1e-3` request for a mesh whose certified
  volume is exact to `1e-14`. On a plane, a boundary cell is now bounded
  over its part within the slack of the face (the cell clipped by the
  mitred offset of the one edge or corner it meets, as convex pieces), the
  slack is the chord bound the trim flattening actually reached (rounding,
  for straight trims), and when every face of the result is a plane the
  search runs to within 10% of the sampled maximum or to 1024 ulps of the
  mesh's scale, with no budget to stop at. That wall now reports
  `1.18e-12` (sampled `3.9e-14`), and its report costs no more than
  before (`benches/boolean_deviation.rs`, mesh and report: 378 ms before,
  358 ms after). Curved patches are bounded and searched as before; a
  curved boolean's planar faces are clipped too, which only tightens
  their cells (the wall with a round window: 488 ms before, 392 ms
  after). The budget still settles an all-planar search once a real
  deviation is shown, a sampled lower bound or a flattened warped
  operand's slab width (#266) above 1000 times the rounding, so a mesh
  that is off its exact result costs no more than before (a wall with a
  moved mesh corner: 0.39 s before, 0.10 s after; the #266 tests at or
  under their times), and one at rounding is never stopped by the budget.

### Fixed

- Deviation bounds of instanced bodies include the rounding of applying
  the `f64` transform (#295, ADR 0080 amendment). An instance moved its
  source's vertices by a few ulps of their coordinates, about `1e-9` at
  `6e6`, and the bound grew only by the relative stretch, so a mesh
  placed far from the origin could lie further from the exact surface
  than its `Proven` or `Certified` bound. Every bound of an `Instance` or
  `InstanceAtStation` now adds `4 f64::EPSILON M`, `M` the largest
  magnitude a placed coordinate sums (derived in
  `deviation::placement_rounding`; an identity or a mirror adds nothing),
  and names it under `DeviationPath::Placement`. The source is meshed
  with room for it (the floor at the translation's scale plus a `2^-20`
  share of the budget, and once more with room for what its mesh showed
  where that was not enough), so a request above the rounding is still
  met; one at or below it is refused with
  `BUDGET_BELOW_PLACEMENT_ROUNDING`. A torus at `(6e6, 6e6, 100)` with
  a `1e-9` budget is refused; with `2e-8` it reports within the budget,
  about a quarter of it the rounding, and dense samples of the exact
  torus against the `f64` mesh stay within the bound. Instanced bounds
  are now up to a `2^-20` share below the budget rather than at it.
  `compile_polyline` through an `Instance` or `InstanceAtStation` follows
  the same rule (term, room, refusal): a polyline placed at `6e6` reports
  `4 eps (6e6 + 4)` where it reported `0`.

## [0.3.25] - 2026-10-14

### Added

- A test of the deck of openbimrs/ifc#443 (#307): rectangles at stations
  0 and 5 along an offset by distances beside an ellipse, windowed by
  `1e-5`, compile to the window-free deck bitwise (about 10 by Pappus),
  and stations 30 along and within the window of the joint after the
  varying piece resolve, through `axiolid-evaluate`'s certified lengths
  of varying offsets.

### Fixed

- A boolean cut in its host's own frame and placed far from the origin
  no longer keeps a skin its placement folds (#312, ADR 0080 amendment).
  The snap closed residues only up to `16 f64::EPSILON` of the operands'
  own coordinates (about `1.3e-14` for a 3.67 m wall), so doors `2e-14` to
  `1e-10` short of a wall's face left a skin that thin, and once an
  `Instance` placed the wall 5600 km out its faces crossed and
  `enclosed_volume` refused the mesh as self-intersecting. The reach now
  covers the coordinates the result is placed at: `Instance` and
  `InstanceAtStation` carry the placed coordinate scale down to their
  source with the tolerance and the chord budget, and the snap reaches
  `16 f64::EPSILON` of it (about `2e-8` there), still capped at the
  tolerance and still landing only exactly; a micrometre skin stays. The
  compile cache keys on that scale, rounded up to three significant bits,
  so a source placed near and far compiles once per scale. The move is
  reported under `deviation::SNAPPED_OPERANDS` as before.

## [0.3.24] - 2026-10-13

### Added

- A boolean with a warped operand reports a certified bound that covers
  the warp (#266, ADR 0080 amendment). `compile_mesh_with_deviation`
  measures a boolean whose operand is an authored polygon or triangle
  mesh, or a B-rep of planes and warped faces without a surface, against
  the exact boolean of its operands flattened to their triangles (each
  within its slab width of every reading of its warped faces, #261), by
  any operator, and reports `DeviationPath::Boolean` under "measured
  against the exact boolean of operands flattened within their slab
  width, plus it" with the measured distance plus the largest slab width;
  the search settles within the budget less that width, so
  `meets_requested` holds exactly when the widths and the measurement fit
  the budget. Each warped operand's own contribution ("non-planar authored
  face", "non-planar face without a surface") travels with the boolean,
  as a snap does. An unwarped mesh operand is measured against the exact
  boolean of the operands as given. Where the exact boolean cannot take
  the flattened operand (a mesh that does not close, a B-rep with a curved
  face, a tool that is itself a boolean, a configuration the general
  boolean refuses) the boolean stays unbounded by that refusal's name.
  These booleans were unbounded before ("exact boolean operand that is
  not an extrusion"); `ReferenceExactCompiler` itself still refuses mesh
  operands by name.
- Certified deviation for runs of sections at stations (#247, ADR 0082
  amendment): `StationedSpine`, `SectionsAtStations`, `SectionedSurface`
  and `OpenSectionsAtStations` report `DeviationBound::Certified` instead
  of `Unbounded` wherever the frame law along the basis has certified
  derivative bounds (lines, polylines, circles, elevated and banked curves
  with line or circle plans and closed-form profiles; section and plan
  frames; placed and reversed composite pieces). Each mesh cell is bounded
  by its vertex paths' chord bound `h^2 / 8 sup |A''|`, breakpoints at the
  seams inside it, the wall quad's `loft::quad_deviation` and the
  arc-length inverse's slack; the stations are refined until the bound
  fits the budget. A constant section on straight legs is bounded through
  its mitres. Unbounded by name: a numerically framed basis, a cell beside
  a mitre on a curved piece or with a changing section, and different
  curved profiles.
- `ReferenceExactCompiler` compiles a `StationedSpine` or
  `SectionsAtStations` exactly where it has a closed form (#247): a
  constant section along a line or a straight polyline (an extrusion,
  oblique under a tilted orientation), along a horizontal circle (a
  revolution), and a linear taper of straight-edged sections along a line
  (a planar polyhedron); every other run is refused by name.

### Changed

- The stations of such a run are refined until the certified bound fits
  as well as the sampling test, so a curved run may mesh finer (#247). The
  exact compiler now reads a stationed spine's stations before refusing
  it, so a station beyond the basis is refused as the mesh compiler
  refuses it.

### Fixed

- A trim of a B-spline by points compiles (#306, ADR 0082 amendment): a
  graph trim's point selector on a 2D or 3D B-spline, which the closed-form
  inversion refused, is resolved by the inversion a curve path's point
  bound takes (#304, `StationCurve::parameter_at_bound`): the same
  point-bound tolerance, sampling, Newton refinement and merging of places,
  for station bases, sweep directrices and their pieces alike. The trim
  therefore flattens bitwise to the piece bounded by `PathBound::Point` at
  those points, with and against its sense. A point off the B-spline, or
  one it passes through twice, is refused naming `PATH_POINT_OFF_CURVE` or
  `PATH_POINT_AMBIGUOUS` unless the trim falls back to a parameter
  selector beside it.
- **A keyhole face's seam is never a triangle edge of a shell (#283, ADR
  0083 amendment).** Planar B-rep faces and authored polygon faces are
  triangulated by `planar::clip_shell_face` over construct's
  `triangulate_shell_face`: where the clipper made the seam of a keyhole
  ring (#270) a triangle edge, it is flipped away or split off at a
  Steiner point inside the face. Faces that run along the same segment
  (a rim's two end faces at its cut) then pair along it alone instead of
  meeting four triangle uses of it, so a declared B-rep solid reads as
  `Solid` rather than `OpenSolid` and authored polygons as a solid rather
  than a surface. A Steiner point is placed in space by the same chain of
  midpoints of the face's corners, so it lies exactly in a face in an
  axis plane; elsewhere within rounding, reported as the certified
  deviation `"point added inside a keyhole face, off an axis plane"`
  (path `BRepFace` or `AuthoredMesh`), bounded by the slab width of the
  face's corners and Steiner points about its fit plane. Like a warp's
  slab width (#266), it is carried by name through booleans, counts
  towards the width an operand is flattened by when a boolean is measured
  against its flattened operands, and a B-rep with Steiner points still
  counts as a polyhedron there. Each triangle at
  a Steiner point is re-checked, exactly, in the face's projection after
  placing it; the noise-band split is kept only where it puts no edge
  back on a seam. Curve-bounded planes keep the surface-patch path.
  Where no other face shares the seam, as in every valid two-manifold
  shell, the seam as a triangle edge was only a diagonal and those shells
  were already closed; they keep their closure and volume. Tests
  (`tests/keyhole_shell.rs`): a box whose top face is a keyhole into a
  pyramid pocket, wide and as the corpus's thin rim seamed at its corner,
  with and without a fin of two coincident faces hanging from the seam,
  as B-rep and as authored polygons, closed with exact volume and the
  seam used by no triangle of the face; the same tilted out of the axis
  planes reports its Steiner point.
- `pinch::find`, which refuses a boolean result that touches itself,
  welds positions by value (#283), so a corner written with `-0.0` meets
  its `0.0` twin, as #269 fixed in construct.
- **Swept disks along closed polylines and with corners beside an arc
  (#248).** A closed polyline is swept as a loop by
  `axiolid_construct::pipe::swept_disk_along_loop` (its closing segment
  included, a repeated first point dropped), mitred or filleted where it
  closes too; a parameter range on it, and a closed polyline inside a
  composite, are refused by name. Its deviation stays proven, under the
  detail `"closed loop of segments and arcs"`, the closing twist
  included. A corner between a segment or an arc and an arc is mitred
  instead of refused: the rest of the pipe stays proven, and the bend's
  band of torus up to the mitre plane and the planar face between the
  two tubes' sections are certified against the mesh by branch and bound
  (cells trimmed by certain height, distance and azimuth tests),
  reported `Certified` under the new detail
  `deviation::MITRE_BESIDE_AN_ARC`. Measured within the budget at 1 mm
  and 0.1 mm for corners of 20 to 120 degrees before, after and between
  bends, in and out of the bend's plane, solid and hollow.

## [0.3.23] - 2026-10-13

### Added

- Offset runs continue to their basis's ends without a stated length
  (#303, ADR 0082 amendment): a station of an `OffsetsAtStations` at its
  basis's start (`RunStation::at_basis_start`) is read at `0`, one at its
  end (`RunStation::at_basis_end`) at the basis's length by the kernel's
  own measure, the length `station::curve_path` states for the basis as
  `CompositeBasis` measures it, bitwise (a line's parameter domain
  `|d|`), so the run reads exactly as the one stated at that number, swept
  as a directrix and flattened as a basis or a curve path. Resolution
  comes before the #301 snapping, so an end station's window snaps from
  the resolved end; resolved distances that do not increase strictly (a
  stated station at or past the basis's end) are refused by name as
  `InvalidInput`.

## [0.3.22] - 2026-10-12

### Added

- Run stations snap onto seams within their windows (#301, ADR 0082
  amendment): `SectionsAtStations` and `OpenSectionsAtStations` sections
  and the stations of the new `CurveRelation::OffsetsAtStations` (compiled
  as a sweep directrix and as a station basis, like `OffsetByStations`)
  are each snapped by the #294 rule (`station::window`, the oriented
  station's own) before the run is read, and the run stands on the snapped
  distances; a window holding two seams or straddled by one is refused by
  name, and snapped stations that no longer increase strictly are refused
  as `InvalidInput`. An interior station snapped onto a joint where the
  tangent turns is the mitre's knot, its section the mitre section whatever
  side it names; the run's first and last stations keep their outgoing and
  incoming readings; an interior station on a seam whose tangents agree (a
  roll jump) is placed in the frame of the side it names. Window `0` and
  `Outgoing`, the defaults, are today's reading.

### Changed

- `station::curve_path` documents that its pieces stay stated, each with
  the length the kernel measures, and that a caller without the graph who
  leaves the same pieces' ends open (#298) reads the same path (checked
  bitwise for an offset of a B-spline). Its output is unchanged.

## [0.3.21] - 2026-10-10

### Fixed

- An instance of a body meshed to exactly its budget (a torus, a
  proven or certified pipe, a curve-bounded plane) no longer reports one
  ulp over the requested budget, which made `meets_requested` false (#258).
  The source was meshed to the budget divided by the transform's stretch
  bound, and that quotient multiplied back rounds above the budget at some
  factors (a scale of 0.33 or 1.19 at `1e-4`). It is now shrunk to the
  largest value whose rounded product with the stretch fits, as #255
  shrinks a curve-bounded plane's, so rigid, scaled and nested instances
  report at most the request. The stretch bound itself is unchanged: a
  rigid transform keeps its `1 + 96 eps` margin, since an `f64` rotation
  is orthonormal only to rounding, and scaled or sheared instances still
  grow the bound by their full stretch.

## [0.3.20] - 2026-10-10

### Added

- An oriented station's seam-snapping window (#294, ADR 0082
  amendment): `station::resolve` and `station::placement`, and so every
  `InstanceAtStation` compiled or used as a station basis, read a station
  within its window of exactly one seam of its basis on that seam, from
  its `SeamSide` (its point the seam's), through
  `axiolid_reference::station`'s snapping: exact seam positions where
  they are exact, certified intervals where a joint follows an offset, an
  ellipse or a B-spline piece. A window holding two seams, a seam
  straddling its edge and a seam whose distance cannot be certified are
  refused by name. A window of `0`, every existing station's, reads as
  before.

## [0.3.19] - 2026-10-10

### Changed

- A difference whose tool is an oblique exact extrusion with arcs or a
  circle (a slab less an oblique round shaft or rounded opening) compiles
  exactly, and its mesh is certified against that result (#287). It was
  refused as "exact boolean over a curve or surface it cannot evaluate",
  and the mesh's report unbounded. So does an elliptical column crossed
  by a round bore, refused before for want of inverting a point on the
  column.

### Added

- `station::curve_path` (#290, ADR 0082 amendment): a graph curve a
  distance runs along, flattened into the neutral `axiolid_curve::CurvePath`
  a station on it is measured along, for a consumer to read through the
  curve-evaluation contract's `path_*` queries; an atomic curve is one
  whole piece, any relation a station refuses is refused by name. A
  station on the relation and the path read through the contract agree
  bitwise.
- Offset curves as station bases (#289, ADR 0082 amendment):
  `station::resolve`, `placement`, `seams`, `curve_path` and every run of
  stations (spines, sectioned surfaces, offsets by stations) accept a
  constant `CurveRelation::Offset` (2D without, 3D with a reference
  direction) and an `OffsetByStations` as basis, nested in composites and
  placements, measured in the offset's own length. A placement on an
  offset of a line is exact; on any other offset it is reported unbounded
  and refused by the exact compiler, as on any curved basis. A trim of an
  offset relation, an offset of an offset, a planar offset of a 3D curve
  and an offset across a corner of its basis are refused by name.

## [0.3.18] - 2026-10-09

### Changed

- The mesh boolean's operand snap (#276) closes only rounding residues
  again: a coordinate moves at most `16 f64::EPSILON` of the operands'
  largest coordinate magnitude (about `1.3e-14` for a 4 m wall, about
  `2e-8` at georeferenced coordinates), capped by the linear tolerance,
  instead of the whole tolerance (#291). Skins and slivers above that
  are kept as authored: a 0.1-1 mm skin under a 1 mm tolerance stays in
  the mesh, as it did before 0.3.16. On one model the wider snap took
  seven hosts' whole bodies, and walls' skins at near-flush slab
  openings. A `1e-12`-`1e-9` skin computed near the origin is now kept
  too; placed at georeferenced coordinates it may be refused as
  self-intersecting, as before 0.3.16.
- The snap lands exactly or not at all: a coordinate is set onto a face
  of the other operand only where the face's three corners share it
  exactly (an axis-aligned plane), and every vertex with that coordinate
  value moves with it, so an operand's own axis-aligned faces stay
  planar (#291). Faces axis-aligned only within rounding are cut as
  given.

### Fixed

- A slab extruded downward from its top, cut through by 22 openings
  flush with both faces, is meshed again with its closed-form volume, in
  its frame and placed at georeferenced coordinates (#291). Since 0.3.16
  the snap moved openings' vertices onto planes within rounding of the
  slab's faces (a normal normalised to `0.9999999999999999`, a frame
  turned by a rounded half turn, a profile edge's end evaluated as
  `a + (b - a)`), some landing above a face and some below, and the
  difference was refused as a void tangent to its host's face, or its
  volume as self-intersecting.
- A snap never turns a working boolean into a refusal (#291): where the
  snapped operands' mesh boolean is refused or its result touches
  itself, the boolean is cut from the operands as given, and that result
  is returned with no snap reported; when both are refused, the refusal
  of the operands as given is returned.

## [0.3.17] - 2026-10-09

### Changed

- A bounded half-space whose profile boundary keeps the side opposite the
  plane normal reflects the profile's prism in its `x` axis with its
  placement, instead of mirroring the profile as a derived profile first
  (#288, ADR 0084). The general boolean now cuts by a reflected cylinder
  wall as by one built directly, so the #277 workaround is gone; the
  clipped volumes are unchanged.

## [0.3.16] - 2026-10-09

### Added

- Bounded half-spaces whose boundary is a profile of lines and circular
  arcs (#277, ADR 0084). `ReferenceExactCompiler` clips by the exact
  extrusion of the profile along the plane normal, each arc a right
  circular cylinder wall, so a wall clipped by the consumer's boundary
  (six segments, two arcs over a circle of radius 1.2) has its
  closed-form volume; for the side opposite the normal the profile is
  mirrored as a derived profile, as the polyline is.
  `ReferenceMeshCompiler` flattens the profile under the chord budget,
  and the clipped solid's deviation is certified against the exact
  result (#235), within the budget under dense sampling. Both compilers
  check the profile first and refuse, as `InvalidInput` naming the
  fault, a contour that does not close (the flattener alone bridged the
  gap), an arc of no radius, a segment of no length, and edges that
  cross or touch other than neighbours at their joint. Polyline
  boundaries are unchanged.

- Stations along curve relations (#285, ADR 0082 amendment):
  `station::resolve`, `station::placement` and every run of stations
  (offset curves, sectioned spines and surfaces) take a composite, a
  trim, a surface curve whose 3D curve governs and a curve placed at a
  station as their basis, nested and placed in any combination, 2D or
  3D: the relation is flattened into spans of atomic curves (as a
  composite directrix reads it) and measured as one
  `axiolid_reference::station::CompositeBasis`. A station on a joint
  reads the piece its `SeamSide` names; a run across a joint whose
  tangents differ is mitred there. A placement on a composite is exact
  only where every piece up to the one read is an exactly placed line.
  Pieces measured differently, a gap, and an undeclared reversed piece
  are refused by name.
- `station::seams` reads every relation a station can be measured along
  -- 2D relations, nested composites, trims of relations, placed
  segments, elevated pieces -- at the running sum of its pieces' lengths,
  with each piece's own seams inside it; a joint after an ellipse or a
  B-spline piece is refused as inexact by name.
- `deviation::SNAPPED_OPERANDS` (#276): the detail of the
  `DeviationPath::Boolean` contribution that reports operands snapped
  together within the tolerance (see Fixed), its
  `Certified` bound the largest distance any operand vertex moved. It is
  carried through instances (scaled) and enclosing booleans, also where
  the enclosing boolean is measured against its exact result.

### Changed

- Oblique extrusions with arcs compile to the right exact solid (#280,
  through `axiolid-construct`): a leaning circle or arc wall is an
  oblique circular cylinder, an `EllipticalCylinder` along the
  direction, where `ReferenceExactCompiler` returned upright cylinder
  walls a shear away from the mesh (and refused an oblique circle). The
  general exact boolean does not yet cut such a wall and refuses by name,
  so a boolean with an oblique round opening stays
  `DeviationBound::Unbounded` under that name, never certified against a
  wrong solid (`tests/boolean_deviation.rs`). A face on such a surface
  is meshed within its reported bound (`tests/deviation_report.rs`).

- **Behaviour change:** `ReferenceMeshCompiler` refuses an extrusion
  whose direction lies within tolerance of its profile plane, as
  `"extrusion direction in the profile plane"` (#281, through
  `axiolid-construct`'s `extrude_profile`), where it returned a sliver or
  flat mesh; the exact compiler already refused it by that name.

- A station along a curve placed in a frame that tilts `+Z` (#264) is no
  longer refused when the source is measured by arc length: its point and
  tangent are carried and its frame is the placed curve's own
  reference-up frame against `+Z`. An elevated or banked source so placed
  is still refused by name.
- The refusal of an unsupported station basis now names what is
  supported ("... a curve relation other than a composite, a trim, ...").

### Fixed

- A planar face no longer drops a corner lying within the noise band of
  a line through its neighbours (#278, ADR 0083 amendment). The sliver
  split after the certified clipper re-tested the band for the corners of
  the slivers it dropped; the band is not transitive, so a cap corner
  0.4 um off `a-b`, with `a` 1 um off `p1-b`, ended up in no triangle of
  the cap while the side faces kept it, and a closed faceted prism meshed
  `OpenSolid`. The edge a dropped sliver leaves behind now takes exactly
  that sliver's corners, chained through slivers dropped next to it, and a
  split that does not bound the clipper's cover along the same edges is
  discarded for the cover. Every ring corner of a planar B-rep or
  authored polygon face is a triangle corner again.

- A difference whose tool stops a rounding error short of its host's face,
  or reaches that far past it, no longer leaves a skin or sliver that thin
  (#276). Kept as two faces `4.5e-15` apart, such a skin crossed itself
  once the mesh was placed at georeferenced coordinates, and the volume
  kernel refused it as self-intersecting. `ReferenceMeshCompiler` now
  moves the tool's vertices within the linear tolerance of the subject's
  faces onto them, then the subject's onto the moved tool's, before the
  mesh boolean: by the smallest move onto every plane in reach, at most
  the tolerance, exactly onto axis-aligned planes, never folding a
  triangle, and not at all at a zero tolerance. The result is the boolean
  of operands perturbed within the tolerance (ADR 0080). A skin thicker
  than the tolerance is kept.

## [0.3.15] - 2026-10-09

### Added

- Nodes placed at stations (#264, ADR 0082 amendment):
  `station::placement` resolves a `GeometryNode::InstanceAtStation` to a
  `ResolvedPlacement { transform, station, exact }` -- its oriented
  station resolved as `station::resolve` does, seam side included, and
  the rigid motion taking the source's local `x`, `y`, `z` onto the
  oriented tangent, left lateral and up. `ReferenceMeshCompiler` meshes a
  placed solid or surface like an instance; on a basis other than a line
  the placement is reported `DeviationBound::Unbounded` under the new
  `DeviationPath::StationPlacement` (appended last).
  `ReferenceExactCompiler` places a source exactly on a line basis and
  refuses any other by name. A placed curve sweeps as a directrix (a 2D
  source sampled in its own `z = 0`, then moved), sampled rather than as
  exact pieces; an exact swept disk along it and a 2D relation as its
  source are refused by name.
- Stations along a placed curve (#264): a `CurveStation`, an
  `OrientedCurveStation` and every run of stations may take a curve
  placed at a station (an atomic curve, or a placed one, as source) as
  their basis: the source's station carried by the placement, its seams
  unchanged (`station::seams` too). A placement whose frame tilts `+Z` is
  refused by name: there the carried frame is not the placed curve's own
  reference-up frame, and an elevated source's plan distance is not the
  placed curve's.

- `station::seams` (#263, ADR 0082 amendment): where a graph curve's
  seams are, from its stored data -- an atomic curve's (refusing a
  B-spline's corner knot, which only a quadrature locates), and a 3D
  composite or trim of lines, polylines and circles at the running sum of
  its pieces' lengths; any other relation and a 2D relation are refused
  by name.

### Changed

- Stations on seams (#263): `station::resolve` reads an
  `OrientedCurveStation` on a seam of its basis from the piece its `seam`
  names (a plain `CurveStation` the outgoing one). Offset curves by
  stations, station-placed spines and sectioned surfaces read the outgoing
  piece at their first station and the incoming one at their last, and
  where they cross a seam whose tangents differ -- between two stations or
  at one -- place a section in its mitre plane (the bisector of the two
  tangents), sampling each side as its piece alone; a near reversal and an
  authored section the mitre would cut are refused by name, and a seam
  whose tangents agree is sampled as before. Their deviation is still
  reported unbounded by name.

### Fixed

- **Booleans with an operand extruded against its profile normal are
  exact and certified (#275).** `ReferenceExactCompiler` refused an
  extrusion whose direction points down the profile normal (an opening
  cut down from a slab's top, `ExtrudedDirection (0, 0, -1)`) as
  `"non-forward planar extrusion"`, so `compile_mesh_with_deviation` left
  every boolean with such an operand unbounded. It now compiles them
  through `axiolid-construct`'s mirrored build: the slab of the issue
  certifies the same bound whether its opening is cut up or down, and a
  round extrusion along `-z` clipped by a half-space is exact with its
  closed-form volume. A direction within tolerance of the profile plane
  is still refused, as `"extrusion direction in the profile plane"`.
- A ring corner inside a shared edge no longer opens a solid that is
  still reported `Solid` (#265). Since #260 a planar face's certified
  clipper inserts a corner lying inside one of the face's own ring edges
  (a pocket rim touching the face's outer edge at an interior point, a
  hole touching another hole's edge) into that edge, but the neighbouring
  face sharing the edge kept it whole: a T-junction, with boundary edges,
  in a mesh reported as a solid. B-rep and authored polygon faces now
  collect those corners first, with the clipper's own exact tests
  (`axiolid_construct::profile::ring_touches`), and every face using such
  an edge takes them too, a triangle face included, so the shell is welded
  through them: closed, two-manifold and of the exact volume. No position
  is moved or added.
- A mesh labelled a solid is checked to close (#265). A declared B-rep
  solid, an operation's solid and a boolean result are reported
  `MeshClosure::OpenSolid` (new, in `axiolid-mesh-compile-contract`)
  unless every edge is shared by exactly two triangles running it in
  opposite directions; `solid_mesh` refuses it by name, a collection
  containing it keeps the name, and a boolean refuses it as an operand.
  An empty boolean result still bounds the empty solid, and a B-rep
  declared a solid whose shell is itself open (a lone face) is no longer
  reported one. Faces the weld cannot reach (a curved B-rep face samples
  its own edges) are caught here rather than claimed as a solid.
- **Keyhole faces compile (#270).** An authored polygon face or a
  faceted B-rep face whose one ring joins its hole by a seam run both
  ways (as `IfcPolygonalFaceSet` exporters write a rim or basin outline)
  was refused as "its rings do not bound a region: profile outer ring
  overlaps itself"; a downstream triage found 216 such faces leaving 41
  sanitary terminals unmeasured. Faces triangulate under
  `PinchPolicy::Accept`, which now accepts seams (`axiolid-construct`'s
  Unreleased notes). Tests: the issue's keyhole, a seam from inside an
  outer edge and a thin rim, in every axis and diagonal plane, facing
  either way, from every start corner, authored and as faceted B-rep
  faces, with the exact area; the seam's corners named once and twice; a
  seam the ring crosses refused by name.
- **Planar faces that project with a `-0.0` corner compile (#269).** A
  faceted B-rep face is projected from its first corner onto in-plane
  axes; in a plane at 45 degrees between two axes a corner level with the
  origin lands at `-0.0`, and `axiolid-construct`'s clipper read the
  ring's orientation at that twin of its lowest corner and refused the
  face with "found no ear". The clipper now orders coordinates by value
  (`axiolid-construct`'s Unreleased notes); a downstream triage traced 35
  refused rectangular faces in two models to it. Tests: the issue's
  rectangle with a straight corner, one with straight corners on two
  sides and the same shape as a hole, in every axis and diagonal plane,
  facing either way, from every start corner, authored and as faceted
  B-rep faces, each with its exact area.

## [0.3.14] - 2026-10-04

### Added

- Sweeps along elevated and banked directrices (#252): a `Curve3::Elevated`
  (what a gradient curve lowers to) or `Curve3::Banked` directrix, alone,
  trimmed or read through a curve-3D surface curve, is sampled by plan
  distance (its parameter, ADR 0082; a sweep range is a span of plan
  distance, and a line plan, which has no end, needs one) against its
  certified 3D chord bound, and swept as one smooth curve -- end tangents
  reported, refined until the walls fit -- unless its grade jumps at a
  profile or pivot seam inside the span (by more than 1e-9 rad). Swept
  disks, fixed-reference and surface-curve sweeps all take it. A disk's
  tube is certified against the exact tube (`DeviationBound::Certified`,
  detail "elevated curve" / "banked curve"); a grade break is unbounded
  by name ("elevated directrix with a grade break"); a straight plan
  under a constant grade is a segment, proven, and an exact swept disk
  (`exact_directrix`) along it. A banked curve's disk follows its rotation
  point; its rolled section frames remain those of station-placed
  sections. Previously every such directrix was refused as
  `Unsupported { operation: CurveEvaluation }`.

### Changed

- A warped authored polygon face (#254) now reports the width of the slab
  its corners span about its fit plane, largest minus smallest signed
  distance over every corner, holes included, plus rounding (#261),
  instead of the largest corner distance from that plane. A warped face
  has no single true surface; either diagonal triangulation, the face
  flattened onto its fit plane and a bilinear patch all lie in that slab,
  so each is within its width of the mesh wherever it lies over the face.
  The largest corner distance understated how far two such readings can
  be apart. The bound grows by up to twice: a saddle with corners at
  `+-h` reports `2h` (was `h`); a square with one corner lifted by `h`
  reports `h/2`, the gap between its two triangulations at the centre
  (was `h/4`). Still `DeviationBound::Certified` under "non-planar
  authored face", never `Proven`; faces within the linear tolerance of
  their plane are unchanged.
- A disk swept along a smooth curve (ellipse, B-spline, and now elevated
  and banked curves) is certified with a search suited to a long tube's
  long, thin quads (#252): quads twisted by up to a twentieth of the
  budget are covered as flat regions (the thickness is added to the
  bound), each cell is cut the way that lowers its halves more (within an
  aspect ratio of 256), and the search settles once within the budget.
  A 60 m tube that exhausted the work cap at 4.5 times its measured
  deviation now certifies at 1.1-1.6 times it.
- A disk swept along a smooth curve whose certified bound lands over the
  chord budget is rebuilt finer and certified again (#252): the
  construction's chord shrinks by the overshoot (with a 0.9 margin), at
  most three times, keeping a rebuild only when it lowers the bound. The
  stations are placed on a second-order estimate, so bounds landed 4-8%
  over and `DeviationReport::meets_requested()` read false; every elevated,
  banked and gradient-curve tube at 1 mm and 0.1 mm now meets it, at
  6-54% more triangles where a rebuild was needed (none where the first
  mesh was within). A bound the rebuilds cannot bring within the budget
  is still reported as it is.

### Fixed

- A B-rep face that declares no surface and whose corners are not
  coplanar reported `Proven(0)` without being measured (#257), so a
  faceted box with one corner lifted 5 cm read as exact. Such a face is
  now measured as a warped authored polygon face is (#261): beyond the
  linear tolerance of its fit plane it reports the width of the slab its
  corners (holes included) span about that plane,
  `DeviationBound::Certified` under the detail "non-planar face without a
  surface", and `DeviationReport::meets_requested()` follows from it. It
  is reported rather than refused: these faces come from faceted exports,
  and the exact compiler refuses B-rep nodes altogether. Faces within the
  tolerance, and faces with a declared plane (bounded against that plane
  as before), are unchanged.
- **Planar faces are triangulated by the certified ear clipper (#260).**
  Authored polygon faces, curve-bounded planes, planar B-rep faces and
  curved faces' parameter domains used earcut, the triangulator that left
  #253's T-junction in profile caps (a triangle edge along a band of holes
  past their inner corners), and the planar B-rep path checked its output
  not at all. All of them now go through `axiolid-construct`'s clipper
  (`profile::triangulate_with`, ADR 0083 amendment), whose certificate
  proves the triangles tile the projected face exactly once with every
  ring edge a triangle edge; it replaces the authored path's area
  cross-check and backs the `Proven(0)` and slab bounds of planar B-rep
  faces, which assume that cover. Faces are surface patches, so rings
  touching at a single point (#262: a hole touching the outer ring or
  another hole, an outer ring pinched at a vertex) triangulate under
  `PinchPolicy::Accept`; a pinch inside one face of a closed solid leaves
  every shell edge shared by two faces. A corner repeating its predecessor
  exactly is still dropped; every other corner is a triangle corner, so
  curved faces no longer put skipped trim samples back. Rings that bound no
  region are refused by name where earcut returned a partial cover:
  `PolygonRefusal::AreaMismatch` is now `PolygonRefusal::Rings`, carrying
  the clipper's reason (crossing, overlapping, a hole outside). The
  noise-band split of planar faces stays, for slivers across corners a
  few nanometres off a straight run. Triangle sets differ from earcut's
  (a different ear order); areas, closure, authored corners and every
  deviation report are unchanged. A test fixture whose four cylinder
  edges each carried the whole closed trim as its pcurve traced its
  rectangle four times over, an overlapping ring earcut triangulated
  silently; it now gives each edge its own side. `earcut` is no longer a
  dependency of this crate or the workspace. Tests
  (`tests/planar_certified.rs`): #253's side-by-side and three-on-a-ray
  holes and 60 seeded random layouts become the top and bottom faces of
  prisms, authored and as faceted B-reps, which compile closed with
  volume area x depth and planar faces reported `Proven(0)`; footprints
  touching at a corner and holes touching the outer ring or each other
  triangulate as single faces, authored and as surface models, with
  their exact area, facing up; a doubled corner inside a ring is dropped;
  the extrusion of a profile with a hole touching the outer ring is
  refused by name. Mutation probes: `scripts/probe_polygon_faces_mutants.py` (26/26
  killed) and `scripts/probe_closed_mesh_mutants.py` (11/11, the split on
  the clipper's output).

## [0.3.13] - 2026-10-03

### Added

- Oriented and tagged stations (#246, ADR 0082 amendment):
  `station::resolve` also resolves an `OrientedCurveStation`, its frame
  turned by the orientation, its point and `section` not. The new
  `SectionsAtStations` spine and `OpenSectionsAtStations` sheet mesh like
  the #241 relations (same deviation paths, the exact compiler refuses the
  spine as a station-placed spine), each section's plane turned by its
  orientation, interpolated between sections in the base frame. Tagged
  closed sections are matched by tag: their profile must be a polygonal
  contour (optionally under a derived transform), each ring rewound
  outer counter-clockwise and holes clockwise, then re-started and
  re-ordered to line up with the first section's rings; a tag count that
  is not the vertex count, a curved or parametric profile, an outer ring
  tagged as a hole and an order that is no rotation are refused by name.

- A curve-bounded plane takes `CurveRelation` boundaries (#255): a
  `Composite` of lines, polylines, arcs and other segments, each read in
  its `same_sense`, and a `Trimmed` basis curve under every
  `TrimSelector` kind (parameter, point, arc length), resolved to points by
  the sweep directrix reader, 2D curves and point selectors lifted to
  `z = 0`. The boundary must close within the linear tolerance; an open
  one, a joint gap past it, an offset, surface-curve, parameter-curve or
  station-offset relation, and a 2D family other than a line, circle,
  ellipse, polyline or B-spline are refused by name. The deviation report
  bounds such a boundary by its leaves (straight exact, certified families
  within the chord budget, others `Unbounded` by name) plus its widest
  joint gap. A joint or closing gap no wider than its ends' own rounding
  (`8` machine epsilons of the magnitudes they are computed from, as
  #250 welds profile joints: `sin(2 pi)` at a full turn, `cos(pi / 2)` at
  an arc's end) is welded and adds nothing, for atomic boundaries too.
  Boundaries are flattened to the budget shrunk by the plane frame's
  stretch bound, so a curve-bounded plane's reported bound stays within
  the budget and `meets_requested` holds.

- Stations (#241, ADR 0082). `station::resolve` turns a `CurveStation`
  node into its point and frame (`x` tangent, `y` up, `z` right). The
  reference mesh compiler meshes `SolidOperation::StationedSpine` as a
  closed loft and `SurfaceRelation::SectionedSurface` as an open sheet
  (`MeshClosure::Surface`), interpolating profiles and offsets linearly
  in distance between stations and refining between them until each
  section point's midpoint and each wall quad stay within the chord
  budget; an `OffsetByStations` curve is sampled as a sweep directrix
  (its parameter is the basis distance). Their deviation is reported
  `Unbounded` by name (`DeviationPath::StationedSpine`,
  `DeviationPath::SectionedSurface`), and `ReferenceExactCompiler`
  refuses a station-placed spine by name. Refused by name: a station on
  an instance or a curve relation, a distance beyond the curve, sections
  whose ring structure, vertex count or tags disagree, and an open
  section that is not a polyline.

### Changed

- A sectioned surface whose section runs its tags in reverse is joined
  reversed instead of refused (#246).
- An authored polygon face off its plane by more than the linear
  tolerance is triangulated instead of refused as not planar (#254). It is
  projected onto its fit plane (the outer ring's centroid and Newell
  normal), ear clipped there and lifted back to its authored corners,
  which are never moved. `compile_mesh_with_deviation` reports it as
  `AuthoredMesh` with the detail `"non-planar authored face"`, always
  `Certified`, never `Proven`: the largest distance of any corner (holes
  included) from that fit plane, over the worst such face. That bounds the
  distance between the mesh and the face flattened onto the plane both
  ways, and is at least the largest corner distance from the plane the
  face was triangulated in. Faces within the tolerance triangulate and
  report exactly as before; rings that cross or enclose no area in the fit
  plane are still refused by face index, and the exact compiler still
  refuses polygon meshes by name.
- A clockwise outer loop of a curve-bounded plane is reversed about its
  first point, so a loop read backwards triangulates exactly as the loop
  read forwards (#255).

### Fixed

- `ReferenceExactCompiler` compiles a round web hole touching the flange
  of an I-beam with root fillets (#249): exactly, with an empty report, at
  `Tolerance::ZERO` with exact axes, and reading the contact under a
  general placement. Its mesh is measured against the exact result
  through `compile_mesh_with_deviation` and reported `Certified` (traced
  pcurves now have certified chord bounds). A hole a fraction of the
  tolerance off touching is refused by name ("... where the contact cannot
  be placed").

- `ReferenceExactCompiler` compiles placed differences whose round hole
  touches a planar face (#243): an I-beam whose web hole touches the
  flange, a wall whose round hole touches its top face, under any rigid
  placement and up to a fraction of the tolerance into or short of the
  face, and a column clipped by a plane a fraction of the tolerance into
  it (the #234 open item). Exactly tangent with exact placements the
  report is empty, at `Tolerance::ZERO` too; otherwise it carries
  `PlaneTouchesCylinder`. Through `compile_mesh_with_deviation` such a
  body's mesh is certified against its exact result instead of left
  unbounded. A curve crossing the contact where it cannot be placed is
  refused by name (`BooleanError::UnsupportedContact`).

## [0.3.12] - 2026-10-03

### Fixed

- **Restored: swept disks along polylines and composites with sharp
  corners compile again, mitred (#245).** From 0.3.9 to 0.3.11 a
  `SweptDisk` whose directrix turned a corner with no fillet radius was
  refused ("give a fillet radius"); that was a regression. Each corner
  between two straight segments is mitred at half angle (both legs cut by
  the bisector plane, as `IfcSweptDiskSolid` defines it), watertight, one
  winding, the volume exactly the ring polygon's area times the
  centreline length, and every point of the exact tube within the chord
  budget (measured: at most 0.50 of it at 1 mm and 0.1 mm for 30, 90 and
  150 degree corners, out of plane, hollow).
  `compile_mesh_with_deviation` reports such pipes `Proven` at the
  budget. A cut through a polyline corner keeps the corner. Still refused
  by name: a mitre reaching past its leg, a reversal, a corner beside an
  arc, a disk radius equal to the fillet or bend radius (a horn torus),
  and a closed polyline, now `UnsupportedInput` (its closing mitre is not
  built). The exact compiler still refuses directrices with corners.

### Added

- `ReferenceExactCompiler::compile_exact_with_report` and
  `compile_exact_batch_with_reports` carry each body's rounding floor
  (`BooleanReport::rounding_floor`, #244): the largest floor of any
  general boolean or clip beneath the body, kept unchanged through rigid
  instances, and present on exact reports too. `ROUNDING_FACTOR` is
  re-exported.

## [0.3.11] - 2026-10-03

### Added

- Sweep directrices resolve `TrimSelector::ArcLength` (#239) against an
  analytic basis, in the trim's sense, through
  `axiolid_reference::arc_parameter`; the mesh, piecewise and exact sweep
  paths read it like a parameter selector. An arc length on a
  curve-relation basis, or past the end of its basis, is refused by name.

## [0.3.10] - 2026-10-03

### Added

- `ReferenceExactCompiler` clips by half-spaces exactly (#234): a
  difference or intersection whose tool is a `HalfSpace`, or a
  `BoundedHalfSpace` (a polyline boundary in the plane), read through
  rigid placements, with the mesh compiler's semantics (`agreement` selects
  the normal side; the boundary is framed by its placement projected into
  the plane and swept along the normal). The half-space becomes a finite
  prism over a sound envelope of the subject plus a margin and goes through
  the general exact boolean under the #228 tolerance contract; the result
  does not depend on the margin (ADR 0080, amended). Clips compose with
  each other and with placed openings in either order: a wall minus its
  windows, clipped by two roof planes. Unions with a half-space, a
  half-space as the subject, a subject not built from placed extrusions, a
  boundary that is not a polyline, scaled placements and the general
  boolean's refusals are refused by name; a clip that removes everything
  is `Degenerate`.
- `ReferenceExactCompiler::compile_exact_with_report` and
  `compile_exact_batch_with_reports` return each body with a
  `BooleanReport` (re-exported from `axiolid-brep-boolean`, with
  `ToleranceDecision` and `ToleranceDecisionKind`) merged over every
  general boolean and clip beneath it (#236). An exact report means the
  body is the exact result of its operands as given and may be cited as
  exact; otherwise it bounds how far the operands were moved or turned,
  within the tolerance.

### Fixed

- Placed differences compile at `Tolerance::ZERO` (#236): openings placed
  with exact axis matrices (entries `0` and `+-1`), through, blind or
  flush, give the exact difference and an exact report.
- A boolean's deviation contribution says when its bound also holds for
  the exact boolean of the given operands (#236): measured against an
  exact compiler result whose report is exact, its detail reads "the exact
  boolean of the given operands" instead of "operands within tolerance".

- `ReferenceMeshCompiler::compile_mesh_with_deviation` reports a boolean
  `Certified` where `ReferenceExactCompiler` builds its exact result
  (#235): differences of placed extrusions, such as a wall with a round
  window, an I-beam with round holes through its web, or a slab with a
  round shaft, and walls clipped by roof half-spaces (#234). The boolean's
  mesh is measured against that exact B-rep by the certified branch and
  bound of #232, over each face's trimmed parameter domain (pcurves
  flattened to a certified chord bound; a cell is dropped only when it is
  certainly outside the face). The bound is relative to the exact
  compiler's result, which is the exact boolean of operands moved by at
  most the tolerance (#228), and is not claimed for the boolean of the
  unperturbed operands; the contribution's detail says so ("measured
  against the exact compiler's result, operands within tolerance").
  Nothing is derived from the operands' bounds, which are one-sided and
  say nothing about where the mesh boolean puts the cut. A boolean the
  exact compiler refuses stays `Unbounded`, named by the refusal (for
  instance "exact union or intersection of placed operands"), detail "no
  exact result". Only a deviation report pays for this, only for the
  booleans whose result is emitted (not the inner differences of a chain),
  and the search stops once the bound is within the requested budget.
  Release build, 1 mm budget: a 6 m wall with a 0.4 m round window in
  about 0.5 s, a 4 m I-beam with three round web holes in about 0.9 s.

### Changed

- The certified branch and bound covers a piece with a flat region of the
  mesh (edge-connected, consistently wound, coplanar triangles) as well as
  with single triangles, so edges inside a planar face or a cylinder facet
  no longer have to be resolved to the bound's own size. Bounds are as
  sound as before and settle with less work.

## [0.3.9] - 2026-10-03

### Added

- `ReferenceExactCompiler` compiles differences of placed extrusions
  exactly (#228): a wall or slab under any rigid placement minus openings
  under theirs, perpendicular to its extrusion (doors, windows) or
  parallel (shafts), with rectangle, circle and line-and-arc profiles,
  through, blind, flush or touching its edges, and several openings per
  body as nested differences. It runs the general exact boolean
  (`axiolid-brep-boolean`, ADR 0080); two unplaced sharp rectangles along
  `+z` keep the prism path. Unions and intersections of placed operands,
  operands that are not extrusions, a tool that is itself a boolean, scaled
  placements and configurations the general boolean refuses are refused by
  name; a difference that removes the whole subject is `Degenerate`.
  Faces that agree only up to rounding are read within the caller's
  tolerance; the result is then the exact boolean of operands moved by at
  most it, and a gap of ten tolerances is kept. One-segment semicircular
  arches compile (contour lowering splits them).

- `ReferenceMeshCompiler::compile_mesh_with_deviation` and
  `DeviationReport` (#232): next to the mesh, a certified upper bound on
  the distance from every point of the exact surface to the triangles, the
  paths that contributed (`DeviationContribution`, `DeviationPath`,
  `DeviationBound::{Proven, Certified, Unbounded}`) and whether the
  requested chord budget is met. #231's paths report the budget they are
  proven to; profiles report their flattening's bound (a derived profile
  its stretch); curved B-rep faces a per-triangle bound from the surface's
  second-derivative bounds plus each trim pcurve's lens; pipes along
  segments and arcs and primitive cylinders and cones the budget their
  constructions prove; disks swept along B-splines and ellipses a bound
  certified against the exact tube by branch and bound. Booleans, tapered
  extrusions, sectioned spines, bounded half-spaces, composites holding
  other curves and other frame laws are unbounded by name. An
  inherent method: the `MeshCompiler` contract is unchanged.

### Changed

- A swept disk's `fillet_radius` is honoured on polylines and composites
  of lines (`IfcSweptDiskSolidPolygonal`) instead of refused: each corner
  becomes a tangent arc of that radius (#232). A directrix with a corner
  and no fillet radius, which IFC leaves undefined and which used to be
  swept with sharp mitres, is now refused by name, as are a closed
  polyline directrix, a fillet that does not fit its segments, a disk
  radius at or above the fillet or bend radius, and a sweep range
  combined with a fillet radius (`UnsupportedInput`).

- A B-spline directrix with no corner knot reports its exact end
  tangents, so sweeps along it refine their stations and stand their end
  caps square to the curve, as along a conic (#232).
- Curved B-rep faces are also refined where a triangle's certified bound
  misses the chord budget, by its widest free edge, up to a vertex cap; a
  pass that runs out of depth or vertices is discarded for the
  measurement-only refinement. Trim edges are sampled until their
  certified chord bound fits too, where that converges (#232).

### Fixed

- A swept disk along a line, a polyline, or a trim or composite of lines,
  polylines and circular arcs keeps every point of the exact tube within
  the chord budget of the mesh (#232). The directrix is read as exact
  segments and arcs and swept by `axiolid_construct::pipe` (see its notes
  for the bound); it used to be sampled as a whole, each bend chorded for
  its centreline instead of the tube's outer side. At 1 mm: line + bend
  (R 0.1) + line, r 0.05, 1.184 -> 0.784 mm (502 -> 686 triangles);
  three bends out of plane 1.184 -> 0.803 mm (1652 -> 1882); at 0.1 mm
  R 0.04 / r 0.01 0.108 -> 0.077 mm, R 0.6 / r 0.3 0.115 -> 0.085 mm.
  A composite's sweep range is now cut at exact arc lengths rather than
  along its sampled chords. Lone circles and ellipses keep the #231
  sweep, and composites holding other curves (ellipse arcs, B-splines)
  are swept as sampled.

- Trim samples earcut skips as collinear are put back on a curved face
  (#232): a straight pcurve sampled into many points came back as one long
  triangle edge, a T-junction against the face across it. The fan of thin
  triangles that putting them back leaves is then flipped to a Delaunay
  triangulation of the trim polygon, in parameters scaled to the surface.

## [0.3.8] - 2026-10-02

### Added

- `exact_directrix` and `ExactDirectrix` are public (#230): they read a
  swept disk's directrix as one segment or one arc, exactly as
  `ReferenceExactCompiler` does, so a consumer building exact boundaries
  that must match the compiled solids no longer duplicates the reading.
  Corners, other curve families and unbounded lines are refused by name.

### Fixed

- Doubly curved meshes stay within the chord budget (#231). A revolution
  chorded its profile and its turn each to the whole budget, so the two
  deviations added inside a triangle: a torus (R 0.5, r 0.1) at 1 mm lay
  1.46 mm from its mesh. A revolution, a tapered one included, now chords
  its profile to half the chord budget and its turn to the other half
  (see `axiolid_construct::revolve` for the proof), and its turn follows
  `ExecutionOptions::with_chord_error` instead of the linear tolerance.
  Swept disks, fixed-reference and surface-curve sweeps along a circle or
  ellipse, plain or trimmed, give the section half the budget and refine
  the directrix until the section's far side fits the other half, and
  stand their end sections square to the curve rather than to its end
  chords (a disk r 0.1 along an arc R 0.2 lay 7 mm from its end caps at
  1 mm). Every point of the exact surface now lies within the budget of
  the triangles, checked by dense sampling of tori (R/r down to 1.2),
  spheres, partial and skew-axis revolutions, a revolved rounded
  rectangle, a tapered revolution and sweeps along arcs with r/R up to
  0.83, at 1 mm and 0.1 mm. A torus at 1 mm has 4928 triangles instead of
  3520. A budget beyond 4096 steps round an axis is refused with
  `BudgetExceeded` rather than met by a coarser mesh. Polyline, composite
  and B-spline directrices are swept as sampled, as before.

## [0.3.7] - 2026-10-02

### Added

- `ReferenceExactCompiler` compiles `Instance` nodes (#223): the source's
  exact B-rep is placed with `ExactBRep::transformed`, so extrusions,
  revolutions and swept disks under rotated, reflected and translated
  placements (nested instances compose) stay exact. A scaled or sheared
  instance is refused by name, never approximated.
- `ReferenceExactCompiler` compiles `SweptDisk` exactly along one segment
  or one arc (#223): a bounded line, a two-point polyline, a circle or a
  sub-range of one, a trim of a line or circle (across the seam, as the
  mesh path reads it) and a one-segment composite. A directrix with
  corners, any other curve, an unbounded line and a disk reaching its
  arc's axis are refused by name.

## [0.3.6] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

## [0.3.5] - 2026-09-28

### Fixed

- A boolean whose result touches itself is refused, not returned (#194):
  where operands meet tangentially -- a void tangent to its host's face --
  the solid has no material between two faces, and the mesh boolean keeps
  two copies of the vertices there, closed by index but pinched by
  position. Consumers welding by position saw an edge with four faces. The
  result is now checked, positions welded, for an edge with more than two
  faces or a vertex with separate fans, and refused with
  `GeomError::Degenerate` naming the edge or point of contact. Circular
  voids tangent along an axis direction no longer pinch at all (construct).
- Structural sections and rounded rectangles extrude to meshes (#193, via
  construct).

## [0.3.4] - 2026-09-27

### Added

- Curve-bounded planes (#192), as IFC `IfcCurveBoundedPlane` space-boundary
  connection surfaces carry them: a `SurfaceRelation::CurveBounded` over a
  planar basis compiles to a triangulated planar region with
  `MeshClosure::Surface`. Boundaries are read in the plane's parameters and
  mapped through its frame; the first is the outer loop, the rest holes.
  Straight boundaries (2D or 3D polylines, 3D ones on the parameter plane)
  are exact, curved ones chorded within the chord budget; the mesh faces
  along the plane's normal whatever the loop's winding. Crossing or
  degenerate loops, holes outside the outer loop and open boundaries are
  refused; a non-planar basis and `implicit_outer` get `UnsupportedInput`
  naming the capability.

### Changed

- Every solid of a B-rep is tessellated, not only the first (#111): a
  composite profile whose members do not touch is several solids in one
  B-rep.
- A solid's void shells are tessellated (#120). They were dropped as
  "boolean intent", which silently filled every cavity of an authored
  `IfcFacetedBrepWithVoids`-style B-rep and forced the exact booleans to
  refuse cavities. Each void is emitted facing into the cavity, so the mesh
  encloses the outer volume less every cavity; a void authored facing out
  of it (the STEP convention, reversed on use) is turned round, since a
  cavity can only remove material. A void shell that is not closed is
  refused rather than leaving the mesh open.

## [0.3.3] - 2026-09-25

### Added

- The reference compiler honours `ExecutionOptions::with_chord_error`
  (#165) everywhere it flattens a curve: profile arcs, circles and ellipses,
  sweep directrices, curved B-rep faces and edges, and CSG primitives. An
  instance scales the budget with its transform, like the tolerance, so it
  stays a world-space distance. Without a budget the chord error is the
  linear tolerance, exactly as before. Measured on a 5 mm disc extruded 1 m
  at `Tolerance::MILLIMETRE`: 10 % short by default, 2.6 % at a 0.1 mm
  budget, 0.16 % at 10 um and 0.01 % at 1 um.

### Fixed

- A surface model with a face whose outer bound encloses no area
  tessellates (#171): that face covers nothing, so it is skipped instead of
  refusing the whole model with `planar face bound has zero or non-finite
  area`. Real Nova MEP exports write pipe-fitting end caps as bowtie quads
  through the pipe axis (an annulus with a negative inner radius), each with
  signed area exactly 0; 42 fittings, pumps and valves in two models were
  refused over them. A declared solid still refuses such a face, and a
  zero-area hole or a non-finite bound is still refused everywhere.
- Closed authored meshes stay closed (#170). Planar faces of a
  `PolygonMesh` and of a B-rep were triangulated with earcut, which drops
  corners on a straight run and runs diagonals and hole bridges over corners
  of the same face; the neighbouring face still split that edge at the
  corner, so the mesh cracked (T-junctions). Every edge earcut invents is now
  split at each face corner on it, within a band of a thousandth of the
  linear tolerance (1 um at `Tolerance::MILLIMETRE`), so export noise on
  shared corners (1e-8 to 5e-8 m on real files) is judged the same on both
  sides. Authored ring edges are never split, and a thin triangle whose long
  side is authored is kept. Closure of an authored mesh is now read from its
  index connectivity instead of `audit_mesh`, which dropped real faces below
  its area threshold before counting edges. On two real ArchiCAD models this
  turns 505 authored-closed `IfcPolygonalFaceSet` products from `Surface`
  into `Solid`; no product that compiled before is refused.

## [0.3.2] - 2026-09-25

### Fixed

- A directrix trimmed from a circle or ellipse ACROSS its seam sweeps the arc
  the trim names (#168). The trimmed curve runs from `start` the way
  `sense_agreement` says, wrapping past the seam if it must; the directrix
  path used to sort the two trims and sample the complementary arc. Standalone
  that was silently wrong geometry (a `315 -> 45` degree bend swept the 270
  degree arc); inside a composite the ends no longer met and the sweep was
  refused as `composite directrix has a N unit gap`. In a real Revit rebar
  model that was 1,494 bent bars, all writing a bend as `270 -> 45`,
  `270 -> 15` or `270 -> 360` rounded just past the seam. A full turn rounded
  past the seam stays a full turn. A sweep `parameter_range` on such a trim is
  read in the trim's unwrapped interval, so `(330, 30)` and `(330, 390)`
  degrees name the same sub-arc of a `315 -> 45` trim; an end off the arc is
  refused as before. Profiles already honoured this.

## [0.3.1] - 2026-09-24

### Added

- `PolygonMesh` faces that are not plain triangles compile (#160): n-gons,
  concave faces and faces with holes (IFC4 `IfcIndexedPolygonalFaceWithVoids`)
  are triangulated in their own plane, keeping the authored positions and
  winding. Plain triangles keep their exact corner order as before. A face
  whose corners leave its plane by more than the linear tolerance, that has
  no area, or whose rings cross is refused with an error naming its index.
- B-reps with shells but no solid tessellate (#161): every shell is
  tessellated as authored and the result is reported as
  `MeshClosure::Surface` through `compile_mesh_reported`, even when the
  shell is closed. Collections are `Solid` only if every member is, and a
  boolean with a surface operand is refused. Authored meshes report
  `Solid` exactly when they are closed, consistently wound two-manifolds.

### Changed

- A `PolygonMesh` with non-triangular faces used to fail with
  `GeomError::Unsupported`; it now compiles. A B-rep with no solid and no
  shell is refused as "neither a solid nor a shell" instead of "has no
  solid".

## [0.3.0] - 2026-09-23

### Fixed

- `Instance` and `Collection` nodes no longer drop attribute channels and normals (#115). Both used to rebuild the mesh from positions and indices only, so a textured item lost its `uv` channel as soon as a product had a second item or was instanced — silently.
  - `Instance` carries channels through unchanged and now transforms normals by the inverse transpose instead of dropping them. Under a mirroring transform, corner-indexed channels and normals swap corners with the triangle.
  - `Collection` merges channels by name. A channel on only some members becomes corner-indexed, with the other members' triangles `UNMAPPED`; a channel on every member as per-vertex stays per-vertex. Members defining one name with a different width or blend drop it as `DropReason::IncompatibleChannels`.
  - Booleans keep the provider's channel fates, composed onto what each operand already went through, instead of discarding the evidence.

### Added

- `ReferenceMeshCompiler` implements `MeshCompiler::compile_mesh_reported`: the compiled mesh plus each channel's fate on its way to the root (worst over parallel members, sequential through booleans).
