# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.1.24] - 2026-12-24

### Fixed

- A torus cut by a plane square to its axis was refused about half of the time where both were turned: a
  tilt by rounding left slivers for the two circles they meet in, just where the torus has its seams
  (#560). Such planes, and those along the axis, are read as what they are.

## [0.1.23] - 2026-12-24

### Fixed

- A cone cut exactly through its apex, such as a cone halved along its axis, was refused as a surface that
  cannot be evaluated: the cut's rulings could end a rounding past the apex (#559).

## [0.1.22] - 2026-12-24

### Added

- Feature `form`: `reshape::offset`, `shell` and `draft` move a solid's faces, hollow it and lean its
  walls for a mould (#123, ADR 0120).
- Feature `form`: `mend::sew` joins loose faces into solids within a tolerance, and `mend::unify` makes
  one of split faces and edges (#137, ADR 0121).

### Fixed

- A boolean of a solid whose shells use faces reversed, as the cavity of a turned profile with a hole
  does, gave wrong solids without a word (#137).
- A whole circle on a cone, torus or ball could get a pcurve running the wrong way round (#123).

## [0.1.21] - 2026-12-24

### Added

- Feature `form`: `blend::blend_edges` rounds or bevels edges of exact solids, straight and circular,
  convex and concave, with the edges they go on in and the corners between them (#121).
- `ToleranceDecisionKind::CrossingCylinders`: cylinders read as of one radius with crossing axes.

### Fixed

- Cylinders of one radius with axes that cross at an angle not exact in `f64` could give an empty
  intersection. They meet in two ellipses, cut where those cross (#121).
- A boolean is no longer said to leave nothing where faces cut through each other; it is refused.
- Surfaces that touch, but for rounding, are read as touching: a plane or cylinder on a torus or ball,
  a section that touches an edge, and tubes that go on in each other (#121).

## [0.1.20] - 2026-12-24

### Added

- Feature `form`: `form::Hole`, `Sketch`, `Rib` and `split` cut holes, pockets and slots, grow bosses
  and ribs, and part a solid along a plane. What misses, starts inside the body or is not closed by it
  is refused by name (#152, ADR 0119).
- `boolean_with_sources` tells which operand's face each face of the result is a piece of (#152).

### Fixed

- Operands touching along a line inside a face could be refused as `Undecided`, by the sign of an
  area that is nothing but rounding (#553).

## [0.1.19] - 2026-12-23

### Changed

- `BooleanReport::rounding_floor` is the floor the cut applied: `2^-40` of the extent, or the
  tolerance where that is smaller, but no less than 64 units in the last place of the extent.
  Far from the origin points further apart than the tolerance were read as one, unreported (#461).
- A result cut again at the finer tolerance is checked against that tolerance, not the caller's
  (#461).
- Requires `axiolid-measure` 0.3.20, whose plane domains are known to the rounding of their points.


### Fixed

- Parameter slacks reach no further along a curve than the tolerance. They were shares of the
  parameter, so features the tolerance tells apart were read as one where the curve is charted
  from far away: a slab whose openings a round trip through world coordinates moved by 9.3e-10
  was refused at tolerances from 1e-8 down and is cut at each (#457). Far from the origin, round
  holes within a few tolerances of touching a wall's face are cut where they were refused
  (`Undecided`, `VertexOffCurve`; #461).
- A hole beside a sliver of its own region finds that region (#457).

## [0.1.18] - 2026-12-23

### Fixed

- A block whose edge passes a cone's apex or a ball's pole within microns to nanometres cuts it at
  every depth. It was refused in bands: `VertexOffCurve` from 2 to 80 micrometres, where the
  sections are known to 3e-11, over the floor of an exact report; `Assembly` from 1 to 26
  nanometres, where their ends lay radians apart round the apex; and an integral short of its
  bound near 5 micrometres. A residue over the floor and within the tolerance is now recorded as
  `IncidentPoint` once every other cut is refused. A section end is at the pole within the
  rounding floor of it, no longer within a slack in its parameters (#528).
- Where every other cut is refused, a section end that meets no other piece of its face joins the
  nearest vertex within the tolerance, and the report says so. Ends were welded within 1e-7 of their parameters only, so a
  cut whose sections were read a few tenths of a micrometre apart left the face unsplit: a wall
  less a ring turned about an axis 1e-7 to 4e-7 rad off the wall's normal did not sew (#529).

### Changed

- Requires `axiolid-measure` 0.3.19 and `axiolid-evaluate` 0.3.29, whose integrals converge and
  whose sections are found beside a pole.

## [0.1.17] - 2026-12-23

### Changed

- The section of a plane and a cone near flat keeps its space curve as its pcurve on the plane,
  where the cone's two nappes lie micrometres apart: a cut that took 80 s takes 3 (#470).

## [0.1.16] - 2026-12-23

### Added

- `ToleranceDecisionKind::RevolutionAxis` and `BooleanReport::of_reading`, for a
  reading taken by what built an operand (#465).

### Fixed

- A block grazing a cone's axis within a micrometre of its apex is decided, or
  refused by the name of what is undecided. Its faces also meet the cone's other
  nappe there, which was looked up on the wall and refused as a surface that
  could not be evaluated. A plane's branch on that nappe is no longer cut at all,
  which halves the time of such a cut (#472).

## [0.1.15] - 2026-11-13

### Added

- `BooleanError::VertexOffCurve` (#445): a result is checked before it is
  returned, and refused by name when a vertex lies off the curve of an edge
  it bounds, or off an edge use's pcurve lifted at its end, by more than
  `min(eps, rounding floor)` for an exact report, the floor alone at
  `Tolerance::ZERO`, and `eps` otherwise. The check runs inside the cut, so
  the finer, extending and rounding-end retries apply to it, and again
  after the result is moved back from a recentred cut.

### Fixed

- A difference or union far from the origin returned a vertex off its
  curve with an exact report (#445): a window's crossing 1.2e-6 past a face
  replaced a feature cut within the parameter-relative dedup slack of
  `pieces` (5.6e-6 at a parameter of 5.6e6), so the column less a corbel at
  `(6e5, 5.6e6, 200)` had a vertex 1.2e-6 off its edge, the union was
  refused as not sewing at `Tolerance::METRE`, and at 1e-7 and
  `Tolerance::ZERO` the union's volume was 1.8e-8 off. A window end never
  replaces a feature cut now; the corners are the corbel's own vertices bit
  for bit and every volume is exact.
- A loop reaching a pole or apex along a seam was read as winding and given
  a second seam, so the boolean was refused with `TangentSplit` or
  `Assembly`; a partial revolution's apex included (#379). A step over a
  pole or apex is no longer counted as a turn.
- Unions far from the origin sew their kept faces and classify points near
  a face boundary (#418, #419): operands whose common vertex box lies four
  or more diagonals from the origin on an axis are recentred on that axis
  exactly before the cut and the result moved back
  (`ExactBRep::translated_exactly` proves every coordinate moves with no
  rounding, else the operands are cut where they are; so are operands
  whose recentred cut is refused, as planar faces charted in world
  coordinates, #227, keep parameters as far out as before). The #356 column and corbel at `(6e5, 5.6e6, 200)` was refused in 132
  of 200 turns (117 "do not sew", 15 "too close to a face boundary to
  classify"); every turn is now one solid. The report refers to the
  operands as given; operands nearer the origin are cut bit for bit as
  before. The next release needs `axiolid-brep` with
  `translated_exactly`.

## [0.1.14] - 2026-11-07

### Fixed

- `BooleanReport::rounding_floor` adds the move of an angular residue at
  the rounding floor (`2^-40` rad, read without a decision) over the
  operands' extent, `2 sqrt(3)` times it (#421): a consumer widening by the
  floor now covers the unrecorded angular residues too. The floor is that
  widening, not the threshold for a decision: a residue between
  `2^-40` times the extent and the floor may be a reported decision, so a
  check of `linear() <= rounding_floor()` is about 4.5 times looser than
  before.
- A floor-standing door `3e-7` to `9e-7` short of a wall's face under a
  millimetre tolerance is cut, not refused as "the kept faces did not sew
  into a valid exact B-rep" (#409). The door's end face is read as the
  wall's, but its floor edge stops short of the wall's floor edge by more
  than the splitter's fixed relative slack (`1e-7`), so the wall's floor
  did not split round the door's footprint. A boolean refused at the
  caller's tolerance and at the finer one is now cut a last time at the
  caller's tolerance with such a line edge extended to the boundary it
  falls short of, as the door past the face already meets it; the move is
  reported (`MergedPoints`, at least the gap). The extension is tested for
  a difference at `3e-7`, `7e-7` and `9e-7` short and `3e-7` and `7e-7`
  past a straight wall, for a union and an intersection at `3e-7` either
  side, and for a curved wall at `9e-7`. A door `1e-6` or more short is
  past the finer tolerance (`9.8e-7`) and is cut exactly at it, its skin
  kept.

## [0.1.13] - 2026-11-03

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).

### Fixed

- A box less a torus whose tube leaves through a face the ring's radius from
  the axis was refused as `Undecided` (#381). The traced section touches the
  latitude circle where the tube's quarter faces meet; its double root split
  into cuts `2e-8` apart, which were never merged for a traced section.
  They are now one cut within tolerance, reported as `MergedPoints`, so the
  box less the torus cuts at a micrometre; `Tolerance::ZERO` still refuses.
- A column united with a revolved bend whose start cap lies in the column's
  foot did not sew (#382). The plane through the torus axis meets the torus
  in the cap's circles as a traced section while the cap imprints them in
  closed form, and the two copies of one stretch were kept apart. A traced
  piece along an operand's line or conic edge now takes that edge's curve,
  so the union is exact at `Tolerance::ZERO` and, placed by a general rigid
  motion, cuts at a micrometre.

## [0.1.12] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.1.11] - 2026-10-18

### Added

- `FINER_FACTOR` and `BooleanReport::finer` (#332): a boolean refused at
  the caller's tolerance is cut again at `2^-10` times it, and its report
  says so. `BooleanReport::merged` keeps the flag.

### Fixed

- Curved walls with abutting openings are cut (#332). Where one
  opening's radial side reaches a few micrometres, or just under the
  tolerance, past its neighbour's, the two side planes are turned by more
  than the angular tolerance and lie within the linear one in the wall:
  read within the tolerance, a region on one of them was "a point too
  close to a face boundary to classify", and the sections' cuts merged at
  a point on neither face's boundary, so the faces did not sew. Such a
  boolean is now cut again at the finer tolerance, where the sides are
  apart and decided by the exact predicates. A split face's piece ends
  now weld into one vertex only where they also lie within the tolerance
  on the surface: the relative slack in parameters spans `7 um` of an
  arc of radius `24`, and welded two vertices a split had kept apart
  ("two pieces leave a vertex of a split face in one direction"). A wall
  of radii `6` to `6.25` less five wedge openings, abutting by `15 um`
  and `0.6 mm`, and one of radii `24` to `24.1` whose openings abut by
  `7 um`, are cut at the closed-form volume (within `1e-9`), every
  reading within the finer tolerance. A boolean that succeeds at the caller's tolerance is
  unchanged; one refused at both returns the first refusal. A web hole
  half a tolerance off a filleted flange, refused as an
  `UnsupportedContact` before, is now cut at the finer tolerance at the
  reference volume.
- A box whose face touches a curved wall's inner cylinder along a ruling
  is cut at the caller's tolerance (#327). Every point of the box's face
  near the ruling lay within the tolerance of the cylinder and was not
  classified ("a point lies too close to a face boundary to classify").
  Where no point of a region decides with the ray's start read within
  tolerance, its points are classified again reading the start exactly:
  on a support only within the rounding floor, but for the faces read as
  the point's own support. The quarter ring of radii `4.8` to `5` less a
  box on the tangent plane, or a unit in the last place either side of
  it, is cut at the closed-form volume (within `1e-12`), its report
  within `1e-14`.

## [0.1.10] - 2026-10-16

### Fixed

- A face of one operand on a face of the other is read facing the right
  way when the other face's loops wind clockwise (#324). A quarter-ring
  wall less a niche whose inner arc lies on the wall's inner cylinder, or
  one unit in the last place inside it, was refused as "the kept faces
  did not sew into a valid exact B-rep": the two cylinders were read as
  one surface and split along each other's boundaries, but the niche's
  inner face (an extrusion's face on its profile's inner arc, whose loops
  wind clockwise) was read with its outward normal turned round, so the
  wall's patch on it seemed to face the other way and the difference kept
  it. A region
  on the other operand's face now reads that face's outward normal with
  its winding, as a region of its own face already did. Both niches are
  cut to the closed-form volume, the coincidence reported
  (`CoincidentSupports`, at most `4e-15`).

## [0.1.9] - 2026-10-10

### Added

- Booleans cut tilted elliptical-cylinder walls, the round walls an
  oblique exact extrusion sweeps from arcs and circles (#287), upward or
  downward. A slab less an oblique round shaft or rounded opening was
  refused as "a curve or surface could not be evaluated"; it is now
  exact (an empty report, also at `Tolerance::ZERO`) with the volume
  area x depth. A plane's cut, an ellipse or circle, gets the closed-form
  `Sinusoid2` pcurve in the wall's angle, and a ruling a vertical line.
  Whether a plane is parallel to such a wall's axis or touches it is
  decided by exact predicates only, never read within tolerance.


## [0.1.8] - 2026-10-09

### Fixed

- A floor-standing door `1e-6` to `5e-4` past a wall's face under a
  millimetre tolerance is cut again, not refused as "the kept faces did
  not sew into a valid exact B-rep" (#291). Merging a cut on an
  imprinted edge into the edge's own end within the tolerance (#276)
  left those faces unsewn; a boolean refused after such a merge above
  the rounding floor is now cut again with ends merged only within the
  rounding floor, as before #276, and its report holds only the second
  run's decisions. The merge within the tolerance stays: the door a
  rounding error (`1e-12`-`1e-9`) past the face still needs it.

## [0.1.7] - 2026-10-09

### Fixed

- A box is cut by a reflected cylinder wall -- a prism extruded along
  `-z`, which `extrude_profile_exact` builds by reflecting the `+z` one
  (#275) -- as by the same wall built directly, not refused as "the kept
  faces did not sew into a valid exact B-rep" (#288). The reflected wall
  reads its angle `2 pi - u`, a turn away from the surface inverse's
  `(-pi, pi]`. Where a section ended on such a face's edge, the cut was
  placed on the edge's line pcurve a turn of the pcurve's own parameter
  from the cut point -- a turn is the same point only on a conic's or a
  sinusoid's pcurve -- so the face was not split. A candidate parameter
  must now land on the cut point. Reflected spheres, cones and tori are
  cut by boxes under every operator too.

## [0.1.6] - 2026-10-09

### Fixed

- A door standing on a wall's floor face and reaching a rounding error
  past the wall's face (or stopping that short of it) is cut, not refused
  as "a point too close to a face boundary to classify" (#276). Where two
  coincident faces imprint each other's edges, a cut within the tolerance
  of the imprinted edge's own end is that end (`MergedPoints` above the
  rounding floor), and cuts within the tolerance of each other merge as on
  a section; the piece between was a fraction of the tolerance long and
  lay on the other face's boundary.

## [0.1.5] - 2026-10-03

### Added

- `BooleanError::ToleranceExceeded` (#251): a decision within tolerance
  was asked for beyond the caller's tolerance, any at all at
  `Tolerance::ZERO`. The report's session refuses it by name (and asserts
  in debug builds) rather than return a result its report misdescribes;
  no reading asks for one.

- `BooleanError::UnsupportedContact` (#243): a plane read as touching a
  cylinder within tolerance is crossed by a curve whose meeting with their
  contact ruling this stage cannot place (a curve of the plane that is no
  line, a curve of the cylinder that is no ruling or conic). Refused by
  name rather than sewn against exact roots that disagree with the
  reading.

### Fixed

- At `Tolerance::ZERO` the report is empty again (#251, the #236
  contract). A support reading the exact predicate rejects was taken when
  its `f64` measure was exactly `0`, and reported as a decision with
  `linear` 0: a round hole across a wall under a general rotation, whose
  axis and the wall's normals round to the same `f64` vector though the
  numbers given (a frame orthonormal only to rounding) are not
  perpendicular, was read `PlanePerpendicularToAxis` at zero. A tolerance
  with a zero part now never takes a reading the exact predicate rejects
  (coincident supports; a plane parallel or perpendicular to a cylinder's
  axis or touching it): the exact answer stands, and the general closed
  form cuts the hole, exactly, with an empty report. Point readings
  already recorded only residues above the rounding floor and within the
  tolerance, never at zero. Both positive parts: unchanged.
- A round web hole touching an I-beam's flange is no longer refused when
  the beam has root fillets (#249). The hole is then tangent to each
  fillet cylinder where the fillet meets the flange, and the hole/fillet
  section (perpendicular cylinders, axes skew by the difference of their
  radii) is a quartic with a double point there: two loops round the
  fillet crossing at the fillet/flange edge. It was refused ("a section
  curve the general boolean does not build"): the trace over the fillet
  face's parameter box met the crossing on the box's edge. Now (new
  `tangency` module):
  - a trace that cannot be decided in a face's box of a periodic carrier
    is taken over the carrier's whole turn, where the crossing is inside
    and both loops end at it (ADR 0077); a loop closing through such a
    vertex is cut there like at any other cut;
  - a section on a face is cut at a smooth edge of the face (a fillet
    running tangent into the flange or web) where the edge itself crosses
    the section's other surface, not where the section touches the
    adjacent surface (a double root that rounding splits or loses);
  - a traced section on the face's own surface keeps the traced curve as
    its pcurve, instead of a second trace over the face's box;
  - with the flange read as touching the hole within tolerance (#243),
    the double point is placed on the contact, and a traced section on a
    cylinder in a contact is cut where it crosses the contact ruling.
  A hole that is exactly tangent (exact axes, dyadic sizes) gives an exact
  result with an empty report at `Tolerance::ZERO`; under a general
  placement the report carries the `PlaneTouchesCylinder` reading. A hole
  a fraction of the tolerance into or short of the flange, which meets
  each fillet in two arcs the contact would have to join (no single move
  of one operand makes both readings hold), is refused by name
  (`BooleanError::UnsupportedContact`). Holes cutting the fillets
  transversally, or ten tolerances into the flange, are decided exactly.

- A plane touching a cylinder within tolerance is read the same way by
  every face pair (#243). A round hole tangent to a planar face (an
  I-beam's web hole touching the flange) placed under a general rotation,
  or reaching a fraction of the tolerance into or short of the face (the
  #234 roof plane in a column), was refused ("split face pieces do not
  close", "point too close to a face boundary", "do not sew"): the
  plane/cylinder pair read one contact ruling while the cap disks' chords,
  the circles of faces across the axis and the plane's own edges kept the
  exact roots, `2 sqrt(2 r d)` apart. The reading is now taken once per
  pair of supports, over the largest common box of their faces, and every
  crossing of a curve on one of the two by the other is placed on the
  contact ruling, as the moved plane gives it (`TangentCrossing`); points
  where the given and the moved plane disagree on a side never decide a
  piece or region. The result is the exact boolean of operands whose plane
  moved by at most the reported `PlaneTouchesCylinder` distance. Exactly
  tangent pairs are still decided by the exact predicates, and succeed at
  `Tolerance::ZERO` with an empty report.
- Cuts merged within tolerance on a circle or ellipse on both sides of its
  parameter origin (one point named at `0` and at `2 pi`) averaged to the
  opposite side of the curve, so a flush hole's circle was split in the
  wrong place and the result did not sew (#243). They are unwrapped to one
  turn first.
- A section's window reaches `2^-20` of its diagonal past the two faces'
  common box (#243). Its planes ran through the faces' extremes, so a
  section touching a face there (a tool resting on a face, at
  `Tolerance::ZERO`) left the window next to the touching point, and the
  piece between could not be classified.

## [0.1.4] - 2026-10-03

### Added

- `BooleanReport::rounding_floor` (#244): the absolute rounding floor that
  applied to a result, in the operands' length unit. Constructed points
  closer than it count as one point and are not reported, so a consumer
  widening distances on a result, exact or not, widens them by it.
  `BooleanReport::extent` is the extent it was scaled from, with its
  definition (the largest `max(|x|, |y|, |z|)` over the operands' vertices
  and their analytic surfaces' origins widened by their radii), and the
  public `ROUNDING_FACTOR` (`2^-40`) is the relative factor. `merged` keeps
  the larger floor.

## [0.1.3] - 2026-10-03

### Added

- `boolean_with_report` returns, with the result, a `BooleanReport` of
  the within-tolerance decisions that fired (#236): one
  `ToleranceDecision` per `ToleranceDecisionKind` (coincident supports,
  contact, a point on an edge, a section along an edge, a tangent crossing,
  merged points, an iso-curve, a plane parallel or perpendicular to or
  touching a cylinder), with the furthest it moved (`linear`) or turned
  (`angular`) the operands. An empty report means the result is the exact
  boolean of the operands as given. `boolean` is unchanged.

### Fixed

- Placed differences succeed at `Tolerance::ZERO` (#236). Naming a point
  on the curve or surface it was evaluated from compared its `f64`
  round-trip residue with the linear tolerance, so at zero every boolean
  failed with `BooleanError::Evaluation`; that bookkeeping, and welding
  two evaluations of one vertex, now allow the rounding of the
  operands' extent (`2^-40` of it).
- Readings about the operands' own surfaces (coincident supports, a plane
  parallel or perpendicular to or touching a cylinder) ask an exact
  dyadic predicate first: faces exactly coplanar, parallel or
  perpendicular, as operands placed by matrices with entries `0` and
  `+-1` meet, are decided exactly and read nothing within tolerance.

## [0.1.2] - 2026-10-03

### Added

- `BooleanError::NearCoincidence`: features chained within tolerance of
  each other over more than the tolerance, which no single perturbation
  within tolerance reconciles, are refused by name (#228).
- The crate docs state what a result guarantees: which decisions are
  exact, which are taken within the caller's tolerance, and that the
  result is then the exact boolean of operands moved by at most it.

### Fixed

- Operands placed by independent rigid motions cut each other (#228). Their
  coincident, parallel or tangent faces agree only up to rounding, which
  the exact predicates saw: an opening flush with a wall's faces was
  undecided, an arched opening's tangent jambs left slivers or no cut, and
  a plane `1e-17` off parallel or perpendicular to a cylinder's axis gave
  an ellipse nothing could evaluate. Within tolerance, a section now runs
  along an edge it lies on, a tangent crossing is cut once where it meets
  the edge, cuts and boundary splits closer than tolerance are one point,
  and such a plane cuts the cylinder in rulings or a circle.

### Changed

- Every within-tolerance decision uses the caller's `Tolerance` only:
  distances its linear part, with no built-in `1e-9` floor, and the
  coincidence and contact tests on normals and axes its angular part
  instead of a fixed `1e-9`. With `Tolerance::METRE` results are
  unchanged.
- Work between faces that cannot meet is skipped (#228). Each face and
  edge gets a sound box from its surface or curve in closed form, enlarged
  by the linear tolerance; face pairs whose boxes are apart are not
  sectioned, a section line or conic is cut only against edges whose
  boxes meet both faces' common box (and at that box's boundary),
  classification rays skip faces whose boxes they miss, and split faces
  ignore cut points outside their boxes. A wall losing ten placed windows
  one at a time went from 1.67 s to 0.28 s in release
  (`cargo bench -p axiolid-benchmark --bench exact_openings`).

## [0.1.1] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

## [0.1.0] - 2026-09-27

### Added

- Surfaces tangent along a whole curve and crossing there: the line of
  contact is a section edge (the tangent-contact rule now applies to
  closed forms only), and pieces leaving a vertex with the same direction
  and bend are ordered by their chords a small way out.
- A traced pair that only touches adds no section, as the closed forms'
  touching does. A pcurve whose trace on its face cannot be decided falls
  back to the section's own space curve read on the face, and failed
  traces are not repeated. Each surface pair's closed form is computed
  once per boolean.
- Two B-spline faces meeting each other: their section is traced in both
  faces' parameter boxes and carried on both (`Curve3::PairSection`), its
  pcurve on each read from the solve. The last refusal by face type is
  gone; sections whose branches cross where the surfaces touch stay
  refused by name.
- Faces that wind round their surface without a seam edge (a dome bounded
  by its rim alone, a can by its two rims), as files may deliver them. The
  boolean first gives each a seam edge along the iso-curve where its loops
  wrap, joining the lower loop, the seam, the upper loop or a pole, and the
  seam back into one loop.
- Sections through a sphere's pole or a cone's apex are cut there, and the
  collapsed pole piece is split where they end. Meridians and latitudes,
  cone rulings and circles, and a torus's tube and ring circles get their
  straight pcurves, affine in the curve's own parameter.

- B-spline faces (#167, ADR 0075 stage 3) against planes, quadrics and
  tori:
  - The section is traced on the spline (ADR 0077).
  - On the analytic face its pcurve is the same space curve read in the
    face's parameters (`Curve2::Lifted`), so it shares the edge's
    parameter.
  - An edge next to a B-spline face is cut where it meets the section's
    other surface.
  - Classification rays meet B-spline faces through the spline trace.
  - Two B-spline faces meeting each other are refused by name
    (`UnsupportedSection`).

- Faces on spheres, cones, tori and elliptical cylinders (#167, ADR 0075
  stage 2), meeting in any section #119 builds:
  - A section with no line or conic is traced inside one face's parameter
    box (ADR 0077).
  - Every section on every analytic face gets an exact implicit pcurve, cut
    out of the other surface's traced equation between the section's ends.
  - A sphere's pole or a cone's apex closes loops as a collapsed piece that
    is no edge.
  - Seam circles are cut by the cone of normals along them.
  - Section branches that cross (a Steinmetz pair) are split where they
    meet.
  - Frame components that are only rounding residue are cleared before
    intersecting.

- Operands that touch (#167, ADR 0075 stage 2): faces on one surface share
  their overlap (each face's edges are imprinted on the other, and a region
  on the other solid's boundary is kept once by normal agreement); sections
  along an existing edge split only the other face; tangent contact adds no
  section; pieces leaving a vertex in one direction are ordered by
  curvature; solids meeting along an edge are paired radially around it so
  each stays manifold. Cavities go to the smallest solid around them, in
  results of several solids too.

- `section_edges` (#167, ADR 0075 stage 1): the exact intersection curves of
  two exact B-reps' faces, each trimmed to where it lies inside both faces.
  Crossings with a boundary edge are found against the adjacent face's
  surface, or across a seam against the plane through the ruling.
- `boolean(a, b, operator, tolerance)` (#167, ADR 0075 stage 1): the exact
  union, intersection and difference of two exact solids whose faces lie on
  planes and cylinders and meet in lines, circles and ellipses -- not only
  vertical columns. Regions are classified by exact ray parity with
  certified face membership and sewn into shells; cavities become voids.
  Every result audits clean and measures exactly.
- `split_face` (#167): a plane or cylinder face cut along its section edges
  into regions, traced in the face's parameters with exact pcurves (lines,
  conics, rulings, circles about the axis, `Sinusoid2` for oblique cuts).
