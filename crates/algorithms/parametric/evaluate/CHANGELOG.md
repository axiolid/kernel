# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.3.31] - 2026-12-25

### Added

- `FrameLaw` certifies the frames along a chain in the plane (`Curve2::Chain` with an orthonormal start frame), its lines,
  arcs, curvature laws and parametric pieces such as cubic transitions: bounds, rates and the error at a station (#394).

### Fixed

- `ChainPositionTable::curvature2_on` read the value before a jump of a piece's curvature law whichever side was asked (#394).

## [0.3.30] - 2026-12-24

### Changed

- `intrinsic_point` integrates each piece of a law by the piece's own turning, and carries the heading
  over. A point on a law of thousands of pieces took time by their cube, minutes and more (#151). `frenet_frame` and `frenet_point` do the same in space (#551).

## [0.3.29] - 2026-12-23

### Changed

- The derivative bounds of a B-spline surface over a box are read from its control net over the
  box itself, not from the nets of the knot spans the box meets. They are never looser, and far
  tighter for a small box in a large span (#499).

### Fixed

- `locate3` and `invert3` find the end of a traced section beside a pole of its carrier. A length
  far within the tolerance is an angle there that takes the point past the last cell, and the
  point was refused as off the curve (#528).

## [0.3.28] - 2026-12-23

### Fixed

- `surface::invert` finds a point on a cone steeper than it is long to the point's own rounding.
  It read the height alone, whose rounding is the slope times as much in the radius, and refused
  points on a cone near flat (#470).

## [0.3.27] - 2026-12-23

### Added

- `FrameLaw` certifies the frames of elevated and banked curves under an intrinsic
  (vertical clothoid) profile and over an arc-length chain: `bounds`, `bend`, `rates`
  and `error_at`, over line, circle, intrinsic and chain plans (#522).
- `rounding`: how far an evaluated point of a surface or a curve may be from the
  exact one (`surface_point_error`, `curve3_point_error`), and the scales and the
  constant it is made of, stated beside the evaluators and held to a double-double
  reference for every family (#460).

### Changed

- `chord_bound2` and `chord_bound3` of lifted pcurves, pair sections, section curves and
  graphs are within a few percent of the curve's largest distance from the chord, where a
  curve that hugs a curved surface was bounded at 4 to 200 times it (#442).
- `ElevatedPositionTable::jet3_on` reads the profile and the pivot, too, on the side
  named: on the incoming side of a seam those of the piece that ends there (#522).

## [0.3.26] - 2026-12-23

### Added

- `chord_bound3` bounds the sections two surfaces meet in: `RuledSection3`,
  `TorusSection3`, `ImplicitSection3` and `PairSection3` (#437).
- The heights of a profile given by its own curvature (`ElevationLaw::Intrinsic`,
  a vertical clothoid) are certified: `ElevatedPositionTable` reads them within a
  bound, over a line or circle plan too, `chord_bound3` charges the evaluated
  ends their distance from them, and `certifies_flattening3` claims such curves
  (#481).
- `ElevatedPositionTable::derivative_bounds`.

### Fixed

- `intrinsic_point` and the Frenet evaluators resolve a curvature or torsion law
  that oscillates fast with a small amplitude. The panels were counted from the
  turning alone, so `k(s) = 0.01 sin(50 s)` was integrated on panels of two
  hundred periods each, 1.4e-2 off and discontinuous in `s`. The phase every
  harmonic runs through is counted as well, and the panel limit is 65,536 (#480).

## [0.3.25] - 2026-12-22

### Fixed

- Derivative and chord bounds of a B-spline curve or surface over a box that ends
  exactly on a knot no longer take in the piece beyond it, and a derivative's
  bound takes only the control points that act on it. Where the knot is a corner
  the next piece's bend could be many times the box's own (#466).

## [0.3.24] - 2026-12-22

### Added

- `bound::ChordReader2` and `bound::ChordReader3` (#487): many points and
  certified chord bounds of one curve over one interval, from one position
  table and one walk of a chain's placements.

### Changed

- `flatten2` and `flatten3` read a chain, an intrinsic curve and an elevated
  or banked curve over either through such a reader (#487). Flattening a 2 km
  chain of 30 pieces at 1 cm takes 2.25 ms where it took 22.7 ms. The points
  are the evaluator's as before; the bound now charges a table error of a
  256th of the tolerance instead of an eighth of each span's own bound, so a
  span just under the tolerance may be accepted that was halved before.
- A chain's exact chord and derivative bounds no longer read the pieces before
  the span's own.

## [0.3.23] - 2026-11-14

### Added

- `station::FrameLaw::rates`, `FrameRates` and `RateBounds` (#406): certified
  bounds of a section frame law's forward rate, rise, bend toward the lateral
  and up axes and twist over a span, each with its value at the span's middle
  read and that value's error. Frames read by quadrature (ellipses,
  B-splines, offsets beside a line, circle, ellipse or B-spline) have them
  from a certified second derivative of the exact curve; a span across a
  point where their curvature may jump has none. `FrameLaw::bend` and
  `has_bend` now cover frames read by quadrature as well.

## [0.3.22] - 2026-11-14

### Added

- `bound::ChainPositionTable` and `bound::SeamSide` (#438): certified
  points, unit tangents and curvature vectors of an arc-length chain, read
  in any order, each with a bound on its distance from the exact one. The
  exact chain is the representation's: an intrinsic piece's points come from
  an `IntrinsicPositionTable`; a line, circle, ellipse or B-spline piece is
  read at the parameter whose certified arc length (chord panels) encloses
  the distance, the evaluator's inverse only a guess that is bisected when
  its enclosure misses; placements carry the position and the turn error
  from piece to piece. A parametric piece may start up to
  `PIECE_FRAME_TOLERANCE` off its local origin: a read at a join takes the
  piece that starts there (`SeamSide::Outgoing`, what the evaluator reads)
  or the piece that ends there (`SeamSide::Incoming`). `None` for a family
  without a certified arc length, a piece longer than its curve and a
  budget that runs out.
- `bound::ElevatedPositionTable` takes an elevated or banked curve over a
  chain plan (#438; 0.3.21 returned `None` for one): the plan is read from a
  `ChainPositionTable`. `point3_on(d, side)` reads a join from either side,
  `jet3_on` returns the point with the first and second derivatives (the
  plan's from the chain table, the profile's and the pivot's in closed form;
  over an intrinsic plan the curve's own, bit for bit) and `jet_errors`
  bounds how far the three can be from the exact ones.

### Changed

- `chain::chain_certifies` is `false` for a chain with a parametric piece
  other than a line, a circle, an ellipse or a B-spline (a sinusoid or a
  polyline, #438): no certified arc length exists to charge its evaluated
  ends against, so `flatten2` no longer claims such a chain.
- `bound::certifies_flattening3` claims an elevated curve over a chain plan
  again, exactly where `chain_certifies` does (#438; 0.3.21 refused it, #393,
  because its chord bound under-reported the evaluated ends).

### Fixed

- `chain::chain_chord_bound`, `bound::chord_bound2` over a chain and
  `bound::chord_bound3` of an elevated or banked curve over a chain plan
  bound the distance to the chord of the *evaluated* ends (#438): the
  exact-chord bound plus the larger distance of an evaluated end from a
  certified `ChainPositionTable` point, the lower end read as the piece that
  starts there, the upper end as the piece that ends there. They reported
  only the exact chord: 1.95e-5 over `[116.4375, 116.5625]` of a chain of a
  line and `k = 0.01 sin(50 s)`, where the exact curve lies 2.835e-3 from
  the chord of the evaluated ends, and 0 for a point span whose evaluated
  point is 1.4e-2 off; a parametric piece that starts off the end of the
  one before it (up to `PIECE_FRAME_TOLERANCE`) is charged its jump.
- `curve::flatten2` and `flatten3` no longer accept a span of a claimed
  family (`certifies_flattening2/3`) whose chord bound is `None` on its
  sagitta alone (#438): the span is refined and, at the depth limit,
  refused with `BudgetExceeded`. A chain under a stretched start frame
  (stretch 2 or 4) had its table refuse reads near its own bound, because a
  rounding allowance grew with the square of the stretch; the resulting
  `None` bounds passed as proven and the polyline lay 3.9e-3 from the curve
  at a 3e-3 tolerance.

## [0.3.21] - 2026-11-13

### Added

- `bound::chord_bound2` bounds `Curve2::Lifted` pcurves (#414): a space
  curve read in a surface's parameters, `S(p(t)) = c(t)`. The implicit
  function theorem, with a certified separation of the surface's
  parameters over a box grown about the evaluated ends, bounds the pcurve's
  speed and bend per piece of the span (`J p' = c'`, `J p'' = c'' -
  H[p', p']`, `|J w| >= sigma |D w|`); each evaluated end carries the
  outward-rounded residual of its image against the space curve over the
  separation. The space curve's own derivative bounds come from
  `curve_derivative_bounds3`, or through the carrier for ruled and torus
  sections and a cell of an implicit section. Analytic carriers (planes,
  cylinders, cones, spheres, tori) and the sections of two surfaces read on
  either of them (the same continuation on the four-dimensional system of
  the section, boxes clamped to a B-spline's knot domain) are covered. A
  pole, an apex, a fold, a B-spline crease, a guide that could change the
  turn inside a piece, a space curve without derivative bounds and a
  B-spline carrier outside a pair section are refused (`None`). Over a
  curved carrier the bound adds the magnitudes of `c''` and of the
  carrier's curvature along `p'`, which nearly cancel for a curve that
  hugs it, so it is sound but not tight there. The mesh compiler samples
  pcurve edges at uniform spans, ignoring their breaks, and so still
  reports such trims unbounded until it cuts at them (#436).
- `bound::chord_bound2` bounds `Curve2::Intrinsic` between the evaluated
  ends (#414): the law's bound plus the larger distance of an evaluated
  end from a certified `IntrinsicPositionTable` point, with that point's
  own error. `chain_chord_bound` does not carry that error for the
  evaluated ends of the pieces of a chain yet (#438).
- `bound::SurfaceBoundOracle::for_carrier` (#414): the derivative bounds
  of the surface a curve lies on (`axiolid_curve::Carrier`, a general ruled
  carrier included), and `SurfaceBoundOracle::separation` with
  `ParameterSeparation`: a certified `sigma` with `|S(x) - S(y)| >= sigma
  |D (x - y)|` over a parameter box, by Weyl's perturbation from the box
  centre, or `None` at a pole, an apex, a fold, a box too wide or a
  B-spline crease.
- `bound::ElevatedPositionTable` (#393): certified points of an elevated or
  banked curve over an intrinsic plan in plan distance, the plan's from an
  `IntrinsicPositionTable`, the height and the pivot in closed form, each
  point with a bound on its distance from the exact one. `None` for a chain
  plan (`TODO(#438)`), an intrinsic profile, a held-rail cant, or an end
  past the plan.
- `bound::IntrinsicPositionTable::max_error` (#393): one certified bound on
  the error of every point the table returns.
- `station::FrameLaw` bounds and charges a banked curve over an intrinsic
  plan (#396): the roll bounded from its cant law, each frame read compared
  with the exact rolled section (point from the position table plus the
  height and the pivot, axes from the heading and the roll), so the
  station, placement and fold paths decide it where they reported it
  unbounded. A held-rail cant and a banked curve over a chain plan stay
  unbounded by name (`TODO(#394)`).

### Changed

- `bound::chord_bound2` bounds the distance to the chord of the
  *evaluated* ends (#414). That differs from the exact chord only for the
  families whose evaluation is an estimate, which carry the difference:
  lifted pcurves and intrinsic curves.
- `bound::chord_bound2` of a point span (`a == b`) of a lifted or an
  intrinsic pcurve is the evaluated point's own certified error, no longer
  zero, and `None` where the curve has no bound (#414).
- `curve::flatten2` accepts a span of a lifted or an intrinsic pcurve only
  when its certified chord bound is within the tolerance too (#414), where
  it relied on the midpoint sagitta alone; `certifies_flattening2` still
  names neither family, whose bounds are not tight on a curved carrier.
- `bound::continuity_breaks2` and `continuity_breaks3` name the cell joins
  of an implicit section and the interior nodes of a pair section (#414),
  where its parameter rate changes; a lifted pcurve breaks where its space
  curve does. A span across one is refused by `chord_bound2`, as across a
  B-spline knot.

### Fixed

- `bound::chord_bound3` of an elevated or banked curve over an intrinsic
  plan bounds the distance to the chord of the *evaluated* ends (#393), as
  `chord_bound2` does for the plan itself: the exact-chord bound plus the
  larger distance of an evaluated end from a certified table point. It
  reported only the exact chord, 1.95e-5 on a plan with a curvature
  `0.01 sin(50 s)` over `[96.4375, 96.5625]`, where the exact curve lies
  2.83e-3 from the chord of the evaluated ends (the plan point is 1.4e-2
  off at 96.5; `TODO(#480)`). The bound of a point span (`a == b`) is that
  distance. A chain plan is unchanged (`TODO(#438)`), and so is an
  intrinsic profile, which `certifies_flattening3` does not claim.
- `bound::certifies_flattening3` no longer claims an elevated curve over a
  chain plan (#393, `TODO(#438)`): the exact-chord bound of
  `chord_bound3` under-reports the evaluated ends there (1.95e-5 against
  2.8e-3 on a chain of a line and `k = 0.01 sin 50 s`), so `flatten3` and
  the callers that trust the claim no longer take it as a certificate.

## [0.3.20] - 2026-11-03

### Added

- `StationPiece::native_span`, `CompositeBasis::distance_interval_at` and
  `CompositeBasis::end_points` (#424): the native parameters the kernel
  reads at a piece's start and end measures (so a graph compiler cutting a
  composite flattens each piece between the parameters a station reads),
  a certified interval for the length from the composite's start to the
  point read at a distance (a point where every length is stored data), and
  the points read at distance `0` and at the length.

- `FrameLaw::bend` and `BendBounds` (#361): certified bounds, over a
  seam-free span, of the coefficients of the signed bend of a section frame
  law, `O'.N`, `L.N'` and `U.N'` (`N` the frame's tangent), in the section
  and the plan reading. A section point moves along the plane normal at
  `O'.N + long' - a L.N' - b U.N'`, so a caller can tell where the section
  planes stop advancing (a fold). Closed-form frames only: a line, a circle,
  a polyline's segment, an elevated or banked curve over a line or a
  circle, and an intrinsic curve; frames read by quadrature and every frame
  without bounds have no bend (`None`). `FrameLawBounds::forward` bounds
  `O'.N` from below for every frame with bounds. `FrameLaw::has_bend` tells a frame with a
  closed-form bend, which a narrower span bounds, from one without.
- `station::FrameLaw::error_at` and `StationFrameError` (#405): how far
  the frame read at ONE station lies from the exact frame law's, its point
  and each axis, for a part placed at a station on a curved basis. A frame
  read in closed form (a circle, a polyline, an elevated or banked curve
  over a line or a circle) is charged its rounding, an intrinsic curve's is
  compared with the exact one, and a distance resolved by the arc-length
  inverse, or after joints measured by quadrature, carries the exact frame
  to the one read through the derivative bounds. `None` for a frame read by
  quadrature, a piece placed inexactly, a station within the resolution of
  a seam it is not on, and every family `FrameLaw::bounds` leaves
  unbounded.

- `FrameLaw::atomic_placed` (#408): `FrameLaw::atomic` for a curve whose
  placement may be inexact.
- `FrameLaw::with_placements_read_as_exact` (#408): bounds the frames of a
  piece placed inexactly as read, to decide what depends on them alone (a
  fold of the section planes); `error_at` stays `None` for such a piece.

- `bound::chord_bound2` bounds `Curve2::QuadraticGraph` and
  `Curve2::AngleGraph` pcurves (#414), which it left unbounded. The root
  `w(t)` of `F(t, w) = 0` has `w'' = -(F_tt + 2 F_tw w' + F_ww w'^2) / F_w`;
  interval enclosures of `F`'s partials (outward-rounded, from enclosed
  trigonometric coefficients) over the span by a certified height range
  bound it, on pieces of the span, and `None` is returned where the root
  may be undefined on the span or `F_w` is not bounded away from zero (a
  branch end nearby). Each computed end carries a certified root (a sign
  change of `F` in outward-rounded intervals), and an angle graph whose
  height box reaches the `+-pi` cut of `AngleGraph2::angle` is refused.
  Lifted pcurves (`Curve2::Lifted`) and `Curve2::Intrinsic` stay unbounded
  by `chord_bound2`; #414 remains open for them.

### Fixed

- `FrameLaw::bounds`, `bend`, `has_bend` and `error_at` read the placement's
  exactness (#408): a piece placed in a frame that is not exact (a curve
  placed at a station on an arc) has no bounds, where its frames were
  certified against the read placement rather than the exact one.

## [0.3.19] - 2026-11-03

### Fixed

- `IntrinsicPositions` (#317) now charges the heading's rounding of a
  harmonic term of a curvature law (`Sinusoid`, `Composite`) on its own,
  `8 eps |A/w| (2 + |p| + |w| L)` per harmonic: the closed-form heading
  `-(A/w)(cos(w s + p) - cos p)` cancels, so for a slow or strongly phased
  harmonic its rounding is far above the `64 eps (1 + K L)` charged before,
  and a point could lie past its certified error.

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the

- `bound::IntrinsicPositionTable` and `MAX_TABLE_PANELS` (#361): certified,
  random-access positions of an intrinsic curve (2D, or a planar space
  curve) over `[0, end]`. The composite two-point Gauss-Legendre rule on
  the closed-form tangent has the remainder `w^5 / 4320 |f''''|`, with
  `|f''''| <= sup|k'''| + 4 sup|k| sup|k''| + 3 sup k'^2 + 6 sup k^2 sup|k'|
  + sup k^4` per seam-free piece, so any curvature law with closed-form
  bounds of `k` to `k'''` qualifies. Checkpoints every 64 panels make any
  read cost at most 64 panels and independent of the order of reads, where
  `IntrinsicPositions` (midpoint rule) marches forward and restarts on a
  backward read.
- `FrameLaw` bounds the frames of sections at stations along intrinsic
  curves (#361): a 2D intrinsic curve, a level planar intrinsic space curve
  and an elevated curve over an intrinsic plan (a gradient curve over
  lines, arcs and clothoids). The derivative bounds are the curvature
  law's closed-form suprema (`|T'| <= sup|k|`, `|T''| <= sup|k'| + sup
  k^2`, composed with the profile in plan distance), and each frame read
  is compared with the exact one (point from an `IntrinsicPositionTable`,
  axes from the closed-form heading) into `point_error` and `axis_error`.
  `piece_frame_bounds` still returns `None` for every intrinsic curve.
  Still unbounded: chains, banked curves over intrinsic or chain plans,
  intrinsic space curves with torsion or tilted, and curves with a stretched
  or skewed start frame.

## [0.3.18] - 2026-10-28

### Changed

- The licence is now `MPL-2.0 OR LicenseRef-Commercial` (was `MPL-2.0`):
  a commercial licence is available from the copyright holder
  (`LICENSE-COMMERCIAL`, ADR 0089, #358).
- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

## [0.3.17] - 2026-10-18

### Added

- Chord bounds for constant offsets and intrinsic curves (#317), in
  `bound`: `offset_point2`, `offset_point3`, `offset_chord_bound2` and
  `offset_chord_bound3` evaluate and bound the offset `B + d u` of a curve
  at its basis's parameter (`u` the left normal in 2D, `normalise(V x
  B')` in 3D), `sup |P''|` from the basis's derivative suprema through the
  unit-vector rule `station::certify` uses for offset lengths (#294,
  #307), refusing a span across a break of the basis's `C^2` continuity;
  `intrinsic_chord_bound2`, `intrinsic_chord_bound3` and
  `intrinsic_derivative_bounds2` bound an intrinsic curve from its
  curvature law (`|c''| = |k|` at unit speed, times the start frame's
  stretch), the chord bound across seams of a piecewise law.
  `IntrinsicPositions` reads an intrinsic curve's points (2D, a planar 3D
  one in its start plane, and a 2D one's left offset) with a certified
  error: the unit tangent of the closed-form heading integrated by the
  composite midpoint rule, its remainder `w^3 / 24 (|k'| + k^2)` per panel
  from the law's bounds, panels split at seams, plus the heading's, the
  sums' and the placement's rounding; `MAX_POSITION_PANELS` caps the work.
  `certifies_flattening2` and `certifies_flattening3` are unchanged.
- `station::FrameLaw` (#316, ADR 0082 amendment): certified frame-law
  bounds along an atomic curve or a `CompositeBasis`
  (`CompositeBasis::frame_law`), including pieces whose frames are read by
  quadrature, which `piece_frame_bounds` leaves unbounded: an ellipse, a
  B-spline, and an offset beside a line, a circle, an ellipse or a
  B-spline (constant, or by distances). Each is bounded against its exact
  frame law, the curve the length certificates measure, at its true arc
  length: every read frame is compared at its native parameter with the
  exact one, known in closed form to a certified error; the true arc
  length to it is bounded by chord panels over the piece, measured once;
  and over a span the law is bounded in its own arc length from the
  certified suprema of `|P''|` and `|P'''|` (the base's `|B''|` to
  `|B''''|` beside an offset, and the frame's unit vectors). A piece after
  joints measured by quadrature adds its start's distance from the
  certified joint to the measure. Intrinsic curves, chains, offsets beside
  them or beside elevated and banked curves, skewed circles, steep
  tangents, curves read by quadrature placed in a frame that tilts `+Z`,
  and placed offset pieces stay unbounded (`None`).
- `FrameLawBounds::point_error` and `FrameLawBounds::axis_error`: how far
  a read frame's point and axes may lie from the exact frame law's, zero
  where the frame is read in closed form.

## [0.3.16] - 2026-10-14

### Added

- Certified lengths of offsets beside a planar 3D intrinsic curve (#302,
  ADR 0082 amendment), which `station::certify` refused naming
  `UNCERTIFIED_LENGTH` for every `Curve3::Intrinsic`. One whose torsion
  law is identically zero (`Intrinsic3::is_planar`, a structural test on
  the stored law) and whose start tangent and normal have no `z`
  component (compared with `0.0`) is a 2D intrinsic curve lifted to a
  level plane: its offsets are certified by the midpoint rule on their
  speed in closed form, as beside a 2D intrinsic curve, measured in 3D.
  So the joints of a path of offsets beside a stand-alone composite with
  a clothoid lowered to 3D are certified. A torsion law not identically
  zero and a tilted plane are still refused by name; the message of
  `UNCERTIFIED_LENGTH` now says so.

## [0.3.15] - 2026-10-14

### Added

- Certified lengths of offsets by distances along an ellipse or a
  B-spline (#307, ADR 0082 amendment), which `station::certify` refused
  naming `UNCERTIFIED_LENGTH`. The law runs in the base's arc length, a
  quadrature, so the base is measured by chords first and the law at a
  native parameter is read through that certified length, a sub-panel to
  the point included; the measured curve is the offset whose law runs
  linearly in the base's true arc length between the points the kernel
  reads as the piece's ends, and a point's error from the table is
  carried by the chain of chords like rounding. `P''` and `P'''` are
  bounded from the base's derivative suprema to `|B''''|` and the law's
  derivatives along the base. So the windowed stations of an offset by
  distances beside an ellipse (openbimrs/ifc#443) resolve.

### Changed

- Certified chord panels are refined adaptively, the widest first, until
  their widths sum to an eighth of the tolerance, instead of each being
  halved until within a uniform share (#307); the midpoint rule beside
  plan-parameterised bases too. Each chord panel bounds its deficit from
  both sides through the velocity across the chord: with `|P''|` alone,
  `M2^2 h^3 / 12` over the speed (three times tighter than the turning
  bound, kept as a ceiling), and with `|P'''|` and the panel's own
  velocities to within `h^4`, so an ellipse, a B-spline and their offsets
  certify to `1e-8` relative and below within the unchanged budget of
  `MAX_CERTIFIED_PANELS`. A station 30 along the deck's offset certifies
  at a `1e-5` window's `1e-8` (refused before), and every
  interval the existing tests certify is narrower than before (by up to
  four times).
- `UNCERTIFIED_LENGTH` no longer names an offset by distances along an
  ellipse or a B-spline.

## [0.3.14] - 2026-10-13

### Added

- `station::piece_frame_bounds`, `FrameLawBounds` and `FrameReading`
  (#247, ADR 0082 amendment): certified suprema of the first two
  derivatives, in station distance, of a station piece's basis point and
  section (or plan) frame over a span crossing no seam, for lines,
  polylines, orthonormal circles, and elevated and banked curves with a
  line or circle plan and a closed-form profile (a banked curve's roll
  bounded through its cant law), reversed and placed pieces included; with
  the slack of the arc-length inverse where the measure is read by it.
  `None` for every numerically framed family.

## [0.3.13] - 2026-10-13

### Added

- Joints near a window (#305, ADR 0082 amendment):
  `CompositeBasis::joint_intervals_within(around, window, tolerance)`, and
  `ReferenceCurveEvaluator::path_joint_distances_within` through it,
  returns the joints whose certified interval meets `[around - window,
  around + window]`, each bitwise as `joint_intervals` gives it (the same
  tolerance shares, summed in the same order). Every piece before the
  window is certified and its interval carried into the joints after it;
  no piece after the window is read, a joint being known past it once the
  certified lower end of the joint before it plus its piece's chord (the
  plan chord on a plan-measured piece) passes the window's end. So an
  uncertifiable piece (an offset by distances along a B-spline) after the
  window, or across its end far enough that its chord carries its own end
  past it, no longer refuses the query; one before the window, or within
  reach of it, refuses it naming `UNCERTIFIED_LENGTH`. The seam-snapping
  window's test of an interval against a window is
  `DistanceInterval::meets`, shared with it.

- Curve-path piece bounds at a parameter or a point (#304, ADR 0082
  amendment): `StationPiece::from_path_piece`, and so
  `CompositeBasis::from_path` and every `path_*` query of
  `ReferenceCurveEvaluator`, resolves a `PathPiece::start_bound` or
  `end_bound`. A point is resolved to the one parameter naming it
  (`StationCurve::parameter_at_bound`, module `station::path_bound`): in
  closed form on a line, a circle or an ellipse, by projection onto each
  segment of a polyline, by sampling and Newton on a B-spline, within the
  joint tolerance (`point_bound_tolerance`); a point off the curve, one
  several parameters name (a self-crossing, a closed polyline's or
  B-spline's seam) and one on a curve it does not invert are refused by
  name (`PATH_POINT_OFF_CURVE`, `PATH_POINT_AMBIGUOUS`,
  `POINT_BOUND_UNSUPPORTED`). A parameter is resolved to the measure
  `StationPiece::between_parameters` reads; a piece bounded at both ends IS
  that piece, a closed conic's span running round as a graph trim in its
  sense does, so it reads bitwise as the path `station::curve_path`
  flattens such a trim into, and its joints are certified by
  `joint_intervals` as before. An end both open and bounded is refused.

## [0.3.12] - 2026-10-12

### Added

- Open curve-path ends (#298, ADR 0082 amendment):
  `StationPiece::from_path_piece`, and so `CompositeBasis::from_path` and
  every `path_*` query of `ReferenceCurveEvaluator`, resolves a piece
  whose `open_end` is set to the curve's end by this evaluator's own
  length, the end `StationPiece::whole` reads: a line's parameter domain,
  a length read from stored data exactly, otherwise the numerical
  estimate (a B-spline's or an ellipse's arc length, an offset's own
  table). An open path therefore reads bitwise as the stated path holding
  those lengths (`CompositeBasis::path` hands it back), which is the path
  a graph compiler flattens; `path_joint_distances` certifies where its
  joints truly fall. Stated spans are checked as before.

## [0.3.11] - 2026-10-10

### Added

- Certified piece lengths and joint distances (#294, ADR 0082
  amendment): `station::certify`, and `CompositeBasis::joint_intervals`,
  one `DistanceInterval` per interior joint containing its true distance,
  no wider than the tolerance asked. A length read from stored data is a
  point; an ellipse's, a B-spline's and every numerical offset's is
  bounded from both sides. Where the measured curve is evaluated in closed
  form at its native parameter (a line, a circle, an ellipse or a
  B-spline, and any offset of one), by chords and turning: a chord is a
  lower bound, and with `M` a certified bound on `|P''|` (from
  `bound::curve_derivative_bounds*` and the frame's unit-vector
  derivatives) every tangent on a panel lies within `h M / (2 m)` of the
  midpoint's, `m = |P'(mid)| - h M / 2`, so the arc is at most the chord
  over the cosine of that; the points' rounding is bounded once for the
  whole chain of chords. Beside a base parameterised by its plan arc
  length with a curvature law (an intrinsic curve or a chain, the plan of
  an elevated curve), by the midpoint rule on the offset's speed in
  closed form, within `h^3 / 24 sup |f''|` from suprema of the curvature
  law's and the profile's derivatives. Uncertifiable lengths are refused
  by a typed `UnsupportedInput` naming `UNCERTIFIED_LENGTH` (an offset of
  a banked or 3D intrinsic curve, of a chain's parametric piece or beside
  an intrinsic profile in a leaning frame; an offset by distances along an
  ellipse or a B-spline; a 3D offset direction that is not vertical beside
  a plan-measured or intrinsic base; a base placed in a tilted frame; a
  skewed frame), a tolerance the rounding already exceeds likewise, and a
  panel budget (`MAX_CERTIFIED_PANELS`) as `BudgetExceeded`.
- `ReferenceCurveEvaluator::path_joint_distances` answers with
  `CompositeBasis::joint_intervals`.
- Seam-snapping windows (#294): `station::window`, with
  `snapped_distance2`, `snapped_distance3` and
  `CompositeBasis::snapped_distance`: the distance a station within its
  window of exactly one seam whose frame may jump is read at (that seam's
  own), using certified intervals where a seam's distance is numerical
  (to `WINDOW_CERTIFICATION` of the window); a window holding two seams is
  refused naming `SEAM_WINDOW_AMBIGUOUS`, one with a seam straddling its
  edge naming `SEAM_WINDOW_STRADDLED`, a negative or non-finite window as
  invalid input. A window of `0` reads the distance as it is.

## [0.3.10] - 2026-10-10

### Added

- `surface::invert` (and so `locate`) and `surface::jet` take an
  elliptical cylinder (#287): the angle is that of the section
  coordinates over the semi-axes, the inverse of `evaluate`'s affine
  image of the circle. They were refused as unsupported. `project` still
  refuses it: the closest point on an ellipse has no closed form.

- `ReferenceCurveEvaluator` reads curve paths (#290, ADR 0082 amendment):
  the contract's `path_*` queries build `CompositeBasis::from_path` and
  answer with `CompositeBasis::section_on` for the same side, so a frame
  through the contract on a curve relation equals the same station lowered
  as geometry, bitwise against `+Z`; against another reference up the
  reference-up frame of the section's point and tangent (a banked piece
  refused there by name). A native parameter along a path is refused by
  name; the convention and exactness are the composite's.
- `CompositeBasis::from_path` (the path's curves borrowed, each piece
  checked against its curve, then measured as `CompositeBasis::new` does)
  and `CompositeBasis::path`; `StationPiece::from_path_piece`,
  `StationCurve::from_path_curve`, and `From<StationPiece>` /
  `From<StationCurve>` for `PathPiece` / `PathCurve` (the curve copied).
- Offsets as station bases (#289, ADR 0082 amendment): `station::offset`,
  with `StationOffset` (an offset of one base piece by an `OffsetLaw`,
  measured in its own length: arc length, or its own plan length beside an
  elevated or banked curve), `StationCurve::Offset` (appended last),
  `StationPiece::offset` and `offset_pieces` (one offset piece per span of
  the base between seams, so every seam and joint of the base, and every
  break of a by-distances law, is a joint of the offset). A constant offset
  of a line is a line (frame exact), of a circle a circle of radius
  `r - a` (length in closed form); every other offset is read numerically
  to `OFFSET_TOLERANCE` and never claimed exact. A collapse, a cusp or
  reversal (`CUSP_TOLERANCE`), a self-crossing in a horizontal plane, an
  offset of an offset and a base span across a seam are refused by name,
  as is an offset across a corner of its base, where its two sides do not
  meet. `CompositeBasis` (and so `from_path` and the reference provider's
  `path_*` queries) reads offset pieces, building each one's measure table
  once.

## [0.3.9] - 2026-10-09

### Added

- `ReferenceCurveEvaluator` reads a seam side (#286, ADR 0082
  amendment): `point_at_on`, `tangent_at_on` and `frame_at_on` answer a
  measure ON a seam by the station rule (within `ARC_LENGTH_TOLERANCE *
  max(1, s)`, for both sides) with `station_section3_on`, so a placement
  framed through the contract agrees with the same station lowered as
  geometry; the frame is built against the evaluator's reference up, and
  a banked curve's against `+Z` only, as side-lessly. Off a seam both
  sides are the side-less answer. A distance is located in the provider's
  convention, as is an elevated or banked curve's native parameter; the
  incoming side at a polyline's or a B-spline's native parameter is
  refused by a typed `UnsupportedInput`.
- Banked curves rotating about a held rail (#279, ADR 0081 amendment):
  a pivot piece `CantForm::AboutRail` is evaluated from the cant law,
  point, tangent and section alike. `banked_second_derivative` adds
  `e'' = s D'' / 2`, for an angle piece
  `s (b / 2) (cos(psi) psi'' - sin(psi) psi'^2)`.
  `banked_derivative_bounds` and `banked_chord_bound` take half the
  cant's bounds there, for a Viennese bend `(b / 2) P_1`,
  `(b / 2)(P_2 + P_1^2)` and `(b / 2)(P_3 + 3 P_1 P_2 + P_1^3)` with
  `P_k` the bend's exact derivative suprema over the span (its ends and
  critical points), so `flatten3` and the sweep certification carry
  over. `banked_breaks` and `grade_corners3` name the cant's seams inside
  a held-rail piece as the point path's. A cant law with a held-rail
  piece is refused by name.

## [0.3.8] - 2026-10-09

### Added

- Composite station bases (#285, ADR 0082 amendment), in
  `station::composite`: `CompositeBasis` measures stations along
  `StationPiece`s -- spans of atomic 2D or 3D curves (`StationCurve`)
  between two distances in the curve's station measure, reversed or
  carried by a rigid placement -- laid end to end. The distance runs
  through the pieces in their common convention (plan distance when
  every piece is an elevated or banked curve, arc length when none is;
  mixed pieces refused by name); consecutive pieces must meet within
  `JOINT_TOLERANCE` (relative), a gap and an undeclared reversed piece
  refused by name; every joint is a seam read by the #263 rule
  (`section_on` with a `SeamSide`); `seams` / `exact_seams` list the
  joints and each piece's own seams; `frame_is_exact_at` claims an exact
  frame only where every piece up to the one read is an exactly placed
  line; `pieces_between` clips the pieces a trim of the composite keeps.
- `SectionFrame::carried`: the frame a station on a curve placed by a
  rigid motion has -- the source's moved where the motion keeps `+Z`
  (within the new `KEEPS_UP_TOLERANCE`), the placed curve's own
  reference-up frame of the moved point and tangent where it tilts `+Z`
  on an arc-length-measured source; an elevated or banked source so
  placed is refused by a typed `UnsupportedInput`.
- `station::DistanceConvention`, the curve-evaluation contract's
  convention re-exported so a caller can name a basis's measure.

## [0.3.7] - 2026-10-09

### Added

- Placing at a station (#264, ADR 0082 amendment):
  `SectionFrame::placement` is the rigid motion taking local `x`, `y`,
  `z` onto the tangent, the left lateral and up and the origin onto the
  point (a linear placement's reading, not the provider layout of
  `SectionFrame::frame`); `SectionFrame::moved` carries a frame by a
  rigid motion; `station_frame_is_exact2` / `station_frame_is_exact3`
  say whether a station frame is exact (a line only: every other family
  reads its distance by the arc-length inverse or its point by
  quadrature).

- Seams of a station's basis curve (#263, ADR 0082 amendment), in
  `station::seam`: `station_seams2` / `station_seams3` list where two
  pieces of a curve meet -- a polyline's vertices at the running sum of
  its segment lengths, a B-spline's corner knots (multiplicity at least
  its degree; by quadrature, flagged not exact), an intrinsic curve's and
  a chain's law seams and joins (smooth), an elevated curve's plan and
  profile seams, a banked curve's cant and pivot seams -- as
  `StationSeam { distance, parameter, smooth, exact }`, without
  evaluating the curve; `exact_station_seams2` / `exact_station_seams3`
  refuse an inexact seam with a typed `UnsupportedInput`.
- `station_section2_on` / `station_section3_on`: a station within the
  arc-length tolerance of a seam that is not smooth is read at the seam
  from the piece the `SeamSide` names, the incoming one as the curve
  truncated at the seam (a polyline's previous segment, a B-spline's
  previous span, a profile and cant and pivot law cut there).
- `Mitre`: the plane a run of sections crossing a seam stands in, normal
  to the bisector of the two tangents; `Mitre::between` is `None` within
  `SEAM_TANGENT_TOLERANCE` and refuses a near reversal (`MITRE_TOLERANCE`
  on the cosine of half the turn) and a seam whose sides do not share
  their point by name; `Mitre::place` projects a section point placed in
  each side's frame along that side's tangent onto the plane.

### Changed

- `station_section2` / `station_section3` read a station on a seam (within
  `ARC_LENGTH_TOLERANCE * max(1, s)`) at the seam itself, from the piece
  starting there. On a polyline or a B-spline the arc-length inverse could
  previously land a hair either side of the vertex, and so either frame.

## [0.3.6] - 2026-10-04

### Added

- Elevated curves through the generic 3D curve functions (#252):
  `curve::evaluate3`, `derivative3`, `second_derivative3` and `domain3`
  read a `Curve3::Elevated` by PLAN distance (ADR 0082, like `Banked3`):
  the derivative is `(p', grade)`, not unit, the second `(k n, z'')`,
  the domain `[0, L]` over the plan's length (unbounded for a line plan,
  a full turn for a circle); `second_derivative3` also reads a
  `Curve3::Banked` (`banked::banked_second_derivative`, the pivot's `e''`
  added).
- `elevated` module (#252): `elevated_derivative`,
  `elevated_second_derivative`, `elevated_span`, and the certified
  `elevated_chord_bound` -- `sqrt(P^2 + Z^2)`, the plan's Taylor chord
  bound `h^2/8 sup |k|` and the profile's `elevation_chord_bound` at
  equal plan distance, orthogonal parts composed in quadrature (the
  module documents the derivation and why the plan's own `chord_bound2`
  does not compose) -- with `banked_chord_bound`,
  `elevated_derivative_bounds` and `banked_derivative_bounds`
  (`sup |c'|, |c''|, |c'''|`, plan and profile combined per law, a
  chain's parametric piece through its own derivative suprema),
  `elevated_breaks`/`banked_breaks`, and `grade_corners3`, the seams
  across which the grade jumps, read from the laws on either side.
  `bound::chord_bound3`, `curve_derivative_bounds3`, `continuity_breaks3`
  and `certifies_flattening3` dispatch to them, so `flatten3` certifies an
  elevated curve over a certified plan with a closed-form profile.

### Changed

- `elevation`: an intrinsic reading carries its profile arc length, and
  `frenet`'s pointwise curvature-law value is shared crate-wide (#252);
  no public signature changed.

## [0.3.5] - 2026-10-03

### Added

- `station::SectionFrame::oriented` (#246, ADR 0082 amendment): turns a
  section frame by an explicit axis and reference direction given as
  components in that frame, `(tangent, lateral, up)` -- the axis becomes
  the exact up, the reference direction is orthonormalised against it
  (Gram-Schmidt, axis primary), the point stays -- and refuses a zero,
  non-finite or parallel pair by name (`station::ORIENTATION_TOLERANCE`).
- `bound::chord_bound2` bounds implicit curves (`Curve2::Implicit`, ADR
  0077) one cell at a time (#249), and `continuity_breaks2` names their
  cell joins. A regular cell's solved parameter is bounded through the
  implicit function theorem with interval bounds of the field's partials
  over the stretch's box (first and second order, the smaller kept); a
  bridge cell into a crossing by its cubic's Bezier control points. The
  deviation of a boolean whose exact result has traced pcurves (a hole
  through an I-beam's root fillets) can now be certified.

- `station` (#241, ADR 0082): `station_section2` and `station_section3`
  resolve a distance along a curve -- plan distance on an elevated or
  banked curve, arc length (through `arc_parameter`) on any other -- to a
  `SectionFrame`: the point, the unit tangent, the lateral axis to the
  left and `up = tangent x lateral`. A 2D curve is framed in `z = 0` with
  `+Z` up, a banked curve by its rolled section, every other 3D curve by
  the reference-up frame against `+Z` that `ReferenceCurveEvaluator`
  returns. `SectionFrame::place` applies offsets, `plan` gives the upright
  frame, `frame` the provider's layout (`x` tangent, `y` up, `z` right).
  `station_length2`/`station_length3` give the length a station is
  checked against; a negative, non-finite or too-long distance and a
  vertical tangent are refused by name.

## [0.3.4] - 2026-10-03

### Added

- `banked` (#240, ADR 0081): `banked_point`, `banked_derivative`,
  `banked_tangent` and `banked_section` evaluate a `Curve3::Banked` by plan
  distance. A `BankedSection` carries the rotation point, the unit tangent
  of the banked curve (its grade includes the pivot's rate), the lateral
  and up axes rolled about it, the cant, the nominal bank angle, the roll
  its convention gives, the pivot and the grade, with `frame()` and
  `rail_heads()`. Every refusal of the cant laws is passed on by name.
- `evaluate3`, `derivative3` and `domain3` take a banked curve, parameterised
  by plan distance over its cant law's span, so `flatten3` flattens it;
  `certifies_flattening3` reports it uncertified (midpoint sagitta, #232).
- `ReferenceCurveEvaluator` measures a banked curve in plan distance, and
  its `frame_at` returns the curve's section frame. An evaluator built
  against a reference up other than `+Z` refuses a banked curve, whose cant
  is measured against `+Z`.
- `elevation` (#238): `elevation_height` and `elevation_grade` read every
  elevation law, alone or inside a piecewise one. Closed forms go through
  `ElevationLaw::height_at`/`grade_at`; an intrinsic (clothoid) profile is
  integrated with `intrinsic_point` and its plan distance inverted by a
  bracketed Newton solve to `INVERSION_TOLERANCE * max(1, d)`, after
  certifying that the profile stays below vertical over the bracket, so a
  profile that turns vertical is refused rather than read on a branch
  where plan distance runs backwards. Against a 50-digit reference a
  150 m clothoid agrees to 4e-15 m in height.
- `elevation_chord_bound`: a certified bound on how far an elevation law
  strays from the chord of its heights over a span, `h^2/8 sup|z''|` with
  `z'' = k / cos^3 t`, for polynomials, circular arcs and intrinsic
  profiles; `None` across a piecewise seam, outside a law's domain, or for
  a family it does not bound.

- `arc_parameter` (#239): `arc_length2`/`arc_length3` (signed arc length
  between two parameters of any evaluable curve) and
  `parameter_at_arc_length2`/`parameter_at_arc_length3` (the parameter at
  a signed arc length from a start parameter). Adaptive 8-point
  Gauss-Legendre of the speed, split at knots and vertices, and a
  bracketed Newton root find, both to `ARC_LENGTH_TOLERANCE` (`1e-12`)
  relative to `max(1, length)`; lines, intrinsic curves and chains are
  exact. A length past the end of a bounded curve (named with the length
  available), a start outside the domain, non-finite input and a
  quadrature past `MAX_PANELS` are refused by name. Against the binomial
  series of a cubic parabola the inverse lands within `1e-13` relative.
- `chain` (#239): `chain_point` and `chain_tangent` evaluate a
  `Curve2::Chain` by arc length; `evaluate2`, `derivative2` and `domain2`
  take a chain, and an `Elevated3` over a chain evaluates by plan
  distance (`elevated_point`, `elevated_tangent`, `ReferenceCurveEvaluator`,
  and so `Curve3::Banked` over it). A piece longer than its curve, a
  parametric piece off its local frame by more than
  `PIECE_FRAME_TOLERANCE`, a malformed chain and a distance outside the
  chain are refused by name.
- Chains in the certified flattening (#232): `chord_bound2` bounds a span
  inside one piece (an intrinsic piece by `h^2/8` times a bound on its
  curvature law, a parametric piece by its curve's own chord bound between
  the parameters the span reads), `continuity_breaks2` names the joins,
  and `certifies_flattening2` accepts a chain whose intrinsic pieces have
  bounded laws and whose parametric pieces are certified families with no
  corner.

### Changed

- `elevated_point`, `elevated_tangent` and `banked_derivative` read the
  elevation through `elevation_height`/`elevation_grade`, so elevated and
  banked curves carry circular-arc and intrinsic profiles.

## [0.3.3] - 2026-10-03

### Added

- `bound` (#232): certified derivative and chord bounds.
  `chord_bound2`/`chord_bound3` bound how far a curve strays from the chord
  of a parameter span (exact sagitta for an arc of at most half a turn,
  `h^2/8 sup|c''|` otherwise, and for a rational B-spline the projective
  form `h^2/8 (|A''| + R|w''|) / w_min`, which carries no first-derivative
  terms); `curve_derivative_bounds2`/`3` bound `|c'|, |c''|, |c'''|` of
  lines, circles, ellipses, sinusoids and B-splines (rational too) from
  closed forms and derivative control polygons; `SurfaceBoundOracle`
  bounds the first and second partials of every elementary surface and of
  B-spline surfaces over a parameter box, with interpolation coefficients
  for linear interpolation over a triangle; `continuity_breaks2`/`3` name
  the knots where a curve may fail to be `C^k`; `certifies_flattening2`/`3`
  name the families whose flattening is certified.

### Changed

- `flatten2` and `flatten3` accept a span only when its certified chord
  bound is within the tolerance too, for every family `bound` covers
  (#232): the midpoint sagitta alone let an ellipse or a spline bulge past
  its chord either side of the midpoint. A B-spline is cut at its corner
  knots (multiplicity at least the degree) first, so a corner is kept as
  an exact vertex. Families without a bound keep the sagitta test.

## [0.3.2] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

## [0.3.1] - 2026-09-27

### Added

- Evaluation, derivatives and inversion of `Curve3::PairSection`. A
  `Curve2::Lifted` reading a pair section on one of its own B-spline
  surfaces takes that surface's parameters straight from the solve.
- `surface::locate`, `curve::locate2` and `curve::locate3`: parameters of
  a point, iterating where no closed form exists (B-spline surfaces and
  curves: seeded Newton, verified by the round trip). `invert`, `invert2`
  and `invert3` keep their closed-form-only contract.
- Evaluation, derivatives and inversion of `Curve2::Lifted`. An
  `ImplicitSection` on a B-spline carrier is inverted through the
  surface's `locate`.

- Evaluation, derivatives and inversion of `Curve2::Implicit` and
  `Curve3::ImplicitSection` (ADR 0077). `invert2` and `invert3` now also
  cover `QuadraticGraph`, `AngleGraph`, `RuledSection` and `TorusSection`,
  reading the angle off the point and trying whole turns.

- Evaluation, first and second derivatives of `Curve2::QuadraticGraph`,
  `Curve3::RuledSection`, `Curve2::AngleGraph` and `Curve3::TorusSection`
  (#119, ADR 0076); a parameter outside the graph's
  spans is refused, not extrapolated.

- `Curve2::Sinusoid` evaluation: point, first and second derivative, a
  one-turn domain, and exact inversion (the parameter is the point's first
  coordinate, then its height is checked) (ADR 0071).
