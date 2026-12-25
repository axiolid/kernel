# Changelog

All notable changes to this crate are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this crate adheres to [Semantic Versioning](https://semver.org/).
Pre-1.0: the minor version is the breaking-change slot, per Cargo's own
caret rule for `0.x` versions.

## [Unreleased]

## [0.3.19] - 2026-12-25

### Added

- `surface_contours`: where a viewer far away or at a point looks along a B-spline surface, every branch and
  closed loop, as curves on it (#569).
- `SurfaceRays`: many lines and points against one B-spline surface. `hits` gives crossings and touches with
  their parameters, `nearest` the nearest point with its normal (#569).

## [0.3.18] - 2026-12-24

### Added

- `coons_surface`, `gordon_surface` and `Plate`: surfaces in a boundary of two to four curves, over a
  network of curves, and as a thin plate through points and with slopes at its sides (#124).
- `compatible_curves3` gives curves one degree and one knot vector without changing them, and
  `loft_sections` lofts sections of unlike degrees and knots, rational ones too (#124).

### Fixed

- `loft_surface` took the first section's knots for all: with others of the same number the surface
  missed those sections. It refuses them now, and `loft_sections` lofts them (#124).

## [0.3.17] - 2026-12-24

### Added

- `CurveFitter`: least-squares curves open or closed, with a weight per point; `fit_within` meets a
  deviation with knots where the curve is farthest off (#150).
- `fit_surface_scattered`: a surface fitted to points in no order at given parameters, weighted and
  smoothed (#150).
- `FairCurve`: the plane curve through points with the least bending or the least variation of
  curvature, open or closed, as an `Intrinsic2` (#151).

### Fixed

- `fit_surface_grid` assigned the parameters of each way by the distances along the other. On a grid
  with unlike sides or spacings the surface missed its points or the fit was refused (#150).

## [0.3.16] - 2026-12-24

### Changed

- The certified queries of curves and surfaces take an internal knot whose multiplicity is the degree
  and one more, as composite profiles have, where the pieces meet there. They refused it (#209).
- `intersect_curve_surface_certified` certifies a root where a corner of the curve or a crease of the
  surface runs through it, once, and left it unresolved before. `intersect_surface_surface_certified`
  traces folded surfaces piece by piece (#209, ADR 0027).

### Fixed

- `intersect_curve_surface_certified` could certify a point off the surface as a root on its edge, and
  drop other roots of the box about a root on the edge (#209).

## [0.3.15] - 2026-12-23

### Changed

- The roots of a second field along a traced section are decided where it is flat: next to a
  crossing, or where a contact of high order lies a little off zero. They were refused as
  `ExactCurveRefusal::Undecided`, as were contacts of orders 7 and 8 on trigonometric fields
  (#451, ADR 0077).

## [0.3.14] - 2026-12-23

### Fixed

- `invert_surface_certified` and its periodic form name a point where every box that may hold the
  closest one lies within the parameter tolerance. A gap between such boxes was refused as
  `Ambiguous`, though a kept box need not hold a minimizer: points beside the collapsed edge of a
  patch were refused (#499).

## [0.3.13] - 2026-12-23

### Added

- `remove_knot2/3`, `reduce_degree2/3` and `reduce_surface_degree_u/v` take rational splines. They
  work in homogeneous coordinates, and refuse where a weight would not stay positive (#202).

### Changed

- The deviation `remove_knot2/3` and `reduce_degree2/3` report is a bound at every parameter, read
  off the control nets as for surfaces. It was the largest of 129 samples, which a curve can
  exceed between them. For a knot or a degree that carries shape it is a few times larger, so a
  tolerance just above the sampled deviation may now be refused (#202).

### Fixed

- `elevate_degree2/3`, `reduce_degree2/3` and their surface counterparts returned another curve
  for one whose ends are not clamped, and `bezier_segments2/3` end pieces that were not Bezier.
  They clamp it first (#202).
- `remove_knot2/3` and `remove_surface_knot_u/v` panicked at a knot outside the domain of a spline
  that is not clamped, and refuse it (#202).
- A spline broken at a knot of multiplicity `degree + 1` is refused where it was elevated,
  reduced or split into one with a wrong number of control points (#202).

## [0.3.12] - 2026-12-23

### Changed

- A plane along a plane's section of a cone or a cylinder is solved in closed form, as the
  line of the two planes on the carrier. Near a cone's apex the search along the curve took
  seconds and could end `Undecided`: planes a nanometre past an apex are now decided. A line
  that touches the carrier, and any root not certain to be on the stretch or off it, is
  searched for as before (#521).

### Fixed

- A section is reported to lie in a surface only where the surface's equation is within rounding
  of its own size along it. On a cone near flat the coefficients are the slope squared, and a
  section that crossed a wall 0.1 m on was `Contained` in it (#470).

## [0.3.11] - 2026-12-23

### Fixed

- The roots of a surface along a traced section are certified on its bridge
  cells, the last stretch into a crossing, as on the others. They were scanned
  by 64 samples, so a touch or a pair of close roots there could be missed. A
  root on the joint between a bridge and its neighbour is refused as
  `ExactCurveRefusal::Undecided` (#441).

## [0.3.10] - 2026-11-13

### Added

- `ExactCurveRefusal::Undecided`: the roots along a traced section could not
  all be isolated with their multiplicity (a contact of order above eight,
  one rounding hides, or the work budget ran out). It says nothing of
  whether the curve meets the surface (#427).

### Fixed

- A traced section against a surface that touches it at a higher order (a
  cylinder osculating the section, a plane tangent at its extreme) no longer
  hangs. Roots are certified with their multiplicity up to order 8, where the
  enclosures resolve it, by a Rolle chain on `det(grad F, grad H_j)`, the
  derivatives of the second field along the curve. Higher orders, contacts
  the enclosures cannot resolve (a flat stretch of a field next to crossings,
  often at orders 7 and 8 on trigonometric fields) and over-budget cases
  return `Undecided` instead of a guessed touch at the depth floor (#427).

## [0.3.9] - 2026-11-07

### Fixed

- A traced section against a surface that touches it reports the double root
  once, with multiplicity 2, instead of the root plus two spurious sign
  changes about 2.4e-8 either side: a stretch whose second derivative along
  the curve is enclosed away from zero is settled by a Rolle certificate
  before it is bisected (#397).

## [0.3.8] - 2026-11-03

### Added

- The package now ships `LICENSE` and `LICENSE-COMMERCIAL` (symlinks to the
  repository root), so the licence texts travel with the archive (#358).
- `Derivation::TorusMeridianCircles`: a plane containing a torus's axis
  meets it in the tube's two meridian circles, in closed form instead of a
  traced angle section (#382).

## [0.3.7] - 2026-10-28

### Changed

- The minimum supported Rust version is now 1.99 (was 1.88), and the
  workspace builds on Rust 1.99.1 (#349).

### Fixed

- `invert_surface_certified` and `invert_periodic_surface_certified` refuse
  an off-surface point as `OffSurface` once the certified lower bound
  exceeds the tolerance, where they returned `BudgetExceeded` from refining
  the retained boxes down to the parameter resolution (#320). Projection is
  unchanged.

## [0.3.6] - 2026-10-10

### Added

- `exact_surface_intersection` cuts an elliptical cylinder by a plane in
  closed form (#287): the ellipse its conjugate semi-diameters span (a
  circle where they are exactly perpendicular and equal), or one or two
  rulings for a plane along the axis, cased exactly
  (`Derivation::EllipticalCylinderPlaneSection`,
  `Derivation::EllipticalCylinderPlaneRulings`). It was a ruled section.
- Two cylinders, circular or elliptical, at least one elliptical, on
  exactly parallel axes meet in the rulings over the exactly isolated
  roots of a half-angle quartic
  (`Derivation::ParallelEllipticalCylinderRulings`, #287). The pair was
  refused.


## [0.3.5] - 2026-10-02

### Added

- `fit_curve3` and `fit_curve3_to_tolerance`: least-squares B-spline curve
  approximation to scattered points (#150, ledger B11), distinct from
  `interpolate_curve3`'s exact pass-through. Uniform, chord-length and
  centripetal parameterisation; knot placement by the Piegl and Tiller
  averaging formula for approximation (eq. 9.68); optional equality-
  constrained endpoint interpolation and a second-difference smoothing
  term; optional Newton parameter-correction passes. Solves go through
  `axiolid-numeric`'s QR-based least squares and equality-constrained
  least squares rather than normal equations. Every fit reports the
  achieved max and RMS deviation, computed by evaluating the result at
  the input points' own parameters, never estimated from the solver's
  algebraic residual. Refuses non-finite input, too few points for the
  requested degree or control count, coincident consecutive points under
  chord-length or centripetal parameterisation, invalid (zero) degree,
  and rank-deficient systems (reporting the numeric rank found and the
  rank required). `fit_curve3_to_tolerance` adds control points until the
  max deviation meets the caller's tolerance, refusing with
  `GeomError::BudgetExceeded` rather than returning a fit that silently
  misses it.
- `fit_surface_grid`: separable tensor-product B-spline surface
  approximation to a rectangular grid of points (#150, ledger B11): fits
  each row along `u` sharing one design matrix, then each column of the
  result along `v`, reusing the curve fit's solver and deviation
  reporting. Refuses ragged grids and the same input and rank failures as
  the curve fit, on either axis.

## [0.3.4] - 2026-09-28

### Changed

- The crates.io page is this crate's own `README.md`, with links to its
  API documentation, its reference page and the source (ADR 0078).

## [0.3.3] - 2026-09-28

### Changed

- Traced sections decide signs of analytic series fields with certified
  arithmetic where `f64` cannot (#181): exact zeros by a Laurent identity
  in the harmonics' common angle, point signs by fixed-point intervals at
  rising precision, and box signs by the Bernstein coefficients of a
  certified Taylor form. The tier answers only where the field is flat
  (along a line of contact or at a singular point), so ordinary sections
  trace exactly as before. Lines of contact that rounding hides over more
  than a twentieth of the window, refused as `Undecided` until now, are
  traced on analytic fields as on B-spline ones (ADR 0077).

## [0.3.2] - 2026-09-27

### Added

- Surface knot removal, degree change and iso-curves (#141):
  `remove_surface_knot_u`/`_v` remove a knot up to a requested number of
  times, keeping the surface within a tolerance, and report how many
  copies were removed with a deviation bound (`SurfaceKnotRemoval`). The
  bound comes from the control nets after inserting the knot back, so it
  holds everywhere, not only at samples; a knot that carries shape is left
  in place. `elevate_surface_degree_u`/`_v` raise a degree exactly.
  `reduce_surface_degree_u`/`_v` lower one within a tolerance
  (`BoundedSurface`), or refuse; rational surfaces are refused, as for
  curves. `iso_curve_at_u`/`_v` extract the exact iso-parameter curve.
  Rational surfaces are handled in homogeneous coordinates.

## [0.3.1] - 2026-09-27

### Added

- An exact tier for B-spline fields: signs at points and over boxes (and
  of derivatives) decided in dyadic Bernstein arithmetic, with no division,
  behind an interval filter, wherever `f64` rounding cannot decide. A
  B-spline field's trace excludes pieces, finds sides monotone, places
  roots and tells lines of contact apart on exact signs, so it has no
  precision limit: lines of contact of every order its degree allows are
  found (tested to `x^21`), their derivatives tried up to that degree.
  Series fields keep `f64`, split pieces below rounding, and refuse lines
  of contact rounding hides over more than a twentieth of the window.
- Surfaces tangent along a whole curve (a line of contact) are traced. A
  first or second derivative of the field crosses zero regularly on the
  line and is traced instead; its curves are kept where the field
  vanishes along them with its gradient, as crossing or touching by the
  field's sign across. The field is then traced with tubes about the
  lines left out, and branches running into a line are bridged to it at
  a vertex. Crossing lines are sections; touching lines add none.
  Derivatives of every order are tried (up to 16), the tubes sized to where
  the field clears its rounding; only lines rounding hides over more than
  a twentieth of the window stay `Undecided`.
- A trace trusts a value's sign only clear of its rounding, on a piece's
  sides and across it (it could certify cells along noise near high-order
  contact).
- Contact to higher order than a saddle (a singular Hessian: a tacnode,
  where two branches touch each other) is a vertex too. The ends are
  checked against the field's sign changes about the point, and a
  tacnode's bridges arrive along the Hessian's null direction. Tangency
  along a whole curve without crossing is touching; with crossing it is
  `ExactIntersectionRefusal::Undecided`, a new variant that also names an
  exhausted budget (both were `NotRegularCurve`, which now means touching
  only).
- A B-spline section tangent to a sub-patch edge (a knot line, a window's
  or a split's edge) is traced: the touching crossing, where no proof can
  exist, is found by damped Newton and seeds the curve; a regular crossing
  that cannot be proven is still refused.
- Faster traces near contact: singular points are sought as soon as a
  small piece is irregular, sides use the tighter of the direct and the
  mean-value bound and split their piece rather than search deep, and
  `SeriesField2::value` evaluates the value alone (bit for bit the same).
- Sections of two B-splines are certified. Every crossing of a sub-patch
  edge with the other sub-patch is isolated by Krawczyk's test on Bernstein
  enclosures of the surfaces and their partials, so every component is
  seeded; every chord of a traced curve is proven, by a parametric
  Krawczyk test over the chord's sweeping plane, to follow one arc (a
  chord that cannot be is halved, a curve that still cannot is re-traced
  with shorter steps, then refused). Patches are cut to the windows first,
  so a curve crossing a window inside one patch pair is found. B-spline
  curve/surface crossings use the same isolation.

- `spline_pair_intersection`: every component of the section of two
  B-spline surfaces within parameter windows, as `PairSection3` curves.
  Bezier sub-patch pairs are split until their normal cones are apart, so
  no closed loop hides in one; sub-patch edge crossings seed every
  component, and each is followed on both surfaces to the window's edge,
  where its last node is solved exactly. `exact_surface_intersection`
  returns it for two B-splines (`Derivation::PairTrace`).
- `exact_curve_surface_intersection` for a B-spline curve against a
  B-spline surface: hull pruning over the Bezier pieces of both, then
  Newton.

### Changed

- The trace separates the singular points it meets. An isolated point
  where the surfaces touch without crossing is dropped, with the boxes
  about it that rounding cannot decide. A trace that finds only such
  points answers `NotRegularCurve`, as the closed forms do for touching.
  Branches crossing at a saddle meet at a vertex: the pieces about the
  crossing that cannot be certified are dropped, and each of the four
  branch ends is joined to the crossing by a bridge cell (the cubic
  matching the branch's value and slope at its end and its tangent at the
  crossing). Rounding there is measured on the field's terms at the
  point, not its coefficients. Whole-turn
  windows start an irrational fraction of a radian past `-pi`, so a
  symmetric section's special points never sit on the window's edge.

### Added

- `section_curve_curve_intersection2` (B8, #119): lines, conics,
  sinusoids, quadratic and angle graphs and implicit curves meet each
  other, in any pairing. One piece is traced over its span and the other's
  defining field has its roots isolated along it; roots on a graph's other
  branch are filtered out.
- `section_curve_curve_intersection3` (B8): space curves of the section
  families meet where one crosses a surface the other lies on, kept within
  a tolerance.
- `extrema::minimum_distance` (B7, #119): the smallest distance between
  points, curve spans and surface patches of any analytic or B-spline
  family and traced sections, bracketed and certified, with witness points.
  It is a branch and bound whose lower bounds are exact image boxes and
  projections on the joining direction, in mean-value form so they close
  quadratically at a closest point.

- Sections of B-spline surfaces by planes, quadrics and tori (#119,
  ADR 0077). The analytic equation is read on the spline's rational Bezier
  patches as Bernstein polynomials (knot insertion, then Bernstein
  products) and traced with the same certified subdivision, clipped to the
  spline's domain. `implicit_surface_intersection` and
  `trace_section_pcurves` take a B-spline carrier.
- `exact_curve_surface_intersection` takes a B-spline surface for lines,
  circles and ellipses. The curve is written as the meeting of two
  analytic surfaces; the first is traced on the spline and the second's
  roots are found along it.

- A plane through a cone's apex cuts rays along the rulings of the
  modelled nappe (`Derivation::ConeApexRulings`, spans `[0, inf)`). It was
  refused before. A plane flatter than the cone meets it only at the apex
  (`NotRegularCurve`).
- Curve/surface intersection for the section families (B9, #119):
  `exact_curve_surface_intersection` takes an `ImplicitSection`, and
  `section_curve_surface_intersection` takes any ruled, torus or traced
  section over a span. Roots are isolated along the curve's cells with
  interval bounds. Parameters are `ExactCurveParameter::Certified`.
- `trace_section_pcurves`, `extract_stretch` and `implicit_view` give a
  section's implicit pcurve on any analytic face, cut out between given
  points, and a ruled or torus section as an implicit curve.

- Traced sections (#119, ADR 0077): `exact_surface_intersection` now
  builds a torus against a cylinder, elliptical cylinder, cone or torus off
  its axis (`Derivation::ImplicitTrace`). The section is found in the
  torus's parameters as every component of the other surface's equation,
  by certified subdivision into monotone cells. There is no marching, so no
  loop is missed for want of a small step. A singular point (surfaces
  touching where branches cross) is refused as `NotRegularCurve`.
  `implicit_surface_intersection` exposes it with an explicit window for
  any analytic pair, and `section_field_of` the field itself.

- `exact_surface_intersection` derives ruled quadric sections (#119,
  ADR 0076): a cylinder or elliptical cylinder against a plane, sphere,
  cylinder, elliptical cylinder or cone, and a cone against a plane, sphere
  or cone (on the modelled nappes, decided exactly), when no
  line, circle or ellipse applies -- pipe tees, off-axis sphere/cylinder
  junctions, oblique cone cuts, parabolas and hyperbolas. Which spans of
  angle carry the curve is decided by exact root isolation of the
  discriminant. `ExactIntersectionCurve` gains `spans` and `Derivation`
  gains `RuledQuadricSection`.
- `exact_surface_intersection` derives a ring torus's section by a plane or
  sphere off its axis (#119, ADR 0076) -- a pipe bend meeting a wall, a ball
  against a ring -- as `u(v)` solving `A(v) cos u + B(v) sin u = C(v)`,
  with spans and wrap points decided exactly
  (`Derivation::TorusAngleSection`).

- Exact intersection of analytic curves (#119): `exact_curve_surface_intersection`
  (line, circle or ellipse against plane, cylinder, elliptical cylinder, cone,
  sphere or torus) and `exact_curve_curve_intersection2`/`3` (lines, circles,
  ellipses). The equations become integer polynomials in the line parameter or
  the conic's half-angle parameter, solved with `axiolid-exact`: each hit, its
  multiplicity (2 = touching) and "the curve lies on the surface" are exact
  decisions, and a hit at a conic's half-angle singularity (`theta = pi`) is
  reported as `Antipode`. A cone counts only its modelled nappe; a line on the
  cone through its apex is refused as `PartialOverlap`. Points are rounded to
  `f64` for output only. B-spline operands stay on the certified tier.

### Fixed

- `exact_surface_intersection` decides tangent, parallel and perpendicular
  cases exactly (#119). In `f64` a plane exactly tangent to a sphere along
  a normal like (3, 2, 6) came out as a circle of radius about 1e-7, an
  exactly perpendicular oblique plane cut a cylinder in a near-circular
  ellipse, and an exactly parallel one produced a huge ellipse instead of
  rulings. Only output coordinates are rounded now.
