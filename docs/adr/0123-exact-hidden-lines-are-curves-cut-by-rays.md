# 0123 — Exact hidden lines are curves, decided by rays between their meetings

- **Status:** Accepted
- **Date:** 2026-12-25
- **Deciders:** Friedrich Schrödter
- **Supersedes:** —

## Context

Issue #475. Hidden lines exist for triangle meshes (ADR 0090). A curved face
reaches them as facets, so a drawing shows a facet edge as silhouette where the
surface turns away smoothly, and either all facet edges or none of the edges
the model has. An exact B-rep knows its edges, and its surfaces say where they
turn away from the viewer.

The mesh provider decides every question exactly on rational numbers. Contours
of cylinders, cones, spheres and tori and their image crossings are algebraic
of degree up to eight, and the edges of a B-rep are binary64 curves that lie on
their faces only to rounding or to the tolerance they were made to. An exact
decision about such input would be exact about noise.

## Decision

**Curves are drawn as curves. Where the visibility may change is searched with
certified bounds, and each stretch between is decided by rays against the
surfaces, within a stated tolerance.** The crate is
`axiolid-exact-hidden-lines`.

- **What is drawn.** Topology edges, and the contour of each face: rulings,
  circles, and on a torus the closed form `(cos v, sin v) ~ (d_z, -d . e(u))`,
  a curve type of this crate. An edge whose faces pass smoothly, or a seam, is
  drawn only where it lies on the contour, and then stands for it.
- **Where visibility changes.** At image crossings with edges and contours, at
  the points where an edge runs onto a contour of its own face (roots of
  `n . d` along the edge, so to rounding), at a torus contour's cusps, and
  where a curve goes through a face of another body. Crossings are searched by
  subdivision with the certified chord bounds of `axiolid-evaluate`, so none
  farther apart than the tolerance is overlooked.
- **What decides a stretch.** Rays at five places of it, against the surfaces'
  polynomials (degree four at most) and the certified face domains of
  `axiolid-measure`. Disagreement means a change was not named; it is located
  by bisection and counted in the evidence.
- **The meaning is that of ADR 0090:** faces are closed, touching covers,
  equal depth does not. Equal is taken within the tolerance here.
- **The resolution is reported.** Images touch over the square root of
  rounding, so stretches below the larger of the tolerance and that length are
  given to a neighbour, and the evidence says how long that is.
- **It is an opt-in leaf** (`exact-hidden-lines` in the facade), an algorithm
  crate with its own request and result. It joins `application` by an amendment
  of ADR 0105, which then moves the request into a contract crate with a
  conformance suite and a registry, once a second need shows what the two
  drawings should share.

### Amendment: perspective, planes and crossing bodies (#570)

- **The view means what the mesh view means** (ADR 0107, ADR 0122): an eye at
  the frame's origin with a near depth below zero, near and far depths and clip
  planes that keep a closed side, caps on solids that the near depth and the
  clip planes cut, none at the far depth or the border of the region. It is a
  type of its own, as the decision above keeps the leaf apart; the two merge if
  the drawing joins `application`.
- **Curves are cut in space before they are mapped.** What is left is at the
  near depth or beyond, so a chord bound in space gives one in the image, and
  one over the distance is affine along the image of a chord.
- **Contours from an eye** are rulings, a circle on a sphere, and on a torus
  the solutions of `A cos v + B sin v = C` with `A` linear in the cosine of the
  angle round the axis. A plane's cut of a torus solves the same equation, so
  both are one curve type. Its parameter is chosen so that the curve is smooth
  where it turns back round the axis, which the torus sections of
  `axiolid-curve` (ADR 0076) are not: those end there and have no chord bound
  at their ends.
- **Cuts are drawn**, as a drawing of a cut body without the outline of its cap
  is not whole: lines, circles, ellipses, the torus curve, and hyperbolas and
  parabolas on a cone by the angle round its axis.
- **A cap hides by one question**: a ray leaves the convex part of space the
  view keeps at one point, and it is hidden there if that point is in a solid,
  which odd-parity rays decide. Whether a body is solid is read from its
  topology, not asked of the caller, since an exact B-rep says so itself.
- **Crossings are opt-in**, because `section_edges` can refuse a pair of bodies
  the rest of the drawing has no trouble with. The crate depends on
  `axiolid-brep-boolean` for them.

Checked against rays through the bodies' distances cut by the planes, against
drawings of bodies cut or joined beforehand, and a mutation probe.

### Amendment: B-spline surfaces (#569)

- **A contour is the zero set of one polynomial on each Bezier patch**, so the
  tracer of ADR 0077 finds all of it: with the homogeneous point `(A, w)`, of
  `d . (w A_u x A_v + w_u A_v x A + w_v A x A_u)` for a direction and of
  `A . (A_u x A_v)`, with `A` from the eye, for an eye.
- **Rays are asked by the thousand and mostly graze**, since every point of a
  contour looks along the surface. The certified intersections of
  `axiolid-nurbs` refuse a touch, so `SurfaceRays` reads a fold of the map from
  parameters to the plane across the ray as a parabola, and its top says
  whether the ray crosses twice, touches or passes by. It is numerical, not
  certified, as every ray here.
- **What the surface has no equation for is asked by its nearest point**:
  distance, normal and parameters.

## Alternatives considered

| Option | Why not |
| --- | --- |
| Tessellate and mark smooth facet edges | The outline is a chain of facet edges off the contour by the chord error, and visibility flickers along it. |
| Exact arithmetic on algebraic numbers | Decides on the noise of the input's own rounding, at a high cost. |
| Quantitative invisibility propagated along edges, as Appel's method | One wrong step spoils the rest of a chain; a ray for each stretch is independent. |
| Extend the mesh contract | Its pieces are straight segments between rounded rational points and its promise is that no tolerance decides. Neither holds here. |
| Approximate the torus's contour by a B-spline | It has a closed form. |

## Consequences

**Positive**

- A drawing of a pin has six pieces instead of hundreds, each a line or an arc
  a drawing format can take as such.
- The result can be checked against signed distances that share no code with
  it, and is (`tests/oracle.rs`).

**Negative / costs**

- Changes of visibility are placed within a tolerance, not exactly.
- Bodies with a B-spline surface that has a crease are refused whole.

**Follow-ups / risks to watch**

- A contour that crosses itself in a view, on a B-spline surface, may be
  refused as not regular.

## Relation to existing code

- `crates/algorithms/query/exact-hidden-lines`: `curves.rs` (tori and cones),
  `lens.rs` (views and planes), `shape.rs` (surfaces and rays), `track.rs` (image meetings), `scene.rs` (edges, contours),
  `draw.rs` (visibility).
- `crates/algorithms/query/measure/src/exact_domain.rs`: `FaceDomain`.
- `crates/algorithms/parametric/evaluate/src/bound.rs`: `chord_bound3`.
- `scripts/probe_exact_hidden_lines_mutants.py`.
