# 0075 — General B-rep boolean: our own general-fuse pipeline

- **Status:** Accepted
- **Date:** 2026-09-26
- **Deciders:** Friedrich Schrödter
- **Supersedes:** —

Decides the approach for axiolid/kernel#167 (ledger row C9); implementation
follows #119.

## Context

Exact booleans today cover planar-faced polyhedra (`boolean_polyhedra_exact`)
and vertical columns: coaxial arc prisms, stepped spans, sloped cuts and
cavities (ADR 0070–0072, #120). Everything else in C9 is refused by name:

- curved solids that are not coaxial: two cylinders at an angle, a round
  column meeting a sloped wall, a pipe tee;
- solids bounded by cones, spheres, tori or B-spline faces: domes,
  revolved profiles, fillets.

None of these reduce to columns. They need the general pipeline OCCT
implements in `BOPAlgo`/`BRepAlgoAPI`: intersect every face pair, split each
face by the curves it meets, classify the pieces against the other solid,
select by operator, and sew the result.

What exists to build on:

- **Exact intersection curves** (#119): lines, circles and ellipses where
  planes meet planes, cylinders, spheres and cones (circle/ellipse cases),
  where spheres meet, and for every coaxial pair of surfaces of revolution.
  Hits, tangency and containment are decided exactly on `axiolid-exact`.
  General quadric/quadric curves (quartics: a pipe tee) are refused.
- **Exact curve/curve and curve/surface intersection** for lines, circles
  and ellipses (#119), which is what splitting a face along several section
  curves and classifying a point by ray parity need.
- **Oracles that did not exist a month ago:** exact volume, centroid and
  moments of any curved solid (ADR 0073) and a certified boundary distance
  (ADR 0074). A boolean result can now be checked by the identity
  `|A u B| + |A n B| = |A| + |B|` exactly, not through a mesh.
- **Void shells and multi-solid results** are carried end to end (#120,
  #111).

## Decision

We build **our own general-fuse boolean** in a new crate,
`axiolid-brep-boolean` (layer `algorithms`, role `algorithm.construction`),
in stages gated by which intersection curves #119 can construct exactly. We
do not adopt or wrap another kernel.

### Pipeline

1. **Broad phase.** Face pairs whose bounding boxes overlap (the certified
   patch spheres of ADR 0074 serve for curved faces).
2. **Section curves.** `exact_surface_intersection` on each pair's support
   surfaces; each resulting line, circle or ellipse is trimmed to where it
   lies inside BOTH faces' domains, using the certified domain classifier
   (ADR 0074) and exact curve/pcurve-boundary intersections. Tangent and
   coincident faces are classified exactly (`ExactIntersectionCurve`
   already distinguishes them) and handled as shared regions, never as
   near-misses.
3. **Face splitting in 3D, pcurves derived.** All curves on one face are
   conics in 3D, so the face's arrangement is built from exact 3D
   curve/curve intersections, with parameters along each curve; the face's
   own loops join the arrangement the same way. Each new edge's pcurve is
   the inverse image of its 3D curve on the face's surface. Where that image
   is an existing `Curve2` family (line, circle, ellipse, sinusoid on a
   cylinder, latitude on a sphere) it is stored as such; otherwise a new
   `Curve2::OnSurface` variant carries the 3D curve and the surface and
   evaluates the inverse exactly on demand. That variant needs its own ADR
   before it lands.
4. **Classification.** Each split piece is classified in/out/on the other
   solid by ray parity against the other solid's exact faces
   (`exact_curve_surface_intersection` on a line), retrying from a fixed
   set of directions when a ray meets an edge or a tangency, and refusing
   by name when every direction is degenerate — the discipline
   `boolean_polyhedra_exact` already uses.
5. **Selection and assembly.** Pieces are selected by operator, coincident
   pieces kept once by normal agreement, and sewn along shared edges into
   shells; shells with negative enclosed volume become voids of the solid
   that contains them, and disconnected pieces separate solids (#111).
6. **Verification in every test:** geometric audit, closed manifold, and the
   exact volume identity via `exact_properties`.

### Stages

- **Stage 1 (after #119's refusals are named, which they are):** planes
  with cylinders, spheres, cones and tori where the section curves are
  lines, circles or ellipses — a round column meeting a sloped wall, a dome
  cut by a plane, coaxial revolved solids, spheres with spheres. Every other
  pair is refused by the name `exact_surface_intersection` gives it.
- **Stage 2 (after #119 constructs quadric/quadric quartics):** two
  cylinders at an angle, a pipe tee, cone/cylinder junctions. Needs a
  certified representation of the quartic section curve, decided in #119.
- **Stage 3:** B-spline faces, on the certified bounded intersection tier
  that already exists for NURBS pairs.

**Where the stages stand (#167).**

- **Stages 1 and 2 are built.** Faces lie on planes, cylinders, elliptical
  cylinders, cones, spheres and tori, and meet in any section #119
  constructs: lines and conics in closed form, and everything else traced
  (ADR 0077) inside one face's parameter box. Pcurves are closed-form where
  cheap and implicit otherwise.
- **Stage 3 is built.** A B-spline face meeting an analytic face is traced
  on the spline's Bezier patches, and on the analytic face its pcurve is the
  space curve read back (`Curve2::Lifted`). Two B-spline faces meet in a
  section carried on both (`Curve3::PairSection`, ADR 0077), traced in both
  faces' parameter boxes.
- **Operands that touch are handled:**
  - Coincident faces imprint each other's edges and keep the shared patch
    once, by normal agreement.
  - Sections along existing edges split only the other face.
  - Tangent contact adds no section.
  - Solids meeting along an edge are paired radially, so each stays
    manifold.
  - Faces that wind round their surface without a seam get one first.
  - Sections through poles are cut there.
  - Cavities go to the smallest solid around them.
  - Sections whose branches cross where the surfaces touch meet at a
    vertex there (ADR 0077).
  - Contact to higher order at a point (a tacnode) is a vertex too, and a
    traced pair that only touches adds no section.
  - Surfaces tangent along a whole curve and crossing there meet along
    that line of contact (ADR 0077); tangent without crossing, they add
    no section. The tangent-contact rule applies to closed forms only: a
    traced section is never mere touching. Pieces leaving a vertex with
    the same direction and bend (touching to third order) are ordered by
    their chords a small way out.
- **Refused by name:** on analytic (series) fields only, lines of
  contact that rounding hides more than a twentieth of the window wide
  (`Undecided`); B-spline fields decide those signs exactly.

`boolean_arc_prisms_exact` and the column builder stay as the fast exact
path for vertical columns; the general pipeline must agree with them where
both apply, which becomes a differential test.

## Alternatives considered

| Option | Why not |
| --- | --- |
| Adopt `truck-shapeops` (pure Rust, Apache-2.0) | Its B-rep is NURBS-only: analytic cylinders, spheres and tori would be converted to splines and back, which is exactly the loss of exactness Axiolid exists to avoid. Its crates.io releases are two years behind `master`, and its whole type vocabulary sits on `cgmath`, unmaintained since 2021 (`docs/research/geometry-kernel-landscape.md`). |
| Wrap OCCT (`opencascade-rs`) | C++ and LGPL; the workspace has no C++ dependency path. |
| Mesh boolean (`boolmesh`) behind the exact API | Returns a tessellation; the exact path must never substitute a mesh for exact output. It stays the discrete tier. |
| Extend the column builder | Only vertical columns reduce to columns (ADR 0072); none of the #167 cases do. |
| Wait for a general quartic representation before starting | Stage 1 covers the common building cases (round columns against sloped walls, domes, revolved elements) with curves #119 already constructs exactly. |

## Consequences

**Positive**

- C9 moves towards `implemented` stage by stage, each stage with its
  refused subset named by the intersection it lacks.
- Every result is checkable exactly (ADR 0073), not only against a mesh.

**Negative / costs**

- OCCT-scale work: `BOPAlgo` is about 24k lines. The staged plan keeps each
  landing reviewable, but the pipeline is the largest single construction
  in the kernel.
- `Curve2::OnSurface` adds a pcurve family every consumer of `Curve2` must
  handle (it is `#[non_exhaustive]`, so the change is additive).
- Classification by ray parity needs robust retries; degenerate inputs
  (every direction grazing) are refused, not guessed.

**Follow-ups / risks to watch**

- #119: quadric/quadric quartic curves (gates stage 2).
- ADR for `Curve2::OnSurface` before stage 1 needs it.
- Tolerant (near-coincident) inputs from real IFC models: faces within
  tolerance but not exactly coincident need a merge policy; stage 1 treats
  them as distinct and refuses slivers below tolerance by name.
  **Amended (#228, ADR 0080):** the policy is to read such features as
  coincident, touching or running along within the caller's tolerance
  (linear for distances, angular for directions, no built-in constant),
  so that a result is the exact boolean of operands moved by at most the
  tolerance, with every surface and curve exact for them. Readings no
  single such perturbation explains (cuts chained over more than the
  tolerance) are refused by name; features further apart than the
  tolerance still go through the exact predicates. The decisions and the
  guarantee are listed in the crate docs of `axiolid-brep-boolean`.
  **Amended (#418, #419):** operands far from the origin relative to
  their size are cut recentred: moved by `-c` (the centre of their vertex
  box, rounded to the ulp of the largest coordinate) only where
  `ExactBRep::translated_exactly` proves every coordinate moves with no
  rounding, and the result moved back by `+c`. The decisions then work at
  the operands' own scale, with no change to a predicate, a slack or a
  tolerance: at `(6e5, 5.6e6, 200)` the column and corbel unions, 132 of
  200 refused for sewing or for a point near a face boundary, are all one
  solid. The report refers to the operands as given. Operands that do not
  move exactly, or whose recentred cut is refused (planar faces charted in
  world coordinates keep their far parameters), are cut where they are; no symbolic perturbation was
  needed, since no refusal of either class remained.
  **Amended (#445):** a result is checked against its own curves before it
  is returned, and a window's end never replaces a feature cut; see
  [ADR 0080](./0080-exact-compiler-cuts-placed-openings-with-the-general-boolean.md).

  **Amended (#528):** a section turning within microns of a pole is known no
  better than its equation's coefficients, a metre in size, are rounded. Where
  every cut is refused, the boolean is cut once more at the caller's tolerance,
  reading what the others refuse:

  - A vertex off its curve by more than the rounding floor but within the
    tolerance is recorded as `IncidentPoint`. Raising the
    floor by the equation's own conditioning was rejected: it would let an exact
    report cover it. Refusing it was no safer than any other reading, all of
    which are admitted up to the same bound and reported.
  - A section end that meets no other piece of its face joins the nearest vertex
    within the tolerance, recorded as `MergedPoints` (#528, #529). A section never
    ends inside a face, so such an end is a vertex evaluated twice: beside a pole
    the rounding of a length is radians of angle, and a section read as a circle
    is up to the tolerance off the one it meets. Joining them in the first cut was
    tried and rejected: openings a few micrometres apart, which the finer cut
    decides exactly (#332), were joined instead.
  - An end within the tolerance of a pole that meets nothing is at the pole. At
    the pole itself angles stay apart: they order the pieces that leave it.

## Relation to existing code

- `crates/algorithms/parametric/nurbs/src/exact_surface_intersection.rs`,
  `exact_curve_surface_intersection`, `exact_curve_curve_intersection3`: the
  intersections the pipeline consumes.
- `crates/algorithms/query/measure/src/exact_domain.rs`: certified face
  domains for trimming section curves.
- `crates/algorithms/query/measure/src/exact.rs`: the volume identity.
- `crates/algorithms/construction/construct/src/polyhedron.rs`: the planar
  general boolean whose classification discipline this generalises.
- `crates/algorithms/construction/construct/src/column.rs`: the column path
  kept alongside.
