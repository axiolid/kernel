# 0113 — Height fields are overlaid exactly

- **Status:** Accepted
- **Date:** 2026-12-22
- **Deciders:** Friedrich Schrödter
- **Supersedes:** —

## Context

The ground after an excavation is the pointwise minimum of a terrain and the
excavated surface; the top edge of the pit is where the two meet; the
excavated soil is the closed solid between them (#493). The same operation
cuts a terrain by a foreign cut, and serves cut and fill. The kernel had no
envelope (the ledger's F5 was out of scope for want of a consumer). A mesh
boolean needs closed solids, a terrain is an open sheet, and closing it with
an invented bottom puts a guess into the input.

A terrain is a function of `x` and `y`, and so is a pit whose sides slope.
Over the plan their overlay is a planar arrangement, which
`axiolid-exact-arrangement` already cuts, traces and rounds.

## Decision

We will overlay any number of piecewise-linear height fields exactly over the
plan, in a crate of its own, and derive envelopes and solids from that
overlay.

- **A field is flat convex pieces**: the triangles of a mesh, or planes over
  convex plan regions. It must be a function (no two pieces share area, none
  is vertical) and continuous where its pieces touch. Both are decided
  exactly, without a tolerance, and a violation is a refusal that names the
  pieces or the place. It may have gaps: outside its pieces it has no height.
- **One tolerance, on input that cannot be exact.** Neighbouring planes meet at
  one height only up to rounding. A patch's corner heights are rounded once and
  corners at one plan position take the first patch's height; a larger
  difference than the linear tolerance is refused, a smaller one is reported.
  From there on the field is what those corners say: a patch they leave exactly
  flat stays one piece, any other is triangles.
- **The arrangement** has the pieces' edges, the segments along which two
  pieces of different fields have one height, and the domain's edges. Each
  face has one piece per field, or none, and one order of the fields. Both are
  read at a point just beside the face's boundary, infinitesimally, so an edge
  never needs a special case (`Beside`, shared with the visible faces).
- **A result is classes of faces.** An envelope has one class per winning
  piece; the solid between two fields has the part of the plan where one is
  strictly lower, its bottom pieces and its top pieces. Vertices the
  boundaries run straight through are dropped while coordinates are exact,
  and the rest is snap-rounded once for all classes of the result (ADR 0100),
  so neighbours share their vertices bit for bit.
- **Heights are read at the exact position and rounded once.** At a crossing
  both fields have one exact height there, hence one rounded height, hence one
  vertex: the envelope is watertight along it and the solid closes without a
  wall. Where a field ends in the air the envelope is torn, and the curve says
  so (`CurveKind::Rim`); the solid gets a vertical wall there.
- **Every solid is checked** to be a closed, consistently wound two-manifold by
  index before it is returned, and its volume is the exact sum over that mesh,
  rounded once.
- **Equal heights over an area** go to the first field in an envelope, counted
  as evidence, and to neither solid.

## Alternatives considered

| Option | Why not |
| --- | --- |
| Close the terrain to a solid and use the mesh boolean | The bottom is invented, and the boolean decides in `f64`; the top edge is then a by-product to be found again. |
| Read the envelope from `MeshVisibleFaces` seen from below | It rounds plan points and has no heights: evaluating them at the rounded points gives neighbours different ones, and the surface is torn by an ulp. |
| Snap heights within a tolerance instead of refusing a step | A step in a terrain is a fault of the data or a retaining wall. Which of the two is not the kernel's to guess. |
| A contract crate, a registry and a provider | There is one exact algorithm and no reason to choose another; the other planar algorithms (overlay, route) are crates of functions too. |
| Unbounded planes | An envelope of them is unbounded where no other field is; the consumer states the region it means. |

## Consequences

**Positive**

- Excavation, fill and cut-and-fill balances have one operation with exact
  decisions and typed refusals.
- An envelope is a field again, so larger expressions are built step by step
  (the maximum of one field per side, then the minimum with a ramp). Each step
  rounds once.

**Negative / costs**

- A step rounds its input's crossings; a chain of steps is exact per step, not
  as a whole.
- A patch whose rounded corners are not flat shows its diagonals as creases of
  an ulp, and a switch curve has a vertex on each.

**Follow-ups / risks to watch**

- Patches must meet edge to edge. A corner on a neighbour's straight edge has
  to be a corner of the neighbour too, or a sliver of overlap refuses the
  field.

## Relation to existing code

`crates/algorithms/planar/height-field` (`field.rs` reads and checks the
input, `overlay.rs` builds the arrangement and its labels, `cut.rs` rounds a
result's boundaries, `surface.rs` and `solid.rs` lift them),
`crates/algorithms/planar/exact-arrangement/src/beside.rs` (moved from the
visible faces). Tests: closed forms, every refusal, and seeded terrains
against an independent reading (`tests/oracle.rs`). Mutation probe:
`scripts/probe_height_field_mutants.py`. Benchmark:
`tools/benchmark/benches/height_field.rs`. The ledger row F5 records the
level.
