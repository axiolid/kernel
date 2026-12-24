# 0115 — The side of a graph face, from its flags and its loop

- **Status:** Accepted
- **Date:** 2026-12-23
- **Deciders:** Friedrich Schrödter
- **Supersedes:** —
- **Amends:** [0112](./0112-faces-that-reach-a-pole-of-their-surface.md) (D3 and P2, and the face round the rest of a sphere)

## Context

A face of a graph B-rep says its side twice: by `Face::orientation`, relative to
its surface's normal, and by its loop, which `FaceBound::orientation` turns. The
topology crate states the second relative to the face, as STEP and IFC do: a loop,
turned by its bound's flag, runs anticlockwise about the **face's** normal
(`same_sense`, a bound's `orientation`). Some producers walk a reversed face's loop
about the surface's normal instead.

The tessellator read neither right (issue #531). A planar face's triangles followed
its loop and were then turned by the face's flag, so a reversed one written as STEP
has it came out inside out. A curved face was turned by its bound's flag, which
should turn the loop alone. An importer that hands the flags through got torn or
inverted solids from valid files.

One face cannot be meshed without knowing which way its loop runs: one between two
poles whose edges carry no pcurves (issue #500). Its two meridians bound two
regions, and only the loop says which. ADR 0112 refused it, since nothing had read a
loop's direction and a wrong guess returns the other region silently.

## Decision

A reversed face lies against its surface's normal whichever way its loop runs, a
bound's flag turns the loop only, and where the region itself depends on the loop's
direction it is read from the flags, or the face is refused.

- **D1. A planar reversed face** whose loop, as its bound turns it, runs against its
  plane's normal is not turned again: it runs about the face's. One that runs about
  the plane's is turned by the flag, as before. Both give the face's side.
- **D2. A curved face's** side is its own flag. The bound's flag turns the face only
  where a **forward** face's loop, so turned, runs clockwise about it in the
  parameters. Such data contradict themselves, and a planar forward face follows its
  loop too.
- **D3. Between two poles** the face lies to the left of the meridian its loop
  climbs, less than a turn away, where the loop runs anticlockwise about the
  surface's normal. A forward face's does. A reversed face's may run either way: the
  reversed planar faces of the same B-rep say which, by their loops against their
  planes, where there is one and they agree. Otherwise the face is refused (P2), and
  so are two meridians within the angular tolerance of each other, which bound a
  sliver or all but it, and more than two. Along an open `u` two meridians have one
  region between them, and no direction is needed.
- **D4. The rest of a sphere.** A loop that leaves a pole once, without a seam, and
  runs the other way about the surface than its face's flags say, is the border of
  the rest of a surface closed at both poles. ADR 0059 needs a seam there: it is
  refused by name (P10), where it was meshed as the region the loop encloses.
- **D5. An exact B-rep** keeps its own rule (ADR 0073): a face's side is its loop's,
  turned by its flag. Its edges always carry pcurves, so D3 never applies to it.

## Alternatives considered

| Option | Why not |
| --- | --- |
| Hold producers to STEP's reading | Data walked about the surface's normal exist, were read right for planar faces, and would turn inside out. |
| Follow the loop everywhere and ignore the face's flag | A reversed face's loop runs either way; the flag alone is always about the surface. |
| Read every face's side from the closed shell (the walk round each edge) | Says how neighbours lie to each other, not which way is out, and says nothing of an open sheet. |
| Take a reversed face between two poles as STEP has it, without a witness | A wrong guess returns the complementary region silently, as a closed solid when both parts are so written. |
| Learn a producer's reading from curved faces too | Needs their pcurves or an inversion before any face is meshed; solids with such faces nearly always have planes. |

## Consequences

**Positive**

- One solid written in any of the eight ways (planes facing in or out, loops about
  either normal, bounds turned or not), or its faces mixed, is one mesh.
- Lunes, wedges of domes and halves of balls mesh without pcurves, which IFC and most
  STEP files do not carry.

**Negative / costs**

- A producer that wrote a reversed bound to turn a curved face, on a loop stored
  clockwise, had its face turned and has it no longer.
- Bounds of a graph B-rep read as solids before may now read `OpenSolid` where two
  mistakes cancelled.

**Follow-ups / risks to watch**

- A reversed face between two poles in a B-rep without reversed planar faces is still
  refused.

## Relation to existing code

`crates/execution/compile/src/brep.rs` (`Facing`, `LoopSense`,
`loop_runs_about_face`, `curved_boundary`), `src/brep/pole.rs`
(`runs_anticlockwise`, `reversed_loops`, `between_poles`, `rest_refusal`). Tests:
`tests/reversed_faces.rs`, `tests/pole_faces.rs`. Mutation probe:
`scripts/probe_face_side_mutants.py`.
