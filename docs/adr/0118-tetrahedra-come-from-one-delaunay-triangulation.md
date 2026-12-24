# 0118 — Tetrahedra come from one exact Delaunay triangulation

- **Status:** Accepted
- **Date:** 2026-12-24
- **Deciders:** maintainer
- **Supersedes:** —

## Context

Filling a solid with tetrahedra (#126, #127), alpha shapes, Voronoi and power diagrams and wrapping
a broken mesh (#128) are packages of their own elsewhere, with a triangulation each or several modes
of one. `axiolid-tetrahedralize` had an exact Delaunay triangulation of points and no way to give it a
surface, a weight or a size.

## Decision

All of them are built on that one triangulation, inserted into and never deleted from.

- **Surfaces** are made faces by adding points until they are, not by a constrained triangulation
  that is not Delaunay near them. Flat parts are kept Delaunay in their own planes; creases are cut in
  the middle, triangles at the middles of their circles.
- **Meshing** goes on from there: a tetrahedron over a bound gets the middle of its sphere. A point
  too near a face or crease cuts that instead, and a face's middle too near a crease cuts the crease.
- **What was not reached is named.** Sharp edges have no even tetrahedra at any size. A least size
  ends the cutting there and the mesh lists every tetrahedron over a bound. No bound is relaxed
  without a word.
- **Weights** change one predicate; ties go by the same perturbation. Diagrams read their neighbours
  off it, in the plane too, and only their corners are rounded.
- **Wrapping** carves the same triangulation from outside. That no carved cell touches the input is
  decided exactly; everything that places points may be rounded.

- **Smooth surfaces** (#153) are the faces between cells whose spheres have their middles inside and
  those that have them outside, by a function's sign. The mesh is closed by construction, whatever the
  function, and a face over a bound gets the place where the surface passes it. Sharp edges are cut off
  within the deviation asked for: keeping them needs them given.

## Alternatives considered

| Option | Why not |
| --- | --- |
| A constrained Delaunay triangulation | Fewer points, but its split points must be exact to stay in their faces, and every step after it would have to know which spheres may hold points. |
| Creases cut on shells about corners (Ruppert 1995) | Tried: it failed on 4 of 12,000 solids where cutting in the middle failed on none, and saved a twentieth of the points. |
| Moving points to remove flat tetrahedra | Needs deletion. Adding points for them as for the others reached 15 degrees for every shape without sharp edges. |
| A sizing field | No caller has asked. One radius bounds all. |

## Consequences

**Positive**

- One set of exact predicates, one perturbation, and the same result whatever the order of points.

**Negative / costs**

- More points than a constrained triangulation, most of them near sharp edges.
- Nothing proves that adding points ends where faces meet at small angles, so callers bound them.

## Relation to existing code

- `crates/algorithms/discrete/tetrahedralize/src/`: `conform.rs`, `mesh.rs`, `regular.rs`,
  `diagram.rs`, `alpha.rs`, `wrap.rs`, `implicit.rs`.
- `axiolid-mesh-arrangement` (ADR 0117) makes surfaces that meet in whole edges and corners.
