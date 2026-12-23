# 0117 — Triangle meshes are cut in one exact arrangement

- **Status:** Accepted
- **Date:** 2026-12-23
- **Deciders:** maintainer
- **Supersedes:** —

## Context

Splitting and clipping a mesh by another (#156), removing a mesh's self-intersections (#204)
and Minkowski sums of solids that are not convex (#158) all need the same thing: triangles cut
where they meet, and which of them bound what is wanted.

The mesh boolean provider (ADR 0047) takes two closed manifolds in floating point. It cannot cut
by an open sheet, keep an open mesh's part, or read a mesh that crosses itself. The exact boolean
of polyhedra takes planar solids face by face, and two at a time.

## Decision

A new crate, `axiolid-mesh-arrangement`, cuts any number of triangle meshes at once.

- **Pairs.** Of each two triangles whose boxes meet, the points where a side of one passes through
  the other are found by exact signs and held as exact quotients. Each point is held once, however
  many triangles find it.
- **Planes.** Triangles that overlap in one plane are cut together, in one planar arrangement
  (`axiolid-exact-arrangement`), so that where they overlap they are one set of triangles that
  lists them all. Any other triangle has an arrangement of its own. Each is triangulated keeping
  every cut, by exact turns.
- **Winding numbers.** From a point inside a cell a ray goes along the axis its normal leans to,
  a hair aside by an infinitesimal, so that it meets no side of a triangle. The triangles it leaves
  and enters give each mesh's winding number above the cell, and the cell's own triangles the one
  below. It is found once for each stretch of cells joined over edges only two of them share.
- **Results are read off.** A closed surface by a rule on the winding numbers, a mesh's part by
  where it lies, a mesh's pieces along the others. Each names the triangle every result comes from.
- **Rounding comes last.** Corners given keep their coordinates; a made one is rounded once, each
  coordinate to the nearest. Corners that round to one place are one, and cells that lose a corner
  are dropped. This maps the exact result onto the rounded one corner by corner, so a closed
  surface stays closed.

## Alternatives considered

| Option | Why not |
| --- | --- |
| Extend the mesh boolean provider | Its method pairs the edges of two manifolds. It has no place for a sheet, a third mesh or a crossing of its own. |
| A `RepairAction` in `axiolid-heal` for self-intersections, as #204 asked | `heal` would depend on the exact arrangement, and with it `decimate` and `refine`. `resolve` is opt-in by being called, and names every triangle's source, which is what the report was for. |
| Cells in space with their own graph (Nef polyhedra, or Zhou et al. 2016) | It says which volumes touch, which nobody asks here, and needs the order of triangles round every edge. A ray per stretch gives the same winding numbers. |
| Round, cut again, until nothing crosses | Costs a second arrangement at least, and what is left is a few units in the last place wide. It can be added without a change to what is here. |

## Consequences

**Positive**

- Booleans of any number of solids, by any rule, in one step and with one rounding.
- 318,400 triangles of two spheres are cut and united in 5 s on one thread
  (`cargo bench -p axiolid-mesh-arrangement --bench two_spheres`).

**Negative / costs**

- Exact quotients cost more than the provider's floating point; it stays the default for two
  closed solids.
- Solids that touch along an edge leave an edge with four triangles.

**Follow-ups / risks to watch**

- Minkowski sums and differences of solids that are not convex (#158).

## Relation to existing code

- `crates/algorithms/discrete/arrange/`, `scripts/probe_mesh_arrangement_mutants.py`.
- `crates/algorithms/planar/exact-arrangement/` cuts each plane.
