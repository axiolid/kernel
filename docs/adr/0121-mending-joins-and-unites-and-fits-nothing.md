# 0121 — Mending joins and unites, and fits nothing

- **Status:** Accepted
- **Date:** 2026-12-24
- **Deciders:** maintainer
- **Supersedes:** —

## Context

Imported B-reps come as loose faces with gaps, faces turned the wrong way, slivers and faces split for
nothing (#137). OCCT repairs them with some fifty thousand lines (`ShapeFix`, `ShapeUpgrade`,
`BRepBuilderAPI_Sewing`), which also fit new curves, stretch tolerances kept on every edge, and rebuild
pcurves. The kernel keeps no tolerance on an edge and returns no geometry nobody gave.

## Decision

The module `mend` of `axiolid-brep-boolean` changes how a B-rep hangs together, and no surface or
curve.

- **Sewing** makes free edges within the caller's tolerance of each other one, the first of them, and
  tells how far that moved a point at most. An edge others end on is divided there. A chain of corners
  longer than the tolerance is refused, since no one place is near them all.
- **What is smaller than the tolerance goes with it:** edges shorter than it, and faces between two
  edges it makes one. A bevel that narrow is the edge again.
- **Orientation** follows from the edges: neighbours use an edge both ways. A closed shell is a solid,
  turned so that it encloses more than nothing.
- **Uniting** takes away edges between faces on one surface and corners along one curve. The solid is
  the same point set. A face that would go all the way round keeps its edge, which is its seam.
- **The auditor judges ends by distance.** It asked for them to a millionth of the edge's length,
  whatever the tolerance.

## Alternatives considered

| Option | Why not |
| --- | --- |
| A tolerance on every edge | Every operation would have to carry and widen it; one tolerance, given by the caller, says what is meant |
| Fitting an edge between two that differ | Invents geometry; the first edge is within the tolerance of both |
| Extending faces to close a gap | Wide gaps need a decision only the caller has |

## Consequences

**Positive**

- What came out is either closed, or open with a count of its free edges.

**Negative**

- A gap wider than the tolerance stays open, and a missing pcurve is refused before mending.

## References

- `crates/algorithms/construction/brep-boolean/src/mend.rs`
- `BRepBuilderAPI_Sewing`, `ShapeUpgrade_UnifySameDomain` in OCCT
