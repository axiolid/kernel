# 0120 — Offsets and drafts give a solid other surfaces

- **Status:** Accepted
- **Date:** 2026-12-24
- **Deciders:** maintainer
- **Supersedes:** —

## Context

Offsetting, hollowing and drafting an exact solid (#123) are packages of their own in OCCT
(`BRepOffset`, `Draft`), of tens of thousands of lines. The kernel offset solids with flat faces only.
Its faces are planes, cylinders, cones, spheres and tori, and a plane or ball moved along its normal is
a plane or ball again; a cylinder leaned about its axis is a cone.

## Decision

One step serves all three, in the module `reshape` of `axiolid-brep-boolean`: the faces get other
surfaces and stay joined as they were.

- **Corners** are where the new surfaces meet, found from the old corner. Faces that go on in each
  other without a crease meet nowhere in particular; the corner stays in the plane across their edge
  there, which the normals span.
- **Edges** stay lines and circles about their axis where that lies on both surfaces, and else are the
  surfaces' section in closed form. Nothing is traced or fitted.
- **What no longer holds is refused.** An edge that shrinks to nothing or turns over, a radius with
  nothing left, faces that run through each other: the solid's faces are put to the boolean's own
  search for sections, and any beside its edges is one too many.
- **Edges stay sharp.** An offset rounded about convex edges is this one with its edges blended.
- **A shell** is the solid less its inward offset, whose open faces are moved out instead.

## Alternatives considered

| Option | Why not |
| --- | --- |
| Moving faces and cutting them again with each other | Finds a solid when faces vanish, but which pieces belong to it is guesswork in hollow corners |
| Rounding convex edges in the offset | Two kinds of offset in one; the blend exists |

## Consequences

**Positive**

- Offsets, shells and drafts are exact, there and back.

**Negative**

- A change that would drop a face is refused, not made.
- The search for faces that run through each other compares all pairs.

## References

- `crates/algorithms/construction/brep-boolean/src/reshape.rs`
- `BRepOffset_MakeSimpleOffset`, `Draft_Modification` in OCCT
