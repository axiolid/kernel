# 0119 — Form features are tool solids and checked booleans

- **Status:** Accepted
- **Date:** 2026-12-24
- **Deciders:** maintainer
- **Supersedes:** —

## Context

Holes, pockets, bosses and ribs on an exact solid (#152) are operations of their own in OCCT
(`BRepFeat`), with their own ways of gluing faces. The kernel has exact prisms and revolutions and an
exact boolean between curved solids (ADR 0075). It lacked the step between: which tool, how long, and
whether what came out is the feature asked for.

## Decision

A feature is an exact tool and a boolean, and the module `form` of `axiolid-brep-boolean` adds what a
bare boolean does not say.

- **The boolean tells its sources.** `boolean_with_sources` returns the operand's face each face of
  the result is a piece of. Names on the faces would nest one deeper with every opening cut into a
  wall; a table for one step does not grow.
- **Checks read the sources.** A tool's faces have roles. A mouth that is left in the result was
  covered by material; a side the body was to close and did not is left over too; a tool with no face
  in the result missed. Each is an error with a name, never a solid returned as if the feature were
  made.
- **Up to the body** is the tool less the body, of which the part at the sketch or path is kept.
  Nothing is measured to find where the body begins, so a boss follows a curved face exactly.
- **Blends** (#121) are features too. Across an edge that is straight or a circle its faces look the
  same everywhere, so the blend is found in that plane and swept along: a prism or a revolution, cut
  off a convex edge and added to a concave one. Tools end flush: in the plane between two edges of a
  smooth chain, at a ball in a corner of three, in the plane where two cylinders of one radius cross.
  Cut one through the other, they would meet where both touch a face, which no rounding survives.
- **It is a cargo feature**, off by default. The tools need `axiolid-construct`, which a consumer of
  the boolean alone must not acquire.

## Alternatives considered

| Option | Why not |
| --- | --- |
| A crate of its own | One module on top of one crate; a package more to version for it |
| In `axiolid-construct` | It would depend on the general boolean, which already depends on it in tests, and every extrusion would carry it |
| Gluing coplanar faces without a boolean | A second way to the same solids; the boolean decides coincident faces exactly |

## Consequences

**Positive**

- Features work wherever the boolean does: on cylinders, slanted and turned bodies.
- Other operations can name the faces they made from the same table.

**Negative**

- A configuration the boolean refuses, a feature refuses too, with the boolean's reason.

## References

- `crates/algorithms/construction/brep-boolean/src/form.rs`, `blend.rs`
- `BRepFeat_MakeCylindricalHole`, `BRepFeat_MakePrism`, `BRepFeat_MakeLinearForm` in OCCT
