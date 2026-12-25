# 0122 — Clip planes are sign questions and cut no mesh

- **Status:** Accepted
- **Date:** 2026-12-24
- **Deciders:** maintainer
- **Supersedes:** —

## Context

Hidden-line views are cut by depths alone (ADR 0090), so a section has to be parallel to the image.
Section views need planes that lie any way (#476). Cutting the meshes beforehand would round new
vertices before anything is decided, and would give edges and faces that no input has.

## Decision

- **A view carries one optional clip plane**, a point and a normal in model space, beside `near` and
  `far`. The side the normal points away from is kept, the plane included.
- **It is asked, not cut.** The plane is written exactly in view space, by the adjugate of the frame,
  whose axes are orthonormal only but for rounding. Whether an edge's point, a triangle's point over
  it, a segment's or the near plane's is kept are signs affine along the edge, in parallel views and
  from an eye, decided as all others are.
- **Only a plane seen from its removed side matters to what is in front.** From a kept point the way to
  the viewer crosses such a plane once, and any other never. So only there can an occluder be
  removed, and only there do caps hide.
- **Its caps are the near plane's**, by the same parity of triangles beyond the plane. Where both planes
  cut a solid, each cap counts where the other plane keeps it. Their outlines are cut lines of their
  own source, `ClipCap`.
- **A provider says that it cuts** (`supports_clip`, `false` by default), and `register_conformant` runs
  `ClipConformanceSuite` on the claim. Visible faces do not cut yet: the provider refuses such a view by
  name, and a claim is not taken for want of fixtures.

## Consequences

- A plane parallel to the image gives the drawing of the near depth, to the bit.
- Views without a plane do the work they did.
- The C ABI has functions of their own for it, as the call signatures of 0.4 are fixed.
- Where the near depth and the clip plane meet inside a solid, its two caps share an edge that is on no triangle.
  `cut_lines` lists it as `CapEdge`: the outline of the near cap crosses the clip plane at its ends.
- Visible faces compare depths with the plane as with a triangle's, and list its caps as `FaceSource::ClipCap`. A
  plane seen edge-on is a line of the image, like a side of the crop box. The shared edges of caps join the
  arrangement there.

## Alternatives considered

- **Cutting the meshes by an exact boolean first.** It names the pieces anew, so a drawing no longer tells
  which edge of the input a line is, and it costs a boolean per view.
- **A synthetic triangle for each cap.** A cap is no triangle's shape, and its corners would be rational
  points that no occluder may be.

## Amendment, 2026-12-25: several planes (#566)

**A view is cut by up to eight planes** (`View::with_clips`, `MAX_CLIP_PLANES`): a point is kept where every
plane keeps it. `View::clip` stays the first of them, so what is written for one plane reads on.

- **Nothing new is asked but one sign.** Each plane that faces the viewer bounds what lies in front of a kept point
  from one side, so conditions on a line of sight still hold together when they hold in pairs. A cap counts where every
  other plane keeps it: the sign of one plane's value at the point of another over the image (`Kind::ClipOn`), affine
  in the image as the rest.
- **Any two planes may share an edge of caps**, and each pair is searched as the near depth and the clip plane were.
- **Caps name their plane** by its position in the view: `ClipCap` for the first, `FurtherClipCap` for the others, in
  new variants of non-exhaustive enums. A plane that repeats an earlier one is left out.
- **A provider says how many it takes** (`max_clip_planes`, by default one where it `supports_clip`), and a registry
  passes over one that takes fewer. The conformance suite draws two planes where two are claimed.
- **The C functions of version 0.4.1 take a list of planes.** They had not been published with one.

A fixed number keeps `View` a plain value that is copied into every outcome. Eight are a section box and two more; a
request that needs others can cut its meshes, or ask for the limit to grow.
