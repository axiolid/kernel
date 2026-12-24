# axiolid-refine

Mesh refinement and Laplacian smoothing with bounded, reported deviation.
Refinement splits triangles; when the source surface of a tessellated
B-rep is supplied, each new vertex is placed on that surface instead of at
the edge midpoint, so refinement converges on the real geometry rather than
subdividing the facets. Smoothing keeps boundary vertices bit-identical by
default. Isotropic remeshing (`remesh`) splits, collapses, flips and relaxes
towards one target edge length on a halfedge mesh, keeping boundary and
sharp feature lines exactly and projecting every free vertex back onto the
input; its report measures how close the result came. Edges have one length,
or on request one that follows the curvature. On a `HalfedgeMesh` the crate also fills holes
(a minimum-dihedral triangulation, refined to the surrounding density and
faired so that it continues the slope or the curvature around it, and refused
where it would cross the mesh), fairs chosen vertices, and subdivides with
the Loop and Catmull-Clark schemes, including their limit positions. `deform` moves some
vertices of a triangle mesh and lets the rest follow as rigidly as possible. `flatten` lays a disc of triangles
in the plane, one to one onto a disc or as near to its shape as it can. It does
not reduce triangle counts (see `axiolid-decimate`).

```bash
cargo add axiolid-refine
```

- API documentation: [docs.rs/axiolid-refine](https://docs.rs/axiolid-refine)
- Reference page: [axiolid.github.io/kernel](https://axiolid.github.io/kernel/reference/crates/axiolid-refine)
- Source and issues: [github.com/axiolid/kernel](https://github.com/axiolid/kernel)
