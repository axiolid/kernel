# axiolid-triangulate

Constrained Delaunay triangulation with bounded quality refinement. The output of `triangulate` covers the exact convex hull of the input; `triangulate_domain` keeps exactly the triangles inside outer rings and outside holes, and reports the points it dropped. Exactly coincident points are merged into one vertex and the merge is reported, every constraint edge survives as a union of output edges (split at the input vertices on it; for `triangulate_domain`, only the pieces inside the domain), the result is Delaunay away from the constraints (decided by the certified `incircle` predicate), and optional Ruppert refinement drives interior angles toward a caller-chosen minimum. Refinement carries an explicit Steiner budget and reports when it was capped, so an unmet angle bound is never returned silently.

`alpha_shape` outlines a point set for a radius, courtyards and separate parts included, with corners that are input points; `simplify_rings` thins its rings within a tolerance without letting them cross.

`NaturalNeighbours` interpolates values given at scattered points by Sibson's coordinates, with or without a gradient at each.

```bash
cargo add axiolid-triangulate
```

- API documentation: [docs.rs/axiolid-triangulate](https://docs.rs/axiolid-triangulate)
- Reference page: [axiolid.github.io/kernel](https://axiolid.github.io/kernel/reference/crates/axiolid-triangulate)
- Source and issues: [github.com/axiolid/kernel](https://github.com/axiolid/kernel)
