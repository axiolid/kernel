# axiolid-decimate

Edge-collapse decimation of triangle meshes with a bounded, reported deviation.

`simplify` orders collapses by quadric error and puts each vertex where its quadric is least, so
flat ground goes at no cost and triangles stay where a surface bends. The caller states how far
the two surfaces may lie apart, and optionally a triangle budget. The result is certified, by the
steps that led to it or by the mesh Hausdorff distance, and done again with less where it misses.
An open boundary can be pinned, and edges sharper than an angle kept on their lines. The input must be an oriented
two-manifold and the output is one of the same topology.

`decimate` collapses short edges to their middles, for any triangle mesh, and never moves a vertex
further than the caller's bound; `DecimateReport` states the collapses performed, the refusals by
cause and the largest distance any vertex moved. Collapses that would invert a triangle or create a
non-manifold edge are refused.

Both are deterministic, and neither remeshes isotropically: for that and for adding triangles, see
`axiolid-refine`.

```bash
cargo add axiolid-decimate
```

- API documentation: [docs.rs/axiolid-decimate](https://docs.rs/axiolid-decimate)
- Reference page: [axiolid.github.io/kernel](https://axiolid.github.io/kernel/reference/crates/axiolid-decimate)
- Source and issues: [github.com/axiolid/kernel](https://github.com/axiolid/kernel)
