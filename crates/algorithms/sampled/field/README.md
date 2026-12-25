# axiolid-field-ops

Deterministic algorithms over `axiolid-field` layered fields: scalar CPU triangle coverage, planar masks with metric dilation, erosion and connected components, clearance along the layering axis, and, behind the opt-in `navigation` feature, geometry-only route finding under an explicit agent envelope. It reports coverage, spans, components and route existence, never an application verdict such as accessibility or compliance.

```bash
cargo add axiolid-field-ops
```

- API documentation: [docs.rs/axiolid-field-ops](https://docs.rs/axiolid-field-ops)
- Reference page: [axiolid.github.io/kernel](https://axiolid.github.io/kernel/reference/crates/axiolid-field-ops)
- Source and issues: [github.com/axiolid/kernel](https://github.com/axiolid/kernel)

## Design notes

The sampler goes row by row and asks each triangle only at the cells its plan reaches; the opt-in
`parallel` feature shares the rows out to the cores and gives the same field to the last bit.
`sample_triangles_linear` asks every triangle at every cell and is the reference both are compared with.

There is no GPU coverage provider. Rows are independent, so a batch provider can be added once a
benchmark on an agreed workload shows it pays; without that evidence it would be complexity with no measured benefit.
