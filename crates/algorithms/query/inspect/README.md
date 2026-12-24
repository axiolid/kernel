# axiolid-inspect

Queries over triangle meshes: clearance between meshes, faces that nearly share a plane, point containment and winding number, ray casting, line of sight, genus, per-component topology and the homotopy of edge paths, plane detection, intersection or difference volumes with a certified error bound (a solid is checked once for many of them), and whether a mesh is the boolean of others away from their surfaces. Containment reuses the exact ray-parity test of the mesh boolean, so the two cannot disagree. Every query reports a measurement or a typed refusal and leaves the verdict ("too close", "hidden") to the caller.

```bash
cargo add axiolid-inspect
```

- API documentation: [docs.rs/axiolid-inspect](https://docs.rs/axiolid-inspect)
- Reference page: [axiolid.github.io/kernel](https://axiolid.github.io/kernel/reference/crates/axiolid-inspect)
- Source and issues: [github.com/axiolid/kernel](https://github.com/axiolid/kernel)
