# axiolid-mesh-arrangement

Triangle meshes cut where they meet, exactly. Any number of meshes, open or closed, that may cross themselves and each other, overlap in a plane or touch, become triangles that meet in whole edges and corners only, each knowing how often every mesh winds round the points on either side. From that a mesh is split along another, clipped by a solid or a half-space, any number of solids are united, intersected and subtracted in one step, and a solid that crosses itself becomes one that does not. Every decision is exact; a corner that is made is rounded once.

```bash
cargo add axiolid-mesh-arrangement
```

- API documentation: [docs.rs/axiolid-mesh-arrangement](https://docs.rs/axiolid-mesh-arrangement)
- Reference page: [axiolid.github.io/kernel](https://axiolid.github.io/kernel/reference/crates/axiolid-mesh-arrangement)
- Source and issues: [github.com/axiolid/kernel](https://github.com/axiolid/kernel)
