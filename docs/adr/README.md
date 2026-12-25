# Architecture decisions

These records capture durable choices that preserve Axiolid’s format-neutral, pure-Rust, feature-tiered design. A decision record explains its context, boundary, alternatives, consequences, and follow-up risks; it is not a changelog.

Package names and paths in older accepted records describe the tree at the time of the decision. Status and amendment notes govern conflicts; [ADR 0035](./0035-nested-ownership-and-capability-contracts.md) and the [implemented crate map](../architecture/current-target-crate-map.md) are authoritative for current ownership.

| ADR | Decision |
| --- | --- |
| [0001](./0001-axiolid-ifc-split-and-kernel-contract.md) | IFC split and kernel contract |
| [0002](./0002-hardware-abstraction-and-backend-selection.md) | Hardware abstraction and backend selection |
| [0003](./0003-pure-rust-mesh-boolean.md) | Pure-Rust mesh Boolean direction |
| [0004](./0004-package-layout-and-backend-features.md) | Package layout and backend features |
| [0009](./0009-layered-geometry-dag.md) | Layered geometry DAG and operation providers |
| [0011](./0011-native-accelerator-backends-out-of-tree.md) | Native accelerator backends out of tree |
| [0012](./0012-scalar-reference-ownership.md) | Scalar reference ownership |
| [0013](./0013-deferred-performance-techniques.md) | Deferred performance techniques |
| [0014](./0014-adopt-boolmesh-mesh-boolean.md) | Adopt Boolmesh as mesh Boolean provider |
| [0015](./0015-adopt-earcut-polygon-triangulation.md) | Adopt Earcut for polygon triangulation |
| [0016](./0016-predicate-ownership-and-adopted-implementations.md) | Predicate ownership and adopted implementations |
| [0017](./0017-solid-boolean-contract-before-implementation.md) | Solid boolean semantics defined before implementation |
| [0018](./0018-curve-evaluation-in-the-scalar-reference.md) | Curve evaluation belongs to the scalar reference |
| [0019](./0019-validate-and-refine-nurbs-on-the-scalar-read-path.md) | Validate and refine NURBS on the scalar read path |
| [0020](./0020-exact-brep-kernel-model.md) | Exact B-rep is the kernel model; tessellation is an output |
| [0021](./0021-capability-seams-live-in-the-kernel.md) | ~~Capability seams live in `axiolid-kernel`; retire `axiolid-sweep`~~ — superseded by 0023 |
| [0022](./0022-general-nurbs-kernel-capability.md) | General NURBS algorithms are a kernel capability |
| [0023](./0023-solid-generation-is-an-l2-crate.md) | Solid generation is an L2 crate, not part of the compiler |
| [0024](./0024-exact-brep-result-contracts.md) | Exact B-rep results own analytic supports and trims |
| [0025](./0025-certified-nurbs-subdivision-oracle.md) | Certified NURBS queries use outward-rounded subdivision |
| [0026](./0026-certified-planar-nurbs-root-isolation.md) | Planar NURBS roots require interval existence proofs |
| [0027](./0027-certified-nurbs-curve-surface-root-isolation.md) | Curve/surface roots require bounded transverse existence proofs |
| [0028](./0028-certified-affine-surface-surface-tracing.md) | Affine surface/surface traces compose exact identities and certified boundary roots |
| [0029](./0029-certified-trace-topology-integration.md) | Certified finite traces become split faces plus embedded curves |
| [0030](./0030-globally-certified-surface-projection.md) | Surface closest-point certificates require bounded global branch-and-bound |
| [0031](./0031-verified-periodic-curve-views.md) | Periodic curve behavior is an opt-in verified view |
| [0032](./0032-explicit-periodic-bspline-surfaces.md) | Periodic B-spline surfaces use an explicit cyclic schema |
| [0033](./0033-mesh-plane-section-contract.md) | Mesh plane sections are an explicit approximation tier |
| [0034](./0034-authored-open-profile-contract.md) | Authored open profiles are graph declarations, not areas |
| [0035](./0035-nested-ownership-and-capability-contracts.md) | Physical layout follows ownership; contracts remain provider-neutral |
| [0036](./0036-use-case-specific-compilation-closures.md) | Minimal dependency closures are packages and machine-checked promises |
| [0037](./0037-mapped-3d-verification-oracle.md) | Mapped 3D certificates require an independent verification oracle |
| [0038](./0038-constructed-intersection-curves.md) | Constructed intersection curves carry certified topology |
| [0039](./0039-downstream-integration-contract.md) | Downstream profiles share a versioned, typed capability handshake |
| [0040](./0040-versioned-c-abi-boundary.md) | Native consumers use a versioned, allocation-neutral C ABI |
| [0041](./0041-cmake-and-native-release-bundles.md) | CMake consumers share one target across immutable source and native archives |
| [0042](./0042-black-box-downstream-compatibility-gate.md) | Downstream compatibility is an executable black-box gate |
| [0043](./0043-release-version-and-changelog-automation.md) | Release version/changelog rollover is a checked, reviewed script |
| [0044](./0044-pointcloud-representation-and-reconstruction.md) | Pointcloud representation and reconstruction extend the discrete-family DAG |
| [0045](./0045-boolean-construction-arithmetic.md) | Boolean construction arithmetic is f64; predicates verify, they do not construct |
| [0046](./0046-exact-boolean-interpenetrating-solids.md) | Exact boolean path for interpenetrating solids |
| [0047](./0047-absorb-mesh-boolean.md) | Absorb the mesh boolean into the provider crate |
| [0048](./0048-coplanar-seam-merging.md) | Coplanar seam merging across chained booleans |
| [0065](./0065-ownership-replaces-mutable-mirror-types.md) | Ownership replaces read-only/mutable type pairs |
| [0066](./0066-domain-interpretations-stay-downstream.md) | Domain interpretations stay downstream of the kernel |
| [0067](./0067-crates-version-independently.md) | Crates version independently |
| [0068](./0068-exact-number-type.md) | Exact numbers: num-bigint integers under an owned filtered layer |
| [0069](./0069-arc-boolean-path.md) | Arc booleans: keep cavalier_contours, scaled; exact path later |
| [0070](./0070-exact-arc-booleans.md) | Exact arc booleans replace cavalier_contours |
| [0071](./0071-sinusoid-pcurves.md) | Sinusoid pcurves for plane cuts across cylinders |
| [0072](./0072-column-solids.md) | Column solids over one planar arrangement |
| [0073](./0073-curved-face-mass-properties.md) | Exact mass properties over curved faces by Green's theorem |
| [0074](./0074-certified-boundary-distance.md) | Certified boundary distance by branch and bound |
| [0075](./0075-general-brep-boolean.md) | General B-rep boolean: our own general-fuse pipeline |
| [0076](./0076-ruled-quadric-sections.md) | Ruled quadric sections: exact quartic intersection curves |
| [0077](./0077-implicit-section-curves.md) | Implicit section curves: certified tracing of analytic sections |
| [0078](./0078-context-lives-beside-the-code.md) | Context lives beside the code; open work lives in issues |
| [0079](./0079-least-squares-fitting-uses-the-numeric-substrate.md) | Least-squares fitting lives in axiolid-nurbs and depends on axiolid-numeric |
| [0080](./0080-exact-compiler-cuts-placed-openings-with-the-general-boolean.md) | The exact compiler cuts placed openings with the general boolean |
| [0081](./0081-banked-curves-name-their-cant-convention.md) | Banked curves name their cant convention |
| [0082](./0082-stations-measure-in-their-basis-curves-convention.md) | Stations measure in their basis curve's convention |
| [0083](./0083-profile-caps-use-a-certified-ear-clipper.md) | Profile caps use a certified ear clipper |
| [0084](./0084-bounded-half-space-boundaries-are-profiles.md) | Bounded half-space boundaries may be profiles |
| [0085](./0085-geometry-graph-wire-format.md) | The geometry graph has a versioned wire format |
| [0086](./0086-curved-faces-invert-their-edges-without-pcurves.md) | Curved faces without pcurves invert their shared edge samples |
| [0087](./0087-disc-morphology-has-an-exact-and-a-fast-mode.md) | Disc morphology has an exact and a fast mode |
| [0088](./0088-planar-overlay-takes-a-memory-budget.md) | The planar overlay takes a memory budget from ExecutionOptions |
| [0089](./0089-dual-licence-with-a-commercial-option.md) | Axiolid is dual-licensed with a commercial option |
| [0090](./0090-mesh-hidden-line-drawings.md) | Mesh hidden-line drawings decide visibility exactly in the view's affine frame |
| [0091](./0091-mesh-sections-report-in-plane-regions-and-open-chains.md) | Mesh sections report in-plane faces as regions and cut curves as chains |
| [0092](./0092-mesh-sections-report-the-solids-cut-as-closed-regions.md) | Mesh sections report the solid's cut as closed regions |
| [0093](./0093-mesh-sections-merge-in-plane-faces-on-an-exact-arrangement.md) | Mesh sections merge in-plane faces on an exact arrangement |
| [0094](./0094-visible-face-regions-share-the-hidden-line-view-and-an-exact-arrangement.md) | Visible face regions of meshes share the hidden-line view and an exact arrangement |
| [0095](./0095-profiles-are-validated-on-their-lowered-arc-rings.md) | Profiles are validated on their lowered arc rings |
| [0096](./0096-a-union-decides-operand-contact-at-the-linear-tolerance.md) | A union decides operand contact at the linear tolerance |
| [0097](./0097-ruled-surfaces-are-a-graph-relation-between-two-curve-sides.md) | Ruled surfaces are a graph relation between two curve sides |
| [0098](./0098-a-union-the-mesh-cut-cannot-settle-is-decided-by-the-exact-compiler.md) | A union the mesh cut cannot settle is decided by the exact compiler |
| [0099](./0099-mesh-volume-over-oriented-edge-cycles.md) | Mesh volume over oriented edge cycles |
| [0100](./0100-exact-arrangements-are-snap-rounded-to-the-binary64-grid.md) | Exact arrangements are snap-rounded to the binary64 grid |
| [0101](./0101-a-curve-relations-parameter.md) | A curve relation's parameter |
| [0102](./0102-a-clip-is-cut-in-its-subjects-frame-and-a-difference-keeps-no-skin-within-rounding.md) | A clip is cut in its subject's frame, and a difference keeps no skin within rounding |
| [0103](./0103-b-rep-faces-on-swept-and-ruled-surface-relations.md) | B-rep faces on swept and ruled surface relations |
| [0104](./0104-a-regions-rings-lie-apart-and-nested.md) | A region's rings lie apart and nested |
| [0105](./0105-drawings-join-the-discrete-and-application-bundles.md) | Drawings join the `discrete` and `application` bundles |
| [0106](./0106-planar-face-groups-are-derived-exactly-and-group-boundaries-are-drawn.md) | Planar face groups are derived exactly, and group boundaries are drawn |
| [0107](./0107-perspective-views-share-the-hidden-line-and-visible-face-traits.md) | Perspective views share the hidden-line and visible-face traits |
| [0108](./0108-minkowski-sums-are-read-from-the-term-edges-that-can-bound-them.md) | Minkowski sums are read from the term edges that can bound them |
| [0109](./0109-free-faces-close-gaps-with-reported-bridges-on-the-exact-arrangement.md) | Free faces close gaps with reported bridges on the exact arrangement |
| [0110](./0110-edges-without-pcurves-are-inverted-onto-surface-relations.md) | Edges without pcurves are inverted onto surface relations |
| [0111](./0111-see-through-triangles-in-hidden-lines-and-visible-faces.md) | See-through triangles in hidden lines and visible faces |
| [0112](./0112-faces-that-reach-a-pole-of-their-surface.md) | Faces that reach a pole of their surface |
| [0113](./0113-height-fields-are-overlaid-exactly.md) | Height fields are overlaid exactly |
| [0114](./0114-point-sets-are-outlined-by-exact-alpha-shapes.md) | Point sets are outlined by exact alpha shapes and thinned on a fixed grid |
| [0115](./0115-the-side-of-a-graph-face.md) | The side of a graph face, from its flags and its loop |
| [0116](./0116-node-families-and-where-a-refusal-arose.md) | Node families, side tables and where a refusal arose |
| [0117](./0117-triangle-meshes-are-cut-in-one-exact-arrangement.md) | Triangle meshes are cut in one exact arrangement |
| [0118](./0118-tetrahedra-come-from-one-delaunay-triangulation.md) | Tetrahedra come from one exact Delaunay triangulation |
| [0119](./0119-form-features-are-tools-and-checked-booleans.md) | Form features are tool solids and checked booleans |
| [0120](./0120-offsets-and-drafts-give-a-solid-other-surfaces.md) | Offsets and drafts give a solid other surfaces |
| [0121](./0121-mending-joins-and-unites-and-fits-nothing.md) | Mending joins and unites, and fits nothing |
| [0122](./0122-clip-planes-are-sign-questions-and-cut-no-mesh.md) | Clip planes are sign questions and cut no mesh |
| [0123](./0123-exact-hidden-lines-are-curves-cut-by-rays.md) | Exact hidden lines are curves, decided by rays between their meetings |
