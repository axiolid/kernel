"""Mutation probe for in-plane section regions (#359, ADR 0091).

Each mutant breaks one decision of `ScalarSection::section_request`: the side
of an in-plane face, the dropped-axis orientation, what an edge in the plane
contributes, the arrangement's budgets, the half-edge walk that links boundary edges, the
outer/hole decision, ring orientation and canonical form, or the chain
normalisation. The merge itself (#366) has its own probe. The sheet mutants break what makes an open mesh
different: what a chain end lies on, the registry's topology check for a
sheet, the fold test and the orientation of a sheet's closed chain. A mutant
must turn a test red: the hand-derived cases of `tests/section_request.rs`,
the region conformance suite, or the unit tests of the region tracing.

Not listed, as equivalent: a split ring's vertices still known to the rest of
the walk (`trace.rs::split_walk`). A boundary walk does not cross itself, so its
loops nest, and a vertex inside a closed loop does not come again.
"""
import probe_lib

R = "crates/algorithms/reference/src/section/regions.rs"
Q = "crates/algorithms/reference/src/section/request.rs"
D = "crates/execution/dispatch/src/section_request.rs"
C = "crates/algorithms/reference/src/section/chains.rs"
A = "crates/algorithms/reference/src/section/arrangement.rs"
X = "crates/algorithms/planar/exact-arrangement/src/arrangement.rs"
T = "crates/algorithms/planar/exact-arrangement/src/trace.rs"
TESTS = [
    ["-p", "axiolid-reference", "--test", "section_request"],
    ["-p", "axiolid-reference", "--test", "section_conformance"],
    ["-p", "axiolid-reference", "--lib", "section"],
    ["-p", "axiolid-exact-arrangement"],
]

SEGMENT = (
    "insert_segment(\n"
    "                &mut segments,\n"
    "                Segment::new(NodeKey::Vertex(edge.0), NodeKey::Vertex(edge.1))?,\n"
    "                limits,\n"
    "            )?;"
)

MUTANTS = [
    (
        'in-plane triangle refused', Q,
        '        let zero_count = signs.iter().filter(|&&sign| sign == Sign::Zero).count();',
        '        let zero_count = signs.iter().filter(|&&sign| sign == Sign::Zero).count();\n'
        '        if zero_count == 3 {\n'
        '            return Err(GeomError::Degenerate("in-plane triangle refused".into()));\n'
        '        }',
        TESTS,
    ),
    (
        'dropped-axis sign ignored', R,
        'Ok(sign_times(projected, self.frame_sign))', 'Ok(projected)', TESTS,
    ),
    (
        'side mapping swapped', A,
        'match (facing == Sign::Positive, left, right) {',
        'match (facing != Sign::Positive, left, right) {', TESTS,
    ),
    (
        'region edge emits a cut segment', Q,
        '                if region_edge_borders_cut(*facing, *third) {',
        '                ' + SEGMENT + '\n'
        '                if region_edge_borders_cut(*facing, *third) {',
        TESTS,
    ),
    (
        'touching edge emits a cut segment', Q,
        '                    touching_edges += 1;',
        '                    touching_edges += 1;\n                    ' + SEGMENT,
        TESTS,
    ),
    (
        'touching edge not counted', Q,
        '                    touching_edges += 1;', '                    touching_edges += 0;', TESTS,
    ),
    (
        'pair budget unchecked', X,
        '        if self.used > self.max {', '        if false && self.used > self.max {', TESTS,
    ),
    (
        'outer and hole swapped', T,
        'Sign::Positive => Ok(true),', 'Sign::Positive => Ok(false),', TESTS,
    ),
    (
        'collinear region vertex kept', T,
        'if exact.orient(point(previous), point(vertex), point(next))? != Sign::Zero {',
        'if true || exact.orient(point(previous), point(vertex), point(next))? != Sign::Zero {',
        TESTS,
    ),
    (
        'cut-segment node simplified away', R,
        '            .any(|source| protected.contains(source))',
        '            .any(|_| false)',
        TESTS,
    ),
    (
        'open chain direction unnormalised', C,
        'std::cmp::Ordering::Greater => {\n'
        '            points.reverse();\n'
        '            ends.reverse();\n'
        '        }',
        'std::cmp::Ordering::Greater => {}', TESTS,
    ),
    (
        'open chain ends not swapped with the points', C,
        '            points.reverse();\n            ends.reverse();',
        '            points.reverse();', TESTS,
    ),
    (
        'protected chain vertex simplified', C,
        'ctx.region_vertices.contains(&vertex) || ctx.saddles.contains(&vertex)',
        'ctx.saddles.contains(&vertex)', TESTS,
    ),
    (
        'open chain endpoints simplified', C,
        'if !ring && (index == 0 || index == last) {',
        'if false && !ring && (index == 0 || index == last) {', TESTS,
    ),
    (
        'edge node dropped without coplanarity', C,
        'NodeKey::Edge(edge) => Ok(ctx.coplanar_edges.contains(&edge)),',
        'NodeKey::Edge(_) => Ok(true),', TESTS,
    ),
    (
        'closed chain direction ignored', C,
        'if forward == Some(false) {', 'if false && forward == Some(false) {', TESTS,
    ),
    (
        'boundary edge end misclassified', C,
        '            NodeKey::Edge(edge) if self.boundary_edges.contains(&edge) => {\n'
        '                Ok(ChainEnd::MeshBoundary)',
        '            NodeKey::Edge(edge) if self.boundary_edges.contains(&edge) => {\n'
        '                Ok(ChainEnd::InPlaneRegion)',
        TESTS,
    ),
    (
        'boundary vertex end missing', C,
        'NodeKey::Vertex(vertex) if self.boundary_vertices.contains(&vertex) => {',
        'NodeKey::Vertex(vertex) if false && self.boundary_vertices.contains(&vertex) => {',
        TESTS,
    ),
    (
        'Sheet accepts inconsistent winding', D,
        'if health.non_manifold_edges > 0 || health.inconsistent_winding_edges > 0 {',
        'if health.non_manifold_edges > 0 {', TESTS,
    ),
    (
        'sheet boundary edge in the plane not counted as touching', Q,
        '[Incidence::Off(..)] if sheet => touching_edges += 1,',
        '[Incidence::Off(..)] if sheet => touching_edges += 0,',
        TESTS,
    ),
    (
        'sheet closed chain orientation ignored', C,
        '        Sign::Negative => points.reverse(),',
        '        Sign::Negative => {}', TESTS,
    ),
    (
        'sheet chain orientation by float area', C,
        '    match exact_area_sign(points)? {',
        '    match if signed_area(points) < 0.0 {\n'
        '        Sign::Negative\n'
        '    } else {\n'
        '        Sign::Positive\n'
        '    } {',
        TESTS,
    ),
    (
        'a walk that comes back to a vertex not split there (#478)', T,
        '        if let Some(&at) = position.get(&edge.0) {',
        '        if let Some(&at) = position.get(&edge.0).filter(|_| false) {', TESTS,
    ),
    (
        'a ring that touches another at every corner counted inside it', T,
        '            Location::Outside => return Ok(false),\n            Location::Boundary => {}\n        }\n    }\n    Err(undecided_nesting())',
        '            Location::Outside => return Ok(true),\n            Location::Boundary => {}\n        }\n    }\n    Err(undecided_nesting())', TESTS,
    ),
    (
        'the rings left in the order the walks were closed', T,
        '    simple.sort_unstable_by_key(|ring| ring[0]);\n', '    simple.reverse();\n', TESTS,
    ),
    (
        'a ring not started at its smallest half-edge', T,
        '        ring.rotate_left(first);\n', '        let _ = first;\n', TESTS,
    ),
]

probe_lib.main(MUTANTS, timeout=1800, reject_uncompiled=True)
