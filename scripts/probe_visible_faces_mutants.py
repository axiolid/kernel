"""Mutation probe for the exact visible-face provider (#383, ADR 0094).

Each mutant breaks one decision the provider owes the contract (which face is
frontmost, how ties, caps, edge-on triangles, clips and the crop behave, how
regions are traced, snap-rounded, attributed and ordered, what is refused) and must
turn a test of the provider red: the conformance suite, the independent
ray-casting oracle or a unit test.

Not probed: the early exits that only save work. A pair of triangles apart
that is still asked for its chords has none, a sign known by identity is the
one the arithmetic gives, so no output shows either; `visible_site` in the
benchmarks times them.
"""
import probe_lib

FAC = "crates/algorithms/discrete/hidden-lines/src/faces/"
MOD = "crates/algorithms/discrete/hidden-lines/src/faces.rs"
LAB = FAC + "label.rs"
SEG = FAC + "segments.rs"
INT = FAC + "intersect.rs"
REG = FAC + "regions.rs"
SID = FAC + "side.rs"
PTS = "crates/algorithms/planar/exact-arrangement/src/points.rs"
BES = "crates/algorithms/planar/exact-arrangement/src/beside.rs"
ARR = "crates/algorithms/planar/exact-arrangement/src/arrangement.rs"
BVH = "crates/algorithms/query/spatial/src/bvh.rs"
PRE = "crates/algorithms/discrete/hidden-lines/src/prepare.rs"
PRO = FAC + "provider.rs"
GRP = "crates/algorithms/discrete/hidden-lines/src/groups.rs"
ARR_TESTS = ["-p", "axiolid-exact-arrangement"]
TESTS = ["-p", "axiolid-hidden-lines"]

SNAP = "crates/algorithms/planar/exact-arrangement/src/snap.rs"

MUTANTS = [
    # Which face is frontmost.
    ('equal depth occludes: one tied key kept', LAB,
     '            Ordering::Equal => best.push(surface),',
     '            Ordering::Equal => {}', TESTS),
    ('coverage sign ignores sigma', LAB,
     '    let inside = if clockwise {',
     '    let inside = if clockwise && false {', TESTS),
    ('edge-on triangles count as covering', MOD,
     '        self.planes[t].is_some() && !self.removed[t]',
     '        !self.removed[t]', TESTS),
    ('edge-on occludes in the prune', MOD,
     '            edge_on_occludes: false,',
     '            edge_on_occludes: true,', TESTS),
    ('near ignored in kept', LAB,
     '            let signs = signs_at(beside, &plane.below(near), &mut work.escalations)?;\n            kept',
     '            let signs = [Ordering::Equal; 2];\n            kept', TESTS),
    ('far ignored in kept', LAB,
     '            let signs = signs_at(beside, &plane.above(far), &mut work.escalations)?;\n            kept =',
     '            let _ = far;\n            let signs = [Ordering::Equal; 2];\n            kept =', TESTS),
    ('crop ignored', LAB,
     '        inside = both(inside, not(signs, Ordering::Less));',
     '        let _ = signs;', TESTS),
    ('cap parity always even', LAB,
     '            odd[k] ^= covered[k] && signs[k] == Ordering::Greater;',
     '            let _ = (&mut odd[k], covered[k], signs[k]);', TESTS),
    ('a triangle exactly at near counts as a cap crossing', LAB,
     '            odd[k] ^= covered[k] && signs[k] == Ordering::Greater;',
     '            odd[k] ^= covered[k] && signs[k] != Ordering::Less;', TESTS),
    ('lexicographic side point drops its third term', BES,
     '        for order in known_zero..3 {',
     '        for order in known_zero..2 {', TESTS),
    # The arrangement's input.
    ('intersection segments skipped', "crates/algorithms/discrete/hidden-lines/src/faces/provider.rs",
     '        &mut segments,\n    )?;\n    let arrangement = arrange(',
     '        &mut segments,\n    )?;\n    segments.truncate(outline_segments);\n    let arrangement = arrange(', TESTS),
    ('near-clip segments of edge-on solid triangles skipped', SEG,
     '        if let (Some(near), true) = (faces.near, faces.covers(t) || in_cap[t]) {',
     '        if let (Some(near), true) = (faces.near, faces.covers(t)) {', TESTS),
    ('pair limit unchecked for intersections', INT,
     '            .charge(found.len())',
     '            .charge(0)', TESTS),
    ('pair limit unchecked for labels', LAB,
     '        work.budget.count()?;\n        let bounds = &faces.tris[t].bounds;',
     '        let bounds = &faces.tris[t].bounds;', TESTS),
    # Gathering from the front (#489, #494) and winding (#482).
    ('the walk stops at the front of an occluder, not behind it', LAB,
     '                    *floor = floor.max(bounds.lo[2]);',
     '                    *floor = floor.max(bounds.hi[2]);', TESTS),
    ('the walk stops when one side is settled', LAB,
     '        if floor.iter().all(|&floor| bounds.hi[2] < floor) {',
     '        if floor.iter().any(|&floor| bounds.hi[2] < floor) {', TESTS),
    ('glass ends the walk', LAB,
     '        if !faces.tris[t].see_through {',
     '        if true || !faces.tris[t].see_through {', TESTS),
    ('the front-first walk is in input order', BVH,
     '                top: bounds.max.z + 0.0,',
     '                top: 0.0,', TESTS),
    ('cross-section points are numbered round the triangle', SEG,
     '    order.sort_unstable_by_key(|&k| corners[k]);',
     '    let _ = corners;', TESTS),
    ('a vertex zeroes a form by one plane alone', SID,
     '        self.x.corners.contains(&v) && self.y.corners.contains(&v)',
     '        self.x.corners.contains(&v) || self.y.corners.contains(&v)', TESTS),
    ('the right side takes the slope across from the left', BES,
     '                let right = if order == 2 { sign.reverse() } else { sign };',
     '                let right = sign;', TESTS),
    # Regions.
    ('collinear-vertex rule applies at three or more pieces', REG,
     '        if let [a, b] = others[..] {',
     '        if let [a, b, ..] = others[..] {', TESTS),
    ('rounding through f64 division instead of round_ratio', PTS,
     '        match (round_ratio(x, w), round_ratio(y, w)) {',
     '        match (Some(x.to_f64() / w.to_f64()), Some(y.to_f64() / w.to_f64())) {', TESTS),
    ('the group is ignored', MOD,
     '            group_of.extend(resolve_groups(entry, options, &mut work.escalations)?);',
     '            group_of.extend(vec![FaceGroup(0); range.triangles.len()]);', TESTS),
    ('floating components not attributed', REG,
     '                    let placed = place(points, &outlines, at, work).map_err(blame)?;',
     '                    let _ = at;\n                    let placed = 0;', TESTS),
    ('region limit unchecked', REG,
     '            if built.regions.len() >= limits.max_regions {',
     '            if false && built.regions.len() >= limits.max_regions {', TESTS),
    ('region vertex limit unchecked', REG,
     '            if vertex_total > limits.max_region_vertices {',
     '            if false && vertex_total > limits.max_region_vertices {', TESTS),
    ('holes unsorted', REG,
     '    holes.sort_by(|a, b| sequence_order(a, b));',
     '    holes.sort_by(|_, _| std::cmp::Ordering::Equal);', TESTS),
    ('outer ring reversed', REG,
     '            let outer = positions(&rings[found.outer])?;',
     '            let mut outer = positions(&rings[found.outer])?;\n            outer.reverse();', TESTS),
    # Snap rounding of the regions (ADR 0100); the snap itself is probed by
    # `probe_snap_rounding_mutants.py`.
    ('a ring is netted with the rest of its class', SNAP,
     '                while let Some((&element, _)) = rest.next_if(|&(_, &of)| of == ring) {',
     '                while let Some((&element, _)) = rest.next_if(|&(_, &of)| of == ring || of > ring) {', TESTS),
    ('snapped regions list no triangles', REG,
     '                listed.extend(&source.triangles[region]);',
     '                let _ = region;', TESTS),
    ('collapsed regions are not counted', REG,
     '                built.collapsed_regions += 1;',
     '                let _ = &built;', TESTS),
    ('collapsed holes are not counted', REG,
     '                    .filter(|&&hole| !ring_survives[hole])',
     '                    .filter(|&&hole| false && !ring_survives[hole])', TESTS),
    ('the displacement is not copied to the evidence', PRO,
     '    evidence.snap_displacement = built.snap_displacement;',
     '', TESTS),
    ('the rerouted count is not copied to the evidence', PRO,
     '    evidence.rerouted_edges = built.rerouted_edges;',
     '', TESTS),
    ('the collapsed counts are not copied to the evidence', PRO,
     '    evidence.collapsed_regions = built.collapsed_regions;',
     '', TESTS),
    # Planar face groups (#384, ADR 0106).
    ('planar groups ignore the facing test', GRP,
     '    Ok(decide(&dot, escalations)? == Ordering::Greater)',
     '    Ok(decide(&dot, escalations)? != Ordering::Less || true)', TESTS),
    ('planar groups join across every interior edge', GRP,
     '            || !same_plane_and_facing(&points(t1), &points(t2), escalations).map_err(refuse)?',
     '            || false && !same_plane_and_facing(&points(t1), &points(t2), escalations).map_err(refuse)?', TESTS),
    ('planar group id is the largest triangle', GRP,
     '        parent[r1.max(r2) as usize] = r1.min(r2);',
     '        parent[r1.min(r2) as usize] = r1.max(r2);', TESTS),
    ('planar groups never join', GRP,
     '        if t1 == t2\n',
     '        if true\n            || t1 == t2\n', TESTS),
    # What is refused.
    ('mesh limit unchecked', PRO,
     '            max_meshes: limits.max_meshes,',
     '            max_meshes: usize::MAX,', TESTS),
    ('vertex limit unchecked', PRO,
     '            max_source_vertices: limits.max_source_vertices,',
     '            max_source_vertices: usize::MAX,', TESTS),
    ('triangle limit unchecked', PRO,
     '            max_source_triangles: limits.max_source_triangles,',
     '            max_source_triangles: usize::MAX,', TESTS),
    ('mesh limit named as vertices', PRE,
     '        meshes: "visible-face meshes",',
     '        meshes: "visible-face source vertices",', TESTS),
    ('vertex limit named as triangles', PRE,
     '        vertices: "visible-face source vertices",',
     '        vertices: "visible-face source triangles",', TESTS),
    ('triangle limit named as meshes', PRE,
     '        triangles: "visible-face source triangles",',
     '        triangles: "visible-face meshes",', TESTS),
    ('intersection segments not charged as they come', INT,
     '                    if declared.saturating_add(charged) > budget {',
     '                    if false && declared.saturating_add(charged) > budget {', TESTS),
    # The arrangement.
    ('collinear segments of one end are not cut', ARR,
     '                if points.orient(shared, near, far)? == Sign::Zero {',
     '                if false && points.orient(shared, near, far)? == Sign::Zero {', ARR_TESTS),
    ('collinear segments of one end cut only the first way', ARR,
     '                    } else if points.strictly_between(shared, far, near)? {',
     '                    } else if false && points.strictly_between(shared, far, near)? {', ARR_TESTS),
    ('splits are free', ARR,
     'pub const SPLIT_SCRATCH_BYTES: usize = 64;',
     'pub const SPLIT_SCRATCH_BYTES: usize = 0;', ARR_TESTS),
]

probe_lib.main(MUTANTS, timeout=3600, reject_uncompiled=True)
