"""Mutation probe for exact partial-turn revolution (#172, C4).

Each mutant winds, places or trims the partial revolution wrongly, accepts
an angle or section that must be refused, or loses the axis handling, and
must turn a test red. `revolve_partial.rs` holds the Pappus volume and area
oracles, the audits and the cross-check against the mesh path.
"""
import pathlib

import probe_lib

ROOT = pathlib.Path(__file__).resolve().parents[1]
P = "crates/algorithms/construction/construct/src/revolve_partial.rs"
C = "crates/algorithms/construction/construct/src/revolve_contour.rs"
X = "crates/algorithms/construction/construct/src/revolve_exact.rs"
E = "crates/execution/compile/src/exact.rs"
REPORT = ["-p", "axiolid-mesh-compile", "--test", "exact_boolean_report"]
TESTS = ["-p", "axiolid-construct", "--test", "revolve_partial"]

MUTANTS = [
    ('end cap used forward', P, '        rings.iter().map(|ring| ring.end.as_slice()),\n        Orientation::Reversed,', '        rings.iter().map(|ring| ring.end.as_slice()),\n        Orientation::Forward,', TESTS),
    ('start cap used reversed', P, '        rings.iter().map(|ring| ring.start.as_slice()),\n        Orientation::Forward,', '        rings.iter().map(|ring| ring.start.as_slice()),\n        Orientation::Reversed,', TESTS),
    ('sweep range reversed', P, '    let (u0, u1) = (base + angle.min(0.0), base + angle.max(0.0));', '    let (u0, u1) = (base + angle.max(0.0), base + angle.min(0.0));', TESTS),
    ('far side swept from the near side', P, '    let base = if side > 0.0 { 0.0 } else { PI };', '    let base = 0.0;', TESTS),
    ('far-side arcs not mirrored', P, '        let bulge = side * vertex.bulge;', '        let bulge = vertex.bulge;', TESTS),
    ('downward axis read as upward', X, '            angle.map(|angle| if frame.given.y < 0.0 { -angle } else { angle }),', '            angle.map(|angle| angle),', TESTS),
    ('radial turns left-handed', P, '        Vec3::new(cos, 0.0, -sin)', '        Vec3::new(cos, 0.0, sin)', TESTS),
    ('vertex near the axis accepted', P, '        if (vertex.point.x - axis_origin.x).abs() <= epsilon {', '        if false {', TESTS),
    ('edge near perpendicular to the axis flattened', P, '                if (here.on_axis || there.on_axis)\n                    && here.height != there.height\n', '                if false\n', TESTS),
    ('half disc of one arc not split at its equator', P, '    let outer = &split_axis_semicircles(outer, axis_origin);\n', '', TESTS),
    ('arc with both ends on the axis read as a meridian', P, '        if here.on_axis && there.on_axis {\n            return Err(', '        if false {\n            return Err(', TESTS),
    ('a section of one arc on the axis called flat', P, '        if outer.vertices.iter().any(|vertex| vertex.bulge != 0.0) {', '        if false {', TESTS),
    ('sphere built as a torus', P, '                if here.on_axis || there.on_axis {\n                    // A sphere', '                if false {\n                    // A sphere', TESTS),
    ('meridian not checked for its centre', C, '    if offset.is_nan() || offset > CENTRE_ROUNDING * scale {', '    if offset.is_nan() {', TESTS),
    ('the axis frame magnitude dropped', X, '            axis_origin,\n            magnitude,\n            angle,', '            axis_origin,\n            0.0 * magnitude,\n            angle,', TESTS),
    ('segment on the axis given a wall', P, '            if here.bulge == 0.0 && here.on_axis && there.on_axis {', '            if false {', TESTS),
    ('hole walked like the outer ring', P, '    let keep = (area > 0.0) == outer;', '    let keep = area > 0.0;', TESTS),
    ('cap arc trimmed backwards', P, '                (curve3, curve2, Interval::new(start, end))', '                (curve3, curve2, Interval::new(end, start))', TESTS),
    ('wall arc trimmed to a full turn', P, '            builder.set_edge_interval(arc, Interval::new(u0, u1));', '            builder.set_edge_interval(arc, Interval::new(u0, u0 + TAU));', TESTS),
    ('torus tube centred on the axis side', P, '                    major_radius: centre.x,', '                    major_radius: centre.x - radius,', TESTS),
    ('cone slope inverted', P, '                    radius: basis.radius,\n                    semi_angle,\n', '                    radius: basis.radius,\n                    semi_angle: -semi_angle,\n', TESTS),
    ('sub-tolerance sweep accepted', P, '    if reach * angle.abs() <= epsilon {', '    if false {', TESTS),
    ('crossing section accepted', P, '    if left && right {', '    if false {', TESTS),
    ('tube reaching the axis accepted', P, '                if radius >= centre.x.abs() - Scalar::EPSILON {', '                if false {', TESTS),
    ('turn beyond a full turn not named', X, '    if angle.abs() > TAU + tolerance.linear() {', '    if false {', TESTS),
    ('an outward sector keeps its clockwise loop', P, '        if clockwise {\n            uses.reverse();', '        if false {\n            uses.reverse();', TESTS),
    ('partial turn built as a full turn', X, '        return revolve_partial(profile, frame, angle, tolerance);', '        let _ = revolve_partial;', TESTS),
    # Residues of rounding, read and reported (#465).
    ('a residue above rounding read', X, 'const ROUNDING: Scalar = 64.0 * Scalar::EPSILON;', 'const ROUNDING: Scalar = 1e-9;', TESTS),
    ('a lifted axis moves nothing', X, '2.0 * (self.lift + self.tilt * reach)', '2.0 * (0.0 * self.lift + self.tilt * reach)', TESTS),
    ('a tilted axis moves nothing', X, '2.0 * (self.lift + self.tilt * reach)', '2.0 * (self.lift + 0.0 * self.tilt * reach)', TESTS),
    ('a corner put on the axis is not reported', X, '                raise(&self.across, off * spread);\n', '                let _ = spread;\n', TESTS),
    ('a levelled edge is not reported', X, '                raise(&self.along, rise);\n', '', TESTS),
    ('an edge off perpendicular is not levelled', X, '            if contact && ring.vertices[k].bulge == 0.0 && rise > 0.0 && rise <= gate {', '            if false && contact && rise <= gate {', TESTS),
    ('a residue read at a tolerance of zero', X, '        (moved <= tolerance.linear()).then_some((solid, moved))', '        Some((solid, moved))', TESTS),
    ('the exact compiler drops the reading', E, '                self.set_report(root, BooleanReport::of_reading(kind, moved, 0.0));\n', '                let _ = (kind, moved);\n', REPORT),
]

probe_lib.main(MUTANTS, timeout=1200)
