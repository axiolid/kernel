"""Mutation probe for point and arc-length selectors on relations (#432, ADR 0101).

Each mutant reads a selector somewhere else, takes one that names no one place, or ignores
the preference. Each must turn `tests/closed_composite_trims.rs` or `tests/arc_length_trim.rs`
red.
"""
import probe_lib

F = "crates/execution/compile/src/station/selector.rs"
TESTS = [
    ["-p", "axiolid-mesh-compile", "--test", "closed_composite_trims"],
    ["-p", "axiolid-mesh-compile", "--test", "arc_length_trim"],
]

MUTANTS = [
    ("an arc length ignores the sense", F,
     "let signed = if on.sense { length } else { -length };", "let signed = length;"),
    ("an arc length against the sense stays before the start", F,
     "                basis.length() + length\n", "                length\n"),
    ("a scaled instance keeps its source's length", F,
     "        Carried::On(_, _, false) => Err(unsupported(SELECTOR_ON_INSTANCE)),\n        Carried::On(source, _, true) =>",
     "        Carried::On(source, ..) =>"),
    ("a point is not carried back", F,
     "                Some(transform) => transform.inverse().transform_point3(point),\n                None => point,\n            };\n            at_point",
     "                Some(_) => point,\n                None => point,\n            };\n            at_point"),
    ("a piece's distance leaves out the pieces before it", F,
     "found.extend(into.into_iter().map(|into| start + into));", "found.extend(into);"),
    ("a point passed twice is its first", F,
     "                Err(unsupported(POINT_PASSED_TWICE))\n", "                Ok(first)\n"),
    ("the closing joint is a point passed twice", F,
     "            let closing = first <= near && is_closed(&basis)?;\n", "            let closing = false;\n"),
    ("a point off the plane is on the curve", F,
     "    if matches!(curve, StationCurve::Two(_)) && point.z.abs() > tolerance.linear() {\n", "    if false {\n"),
    ("a reversed piece is measured from its other end", F,
     "        if piece.reversed {\n            length - into\n        } else {\n            into\n        }\n", "        into\n"),
    ("a conic's point keeps its first turn", F,
     "        vec![t - turn, t]\n", "        vec![t]\n"),
    ("a point past the end of a piece is on it", F,
     "        if beyond.0 <= near {\n", "        if true {\n"),
    ("a polyline passes a point once", F,
     "                found.push(at);\n            }\n", "                found.push(at);\n                break;\n            }\n"),
    ("a point beside a polyline is on it", F,
     "            if on.distance(point) <= near {\n", "            if true {\n"),
    ("a Cartesian preference reads the parameter", F,
     "        TrimmingPreference::Cartesian => true,\n", "        TrimmingPreference::Cartesian => false,\n"),
    ("the first selector is not preferred", F,
     "        _ => selectors.first().is_some_and(|s| !is_parameter_kind(s)),\n", "        _ => false,\n"),
    ("a point that is not on the curve ends the search", F,
     "            None => measure()?,\n        }\n    } else {", "            None => None,\n        }\n    } else {"),
]

probe_lib.main(MUTANTS, tests=TESTS, timeout=900)
