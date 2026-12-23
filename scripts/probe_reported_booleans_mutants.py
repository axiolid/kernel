"""Mutation probe for booleans met in building models, as reported (#519, #520, #523).

Each mutant undoes one decision: that an end made at its vertex is on its edge and
that a plane face's distance is a slab width (#519); that flush faces are told by the
part they share, and that the referee may read them as far apart as they are (#520);
that a slit is taken out of a ring, both ways, over its start and only where it runs
back on itself, and that a face left out is named (#523). `tests/reported_booleans.rs`
or the unit tests beside the code must turn red.
"""
import probe_lib

B = "crates/execution/compile/src/brep.rs"
D = "crates/execution/compile/src/deviation.rs"
S = "crates/execution/compile/src/section_angle.rs"
C = "crates/execution/compile/src/compiler.rs"
R = "crates/execution/compile/src/deviation/boolean/reverse.rs"
REPORTED = ["-p", "axiolid-mesh-compile", "--test", "reported_booleans"]
REVERSE = ["-p", "axiolid-mesh-compile", "--lib", "reverse"]
ANGLE = ["-p", "axiolid-mesh-compile", "--lib", "section_angle"]

MUTANTS = [
    ("an end at its vertex is off its edge", B,
     "                if made != authored {\n", "                if true || made != authored {\n", [REPORTED]),
    ("a plane off by rounding is no plane", D,
     '                    "plane" | WARPED_BREP_FACE | KEYHOLE_STEINER_POINT,\n',
     "                    WARPED_BREP_FACE | KEYHOLE_STEINER_POINT,\n", [REPORTED]),
    ("the referee reads flush faces no further than vertices round", C,
     "            let reach = reach.max(flush.unwrap_or(0.0).min(options.tolerance().linear()));\n",
     "", [REPORTED]),
    ("flush faces are told by their centres", S,
     "    let apart = supports_apart(a, b)?;\n", "    let apart = supports_apart(a, b).filter(|_| false)?;\n", [REPORTED]),
    ("faces apart where they share are flush", S,
     "            if signed_distance(on.0, q)?.abs() > rounding {\n",
     "            if false && signed_distance(on.0, q)?.abs() > rounding {\n", [ANGLE]),
    ("faces that share nothing are flush", S,
     "    seen.then_some(apart * (1.0 + SLACK))\n", "    (seen || true).then_some(apart * (1.0 + SLACK))\n", [ANGLE]),
    ("slits stay in the ring", R,
     "        .map(|ring| without_slits(ring, slit_reach(ring)))\n",
     "        .map(|ring| ring.clone())\n", [REPORTED, REVERSE]),
    ("a slit across the ring's start stays", R,
     "        let Some(k) = drop else { return out };\n", "        let Some(k) = drop.filter(|_| false) else { return out };\n", [REVERSE]),
    ("a stretch that goes on is a slit", R,
     "(along > 0.0 && (near - far * along).length() <= reach)",
     "((near - far * along).length() <= reach)", [REVERSE]),
    ("a face left out goes unnamed", R,
     "    if wit.skipped && distance > settle {\n", "    if false && wit.skipped && distance > settle {\n", [REVERSE]),
]

probe_lib.main(MUTANTS, timeout=1200)
