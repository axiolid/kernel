"""Mutation probe for the side a graph face's flags and loop put it on (#500, #531, ADR 0115).

Each mutant reads a flag or a loop's direction another way and must turn a test
red.
"""
import probe_lib

B = "crates/execution/compile/src/brep.rs"
P = "crates/execution/compile/src/brep/pole.rs"
TESTS = ["-p", "axiolid-mesh-compile", "--release", "--lib", "--test", "reversed_faces", "--test", "pole_faces",
         "--test", "brep_tessellation"]

MUTANTS = [
    ("a reversed plane turned twice", B, "    let flip = flip != loop_runs_about_face(ctx, face, &rings[0]);\n", ""),
    ("a reversed plane never turned by its flag", B, "    newell_normal(outer.iter().map(|&(_, point)| point)).dot(normal) < 0.0", "    newell_normal(outer.iter().map(|&(_, point)| point)).dot(normal) != 0.0"),
    ("a bound turns a curved face", B, "    out.winding_reversed = outer_turned && ctx.facing == Facing::Loop;", "    out.winding_reversed = outer_turned;"),
    ("a bound that turns a forward loop clockwise ignored", B, "                out.winding_reversed = clockwise == Some(true);", "                out.winding_reversed = false;"),
    ("a turned loop read as it is stored", B, "            .map(|about_surface| about_surface != turned);", "            .map(|about_surface| about_surface || turned);"),
    ("the other side of the meridians", P, "    let side = if rises == anticlockwise { -1.0 } else { 1.0 };", "    let side = if rises == anticlockwise { 1.0 } else { -1.0 };"),
    ("a reversed face taken as STEP has it", P, "ctx.reversed_loops.map(|sense| sense == LoopSense::Surface)", "Some(ctx.reversed_loops == Some(LoopSense::Surface))"),
    ("reversed planes that disagree", P, "        if found.is_some_and(|other| other != sense) {", "        if false && found.is_some_and(|other| other != sense) {"),
    ("a plane's bound not turned", P, "* if bound.orientation == Orientation::Forward {", "* if bound.outer {"),
    ("two meridians along each other", P, "    if width <= angular || width >= period - angular {", "    if false {"),
    ("the rest of a sphere meshed as what its loop encloses", P, "        if (shoelace > 0.0) != anticlockwise && closed {", "        if false && (shoelace > 0.0) != anticlockwise && closed {"),
]

probe_lib.main([(*m, TESTS) for m in MUTANTS], timeout=1800, reject_uncompiled=True, baseline=True)
