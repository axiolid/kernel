"""Mutation probe for outputs that are regions (#580).

`crates/algorithms/planar/overlay/src/weld.rs` repairs all rings of a result
together where settling them one by one makes them overlap or loses a hole.
Each mutant leaves out one part and must turn `tests/settled_regions.rs` red.

Not probed: `FillRule::NonZero` for `Positive` in `weld.rs`. The two differ where
a hole comes to lie over another or outside its outline by less than the
tolerance, and settling removes such slivers either way.

Runs on `scripts/probe_lib.py`: each mutant in its own process group under a
timeout that kills the group, the source always restored, and a missing or
ambiguous anchor aborts the probe. A mutant that does not compile counts as
BROKEN, not killed.
"""
import probe_lib

D = "crates/algorithms/planar/overlay/src/"
W, S, E = D + "weld.rs", D + "settle.rs", D + "exact_overlay.rs"
T = [["-p", "axiolid-overlay", "--release", "--test", "settled_regions"]]

MUTANTS = [
    ("overlapping rings returned as they are", W,
     "    let apart = !settled.lost && nesting::check(&settled.polygons).is_ok();",
     "    let apart = !settled.lost;", T),
    ("vertices not merged across rings", W,
     "    merge(&mut rings, MERGED * eps);", "    let _ = merge;", T),
    ("edges not led through near vertices", W,
     "    lead_through(&mut rings, eps);", "    let _ = lead_through;", T),
    ("a wedged hole lost without a word", S,
     "            None => lost = true,", "            None => lost = false,", T),
    ("a ring snapped into crossing itself is kept", E,
     "        if pinched || (*ring != original[index] && first_touching_pair(ring, 0.0).is_some()) {",
     "        let _ = first_touching_pair;\n        if pinched {", T),
]

probe_lib.main(MUTANTS, timeout=900, reject_uncompiled=True)
