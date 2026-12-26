"""Mutation probe for many sections of one mesh (#214).

A batch must answer what its requests do one by one. Each mutant leaves out a
triangle a plane meets, mixes up planes or answers, or audits too little, and
must turn `tests/section_batch.rs` or the conformance suite red.

Not probed: a wider slack or a sweep that keeps triangles it is done with, which
cost time and change no answer; and the triangles in another order, on which no
answer depends, as chains, regions and refusals are put in their own.

Runs on `scripts/probe_lib.py`: each mutant in its own process group under a
timeout that kills the group, the source always restored, and a missing or
ambiguous anchor aborts the probe. A mutant that does not compile counts as
BROKEN, not killed.
"""
import probe_lib

B = "crates/algorithms/reference/src/section/batch.rs"
R = "crates/algorithms/reference/src/section/request.rs"
D = "crates/execution/dispatch/src/section.rs"
T = [["-p", "axiolid-reference", "--test", "section_batch"]]

MUTANTS = [
    ("no slack for a tilted plane", B,
     "            let slack = 1e-14 * size", "            let slack = 0.0 * size", T),
    ("a triangle ending at the plane is done", B,
     "            open.retain(|&(highest, _)| highest >= low);",
     "            open.retain(|&(highest, _)| highest > high);", T),
    ("planes not in order", B,
     "        planes.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));", "", T),
    ("frames grouped whatever their axes", B,
     "        .chunk_by(|a, b| key(a) == key(b))", "        .chunk_by(|_, _| true)", T),
    ("vertices no triangle has are not looked at", B,
     ".filter(|(used, _)| !**used);", ".filter(|(used, _)| !**used && **used);", T),
    ("the boundary of a sheet used for a solid too", R,
     "        Some(boundary) if sheet => boundary,", "        Some(boundary) => boundary,", T),
    ("one audit whatever the role", D,
     "audits.iter().find(|(role, _)| *role == request.role)",
     "audits.iter().find(|(role, _)| *role == request.role || true)", T),
    ("a provider's missing answers are not noticed", D,
     "            if sections.len() != asked.len() {", "            if false {", T),
    ("what one provider does not support ends there", D,
     "            open = still;\n", "            open = still;\n            break;\n", T),
]

probe_lib.main(MUTANTS, timeout=900, reject_uncompiled=True)
