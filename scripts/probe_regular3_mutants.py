"""Mutation probe for the regular triangulation of points with weights (#126, ledger row E3).

Each mutant weighs a point wrongly or keeps one that is hidden, and must turn a test red.
"""
import probe_lib

D = "crates/algorithms/discrete/tetrahedralize/src/"
P, R, T, S = (D + f + ".rs" for f in ("power", "regular", "delaunay", "sos"))
TESTS = ["-p", "axiolid-tetrahedralize", "--test", "regular3", "--lib"]

MUTANTS = [
    ("weights taken the other way", P, ".sub(&less(w, v));", ".add(&less(w, v));", TESTS),
    ("a circle's fourth point in its plane", P, "        for k in 0..3 {\n            fourth[k]", "        for k in 0..1 {\n            fourth[k]", TESTS),
    ("spheres without weights", S, "    let sign = if weights.is_empty() {\n        decided(insphere(", "    let sign = if weights.len() != 1 {\n        decided(insphere(", TESTS),
    ("circles without weights", S, "    let sign = if weights.is_empty() {\n        decided(in_diametral_sphere(", "    let sign = if weights.len() != 1 {\n        decided(in_diametral_sphere(", TESTS),
    ("hidden points put in", T, "        if !self.weights.is_empty() && !self.in_conflict(start, p) {", "        if self.weights.len() == 1 && !self.in_conflict(start, p) {", TESTS),
    ("the lightest of points at one place", R, "            if weights[index] > weights[*best as usize] {", "            if weights[index] < weights[*best as usize] {", TESTS),
    ("points that vanished later not named", R, "(0..points.len()).filter(|&k| !used[k]).collect()", "(0..points.len()).filter(|&k| !used[k] && !order.contains(&(k as u32))).collect()", TESTS),
]

probe_lib.main(MUTANTS, timeout=300, reject_uncompiled=True, baseline=True)
