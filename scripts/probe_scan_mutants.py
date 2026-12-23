"""Mutation probe for principal axes and scanned point sets (#133, ledger rows G3 and G6).

Each mutant takes the moments wrongly, names an axis nothing singles out, turns normals the wrong
way or misjudges a point by its neighbours, and must turn a test red.
"""
import probe_lib

D = "crates/algorithms/query/spatial/src/"
P, S, I = D + "principal.rs", D + "scan.rs", D + "points.rs"
TESTS = ["-p", "axiolid-spatial", "--test", "scan", "--test", "points"]

MUTANTS = [
    ("the moments from the origin", P, "        let d = (p - centre) / size;", "        let d = p / size;", TESTS),
    ("the centre summed from the origin", P, "    let centre = mean(mean(first));", "    let centre = mean(Point3::ZERO);", TESTS),
    ("the axes in no order", P, "    order.sort_by(|&i, &j| values[j].total_cmp(&values[i]));", "", TESTS),
    ("the axes left-handed", P, "a.cross(b).normalize()", "b.cross(a).normalize()", TESTS),
    ("a plane through a line", P, "    if b - c <= APART * a {", "    if b - c < 0.0 {", TESTS),
    ("a line through a cube", P, "    if a - b <= APART * a {", "    if a - b < 0.0 {", TESTS),
    ("a normal pointed either way", P, "    axis * largest.signum()", "    axis * -largest.signum()", TESTS),
    ("the spread for the mean square", P, "(d / farthest).powi(2)", "(d / farthest)", TESTS),
    ("pairs taken as they come", S, "    pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));", "    pairs.sort_by(|a, b| (a.1, a.2).cmp(&(b.1, b.2)));", TESTS),
    ("a turn not passed on", S, "turned_a ^ turned_b ^ opposite", "turned_a ^ turned_b", TESTS),
    ("a turn lost on the way to the root", S, "            left ^= by;", "            let _ = by;", TESTS),
    ("the top turned down", S, "                (z < 0.0) != found[k].1", "                (z > 0.0) != found[k].1", TESTS),
    ("the lowest point asked", S, "points[k].z > points[b].z", "points[k].z < points[b].z", TESTS),
    ("the deviation without its root", S, "    let limit = mean + deviations * spread.sqrt();", "    let limit = mean + 0.0 * deviations * spread.sqrt();", TESTS),
    ("points moved past the plane", S, "        points[k] - found.axes[2] * off", "        points[k] - found.axes[2] * (2.0 * off)", TESTS),
    ("points on a line given a normal", S, "        (b > 1e-10 * a).then(|| ScanNormal {", "        (b >= 0.0 * a).then(|| ScanNormal {", TESTS),
    ("a far query searched to the diagonal", I, "        let ceiling = self.span().length() + (query - near).length();", "        let _ = near;\n        let ceiling = self.span().length();", TESTS),
]

probe_lib.main(MUTANTS, timeout=600, reject_uncompiled=True, baseline=True)
