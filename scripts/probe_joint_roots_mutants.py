"""Mutation probe for certified roots across the joints of NURBS (#209, ADR 0027).

Each mutant lets a gap through, reads the wrong pieces or their Jacobians, takes a box for done
that is not, or counts a root twice, and must turn a test red.

Not listed: the tenth a box is grown past its image, and how often. They decide only which roots
are certified, and more boxes left as candidates are allowed.
"""
import probe_lib

N = "crates/algorithms/parametric/nurbs/src/"
J, C, R, P, S = (N + f for f in (
    "certified_joint_roots.rs",
    "certified_curve_surface_intersection.rs",
    "certified_refinement.rs",
    "certified_surface_bezier.rs",
    "certified_surface_surface_intersection.rs",
))
TESTS = ["-p", "axiolid-nurbs", "--release", "--test", "joint_roots", "--test", "boundary_roots",
         "--test", "certified_surface_surface_intersection",
         "--test", "certified_curve_surface_intersection"]

MUTANTS = [
    ("a curve with a gap taken", R, "        if coordinates(&points[0]) != coordinates(&points[1]) {", "        if false {", TESTS),
    ("a cell read across a joint", R, "        let first = segment * degree + before;", "        let _ = before;\n        let first = segment * degree;", TESTS),
    ("weights out of proportion taken", P, "            && same_product(weight(a), weight(base[1]), weight(b), weight(base[0]))", "            && (weight(a), base).0 > 0.0", TESTS),
    ("a surface torn along u taken", P, "    if !(u_periodic || along_u) || !(v_periodic || along_v) {", "    if !(v_periodic || along_v) {", TESTS),
    ("the Jacobian of the last piece alone", J, "                    *both = Interval::hull([*both, with])?;", "                    *both = with;", TESTS),
    ("an image that need not lie inside", J, "    axes.all(|(b, k)| b.start < k.lower() && k.upper() < b.end)", "    axes.all(|(b, k)| b.start < k.upper() && k.lower() < b.end)", TESTS),
    ("no root across a joint looked for", C, "                if touches_joint(&here, curve, surface) {", "                if false && touches_joint(&here, curve, surface) {", TESTS),
    ("a root across a joint found from every side", C, "    across.iter().any(|other| holds(other, &at))\n        || found", "    false && across.iter().any(|other| holds(other, &at))\n        || found", TESTS),
    ("boxes given up on before a root was known kept", C, "    unresolved.retain(|left| !across.iter().any(|only| holds(only, &axes(left))));\n", "", TESTS),
    ("an edge solve centred on the patch", C, "patch.point_at(center_u, center_v)?.euclidean()?", "patch.midpoint_point()?.euclidean()?", TESTS),
    ("a box done with its edge root", C, "if let Some(only) = alone(&curve_cells, &patches, &here, &whole)? {", "if let Some(only) = alone(&curve_cells, &patches, &here, &whole)?.or(Some(here)) {", TESTS),
    ("the wrong piece of a folded surface traced", S, "    let (u, v) = (index / spans, index % spans);", "    let (u, v) = (index % spans, index / spans);", TESTS),
    ("a joint's control points read as one", S, "        usize::try_from(knots).ok()?.checked_sub(2)", "        let _ = knots;\n        Some(span)", TESTS),
]

probe_lib.main(MUTANTS, timeout=1200, reject_uncompiled=True, baseline=True)
