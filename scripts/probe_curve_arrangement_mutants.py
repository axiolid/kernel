"""Mutation probe for the arrangement of segments and arcs (#157, ledger row F4).

Each mutant puts curves round a vertex in a wrong order, takes edges for one that are two, or a part for one that lies
elsewhere, and must turn a test red.
"""
import probe_lib

K = "crates/algorithms/planar/overlay/src/exact_arc/curves.rs"
A = "crates/algorithms/planar/overlay/src/curve_arrangement.rs"
TESTS = ["-p", "axiolid-overlay", "--test", "curve_arrangement"]

MUTANTS = [
    ("curves that touch in the order given", K, ".then_with(|| bends(a, b))", ""),
    ("the larger of two circles bends more", K, "    if sa > 0 {\n        order\n", "    if sa < 0 {\n        order\n"),
    ("a bend to the right taken for none", K, "Some((_, Sign::Negative)) => -1,", "Some((_, Sign::Negative)) => 0,"),
    ("the ways back before the ways out", K, "ordering(ask(&b.tangent, &a.tangent, true))", "ordering(ask(&a.tangent, &b.tangent, true))"),
    ("the way west with the ways east", K, "_ if ask(east, &p.tangent, false) == Sign::Positive => 0,", "_ if true => 0,"),
    ("on by the next one counter-clockwise", K, "out[(k + out.len() - 1) % out.len()]", "out[(k + 1) % out.len()]"),
    ("both arcs between two points are one", K, "(ta == tb) == same && ca.same_as(cb)", "ca.same_as(cb)"),
    ("circles through two points are one", K, "(ta == tb) == same && ca.same_as(cb)", "(ta == tb) == same"),
    ("what lies on each other stays apart", K, ".find(|&&c| is_one(&cuts[c].piece, &piece, cuts[c].ends == ends));", ".find(|&&c| c == usize::MAX && is_one(&cuts[c].piece, &piece, cuts[c].ends == ends));"),
    ("a shared edge's direction not told", K, "cuts[c].sources.push((piece.tag, same));", "cuts[c].sources.push((piece.tag, true));"),
    ("the top of an arc overlooked", K, "if chord == turn.flip() {", "if false {"),
    ("the sky under an arc's top", K, "usize::from(*turn != Sign::Negative)", "usize::from(*turn == Sign::Negative)"),
    ("the sky at a vertex before the ways east", K, "out.iter().rev().find(|&&h| eastward(h)).or(out.last())", "out.last()"),
    ("a part in the outermost face round it", K, "round.iter().max_by_key(|&&f| depth(owner[f]))", "round.iter().min_by_key(|&&f| depth(owner[f]))"),
    ("a point in a hole taken for in the face", K, "&& !holes.iter().any(inside)", ""),
    ("a point past a segment's end taken for on it", K, "                && sign(Pred::Dot(p, &piece.to, way)) == Sign::Positive\n", ""),
    ("a point on the other arc of a circle taken for on this", K, "side == turn.flip() && sign(Pred::OnCircle", "sign(Pred::OnCircle"),
    ("a loop walked backwards with the bulges as they are", A, "(edge.vertices[1], -edge.bulge)", "(edge.vertices[1], edge.bulge)"),
    ("a bulge that is no number taken", A, " && c.bulge.is_finite()", ""),
]

probe_lib.main([(*m, TESTS) for m in MUTANTS], timeout=300, reject_uncompiled=True, baseline=True)
