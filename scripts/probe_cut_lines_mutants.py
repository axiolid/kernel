"""Mutation probe for the lines no mesh edge carries (#474, ADR 0090).

Each mutant breaks one decision of `axiolid-hidden-lines`' `cuts.rs` (which
triangles cross, where a line runs along an edge, which outlines a cap has), one
constant beside a constructed point in `recipe.rs`, or one check of the
registry, and must turn a test red.

Not listed: the skip of a triangle certainly beyond a depth bound, which only
saves work: its lines are clipped either way.
"""
import probe_lib

H = "crates/algorithms/discrete/hidden-lines/src/"
C, V, R, P = H + "cuts.rs", H + "view.rs", H + "recipe.rs", H + "provider.rs"
D = "crates/execution/dispatch/src/hidden_lines.rs"
TESTS = ["-p", "axiolid-hidden-lines", "--test", "cut_lines"]
REGISTRY = ["-p", "axiolid-dispatch", "--all-features", "--test", "mesh_cut_lines_contract"]

MUTANTS = [
    ("a line along an edge always crosses", C,
     "            Ok(there != Ordering::Equal && there != here)", "            Ok(there != Ordering::Equal || there != here)", TESTS),
    ("a line along an edge never crosses", C,
     "            Ok(there != Ordering::Equal && there != here)", "            Ok(there != Ordering::Equal && there == here)", TESTS),
    ("a line along an edge listed from both its triangles", C,
     "self.across(edge, t).filter(|&other| t < other)", "self.across(edge, t).filter(|&other| t != other)", TESTS),
    ("two edges along each other listed from every pair", C,
     "if edges.insert((e.min(f), e.max(f))) =>", "if edges.insert((e.min(f), e.max(f))) || true =>", TESTS),
    ("two edges along each other always cross", C,
     "                if !self.crosses(e, (a, a2), (f, b, b2), spent)? {", "                if false && !self.crosses(e, (a, a2), (f, b, b2), spent)? {", TESTS),
    ("two edges along each other never cross", C,
     "                if !self.crosses(e, (a, a2), (f, b, b2), spent)? {", "                if self.crosses(e, (a, a2), (f, b, b2), spent)? {", TESTS),
    ("a reflex wedge read as its complement's outside on one side only", C,
     "turn(y, at)? == Ordering::Less || turn(at, x)? == Ordering::Less", "turn(y, at)? == Ordering::Less && turn(at, x)? == Ordering::Less", TESTS),
    ("chords not cut to their overlap", C,
     "    let from = if a0.cmp(&b0)? == Ordering::Less {", "    let from = if a0.cmp(&b0)? == Ordering::Greater {", TESTS),
    ("the lines left in the order they were found", C,
     "        out[first..].sort_by_key(|line| line.source);\n", "        out[first..].reverse();\n", TESTS),
    ("an edge from which both triangles go beyond the plane outlined", C,
     "                    if self.side(&plane, self.apex(other, edge), spent)? == Ordering::Less {", "                    if false && self.side(&plane, self.apex(other, edge), spent)? == Ordering::Less {", TESTS),
    ("a triangle that only ends on the near plane outlined", C,
     "                if !signs.contains(&Ordering::Less) {", "                if signs.iter().all(|&sign| sign == Ordering::Greater) {", TESTS),
    ("the pairs of triangles not counted", C,
     "            *spent.pairs = spent.pairs.saturating_add(found.len());\n", "", TESTS),
    ("the lines not charged", C,
     "            if spent.declared.saturating_add(charged) > budget {", "            if charged == usize::MAX {", TESTS),
    ("the denominator left out of a plane's constant", R,
     "                    here(0).sub(&k(t0, 0)),\n", "                    here(0).sub(&c(t0, 0)),\n", TESTS),
    ("the denominator left out of the near plane", R,
     "            Kind::BelowNear(near) => scaled(T::from_f64(near)).sub(&here(2)),", "            Kind::BelowNear(near) => T::from_f64(near).sub(&here(2)),", TESTS),
    ("the denominator left out of an eye's plane", R,
     "sub3(&v(at), &v(t0).map(&scaled))", "sub3(&v(at), &v(t0))", TESTS),
    ("the denominator left out of an eye's near plane", R,
     "            Kind::BelowNear(near) => scaled(T::from_f64(near)).sub(&v(at)[2]),", "            Kind::BelowNear(near) => T::from_f64(near).sub(&v(at)[2]),", TESTS),
    ("the images of constructed points compared without their weights", R,
     "        if self.perspective || constructed(self.verts, [self.a, self.b, self.c]) {", "        if self.perspective {", TESTS),
    ("the box of a constructed point not divided", V,
     "            over(&exact[2], &scale),", "            exact[2].enclosure(),", TESTS),
    ("the hidden pieces of a line always listed", P,
     "round_pieces(&verts, ends, &pieces, request.edges.hidden)", "round_pieces(&verts, ends, &pieces, true)", TESTS),
    ("a line that was not asked for passed on", D,
     "CutLineSource::Cap { triangle } if selection.caps =>", "CutLineSource::Cap { triangle } if selection.caps || true =>", REGISTRY),
    ("lines out of order passed on", D,
     '            return Err(violation("lines are not ordered by their triangles"));\n', "", REGISTRY),
    ("a triangle past its mesh passed on", D,
     "((triangle.triangle as usize) < count).then_some", "((triangle.triangle as usize) <= count).then_some", REGISTRY),
    ("a declared mesh searched all the same", C,
     "                found.retain(|b| !self.ranges[mesh].contains(b));", "                found.retain(|b| self.ranges[mesh].start <= *b);", TESTS),
    ("a declared mesh passed over where another is near", C,
     "!beside[mesh].iter().any(|other| other.overlaps(&bounds))", "beside[mesh].iter().any(|other| other.overlaps(&bounds))", TESTS),
    ("the earlier of two meshes not told of the later", C,
     "                    out[*other].push(bounds);", "                    let _ = other;", TESTS),
    ("meshes closed off too soon", C,
     "open.retain(|(_, other)| other.hi[0] >= bounds.lo[0]);", "open.retain(|(_, other)| other.lo[0] >= bounds.lo[0]);", TESTS),
    ("boxes compared in the image only", V,
     "(0..3).all(|axis| self.lo[axis]", "(0..0).all(|axis| self.lo[axis]", TESTS),
]

probe_lib.main(MUTANTS, timeout=900, reject_uncompiled=True, baseline=True)
