"""Mutation probe for cells bounded by the feet of mesh triangles, and boxes settled by kept triangles (#563).

Each mutant takes a cell or a box for settled that is not, or loses what the shortcut is for, and must turn a test red.

Not probed: the margins of a strip and of the slabs' planes. They cover how far a foot lies from its point, a hundredth of
a facet; meshes that break only by that much were not found, so the bounds rest on the argument in `certify/cover.rs`.
Nor that a point before a crease is looked for under a triangle: were it uncovered, another crease would run between, facing
it, and what lies beyond that one is bounded with it. No mesh was found that needs the look; it stays as a second guard.
"""
import probe_lib

C = "crates/execution/compile/src/certify/cover.rs"
F = "crates/execution/compile/src/deviation/boolean/foot.rs"
B = "crates/execution/compile/src/deviation/boolean.rs"
A = "crates/algorithms/query/inspect/src/agreement.rs"
COVER = ["-p", "axiolid-mesh-compile", "--lib", "--", "certify", "deviation::boolean"]
AGREE = ["-p", "axiolid-inspect"]

MUTANTS = [
    ("edges with one triangle passed over", C, "None => creases.push([a, b, corners[(k + 2) % 3]]),", "None => {}", COVER),
    ("neighbours taken however they are wound", C, "beside.filter(|(_, o)| o.forward == first.forward)", "beside", COVER),
    ("an edge taken for shared however it is run", C, "alone(a, b).and(alone(b, a))", "alone(b, a).or(alone(a, b))", COVER),
    ("the first triangle's distance alone", C, "worst = worst.max(o.distance);", "", COVER),
    ("edges looked for within the cell alone", C, "let range = radius + strip;", "let range = 0.2 * cell.reach;", COVER),
    ("what lies beyond a crease left out", C, "worst = worst.max(piece_bound(&beyond, cell.candidates, index) + cell.stray);", "let _ = piece_bound(&beyond, cell.candidates, index);", COVER),
    ("a sphere's triangle by its corners", F, "point_triangle_distance(Point3::ZERO, x)", "radius", COVER),
    ("a triangle over a surface it is folded on", F, "(lean.abs() > turn + 8.0 * rounding / height).then_some(Over {", "(lean.abs() > 0.0).then_some(Over {", COVER),
    ("a triangle's sense turned", F, "forward: lean > 0.0,", "forward: lean < 0.0,", COVER),
    ("the clip on the wrong side of the trims", B, "(!self.inside(middle)).then(||", "self.inside(middle).then(||", COVER),
    ("the clip through the trims", B, "let level = least - self.slack - self.rounding;", "let level = least + 0.2 * (hi - lo).length();", COVER),
    ("triangles kept from two operands", A, "if *shared.get_or_insert(this) != this {", "if false {", AGREE),
    ("a triangle of the result's own passed over", A, "            let Some((face, same)) = self.twins[t as usize] else {\n                return false;\n            };", "            let Some((face, same)) = self.twins[t as usize] else {\n                continue;\n            };", AGREE),
    ("a triangle the result has not passed over", A, "if !self.kept[f as usize] {", "if false {", AGREE),
    ("other operands taken not to matter", A, "(0..1_u32 << others.len()).all(|choice| {", "(0..1_u32).all(|choice| {", AGREE),
    ("one side of the kept surface looked at", A, "if shared.is_some() { &[0, 1] } else { &[0] }", "&[0]", AGREE),
    ("turned triangles taken as they are", A, "result += if same { step } else { -step };", "result += step;", AGREE),
    ("one triangle kept twice", A, "let face = known.get_mut(key)?.pop()?;", "let face = *known.get(key)?.last()?;", AGREE),
]

probe_lib.main(MUTANTS, timeout=900, reject_uncompiled=True, baseline=True)
