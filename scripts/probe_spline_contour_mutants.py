"""Mutation probe for contours of B-spline surfaces and lines against them (#569).

Each mutant misplaces the contour, loses a meeting of a line, or takes a place for the nearest that is not, and must
turn a test red.

Not probed, because no test tells it apart: the bound that a fold's piece holds one curve on which the first coordinate is
zero. The walk along that curve gives up near where a second one would be, and no line has been found that needs both.
"""
import probe_lib

R = "crates/algorithms/parametric/nurbs/src/"
CONTOUR, RAYS, FIELD = (R + f + ".rs" for f in ("contour", "rays", "spline_field"))
DOMAIN = "crates/algorithms/query/measure/src/exact_domain.rs"
CURVES = ["-p", "axiolid-nurbs", "--test", "contour"]
LINES = ["-p", "axiolid-nurbs", "--test", "surface_rays"]
DRAWING = ["-p", "axiolid-exact-hidden-lines", "--test", "cuts", "free_form"]

MUTANTS = [
    ("a weighted surface's normal without its weights", CONTOUR, "one.add(&two, 1.0).add(&three, 1.0)", "one", CURVES),
    ("an eye taken for the origin", CONTOUR, "Viewer::Eye(eye) => eye,", "Viewer::Eye(_) => Point3::ZERO,", CURVES),
    ("patches of unlike width with unlike slopes", FIELD, "as Scalar / width;", "as Scalar + 0.0 * width;", CURVES),
    ("a crease taken for a contour that ends", CONTOUR, "if creased(&field, 1e-9 * most) {", "if false {", CURVES),
    ("a flat sheet seen edge-on traced", CONTOUR, "if size <= 1e-11 * most {", "if false {", CURVES),
    ("a window's border passed", CONTOUR, "curves.iter().flat_map(|c| c.clipped(lo, hi))", "curves.iter().flat_map(|c| c.clipped(Point2::new(u0, v0), Point2::new(u1, v1)))", CURVES),
    ("every piece holds one meeting at most", RAYS, "if regular(&turns) {", "if true {", LINES),
    ("beside a fold a box is enough", RAYS, "if passes_by(&net) {", "if false {", LINES),
    ("a touch is no hit", RAYS, "Fold::Touch(ends, s)\n", "Fold::Clear\n", LINES),
    ("two crossings beside a fold are none", RAYS, "if height * bend > 0.0 {", "if true {", LINES),
    ("a line in the surface is a hit", RAYS, "hits.retain(|h| !in_it(h));", "", LINES),
    ("a meeting on a border counted twice", RAYS, "Some(self.joined(hits, close, 1e-5))", "Some(self.joined(hits, -1.0, 1e-5))", LINES),
    ("the first foot found is the nearest", RAYS, "waiting.extend(halves);", "", LINES),
    ("every piece has one foot", RAYS, "if depth >= DEEPEST || hollow(&net, p) {", "if true {", LINES),
    ("the slope of a weighted patch as if it had none", RAYS, "u: (flat(du) - at * du[3]) / h[3],", "u: flat(du) / h[3],", LINES),
    ("a turn right on a sample missed", DOMAIN, "if i < n && (now.x == 0.0 || now.y == 0.0) {", "if false && i < n {", ["-p", "axiolid-brep-boolean", "--test", "face_domain"]),
    ("a traced contour's cusps overlooked", "crates/algorithms/query/exact-hidden-lines/src/scene.rs", "(DrawnCurve::Curve(Curve3::ImplicitSection(_)), &[f, ..]) => {", "(DrawnCurve::Curve(Curve3::ImplicitSection(_)), &[f, ..]) if f == usize::MAX => {", ["-p", "axiolid-exact-hidden-lines", "--test", "oracle", "free_form"]),
    ("a roof seen from nowhere on it", "crates/algorithms/query/exact-hidden-lines/src/shape.rs", "Sight::Along(d) => Viewer::Direction(d),", "Sight::Along(d) => Viewer::Eye(d),", DRAWING),
]

probe_lib.main(MUTANTS, timeout=600, reject_uncompiled=True, baseline=True)
