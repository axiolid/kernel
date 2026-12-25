"""Mutation probe for frame laws read through certified tables (#522, #394, ADR 0082).

Each mutant drops a charge, reads the wrong side of a seam, admits a plan it must not,
or builds a table that does not reach, and must turn the reader's unit tests, the table's
`tests/station_frame_law_vertical.rs` or, for a chain in the plane, `station_frame_law_chain.rs` red. Not probed, as no test can tell them apart:

- the error of the tangent at a span's middle in the horizontal floor (`middle_error`):
  it takes about `1e-8` off a floor whose own slack is the span's whole turning;
- the rounding of the points and axes, about `1e-14`, below every table's own error;
- which rung a table is built to first: any that reaches is as good.
"""
import probe_lib

EVAL = "crates/algorithms/parametric/evaluate"
R = f"{EVAL}/src/station/certify/tabled.rs"
H = f"{EVAL}/src/bound/heights.rs"
P = f"{EVAL}/src/bound/elevated_positions.rs"
F = f"{EVAL}/src/station/frame_bound.rs"
RATES = f"{EVAL}/src/station/frame_bound/rates.rs"
ERROR = f"{EVAL}/src/station/frame_bound/error.rs"
BANK = f"{EVAL}/src/banked.rs"
TESTS = [["-p", "axiolid-evaluate", "--all-features", "--lib"],
         ["-p", "axiolid-evaluate", "--all-features", "--test", "station_frame_law_vertical"]]
CHAIN = [["-p", "axiolid-evaluate", "--all-features", "--test", "station_frame_law_chain"]]
JUMP = [["-p", "axiolid-evaluate", "--all-features", "--test", "chain_position_table"]]
C = f"{EVAL}/src/bound/chain_positions.rs"

MUTANTS = [
    ("the read point's distance from the exact one dropped", R,
     "        let point = (frame.point - point).length() + error + POINT_ROUNDING * scale;\n",
     "        let point = error + POINT_ROUNDING * scale;\n"),
    ("the table's own point error dropped", R,
     "        let point = (frame.point - point).length() + error + POINT_ROUNDING * scale;\n",
     "        let point = (frame.point - point).length() + 0.0 * error + POINT_ROUNDING * scale;\n"),
    ("the table's tangent error dropped", R,
     "        let r_t = 2.0 * e1 / size + AXIS_ROUNDING;\n",
     "        let r_t = AXIS_ROUNDING;\n"),
    ("the roll's share of the grade's error dropped", R,
     "Some((axes.roll, sine * e1 / floor.sqrt()))", "Some((axes.roll, 0.0))"),
    ("a banked curve's laws read past a seam", R,
     "                let read = if side == SeamSide::Incoming {\n",
     "                let read = if false {\n"),
    ("a skewed circle is read", R,
     "        Curve2::Circle(circle) => profile && orthonormal(&circle.frame),\n",
     "        Curve2::Circle(_) => profile,\n"),
    ("a closed-form profile over a line is read through a table", R,
     "        Curve2::Line(_) => profile,\n", "        Curve2::Line(_) => true,\n"),
    ("no table beyond the last rung that is certified", R,
     "            .or_else(|| self.built(end))\n", ""),
    ("a rung short of what is asked", R,
     "        .find(|&at| at >= end)\n", "        .find(|_| true)\n"),
    ("a height read past a seam", H,
     "            SeamSide::Incoming => self.pieces.partition_point(|p| p.start < d).max(1),\n",
     "            SeamSide::Incoming => self.pieces.partition_point(|p| p.start <= d),\n"),
    ("a closed-form grade read past a seam", P,
     "                    SeamSide::Incoming => crate::elevation::leaf_before(law, d)?,\n", ""),
    ("the pivot read past a seam", P,
     "crate::banked::pivot_jet(b, d, true)?", "crate::banked::pivot_jet(b, d, false)?"),
    ("no bend beside a seam of the curvature law", H,
     "            Some(read) => read.bend_error(d - piece.start),\n", "            Some(_) => None,\n"),
    ("a bend error without the third derivative", H,
     "    z3 * off + 3.0 * z1 * z2 * h + ROUNDING * z2\n", "    3.0 * z1 * z2 * h + ROUNDING * z2\n"),
    ("a banked run bounded as an unrolled one", F,
     "    let (bounds, middle, error) = reader.derivatives(lo, hi)?;\n    let kind = match reader.banked() {\n",
     "    let (bounds, middle, error) = reader.derivatives(lo, hi)?;\n    let kind = match reader.banked().filter(|_| false) {\n"),
    ("a station needs a run's derivatives", ERROR,
     "            Slot::Tabled(reader) => tabled_station(reader, piece, u, reading)?,\n", ""),
    ("the rates without the grade's error", RATES,
     "                        velocity_error: errors.0 * stretch(&at.piece)?,\n",
     "                        velocity_error: 0.0,\n"),
    ("the rates without the bend's error", RATES,
     "                        acceleration_error: errors.1 * stretch(&at.piece)?,\n",
     "                        acceleration_error: 0.0,\n"),
    ("the twist without the roll's error", RATES,
     "roll_within(&at.piece, reader.banked(), m, raw, errors)",
     "roll_within(&at.piece, reader.banked(), m, raw, (0.0, 0.0))"),
    ("the roll rate without its grade's error", BANK,
     "(ds * ev + dg * ew) / root + steepest", "(dg * ew) / root + steepest"),
    ("the roll rate without its bend's error", BANK,
     "(ds * ev + dg * ew) / root + steepest", "(ds * ev) / root + steepest"),
    ("the roll rate without the slope of its cosine", BANK,
     " / root + steepest * widest * dg * ev / (floor * root)", " / root"),
    ("a chain in the plane without a table", R,
     "        StationCurve::Two(plan @ Curve2::Chain(_)) => {\n",
     "        StationCurve::Two(plan @ Curve2::Chain(_)) if !plan.eq(plan) => {\n", CHAIN),
    ("a chain in the plane read as one that rises", R,
     "ElevationLaw::constant_grade(0.0, 0.0)", "ElevationLaw::constant_grade(0.0, 1e-6)", CHAIN),
    ("a chain in a stretched frame read", R,
     "        Curve2::Chain(chain) => orthonormal(&chain.start),\n",
     "        Curve2::Chain(_) => true,\n", CHAIN),
    ("a jump of the curvature read from the left alone", C,
     "        SeamSide::Outgoing => at <= m + near,\n", "        SeamSide::Outgoing => at < m - near,\n", JUMP),
    ("a jump missed by a rounding step", C,
     "        SeamSide::Outgoing => at <= m + near,\n", "        SeamSide::Outgoing => at <= m,\n", JUMP),
]

probe_lib.main(MUTANTS, tests=TESTS, timeout=900)
