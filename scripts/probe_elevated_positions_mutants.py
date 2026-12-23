"""Mutation probe for the certified positions of elevated and banked curves
over intrinsic plans (#393, ADR 0082 amendment).

Each mutant breaks one step the bounds rest on. The table's point: the
height dropped, the pivot dropped. Its uniform error: the remainders
dropped. The chord bound of the evaluated ends: the gap of the ends dropped,
the smaller of the two ends' gaps taken, the zero-width span answered with
zero, a chain plan refused for flattening again (#438). The tube: its centre
read from the evaluator instead of the table, the named refusal of an
intrinsic profile removed. Each
must turn `evaluate/tests/elevated_positions.rs`,
`evaluate/tests/intrinsic_position_table.rs`, the tube wall's unit test
(`deviation::paths::tests`) or `compile/tests/elevated_directrix.rs` red.

Not probed, because no test can tell them apart:

- the tube's `+ e`, the table's error added to the certified distance: it
  is a thousandth of the budget, below any sampling of the tube;
- the closed-form height's and pivot's own rounding, which the table does
  not charge (about `1e-14`, as for every closed-form point in the tube
  certificate).

Every mutant runs in its own process group with a timeout that kills the
whole group, and the file is restored whatever happens.
"""
import pathlib

import probe_lib

HEIGHTS = "crates/algorithms/parametric/evaluate/src/bound/heights.rs"
ELEVATION = "crates/algorithms/parametric/evaluate/src/elevation.rs"
HEIGHT = ["-p", "axiolid-evaluate", "--lib", "heights"]

ROOT = pathlib.Path(__file__).resolve().parents[1]
TIMEOUT = 1800
EVAL = "crates/algorithms/parametric/evaluate"
TABLE = f"{EVAL}/src/bound/position_table.rs"
ELEVATED = f"{EVAL}/src/bound/elevated_positions.rs"
BOUND = f"{EVAL}/src/bound.rs"
ELEVATED_SRC = f"{EVAL}/src/elevated.rs"
PATHS = "crates/execution/compile/src/deviation/paths.rs"

POSITIONS = ["-p", "axiolid-evaluate", "--all-features", "--test", "elevated_positions"]
TABLES = ["-p", "axiolid-evaluate", "--all-features", "--test", "intrinsic_position_table"]
WALL = ["-p", "axiolid-mesh-compile", "--lib", "a_tube_wall_over_a_clothoid"]
NAMED = [
    "--release",
    "-p",
    "axiolid-mesh-compile",
    "--test",
    "elevated_directrix",
    "a_disk_under_an_intrinsic_profile",
]

MUTANTS = [
    # The table's point.
    ("the height is dropped from the point", ELEVATED,
     "        let out = (height + e, grade + rate, bend + extra);",
     "        let out = (e, grade + rate, bend + extra);", [POSITIONS]),
    ("the pivot is dropped from the point", ELEVATED,
     "        let out = (height + e, grade + rate, bend + extra);",
     "        let out = (height, grade + rate, bend + extra);", [POSITIONS]),
    # The uniform error.
    ("the uniform error drops the remainders", TABLE,
     "            self.total_remainder + self.end * (self.heading_rounding + 16.0 * Scalar::EPSILON),",
     "            0.0 * self.total_remainder\n"
     "                + self.end * (self.heading_rounding + 16.0 * Scalar::EPSILON),",
     [TABLES]),
    # The chord bound of the evaluated ends.
    ("the chord bound drops the ends' gap", ELEVATED,
     "    let out = inflate(Iv::point(law).add(Iv::point(g)).hi);",
     "    let out = inflate(Iv::point(law).add(Iv::point(0.0 * g)).hi);", [POSITIONS]),
    ("the chord bound takes the smaller end gap", ELEVATED,
     "    let g = gap(lo, SeamSide::Outgoing)?.max(gap(hi, SeamSide::Incoming)?);",
     "    let g = gap(lo, SeamSide::Outgoing)?.min(gap(hi, SeamSide::Incoming)?);",
     [POSITIONS]),
    ("a zero-width span has no gap", BOUND,
     "        if over_measured_plan(curve) {",
     "        if false && over_measured_plan(curve) {", [POSITIONS]),
    ("a chain plan is refused for flattening again", ELEVATED_SRC,
     "        Curve2::Chain(chain) => crate::chain::chain_certifies(chain),",
     "        Curve2::Chain(_) => false,", [POSITIONS]),
    # The tube.
    ("the tube reads the evaluator's centre", PATHS,
     "                table.jet3_on(s, side)\n",
     "                table.jet3_on(s, side).map(|(_, c1, c2)| {\n"
     "                    (axiolid_reference::curve::evaluate3(self.curve, s).unwrap(), c1, c2)\n"
     "                })\n", [WALL]),
    # Heights of a vertical clothoid (#481).
    # Not listed: the height's correction by the residual. Newton leaves next to
    # none, far below the table's own error.
    ("a read settles a millimetre off", HEIGHTS,
     "        let residual = 4.0 * INVERSION_TOLERANCE * end.max(1.0);\n", "        let residual = 1e-3;\n", [HEIGHT]),
    ("the table's error is not charged to the height", HEIGHTS,
     "            e + z1 * e + 0.5 * z2 * off * off + ROUNDING * height,\n", "            0.0 * e + 0.5 * z2 * off * off + ROUNDING * height,\n", [HEIGHT]),
    ("the grade is read of the start", HEIGHTS,
     "            let (sin, cos) = turn.sin_cos();\n", "            let (sin, cos) = (0.5 * turn).sin_cos();\n", [HEIGHT]),
    ("a piece is read in the whole profile's distance", HEIGHTS,
     "        let local = d - piece.start;\n", "        let local = d;\n", [HEIGHT]),
    ("a jump of the curvature has a bounded bend", ELEVATION,
     "        Scalar::INFINITY\n    } else {\n        let rate", "        0.0\n    } else {\n        let rate", [HEIGHT]),
    ("the bounds of a span are those of its first sample", HEIGHTS,
     "        let after = (index(hi) + 1e-9).ceil().clamp(0.0, steps) as usize;\n",
     "        let after = (index(lo) + 1e-9).ceil().clamp(0.0, steps) as usize;\n", [HEIGHT]),
    ("a station's frame charges an intrinsic profile nothing", ELEVATED_SRC,
     "    certifies_elevated(curve) && !crate::bound::has_intrinsic_piece(&curve.elevation)\n",
     "    certifies_elevated(curve)\n", [["-p", "axiolid-evaluate", "--test", "station_frame_law_vertical"]]),
]

probe_lib.main(MUTANTS, timeout=TIMEOUT, reject_uncompiled=True)
