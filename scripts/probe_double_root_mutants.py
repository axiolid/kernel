"""Mutation probe for the Rolle chain of contacts along a section (#397, #427).

A traced section against a surface that touches it has a root of multiplicity
2 (a tangent plane) or 4 (an osculating cylinder); moved a little it has two
simple roots or none. The roots are isolated by a Rolle chain on the
derivative tower along the curve (`root_chain.rs`, `curve_tower.rs`). Each
mutant breaks one step of the chain or the tower and must turn a test red:
`double_root` (the traced half of #381 against planes and cylinders),
`root_chain` (the chain against polynomials) or `curve_tower` (the tower
against closed forms).
"""
import probe_lib

R = "crates/algorithms/parametric/nurbs/src/root_chain.rs"
T = "crates/algorithms/parametric/nurbs/src/curve_tower.rs"
O = "crates/algorithms/parametric/nurbs/src/implicit_ops.rs"
DOUBLE = ["-p", "axiolid-nurbs", "--test", "double_root"]
CHAIN = ["-p", "axiolid-nurbs", "--lib", "root_chain"]
GAPS = ["-p", "axiolid-nurbs", "--test", "contact_gaps"]
BRIDGE = ["-p", "axiolid-nurbs", "--lib", "bridge"]
TOWER = ["-p", "axiolid-nurbs", "--lib", "curve_tower"]

MUTANTS = [
    ("the order cap lowered to 2", R,
     "pub(crate) const MAX_CONTACT_ORDER: usize = 8;",
     "pub(crate) const MAX_CONTACT_ORDER: usize = 2;",
     DOUBLE),
    ("a cluster's multiplicity read as 1", R,
     "        let m = run.iter().map(|q| q.m).sum::<usize>() + 1;",
     "        let m = 1;",
     CHAIN),
    ("an inner end allowed to sit on a root", R,
     "            if e[..k].iter().any(|x| !x.excludes_zero()) {",
     "            if false {",
     CHAIN),
    ("the depth floor returning no roots", R,
     "    if depth >= MAX_DEPTH || t1 - t0 <= MIN_WIDTH {\n"
     "        return Err(RootRefusal::Unresolved);",
     "    if depth >= MAX_DEPTH || t1 - t0 <= MIN_WIDTH {\n"
     "        return Ok(());",
     CHAIN),
    ("the node budget never spent", R,
     [("    budget.spend(1 + tower.take())?;", "    let _ = tower.take();"),
      ("    budget.spend(counted.take())?;", "    let _ = counted.take();")],
     ["-p", "axiolid-nurbs", "--lib", "root_chain::tests::the_budget_refuses_by_name"]),
    ("a split point that need not be generic", R,
     "        .find(|&m| generic(tower, m))",
     "        .find(|_| true)",
     CHAIN),
    ("the parity of a cluster unchecked", R,
     "                    if change != (cluster.m % 2 == 1) {",
     "                    if false {",
     CHAIN),
    ("a gap beside a straddling cluster never searched", R,
     "    let mut bad = to;",
     "    let mut bad = to;\n    if true {\n        return Ok((to, None));\n    }",
     CHAIN),
    ("a stretch read by its enclosures alone (#451)", T,
     "        Some(centred(&at[..=order], &over[..=order], reach))",
     "        let _ = (at, reach);\n        Some(over[..=order].iter().map(|level| level[0]).collect())",
     GAPS),
    ("the remainder of a Taylor form left out", R,
     "                _ => polynomial_range(&at[..last], reach).add(rest).both(over[0]),",
     "                _ => {\n                    let _ = rest;\n                    polynomial_range(&at[..last], reach).both(over[0])\n                }",
     CHAIN),
    ("an odd power taken for an even one", R,
     "            if last > 0 && last.is_multiple_of(2) {",
     "            if last > 0 {",
     TOWER),
    ("the coefficients of a bridge's levels without their binomials", T,
     "c[j + m].scale(binomial(j, m))",
     "c[j + m].scale(binomial(j, m).min(1.0))",
     TOWER),
    ("the cap read to one order beyond", T,
     "const BEYOND_CAP: usize = 3;",
     "const BEYOND_CAP: usize = 1;",
     ["-p", "axiolid-nurbs", "--lib", "a_contact_along_a_sine"]),
    ("the solved value's error left out of the hull", T,
     "            let slack = size / floor;",
     "            let slack = 0.0;",
     TOWER),
    ("the hull's reach along the curve dropped", T,
     "            let reach = big / floor * (f_hi - f_lo);",
     "            let reach = 0.0;",
     TOWER),
    ("distinct critical points merged into one root", R,
     "                if run.iter().filter(|q| q.m > 0).count() > 1 {",
     "                if false {",
     GAPS),
    ("a spent share of enclosures read as an answer", R,
     [("                Ok(_) if limited.left.get() == 0 => {}",
       "                Ok(_) if false => {}"),
      ("    let e = tower.enclose(lo, hi, 1).ok_or(RootRefusal::Unresolved)?;",
       "    let Some(e) = tower.enclose(lo, hi, 1) else {\n"
       "        return Ok(Some((lo, hi)));\n"
       "    };"),
      ("    let e = tower.enclose(t, t, 0).ok_or(RootRefusal::Unresolved)?;\n"
       "    Ok(e[0].excludes_zero())",
       "    Ok(tower.enclose(t, t, 0).is_some_and(|e| e[0].excludes_zero()))")],
     CHAIN),
    ("a near miss reported as a root", R,
     "                            if signed_or_refuse(tower, cluster.at)? {",
     "                            if false {",
     CHAIN),
    ("a monotone piece with a zero read as signed", R,
     "        if a.excludes_zero() && b.excludes_zero() && positive(a) == positive(b) {",
     "        if true {",
     CHAIN),
    ("the parity of gap zeros beside a dropped cluster unchecked", R,
     "                            if start > 0 && i < p.len() && sign_change != (found % 2 == 1) {",
     "                            if false {",
     CHAIN),
    ("the sign of the tower flipped on the u axis", T,
     "            Axis::U => -1.0,",
     "            Axis::U => 1.0,",
     TOWER),
    ("the derivative factor of a Taylor coefficient dropped", T,
     ".scale((m - i + 1) as Scalar)",
     ".scale((m - i) as Scalar)",
     TOWER),
    ("no order above 1 ever certifying a stretch", R,
     "(2..=MAX_CONTACT_ORDER).find(",
     "(2..2).find(",
     DOUBLE),
    ("a root's extent never narrowed by halving", R,
     "                if j == 0 {",
     "                if false {",
     CHAIN),
    # Bridge cells (#441).
    ("a bridge's cubic loses its last term", T,
     "                a.add(b).sub(rise.scale(2.0)),\n",
     "                I::point(0.0),\n", BRIDGE),
    ("a bridge's enclosure holds only its middle", T,
     "    shifted(&shifted(c, middle), reach)\n",
     "    let _ = reach;\n    shifted(c, middle)\n", BRIDGE),
    ("a bridge's free parameter stands still", T,
     "                        term[k - 1].mul(free[1])\n",
     "                        zero\n", BRIDGE),
    ("a bridge is joined to its neighbours", O,
     "        while bridge.is_none() && index < cells && own.cells[index].bridge.is_none() {\n",
     "        while index < cells && own.cells[index].bridge.is_some() == bridge.is_some() {\n", BRIDGE),
]

probe_lib.main(MUTANTS, tests=DOUBLE, timeout=1800, reject_uncompiled=True)
