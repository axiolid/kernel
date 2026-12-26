"""Mutation probe for results kept between compilations (#213).

A kept mesh may stand for a node only where everything it depends on is the same.
Each mutant leaves one such thing out, in the contents of nodes
(`axiolid-model`'s `content.rs`) or the key of a result
(`axiolid-mesh-compile`'s `cached.rs`), or keeps too little to be of use, and
must turn the tests red.

Runs on `scripts/probe_lib.py`: each mutant in its own process group under a
timeout that kills the group, the source always restored, and a missing or
ambiguous anchor aborts the probe. A mutant that does not compile counts as
BROKEN, not killed.
"""
import probe_lib

M = "crates/representations/modeling/graph/src/content.rs"
C = "crates/execution/compile/src/cached.rs"
WIRE = [["-p", "axiolid-model", "--features", "serde", "--test", "wire"]]
CHAIN = [["-p", "axiolid-mesh-compile", "--features", "cache", "--test",
          "flush_openings_in_a_leaning_face"]]
CACHED = [["-p", "axiolid-mesh-compile", "--features", "cache", "--test", "cached"]]

MUTANTS = [
    ("a reference written as nothing", M,
     "        self.number(content.0);\n", "        let _ = content.0;\n", WIRE),
    ("a reference written by its place", M,
     "        if name != REFERENCE {", "        if name == name {", WIRE),
    ("signs of zero lost", M,
     "serialize_f64: f64 => f64::to_bits;",
     "serialize_f64: f64 => |v| (v + 0.0).to_bits();", WIRE),
    ("variants not told apart", M,
     "        _: &'static str,\n        value: &T,\n    ) -> Result<(), Unreadable> {\n"
     "        self.serialize_u32(index)?;\n",
     "        _: &'static str,\n        value: &T,\n    ) -> Result<(), Unreadable> {\n"
     "        let _ = index;\n", [CACHED[0], WIRE[0]]),
    ("what a content is built from forgotten", M,
     "                kept.extend(known.below.iter().copied());", "                let _ = &known.below;",
     WIRE + CACHED),
    ("a result kept whatever its budget", C,
     "        Some((*self.contents.get(key.id)?, key.budget_bits()))",
     "        let _ = key.budget_bits();\n        Some((*self.contents.get(key.id)?, [0; 6]))", CACHED),
    ("a kept cut serves readers of either kind", "crates/execution/compile/src/compiler.rs",
     "            u64::from(chain),\n", "            u64::from(chain && !chain),\n", CHAIN),
    ("a cut waits for no reader (#581)", "crates/execution/compile/src/compiler.rs",
     "        chain: clips && subject && boolean(id),", "        chain: clips && subject && boolean(id) && id != id,", CHAIN),
    ("a cut waits whoever reads it", "crates/execution/compile/src/compiler.rs",
     "        shrink: budget.shrink,\n        chain: false,", "        shrink: budget.shrink,\n        chain: true,", CHAIN),
    ("a result kept whatever the policy", C,
     "            self.clear();\n        }", "        }", CACHED),
    ("a used result not marked as used", C,
     "        entry.run = self.run;", "        let _ = &entry.run;", CACHED),
    ("nothing is forgotten", C,
     "self.kept.results.retain(|_, entry| run - entry.run < runs);",
     "self.kept.results.retain(|_, entry| run - entry.run < runs || run == run);", CACHED),
]

probe_lib.main(MUTANTS, timeout=900, reject_uncompiled=True)
