#!/usr/bin/env python3
"""Prove the minimal-internal-versions release check can fail (kernel#337).

Each mutant breaks the check in `scripts/verify-packages.py`, and
`scripts/minimal_versions_fixture.py` must then give a wrong answer about one
of its crates: a sound one that has to pass, and two whose floors on an
internal crate sit below what they use. The first restates `axiolid-mesh-compile`
0.3.28, which reached the stale crate only through another one.

The fixture brings its own registry, so the probe tests the check the same way
in every state of the repository and of crates.io, a release of every crate
included (#449). The pure helpers have unit tests in
`scripts/test_release_scripts.py`.

Needs the pinned nightly (`MINIMAL_VERSIONS_TOOLCHAIN`), no network.
"""

import sys

import probe_lib

SCRIPT = "scripts/verify-packages.py"
FIXTURE = [sys.executable, "scripts/minimal_versions_fixture.py"]
SPECS = (
    '        for row in lock.get("package", [])\n'
    '        if is_internal(row["name"])%s\n'
    "    )\n\n\ndef locked_internal_versions"
)

MUTANTS = [
    (
        "only direct dependencies are lowered",
        '        "minimal-versions",\n        "update",\n',
        '        "direct-minimal-versions",\n        "update",\n',
    ),
    (
        "published internal crates are not lowered",
        SPECS % "",
        SPECS % ' and row.get("source") is None',
    ),
    (
        "external crates are lowered too",
        SPECS % "",
        SPECS % ' or row["name"] != PROBE_PACKAGE',
    ),
    (
        "a failed build is not reported",
        "            if result.returncode != 0:\n                failures.append(",
        "            if False:\n                failures.append(",
    ),
    (
        "failures are collected and dropped",
        '    if failures:\n        raise SystemExit("\\n\\n".join(failures))\n',
        "",
    ),
    (
        "the failure does not name the crate that does not build",
        "    failing = failing_crates(output) or [name]\n",
        "    failing = [PROBE_PACKAGE]\n",
    ),
    (
        "only the default features are built",
        '        sets.append(("all-features", every))\n',
        "        pass\n",
    ),
]

probe_lib.main(MUTANTS, path=SCRIPT, tests=FIXTURE, command=(), timeout=600, baseline=True)
