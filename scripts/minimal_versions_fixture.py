#!/usr/bin/env python3
"""Run the minimal-versions release check on a registry made for it (#449).

Nothing here reads crates.io. A temporary directory holds a registry of small
crates (a cargo `local-registry`, put in the place of crates.io by a temporary
CARGO_HOME) and the archives of crates "to be released", and
`check_minimal_versions` of `scripts/verify-packages.py` is asked about each:

- `axiolid-fixture-base` 0.1.0 lacks `added`, 0.1.1 has it;
- `axiolid-fixture-mid` 0.1.0 and 0.1.1 re-export base, asking for at least
  0.1.0 and 0.1.1;
- `fixture-external` 1.0.0 does not build, 1.0.1 does: an external crate stays
  where the normal resolution puts it.

To be released:

- `axiolid-fixture-sound` uses `added` through mid and asks for mid 0.1.1: it
  must pass;
- `axiolid-fixture-stale` does the same and asks for mid 0.1.0, which admits a
  base without `added`. It names base nowhere, as `axiolid-mesh-compile` 0.3.28
  did not name `axiolid-evaluate`: it must be refused by name;
- `axiolid-fixture-optional` has that stale floor behind a feature: it must be
  refused with every feature on.

Exits 0 when the check gives those three answers. The mutation probe
(`scripts/probe_minimal_versions_gate.py`) breaks the check and runs this.
Needs the pinned nightly (`MINIMAL_VERSIONS_TOOLCHAIN`), no network.
"""

from __future__ import annotations

import contextlib
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import sys
import tarfile
import tempfile

SCRIPTS = Path(__file__).resolve().parent
ADDED = "pub fn added() {}\n"
USES = "pub fn uses() { axiolid_fixture_mid::base::added() }\n"
MID = "pub use axiolid_fixture_base as base;\n"

# (name, version, {dependency: floor}, source)
PUBLISHED = [
    ("axiolid-fixture-base", "0.1.0", {}, ""),
    ("axiolid-fixture-base", "0.1.1", {}, ADDED),
    ("axiolid-fixture-mid", "0.1.0", {"axiolid-fixture-base": "0.1.0"}, MID),
    ("axiolid-fixture-mid", "0.1.1", {"axiolid-fixture-base": "0.1.1"}, MID),
    ("fixture-external", "1.0.0", {}, 'compile_error!("an old external crate");\n'),
    ("fixture-external", "1.0.1", {}, ""),
]


def verify_module():
    spec = importlib.util.spec_from_file_location("verify", SCRIPTS / "verify-packages.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def manifest(name: str, version: str, floors: dict[str, str], optional: bool = False) -> str:
    rows = ["[package]", f'name = "{name}"', f'version = "{version}"', 'edition = "2021"', ""]
    rows.append("[dependencies]")
    for dependency, floor in floors.items():
        extra = ", optional = true" if optional and dependency.startswith("axiolid") else ""
        rows.append(f'{dependency} = {{ version = "{floor}"{extra} }}')
    if optional:
        rows += ["", "[features]", 'extra = ["dep:axiolid-fixture-mid"]']
    return "\n".join(rows) + "\n"


def write_archive(directory: Path, name: str, version: str, files: dict[str, str]) -> str:
    """A `.crate` as cargo packages one; its checksum."""
    path = directory / f"{name}-{version}.crate"
    with tarfile.open(path, "w:gz") as tar:
        for relative, text in files.items():
            data = text.encode()
            row = tarfile.TarInfo(f"{name}-{version}/{relative}")
            row.size = len(data)
            tar.addfile(row, io.BytesIO(data))
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_registry(root: Path, index_path) -> None:
    index: dict[str, list[str]] = {}
    for name, version, floors, source in PUBLISHED:
        files = {"Cargo.toml": manifest(name, version, floors), "src/lib.rs": source}
        checksum = write_archive(root, name, version, files)
        dependencies = [
            {
                "name": dependency,
                "req": f"^{floor}",
                "features": [],
                "optional": False,
                "default_features": True,
                "target": None,
                "kind": "normal",
            }
            for dependency, floor in floors.items()
        ]
        row = {
            "name": name,
            "vers": version,
            "deps": dependencies,
            "cksum": checksum,
            "features": {},
            "yanked": False,
        }
        index.setdefault(name, []).append(json.dumps(row))
    for name, rows in index.items():
        path = root / "index" / index_path(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(rows) + "\n")


def released(archives: Path) -> dict[str, dict]:
    """The crates to be released, archived."""
    external = {"fixture-external": "1.0.0"}
    gated = '#[cfg(feature = "extra")]\n'
    crates = {
        "sound": ({"axiolid-fixture-mid": "0.1.1"}, USES, False),
        "stale": ({"axiolid-fixture-mid": "0.1.0"}, USES, False),
        "optional": ({"axiolid-fixture-mid": "0.1.0"}, gated + USES, True),
    }
    packages = {}
    for key, (floors, source, optional) in crates.items():
        name, version = f"axiolid-fixture-{key}", "0.2.0"
        files = {
            "Cargo.toml": manifest(name, version, {**floors, **external}, optional),
            "src/lib.rs": source,
        }
        write_archive(archives, name, version, files)
        features = {"extra": ["dep:axiolid-fixture-mid"]} if optional else {}
        packages[key] = {"name": name, "version": version, "features": features}
    return packages


def main() -> int:
    verify = verify_module()
    wrong = []
    with tempfile.TemporaryDirectory(prefix="axiolid-minimal-fixture-") as temporary:
        root = Path(temporary)
        registry, archives, home = root / "registry", root / "archives", root / "cargo-home"
        for directory in (registry, archives, home):
            directory.mkdir()
        write_registry(registry, verify.sparse_index_path)
        packages = released(archives)
        (home / "config.toml").write_text(
            '[source.crates-io]\nreplace-with = "fixture"\n\n'
            f"[source.fixture]\nlocal-registry = {json.dumps(str(registry))}\n\n"
            "[net]\noffline = true\n"
        )
        os.environ["CARGO_HOME"] = str(home)

        def refusal(key: str) -> str:
            """What the check says against the crate, or nothing."""
            scratch = root / key
            scratch.mkdir()
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    verify.check_minimal_versions([packages[key]], archives, scratch)
            except SystemExit as error:
                return str(error)
            return ""

        found = refusal("sound")
        if found:
            wrong.append(f"the sound crate is refused:\n{found}")
        for key, label in [("stale", "default"), ("optional", "all-features")]:
            name = packages[key]["name"]
            head = f"MINIMAL_VERSIONS=FAIL {name} 0.2.0 ({label}): "
            blames = f"{name} 0.2.0 (to be released) does not build"
            found = refusal(key)
            if not (found.startswith(head) and blames in found):
                wrong.append(f"the {key} crate is not refused by name:\n{found or 'accepted'}")
    for line in wrong:
        print(line)
    print("minimal versions fixture: " + ("FAIL" if wrong else "PASS"))
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
