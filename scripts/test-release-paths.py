#!/usr/bin/env python3
"""Run the tests of every crate whose code differs with debug assertions off.

The gate's tests run in the dev profile, where `cfg(debug_assertions)` is set.
A crate that takes another path then, a full search in place of a shortcut, is
otherwise tested only on the path nobody ships (#471). The crates are found by
reading their sources, so a new such path is covered the moment it exists.

    python3 scripts/test-release-paths.py [--list] [-p CRATE ...] [NEXTEST FLAG ...]

With `-p`, as the gate's branch tier passes, only those of the named crates
that have such a path are run. `--list` prints the crates and runs nothing.
"""

from __future__ import annotations

from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
# `cfg(debug_assertions)`, `cfg!(debug_assertions)`, `cfg(not(..))`, `cfg_attr(..)`.
PATH = re.compile(r"cfg(?:_attr)?!?\s*\([^)\n]*\bdebug_assertions\b")


def name_of(manifest: Path) -> str:
    match = re.search(r'(?m)^name = "([^"]+)"', manifest.read_text())
    if match is None:
        raise SystemExit(f"{manifest} names no package")
    return match.group(1)


def has_path(source: str) -> bool:
    return any(
        PATH.search(line.split("//", 1)[0]) is not None for line in source.splitlines()
    )


def crates(root: Path = ROOT) -> list[str]:
    found = set()
    for source in (root / "crates").rglob("src/**/*.rs"):
        if has_path(source.read_text()):
            manifest = next(
                folder / "Cargo.toml"
                for folder in source.parents
                if (folder / "Cargo.toml").is_file()
            )
            found.add(name_of(manifest))
    return sorted(found)


def split(arguments: list[str]) -> tuple[list[str], list[str]]:
    """The crates named by `-p`, and the other flags."""
    named, others = [], []
    rest = iter(arguments)
    for argument in rest:
        if argument == "-p":
            named.append(next(rest))
        else:
            others.append(argument)
    return named, others


def main() -> int:
    named, flags = split([a for a in sys.argv[1:] if a != "--list"])
    chosen = [crate for crate in crates() if not named or crate in named]
    print("crates with a path for debug assertions off:", " ".join(chosen) or "none", flush=True)
    if "--list" in sys.argv[1:] or not chosen:
        return 0
    command = ["cargo", "nextest", "run", "--all-features"]
    command += ["--config", "profile.dev.debug-assertions=false"]
    for crate in chosen:
        command += ["-p", crate]
    return subprocess.run(command + flags, cwd=ROOT).returncode


if __name__ == "__main__":
    sys.exit(main())
