#!/usr/bin/env python3
"""Tests of which crates run again with debug assertions off (#471)."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parent / "test-release-paths.py"
spec = importlib.util.spec_from_file_location("release_paths", SCRIPT)
release_paths = importlib.util.module_from_spec(spec)
spec.loader.exec_module(release_paths)


class ReleasePathTests(unittest.TestCase):
    def test_every_spelling_of_the_condition_counts_and_a_comment_does_not(self) -> None:
        for line in [
            "#[cfg(debug_assertions)]",
            "    if lone && !cfg!(debug_assertions) {",
            "#[cfg(not(debug_assertions))]",
            "#[cfg(all(test, debug_assertions))]",
            "#[cfg_attr(debug_assertions, allow(unused))]",
        ]:
            self.assertTrue(release_paths.has_path(line), line)
        for line in ["// only under cfg(debug_assertions)", "debug_assert!(x);", ""]:
            self.assertFalse(release_paths.has_path(line), line)

    def test_a_crate_is_named_by_its_nearest_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for crate, body in [
                ("a", "#[cfg(debug_assertions)]\nfn f() {}\n"),
                ("b", "fn g() {}\n"),
            ]:
                source = root / "crates" / "group" / crate / "src" / "deep"
                source.mkdir(parents=True)
                (source / "lib.rs").write_text(body)
                manifest = source.parents[1] / "Cargo.toml"
                manifest.write_text(f'[package]\nname = "axiolid-{crate}"\n')
            self.assertEqual(release_paths.crates(root), ["axiolid-a"])

    def test_the_overlay_shortcuts_are_covered(self) -> None:
        self.assertIn("axiolid-overlay", release_paths.crates())

    def test_named_crates_are_split_from_nextests_flags(self) -> None:
        self.assertEqual(
            release_paths.split(["-p", "x", "--no-fail-fast", "-p", "y"]),
            (["x", "y"], ["--no-fail-fast"]),
        )


if __name__ == "__main__":
    unittest.main()
