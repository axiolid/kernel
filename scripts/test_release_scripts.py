#!/usr/bin/env python3
"""Release-script regression tests; network-free and side-effect-free."""

from __future__ import annotations

import hashlib
import importlib.util
import io
from pathlib import Path
import re
import sys
import tarfile
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]


def load_script(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / filename)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {filename}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


publish = load_script("publish_workspace", "publish-workspace.py")
verify = load_script("verify_packages", "verify-packages.py")
prepare_release = load_script("prepare_release", "prepare-release.py")
sys.path.insert(0, str(ROOT / "scripts"))
minimal_probe = load_script("probe_minimal_versions_gate", "probe_minimal_versions_gate.py")


def write_crate_archive(path: Path, lock_text: str | None) -> None:
    with tarfile.open(path, "w:gz") as archive:
        payloads = {"crate-0.1.0/src/lib.rs": b"pub fn probe() {}\n"}
        if lock_text is not None:
            payloads["crate-0.1.0/Cargo.lock"] = lock_text.encode()
        for name, payload in payloads.items():
            member = tarfile.TarInfo(name)
            member.size = len(payload)
            member.mtime = 0
            archive.addfile(member, io.BytesIO(payload))


class PublishWorkspaceTests(unittest.TestCase):
    @staticmethod
    def _plan() -> list[dict]:
        """a <- b <- c, and d on its own."""
        def package(name: str, *needs: str) -> dict:
            return {
                "name": name,
                "version": "0.1.0",
                "manifest_path": f"/w/{name}/Cargo.toml",
                "dependencies": [{"path": f"/w/{need}"} for need in needs],
            }

        return [package("a"), package("b", "a"), package("c", "b"), package("d")]

    def test_a_new_crate_holds_back_only_what_depends_on_it(self) -> None:
        sent = []

        def one(package: dict) -> None:
            if package["name"] == "a":
                raise publish.CrateNotOnRegistry("a")
            sent.append(package["name"])

        with mock.patch("sys.stdout", new=io.StringIO()):
            with self.assertRaises(SystemExit) as failed:
                publish.publish_all(self._plan(), one)
        self.assertEqual(sent, ["d"])
        self.assertIn("by hand", str(failed.exception))
        self.assertIn("a (held back with them: b, c)", str(failed.exception))

    def test_every_crate_goes_out_in_order_when_none_is_new(self) -> None:
        sent = []
        publish.publish_all(self._plan(), lambda package: sent.append(package["name"]))
        self.assertEqual(sent, ["a", "b", "c", "d"])

    def test_the_registrys_refusal_of_a_first_version_is_recognised(self) -> None:
        answer = (
            "status 403 Forbidden): Trusted Publishing tokens do not support creating "
            "new crates. Publish the crate manually, first"
        )
        self.assertIn(publish.FIRST_VERSION_REFUSED, answer.lower())

    def test_workflow_actions_are_pinned_to_immutable_commits(self) -> None:
        workflows = sorted((ROOT / ".github" / "workflows").glob("*.y*ml"))
        self.assertTrue(workflows)
        action_refs = []
        for workflow in workflows:
            action_refs.extend(
                (workflow, match.group(1))
                for match in re.finditer(r"uses:\s+[^@\s]+@([^#\s]+)", workflow.read_text())
            )
        self.assertTrue(action_refs)
        for workflow, action_ref in action_refs:
            self.assertRegex(
                action_ref,
                r"^[0-9a-f]{40}$",
                f"{workflow.relative_to(ROOT)} uses mutable action ref {action_ref}",
            )

    def test_plan_orders_every_internal_dependency_before_its_consumer(self) -> None:
        data = publish.metadata()
        plan = publish.publish_plan(data)
        positions = {package["name"]: index for index, package in enumerate(plan)}
        by_path = {
            str(Path(package["manifest_path"]).parent.resolve()): package["name"]
            for package in plan
        }
        # Every publishable crate, exactly once: a hard-coded count would
        # only record how many crates existed when the test was written.
        members = set(data["workspace_members"])
        publishable = {
            package["name"]
            for package in data["packages"]
            if package["id"] in members and package.get("publish") != []
        }
        self.assertEqual({package["name"] for package in plan}, publishable)
        self.assertEqual(len(plan), len(publishable))
        for package in plan:
            for dependency in package["dependencies"]:
                dependency_path = dependency.get("path")
                if dependency_path and str(Path(dependency_path).resolve()) in by_path:
                    dependency_name = by_path[str(Path(dependency_path).resolve())]
                    self.assertLess(
                        positions[dependency_name],
                        positions[package["name"]],
                        f"{dependency_name} must publish before {package['name']}",
                    )

    def test_matching_registry_checksum_is_idempotent(self) -> None:
        checksum = "a" * 64
        with mock.patch.object(publish, "registry_checksum", return_value=checksum):
            self.assertTrue(publish.require_matching_checksum("crate", "1.0.0", checksum))

    def test_version_collision_fails_closed(self) -> None:
        with mock.patch.object(publish, "registry_checksum", return_value="b" * 64):
            with self.assertRaisesRegex(SystemExit, "immutable version collision"):
                publish.require_matching_checksum("crate", "1.0.0", "a" * 64)

    def test_absent_registry_version_is_not_treated_as_published(self) -> None:
        with mock.patch.object(publish, "registry_checksum", return_value=False):
            self.assertFalse(publish.require_matching_checksum("crate", "1.0.0", "a" * 64))

    def test_registry_checksum_treats_http_429_as_transient(self) -> None:
        error = publish.urllib.error.HTTPError(
            "https://crates.io", 429, "Too Many Requests", None, None
        )
        with mock.patch.object(publish.urllib.request, "urlopen", side_effect=error):
            with mock.patch("sys.stderr") as stderr:
                self.assertIsNone(publish.registry_checksum("crate", "1.0.0"))
        self.assertTrue(stderr.write.called)

    def test_registry_checksum_treats_transport_error_as_transient(self) -> None:
        with mock.patch.object(
            publish.urllib.request, "urlopen", side_effect=OSError("network unavailable")
        ):
            with mock.patch("sys.stderr") as stderr:
                self.assertIsNone(publish.registry_checksum("crate", "1.0.0"))
        self.assertTrue(stderr.write.called)

    def test_archive_checksum_hashes_exact_bytes(self) -> None:
        payload = b"normalized crate archive\x00"
        with tempfile.TemporaryDirectory() as temporary:
            archive = Path(temporary) / "crate-1.0.0.crate"
            archive.write_bytes(payload)
            self.assertEqual(publish.archive_checksum(archive), hashlib.sha256(payload).hexdigest())

    def test_prepare_archive_uses_unpatched_locked_package(self) -> None:
        package = {"name": "leaf", "version": "0.1.0"}
        args = SimpleNamespace(max_attempts=1, dependency_wait=0, rate_limit_wait=0)
        with tempfile.TemporaryDirectory() as temporary:
            target = Path(temporary) / "target"

            def fake_run(command, **kwargs):
                self.assertEqual(
                    command,
                    [publish.CARGO, "package", "-p", "leaf", "--locked", "--quiet"],
                )
                self.assertNotIn("--config", command)
                self.assertEqual(kwargs["env"]["CARGO_TARGET_DIR"], str(target))
                archive = target / "package" / "leaf-0.1.0.crate"
                archive.parent.mkdir(parents=True)
                archive.write_bytes(b"crate")
                return SimpleNamespace(returncode=0, stdout="")

            environment = {"CARGO_TARGET_DIR": str(target)}
            with mock.patch.object(publish.subprocess, "run", side_effect=fake_run):
                archive = publish.prepare_archive(package, target, environment, args)
            self.assertEqual(archive.read_bytes(), b"crate")

    def test_bootstrap_archive_rejects_packaged_lock_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            archive = Path(temporary) / "crate-0.1.0.crate"
            write_crate_archive(archive, "version = 4\n")
            with self.assertRaisesRegex(SystemExit, "contains Cargo.lock/patch metadata"):
                verify.assert_no_packaged_lockfile(archive)

    def test_exact_archive_rejects_patch_metadata(self) -> None:
        lock = """version = 4
[[package]]
name = "crate"
version = "0.1.0"
[[patch.unused]]
name = "internal"
version = "0.1.0"
"""
        with tempfile.TemporaryDirectory() as temporary:
            archive = Path(temporary) / "crate-0.1.0.crate"
            write_crate_archive(archive, lock)
            with self.assertRaisesRegex(SystemExit, "contains patch metadata"):
                publish.assert_registry_clean_archive(
                    archive, "crate", "0.1.0", {"crate", "internal"}
                )

    def test_exact_archive_rejects_path_backed_internal_dependency(self) -> None:
        lock = """version = 4
[[package]]
name = "crate"
version = "0.1.0"
[[package]]
name = "internal"
version = "0.1.0"
"""
        with tempfile.TemporaryDirectory() as temporary:
            archive = Path(temporary) / "crate-0.1.0.crate"
            write_crate_archive(archive, lock)
            with self.assertRaisesRegex(SystemExit, "non-registry source"):
                publish.assert_registry_clean_archive(
                    archive, "crate", "0.1.0", {"crate", "internal"}
                )

    def test_publish_dry_run_must_reproduce_archive_bytes(self) -> None:
        package = {"name": "crate", "version": "0.1.0"}
        with tempfile.TemporaryDirectory() as temporary:
            target = Path(temporary) / "target" / "package"
            target.mkdir(parents=True)
            archive = target / "crate-0.1.0.crate"
            archive.write_bytes(b"package bytes")

            def fake_run(command, **kwargs):
                self.assertEqual(
                    command,
                    [publish.CARGO, "publish", "-p", "crate", "--locked", "--dry-run", "--quiet"],
                )
                archive.write_bytes(b"different dry-run bytes")
                return SimpleNamespace(returncode=0, stdout="")

            with mock.patch.object(publish.subprocess, "run", side_effect=fake_run):
                with self.assertRaisesRegex(SystemExit, "archive mismatch"):
                    publish.reproduce_publish_dry_run(package, archive, {})

    def test_publish_dry_run_archive_is_found_where_cargo_199_writes_it(self) -> None:
        package = {"name": "crate", "version": "0.1.0"}
        with tempfile.TemporaryDirectory() as temporary:
            target = Path(temporary) / "target" / "package"
            target.mkdir(parents=True)
            archive = target / "crate-0.1.0.crate"
            archive.write_bytes(b"package bytes")
            moved = target / "tmp-crate" / "crate-0.1.0.crate"

            def fake_run(command, **kwargs):
                moved.parent.mkdir(exist_ok=True)
                moved.write_bytes(b"package bytes")
                return SimpleNamespace(returncode=0, stdout="")

            with mock.patch.object(publish.subprocess, "run", side_effect=fake_run):
                self.assertEqual(publish.reproduce_publish_dry_run(package, archive, {}), moved)

            def no_archive(command, **kwargs):
                return SimpleNamespace(returncode=0, stdout="")

            archive.write_bytes(b"package bytes")
            with mock.patch.object(publish.subprocess, "run", side_effect=no_archive):
                with self.assertRaisesRegex(SystemExit, "produced no archive"):
                    publish.reproduce_publish_dry_run(package, archive, {})

    def test_prepare_archive_fails_closed_on_permanent_error(self) -> None:
        package = {"name": "leaf", "version": "0.1.0"}
        args = SimpleNamespace(max_attempts=1, dependency_wait=0, rate_limit_wait=0)
        result = SimpleNamespace(returncode=101, stdout="")
        with tempfile.TemporaryDirectory() as temporary:
            target = Path(temporary) / "target"
            with mock.patch.object(publish.subprocess, "run", return_value=result):
                with self.assertRaisesRegex(SystemExit, "failed permanently"):
                    publish.prepare_archive(package, target, {}, args)


    def test_prepare_release_requires_a_forward_version_bump(self) -> None:
        with self.assertRaisesRegex(SystemExit, "strictly greater"):
            prepare_release.require_forward_bump("0.1.0", "0.1.0")
        with self.assertRaisesRegex(SystemExit, "strictly greater"):
            prepare_release.require_forward_bump("0.2.0", "0.1.9")
        prepare_release.require_forward_bump("0.1.0", "0.2.0")

    def test_prepare_release_rejects_malformed_semver(self) -> None:
        with self.assertRaisesRegex(SystemExit, "not a valid semantic version"):
            prepare_release.parse_semver("v0.2.0")
        with self.assertRaisesRegex(SystemExit, "not a valid semantic version"):
            prepare_release.parse_semver("0.2")

    def test_prepare_release_rolls_unreleased_into_a_dated_heading(self) -> None:
        prefix = "# Changelog\n\n"
        body = "\n### Added\n- one\n\n"
        suffix = "## [0.1.0] - 2026-01-01\n\nfirst\n"
        rolled = prepare_release.rolled_changelog(prefix, body, suffix, "0.2.0", "2026-09-03")
        self.assertIn("## [Unreleased]\n\n## [0.2.0] - 2026-09-03\n### Added\n- one\n\n", rolled)
        self.assertTrue(rolled.endswith(suffix))

    def test_prepare_release_rejects_an_empty_unreleased_section(self) -> None:
        with self.assertRaisesRegex(SystemExit, "nothing to release"):
            prepare_release.require_nonempty_unreleased("\nno entries here\n")

    def test_prepare_release_bumps_workspace_and_every_internal_dependency(self) -> None:
        original = prepare_release.CARGO_TOML
        try:
            with tempfile.TemporaryDirectory() as temporary:
                cargo_toml = Path(temporary) / "Cargo.toml"
                cargo_toml.write_text(
                    "[workspace.package]\n"
                    'version = "0.1.0"\n'
                    "\n"
                    "[workspace.dependencies]\n"
                    'axiolid-core = { path = "crates/foundation/core", version = "0.1.0" }\n'
                    'glam = "0.29"\n',
                    encoding="utf-8",
                )
                prepare_release.CARGO_TOML = cargo_toml
                bumped = prepare_release.bumped_workspace_toml("0.2.0", "0.1.0")
                self.assertIn('version = "0.2.0"\n', bumped)
                self.assertIn(
                    'axiolid-core = { path = "crates/foundation/core", version = "0.2.0" }',
                    bumped,
                )
                self.assertIn('glam = "0.29"', bumped)
        finally:
            prepare_release.CARGO_TOML = original

    def test_prepare_release_fails_closed_when_no_dependency_matches_current_version(
        self,
    ) -> None:
        original = prepare_release.CARGO_TOML
        try:
            with tempfile.TemporaryDirectory() as temporary:
                cargo_toml = Path(temporary) / "Cargo.toml"
                cargo_toml.write_text(
                    '[workspace.package]\nversion = "0.1.0"\n\n[workspace.dependencies]\nglam = "0.29"\n',
                    encoding="utf-8",
                )
                prepare_release.CARGO_TOML = cargo_toml
                with self.assertRaisesRegex(SystemExit, "no internal axiolid-\\* dependency"):
                    prepare_release.bumped_workspace_toml("0.2.0", "0.1.0")
        finally:
            prepare_release.CARGO_TOML = original


INCIDENT_LOCK = """version = 4

[[package]]
name = "axiolid-evaluate"
version = "0.3.16"
source = "registry+https://github.com/rust-lang/crates.io-index"

[[package]]
name = "axiolid-mesh-compile"
version = "0.3.28"

[[package]]
name = "axiolid-minimal-versions-probe"
version = "0.0.0"

[[package]]
name = "axiolid-reference"
version = "0.3.8"
source = "registry+https://github.com/rust-lang/crates.io-index"

[[package]]
name = "glam"
version = "0.29.3"
source = "registry+https://github.com/rust-lang/crates.io-index"
"""


class LicenceFilesTests(unittest.TestCase):
    """The licence files in a crate archive (kernel#358)."""

    DUAL = {"name": "a", "license": "MPL-2.0 OR LicenseRef-Commercial"}
    SINGLE = {"name": "b", "license": "MPL-2.0"}

    def root(self, name: str) -> bytes:
        return (verify.ROOT / name).read_bytes()

    def both(self) -> dict:
        return {
            "LICENSE": self.root("LICENSE"),
            "LICENSE-COMMERCIAL": self.root("LICENSE-COMMERCIAL"),
        }

    def test_complete_archives_pass(self) -> None:
        self.assertEqual(verify.licence_problems(self.DUAL, self.both()), [])
        single = {"LICENSE": self.root("LICENSE")}
        self.assertEqual(verify.licence_problems(self.SINGLE, single), [])

    def test_missing_file_is_reported(self) -> None:
        self.assertEqual(
            verify.licence_problems(self.DUAL, {"LICENSE": self.root("LICENSE")}),
            ["LICENSE-COMMERCIAL is missing"],
        )
        self.assertEqual(verify.licence_problems(self.SINGLE, {}), ["LICENSE is missing"])

    def test_commercial_file_in_single_licensed_crate_is_reported(self) -> None:
        self.assertEqual(
            verify.licence_problems(self.SINGLE, self.both()),
            ["LICENSE-COMMERCIAL is shipped by a crate that is not dual-licensed"],
        )

    def test_text_file_in_place_of_symlink_is_reported(self) -> None:
        members = {"LICENSE": b"../../../LICENSE", "LICENSE-COMMERCIAL": None}
        self.assertEqual(
            verify.licence_problems(self.DUAL, members),
            [
                "LICENSE differs from the repository root file",
                "LICENSE-COMMERCIAL differs from the repository root file",
            ],
        )


class MinimalVersionsTests(unittest.TestCase):
    """The minimal-internal-versions release check (kernel#337)."""

    def test_sparse_index_path_follows_cargo_layout(self) -> None:
        self.assertEqual(verify.sparse_index_path("a"), "1/a")
        self.assertEqual(verify.sparse_index_path("ab"), "2/ab")
        self.assertEqual(verify.sparse_index_path("abc"), "3/a/abc")
        self.assertEqual(
            verify.sparse_index_path("axiolid-Reference"), "ax/io/axiolid-reference"
        )

    def test_index_versions_count_yanked_releases_as_taken(self) -> None:
        text = (
            '{"name":"x","vers":"0.3.8","yanked":false}\n'
            '{"name":"x","vers":"0.3.9","yanked":true}\n'
        )
        self.assertEqual(verify.parse_index_versions(text), {"0.3.8", "0.3.9"})

    def test_to_be_released_is_every_version_missing_from_the_registry(self) -> None:
        packages = [
            {"name": "axiolid-evaluate", "version": "0.3.17"},
            {"name": "axiolid-reference", "version": "0.3.8"},
            {"name": "axiolid-new", "version": "0.1.0"},
        ]
        registry = {"axiolid-evaluate": {"0.3.16"}, "axiolid-reference": {"0.3.8"}}
        released = verify.to_be_released(packages, lambda name: registry.get(name, set()))
        self.assertEqual(
            [package["name"] for package in released], ["axiolid-evaluate", "axiolid-new"]
        )

    def test_absent_crate_has_no_published_versions(self) -> None:
        error = verify.urllib.error.HTTPError("url", 404, "Not Found", {}, None)
        with mock.patch.object(verify.urllib.request, "urlopen", side_effect=error):
            self.assertEqual(verify.published_versions("axiolid-new"), set())

    def test_unclear_registry_answer_refuses_instead_of_guessing(self) -> None:
        error = verify.urllib.error.URLError("offline")
        with mock.patch.object(verify.urllib.request, "urlopen", side_effect=error):
            with mock.patch.object(verify.time, "sleep"):
                with self.assertRaisesRegex(SystemExit, "cannot tell whether axiolid-core"):
                    verify.published_versions("axiolid-core")

    def test_explicit_crates_must_be_publishable_members(self) -> None:
        packages = [{"name": "axiolid-core", "version": "0.3.2"}]
        self.assertEqual(verify.select_packages(packages, ["axiolid-core"]), packages)
        with self.assertRaisesRegex(SystemExit, "axiolid-oracle"):
            verify.select_packages(packages, ["axiolid-oracle"])

    def test_feature_sets_cover_the_default_build_and_every_feature(self) -> None:
        self.assertEqual(
            verify.feature_sets({"name": "axiolid-core", "features": {}}), [("default", [])]
        )
        self.assertEqual(
            verify.feature_sets(
                {"name": "axiolid-measure", "features": {"default": [], "exact": []}}
            ),
            [("default", []), ("all-features", ["default", "exact"])],
        )
        # The facade compiles nothing without a capability feature (kernel#9).
        self.assertEqual(
            verify.feature_sets({"name": "axiolid", "features": {"standard": []}}),
            [("default", ["standard"])],
        )

    def test_probe_workspace_pins_exactly_the_crate_under_check(self) -> None:
        files = verify.probe_workspace_files(
            "axiolid-mesh-compile",
            "0.3.28",
            ["exact"],
            {"axiolid-mesh-compile": Path("/scratch/axiolid-mesh-compile-0.3.28")},
        )
        probe = files["probe/Cargo.toml"]
        self.assertIn(
            '"axiolid-mesh-compile" = { version = "=0.3.28", features = ["exact"] }', probe
        )
        self.assertIn("publish = false", probe)
        # Only the crate under check: anything else here would be a direct
        # dependency that lifts a floor the crate does not state.
        self.assertEqual(probe.count(" = { version"), 1)
        workspace = files["Cargo.toml"]
        self.assertIn("[patch.crates-io]", workspace)
        self.assertIn(
            '"axiolid-mesh-compile" = { path = "/scratch/axiolid-mesh-compile-0.3.28" }',
            workspace,
        )
        self.assertIn('members = ["probe"]', workspace)

    def test_update_lowers_only_internal_crates(self) -> None:
        self.assertEqual(
            verify.internal_update_specs(INCIDENT_LOCK),
            [
                "axiolid-evaluate@0.3.16",
                "axiolid-mesh-compile@0.3.28",
                "axiolid-reference@0.3.8",
            ],
        )

    def test_update_command_uses_transitive_minimal_versions_on_the_pinned_nightly(self) -> None:
        command = verify.minimal_update_command(Path("/w/Cargo.toml"), ["axiolid-reference@0.3.9"])
        self.assertEqual(
            command,
            [
                "cargo",
                "+nightly-2026-09-25",
                "-Z",
                "minimal-versions",
                "update",
                "--manifest-path",
                "/w/Cargo.toml",
                "-p",
                "axiolid-reference@0.3.9",
            ],
        )
        # The direct mode keeps indirect dependencies at their newest, which
        # hides a floor passed on by a re-exporting crate.
        self.assertNotIn("direct-minimal-versions", command)

    def test_release_workflow_installs_the_pinned_nightly(self) -> None:
        workflow = (ROOT / ".github" / "workflows" / "release.yml").read_text()
        self.assertIn(f"rustup toolchain install {verify.MINIMAL_VERSIONS_TOOLCHAIN}", workflow)

    def test_locked_internal_versions_record_their_origin(self) -> None:
        self.assertEqual(
            verify.locked_internal_versions(INCIDENT_LOCK),
            [
                ("axiolid-evaluate", "0.3.16", True),
                ("axiolid-mesh-compile", "0.3.28", False),
                ("axiolid-reference", "0.3.8", True),
            ],
        )

    def test_failure_names_the_crate_whose_floor_is_too_low(self) -> None:
        output = (
            "error[E0432]: unresolved import `axiolid_reference::station::FrameLaw`\n"
            "error: could not compile `axiolid-mesh-compile` (lib) due to 22 previous errors\n"
            "error: could not compile `axiolid-mesh-compile` (lib) due to 22 previous errors\n"
        )
        self.assertEqual(verify.failing_crates(output), ["axiolid-mesh-compile"])
        message = verify.minimal_versions_failure(
            "axiolid-mesh-compile",
            "0.3.28",
            "default",
            output,
            verify.locked_internal_versions(INCIDENT_LOCK),
        )
        self.assertTrue(message.startswith("MINIMAL_VERSIONS=FAIL axiolid-mesh-compile 0.3.28"))
        self.assertIn("axiolid-mesh-compile 0.3.28 (to be released) does not build", message)
        self.assertIn("axiolid-evaluate 0.3.16, axiolid-reference 0.3.8", message)
        self.assertIn("FrameLaw", message)

    def test_failure_in_a_published_dependency_names_that_crate(self) -> None:
        output = "error: could not compile `axiolid-reference` (lib)\n"
        message = verify.minimal_versions_failure(
            "axiolid-mesh-compile",
            "0.3.28",
            "default",
            output,
            verify.locked_internal_versions(INCIDENT_LOCK),
        )
        self.assertIn("axiolid-reference 0.3.8 (crates.io) does not build", message)


class StaleFloorSelectionTests(unittest.TestCase):
    """The minimal-versions probe picks its stale floors from the registry."""

    def metadata(self, root: Path) -> dict:
        def member(name: str, version: str) -> dict:
            return {
                "name": name,
                "version": version,
                "manifest_path": str(root / name / "Cargo.toml"),
                "dependencies": [],
            }

        probe = member(minimal_probe.PROBE_CRATE, "0.3.44")
        probe["dependencies"] = [
            {"name": name, "kind": kind}
            for name, kind in [
                ("axiolid-aaa", None),
                ("axiolid-pending", None),
                ("axiolid-fresh", None),
                ("axiolid-dev", "dev"),
                ("serde", None),
            ]
        ]
        return {
            "packages": [
                probe,
                member("axiolid-aaa", "0.3.5"),
                member("axiolid-pending", "0.1.14"),
                member("axiolid-fresh", "0.3.0"),
                member("axiolid-dev", "0.3.5"),
            ]
        }

    def edits(self, index: dict):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            manifest = root / minimal_probe.PROBE_CRATE / "Cargo.toml"
            manifest.parent.mkdir()
            manifest.write_text(
                "axiolid-aaa.workspace = true\naxiolid-pending.workspace = true\n"
                "axiolid-fresh.workspace = true\naxiolid-dev.workspace = true\n"
            )
            return minimal_probe.stale_floor_edits(
                self.metadata(root), manifest, lookup=lambda name: index.get(name, {})
            )

    def test_lowers_only_published_dependencies_to_the_oldest_compatible_version(self):
        index = {
            "axiolid-aaa": {
                "0.2.9": False,
                "0.3.0": True,
                "0.3.2": False,
                "0.3.4": False,
                "0.3.5": False,
            },
            "axiolid-pending": {"0.1.1": False, "0.1.13": False},
            "axiolid-fresh": {"0.3.0": False},
            "axiolid-dev": {"0.3.0": False, "0.3.5": False},
        }
        self.assertEqual(
            self.edits(index),
            [
                (
                    "axiolid-aaa.workspace = true\n",
                    'axiolid-aaa = { path = "../axiolid-aaa", version = "0.3.2" }\n',
                )
            ],
        )

    def test_refuses_when_nothing_can_be_lowered(self):
        with self.assertRaises(SystemExit) as raised:
            self.edits({"axiolid-aaa": {"0.3.5": False}})
        self.assertIn("no published dependency to probe with", str(raised.exception))

    def test_every_dependency_pending_is_inapplicable_not_an_error(self):
        index = {
            "axiolid-aaa": {"0.3.4": False},
            "axiolid-pending": {"0.1.13": False},
            "axiolid-fresh": {"0.2.0": False},
        }
        with self.assertRaises(minimal_probe.Inapplicable) as raised:
            self.edits(index)
        self.assertEqual(
            raised.exception.args[0], ["axiolid-aaa", "axiolid-pending", "axiolid-fresh"]
        )

    def test_a_published_dependency_without_an_older_version_is_an_error(self):
        index = {"axiolid-aaa": {"0.3.5": False}, "axiolid-pending": {"0.1.13": False}}
        with self.assertRaises(SystemExit):
            self.edits(index)

    def test_caret_compatibility_follows_cargos_zero_major_rule(self):
        compatible = minimal_probe.caret_compatible
        self.assertTrue(compatible("0.3.0", "0.3.9"))
        self.assertFalse(compatible("0.2.9", "0.3.0"))
        self.assertTrue(compatible("1.2.0", "1.9.0"))
        self.assertFalse(compatible("1.9.0", "2.0.0"))


if __name__ == "__main__":
    unittest.main()
