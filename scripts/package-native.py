#!/usr/bin/env python3
"""Build and reproducibly package the versioned Axiolid C ABI."""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Copies of the verifier's limits; tests/native/test_package_budget.py fails on drift.
MAX_MEMBER_BYTES = 128 * 1024 * 1024
MAX_ARCHIVE_BYTES = 256 * 1024 * 1024


def workspace_version() -> str:
    """The native package ships with the crates, so it carries their version.

    One number per release: the GitHub release tag, the crates.io version
    and the native archive name all agree, and the release-set verifier
    checks that. (Before 0.3.0 the archive was pinned at 0.1.1 regardless
    of the workspace version, so no release after 0.1.1 could attach it.)

    Regex, not tomllib: CI runs this on ubuntu-22.04's Python 3.10, which
    has no tomllib. Same pattern as prepare-release.py, which owns the bump.
    """
    text = (ROOT / "Cargo.toml").read_text(encoding="utf-8")
    match = re.search(r'(?m)^version = "(\d+\.\d+\.\d+)"$', text)
    if match is None:
        raise SystemExit("Cargo.toml: no [workspace.package] version found")
    return match.group(1)


VERSION = workspace_version()
SUPPORTED_TARGETS = {
    "x86_64-unknown-linux-gnu",
    "aarch64-unknown-linux-gnu",
    "x86_64-apple-darwin",
    "x86_64-pc-windows-msvc",
    "aarch64-pc-windows-msvc",
}


def run(*args: str, env: dict[str, str] | None = None) -> str:
    return subprocess.run(
        args,
        cwd=ROOT,
        env=env,
        check=True,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    ).stdout.strip()


def host_triple() -> str:
    for line in run("rustc", "+1.99.1", "-vV").splitlines():
        if line.startswith("host: "):
            return line.removeprefix("host: ")
    raise RuntimeError("rustc did not report a host triple")


def layout(target: str) -> dict[str, str]:
    if target not in SUPPORTED_TARGETS:
        raise ValueError(f"unsupported native target: {target}")
    if "windows-msvc" in target:
        processor = (
            "^(aarch64|arm64|ARM64)$"
            if target.startswith("aarch64-")
            else "^(x86_64|AMD64|amd64)$"
        )
        return {
            "shared": "axiolid_capi.dll",
            "shared_location": "bin/axiolid_capi.dll",
            "implib": "axiolid_capi.dll.lib",
            "static": "axiolid_capi.lib",
            "format": "zip",
            # `rustc --print=native-static-libs` for `axiolid-capi` on
            # x86_64-pc-windows-msvc (verified via cross-compile, both
            # dev and release profiles, 2026-09-03): std pulls these in
            # for env/threading/RNG/error-reporting. msvcrt is handled by
            # CMake's own runtime-library selection, not listed here.
            "static_links": "kernel32.lib;ntdll.lib;userenv.lib;ws2_32.lib;dbghelp.lib",
            "system": "Windows",
            "processor_regex": processor,
        }
    if "apple-darwin" in target:
        return {
            "shared": "libaxiolid_capi.dylib",
            "shared_location": "lib/libaxiolid_capi.dylib",
            "implib": "",
            "static": "libaxiolid_capi.a",
            "format": "tar.gz",
            "static_links": "-framework CoreFoundation;-framework Security",
            "system": "Darwin",
            "processor_regex": "^(x86_64|AMD64|amd64)$",
        }
    if "linux" in target:
        processor = (
            "^(aarch64|arm64|ARM64)$"
            if target.startswith("aarch64-")
            else "^(x86_64|AMD64|amd64)$"
        )
        return {
            "shared": "libaxiolid_capi.so",
            "shared_location": "lib/libaxiolid_capi.so",
            "implib": "",
            "static": "libaxiolid_capi.a",
            "format": "tar.gz",
            "static_links": "dl;pthread;m",
            "system": "Linux",
            "processor_regex": processor,
        }
    raise ValueError(f"unsupported native target: {target}")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git_metadata() -> tuple[str, int, bool]:
    commit = run("git", "rev-parse", "HEAD")
    epoch = int(run("git", "show", "-s", "--format=%ct", "HEAD"))
    dirty = bool(run("git", "status", "--porcelain", "--untracked-files=normal"))
    return commit, epoch, dirty


def build(target: str, profile: str, target_dir: Path) -> Path:
    env = os.environ.copy()
    env["CARGO_TARGET_DIR"] = str(target_dir)
    run("cargo", "+1.99.1", "xtask", "ffi", "check", env=env)
    command = [
        "cargo",
        "+1.99.1",
        "build",
        "--package",
        "axiolid-capi",
        "--target",
        target,
    ]
    if profile == "release":
        command.append("--release")
    else:
        # Full DWARF puts the debug static library over the verifier's
        # 128 MiB per-member budget: measured 171.7 MB, of which 141 MB is
        # debug sections -- the code is only 30 MB. `line-tables-only` fixed
        # that (74.7 MB) until the workspace grew; by #431 it measured
        # 138.7 MB. The weight is the crates' own code: .debug_str 21 MB,
        # .debug_info 12 MB and .debug_ranges 6 MB, subprogram and inlining
        # records repeated in each of the dev profile's 256 codegen units.
        # One non-incremental codegen unit per crate dedups them: 119.6 MB,
        # with the same `line-tables-only` info.
        #
        # `line-directives-only` is smaller (69.8 MB) but was tried and
        # rejected: addr2line and llvm-symbolizer give `??:0` for every
        # address, because it drops the compile-unit records they index by.
        # With the setting below, a C consumer linked against the packaged
        # archive resolves, through `addr2line -f -i`:
        #   axiolid_v0_4_version -> crates/facade/axiolid-capi/src/lib.rs:175
        # with its inlined callees (lib.rs:176, std panicking, core ptr).
        #
        # Fixed here rather than by raising the budget: the verifier reads
        # each member fully into memory to hash it, so that limit is a
        # decompression-bomb guard on untrusted input, not a packaging
        # preference. Raising it to fit our own artifact would weaken a
        # security control to avoid an unnecessary 70 MB of debug records.
        # `compress_debug_sections` keeps the staged Linux archive within it.
        #
        # Compressed records help Linux only, and the macOS archive outgrew the
        # budget next: 135.1 MB. The workspace's `opt-level = 1` inlines, and
        # each inlined call is one more record; `s` inlines less and drops more
        # of what is left. Measured on Linux before compression: 149.8 MB at 1,
        # 116.5 MB at `s`, 169.4 MB at 0. Debug assertions and overflow checks
        # stay as they are.
        env["CARGO_PROFILE_DEV_DEBUG"] = "line-tables-only"
        env["CARGO_PROFILE_DEV_OPT_LEVEL"] = "s"
        env["CARGO_PROFILE_DEV_CODEGEN_UNITS"] = "1"
        env["CARGO_PROFILE_DEV_INCREMENTAL"] = "false"
    run(*command, env=env)
    return target_dir / target / ("release" if profile == "release" else "debug")


def render_targets(values: dict[str, str]) -> str:
    template = (ROOT / "native/cmake/AxiolidTargets.cmake.in").read_text()
    if values["implib"]:
        implib = (
            "set_target_properties(Axiolid::axiolid_shared PROPERTIES\n"
            f'  IMPORTED_IMPLIB "${{PACKAGE_PREFIX_DIR}}/lib/{values["implib"]}"\n)'
        )
    else:
        implib = ""
    replacements = {
        "@SHARED_LOCATION@": values["shared_location"],
        "@SHARED_IMPLIB_PROPERTY@": implib,
        "@STATIC_LOCATION@": f'lib/{values["static"]}',
        "@STATIC_LINK_LIBRARIES@": values["static_links"],
        "@SYSTEM_NAME@": values["system"],
        "@PROCESSOR_REGEX@": values["processor_regex"],
    }
    for marker, value in replacements.items():
        template = template.replace(marker, value)
    if "@" in template:
        raise RuntimeError("unresolved CMake template marker")
    return template


def compress_debug_sections(archive: Path, target: str) -> None:
    """Compress the debug records of a packaged ELF static library.

    The workspace outgrew one codegen unit per crate too: 143.0 MB where #431
    measured 119.6 MB. The records are repetitive text, so the ELF format's own
    `SHF_COMPRESSED` takes that to about 100 MB and loses nothing: linkers
    decompress them, and `addr2line` reads the linked program as before. Only
    the staged copy is rewritten, never cargo's output.
    """
    cross = f"{target.split('-')[0]}-linux-gnu-objcopy"
    tool = os.environ.get("OBJCOPY") or shutil.which(cross) or shutil.which("objcopy")
    if tool is None:
        raise SystemExit(
            "packaging a debug Linux archive needs binutils' objcopy "
            f"({cross} or objcopy on PATH, or OBJCOPY)"
        )
    run(
        tool,
        "--enable-deterministic-archives",
        "--compress-debug-sections=zlib",
        str(archive),
    )


def copy_payload(
    stage: Path,
    artifact_dir: Path,
    values: dict[str, str],
    target: str,
    profile: str,
) -> None:
    (stage / "include").mkdir(parents=True)
    (stage / "lib/cmake/Axiolid").mkdir(parents=True)
    (stage / "bin").mkdir(parents=True)
    shutil.copy2(
        ROOT / "crates/facade/axiolid-capi/include/axiolid.h",
        stage / "include/axiolid.h",
    )
    shutil.copy2(ROOT / "LICENSE", stage / "LICENSE")
    shutil.copy2(ROOT / "LICENSE-COMMERCIAL", stage / "LICENSE-COMMERCIAL")
    shared_destination = stage / values["shared_location"]
    shared_destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(artifact_dir / values["shared"], shared_destination)
    static = stage / "lib" / values["static"]
    shutil.copy2(artifact_dir / values["static"], static)
    if profile == "debug" and values["system"] == "Linux":
        compress_debug_sections(static, target)
    if values["implib"]:
        shutil.copy2(artifact_dir / values["implib"], stage / "lib" / values["implib"])
    cmake_dir = stage / "lib/cmake/Axiolid"
    shutil.copy2(ROOT / "native/cmake/AxiolidConfig.cmake", cmake_dir)
    shutil.copy2(ROOT / "native/cmake/AxiolidConfigVersion.cmake", cmake_dir)
    shutil.copy2(ROOT / "native/cmake/AxiolidFetch.cmake", cmake_dir)
    (cmake_dir / "AxiolidTargets.cmake").write_text(render_targets(values))


def write_manifest(
    stage: Path, target: str, profile: str, commit: str, dirty: bool
) -> None:
    files = {}
    for path in sorted(item for item in stage.rglob("*") if item.is_file()):
        relative = path.relative_to(stage).as_posix()
        files[relative] = {"sha256": sha256(path), "size": path.stat().st_size}
    manifest = {
        "schema_version": 1,
        "package_version": VERSION,
        "abi_version": "0.4",
        "target": target,
        "profile": profile,
        "source_commit": commit,
        "source_dirty": dirty,
        "rustc": run("rustc", "+1.99.1", "-vV"),
        "files": files,
    }
    (stage / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )


def tar_archive(stage: Path, archive: Path, epoch: int) -> None:
    with archive.open("wb") as raw:
        with gzip.GzipFile(
            filename="", mode="wb", fileobj=raw, mtime=epoch
        ) as compressed:
            with tarfile.open(
                fileobj=compressed, mode="w", format=tarfile.USTAR_FORMAT
            ) as tar:
                for path in sorted(
                    [stage, *stage.rglob("*")], key=lambda item: item.as_posix()
                ):
                    relative = Path(stage.name) / path.relative_to(stage)
                    info = tar.gettarinfo(str(path), arcname=relative.as_posix())
                    info.uid = info.gid = 0
                    info.uname = info.gname = ""
                    info.mtime = epoch
                    info.mode = 0o755 if path.is_dir() else 0o644
                    if path.is_file():
                        with path.open("rb") as stream:
                            tar.addfile(info, stream)
                    else:
                        tar.addfile(info)


def zip_archive(stage: Path, archive: Path, epoch: int) -> None:
    stamp = dt.datetime.fromtimestamp(max(epoch, 315532800), tz=dt.UTC)
    date_time = (
        stamp.year,
        stamp.month,
        stamp.day,
        stamp.hour,
        stamp.minute,
        stamp.second,
    )
    with zipfile.ZipFile(
        archive, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as bundle:
        for path in sorted(item for item in stage.rglob("*") if item.is_file()):
            name = (Path(stage.name) / path.relative_to(stage)).as_posix()
            info = zipfile.ZipInfo(name, date_time=date_time)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o100644 << 16
            bundle.writestr(info, path.read_bytes(), compresslevel=9)


def package(args: argparse.Namespace) -> Path:
    target = args.target or host_triple()
    values = layout(target)
    commit, git_epoch, dirty = git_metadata()
    if dirty and not args.allow_dirty:
        raise RuntimeError(
            "refusing to package a dirty tree; commit it or pass --allow-dirty for local testing"
        )
    epoch = int(os.environ.get("SOURCE_DATE_EPOCH", git_epoch))
    target_dir = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target")).resolve()
    artifact_dir = build(target, args.profile, target_dir)
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    stem = f"axiolid-native-v{VERSION}-{target}"
    extension = values["format"]
    archive = output_dir / f"{stem}.{extension}"
    with tempfile.TemporaryDirectory(prefix="axiolid-native-") as temporary:
        stage = Path(temporary) / stem
        stage.mkdir()
        copy_payload(stage, artifact_dir, values, target, args.profile)
        write_manifest(stage, target, args.profile, commit, dirty)
        if extension == "zip":
            zip_archive(stage, archive, epoch)
        else:
            tar_archive(stage, archive, epoch)
    assert_within_verification_budget(archive)
    checksum = sha256(archive)
    archive.with_suffix(archive.suffix + ".sha256").write_text(
        f"{checksum}  {archive.name}\n"
    )
    return archive


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", help="Rust target triple; defaults to rustc host")
    parser.add_argument("--profile", choices=("debug", "release"), default="release")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "dist/native")
    parser.add_argument(
        "--allow-dirty",
        action="store_true",
        help="local testing only; recorded in manifest",
    )
    return parser.parse_args()


def assert_within_verification_budget(archive: Path) -> None:
    """Fail at packaging time, not at verification time.

    The debug static library grew past the verifier's per-member budget and
    CI failed with "archive exceeds verification size budget" -- a message
    from the consumer of the artifact, pointing at no cause. It stayed broken
    on every commit for days because the failure named a symptom.

    This checks the same limits the verifier applies, at the point where the
    size is decided, and reports which member is oversized and by how much.
    The constants are duplicated deliberately: importing them would couple the
    producer to the verifier's module layout, and a drift between the two is
    caught by `tests/native/test_package_budget.py`.
    """
    max_member = MAX_MEMBER_BYTES
    max_total = MAX_ARCHIVE_BYTES

    if archive.name.endswith(".zip"):
        with zipfile.ZipFile(archive) as bundle:
            sizes = [
                (info.filename, info.file_size)
                for info in bundle.infolist()
                if not info.is_dir()
            ]
    else:
        with tarfile.open(archive, "r:gz") as bundle:
            sizes = [
                (member.name, member.size)
                for member in bundle.getmembers()
                if member.isfile()
            ]

    total = 0
    for name, size in sizes:
        total += size
        if size > max_member:
            raise SystemExit(
                f"{archive.name}: member {name} is "
                f"{size / 1e6:.1f} MB, over the "
                f"{max_member / 1e6:.0f} MB verification budget. "
                "Debug builds use line-tables-only, opt-level s, one codegen unit and (on Linux) "
                "compressed debug sections for this reason; check that all still apply."
            )
    if total > max_total:
        raise SystemExit(
            f"{archive.name}: {total / 1e6:.1f} MB total, over the "
            f"{max_total / 1e6:.0f} MB verification budget."
        )


def main() -> int:
    # The release job needs the version without building anything, and must
    # read it the same way packaging does.
    if sys.argv[1:] == ["--print-version"]:
        print(VERSION)
        return 0
    try:
        archive = package(parse_args())
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        print(f"native package failed: {error}", file=sys.stderr)
        return 1
    print(archive)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
