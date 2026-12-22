from __future__ import annotations

import importlib.util
import platform
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


pack = load("package_native", ROOT / "scripts/package-native.py")
verify = load("verify_native", ROOT / "scripts/verify-native-package.py")


class PackageBudgetTests(unittest.TestCase):
    def test_packager_budget_equals_verifier_budget(self) -> None:
        # The packager checks the verifier's limits early; a copy that drifts
        # would pass packaging and fail verification again (#431).
        self.assertEqual(pack.MAX_MEMBER_BYTES, verify.MAX_MEMBER_BYTES)
        self.assertEqual(pack.MAX_ARCHIVE_BYTES, verify.MAX_ARCHIVE_BYTES)

    @unittest.skipUnless(
        platform.system() == "Linux" and shutil.which("cc") and shutil.which("ar"),
        "needs an ELF toolchain",
    )
    def test_a_debug_archive_ships_compressed_records(self) -> None:
        # Uncompressed, the debug static library outgrew the member budget
        # with one codegen unit per crate as well.
        with tempfile.TemporaryDirectory() as temporary:
            work = Path(temporary)
            source = work / "many.c"
            source.write_text(
                "\n".join(f"int f{i}(int x) {{ return x + {i}; }}" for i in range(500))
            )
            run = lambda *args: subprocess.run(args, check=True, cwd=work)
            run("cc", "-g", "-gz=none", "-c", "many.c", "-o", "many.o")
            run("ar", "rcsD", "many.a", "many.o")
            archive = work / "many.a"
            before = archive.stat().st_size
            pack.compress_debug_sections(archive, f"{platform.machine()}-unknown-linux-gnu")
            self.assertLess(archive.stat().st_size, before)
            sections = subprocess.run(
                ["readelf", "-t", "many.a"], check=True, cwd=work, capture_output=True, text=True
            ).stdout
            self.assertIn("COMPRESSED", sections)


if __name__ == "__main__":
    unittest.main()
