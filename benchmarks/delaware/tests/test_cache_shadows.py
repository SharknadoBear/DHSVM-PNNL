"""Compare PNNL InitNewMonth against the lazy MPI shadow cache."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parents[2]
PARALLEL = REPO / "DHSVM/parallel"
REFERENCE = Path(os.environ.get("DHSVM_REFERENCE", REPO.parent / "PNNL-reference")).resolve()


class CacheShadows(unittest.TestCase):
    def test_reference_rejected(self):
        result = subprocess.run([sys.executable, "-B", str(PARALLEL / "prepare.py"),
                                 "unused", "unused", "--cache-shadows", "--variant", "reference"],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn("MPI options", result.stderr)

    def test_months(self):
        original = REFERENCE / "DHSVM/sourcecode"
        if not (original / "ParallelChannel.c").is_file():
            self.skipTest("Set DHSVM_REFERENCE to the pristine PNNL parallel tree")
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            src = work / "DHSVM/sourcecode"
            src.mkdir(parents=True)
            for name in ("InitNewMonth.c", "settings.h", "data.h", "Calendar.h", "MapSize.h", "channel.h"):
                (src / name).write_bytes((original / name).read_bytes().replace(b"\r\n", b"\n"))
            source = src / "InitNewMonth.c"
            before = source.read_bytes()
            subprocess.run(["git", "-c", "core.autocrlf=false", "apply",
                            str(PARALLEL / "patches/cache_shadows.patch")], cwd=work, check=True)
            after = source.read_bytes()
            self.assertEqual(before[before.index(b"changing LAI"):], after[after.index(b"changing LAI"):])
            for text, start, dest in ((before, b"void InitNewMonth(", "before.inc"),
                                      (after, b"#include <limits.h>", "after.inc")):
                (work / dest).write_bytes(text[text.index(start):text.index(b"void InitNewDay(")])
            (work / "mpi.h").write_text("#define MPI_COMM_WORLD 1\n#define MPI_Abort(c, r) exit(73)\n")
            shutil.copyfile(TESTS / "cache_shadows_fixture.c", work / "fixture.c")
            cc = os.environ.get("CC", "cc")
            exe = work / ("fixture.exe" if os.name == "nt" else "fixture")
            flags = [] if Path(cc).stem == "tcc" else ["-O2", "-std=c11", "-lm"]
            subprocess.run([cc, "-I.", "fixture.c", *flags, "-o", str(exe)], cwd=work, check=True)
            for steps in (8, 24, 48, 96):
                with self.subTest(steps=steps):
                    subprocess.run([str(exe), str(steps)], cwd=work, check=True)
            for fault in ("allocation", "cleanup", "size", "month", "offset", "path", "timestep"):
                with self.subTest(fault=fault):
                    result = subprocess.run([str(exe), "8", fault], cwd=work, capture_output=True)
                    self.assertEqual(result.returncode, 73, result.stderr)


if __name__ == "__main__":
    unittest.main()
