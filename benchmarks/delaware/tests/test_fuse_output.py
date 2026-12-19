"""Compare the real active-cell Aggregate before and after --fuse-output."""
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import tempfile
import unittest

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parents[2]
PARALLEL = REPO / "DHSVM/parallel"
REFERENCE = Path(os.environ.get("DHSVM_REFERENCE", REPO.parent / "PNNL-reference")).resolve()


def body(file, marker):
    source = file.read_text(encoding="latin-1")
    return source[source.index(marker):]


class FuseOutput(unittest.TestCase):
    def test_initial_and_routed_totals(self):
        reference = REFERENCE / "DHSVM/sourcecode"
        if not (reference / "ParallelChannel.c").is_file():
            self.skipTest("Set DHSVM_REFERENCE to the pristine PNNL parallel tree")
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            src = work / "DHSVM/sourcecode"
            src.mkdir(parents=True)
            for name in ("MainDHSVM.c", "Aggregate.c", "Calendar.h", "MapSize.h", "settings.h",
                         "DHSVMChannel.h", "data.h", "getinit.h", "channel.h", "channel_grid.h"):
                (src / name).write_bytes((reference / name).read_bytes().replace(b"\r\n", b"\n"))
            shutil.copyfile(PARALLEL / "src/cell_runs.h", src / "cell_runs.h")
            subprocess.run(["git", "-c", "core.autocrlf=false", "apply",
                            "--include=DHSVM/sourcecode/MainDHSVM.c",
                            "--include=DHSVM/sourcecode/Aggregate.c",
                            str(PARALLEL / "patches/scan.patch")], cwd=work, check=True)

            def save(name, text):
                (work / (name + ".inc")).write_bytes(text.encode("latin-1"))

            def call(indent):
                return body(src / "MainDHSVM.c", "\n" + " " * indent + "Aggregate(&Map,").split(");", 1)[0] + ");"

            initial = call(2)
            save("initial", initial)
            save("before", body(src / "Aggregate.c", "#define APPLY_MACRO"))
            runpy.run_path(str(PARALLEL / "prepare.py"))["fuse_output"](src)
            self.assertEqual(call(2), initial)
            save("after", body(src / "Aggregate.c", "#define APPLY_MACRO"))
            save("routed", call(4))
            save("vertical", body(src / "MainDHSVM.c", "PrecipMap[y][x].SumPrecip +=").split("}", 1)[0])
            save("reset", body(reference / "ResetAggregate.c", "void ResetAggregate("))
            shutil.copyfile(TESTS / "fuse_output_fixture.c", work / "fixture.c")
            cc = os.environ.get("CC", "cc")
            flags = [] if Path(cc).stem == "tcc" else ["-std=c11", "-O2"]
            exe = work / ("fixture.exe" if os.name == "nt" else "fixture")
            subprocess.run([cc, *flags, "fixture.c", "-o", str(exe)], cwd=work, check=True)
            subprocess.run([str(exe)], cwd=work, check=True)


if __name__ == "__main__":
    unittest.main()
