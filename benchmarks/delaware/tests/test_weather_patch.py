"""Run byte-level tests of weather.patch locally, with no GA or MPI libraries.

Set CC to a C99 compiler and DHSVM_REFERENCE to a pristine PNNL checkout.
The standalone tie/order test needs only the patch and compiler.
"""
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile
import unittest

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parents[2]
PATCH = REPO / "DHSVM/parallel/patches/weather.patch"
REFERENCE = Path(os.environ.get("DHSVM_REFERENCE", REPO.parent / "PNNL-reference")).resolve()
SOURCES = ["CalcWeights.c", "InitInterpolationWeights.c", "MakeLocalMetData.c",
           "Round.c", "LapseT.c", "CalcDistance.c", "IsStationLocation.c"]


def compile_and_run(src, test, flags=()):
    command = os.environ.get("CC", "cc")
    cc = [command] if shutil.which(command) else shlex.split(command)
    if not cc or not shutil.which(cc[0]):
        raise unittest.SkipTest("Set CC to a C99 compiler")
    tiny = Path(cc[0]).stem.lower() == "tcc"
    opts = [] if tiny else ["-O2", "-std=c99", "-ffp-contract=off"]
    libs = [] if tiny else ["-lm"]
    exe = src / (test + (".exe" if os.name == "nt" else ""))
    command = [*cc, *opts, "-I.", *flags, str(TESTS / (test + ".c")), "-o", str(exe), *libs]
    subprocess.run(command, cwd=src, check=True)
    subprocess.run([str(exe)], cwd=src, check=True, stdout=subprocess.DEVNULL)


class WeatherPatch(unittest.TestCase):
    def test_cressman_ties_and_weights(self):
        """Check arbitrary directory order, tied distances and the radius cutoff."""
        patch = PATCH.read_text(encoding="latin-1")
        new_file = patch.split("+++ b/DHSVM/sourcecode/Cressman.h\n", 1)[1]
        lines = new_file.split("\ndiff --git ", 1)[0].splitlines()
        self.assertTrue(lines[0].startswith("@@ -0,0 +1,"))
        self.assertTrue(all(line.startswith("+") for line in lines[1:]))
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work / "Cressman.h").write_text(
                "".join(line[1:] + "\n" for line in lines[1:]), encoding="latin-1")
            compile_and_run(work, "weather_cressman")

    def test_pnnl_weather_values(self):
        """Compare the real PNNL weights, station flags, and weather fields bitwise."""
        original = REFERENCE / "DHSVM/sourcecode"
        if not (original / "ParallelDHSVM.h").is_file():
            self.skipTest("Set DHSVM_REFERENCE to the pristine PNNL parallel tree")
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            src = work / "DHSVM/sourcecode"
            src.mkdir(parents=True)
            for path in [*original.glob("*.h"),
                         *(original / name for name in SOURCES + ["MainDHSVM.c", "InitMetSources.c"])]:
                (src / path.name).write_bytes(path.read_bytes().replace(b"\r\n", b"\n"))
            (src / "mpi.h").touch()
            (src / "ga.h").write_text("void GA_Fgop(float *, int, char *);\n"
                                      "void GA_Igop(int *, int, char *);\n", encoding="ascii")
            (src / "sample.met").touch()
            subprocess.run(["git", "apply", "--check", str(PATCH)], cwd=work, check=True)
            compile_and_run(src, "weather_model", SOURCES)
            results = src / "results.bin"
            expected = results.read_bytes()
            self.assertGreater(len(expected), 10000)
            results.unlink()
            subprocess.run(["git", "apply", str(PATCH)], cwd=work, check=True)
            compile_and_run(src, "weather_model", ["-DSPARSE_TEST", *SOURCES])
            self.assertEqual(results.read_bytes(), expected)


if __name__ == "__main__":
    unittest.main()
