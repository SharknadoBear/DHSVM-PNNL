"""Test the optional raster distribution patch with a C99 compiler and no MPI runtime."""
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile
import unittest

TESTS = Path(__file__).resolve().parent
PATCH = TESTS.parents[2] / "DHSVM/parallel/patches/raster.patch"

MPI = """
typedef int MPI_Comm;
enum { MPI_BYTE, MPI_INT };
int MPI_Comm_rank(MPI_Comm, int *);
int MPI_Comm_size(MPI_Comm, int *);
int MPI_Bcast(void *, int, int, int, MPI_Comm);
int MPI_Gather(const void *, int, int, void *, int, int, int, MPI_Comm);
int MPI_Scatterv(const void *, const int *, const int *, int, void *, int, int, int, MPI_Comm);
"""


class RasterPatch(unittest.TestCase):
    def test_scatter_and_fallback(self):
        compiler = os.environ.get("CC", "cc")
        cc = [compiler] if shutil.which(compiler) else shlex.split(compiler)
        if not cc or not shutil.which(cc[0]):
            self.skipTest("Set CC to a C99 compiler")
        patch = PATCH.read_text(encoding="latin-1")
        new_header = patch.split("+++ b/DHSVM/sourcecode/raster_scatter.h\n", 1)[1]
        lines = new_header.split("\ndiff --git ", 1)[0].splitlines()
        self.assertTrue(lines[0].startswith("@@ -0,0 +1,"))
        self.assertTrue(all(line.startswith("+") for line in lines[1:]))
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work / "raster_scatter.h").write_text(
                "".join(line[1:] + "\n" for line in lines[1:]), encoding="ascii")
            (work / "mpi.h").write_text(MPI, encoding="ascii")
            (work / "MapSize.h").write_text(
                "typedef struct { int NX, NY, OffsetX, OffsetY, gNX, gNY; } MAPSIZE;\n",
                encoding="ascii")
            exe = work / ("raster.exe" if os.name == "nt" else "raster")
            flags = [] if Path(cc[0]).stem.lower() == "tcc" else ["-std=c99", "-O2"]
            subprocess.run([*cc, *flags, "-I.", str(TESTS / "raster_fixture.c"), "-o", str(exe)],
                           cwd=work, check=True)
            subprocess.run([str(exe)], cwd=work, check=True)


if __name__ == "__main__":
    unittest.main()
