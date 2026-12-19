"""Compare the PNNL RouteChannel loop with the optional stream-cell cache."""
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parents[2]
PARALLEL = REPO / "DHSVM/parallel"
REFERENCE = Path(os.environ.get("DHSVM_REFERENCE", REPO.parent / "PNNL-reference")).resolve()


def excerpt(path, first, last):
    source = path.read_text(encoding="latin-1")
    start = source.index(first)
    return source[start:source.index(last, start)]


class StreamCellsPatch(unittest.TestCase):
    def test_route_channel(self):
        cc = os.environ.get("CC", "cc")
        original = REFERENCE / "DHSVM/sourcecode"
        if not (original / "ParallelChannel.c").is_file():
            self.skipTest("Set DHSVM_REFERENCE to the pristine PNNL parallel tree")
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            src = work / "DHSVM/sourcecode"
            src.mkdir(parents=True)
            for name in ("DHSVMChannel.c", "DHSVMChannel.h", "Calendar.h", "MapSize.h",
                         "settings.h", "data.h", "getinit.h", "channel.h", "channel_grid.h"):
                (src / name).write_bytes((original / name).read_bytes().replace(b"\r\n", b"\n"))
            shutil.copyfile(PARALLEL / "src/cell_runs.h", src / "cell_runs.h")
            route = src / "DHSVMChannel.c"
            bounds = "double ChannelCulvertFlow(", "void ChannelCut("
            (work / "stock.inc").write_text(excerpt(route, *bounds), encoding="latin-1")
            # Apply just the prerequisite scan hunk for this file, then the full patch.
            for name, flags in [("scan", ["--include=DHSVM/sourcecode/DHSVMChannel.c"]),
                                ("stream_cells", [])]:
                subprocess.run(["git", "-c", "core.autocrlf=false", "apply", *flags,
                                str(PARALLEL / "patches" / (name + ".patch"))], cwd=work, check=True)
            (work / "cached.inc").write_text(excerpt(route, *bounds), encoding="latin-1")
            grid = original / "channel_grid.c"
            (work / "routing.inc").write_text(
                excerpt(grid, "int channel_grid_has_channel(", "char channel_grid_has_intersection(")
                + excerpt(grid, "double channel_grid_cell_length(", "double channel_grid_cell_width(")
                + excerpt(grid, "void channel_grid_inc_inflow(", "double channel_grid_flowlength(")
                + excerpt(original / "channel.c", "static int channel_route_segment(",
                          "int channel_save_outflow("), encoding="latin-1")
            shutil.copyfile(TESTS / "stream_cells_fixture.c", work / "fixture.c")
            exe = work / ("fixture.exe" if os.name == "nt" else "fixture")
            flags = [] if Path(cc).stem == "tcc" else ["-std=c11", "-O2"]
            subprocess.run([cc, *flags, "fixture.c", "-o", str(exe)], cwd=work, check=True)
            subprocess.run([str(exe)], cwd=work, check=True)


if __name__ == "__main__":
    unittest.main()
