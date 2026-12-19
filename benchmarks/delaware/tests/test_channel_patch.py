"""Apply channel.patch in a disposable copy and test C arithmetic without an MPI runtime."""

import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parents[2]
PATCH = REPO / "DHSVM/parallel/patches/channel.patch"
REFERENCE = Path(os.environ.get("DHSVM_REFERENCE", REPO.parent / "PNNL-reference")).resolve()


def excerpt(source, first, last):
    start = source.index(first)
    return source[start:source.index(last, start)]


class ChannelPatch(unittest.TestCase):
    def test_pnnl_reference(self):
        """Use the real Channel struct, original router, and a checked MPI test double."""
        cc = os.environ.get("CC", "cc")
        if not (REFERENCE / "DHSVM/sourcecode/ParallelChannel.c").is_file():
            self.skipTest("Set DHSVM_REFERENCE to the pristine PNNL parallel tree")
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            src = work / "DHSVM/sourcecode"
            src.mkdir(parents=True)
            for name in ["channel.c", "ParallelChannel.c", "channel.h"]:
                original = REFERENCE / "DHSVM/sourcecode" / name
                (src / name).write_bytes(original.read_bytes().replace(b"\r\n", b"\n"))
            baseline = (src / "channel.c").read_text(encoding="latin-1")
            subprocess.run(["git", "apply", "--check", str(PATCH)], cwd=work, check=True)
            subprocess.run(["git", "apply", str(PATCH)], cwd=work, check=True)
            modified = (src / "channel.c").read_text(encoding="latin-1")
            parallel = (src / "ParallelChannel.c").read_text(encoding="latin-1")
            # Compile the actual functions independently of unrelated I/O, GA and heat code.
            router = "static int channel_route_segment("
            end = "int channel_step_initialize_network("
            (work / "reference.inc").write_text(excerpt(baseline, router, end), encoding="latin-1")
            (work / "candidate.inc").write_text(
                excerpt(modified, router, end)
                + excerpt(modified, "void channel_free_network(", "void channel_init(")
                + excerpt(parallel, "static float *channel_flow;", "void\nChannelGatherHeatBudget("),
                encoding="latin-1")
            shutil.copyfile(TESTS / "channel_fixture.c", work / "fixture.c")
            exe = work / ("fixture.exe" if os.name == "nt" else "fixture")
            flags = [] if Path(cc).stem == "tcc" else ["-std=c11", "-O2"]
            subprocess.run([cc, *flags, "fixture.c", "-o", str(exe)], cwd=work, check=True)
            subprocess.run([str(exe)], cwd=work, check=True)


if __name__ == "__main__":
    unittest.main()
