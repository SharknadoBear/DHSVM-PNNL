"""Exercise the clock and both generated source trees without a cluster runtime."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
PREPARE = HERE.parent / "prepare.py"
PNNL = Path(os.environ.get("DHSVM_REFERENCE", HERE.parents[3] / "PNNL-reference"))
PIN = "29da29452ab516bb10eb72a5b7bc7a845c4bcd08"
CC = os.environ.get("CC", "cc")
FLAGS = [] if Path(CC).stem == "tcc" else ["-std=c11", "-O2"]
MPI = """
#ifndef TEST_MPI_H
#define TEST_MPI_H
#define MPI_COMM_WORLD 1
#define MPI_MAX 2
#define MPI_DOUBLE 3
#define MPI_MIN 4
#define MPI_SUM 5
#define MPI_BXOR 6
#define MPI_UNSIGNED_LONG_LONG 7
#define MPI_INT 8
int MPI_Bcast(void *, int, int, int, int);
int MPI_Gather(const void *, int, int, void *, int, int, int, int);
int MPI_Abort(int, int);
int MPI_Barrier(int);
int MPI_Comm_rank(int, int *);
int MPI_Comm_size(int, int *);
int MPI_Reduce(const void *, void *, int, int, int, int, int);
double MPI_Wtime(void);
#endif
"""
GA = """
int GA_Cluster_nnodes(void);
int GA_Destroy(int);
int GA_Nodeid(void);
void GA_Error(char *, int);
void GA_Dgop(double *, int, char *);
void GA_Fgop(float *, int, char *);
void GA_Fill(int, void *);
void GA_Igop(int *, int, char *);
"""
FIXTURE = r"""
#include <stdio.h>
#include <stdlib.h>
static double now;
static int model_flush(FILE *file) {
    if (!file) now += 2;
    return fflush(file);
}
#define fflush model_flush
#include "wall.h"

double MPI_Wtime(void) { return now; }
int MPI_Barrier(int comm) { ++now; return 0; }
int MPI_Abort(int comm, int status) { exit(1); }
int MPI_Reduce(const void *data, void *result, int n, int type, int op, int root, int comm)
{
    const double *local = data;
    double *maximum = result;
    if (n != 3 || type != MPI_DOUBLE || op != MPI_MAX || root != 0 || comm != MPI_COMM_WORLD)
        exit(2);
    if (local[0] != 19 || local[1] != 14 || local[2] != 14) exit(3);
    maximum[0] = 23; /* non-root rank was slower */
    maximum[1] = 14;
    maximum[2] = 21;
    return 0;
}
int main(void)
{
    DHSVMClock timer = {0};
    dhsvm_clock_begin(&timer);
    timer.steps = 2920;
    now += 7;
    double audit = dhsvm_audit_begin();
    now += 5;
    dhsvm_audit_end(&timer, audit);
    now += 3;

    dhsvm_clock_begin(&timer);
    if (timer.steps || timer.excluded || timer.spin != 14) return 4;
    timer.steps = 2920;
    now += 11;
    audit = dhsvm_audit_begin();
    now += 13;
    dhsvm_audit_end(&timer, audit);
    now += 5;
    dhsvm_clock_finish(&timer, 0);
    return 0;
}
"""


class TimingTest(unittest.TestCase):
    def test_net_rank_max_and_flush(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work / "mpi.h").write_text(MPI)
            (work / "check.c").write_text(FIXTURE)
            exe = work / ("check.exe" if os.name == "nt" else "check")
            subprocess.run([CC, *FLAGS, "-I.", "-I" + str(HERE), "check.c", "-o", str(exe)],
                           cwd=work, check=True)
            line = subprocess.check_output([str(exe)], cwd=work, text=True)
            self.assertEqual(line.strip(), "DHSVM_WALL steps=2920 spin=14.000000000 "
                             "seconds=23.000000000 excluded=21.000000000")

    def test_generated_builds(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            if os.environ.get("DHSVM_ARCHIVE"):
                archive = Path(os.environ["DHSVM_ARCHIVE"]).resolve()
            elif (PNNL / ".git").exists():
                archive = work / "source.tar"
                subprocess.run(["git", "archive", "--prefix=ref/", "--output", str(archive),
                                PIN, "DHSVM/sourcecode"], cwd=PNNL, check=True)
            else:
                self.skipTest("Set DHSVM_REFERENCE to a PNNL git checkout or DHSVM_ARCHIVE to git archive")
            (work / "mpi.h").write_text(MPI)
            (work / "ga.h").write_text(GA)
            for variant, switches in [("reference", []),
                                      ("mpi", ["--active-cells", "--indexed-startup",
                                               "--scatter-maps", "--land-loop"])]:
                for diagnostic in (False, True):
                    with self.subTest(variant=variant, diagnostic=diagnostic):
                        tree = work / f"{variant}-{int(diagnostic)}"
                        flags = ["--audit", "--profile"] if diagnostic else ["--clock"]
                        subprocess.run([sys.executable, "-B", str(PREPARE), str(archive), str(tree),
                                        "--variant", variant, *switches, *flags], check=True)
                        src = tree / "DHSVM/sourcecode"
                        main = (src / "MainDHSVM.c").read_text(encoding="latin-1")
                        agg = (src / "Aggregate.c").read_bytes()
                        self.assertNotIn(b"dhsvm_budget", agg)
                        if not diagnostic:
                            original = agg
                            self.assertNotIn("dhsvm_budget", main)
                        else:
                            self.assertEqual(agg, original)
                            self.assertEqual(main.count("phase_begin();"), 6)
                            self.assertEqual(main.count("phase_end("), 6)
                            self.assertEqual(main.count("dhsvm_budget("), 2)
                            hooks = ["dhsvm_budget(1,", "  Aggregate(&Map", "phase_reset();",
                                     "dhsvm_clock_begin(&bench);", "phase_end(4);",
                                     "dhsvm_audit_begin();", "dhsvm_budget(0,", "snapshot(",
                                     "dhsvm_audit_end(", "phase_begin();", "    Aggregate(&Map",
                                     "    ExecDump(", "phase_end(5);", "IncreaseTime(&Time);",
                                     "dhsvm_clock_finish(&bench, me);", "phase_report();",
                                     "  ExecDump(", "FinalMassBalance("]
                            pos = 0
                            for hook in hooks:
                                pos = main.index(hook, pos) + len(hook)
                        for unit in ("MainDHSVM", "Aggregate", "RouteSubSurface"):
                            subprocess.run([CC, *FLAGS, "-I.", "-I" + str(src), "-c",
                                            str(src / f"{unit}.c"), "-o", f"{unit}.o"],
                                           cwd=work, check=True)


if __name__ == "__main__":
    unittest.main()
