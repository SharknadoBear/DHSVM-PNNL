"""Materialize the pinned PNNL source and optional MPI extensions in an empty tree.

Create the input with git archive --prefix=ref/ --format=tar.gz on 29da294.
This leaves the upstream checkout and the serial DHSVM build untouched.
"""
import argparse
from pathlib import Path
import shutil
import subprocess
import tarfile
from textwrap import dedent, indent

ROOT = Path(__file__).resolve().parent
PNNL = "29da29452ab516bb10eb72a5b7bc7a845c4bcd08"


def unpack(archive, work):
    work.mkdir(parents=True)
    with tarfile.open(archive) as src:
        if src.pax_headers.get("comment") != PNNL:
            raise ValueError("expected git archive of PNNL parallel " + PNNL)
        for member in src:
            if member.isdir():
                continue
            name = Path(member.name)
            if (not member.isfile() or name.parts[0] != "ref" or
                    ".." in name.parts or name.is_absolute()):
                raise ValueError(member.name)
            path = work.joinpath(*name.parts[1:])
            path.parent.mkdir(parents=True, exist_ok=True)
            data = src.extractfile(member).read()
            if b"\0" not in data:
                data = data.replace(b"\r\n", b"\n")
            path.write_bytes(data)
            if member.mode & 0o111:
                path.chmod(0o755)


def apply(work, patch):
    subprocess.run(["git", "-c", "core.autocrlf=false", "apply", "--whitespace=error-all",
                    str(patch)], cwd=work, check=True)


def insert(path, hooks):
    """Insert each hook at a unique line boundary in the pinned main program."""
    s = path.read_text(encoding="latin-1")
    for marker, replacement in hooks.items():
        if s.count(marker) != 1:
            raise ValueError(marker)
        s = s.replace(marker, replacement)
    path.write_bytes(s.encode("latin-1"))


def fuse_output(code):
    """Share the pinned per-cell sums between startup and the vertical loop."""
    apply(code.parents[1], ROOT / "patches/fuse_output.patch")
    path = code / "Aggregate.c"
    source = path.read_text(encoding="latin-1")

    def span(first, after):
        if source.count(first) != 1 or source.count(after) != 1:
            raise ValueError(f"unexpected Aggregate.c section: {first.strip()}")
        begin = source.index(first)
        return source[begin:source.index(after, begin)]

    canopy = span("        NVegL = Veg->NLayers[VegMap[y][x].Veg - 1];",
                  "        /* aggregate radiation data */")
    snow = span("        /* aggregate snow data */", "        if (VegMap[y][x].Gapping) {")
    # Keep the expressions and order of additions from PNNL. Radiation is
    # already touched by MassEnergyBalance, so it stays in the later pass.
    header = f"""static inline void sum_canopy(int y, int x, int NSoilL, LAYER *Veg,
                              VEGPIX **VegMap, EVAPPIX **Evap, PRECIPPIX **Precip,
                              AGGREGATED *Total)
{{
  int NVegL, i, j;
{indent(dedent(canopy).rstrip(), "  ")}
}}

static inline void sum_snow(int y, int x, SNOWPIX **Snow, AGGREGATED *Total)
{{
{indent(dedent(snow).rstrip(), "  ")}
}}
"""
    (code / "vertical_totals.h").write_bytes(header.encode("latin-1"))
    insert(path, {
        canopy: """        if (Evap)
          sum_canopy(y, x, NSoilL, Veg, VegMap, Evap, Precip, Total);

""",
        snow: """        if (Snow)
          sum_snow(y, x, Snow, Total);

""",
    })
    # Only the time-step call has this indentation and argument wrapping.
    post = ("    Aggregate(&Map, &Options, TopoMap, &Soil, &Veg, VegMap, EvapMap, PrecipMap,\n"
            "\t      RadiationMap, SnowMap, SoilMap, &Total, VType, Network, &ChannelData, &roadarea, Time.Dt);")
    insert(code / "MainDHSVM.c", {
        post: """    /* NULL maps have already been summed in the vertical loop. */
    Aggregate(&Map, &Options, TopoMap, &Soil, &Veg, VegMap, NULL, NULL,
              RadiationMap, NULL, SoilMap, &Total, VType, Network, &ChannelData, &roadarea, Time.Dt);""",
    })


def clock(code):
    shutil.copyfile(ROOT / "diagnostics/wall.h", code / "wall.h")
    header = '#include "timing.h"'
    init = '  nproc = ParallelSize();'
    ready = '  TIMING_TASK_END("startup", 1);'
    step = '    TIMING_TASK_START("Time step initialization", 1);'
    final = '\n  TIMING_TASK_START("Output", 1);\n\n  ExecDump'
    insert(code / "MainDHSVM.c", {
        header: header + '\n#include "wall.h"',
        init: init + '\n  MPI_Barrier(MPI_COMM_WORLD);\n  double init_start = MPI_Wtime();',
        ready: """  DHSVMClock bench = {0};
  double init_local = MPI_Wtime() - init_start, init_max;
  MPI_Reduce(&init_local, &init_max, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
  if (me == 0) {
    printf("DHSVM_INIT seconds=%.9f\\n", init_max);
    fflush(stdout);
  }
""" + ready,
        step: """    if (!bench.steps || (Time.Current.Year == 2013 && Time.Current.Month == 4 &&
        Time.Current.Day == 1 && Time.Current.Hour == 0 &&
        Time.Current.Min == 0 && Time.Current.Sec == 0)) {
      dhsvm_clock_begin(&bench);
    }
    ++bench.steps;
""" + step,
        final: '\n  dhsvm_clock_finish(&bench, me);\n' + final,
    })


def audit(code):
    for name in ("budget.h", "weights.h", "fields.h"):
        shutil.copyfile(ROOT / "diagnostics" / name, code / name)
    header = '#include "timing.h"'
    weights = '  InitInterpolationWeights(&Map, &Options, TopoMap, &MetWeights, Stat, NStats);'
    initial = '  /* setup for mass balance calculations */'
    output = '    TIMING_TASK_START("Output", 1);'
    budget = """dhsvm_budget(%d, Dump.Path, &Time, &Map, &ChannelData, TopoMap,
                 &Soil, SoilMap, &Veg, VegMap, VType, Network, EvapMap, PrecipMap, SnowMap);"""
    insert(code / "MainDHSVM.c", {
        header: header + '\n#include "budget.h"\n#include "weights.h"\n#include "fields.h"',
        weights: weights + '\n  AuditMetWeights(&Map, &Options, TopoMap, Stat, NStats, &MetWeights);',
        initial: '  ' + budget % 1 + '\n\n' + initial,
        output: """    double audit_begin = dhsvm_audit_begin();
    """ + budget % 0 + """
    snapshot(Dump.Path, &Time, &Map, TopoMap, &Soil, SoilMap, &Veg, VegMap, PrecipMap, SnowMap);
    dhsvm_audit_end(&bench, audit_begin);

""" + output,
    })


def profile(code):
    shutil.copyfile(ROOT / "diagnostics/stages.h", code / "stages.h")
    path = code / "MainDHSVM.c"
    s = path.read_text(encoding="latin-1")
    s = s.replace('#include "timing.h"', '#include "timing.h"\n#include "stages.h"')
    s = s.replace("      dhsvm_clock_begin(&bench);", "      phase_reset();\n      dhsvm_clock_begin(&bench);")
    for idx, name in enumerate(("Time step initialization", "Vertical mass/energy balance",
                                "Subsurface routing", "Channel routing", "Surface routing", "Output")):
        start = f'    TIMING_TASK_START("{name}", 1);'
        stop = f'    TIMING_TASK_END("{name}", 1);'
        if s.count(start) != 1:
            raise ValueError(start)
        s = s.replace(start, "    phase_begin();\n" + start)
        if name == "Channel routing":
            # Upstream omits this matching END marker.
            stop = '    TIMING_TASK_START("Surface routing", 1);'
            s = s.replace(stop, "    phase_end(3);\n" + stop)
        else:
            if s.count(stop) != 1:
                raise ValueError(stop)
            s = s.replace(stop, stop + f"\n    phase_end({idx});")
    s = s.replace("  dhsvm_clock_finish(&bench, me);",
                  "  dhsvm_clock_finish(&bench, me);\n  phase_report();")
    path.write_bytes(s.encode("latin-1"))


def prepare(args):
    unpack(args.archive, args.work)
    code = args.work / "DHSVM/sourcecode"
    if args.variant == "mpi":
        for patch in ("tiles", "channel", "weather", "state", "elevation"):
            apply(args.work, ROOT / "patches" / (patch + ".patch"))
        if args.active_cells:
            apply(args.work, ROOT / "patches/scan.patch")
        if args.indexed_startup:
            apply(args.work, ROOT / "patches/active.patch")
        if args.scatter_maps:
            apply(args.work, ROOT / "patches/raster.patch")
        if args.land_loop:
            apply(args.work, ROOT / "patches/land_loop.patch")
        if args.stream_cells:
            apply(args.work, ROOT / "patches/stream_cells.patch")
        if args.fuse_output:
            fuse_output(code)
        if args.cache_shadows:
            apply(args.work, ROOT / "patches/cache_shadows.patch")
        for file in (ROOT / "src").iterdir():
            if file.suffix in (".h", ".c"):
                shutil.copyfile(file, code / file.name)
    if args.clock or args.audit or args.profile:
        clock(code)
    if args.audit:
        audit(code)
    if args.profile:
        profile(code)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--variant", choices=["mpi", "reference"], default="mpi")
    parser.add_argument("--clock", action="store_true")
    parser.add_argument("--audit", action="store_true", help="include clocks, water and weight checks")
    parser.add_argument("--profile", action="store_true", help="time six hydrology phases")
    parser.add_argument("--indexed-startup", action="store_true", help="index channel IDs and distribute impervious routes in MPI")
    parser.add_argument("--active-cells", action="store_true", help="iterate cached active columns on MPI tiles")
    parser.add_argument("--scatter-maps", action="store_true", help="distribute complete rasters by MPI_Scatterv")
    parser.add_argument("--land-loop", action="store_true", help="fuse subsurface loops on active cells")
    parser.add_argument("--stream-cells", action="store_true", help="cache stream pixels for road-free hydrology")
    parser.add_argument("--fuse-output", action="store_true", help="sum canopy and snow in the active vertical loop")
    parser.add_argument("--cache-shadows", action="store_true",
                        help="reuse each month's fixed local shade planes across years")
    args = parser.parse_args()
    if args.fuse_output and not args.active_cells:
        parser.error("--fuse-output requires --active-cells")
    if args.stream_cells and not args.active_cells:
        parser.error("--stream-cells requires --active-cells")
    if args.land_loop and not args.active_cells:
        parser.error("--land-loop requires --active-cells")
    if args.variant == "reference" and (args.indexed_startup or args.active_cells or args.scatter_maps
                                        or args.cache_shadows):
        parser.error("MPI options cannot be applied to the reference")
    prepare(args)
