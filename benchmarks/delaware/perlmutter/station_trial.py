"""Render a pre-study weather traversal trial beside an existing paired build."""
import argparse
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent


def render(build, case, pilot, tools, version):
    for value in (build, case, pilot, tools, version):
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", value) or value == "..":
            raise ValueError("use names relative to the submission directory")
    template = (HERE / "profile.sbatch.in").read_text()
    header, rest = template.split("for spec in mpi-BALANCED mpi-STRIPED reference-STRIPED; do\n")
    _, launch = rest.split('  bin="$root/@BUILD@/$variant/model/DHSVM/sourcecode/DHSVM"\n')
    header = (header.replace("del-calibrate", "del-stations").replace("profile-", "stations-")
              .replace("00:19:00", "00:09:00"))
    code = (HERE / "station_trial.c").read_text()
    trial = r'''cd "$root/@BUILD@/mpi/model/DHSVM/sourcecode"
original="$root/@PILOT@/mpi-STRIPED"
(cd "$original" && sha256sum --quiet -c results.sha256 && sha256sum --quiet -c snapshots.sha256)
test "$(sha256sum DHSVM | cut -d' ' -f1)" = "$(head -1 "$original/manifest.txt" | cut -d' ' -f1)"
cat > "$work/station_trial.c" <<'SOURCE'
''' + code + r'''SOURCE
export WORK="$work"
python3 - <<'PY'
from pathlib import Path
import os, shlex, subprocess
work = Path(os.environ["WORK"])
cmake = Path("CMakeFiles/DHSVM.dir")
flags = []
for row in (cmake / "flags.make").read_text().splitlines():
    if row.partition(" = ")[0] in {"C_INCLUDES", "C_DEFINES", "C_FLAGS"}:
        flags.extend(shlex.split(row.partition(" = ")[2]))
obj = str(work / "station_trial.o")
subprocess.run(["cc", *flags, "-c", str(work / "station_trial.c"), "-o", obj], check=True)
cmd = shlex.split((cmake / "link.txt").read_text())
if cmd.count("-o") != 1 or cmd[cmd.index("-o") + 1] != "DHSVM":
    raise ValueError("unrecognized model link command")
cmd[cmd.index("-o") + 1] = str(work / "station_trial")
subprocess.run([cmd[0], "-Wl,--wrap=InitInterpolationWeights", obj, *cmd[1:]], check=True)
PY
bin="$work/station_trial"
sha256sum DHSVM "$bin" "$work/station_trial.c"
layout=STRIPED
for spec in sparse-1 dense-1 dense-2 sparse-2; do
  dest="$work/$spec"
  export DHSVM_TRIAL_STORAGE="${spec%-*}"
'''
    checks = r'''grep -Fx "DHSVM_TRIAL_STORAGE $DHSVM_TRIAL_STORAGE" run.log
cmp results.sha256 "$original/results.sha256"
cmp snapshots.sha256 "$original/snapshots.sha256"
cmp <(grep '^DHSVM_WEIGHTS ' run.log) <(grep '^DHSVM_WEIGHTS ' "$original/run.log")
sha256sum results.sha256 snapshots.sha256
echo 'RUN COMPLETE'
done
echo 'STATION TRIAL COMPLETE'
'''
    if not launch.endswith("echo 'RUN COMPLETE'\ndone\n"):
        raise ValueError("profile template changed")
    job = header + trial + launch.split("echo 'RUN COMPLETE'")[0] + checks
    subs = {"BUILD": build, "CASE": case, "PILOT": pilot, "TOOLS": tools, "VERSION": version,
            "NODES": "1", "RANKS": "128",
            "SHA": "f861e470b232a198ac59e96cd70a7c2f06ce7e60eb4cef3d4776eadaddfaf8bc"}
    return re.sub(r"@([A-Z]+)@", lambda m: subs[m[1]], job)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("build", "case", "pilot", "tools", "version"):
        p.add_argument(key)
    sys.stdout.buffer.write(render(**vars(p.parse_args())).encode())
