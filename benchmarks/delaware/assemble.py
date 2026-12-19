"""Build the immutable, uncalibrated Delaware static inputs from staged sources.

Requires Python 3.11+, NumPy and requests. Weather and shadows have separate
manifests and are unpacked beside this bundle. Do not use the cold-start deck
for an annual timing without first completing the spin-up and restart checks.
"""
import argparse
import hashlib
import re
import shutil
import tarfile
import zipfile
from pathlib import Path

import numpy as np

N = 1931 * 4681
ACTIVE = 4116905
START = "04.01.2012.00.00.00"
ZIP = "DHSVM_FVCOM_coupling_set_up.zip"
MEMBER = ZIP[:-4] + "/DHSVM_input_namelist/Delaware.INPUT.MP.2013"
MD5 = "da819845f649645a028ab970b11fb9b6"
URL = "https://zenodo.org/api/records/20452089/files/" + ZIP + "/content"


def archived_deck(root):
    path = root / "archive" / ZIP
    if not path.is_file():
        import requests
        data = requests.get(URL, timeout=180)
        data.raise_for_status()
        path.parent.mkdir(parents=True, exist_ok=True)
        if hashlib.md5(data.content).hexdigest() != MD5:
            raise ValueError("unexpected Zenodo response")
        path.write_bytes(data.content)
    with path.open("rb") as src:
        if hashlib.file_digest(src, "md5").hexdigest() != MD5:
            raise ValueError("archive checksum changed")
    with zipfile.ZipFile(path) as z:
        return z.read(MEMBER).decode("latin-1")


def adapt(deck):
    # Both thresholds in the archived deck point to the same lost tsnow map.
    # Preserve a single transition with an explicit 0 C assumption.
    replacements = {
        "MODEL START": "04/01/2012-00", "MODEL END": "03/31/2013-21",
        "FRESH SNOW ALBEDO": "0.85", "RAIN THRESHOLD": "0.0",
        "SNOW THRESHOLD": "0.0", "ALBEDO MELTING MIN": "0.3",
        "ALBEDO ACCUMULATION MIN": "0.4", "MET FILE PATH": "./gridmet/",
        "STREAM NETWORK FILE": "./input/stream.network.dat",
        "STREAM CLASS FILE": "./input/stream.class.dat",
    }
    lines, section = [], ""
    for raw in deck.splitlines():
        line = raw.replace("\xa0", " ").partition("#")[0].strip()
        if not line:
            continue
        if line.startswith("["):
            section = line.upper()
        if section in ("[PLASTIC]", "[POINTSOURCE]", "[OUTPUT]", "[END]"):
            continue
        key, eq, value = line.partition("=")
        k = " ".join(key.upper().split())
        if k in ("PLASTICS", "POINT SOURCE"):
            continue
        if k in replacements:
            line = key.strip() + " = " + replacements.pop(k)
        lines.append(line)
    if replacements:
        raise ValueError("missing settings " + repr(replacements))
    return "\n".join(lines) + """
[OUTPUT]
Output Directory = ./output/
Initial State Directory = ./state/
Number of Output Pixels = 0
Number of Model States = 1
State Date 1 = 04/01/2013-00
Number of Map Variables = 0
Number of Image Variables = 0
Number of Graphics = 0
[END]
"""


def soil_table(deck, name):
    table = np.zeros((39, 4), dtype="<f4")
    found = set()
    for match in re.finditer(r"(?im)^" + name + r"\s+(\d+)\s*=(.*)$", deck):
        i = int(match.group(1))
        values = list(map(float, match.group(2).split()))
        if len(values) != 3 or i in found:
            raise ValueError(match.group(0))
        found.add(i)
        table[i] = values + values[-1:]
    if found != set(range(1, 39)):
        raise ValueError("incomplete " + name)
    return table


def cold_start(out, deck, mask, soil):
    fc = soil_table(deck, r"Field\s+Capacity")
    por = soil_table(deck, "Porosity")
    if np.any(fc[soil[mask]] > por[soil[mask]]):
        raise ValueError("field capacity exceeds porosity")
    zeros = np.zeros(N, dtype="<f4")
    for name, count in (("Interception", 5), ("Snow", 8)):
        with (out / f"{name}.State.{START}.bin").open("wb") as dest:
            for _ in range(count):
                zeros.tofile(dest)
    with (out / f"Soil.State.{START}.bin").open("wb") as dest:
        for i in range(4):
            np.where(mask, fc[soil, i], 0).astype("<f4").tofile(dest)
        for _ in range(4):  # surface and 3 soil temperatures, deg C
            np.where(mask, 5, 0).astype("<f4").tofile(dest)
        for _ in range(2):  # soil heat and runoff
            zeros.tofile(dest)


def bundle(directory, dest):
    members = sorted(p for p in directory.rglob("*") if p.is_file())
    manifest = dest.with_suffix(".sha256")
    with manifest.open("w", encoding="ascii", newline="\n") as lst:
        with tarfile.open(dest, "w:gz", compresslevel=2) as tar:
            for path in members:
                name = path.relative_to(directory).as_posix()
                with path.open("rb") as src:
                    digest = hashlib.file_digest(src, "sha256").hexdigest()
                print(digest, name, sep="  ", file=lst)
                tar.add(path, arcname=name)
    print(dest, dest.stat().st_size, "bytes,", len(members), "files")


def build(root, tag):
    deck = adapt(archived_deck(root))
    work = root / "packages" / tag
    data, state = work / "input", work / "state"
    data.mkdir(parents=True)
    state.mkdir()
    (work / "spinup.in").write_text(deck, encoding="ascii", newline="\n")
    net = root / "terrain/network"
    for name in ["dem_filled002.bin", "stream.map.dat", "stream.network.dat",
                 "stream.class.dat", "surface.routing.txt"]:
        shutil.copyfile(net / name, data / name)
    shutil.copyfile(net / ("Channel.State." + START), state / ("Channel.State." + START))
    shutil.copyfile(root / "basin/final/mask.bin", data / "mask.bin")
    for name in ["soilclass.bin", "soildepth.bin"]:
        shutil.copyfile(root / "soils" / name, data / name)
    mask = np.fromfile(data / "mask.bin", "u1") != 0
    veg = np.fromfile(root / "land/veg.bin", "u1")
    soil = np.fromfile(data / "soilclass.bin", "u1")
    if mask.size != N or mask.sum() != ACTIVE or soil.size != N or veg.size != N:
        raise ValueError("grid size or active count changed")
    for a, limit in [(veg, 15), (soil, 38)]:
        a[~mask] = 1
        if a.min() < 1 or a.max() > limit:
            raise ValueError("invalid active class")
    veg.tofile(data / "veg.bin")
    soil.tofile(data / "soilclass.bin")
    for name in ("dem_filled002.bin", "soildepth.bin"):
        f = np.fromfile(data / name, "<f4")
        if f.size != N or not np.isfinite(f[mask]).all():
            raise ValueError(name)
    cold_start(state, deck, mask, soil)
    bundle(work, work.with_suffix(".tgz"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--tag", default="static02")
    parser.add_argument("--archive-only", action="store_true")
    args = parser.parse_args()
    if args.archive_only:
        archived_deck(args.root)
        archive = args.root / "archive"
        with zipfile.ZipFile(archive / ZIP) as z:
            for member in (MEMBER, MEMBER.replace("2013", "2012")):
                destination = archive / member
                destination.parent.mkdir(parents=True, exist_ok=True)
                data = z.read(member)
                if destination.exists():
                    if destination.read_bytes() != data:
                        raise FileExistsError(destination)
                else:
                    destination.write_bytes(data)
    else:
        build(args.root, args.tag)
