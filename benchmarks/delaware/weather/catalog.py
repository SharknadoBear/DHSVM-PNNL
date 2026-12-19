"""Verify the exact Delaware gridded station order and model catalog signature."""
import argparse
import csv
from pathlib import Path
import struct

ORDER = Path(__file__).resolve().parents[1] / "manifests/gridmet-order.txt"
EXPECTED = "2197a75293091d6e"


def fingerprint(stations, order):
    # AuditMetWeights in parallel/diagnostics/weights.h uses little-endian
    # words and a zero-terminated basename. Station wind sets the flag to 0.
    by_name = {row["file"]: row for row in stations}
    if len(by_name) != len(stations) or len(order) != len(stations) or set(order) != set(by_name):
        raise ValueError("Station names must be unique and match the entire catalog")
    data = bytearray(struct.pack("<I", len(order)))
    for name in order:
        row = by_name[name]
        data.extend(struct.pack("<iifi", int(row["col"]), int(row["row"]),
                                float(row["elevation_m"]), 0))
        data.extend(name.encode("ascii") + b"\x00")
    value = 14695981039346656037
    for byte in data:
        value = ((value ^ byte) * 1099511628211) & 0xffffffffffffffff
    return f"{value:016x}"


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stations", type=Path, help="Reconstructed stations.csv")
    p.add_argument("--directory", type=Path, help="Also check directory order on the model filesystem")
    a = p.parse_args()
    with a.stations.open(encoding="utf-8-sig", newline="") as stream:
        stations = list(csv.DictReader(stream))
    names = ORDER.read_text(encoding="ascii").splitlines()
    signature = fingerprint(stations, names)
    if len(names) != 885 or signature != EXPECTED:
        p.error(f"Different station catalog {signature}")
    if a.directory and [path.name for path in a.directory.iterdir()] != names:
        p.error("Directory traversal order differs from the Perlmutter case")
    print(len(names), "stations, catalog", signature)
