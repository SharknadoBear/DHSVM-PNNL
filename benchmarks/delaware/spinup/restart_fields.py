"""Quantify sensitivity to a PNNL state reload or alternate initialization.

Supply an uninterrupted output directory, a matching spin and restart pair
and/or a second uninterrupted output using the same layout. These differences
are reported in native units. They never define numerical acceptance limits.
"""
import argparse
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fields"))
import fields

DATES = ("2013033121", "2013040100", "2013060721", "2013100621", "2014021321", "2014033121")


def paired_catalogs(continuous, spin=None, restart=None, wet=None):
    if bool(spin) != bool(restart) or not (spin or wet):
        raise ValueError("Provide both spin and restart or a complete wet run")
    paths = [path.resolve() for path in (continuous, spin, restart, wet) if path]
    if len(paths) != len(set(paths)):
        raise ValueError("Separate output directories are required")
    base = fields.inventory(continuous)
    if sorted(base) != list(DATES):
        raise ValueError("Expected all six continuous diagnostic dates")
    cases = {}
    if spin:
        before, after = fields.inventory(spin), fields.inventory(restart)
        if sorted(before) != [DATES[0]] or sorted(after) != list(DATES[1:]):
            raise ValueError("Spin and restart must cover the six dates exactly at the study boundary")
        cases["restart"] = {**before, **after}
    if wet:
        cases["wet"] = fields.inventory(wet)
    ranks = len(base[DATES[0]])
    if any(sorted(files) != list(DATES) or any(len(v) != ranks for v in files.values())
           for files in cases.values()):
        raise ValueError("Expected identical date sets and rank counts")
    return base, cases


def differences(mask, continuous, *, spin=None, restart=None, wet=None, shape=fields.SHAPE):
    base, cases = paired_catalogs(continuous, spin, restart, wet)
    lookup, count, mask_hash = fields.active_index(mask, shape)
    for stamp in DATES:
        ref, fingerprint, rms = fields.load_reference(base[stamp], lookup, count)
        for name, other in cases.items():
            stats, digest = fields.measure(other[stamp], lookup, ref, rms, None)
            run = "spin" if name == "restart" and stamp == DATES[0] else name
            for field, row in zip(fields.FIELDS, stats, strict=True):
                yield dict(run=run, timestamp=stamp, field=field, cells=count,
                           **{k: row[k] for k in ("rmse", "max_abs_error", "max_cell",
                                                  "reference_at_max", "actual_at_max", "ref_rms")},
                           mask_sha256=mask_hash, reference_canonical_sha256=fingerprint,
                           rank_ordered_sha256=digest)
        del ref


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("mask", "continuous", "output"):
        parser.add_argument(key, type=Path)
    for key in ("spin", "restart", "wet"):
        parser.add_argument("--" + key, type=Path)
    args = parser.parse_args()
    rows = list(differences(args.mask, args.continuous, spin=args.spin, restart=args.restart, wet=args.wet))
    with args.output.open("x", newline="", encoding="ascii") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), "field comparisons across", rows[0]["cells"], "cells each")
