"""Fetch or reproduce the fixed Delaware daily discharge observations (Python 3.11+)."""

import argparse
import csv
import hashlib
import io
import json
import math
import shutil
from collections import Counter
from datetime import date, datetime, timedelta, timezone
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

REQUEST = Path(__file__).with_name("request.json")
CFS_TO_M3S = 0.028316846592
DAY = timedelta(days=1)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def urls(request):
    sites = ",".join(request["sites"])
    base = "https://waterservices.usgs.gov/nwis/"
    return {
        "daily.json": base + "dv/?" + urlencode(dict(
            sites=sites, parameterCd=request["parameter_code"], statCd=request["statistic_id"],
            startDT=request["start"], endDT=request["end"], format="json")),
        "sites.rdb": base + "site/?" + urlencode(dict(
            sites=sites, siteOutput="expanded", format="rdb")),
    }


def get_sources(root, request, offline):
    if offline:
        manifest = json.loads((root / "source_manifest.json").read_text(encoding="utf-8"))
        if manifest["request"] != request:
            raise ValueError("Request changed since retrieval")
        sources = manifest["sources"]
    else:
        if (root / "source_manifest.json").exists():
            raise FileExistsError("Choose a new directory or use --offline")
        if shutil.disk_usage(root).free <= 4 * request["estimated_mb"] * 1024**2:
            raise OSError("Insufficient disk space for observation request")
        sources = {}
    (root / "raw").mkdir(exist_ok=True)
    for name, url in urls(request).items():
        path = root / "raw" / name
        if offline:
            if sources[name]["url"] != url or sources[name]["sha256"] != sha256(path):
                raise ValueError(f"{name} source URL or checksum mismatch")
        else:
            with urlopen(url, timeout=60) as response:
                payload = response.read()
            path.write_bytes(payload)
            sources[name] = dict(url=url, path=f"raw/{name}", sha256=sha256(path),
                                 retrieved_utc=datetime.now(timezone.utc).isoformat())
    return sources


def parse_sites(raw, request):
    lines = (row for row in io.StringIO(raw) if not row.startswith("#"))
    reader = csv.DictReader(lines, delimiter="\t")
    next(reader)  # RDB field type/width declarations
    sites = {}
    for row in reader:
        key = row["site_no"]
        if key not in request["sites"] or key in sites or row["agency_cd"] != "USGS":
            raise ValueError(f"Unexpected or duplicate site {key}")
        if row["tz_cd"] != "EST" or row["local_time_fg"] != "Y":
            raise ValueError(f"Review daily time zone for {key}")
        area = float(row["drain_area_va"])
        lat, lon = float(row["dec_lat_va"]), float(row["dec_long_va"])
        if not (-76.5 < lon < -73 and 38 < lat < 43 and 0 < area < 20000):
            raise ValueError(f"Review Delaware coordinates or drainage area for {key}")
        sites[key] = dict(site_no=key, river=request["sites"][key], station=row["station_nm"],
                          latitude=lat, longitude=lon, datum=row["dec_coord_datum_cd"],
                          huc=row["huc_cd"], drainage_mi2=area, drainage_km2=area * 1.609344**2,
                          timezone="America/New_York")
    if set(sites) != set(request["sites"]):
        raise ValueError("Incomplete USGS monitoring-location response")
    return sites


def parse_series(series, request):
    source, var = series["sourceInfo"], series["variable"]
    code, = source["siteCode"]
    key = code["value"]
    stats = [v["optionCode"] for v in var["options"]["option"] if v["name"] == "Statistic"]
    if (code["agencyCode"] != "USGS" or key not in request["sites"]
            or var["variableCode"][0]["value"] != request["parameter_code"]
            or stats != [request["statistic_id"]] or var["unit"]["unitCode"] != "ft3/s"):
        raise ValueError(f"Unexpected site, parameter, statistic or units for {key}")
    records = {}
    first, last = date.fromisoformat(request["start"]), date.fromisoformat(request["end"])
    for group in series["values"]:
        for record in group["value"]:
            day = datetime.fromisoformat(record["dateTime"]).date()
            if day in records or not first <= day <= last:
                raise ValueError(f"Duplicate or out-of-range date {key} {day}")
            records[day] = record
    rows = []
    for i in range((last - first).days + 1):
        day = first + i * DAY
        rec = records.get(day)
        flags = sorted(rec["qualifiers"]) if rec else []
        value = float(rec["value"]) if rec else math.nan
        valid = math.isfinite(value) and value != var["noDataValue"] and value >= 0
        accepted = valid and "A" in flags and set(flags) <= {"A", "e"}
        rows.append(dict(date=day.isoformat(), discharge_m3s=value * CFS_TO_M3S if valid else "",
                         discharge_cfs=rec["value"] if valid else "", site_no=key,
                         qualifiers="|".join(flags) or "none", estimated=int("e" in flags),
                         approved=int("A" in flags), use=int(accepted)))
    return key, rows


def summarize(rows):
    return dict(days=len(rows), valid=sum(r["use"] for r in rows),
                approved=sum(r["approved"] for r in rows),
                estimated=sum(r["estimated"] for r in rows),
                flags=dict(Counter(r["qualifiers"] for r in rows)),
                excluded_dates=[r["date"] for r in rows if not r["use"]])


def prepare(root, request, offline=False):
    root.mkdir(parents=True, exist_ok=True)
    sources = get_sources(root, request, offline)
    sites = parse_sites((root / "raw/sites.rdb").read_text(encoding="utf-8-sig"), request)
    raw = json.loads((root / "raw/daily.json").read_bytes())
    tables = {}
    for series in raw["value"]["timeSeries"]:
        key, rows = parse_series(series, request)
        if key in tables:
            raise ValueError(f"Multiple discharge series at {key}")
        tables[key] = rows
    if set(tables) != set(sites):
        raise ValueError("Incomplete USGS discharge response")
    (root / "daily").mkdir(exist_ok=True)
    write_table(root / "sites.csv", [sites[k] for k in request["sites"]])
    paths = ["sites.csv"]
    for key, rows in tables.items():
        paths.append(f"daily/{key}.csv")
        write_table(root / paths[-1], rows)
    qc = {k: summarize(rows) for k, rows in tables.items()}
    manifest = dict(request=request, sources=sources, day="local civil day, America/New_York",
                    conversion_cfs_to_m3s=CFS_TO_M3S, qc=qc,
                    selection="Finite nonnegative USGS approved mean, allowing estimated (e)",
                    outputs_sha256={name: sha256(root / name) for name in paths})
    (root / "source_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    for key, info in qc.items():
        print(key, sites[key]["station"], info["valid"], "/", info["days"], info["flags"])
    if any(item["valid"] < .95 * item["days"] for item in qc.values()):
        raise ValueError("Below 95% accepted daily coverage. Review source_manifest.json.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--offline", action="store_true", help="reprocess verified raw sources")
    args = parser.parse_args()
    prepare(args.directory, json.loads(REQUEST.read_text(encoding="utf-8")), args.offline)
