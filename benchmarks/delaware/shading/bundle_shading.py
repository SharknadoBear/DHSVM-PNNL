"""Package only the 13 verified shading fields for extraction into a DHSVM case."""

import argparse
import gzip
import hashlib
import json
import tarfile
from pathlib import Path


def package(source):
    meta = json.loads((source / "shading.json").read_text(encoding="utf-8"))
    fields = {m["file"]: m["sha256"] for m in meta["monthly"]}
    names = [f"Shadow.{i:02d}.bin" for i in range(1, 13)]
    if set(fields) != set(names) or len(meta["monthly"]) != 12:
        raise ValueError("Need all 12 monthly files")
    fields["SkyView.bin"] = meta["sky_sha256"]
    rows, cols = meta["shape"]
    archive = source / "shadow01.tgz"
    checks = source / "shadow01.sha256"
    lines = []
    with archive.open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=2, mtime=0) as gz:
            with tarfile.open(fileobj=gz, mode="w|", format=tarfile.USTAR_FORMAT) as tar:
                for filename in names + ["SkyView.bin"]:
                    path = source / filename
                    size = rows * cols * (4 if filename == "SkyView.bin" else 8)
                    if path.stat().st_size != size:
                        raise ValueError(f"Unexpected byte count for {filename}")
                    relative = f"./input/shadow/{filename}"
                    member = tarfile.TarInfo(relative)
                    member.size = size
                    with path.open("rb") as stream:
                        tar.addfile(member, stream)
                    lines.append(f"{fields[filename]}  {relative}\n")
    with tarfile.open(archive, mode="r|gz") as tar:
        observed = []
        for member in tar:
            if not member.isfile():
                raise ValueError("Unexpected non-file member")
            with tar.extractfile(member) as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            observed.append(f"{digest}  {member.name}\n")
    if observed != lines:
        raise ValueError("Archived files do not match shading.json")
    checks.write_bytes("".join(lines).encode("ascii"))
    with archive.open("rb") as stream:
        print(hashlib.file_digest(stream, "sha256").hexdigest(), archive.name, archive.stat().st_size)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="verified build directory")
    package(parser.parse_args().source)
