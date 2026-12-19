"""Fetch the fifteen 3DEP 1/3 arc-second tiles around the Delaware grid."""

import argparse
import base64
import concurrent.futures
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import requests


BASE = "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current"
TILES = [f"n{n}w{w:03d}" for n in range(39, 44) for w in range(75, 78)]
CHUNK = 1 << 20


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download(path, url):
    """Resume interrupted transfers only if the same object is still current."""
    receipt = path.with_suffix(path.suffix + ".json")
    if path.exists() and receipt.exists():
        info = json.loads(receipt.read_text(encoding="utf-8"))
        if info["url"] != url or digest(path) != info["sha256"]:
            raise ValueError(f"Local source mismatch for {path}. Inspect the cache.")
        return info
    if path.exists():
        raise FileExistsError(f"Unverified cached input {path}")
    part = path.with_suffix(path.suffix + ".part")
    tagfile = path.with_suffix(path.suffix + ".etag")
    for attempt in range(4):
        try:
            with requests.head(url, timeout=30) as head:
                head.raise_for_status()
                size = int(head.headers["Content-Length"])
                etag = head.headers["ETag"]
                md5 = head.headers.get("x-amz-meta-md5chksum")
                modified = head.headers["Last-Modified"]
            if not 0 < size <= (750_000_000 if path.suffix == ".tif" else 2_000_000):
                raise ValueError(f"Unexpected file size for {url}")
            offset = 0
            if part.exists() and tagfile.exists() and tagfile.read_text() == etag:
                offset = part.stat().st_size
            if offset > size:
                raise ValueError(f"Oversize partial file {part}")
            if offset < size:
                headers = {"If-Match": etag}
                if offset:
                    headers["Range"] = f"bytes={offset}-"
                with requests.get(url, headers=headers, stream=True, timeout=90) as response:
                    response.raise_for_status()
                    if response.headers["ETag"] != etag or (
                        offset and response.headers.get("Content-Range") !=
                        f"bytes {offset}-{size-1}/{size}"
                    ):
                        raise ValueError(f"Source changed during download of {url}")
                    with part.open("ab" if offset else "wb") as out:
                        tagfile.write_text(etag)
                        for chunk in response.iter_content(CHUNK):
                            out.write(chunk)
            if part.stat().st_size != size:
                raise IOError(f"Incomplete download for {url}")
            if md5:
                with part.open("rb") as stream:
                    actual = hashlib.file_digest(stream, "md5").digest()
                if base64.b64encode(actual).decode() != md5:
                    raise ValueError(f"USGS checksum mismatch for {part}")
            info = dict(url=url, last_modified=modified, etag=etag,
                        retrieved=datetime.now(timezone.utc).isoformat(),
                        bytes=size, sha256=digest(part), usgs_md5_base64=md5)
            part.rename(path)
            receipt.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
            tagfile.unlink(missing_ok=True)
            print(f"Verified {path.name} ({size:,} bytes)", flush=True)
            return info
        except (requests.RequestException, IOError) as error:
            if attempt == 3:
                raise
            print(f"{path.name}: {error}, retrying", flush=True)
            time.sleep(2**attempt)


def acquire(root, workers):
    raw = root / "raw"
    raw.mkdir(parents=True, exist_ok=True)

    def fetch(tile):
        result = {}
        for ext in ("xml", "tif"):
            path = raw / f"USGS_13_{tile}.{ext}"
            result[ext] = download(path, f"{BASE}/{tile}/{path.name}")
        return tile, result

    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        records = dict(pool.map(fetch, TILES))
    (root / "sources.json").write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Cache directory outside the source tree")
    parser.add_argument("--workers", type=int, choices=range(1, 7), default=3)
    args = parser.parse_args()
    acquire(args.root, args.workers)
