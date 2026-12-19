"""Extract the seven-day smoke fixture from Bear's Chiwawa case, outside Git."""
import argparse
import datetime as dt
import io
from pathlib import Path
import re
import tarfile


def week(path):
    start = dt.datetime(1970, 10, 1)
    first = start.strftime("%m/%d/%Y-%H").encode()
    with path.open("rb") as src:
        # Only 64 records are needed from each multi-decade text file.
        previous = b""
        while block := src.read(1024*1024):
            pos = (previous + block).find(first)
            if pos >= 0:
                src.seek(pos - len(previous) - len(block), 1)
                break
            previous = block[-len(first):]
        data = []
        for i in range(64):
            stamp = (start + dt.timedelta(hours=3*i)).strftime("%m/%d/%Y-%H")
            row = src.readline().strip()
            if not row.startswith(stamp.encode() + b" "):
                raise ValueError(f"{path} missing {stamp}")
            data.append(row)
    return b"\n".join(data) + b"\n"


def bundle(repo, dest):
    base = repo / "TestCase/Chiwawa"
    paths = sorted((base / "LivnehForcing").glob("data_*"))
    if len(paths) != 320:
        raise ValueError("expected the 320 Chiwawa forcing series")
    with tarfile.open(dest, "x:gz") as tar:
        def add(path, data):
            item = tarfile.TarInfo(path.relative_to(repo).as_posix())
            item.size = len(data)
            tar.addfile(item, io.BytesIO(data))
        for folder in ["input", "modelstate"]:
            for path in sorted((base / folder).rglob("*")):
                if path.is_file() and not path.name.endswith(".hourly.bin"):
                    data = path.read_bytes()
                    if path.name == "stream.network.dat":
                        # PNNL tableio.lex accepts unsigned integer IDs only.
                        data, n = re.subn(rb'-1(\s+SAVE"Chiwawa")', rb'0\1', data)
                        if n != 1:
                            raise ValueError("Chiwawa outlet marker changed")
                    add(path, data)
        deck = base / "INPUT.Chiwawa.Baseline"
        text = deck.read_bytes().replace(b"\r\n", b"\n")
        text = text.replace(b"10/01/1971-00", b"10/07/1970-21")
        text = text.replace(b"Number of Grids = 167", b"Number of Grids = 322")
        add(deck, text)
        for path in paths:
            add(path, week(path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    bundle(args.repo, args.output)
