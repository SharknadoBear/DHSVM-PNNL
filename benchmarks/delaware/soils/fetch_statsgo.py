"""Cache official USDA STATSGO2 archives intersecting the Delaware watershed."""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


def fetch(target):
    target.mkdir(exist_ok=True, parents=True)
    client = requests.Session()
    client.mount("https://", HTTPAdapter(max_retries=Retry(
        total=4, backoff_factor=2, status_forcelist=(429,500,502,503,504))))
    files = []
    for state in ("DE","MD","NJ","NY","PA"):
        path = target / f"wss_gsmsoil_{state}_[2016-10-13].zip"
        url = "https://websoilsurvey.nrcs.usda.gov/DSD/Download/Cache/STATSGO2/" + path.name
        tmp = path.with_suffix(".part")
        if not path.exists():
            with client.get(url, stream=True, timeout=120) as r:
                r.raise_for_status()
                with tmp.open("wb") as f:
                    for chunk in r.iter_content(1048576):
                        f.write(chunk)
            with zipfile.ZipFile(tmp) as z:
                if z.testzip() is not None:
                    raise ValueError(state)
            tmp.replace(path)
        with path.open("rb") as f:
            sha = hashlib.file_digest(f,"sha256").hexdigest()
        files.append(dict(state=state,url=url,filename=path.name,sha256=sha,
                          bytes=path.stat().st_size))
        print(files[-1],flush=True)
    (target/"sources.json").write_text(json.dumps(files,indent=2)+"\n",encoding="utf8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    fetch(p.parse_args().directory)
