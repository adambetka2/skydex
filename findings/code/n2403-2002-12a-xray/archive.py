"""Small public-file cache for the NGC 2403 follow-up. Run in the follow-up directory."""

import gzip
import hashlib
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

raw = Path("raw")
raw.mkdir(exist_ok=True)
base = "https://heasarc.gsfc.nasa.gov/FTP/xmm/data/"
session = requests.Session()
session.mount(
    "https://",
    HTTPAdapter(
        max_retries=Retry(
            total=3, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504]
        )
    ),
)
hashfile = Path(__file__).with_name("downloads.sha256")
checks = (
    {s.split()[1]: s.split()[0] for s in hashfile.read_text().splitlines()}
    if hashfile.exists()
    else {}
)
used = {}


def get(url, name=None, canonical=None):
    name = name or url.split("/")[-1]
    path = raw / name
    if name in used:
        return path
    if not path.exists():
        r = session.get(url, timeout=150)
        r.raise_for_status()
        path.write_bytes(r.content)
    data = path.read_bytes()
    if data.startswith(b"\x1f\x8b"):
        data = gzip.decompress(data)
    digest = hashlib.sha256(canonical(path) if canonical else data).hexdigest()
    if checks and digest != checks.get(name):
        raise ValueError(f"Input has changed: {name}")
    used[name] = digest
    return path


def pps(name):
    return get(f"{base}rev0/{name[1:11]}/PPS/{name}")


def save_manifest(kind):
    Path(kind + ".sha256").write_text(
        "".join(f"{used[k]}  {k}\n" for k in sorted(used))
    )
