"""HTTP byte-range reader for ESO Phase 3 1-D spectra (single-row BINTABLE ADPs).

Adapted from Skydex findings/code/espresso-hz-planets-hrccs/lane9_fetch.py (Rhys Sullivan, 2026-12-08):
read the two FITS headers, compute the byte offset of each array column, then GET only those bytes.
"""
import time, os, fcntl, datetime, json, zoneinfo
import numpy as np
import requests
from astropy.io import fits

PORTAL = "https://dataportal.eso.org/dataportal_new/file/"
SIZES = {"D": 8, "E": 4, "J": 4, "I": 2, "K": 8, "B": 1}
DT = {"D": ">f8", "E": ">f4", "J": ">i4", "I": ">i2", "K": ">i8", "B": "u1"}
S = requests.Session()
S.headers["User-Agent"] = "spectra-techno/0.1 (python-requests)"


# Polite fetching: one lock file serialises every request from every process sharing TECHNO_NETDIR; after each
# request the holder sleeps until (bytes / rate) has elapsed, so the aggregate never exceeds the rate. The rate
# (bytes/s, default 1e6) is read from NETDIR/.netrate on every request, so it can be changed without a restart.
# TECHNO_NIGHT_PAUSE=1 additionally pauses all fetching 22:00-07:00 Europe/London (the budget this run worked under).
DATA = os.path.abspath(os.path.expanduser(os.environ.get("TECHNO_DATA", "data")))
NETDIR = os.path.abspath(os.path.expanduser(os.environ.get("TECHNO_NETDIR", DATA)))
os.makedirs(NETDIR, exist_ok=True)
LOCK, NETRATE = os.path.join(NETDIR, ".netlock"), os.path.join(NETDIR, ".netrate")
LONDON = zoneinfo.ZoneInfo("Europe/London")
NIGHT_PAUSE = os.environ.get("TECHNO_NIGHT_PAUSE") == "1"


def _rate():
    try:
        return max(1e4, float(open(NETRATE).read().strip()))
    except Exception:
        return 1.0e6


def _night_wait():
    while NIGHT_PAUSE:
        now = datetime.datetime.now(LONDON)
        if 7 <= now.hour < 22:
            return
        nxt = now.replace(hour=7, minute=0, second=0, microsecond=0)
        if now.hour >= 22:
            nxt += datetime.timedelta(days=1)
        time.sleep(min(600.0, (nxt - now).total_seconds() + 5))


def get_range(url, a, b, tries=5):
    for k in range(tries):
        _night_wait()
        with open(LOCK, "a") as lf:
            fcntl.flock(lf, fcntl.LOCK_EX)
            t0 = time.time()
            try:
                r = S.get(url, headers={"Range": f"bytes={a}-{b}"}, timeout=300)
                ok = r.status_code == 206
                n = len(r.content)
            except Exception:
                ok, n, r = False, 0, None
            finally:
                time.sleep(max(0.0, n / _rate() - (time.time() - t0)))
                fcntl.flock(lf, fcntl.LOCK_UN)
        if ok:
            return r.content
        if k == tries - 1:
            raise RuntimeError(f"range fetch failed: {url} {getattr(r, 'status_code', 'exc')}")
        time.sleep(3 + 5 * k)


_HCACHE = {}


def header_layout(url):
    """(h0, h1, data_start) with a disk cache of the column layout, so repeat visits cost no header bytes."""
    cf = os.path.join(DATA, "hdr_cache.jsonl")
    if not _HCACHE and os.path.exists(cf):
        for l in open(cf):
            d = json.loads(l); _HCACHE[d["url"]] = d
    if url in _HCACHE:
        d = _HCACHE[url]
        return d["d0"], {k: tuple(v) for k, v in d["cols"].items()}
    h0, h1, d0 = read_headers(url)
    cols = {k: list(v) for k, v in col_layout(h1).items()}
    d = dict(url=url, d0=d0, cols=cols); _HCACHE[url] = d
    with open(cf, "a") as fh:
        fh.write(json.dumps(d) + "\n")
    return d0, {k: tuple(v) for k, v in cols.items()}


def read_headers(url):
    n = 2880 * 40
    while True:
        buf = get_range(url, 0, n - 1)
        cards = [buf[i:i + 80] for i in range(0, len(buf) - 79, 80)]
        ends = [i for i, c in enumerate(cards) if c.rstrip() == b"END"]
        if len(ends) >= 2:
            h0_end = ((ends[0] + 1) * 80 + 2879) // 2880 * 2880
            h1_end = ((ends[1] + 1) * 80 + 2879) // 2880 * 2880
            if h1_end <= len(buf):
                h0 = fits.Header.fromstring(buf[:h0_end].decode("ascii", "replace"))
                h1 = fits.Header.fromstring(buf[h0_end:h1_end].decode("ascii", "replace"))
                return h0, h1, h1_end
        n *= 2
        if n > 20e6:
            raise RuntimeError("headers not found")


def col_layout(h1):
    off, lay = 0, {}
    for i in range(1, h1["TFIELDS"] + 1):
        tf = h1[f"TFORM{i}"].strip()
        npx, code = int(tf[:-1] or 1), tf[-1]
        lay[h1[f"TTYPE{i}"].strip()] = (off, npx, code, (h1.get(f"TUNIT{i}") or "").strip())
        off += npx * SIZES[code]
    assert off == h1["NAXIS1"], (off, h1["NAXIS1"])
    return lay


def fetch_columns(dp_id, cols):
    """Return (h0, h1, {col: array}) for the named columns (full length)."""
    url = PORTAL + dp_id
    h0, h1, d0 = read_headers(url)
    lay = col_layout(h1)
    out = {}
    for c in cols:
        if c not in lay:
            continue
        off, npx, code, _ = lay[c]
        raw = get_range(url, d0 + off, d0 + off + npx * SIZES[code] - 1)
        out[c] = np.frombuffer(raw, DT[code]).astype(DT[code][1:] if code != "B" else "u1")
    return h0, h1, out
