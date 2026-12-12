"""Shared helpers for muse_occulters. Thread env vars MUST be set by the
entry script before numpy import; here we set them again defensively
(no-op if numpy already imported)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
import io, sys, threading
import numpy as np
import requests

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WORK = os.path.join(ROOT, "work", "muse_occulters")
INDEX = os.path.join(ROOT, "data", "index")
BUCKET = "https://stpubdata.s3.amazonaws.com/"
# light-curve matrix source dir, set by worker via env before importing lcprep
LCSRC = os.environ.get("MUSE_LCSRC", os.path.join(ROOT, "work", "lmc", "lc"))

_tls = threading.local()


def session():
    s = getattr(_tls, "s", None)
    if s is None:
        s = requests.Session()
        s.headers["User-Agent"] = "python-requests"
        _tls.s = s
    return s


def http_range(key, start=None, end=None, suffix=None, retries=6, timeout=120):
    hdr = {"Range": f"bytes=-{suffix}"} if suffix else {"Range": f"bytes={start}-{end}"}
    last = None
    for a in range(retries):
        try:
            r = session().get(BUCKET + key, headers=hdr, timeout=timeout)
            if r.status_code not in (200, 206):
                raise IOError(f"HTTP {r.status_code} for {key}")
            return r.content
        except Exception as e:  # noqa
            last = e
            import time; time.sleep(1.5 * (a + 1))
    raise last


def cal_key(exp, det):
    return f"roman/public/1018/L2/{exp}_{det}_f146_cal.asdf"  # overridden by explicit key in pixel vet


def ab_mag(flux_njy):
    with np.errstate(all="ignore"):
        return 31.4 - 2.5 * np.log10(flux_njy)
