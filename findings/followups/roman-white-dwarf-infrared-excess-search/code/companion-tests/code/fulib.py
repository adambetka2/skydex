"""Helpers of the follow-up tests: logged HTTP requests (generic client name, at most 4 at a time per host by construction: the scripts are sequential per host)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import sys, io, json, time, datetime, numpy as np, pandas as pd, requests
sys.path.insert(0, "code/wd")
FU = "work/wd/fu"; LOG = FU + "/queries_followup.log"; HDR = {"User-Agent": "python-requests"}
_s = requests.Session(); _s.headers.update(HDR)
def now(): return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
def get(url, params=None, tag="", timeout=180, retries=2, data=None, raw=False):
    """GET (or POST when data is given: query forms of read-only services). Returns text (or bytes), or None on failure; every call is logged."""
    host = url.split("/")[2]; err = ""
    for k in range(retries + 1):
        try:
            r = _s.post(url, data=data, timeout=timeout) if data is not None else _s.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                open(LOG, "a").write("%s\t%s\t%s\tOK %d bytes\n" % (now(), host, tag, len(r.content))); return r.content if raw else r.text
            err = "HTTP %d: %r" % (r.status_code, r.text[:120])
        except Exception as e: err = repr(e)[:200]
        time.sleep(3 * (k + 1))
    open(LOG, "a").write("%s\t%s\t%s\tFAILED: %s\n" % (now(), host, tag, err)); return None
TARGETS = {3230: dict(name="WDJ170125.28+343530.59", short="J1701+3435"), 1400: dict(name="SDSS J134604.41+494957.3", short="J1346+4949"), 4699: dict(name="WDJ202016.44-295304.53", short="J2020-2953"),
           100015: dict(name="SDSS J165734.71+342652.3", short="J1657+3426")}
def target_table():
    T = pd.read_csv("work/wd/wd_table_all.csv", low_memory=False).set_index("iwd"); return T
