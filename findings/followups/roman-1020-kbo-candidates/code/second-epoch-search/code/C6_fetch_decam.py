"""Download the DECam pipeline-calibrated ('ooi') exposures of one sequence listed in work/satellite/C/frames_decam.csv.
usage: C6_fetch_decam.py <label> <proposal> <mjd0> <mjd1> [threads=4] [--only-middle | --ccds <file with CCD names>]
The archive ignores Range but serves selected HDUs (?hdus=0,i,j,...). --only-middle fetches the whole middle exposure (all CCDs,
for the footprints); --ccds fetches, for every exposure, the primary header and the named CCDs only (HDU numbers taken from the
whole middle exposure, checked against EXTNAME after each download). Anonymous GETs, generic client name, at most 4 connections.
Files go to work/satellite/decam/<label>/ (data only, no code there) with a manifest.csv in the form B4_stack.py reads."""
import sys, os, time, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
label, prop, m0, m1 = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]); NTH = min(int(sys.argv[5]) if len(sys.argv) > 5 else 4, 4); out = "work/satellite/decam/%s" % label; os.makedirs(out, exist_ok=True)
d = pd.read_csv("work/satellite/C/frames_decam.csv", low_memory=False); d = d[(d.proposal == prop) & (d.mjd >= m0) & (d.mjd <= m1) & d.archive_filename.str.contains("_ooi_")].drop_duplicates("dateobs_min").sort_values("dateobs_min")
d["fn"] = d.archive_filename.str.split("/").str[-1]; d.to_csv(out + "/manifest.csv", index=False); UA = {"User-Agent": "archive-coverage-check/1.0"}
HDUS = None; mid = d.iloc[len(d) // 2]
if "--only-middle" in sys.argv: d = d[d.fn == mid.fn]
if "--ccds" in sys.argv:
    from astropy.io import fits
    names = open(sys.argv[sys.argv.index("--ccds") + 1]).read().split()
    with fits.open("%s/%s" % (out, mid.fn)) as hd: idx = {h.name: i for i, h in enumerate(hd)}
    HDUS = sorted(idx[n] for n in names); d = d[d.fn != mid.fn]; print("CCDs", names, "-> HDUs", HDUS, flush=True)
def get(r):
    f = "%s/%s" % (out, r.fn)
    if os.path.exists(f) and (os.path.getsize(f) == r.filesize or HDUS is not None): return 0
    for attempt in range(5):
        try:
            t0 = time.time(); q = requests.get("https://astroarchive.noirlab.edu/api/retrieve/%s/" % r.md5sum, params=None if HDUS is None else {"hdus": ",".join(str(i) for i in [0] + HDUS)}, headers=UA, timeout=600, stream=True); q.raise_for_status()
            with open(f + ".part", "wb") as fh:
                for ch in q.iter_content(1 << 20): fh.write(ch)
            if HDUS is None and os.path.getsize(f + ".part") != r.filesize: raise IOError("size %d != %d" % (os.path.getsize(f + ".part"), r.filesize))
            if HDUS is not None:
                with fits.open(f + ".part") as hd:
                    if sorted(h.name for h in hd[1:]) != sorted(names): raise IOError("CCDs returned: %s" % [h.name for h in hd[1:]])
            os.replace(f + ".part", f); print("%s %.0f MB %.0fs" % (r.fn, os.path.getsize(f) / 1e6, time.time() - t0), flush=True); return os.path.getsize(f)
        except Exception as e:
            print("retry", r.fn, repr(e)[:120], flush=True); time.sleep(10)
    print("FAILED", r.fn, flush=True); return 0
print(len(d), "exposures, %.1f GB" % (d.filesize.sum() / 1e9), flush=True)
with ThreadPoolExecutor(NTH) as ex: tot = sum(ex.map(get, d.itertuples()))
print("done %.1f GB" % (tot / 1e9))
