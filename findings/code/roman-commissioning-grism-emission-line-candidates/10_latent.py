"""Latent-image (persistence) test of 2026-12-12 04:30 UTC for candidates that rest on one date: for every red-filter exposure in which the
source lies on a detector (rows of work/highz/sel/l2_exposures.csv), the two exposures taken just before it on the same detector,
whatever the program, filter or element.  The time order comes from every exposure table available locally (data/index/exposures_*.csv,
14 imaging programs, and the dispersed index of the transient search, 17 programs); a program without a table cannot be seen, so the
time between the end of the preceding known exposure and the start of the detection exposure is reported (a short gap leaves no room
for an unlisted exposure; exposures 2+ of a visit follow exposure 1 of the same visit).
For each preceding exposure: (1) SATURATED pixels in a 7 x 7 px box of its DQ array at the candidate's detector pixel (row-range request);
(2) for imaging exposures, the L4 per-exposure catalogue of that detector: brightest source within 6 px and within 40 px (AB, Kron flux).
A latent image is possible when a saturated pixel or a source of AB < 18 lies within 6 px.
usage: 54_latent.py <cid> [<cid> ...] -> work/highz/sel/latent_check.csv, latent_check.txt"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, io, glob, re, numpy as np, pandas as pd, requests, pyarrow.parquet as pq
from roman_datamodels.dqflags import pixel as DQF
sys.path.insert(0, "code/bulge2"); import pix as L2PIX
B = "https://stpubdata.s3.amazonaws.com/"; S = requests.Session(); S.headers["User-Agent"] = "python-requests"; SAT = int(DQF.SATURATED.value)
T = []
for f in sorted(glob.glob("data/index/exposures_*.csv")):
    e = pd.read_csv(f); T.append(pd.DataFrame(dict(exp=e.exp, elem=e.filt.str.lower(), start=pd.to_datetime(e.start), exptime=e.exptime, prog=f[-8:-4])))
d = pd.read_csv("work/transients2/spec/dispersed_index.csv"); d["exp"] = d.exposure.str.slice(0, 25); d = d.drop_duplicates("exp")
T.append(pd.DataFrame(dict(exp=d.exp, elem=d.element.str.lower(), start=pd.to_datetime(d.start_utc), exptime=d.exptime_s, prog=d.program.astype(str))))
T = pd.concat(T, ignore_index=True).drop_duplicates("exp").sort_values("start").reset_index(drop=True); T["end"] = T.start + pd.to_timedelta(T.exptime, unit="s")
print(len(T), "exposures with known start times, programs:", sorted(T.prog.unique()))
KEYS = None
def has(k):
    global KEYS
    if KEYS is None: KEYS = set(l.split("\t")[0] for l in open("data/index/keys.tsv") if "_cal.asdf" in l or "_cat.parquet" in l)
    return k in KEYS
# usage: 10_latent.py <coverage.csv with cid,exposure,detector,x0,y0,start> <cid...>
L = pd.read_csv(sys.argv[1]); L = L[L.cid.isin(sys.argv[2:])].copy(); L["det"]=L.detector.astype(str).str.extract(r"(\d+)")[0].astype(int); L["x"]=L.x0; L["y"]=L.y0; L["filt"]=L.element.str.lower(); L["stem"]=L.exposure; L["exp"]=L.exposure.str.slice(0,25); rows = []
for r in L.itertuples():
    t0 = pd.Timestamp(r.start); prev = T[T.start < t0 - pd.Timedelta(seconds=1)].tail(2).iloc[::-1]; visit = r.exp[:19]; nexp = int(r.exp[-4:])
    for back, p in enumerate(prev.itertuples(), 1):
        gap = (t0 - p.end).total_seconds(); stem = "%s_wfi%02d_%s" % (p.exp, r.det, p.elem); k = "roman/public/%s/L2/%s_cal.asdf" % (p.prog, stem)
        o = dict(cid=r.cid, exposure=r.stem, filt=r.filt, det=r.det, x=round(r.x, 1), y=round(r.y, 1), start=r.start, exposure_number_in_visit=nexp, back=back, prev=stem, prev_program=p.prog, prev_same_visit=p.exp[:19] == visit,
                 prev_start=str(p.start)[:19], prev_exptime=round(float(p.exptime), 1), idle_s_before_detection=round(gap, 0) if back == 1 else np.nan)
        if not has(k): o["status"] = "no L2 file for this detector"; rows.append(o); continue
        try:
            st = L2PIX.cutout(k, r.x, r.y, half=3, names=("dq",)); q = np.asarray(st["dq"] if isinstance(st, dict) else st[0]).astype("u4"); o["n_saturated_7x7"] = int(((q & SAT) != 0).sum()); o["status"] = "ok"
        except Exception as e: o["status"] = "DQ FAILED " + repr(e)[:50]
        kc = "roman/public/%s/L4/%s_cat.parquet" % (p.prog, stem)
        if has(kc):
            try:
                c = pq.read_table(io.BytesIO(S.get(B + kc, timeout=300).content)).to_pandas(); xc = "x_psf" if "x_psf" in c else "x_centroid"; yc = "y_psf" if "y_psf" in c else "y_centroid"; fc = "kron_flux" if "kron_flux" in c else "psf_flux"
                dd = np.hypot(c[xc] - r.x, c[yc] - r.y); ab = lambda s: round(31.4 - 2.5 * np.log10(max(float(s.max()), 1e-3)), 2) if len(s) else np.nan
                o["n_cat_within6"] = int((dd < 6).sum()); o["brightest_ab_within6"] = ab(c[fc][dd < 6]); o["brightest_ab_within40"] = ab(c[fc][dd < 40])
            except Exception as e: o["status"] += "; CAT FAILED " + repr(e)[:40]
        rows.append(o)
O = pd.DataFrame(rows); O.to_csv("work/muse_grism/latent_check.csv", index=False); out = []; pd.set_option("display.width", 250)
for c, g in O.groupby("cid"):
    ok = g[g.status == "ok"]; hit = ok[(ok.n_saturated_7x7 > 0) | (ok.get("brightest_ab_within6", pd.Series(np.nan, index=ok.index)) < 18)]
    b1 = g[g.back == 1]
    out.append("%s: %d red exposures on a detector; preceding exposures examined %d of %d (two per exposure); with a saturated pixel within 3 px or a catalogue source AB < 18 within 6 px: %d; brightest catalogue source within 6 px: %s, within 40 px: %s; preceding exposure in the same visit: %d of %d; largest idle time before a detection exposure whose predecessor is in another visit: %s s; predecessor programs: %s" % (
        c, g.exposure.nunique(), len(ok), len(g), len(hit), ok.brightest_ab_within6.min() if "brightest_ab_within6" in ok else "n/a", ok.brightest_ab_within40.min() if "brightest_ab_within40" in ok else "n/a", int(b1.prev_same_visit.sum()), len(b1),
        b1[~b1.prev_same_visit].idle_s_before_detection.max() if (~b1.prev_same_visit).any() else "none", sorted(g.prev_program.unique())))
    if len(hit): out.append(hit.to_string(index=False))
    if (g.status != "ok").any(): out.append("  not examined: " + str(g[g.status != "ok"].status.value_counts().to_dict()))
open("work/muse_grism/latent_check.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))
