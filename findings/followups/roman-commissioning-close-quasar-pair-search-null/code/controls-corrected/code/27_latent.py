"""Latent-image (persistence) test for the companions of unknown nature (common rule of 2026-12-12 04:30 UTC).
A star that saturates a pixel leaves a latent image at that detector pixel in the next one or two exposures; with equal
dither steps the latents can fall on one sky position at two pixel positions and in every filter of a visit.
For each open companion: the exposures of the search in which it was detected (a detection within 0.08 arcsec of the
confirmed offset), its detector pixel in each, and the distinct dates. A companion detected on two or more dates cannot be a
latent image of one visit and is not tested further. For the others, up to 6 detection exposures: the one or two exposures
taken just before on the same detector (any program, any filter, within 120 minutes; all 18 detectors are read together, so
this is simply the preceding exposure), and from the L4 catalogue of that detector the sources within 6 pixels of the
companion's pixel and the brightest within 40 pixels. A source of AB 18 or brighter within 6 pixels would allow a latent image.
usage: 27_latent.py <seldir>   -> <seldir>/open_cases/latent.csv, latent_summary.csv      (one request at a time)"""
import os, sys, io, glob
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
import pandas as pd, pyarrow.parquet as pq
os.chdir(ROOT)
seldir = sys.argv[1]; OUT = seldir + "/open_cases"; RAD = 6.0; MAXEXP = 6
V = pd.read_csv(seldir + "/checks/verdicts.csv"); C = pd.read_csv(seldir + "/candidates.csv"); C = C[C.grade == 1].copy()
C["tag"] = "g1_" + C.oid + ["" if k == 0 else "_" + "bcdefgh"[k - 1] for k in C.groupby("oid").cumcount()]
U = V[V.outcome.str.contains("unclassified")].merge(C[["tag", "dE", "dN"]], on="tag")
D = pd.read_parquet(seldir + "/detections.parquet"); M = pd.read_parquet(seldir + "/meas_all.parquet", columns=["cid", "kind", "oid", "prog", "exp", "det", "filt", "start", "xdet", "ydet"])
D = D.merge(M[M.kind == "P"], on="cid")
meta = pd.concat([pd.read_parquet(f, columns=["kind", "oid", "exp", "det", "j00", "j01", "j10", "j11"]) for d in ("cut_F19", "cut_rest", "cut_known") for f in sorted(glob.glob(WORK + "/%s/cut_*.parquet" % d))], ignore_index=True)
meta = meta[meta.kind == "P"].drop_duplicates(["oid", "exp", "det"]).set_index(["oid", "exp", "det"])
E = pd.read_csv(WORK + "/exposures_all.csv", low_memory=False).sort_values("start").reset_index(drop=True); E["t"] = pd.to_datetime(E.start); E["k"] = np.arange(len(E))
kof = E.set_index("exp").k.to_dict()
CACHE = WORK + "/fu/latent_l4"; os.makedirs(CACHE, exist_ok=True)


def cat(prog, exp, det, filt):
    fn = "%s/%s_%s.parquet" % (CACHE, exp, det)
    if os.path.exists(fn): return pd.read_parquet(fn)
    raw = http_get("roman/public/%s/L4/%s_%s_%s_cat.parquet" % (prog, exp, det, str(filt).lower()), retries=3)
    c = pq.read_table(io.BytesIO(raw), columns=["x_psf", "y_psf", "psf_flux", "kron_flux"]).to_pandas(); c.to_parquet(fn); return c


rows = []; summ = []
for u in U.itertuples():
    d = D[(D.oid == u.oid) & (np.hypot(D.dE - u.dE, D.dN - u.dN) <= 0.08)].sort_values("sn", ascending=False).drop_duplicates("cid").sort_values("start")
    dates = sorted(set(d.start.str[:10])); span_h = (pd.to_datetime(d.start).max() - pd.to_datetime(d.start).min()).total_seconds() / 3600 if len(d) else np.nan
    s = dict(tag=u.tag, n_detection_exposures=len(d), dates=" ".join(dates), n_dates=len(dates), span_hours=span_h, filters=" ".join(sorted(set(d.filt))), exposures_tested=0, predecessors_checked=0, predecessors_not_checked=0,
             source_within_6px=0, brightest_ab_within_6px=np.nan, brightest_ab_within_40px=np.nan)
    if len(dates) >= 2:
        s["result"] = "detected on %d dates: not a latent image of one visit" % len(dates); summ.append(s); print(u.tag, s["result"], flush=True); continue
    # spread the tested exposures over the filters
    d = d.assign(r=d.groupby("filt").cumcount()).sort_values(["r", "start"]).head(MAXEXP)
    for r in d.itertuples():
        if (u.oid, r.exp, r.det) not in meta.index: continue
        j = meta.loc[(u.oid, r.exp, r.det)]; dx, dy = np.linalg.solve(np.array([[j.j00, j.j01], [j.j10, j.j11]]), [u.dE, u.dN]); x, y = r.xdet + dx, r.ydet + dy
        s["exposures_tested"] += 1; k = kof.get(r.exp)
        for back in (1, 2):
            if k is None or k - back < 0: continue
            p = E.iloc[k - back]; dt = (pd.Timestamp(r.start) - p.t).total_seconds() / 60
            row = dict(tag=u.tag, exp=r.exp, det=r.det, filt=r.filt, start=r.start, x=round(float(x), 1), y=round(float(y), 1), prev=p.exp, prev_prog=p.prog, prev_filt=p.filt, prev_type=p.etype, back=back, min_before=round(dt, 1))
            if dt > 120:
                row["status"] = "predecessor more than 120 min earlier: no latent expected"; rows.append(row); continue
            if p.etype != "WFI_IMAGE":
                row["status"] = "NOT CHECKED: predecessor is not an imaging exposure (no catalogue)"; s["predecessors_not_checked"] += 1; rows.append(row); continue
            try:
                c = cat(str(p.prog), p.exp, r.det, p.filt); dd = np.hypot(c.x_psf - x, c.y_psf - y); fl = np.nanmax(np.stack([c.psf_flux.fillna(0).values, c.kron_flux.fillna(0).values]), 0)
                ab = lambda f: float(31.4 - 2.5 * np.log10(max(f, 1e-3)))
                n6 = int((dd < RAD).sum()); row.update(status="ok", n_within6=n6, brightest_ab_within6=ab(fl[dd < RAD].max()) if n6 else np.nan, brightest_ab_within40=ab(fl[dd < 40].max()) if (dd < 40).any() else np.nan)
                s["predecessors_checked"] += 1; s["source_within_6px"] += int(n6 > 0)
                s["brightest_ab_within_6px"] = np.nanmin([s["brightest_ab_within_6px"], row["brightest_ab_within6"]]) if n6 else s["brightest_ab_within_6px"]
                s["brightest_ab_within_40px"] = np.nanmin([s["brightest_ab_within_40px"], row["brightest_ab_within40"]])
            except Exception as e:
                row["status"] = "NOT CHECKED: " + repr(e)[:60]; s["predecessors_not_checked"] += 1
            rows.append(row)
    b6 = s["brightest_ab_within_6px"]
    s["result"] = ("NOT TESTED: no predecessor catalogue could be read" if s["predecessors_checked"] == 0 and s["predecessors_not_checked"] > 0 else
                   "no exposure within 120 min before any detection: no latent expected" if s["predecessors_checked"] == 0 else
                   "latent image possible: AB %.1f source at the pixel in a preceding exposure" % b6 if b6 == b6 and b6 <= 18.0 else
                   "no bright source at the pixel in the preceding exposures (%d checked%s)" % (s["predecessors_checked"], "; faint source of AB %.1f within 6 px" % b6 if b6 == b6 else ""))
    summ.append(s); print(u.tag, s["result"], flush=True)
pd.DataFrame(rows).to_csv(OUT + "/latent.csv", index=False); T = pd.DataFrame(summ); T.to_csv(OUT + "/latent_summary.csv", index=False)
pd.set_option("display.width", 250); print(T.round(2).to_string(index=False))
