"""Rule B1: the 33 sample white dwarfs covered only by program 1006 (LMC), through the entry's crowding rule S4 (amendments A3, A5): one exposure in the
reddest filter, P_1 from the density of catalogue sources within 60 arcsec brighter than 0.10 x the predicted photosphere.  -> work/wd/fu/prog1006.csv, prog1006.json"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import sys, io, json; sys.path.insert(0, "code/wd")
from wdlib import *
import wdlib, pandas as pd, pyarrow as pa, pyarrow.parquet as pq, warnings
from wdexcess import *
warnings.simplefilter("ignore"); pa.set_cpu_count(1); pa.set_io_thread_count(1); FU = "work/wd/fu"
pl = pd.read_parquet(W + "/plan.parquet"); a = set(pl[pl.prog == 1006].iwd); b = set(pl[pl.prog != 1006].iwd); only = sorted(a - b); q = pl[(pl.prog == 1006) & pl.iwd.isin(only)].copy()
order = {x: i for i, x in enumerate(FILTS)}; q["fo"] = q.filt.map(order); q = q[q.fo == q.groupby("iwd").fo.transform("max")].sort_values(["iwd", "inside5", "jyear", "exp", "det"], ascending=[True, False, True, True, True]).groupby("iwd").head(1)
q["key"] = q.exp + "_wfi" + q.det.map("{:02d}".format) + "_" + q.filt
S = pd.read_csv(W + "/sample_parent.csv", low_memory=False)
if os.path.exists(W + "/sample_extra.csv"): S = pd.concat([S, pd.read_csv(W + "/sample_extra.csv")], ignore_index=True)
S = S.set_index("iwd"); rows = []; log = open(FU + "/queries_followup.log", "a")
for key, t in q.groupby("key"):
    try:
        r = wdlib._s.get(wdlib.BUCKET + "roman/public/1006/L4/%s_cat.parquet" % key, timeout=600); r.raise_for_status(); nb = len(r.content); c = pq.read_table(io.BytesIO(r.content), columns=["ra_psf", "dec_psf", "psf_flux", "psf_flux_err"]).to_pandas(); del r
        log.write("%s\troman bucket\tfu 1006 %s\tOK %d bytes\n" % (pd.Timestamp.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"), key, nb)); log.flush()
    except Exception as ex:
        log.write("%s\troman bucket\tfu 1006 %s\tFAILED %r\n" % (pd.Timestamp.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"), key, ex)); log.flush()
        for x in t.itertuples(): rows.append(dict(iwd=x.iwd, wd=x.wd, key=key, status="catalogue not fetched"))
        continue
    for x in t.itertuples():
        w = S.loc[x.iwd].to_dict(); P0 = predict_one(w, {}, {}, gaia_fluxes(w), {}, {}, allow_fit=False); pred = P0["pred"].get(x.filt, np.nan) if P0 else np.nan
        xi, eta = tan_project(c.ra_psf.values, c.dec_psf.values, x.ra_ep, x.dec_ep); d = np.hypot(xi, eta); fl = c.psf_flux.values; ann = (d > 3.0) & (d < 60.0) & np.isfinite(fl); area = np.pi * (60.0 ** 2 - 3.0 ** 2); n = int((fl[ann] >= 0.10 * pred).sum()) if np.isfinite(pred) else -1; rho = n / area
        m = d < 0.3; j = int(np.argmin(d)) if len(d) else -1
        rows.append(dict(iwd=x.iwd, wd=x.wd, G=w.get("Gmag", w.get("G", np.nan)), key=key, filt=x.filt, inside5=bool(x.inside5), status="OK", n_catalogue=len(c), pred_njy=float(pred), n_within_60=int(ann.sum()), n_bright=n, rho_per_arcsec2=rho, P1=float(1 - np.exp(-np.pi * rho)) if n >= 0 else np.nan,
                         n03=int(m.sum()), n1=int((d < 1).sum()), n3=int((d < 3).sum()), nearest_arcsec=float(d[j]) if j >= 0 else np.nan, nearest_flux_njy=float(fl[j]) if j >= 0 else np.nan, on_detector=bool((d < 60).sum() > 50)))
T = pd.DataFrame(rows); T["crowded"] = T.P1 > 0.05; T.to_csv(FU + "/prog1006.csv", index=False); ok = T[T.status == "OK"]
res = dict(n=len(T), fetched=int(len(ok)), with_prediction=int(ok.P1.notna().sum()), crowded=int((ok.P1 > 0.05).sum()), not_crowded=int((ok.P1 <= 0.05).sum()), median_P1=float(ok.P1.median()), min_P1=float(ok.P1.min()), max_P1=float(ok.P1.max()), median_sources_within_60=float(ok.n_within_60.median()), median_n_within_1arcsec=float(ok.n1.median()), filters=ok.filt.value_counts().to_dict(), not_crowded_objects=ok[ok.P1 <= 0.05][["iwd", "wd", "P1"]].to_dict("records"))
json.dump(res, open(FU + "/prog1006.json", "w"), indent=1); print(json.dumps(res))
