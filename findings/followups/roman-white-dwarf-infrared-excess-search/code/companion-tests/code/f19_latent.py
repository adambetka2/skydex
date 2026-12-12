"""Latent-image (persistence) test required by the project's common rules for sources resting on one date: for every Roman exposure of
WDJ170125.28+343530.59, the one and two exposures taken just before it by the same program on the same detector (any filter or target)
are searched for a bright source at the same detector pixel (within 6 px).  -> work/wd/fu/latent_3230.csv, latent_3230.json"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import sys, io, json; sys.path.insert(0, "code/wd")
from wdlib import *
import wdlib, pandas as pd, pyarrow as pa, pyarrow.parquet as pq, warnings
warnings.simplefilter("ignore"); pa.set_cpu_count(1); pa.set_io_thread_count(1); FU = "work/wd/fu"; I = 3230; RAD = 6.0
P = pd.read_parquet(W + "/phot_exposure.parquet"); P = P[(P.iwd == I) & P.matched].copy(); E = pd.read_parquet(W + "/exposures.parquet"); E = E[E.prog == 1009]; names = sorted(E.exp.unique()); pos = {n: k for k, n in enumerate(names)}; filt_of = E.drop_duplicates("exp").set_index("exp").filt.to_dict(); has = set(zip(E.exp, E.det))
rows = []; cache = {}; log = open(FU + "/queries_followup.log", "a")
def cat(exp, det):
    if (exp, det) in cache: return cache[(exp, det)]
    key = "%s_wfi%02d_%s" % (exp, det, filt_of[exp])
    try:
        r = wdlib._s.get(wdlib.BUCKET + "roman/public/1009/L4/%s_cat.parquet" % key, timeout=300); r.raise_for_status(); t = pq.read_table(io.BytesIO(r.content)); md = t.schema.metadata; c = t.select([x for x in ("x_psf", "y_psf", "x_centroid", "y_centroid", "psf_flux", "segment_flux", "kron_flux", "aper08_flux", "image_flags", "warning_flags") if x in t.schema.names]).to_pandas()
        st = md.get(b"roman.meta.exposure.start_time", b"").decode(); log.write("%s\troman bucket\tfu latent %s\tOK %d bytes\n" % (pd.Timestamp.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"), key, len(r.content))); log.flush(); cache[(exp, det)] = (c, st)
    except Exception as ex:
        log.write("%s\troman bucket\tfu latent %s\tFAILED %r\n" % (pd.Timestamp.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"), key, ex)); log.flush(); cache[(exp, det)] = (None, "")
    return cache[(exp, det)]
for r in P.sort_values("start").itertuples():
    k = pos[r.exp]
    for back in (1, 2):
        if k - back < 0: rows.append(dict(exp=r.exp, det=r.det, filt=r.filt, back=back, status="no earlier exposure")); continue
        pe = names[k - back]
        if (pe, r.det) not in has: rows.append(dict(exp=r.exp, det=r.det, filt=r.filt, back=back, prev=pe, status="no catalogue for this detector")); continue
        c, st = cat(pe, r.det)
        if c is None: rows.append(dict(exp=r.exp, det=r.det, filt=r.filt, back=back, prev=pe, status="catalogue not fetched")); continue
        x = c.x_psf.fillna(c.x_centroid) if "x_centroid" in c else c.x_psf; y = c.y_psf.fillna(c.y_centroid) if "y_centroid" in c else c.y_psf; d = np.hypot(x - r.x_psf, y - r.y_psf); fl = c[[q for q in ("psf_flux", "segment_flux", "kron_flux", "aper08_flux") if q in c]].max(axis=1); ab = 31.4 - 2.5 * np.log10(fl.clip(lower=1e-3))
        n6 = d < RAD; n30 = d < 30; dt = (pd.Timestamp(r.start) - pd.Timestamp(st)).total_seconds() / 60 if st else np.nan
        rows.append(dict(exp=r.exp, det=r.det, filt=r.filt, start=r.start, x=r.x_psf, y=r.y_psf, back=back, prev=pe, prev_filt=filt_of[pe], prev_start=st, minutes_before=dt, status="OK", n_within_6px=int(n6.sum()), brightest_ab_within_6px=float(ab[n6].min()) if n6.any() else np.nan, nearest_px=float(d.min()), n_within_30px=int(n30.sum()), brightest_ab_within_30px=float(ab[n30].min()) if n30.any() else np.nan, brightest_ab_on_detector=float(ab.min())))
T = pd.DataFrame(rows); T.to_csv(FU + "/latent_3230.csv", index=False); ok = T[T.status == "OK"]
res = dict(iwd=I, exposures=int(P.exp.nunique()), checks=len(T), checks_done=len(ok), not_done=T[T.status != "OK"].status.value_counts().to_dict(), with_source_within_6px=int((ok.n_within_6px > 0).sum()), with_source_brighter_than_18_within_6px=int((ok.brightest_ab_within_6px < 18).sum()), with_source_brighter_than_17_within_30px=int((ok.brightest_ab_within_30px < 17).sum()),
           brightest_within_6px=float(ok.brightest_ab_within_6px.min()) if ok.brightest_ab_within_6px.notna().any() else None, minutes_before_min=float(ok.minutes_before.min()), minutes_before_max=float(ok.minutes_before.max()), negative_time_gaps=int((ok.minutes_before < 0).sum()), same_pixel_as_own_previous_exposure=int((ok.nearest_px < 1.5).sum()), distinct_pixels=int(len(set(zip(P.det, (P.x_psf // 4).astype(int), (P.y_psf // 4).astype(int))))))
json.dump(res, open(FU + "/latent_3230.json", "w"), indent=1); print(json.dumps(res))
