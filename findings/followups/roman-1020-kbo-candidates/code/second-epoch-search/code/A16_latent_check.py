"""Latent-image (persistence) check of the first-epoch detections of SH-R1020-007 (AGENTS_COMMON, section of 2026-12-12 04:30 UTC;
reference implementation code/transients2/21_latent_check.py, read only).
For each of the 28 exposures of the stare (7 visits of 4 dithered exposures; 27 with a detection): the one and two exposures taken before it on the same detector
(WFI06), whatever the program or filter (the stare's own exposures, and before its first exposure the last exposures of the
visit that preceded it in the release-wide visit index); the L4 catalogue of that detector for those exposures; sources within
6 px and within 40 px of the object's detector pixel, with AB magnitude. A star of AB ~17 or brighter there would make a latent
image possible. Also the signature tests: is the object present in exposure 1 of each visit; does its detector position move
from one exposure to the next as its sky motion requires (a latent stays on its pixel).
usage: A16_latent_check.py -> work/satellite/A16_latent_check.csv, A16_latent_check.txt"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, "code")
import clib, s3util
from astropy.time import Time
W = "work/satellite"; OBJ = "SH-R1020-007"; RAD = 6.0; out = open(W + "/A16_latent_check.txt", "w"); os.makedirs(W + "/C/latent", exist_ok=True); pd.set_option("display.width", 250)
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
D = pd.read_csv("skydex_repo/findings/code/roman-1020-kbo-candidates/detections.csv"); D = D[D.id == OBJ].copy(); D["mjd0"] = Time(list(D.exposure_start_utc)).mjd
E = []
for f in sorted(glob.glob(W + "/C/wcs/r0102003001001???001_000?_wfi06_*_wcs.asdf")):
    m = clib.wcs_meta(f); b = os.path.basename(f); E.append(dict(prog="1020", exp=b.split("_wfi")[0], filt=b.split("_")[3], start=m["start"], exptime=m["exptime"]))
E = pd.DataFrame(E).sort_values("start").reset_index(drop=True)
V = pd.read_csv("work/transients/followup/CT1_third_roman_visits.csv"); V["mjd0"] = Time(list(V.start)).mjd; P = V[V.mjd0 < E.start.min() - 1e-4].sort_values("mjd0").tail(2)
say("%s: %d stare exposures on WFI06, %s to %s; exposures before the stare in the visit index (first or last exposure of a visit): %s" % (OBJ, len(E), Time(E.start.min(), format="mjd").isot[:19], Time(E.start.max(), format="mjd").isot[:19],
    "; ".join("%s %s %s (%.0f min before, pointing %.2f %+.2f)" % (r.prog, r.exp, r.filt, (E.start.min() - r.mjd0) * 1440, r.ra_ref, r.dec_ref) for r in P.itertuples())))
S = pd.concat([pd.DataFrame(dict(prog=P.prog.astype(str), exp=P.exp, filt=P.filt.str.lower(), start=P.mjd0, exptime=P.exptime)), E], ignore_index=True).sort_values("start").reset_index(drop=True); S["k"] = np.arange(len(S))
keys = {}
want = set(S.exp)
for line in open("data/index/keys.tsv"):
    k = line.split("\t")[0]
    if k.endswith("_cat.parquet") and "_wfi06_" in k and k.split("/")[-1].split("_wfi")[0] in want: keys[k.split("/")[-1].split("_wfi")[0]] = k
def cat(exp):
    if exp not in keys: return None
    f = "%s/C/latent/%s" % (W, keys[exp].split("/")[-1])
    if not os.path.exists(f): s3util.get(keys[exp], f)
    return pd.read_parquet(f)
rows = []
for e in E.itertuples():
    d = D[np.abs(D.mjd0 - e.start) < 30 / 86400.0]; k = int(S[S.exp == e.exp].k.iloc[0])
    if len(d): x, y, mag, has = float(d.detector_x.iloc[0]), float(d.detector_y.iloc[0]), float(d.kron_ab_mag.iloc[0]), True
    else: x = y = mag = np.nan; has = False
    for back in (1, 2):
        if k - back < 0: continue
        p = S.iloc[k - back]; dt = (e.start - p.start) * 1440; row = dict(exp=e.exp, filt=e.filt, detected=has, x=x, y=y, kron_ab=mag, prev=p.exp, prev_prog=p.prog, prev_filt=p.filt, back=back, min_before=round(dt, 1))
        if not has: rows.append(dict(row, status="no detection in this exposure")); continue
        if dt > 120: rows.append(dict(row, status="previous exposure more than 120 min earlier")); continue
        c = cat(p.exp)
        if c is None: rows.append(dict(row, status="no catalogue for the previous exposure on this detector")); continue
        xc = "x_psf" if "x_psf" in c else "x_centroid"; yc = "y_psf" if "y_psf" in c else "y_centroid"; fl = c["kron_flux"] if "kron_flux" in c else c["psf_flux"]; r_ = np.hypot(c[xc] - x, c[yc] - y)
        ab = lambda m: round(31.4 - 2.5 * np.log10(max(float(fl[m].max()), 1e-3)), 2) if m.any() else np.nan
        rows.append(dict(row, status="ok", n_cat=len(c), n_within6=int((r_ < RAD).sum()), brightest_ab_within6=ab(r_ < RAD), nearest_px=round(float(r_.min()), 1), brightest_ab_within40=ab(r_ < 40), brightest_ab_within200=ab(r_ < 200)))
R = pd.DataFrame(rows); R.to_csv(W + "/A16_latent_check.csv", index=False); ok = R[R.status == "ok"]
say("\nchecks made: %d (exposure, predecessor) pairs for %d detections; not made: %s" % (len(ok), ok.exp.nunique(), R[R.status != "ok"].status.value_counts().to_dict()))
say(ok[["exp", "filt", "x", "y", "kron_ab", "prev", "prev_filt", "back", "min_before", "n_within6", "brightest_ab_within6", "nearest_px", "brightest_ab_within40", "brightest_ab_within200"]].to_string(index=False))
b6 = ok.brightest_ab_within6.min(); b40 = ok.brightest_ab_within40.min(); b200 = ok.brightest_ab_within200.min()
say("\nbrightest catalogued source at the object's detector pixel in a preceding exposure: within 6 px AB %s; within 40 px AB %s; within 200 px AB %s (a latent needs a saturated star, about AB 17 or brighter, on the pixel)" % (b6, b40, b200))
say("pairs with a catalogued source within 6 px in the preceding exposure: %d of %d" % ((ok.n_within6 > 0).sum(), len(ok)))
if (ok.n_within6 > 0).any(): say(ok[ok.n_within6 > 0][["exp", "filt", "prev", "prev_filt", "back", "n_within6", "brightest_ab_within6", "nearest_px"]].to_string(index=False))
br = ok[(ok.brightest_ab_within40 < 17.5)]; say("pairs with a source brighter than AB 17.5 within 40 px in the preceding exposure: %d" % len(br))
if len(br): say(br[["exp", "filt", "x", "y", "prev", "prev_filt", "back", "nearest_px", "brightest_ab_within40"]].to_string(index=False))
# signature tests
D = D.sort_values("mjd0"); D["exp"] = [E.exp[np.argmin(np.abs(E.start - t))] for t in D.mjd0]; D["visit"] = D.exp.str[:19]; D["n"] = D.exp.str[-1].astype(int); nv = E.exp.str[:19].nunique()
say("\nsignature tests. The stare is %d visits (one per filter) of %d exposures; the telescope dithers between all exposures." % (nv, len(E) // nv))
say("detected in exposure 1 of %d of the %d visits (a latent is absent in the first exposure after a move and present in the next two); exposures without a detection: %s" % ((D.n == 1).sum(), nv, ", ".join(sorted(set(E.exp) - set(D.exp))) or "none"))
st = np.hypot(np.diff(D.detector_x), np.diff(D.detector_y)); samepix = (st < 10).sum()
say("shift of the object's detector position between successive detections: median %.0f px, smallest %.0f px; pairs of successive detections on the same pixel (within 10 px): %d. A latent appears at the pixel a star held one exposure earlier, so it would need a different bright star for each of the %d detections, each at the place the moving object should be." % (np.median(st), st.min(), samepix, len(D)))
g = D.groupby(D.exp.str[-1].astype(int)).agg(n=("exp", "size"), x=("detector_x", "median"), y=("detector_y", "median")); say("detections by dither position (exposure number within a visit): " + "; ".join("%d: %d detections near pixel (%.0f, %.0f)" % (i, r.n, r.x, r.y) for i, r in g.iterrows()))
out.close()
