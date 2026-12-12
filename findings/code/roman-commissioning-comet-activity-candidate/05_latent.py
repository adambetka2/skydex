"""Latent-image (persistence) test, RULES R7, pattern of code/transients2/21_latent_check.py
adapted to muse_comets measurements. For each measured target exposure, the 1-2
preceding exposures of the same program (any filter, from the wcs key list ordered
by exposure name) on the SAME detector: catalogue sources within 6 px of the target
pixel; brightest AB within 6 px and within 40 px; expected latent = 1.2e-4 x predecessor
flux. PASS unless a source AB<19 lies within 6 px AND measured F4 <= 1000x expected latent.
Outputs latent_check.csv, latent_summary.txt."""
import os, sys, re
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import cometlib as C
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from importlib import import_module
M04 = import_module("04_measure")  # for fetch_cat (module name starts with digit -> importlib)

L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)

meas_p = "work/muse_comets/measurements.csv"
if not os.path.exists(meas_p):
    P("no measurements.csv; nothing to test"); open("work/muse_comets/latent_summary.txt","w").write("\n".join(L)+"\n"); sys.exit(0)
M = pd.read_csv(meas_p, dtype={"prog": str})
Mt = M[M.kind == "target"] if "kind" in M else M
Mt = Mt[Mt.desig != "VALIDATION"] if "desig" in Mt else Mt
P(f"target measurements to latent-test: {len(Mt)}")
if not len(Mt):
    P("No attempted comet measurement: latent test not applicable (no single-visit comet signal claimed). "
      "Stated outcome: NOT APPLICABLE — no comet detection rests on any exposure.")
    open("work/muse_comets/latent_summary.txt","w").write("NOT APPLICABLE: no attempted comet measurement.\n")
    pd.DataFrame(columns=["label","exp","prev_exp","status"]).to_csv("work/muse_comets/latent_check.csv", index=False)
    sys.exit(0)
# program exposure order from wcs keys (exp name sorted = chronological within program)
keys_path = "work/transients/followup/third/keys_wcs.tsv"
if not os.path.exists(keys_path): keys_path = "data/index/keys.tsv"
prog_exps = {}
for line in open(keys_path):
    k = line.split("\t")[0]
    m = re.match(r"roman/public/(\d+)/L2/((r\d{19})_\d{4})_wfi(\d\d)_([a-z0-9]+)_wcs\.asdf$", k)
    if m:
        prog_exps.setdefault(m.group(1), {})[m.group(2)] = m.group(5)
rows = []
for r in Mt.itertuples():
    exps = sorted(prog_exps.get(str(r.prog), {}).keys())
    if r.exp not in exps:
        rows.append(dict(label=r.label, exp=r.exp, status="exp not in key list")); continue
    k = exps.index(r.exp)
    f_meas_njy = float(r.F4_nJy) if hasattr(r, "F4_nJy") and pd.notna(r.F4_nJy) else np.nan
    for back in (1, 2):
        if k - back < 0: continue
        pexp = exps[k-back]; pfilt = prog_exps[str(r.prog)][pexp]
        try:
            cat = M04.fetch_cat(str(r.prog), pexp, int(r.det), pfilt)
            xc = "x_psf" if "x_psf" in cat else "x_centroid"; yc = "y_psf" if "y_psf" in cat else "y_centroid"
            fc = "aper04_flux" if "aper04_flux" in cat else "psf_flux"
            d = np.hypot(cat[xc].values - r.x_pix, cat[yc].values - r.y_pix)
            within6 = cat[d < 6]; within40 = cat[d < 40]
            b6 = float(within6[fc].max()) if len(within6) else np.nan
            b40 = float(within40[fc].max()) if len(within40) else np.nan
            exp_lat = 1.2e-4 * b6 if np.isfinite(b6) else np.nan
            ratio = f_meas_njy / exp_lat if (np.isfinite(exp_lat) and exp_lat > 0 and np.isfinite(f_meas_njy)) else np.nan
            fail = bool(np.isfinite(b6) and C.abmag(b6) < 19 and (not np.isfinite(ratio) or ratio <= 1000))
            rows.append(dict(label=r.label, desig=r.desig, exp=r.exp, filt=r.filt, det=int(r.det), prog=str(r.prog),
                             x_pix=float(r.x_pix), y_pix=float(r.y_pix), prev_exp=pexp, prev_filt=pfilt, back=back,
                             n_within6=int(len(within6)), brightest_ab_within6=float(C.abmag(b6)) if np.isfinite(b6) else np.nan,
                             brightest_flux_within6_njy=b6, brightest_ab_within40=float(C.abmag(b40)) if np.isfinite(b40) else np.nan,
                             expected_latent_njy=exp_lat, measured_F4_njy=f_meas_njy, ratio_meas_to_latent=ratio,
                             status="FAIL" if fail else "ok"))
        except Exception as e:
            rows.append(dict(label=r.label, exp=r.exp, prev_exp=pexp, back=back, status="FAILED " + repr(e)[:100]))
O = pd.DataFrame(rows); O.to_csv("work/muse_comets/latent_check.csv", index=False)
for lab, g in O.groupby("label"):
    ok = g[~g.status.astype(str).str.startswith("FAIL")]
    fails = g[g.status.astype(str).str.startswith("FAIL")]
    P(f"{lab}: {len(g)} predecessor pairs, {int(g.status.astype(str).str.startswith('FAILED').sum())} failed fetch, "
      f"brightest within6 AB min {g.brightest_ab_within6.min() if 'brightest_ab_within6' in g else np.nan}, "
      f"within40 AB min {g.brightest_ab_within40.min() if 'brightest_ab_within40' in g else np.nan}, FAILs: {len(fails)}")
    if len(fails): P(fails.to_string(index=False))
open("work/muse_comets/latent_summary.txt", "w").write("\n".join(L) + "\n")
print("wrote latent_check.csv / latent_summary.txt")
