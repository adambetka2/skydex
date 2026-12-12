import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Roll-degeneracy check (RULES pixel criteria): for each pixel passer, compare fitted
# sky PA with the per-(exp,det) detector locus PA (median e_med_pa over primary rows).
# If exposures span <=5 deg roll and fitted PA is within 30 deg of locus PA, the
# signal is roll-degenerate (instrumental PA cannot be excluded).
import numpy as np, pandas as pd

def axial_diff(a, b):
    d = (np.asarray(a, float) - np.asarray(b, float)) % 180.0
    return np.where(d > 90, 180 - d, d)

prim = pd.read_parquet("work/muse_binaries/primary_with_excess.parquet")
fits = pd.read_csv("work/muse_binaries/pixel_fits.csv")
verd = pd.read_csv("work/muse_binaries/pixel_verdicts.csv")
passers = verd[verd["pass_pixel"] == True]
rows = []
for _, p in passers.iterrows():
    g = fits[(fits["ra"] == p["ra"]) & (fits["dec"] == p["dec"])]
    ok = g[(g["dchi2"] > 50) & (g["sep_arcsec"] >= 0.04) & (g["sep_arcsec"] <= 0.40) &
           (g["ratio"] >= 0.15) & (g["ratio"] <= 1.0)]
    diffs = []
    roll_range = 0.0
    rolls = []
    for _, o in ok.iterrows():
        pr = prim[(prim["exp"] == o["exp"]) & (prim["det"] == int(o["det"]))]
        if len(pr) == 0: continue
        locus_pa = float(np.median(pr["e_med_pa"].values))
        diffs.append(float(axial_diff(np.array([o["pa_sky_fit"]]), np.array([locus_pa]))[0]))
        rolls.append(float(o["pa_off"]))  # pa_off = sky-pix offset proxy; roll from candidate_obs below
    # roll range from candidate_obs
    obs = pd.read_csv("work/muse_binaries/candidate_obs.csv")
    co = obs[np.hypot((obs["ra"] - p["ra"]) * np.cos(np.deg2rad(p["dec"])) * 3600,
                      (obs["dec"] - p["dec"]) * 3600) < 0.5]
    if len(co):
        roll_range = float(co["roll_ref"].max() - co["roll_ref"].min())
    rows.append(dict(ra=p["ra"], dec=p["dec"], n_ok=len(ok), pa_diff_locus_med=float(np.median(diffs)) if diffs else np.nan,
                     roll_range_deg=roll_range,
                     roll_degenerate=bool(roll_range <= 5.0 and diffs and np.median(diffs) <= 30.0)))
out = pd.DataFrame(rows)
out.to_csv("work/muse_binaries/rollcheck_passers.csv", index=False)
print(out.to_string(index=False))
