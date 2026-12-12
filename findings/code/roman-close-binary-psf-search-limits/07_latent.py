import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Step 7: latent-image (persistence) test, mirroring code/transients2/21_latent_check.py.
# For each candidate observation, check the same detector pixel in the preceding 1-2
# exposures (any filter, same program, within 120 min) for a bright star (AB < 18).
import io
import numpy as np, pandas as pd, requests, pyarrow.parquet as pq

UA = {"User-Agent": "muse-binaries-search/1.0"}
B = "https://stpubdata.s3.amazonaws.com/roman/public"

def cat(prog, exp, det, filt):
    url = f"{B}/{prog}/L4/{exp}_wfi{det:02d}_{filt.lower()}_cat.parquet"
    r = requests.get(url, headers=UA, timeout=300); r.raise_for_status()
    return pq.read_table(io.BytesIO(r.content),
                         columns=["x_psf", "y_psf", "psf_flux"]).to_pandas()

def main():
    obs = pd.read_csv("work/muse_binaries/candidate_obs.csv")
    cand = pd.read_csv("work/muse_binaries/candidates.csv")
    vpath = "work/muse_binaries/pixel_verdicts.csv"
    if os.path.exists(vpath):
        v = pd.read_csv(vpath)
        keep = v[v["pass_pixel"] == True][["ra", "dec"]]
        cand = cand.merge(keep, on=["ra", "dec"], how="inner")
        print(f"latent test on {len(cand)} pixel-passed candidates")
    rows = []
    expo_cache = {}
    for _, cr in cand.iterrows():
        co = obs[obs["prog"] == cr["prog"]]  # per-obs filt kept; 1049 pools filters
        co = co[np.hypot((co["ra"] - cr["ra"]) * np.cos(np.deg2rad(cr["dec"])) * 3600,
                         (co["dec"] - cr["dec"]) * 3600) < 0.5]
        prog = str(cr["prog"])
        if prog not in expo_cache:
            E = pd.read_csv(f"data/index/exposures_{prog}.csv").sort_values("start").reset_index(drop=True)
            expo_cache[prog] = E
        E = expo_cache[prog]
        for _, o in co.iterrows():
            m = E[E["exp"] == o["exp"]]
            if not len(m): continue
            k = int(m.index[0])
            for back in (1, 2):
                if k - back < 0: continue
                p = E.iloc[k - back]
                dt = (pd.Timestamp(o["start"]) - pd.Timestamp(p["start"])).total_seconds() / 60.0
                if dt > 120: continue
                try:
                    c = cat(prog, p["exp"], int(o["det"]), p["filt"])
                    d = np.hypot(c["x_psf"] - o["x_psf"], c["y_psf"] - o["y_psf"])
                    near = c[d < 6.0]
                    brab = float(31.4 - 2.5 * np.log10(max(near["psf_flux"].max(), 1e-3))) if len(near) else np.nan
                    rows.append(dict(ra=float(cr["ra"]), dec=float(cr["dec"]), exp=o["exp"], det=int(o["det"]),
                                     prev_exp=p["exp"], prev_filt=p["filt"], back=back, min_before=round(dt, 1),
                                     brightest_ab_within6=round(brab, 2) if np.isfinite(brab) else np.nan,
                                     status="ok"))
                except Exception as e:
                    rows.append(dict(ra=float(cr["ra"]), dec=float(cr["dec"]), exp=o["exp"], det=int(o["det"]),
                                     prev_exp=p["exp"], prev_filt=p["filt"], back=back, min_before=np.nan,
                                     brightest_ab_within6=np.nan, status="FAILED " + repr(e)[:80]))
                print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv("work/muse_binaries/latent_check.csv", index=False)

if __name__ == "__main__":
    main()
