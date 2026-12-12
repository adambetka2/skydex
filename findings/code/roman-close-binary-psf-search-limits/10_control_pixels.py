import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Pixel-stage false-positive control: run the IDENTICAL 05_pixels measurement+verdict
# on bright isolated SINGLES (catalogue z_e<2 in all their exposures, same mag window),
# matched in count per program to the ranked candidate subset (6,6,6,12).
import importlib.util
import numpy as np, pandas as pd
spec = importlib.util.spec_from_file_location("px", "code/muse_binaries/05_pixels.py")
px = importlib.util.module_from_spec(spec); spec.loader.exec_module(px)

def main():
    prim = pd.read_parquet("work/muse_binaries/primary_with_excess.parquet")
    prim["prog"] = prim["prog"].astype(str)
    cand = pd.read_csv("work/muse_binaries/candidates.csv")
    cand["prog_s"] = cand["prog"].astype(str).str.replace(r"\.0$", "", regex=True)
    SEL = {"1054": 6, "1018": 6, "1055": 6, "1049": 12}
    rng = np.random.default_rng(42)
    # singles: z_e<2 in every exposure of their (prog,filt or pooled) group
    prim["grp"] = np.where(prim["prog"] == "1049", "1049both",
                           prim["prog"] + "_" + prim["filt"].astype(str))
    prim["ra_r"] = np.round(prim["ra_use"] * 3600).astype(int)
    prim["dec_r"] = np.round(prim["dec_use"] * 3600).astype(int)
    g = prim.groupby(["grp", "ra_r", "dec_r"]).agg(n=("z_e", "size"), zmax=("z_e", "max"),
                                                   magmed=("mag", "median")).reset_index()
    singles = g[(g["zmax"] < 2) & (g["n"] >= 3)].copy()
    singles["prog_s"] = singles["grp"].str.extract(r"^(\d+)")[0]
    cache = {}
    def get_img(prog_, exp_, filt_, det_):
        kk = (str(exp_), int(det_))
        if kk not in cache:
            if len(cache) >= 3: cache.clear()
            cache[kk] = px.extract(str(prog_), str(exp_), str(filt_), int(det_))
        return cache[kk]
    fits = []
    for prog_s, nsel in SEL.items():
        pool = singles[singles["prog_s"] == prog_s]
        if len(pool) == 0:
            print(prog_s, "no control singles"); continue
        chosen = pool.sample(n=min(nsel, len(pool)), random_state=42)
        for _, srow in chosen.iterrows():
            ra_c = srow["ra_r"] / 3600.0; dec_c = srow["dec_r"] / 3600.0
            rows = prim[(prim["prog"] == prog_s) &
                        (np.abs(prim["ra_use"] - ra_c) * np.cos(np.deg2rad(dec_c)) * 3600 < 0.3) &
                        (np.abs(prim["dec_use"] - dec_c) * 3600 < 0.3)].sort_values("start").head(3)
            ok_rows = []
            for _, o in rows.iterrows():
                img = get_img(o["prog"], o["exp"], o["filt"], int(o["det"]))
                pr = prim[(prim["exp"] == o["exp"]) & (prim["det"] == int(o["det"]))]
                off = np.median(((pr["orientation_sky"] - pr["orientation_pix"]) % 180.0).values) if len(pr) else 0.0
                sg = pr[(pr["z_e"] < 2) & (np.abs(pr["mag"] - o["mag"]) < 0.75)].sort_values("mag").head(12)
                tstack = []
                for _, sr in sg.iterrows():
                    sraw, xi, yi = px.stamp(img["data"], sr["x_psf"], sr["y_psf"])
                    if sraw.shape != (31, 31): continue
                    sa = px.align(sraw, sr["x_psf"], sr["y_psf"], xi, yi)
                    bkg = np.median(np.concatenate([sa[0, :], sa[-1, :], sa[:, 0], sa[:, -1]]))
                    sa0 = np.nan_to_num(sa - bkg, nan=0.0, posinf=0.0, neginf=0.0)
                    sc = sa0.sum()
                    if np.isfinite(sc) and sc > 0: tstack.append(sa0 / sc)
                if not tstack: continue
                templ = np.median(np.stack(tstack), axis=0)
                craw, xi, yi = px.stamp(img["data"], o["x_psf"], o["y_psf"])
                eraw, _, _ = px.stamp(img["err"], o["x_psf"], o["y_psf"])
                ca = px.align(craw, o["x_psf"], o["y_psf"], xi, yi)
                ea = px.align(eraw, o["x_psf"], o["y_psf"], xi, yi)
                fr = px.fit_one(ca, ea, templ, o["orientation_pix"])
                pa_sky = (fr["pa_sep_pix"] + off) % 180.0 if np.isfinite(fr["pa_sep_pix"]) else np.nan
                fits.append(dict(prog=prog_s, ra=float(o["ra_use"]), dec=float(o["dec_use"]), exp=o["exp"],
                                 det=int(o["det"]), mag=float(o["mag"]), pa_sky_fit=float(pa_sky), **fr))
                ok_rows.append(fits[-1])
            print("control single", prog_s, ra_c, dec_c, [(round(r["dchi2"], 1) if np.isfinite(r["dchi2"]) else None) for r in ok_rows], flush=True)
    fdf = pd.DataFrame(fits)
    fdf.to_csv("work/muse_binaries/pixel_control_fits.csv", index=False)
    verdicts = []
    for (ra, dec), gg in fdf.groupby(["ra", "dec"]):
        ok = gg[(gg["dchi2"] > 50) & (gg["sep_arcsec"] >= 0.04) & (gg["sep_arcsec"] <= 0.40) &
                (gg["ratio"] >= 0.15) & (gg["ratio"] <= 1.0)]
        pas = ok["pa_sky_fit"].values; cons = False
        if len(ok) >= 2:
            cons = bool(np.max(px.axial_diff(pas, pas[0])) <= 20.0)
        verdicts.append(dict(ra=ra, dec=dec, n_ok=len(ok), n_tot=len(gg), pa_consistent=cons,
                             pass_pixel=bool(len(ok) >= 2 and cons)))
    vd = pd.DataFrame(verdicts)
    vd.to_csv("work/muse_binaries/pixel_control_verdicts.csv", index=False)
    print(vd.to_string())
    print(f"control singles passing pixel criteria: {int(vd['pass_pixel'].sum()) if len(vd) else 0} / {len(vd)}")

if __name__ == "__main__":
    main()
