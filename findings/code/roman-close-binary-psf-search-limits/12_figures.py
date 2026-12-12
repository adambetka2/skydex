import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Step 12: example pixel-fit figures for the Skydex limits entry (2 passers).
# Usage: 12_figures.py <ra> <dec> <outname>
import sys, importlib.util
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
spec = importlib.util.spec_from_file_location("px", "code/muse_binaries/05_pixels.py")
px = importlib.util.module_from_spec(spec); spec.loader.exec_module(px)
from scipy.optimize import least_squares

def main():
    tra, tdec, outname = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    fits = pd.read_csv("work/muse_binaries/pixel_fits.csv")
    obs = pd.read_csv("work/muse_binaries/candidate_obs.csv")
    prim = pd.read_parquet("work/muse_binaries/primary_with_excess.parquet")
    co = obs[np.hypot((obs["ra"] - tra) * np.cos(np.deg2rad(tdec)) * 3600,
                      (obs["dec"] - tdec) * 3600) < 0.5].sort_values("start")
    o = co.iloc[0]
    # pick first obs with a good two-fit in pixel_fits
    ff = fits[np.hypot((fits["ra"] - tra) * np.cos(np.deg2rad(tdec)) * 3600,
                       (fits["dec"] - tdec) * 3600) < 0.5]
    ff = ff[np.isfinite(ff["dchi2"])].sort_values("dchi2", ascending=False)
    if len(ff):
        o = co[co["exp"] == ff.iloc[0]["exp"]].iloc[0]
    img = px.extract(str(o["prog"]), str(o["exp"]), str(o["filt"]), int(o["det"]))
    pr = prim[(prim["exp"] == o["exp"]) & (prim["det"] == int(o["det"]))]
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
    templ = np.nan_to_num(np.median(np.stack(tstack), axis=0), nan=0.0, posinf=0.0, neginf=0.0)
    craw, xi, yi = px.stamp(img["data"], o["x_psf"], o["y_psf"])
    eraw, _, _ = px.stamp(img["err"], o["x_psf"], o["y_psf"])
    ca = np.nan_to_num(px.align(craw, o["x_psf"], o["y_psf"], xi, yi), nan=0.0, posinf=0.0, neginf=0.0)
    ea = px.align(eraw, o["x_psf"], o["y_psf"], xi, yi)
    fr = px.fit_one(ca, ea, templ, o["orientation_pix"])
    print("fit:", fr)
    # rebuild models on central 21x21
    c = 15; w2 = 10
    d = ca[c - w2:c + w2 + 1, c - w2:c + w2 + 1]
    bkg = np.median(np.concatenate([d[0, :], d[-1, :], d[:, 0], d[:, -1]]))
    # single model via refit scale/offset at fitted two-model centre approx (0,0): use least_squares quick
    eraw_c = np.nan_to_num(ea[c - w2:c + w2 + 1, c - w2:c + w2 + 1].astype(float), nan=1.0)
    emed = np.nanmedian(eraw_c[eraw_c > 0]) if np.any(eraw_c > 0) else 1.0
    ec = np.clip(np.nan_to_num(eraw_c, nan=float(emed)), 1e-6, None)
    def ms(p):
        a, dx, dy, b = p; t = px.shift_fft(templ, dy, dx)
        return a * t[c - w2:c + w2 + 1, c - w2:c + w2 + 1] + b
    r1 = least_squares(lambda p: ((ms(p) - d) / ec).ravel(), [max(d.max(), 1), 0, 0, 0],
                       bounds=([0, -2, -2, -np.inf], [np.inf, 2, 2, np.inf]))
    m1 = ms(r1.x)
    def m2(fr):
        t1 = px.shift_fft(templ, fr["cy"] - fr["sy"] / 2, fr["cx"] - fr["sx"] / 2)
        t2 = px.shift_fft(templ, fr["cy"] + fr["sy"] / 2, fr["cx"] + fr["sx"] / 2)
        return fr["a1"] * t1[c - w2:c + w2 + 1, c - w2:c + w2 + 1] + fr["a2"] * t2[c - w2:c + w2 + 1, c - w2:c + w2 + 1]
    mm2 = m2(fr)
    # two-model background: add single-fit bkg
    mm2 = mm2 + r1.x[3]
    vmax = np.percentile(d, 99.5)
    fig, ax = plt.subplots(1, 4, figsize=(10, 2.8))
    for a, im, title in zip(ax, [d, d - m1, d - mm2, mm2],
                           ["data", "residual: single PSF", "residual: two PSF", "two-PSF model"]):
        v = vmax if title in ("data", "two-PSF model") else vmax * 0.35
        a.imshow(im, origin="lower", cmap="viridis", vmin=-0.05 * vmax if "residual" in title else 0, vmax=v)
        a.set_title(title, fontsize=9); a.set_xticks([]); a.set_yticks([])
    fig.suptitle(f"RA {tra:.4f} Dec {tdec:+.4f}  {o['exp']} wfi{int(o['det']):02d} {o['filt']}  "
                 f"sep {fr['sep_arcsec']:.3f} arcsec  ratio {fr['ratio']:.2f}  dchi2 {fr['dchi2']:.0f}", fontsize=9)
    fig.tight_layout()
    out = f"work/muse_binaries/{outname}"
    fig.savefig(out, dpi=80)
    print("saved", out, os.path.getsize(out))

if __name__ == "__main__":
    main()
