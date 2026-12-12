"""Cutouts, plotted light curves and the per-exposure light-curve table for the Skydex entry of the Roman flare search.
usage (from the project root): FLARE_FITSEED=1 FLARE_TAG=v2 python skydex/flare/roman-commissioning-stellar-flare-candidates/make_assets.py
Reads work/flare/final/catalogue.csv (15_final.py), the stored light curves of the search and the pixel cutouts of 07_pixvet.py
(work/flare/vet); writes into this directory."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[k] = "1"
import sys, json
import numpy as np, pandas as pd
from PIL import Image
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "code", "flare"))
import flib as L
VET = os.path.join(L.WORK, "vet")
COL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#7c5cff", "#94a3b8"]


def webp(a, name, lo, hi, diverging=False):
    v = np.clip((a - lo) / (hi - lo), 0, 1)
    if diverging:      # blue - white - red
        r = np.clip(2 * v, 0, 1); b = np.clip(2 - 2 * v, 0, 1); g = np.minimum(r, b)
        rgb = np.stack([r, g, b], -1)
    else:
        v = np.arcsinh(8 * v) / np.arcsinh(8); rgb = np.stack([v, v, v], -1)
    im = Image.fromarray((255 * rgb[::-1]).astype("u1"), "RGB").resize((512, 512), Image.NEAREST)      # row 0 at the bottom (detector frame)
    fn = os.path.join(HERE, name); im.save(fn, "WEBP", quality=90, method=6); return os.path.getsize(fn)


if __name__ == "__main__":
    cat = pd.read_csv(os.path.join(L.WORK, "final", "catalogue.csv"))
    ver = cat[cat.tier == "A"].sort_values("dchi2", ascending=False).reset_index(drop=True)
    meta = dict(n_catalogue=int(len(cat)), n_verified=int(len(ver)), cutouts=[], lightcurves={})
    rows = []; series = []
    for i, c in cat.sort_values("dchi2", ascending=False).reset_index(drop=True).iterrows():
        Z = dict(np.load(os.path.join(L.SEARCH_DIR, c.ds, f"{c.det}_d{int(c.date)}_lc.npz")))
        j = np.flatnonzero(Z["sid"] == c.sid)[0]
        t_h = (Z["mjd"] - c.t_peak_mjd) * 24.0
        r = Z["r"][j].astype("f8"); ra = Z["r_ap"][j].astype("f8") if "r_ap" in Z else np.full(len(r), np.nan)
        full = c.tier == "A"                      # verified candidates: the whole night; the others: 40 exposures either side of the fitted peak
        kp = int(np.argmin(np.abs(t_h)))
        for k in (range(len(r)) if full else range(max(0, kp - 40), min(len(r), kp + 41))):
            rows.append((c["name"], k, round(float(Z["mjd"][k]), 6), round(float(t_h[k]), 4), "" if not np.isfinite(r[k]) else round(float(r[k]), 5), "" if not np.isfinite(ra[k]) else round(float(ra[k]), 5)))
    pd.DataFrame(rows, columns=["name", "exposure", "mjd_mid", "hours_from_fitted_peak", "psf_flux_residual", "aperture_flux_residual"]).to_csv(os.path.join(HERE, "lightcurves.csv"), index=False)
    # plotted series: the verified candidates, +-3 hours around the peak (all points; the long ones binned by 2)
    for i, c in ver.iterrows():
        Z = dict(np.load(os.path.join(L.SEARCH_DIR, c.ds, f"{c.det}_d{int(c.date)}_lc.npz")))
        j = np.flatnonzero(Z["sid"] == c.sid)[0]
        t_h = (Z["mjd"] - c.t_peak_mjd) * 24.0; r = Z["r"][j].astype("f8")
        ne = len(r); idx = np.arange(ne); tp = float(np.interp(c.t_peak_mjd, Z["mjd"], idx))
        pre = r[(idx < tp - c.t_half_min * 60 / (np.median(np.diff(Z["mjd"])) * 86400) - 1) & (idx > tp - 80)]
        base = np.nanmedian(pre) if np.isfinite(pre).sum() > 5 else 0.0
        m = np.isfinite(r) & (t_h > -2.0) & (t_h < 6.0)
        pts = [[round(float(a), 4), round(float(b - base), 4)] for a, b in zip(t_h[m], r[m])]
        series.append(dict(label=f"{c.designation} ({c.band} {c.mag_AB:.1f}, peak {100 * c.peak_frac_obs:.0f} %)", color=COL[i % len(COL)], style="points", points=pts))
        meta["lightcurves"][c["name"]] = len(pts)
        f = os.path.join(VET, f"pix_{c['name']}.npz")
        if os.path.exists(f) and len(meta["cutouts"]) < 8:
            P = np.load(f, allow_pickle=True); a = P["med_pre"][4:36, 4:36]; e = P["med_ev"][4:36, 4:36]; d = P["diff"][4:36, 4:36]
            lo, hi = np.nanpercentile(a, 5), np.nanpercentile(a, 99.8)
            dv = float(np.nanmax(np.abs(d[12:20, 12:20])))
            s1 = webp(a, f"{c['name']}_before.webp", lo, hi); s2 = webp(d, f"{c['name']}_difference.webp", -dv, dv, diverging=True)
            meta["cutouts"].append(dict(name=c["name"], before=f"{c['name']}_before.webp", difference=f"{c['name']}_difference.webp", bytes=[s1, s2],
                                        n_pre=int((P["kind"] == "pre").sum()), n_event=int((P["kind"] == "ev").sum()), diff_scale_nJy=dv))
    json.dump(series, open(os.path.join(HERE, "plot_series.json"), "w"))
    meta["plot_points"] = int(sum(len(s["points"]) for s in series))
    json.dump(meta, open(os.path.join(HERE, "assets.json"), "w"), indent=1)
    print(json.dumps(meta)[:1500])
