"""Per-candidate evidence figures (light curve + baseline/in-dip/deficit
stamps) and the full same-detector-pixel latent (persistence) check for the
six pixel-pass candidates.
Latent check per AGENTS_COMMON 2026-12-12: for the first in-dip exposure,
take the star's detector pixel; in the two preceding exposures on the same
detector, fetch a cutout at that same detector pixel and record saturated
(DQ bit 1) pixels within 3 px and the brightest pixel value there.
Outputs: skydex/muse_occulters/<entry-id>/cand_<n>.webp (staged copies later
by 07_entry), work/muse_occulters/results/latent_candidates.csv, log lines.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import importlib.util
spec = importlib.util.spec_from_file_location("pv", os.path.join(here, "05_pixelvet.py"))
PV = importlib.util.module_from_spec(spec); spec.loader.exec_module(PV)
import calcut_copy as CC
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

SRC_DIRS = {"lmc": "work/lmc/lc", "m13": "work/m13/lc", "p1092": "work/exoplanet/lc1092"}


def fetch(src, det, date, sid_row, i_exp, want_dq=False, centre_xy=None):
    prog = "1054" if src == "bulge1054" else PV.SRC_CFG[src][1]
    filt = "f146" if src in ("lmc", "m13", "bulge1054") else PV.SRC_CFG[src][2]
    detname = det.split("_")[-1] if src == "bulge1054" else det
    E = PV.exposures_for(src, det, date)
    if centre_xy is None:
        X, Y = PV.predict_xy(src, det, date, sid_row, i_exp)
    else:
        X, Y = centre_xy
    exp = E["exp"][i_exp]
    key = f"roman/public/{prog}/L2/{exp}_{detname}_{filt}_cal.asdf"
    cut = CC.fetch_cutout(exp, detname, int(round(X)), int(round(Y)), half=12, want_dq=want_dq, key=key)
    data = cut["data"].astype("f8") * cut["njy_per_dn"]
    return dict(data=data, dq=cut.get("dq"), px=X - cut["x0"], py=Y - cut["y0"], X=X, Y=Y, exp=exp)


def centred_img(m, half=12):
    img = m["data"]; cx, cy = int(round(m["px"])), int(round(m["py"]))
    out = np.full((2 * half + 1, 2 * half + 1), np.nan)
    y0 = max(0, half - cy); y1 = min(2 * half + 1, half - cy + img.shape[0])
    x0 = max(0, half - cx); x1 = min(2 * half + 1, half - cx + img.shape[1])
    out[y0:y1, x0:x1] = img[cy + y0 - half:cy + y1 - half, cx + x0 - half:cx + x1 - half]
    return out


def main():
    pv = pd.read_csv(os.path.join(ROOT, "work", "muse_occulters", "results", "pixel_vet.csv"))
    pp = pv[pv["pix_pass"] == 1].reset_index(drop=True)
    figdir = os.path.join(ROOT, "work", "muse_occulters", "results", "candfigs")
    os.makedirs(figdir, exist_ok=True)
    latent_rows = []
    for n, (_, r) in enumerate(pp.iterrows(), start=1):
        src, det, date = str(r["src"]), str(r["det"]), int(r["date"])
        sid_row = int(r["sid"]); i0 = int(r["istart"]); W = int(r["W"])
        # light curve (raw PSF flux, median-normalised)
        F = np.load(os.path.join(ROOT, SRC_DIRS[src], f"{det}_d{date}_psf.npy"), mmap_mode="r")
        row = np.array(F[sid_row], dtype="f8")
        med = np.nanmedian(row)
        lo = max(0, i0 - 25); hi = min(len(row), i0 + W + 25)
        # stamps
        in_idx = list(range(i0, i0 + W))
        base_idx = [i for i in (i0 - 1, i0 + W) if 0 <= i < len(row)]
        in_imgs = [centred_img(fetch(src, det, date, sid_row, i)) for i in in_idx]
        base_imgs = [centred_img(fetch(src, det, date, sid_row, i)) for i in base_idx]
        with np.errstate(all="ignore"):
            in_img = np.nanmedian(in_imgs, axis=0); base_img = np.nanmedian(base_imgs, axis=0)
        deficit = base_img - in_img
        # latent: same detector pixel as first in-dip exposure, exposures i0-1, i0-2
        m0 = fetch(src, det, date, sid_row, i0)
        X0, Y0 = m0["X"], m0["Y"]
        lat = {}
        for k, iprev in enumerate((i0 - 1, i0 - 2), start=1):
            if iprev < 0:
                lat[f"prev{k}"] = "no preceding exposure in this set"
                continue
            mp = fetch(src, det, date, sid_row, iprev, want_dq=True, centre_xy=(X0, Y0))
            yy, xx = np.mgrid[0:mp["data"].shape[0], 0:mp["data"].shape[1]]
            near = (xx - mp["px"]) ** 2 + (yy - mp["py"]) ** 2 <= 9
            nsat = int(((mp["dq"] & 2) != 0)[near].sum()) if mp["dq"] is not None else -1
            peak = float(np.nanmax(mp["data"][near])) if near.any() else np.nan
            lat[f"prev{k}_nsat3px"] = nsat
            lat[f"prev{k}_peak_njy"] = peak
            lat[f"prev{k}_exp"] = mp["exp"]
        sat_any = any(isinstance(v, int) and v > 0 for v in (lat.get("prev1_nsat3px"), lat.get("prev2_nsat3px")))
        latent_rows.append(dict(src=src, det=det, date=date, ref_sid=int(r["ref_sid"]),
                                det_pixel_x=round(X0, 2), det_pixel_y=round(Y0, 2),
                                same_pixel_saturated_prev12=bool(sat_any), **lat))
        print(f"cand {n} {src} {det} sid{int(r['ref_sid'])} latent_sat_prev12={sat_any} prev1={lat.get('prev1_nsat3px')} prev2={lat.get('prev2_nsat3px')}", flush=True)
        # figure
        fig, axes = plt.subplots(1, 4, figsize=(11, 3.1), gridspec_kw=dict(width_ratios=[1.5, 1, 1, 1]))
        ax = axes[0]
        xx = np.arange(lo, hi)
        ax.plot(xx, row[lo:hi] / med, ".", ms=4, color="black")
        ax.axvspan(i0 - 0.5, i0 + W - 0.5, color="red", alpha=0.25)
        ax.axhline(1.0, color="grey", lw=0.8)
        ax.set_xlabel("exposure index"); ax.set_ylabel("PSF flux / median")
        ax.set_title(f"{src} {det} sid {int(r['ref_sid'])}: {W}-exp dip, depth {r['depth_frac']:.1%}")
        vmax = np.nanpercentile(base_img[np.isfinite(base_img)], 99.5)
        for ax_, img, ttl, cmap in ((axes[1], base_img, "baseline (median)", "viridis"),
                                    (axes[2], in_img, "in-dip (median)", "viridis"),
                                    (axes[3], deficit, "baseline − in-dip", "RdBu_r")):
            if ttl.startswith("baseline −"):
                v = np.nanpercentile(np.abs(deficit[np.isfinite(deficit)]), 99.0) if np.isfinite(deficit).any() else 1
                im = ax_.imshow(img, vmin=-v, vmax=v, cmap=cmap, origin="lower")
            else:
                im = ax_.imshow(img, vmin=0, vmax=vmax, cmap=cmap, origin="lower")
            ax_.add_patch(Circle((12, 12), 3, fill=False, edgecolor="red", lw=1.2))
            ax_.set_title(ttl, fontsize=9); ax_.set_xticks([]); ax_.set_yticks([])
        fig.tight_layout()
        png = os.path.join(figdir, f"cand{n}.png")
        fig.savefig(png, dpi=100)
        plt.close(fig)
        from PIL import Image
        im = Image.open(png).convert("RGB")
        webp = os.path.join(figdir, f"cand{n}.webp")
        im.save(webp, quality=78)
        print(f"  wrote {webp} {os.path.getsize(webp)} bytes", flush=True)
    pd.DataFrame(latent_rows).to_csv(os.path.join(ROOT, "work", "muse_occulters", "results", "latent_candidates.csv"), index=False)


if __name__ == "__main__":
    main()
