"""Regenerate the two C/2024 R4 cutout PNGs with honest markers (2026-12-12,
coordinator query): red cross = predicted ephemeris pixel (Horizons position
through the 04_measure affine fit, stored x_pix/y_pix), white circle =
brightest finite pixel in the 91x91 stamp, cyan cross = r=8px windowed
centroid (the quantity quoted as cen_off_arcsec in measurements.csv).
Re-downloads the two cal images, deletes after use. Overwrites the two R4
PNGs in work/muse_comets/cutouts/ (07_summary converts them to webp)."""
import os, sys, math
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, requests
import cometlib as C
from importlib import import_module
M = import_module("04_measure")
import asdf
import matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

meas = pd.read_csv("work/muse_comets/measurements.csv", dtype={"prog": str})
r4 = meas[meas.desig.str.startswith("C/2024 R4")].sort_values("mjd_mid")
for r in r4.itertuples():
    tx, ty = float(r.x_pix), float(r.y_pix)
    stem = f"{r.exp}_wfi{int(r.det):02d}_{r.filt.lower()}"
    p = os.path.join(M.TMP, stem + "_cal.asdf")
    resp = requests.get(M.B + f"{r.prog}/L2/{stem}_cal.asdf", headers=C.UA, timeout=900); resp.raise_for_status()
    open(p, "wb").write(resp.content)
    with asdf.open(p) as af:
        img = np.asarray(af["roman"]["data"]).astype(float)
    os.remove(p)
    b = M.background(img, tx, ty)
    # r8 centroid as in 04_measure moments()
    yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]
    m8 = (np.hypot(xx-tx, yy-ty) <= 8) & np.isfinite(img)
    w = np.where(m8, np.maximum(img-b, 0.0), 0.0)
    cx = tx + float((w[m8]*(xx[m8]-tx)).sum()/w[m8].sum()); cy = ty + float((w[m8]*(yy[m8]-ty)).sum()/w[m8].sum())
    h = 45; x0 = int(tx)-h; y0 = int(ty)-h
    sub = img[max(y0,0):int(ty)+h+1, max(x0,0):int(tx)+h+1]
    jmax = np.unravel_index(np.nanargmax(np.where(np.isfinite(sub), sub, -np.inf)), sub.shape)
    bx = max(x0,0) + jmax[1]; by = max(y0,0) + jmax[0]
    fig, ax = plt.subplots(figsize=(3.2,3.2))
    ax.imshow(np.arcsinh(sub/(np.nanpercentile(sub,99) if np.isfinite(sub).any() else 1)*5), cmap="gray", origin="lower")
    ax.plot([tx-max(x0,0)], [ty-max(y0,0)], "r+", ms=14, mew=2)
    ax.plot([bx-max(x0,0)], [by-max(y0,0)], "wo", ms=11, mfc="none", mew=2)
    ax.plot([cx-max(x0,0)], [cy-max(y0,0)], "c+", ms=10, mew=1.5)
    ax.set_title(f"{stem}\nred+=predicted, whiteO=brightest px, cyan+=r8 centroid", fontsize=7)
    ax.axis("off")
    out = f"work/muse_comets/cutouts/{r.label}.png"
    fig.savefig(out, dpi=110, bbox_inches="tight"); plt.close(fig)
    print(f"{stem}: predicted ({tx:.2f},{ty:.2f}) brightest ({bx},{by}) r8centroid ({cx:.2f},{cy:.2f}) -> {out}")
    del img
print("done")
