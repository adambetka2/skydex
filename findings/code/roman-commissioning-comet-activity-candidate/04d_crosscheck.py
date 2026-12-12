"""Cross-check of the R4 cutout cross placement (coordinator query 2026-12-12).
Re-downloads the two R4 cal images, recomputes: predicted pixel (stored
x_pix/y_pix from 04_measure, i.e. Horizons position through the catalogue
affine fit), the exact display coordinates used for the red cross in the PNG,
brightest finite pixel in the 91x91 stamp, flux-weighted centroids within
r=4 and r=8 px of the predicted pixel (04_measure used r=8 in moments();
RULES R4 text says r=4 -- both reported), catalogue row pixel position, and
all offsets in arcsec via the stored Jacobian. Cal images deleted after use."""
import os, sys, math
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, requests
import cometlib as C
from importlib import import_module
M = import_module("04_measure")
import asdf

meas = pd.read_csv("work/muse_comets/measurements.csv", dtype={"prog": str})
r4 = meas[meas.desig.str.startswith("C/2024 R4")].sort_values("mjd_mid")
for r in r4.itertuples():
    tx, ty = float(r.x_pix), float(r.y_pix)
    J = np.array([[r.J00, r.J01],[r.J10, r.J11]])
    def sky_off(dx_px, dy_px):
        d = np.linalg.solve(J, np.array([dx_px, dy_px]))
        return float(np.hypot(*d)), float(d[0]), float(d[1])
    stem = f"{r.exp}_wfi{int(r.det):02d}_{r.filt.lower()}"
    p = os.path.join(M.TMP, stem + "_cal.asdf")
    resp = requests.get(M.B + f"{r.prog}/L2/{stem}_cal.asdf", headers=C.UA, timeout=900); resp.raise_for_status()
    open(p, "wb").write(resp.content)
    with asdf.open(p) as af:
        ro = af["roman"]; img = np.asarray(ro["data"]).astype(float); dq = np.asarray(ro["dq"])
    os.remove(p)
    b = M.background(img, tx, ty)
    h = 45; x0 = int(tx)-h; y0 = int(ty)-h
    stamp = img[max(y0,0):int(ty)+h+1, max(x0,0):int(tx)+h+1]
    finite = np.isfinite(stamp)
    jmax = np.unravel_index(np.nanargmax(np.where(finite, stamp, -np.inf)), stamp.shape)
    bx = max(x0,0) + jmax[1]; by = max(y0,0) + jmax[0]
    print(f"== {r.desig} {r.exp} det{int(r.det)} {r.filt}")
    print(f" predicted pixel (x_pix,y_pix stored) = ({tx:.3f}, {ty:.3f})")
    print(f" cross display coords in 91x91 stamp data coords = ({tx-x0:.3f}, {ty-y0:.3f})  [x0=int(tx)-45={x0}, y0=int(ty)-45={y0}; imshow origin='lower', cross plotted at (tx-x0, ty-y0)]")
    print(f" centre pixel value img[int(ty),int(tx)] = {img[int(ty),int(tx)]}  dq={dq[int(ty),int(tx)]}  background(20-30px annulus median)={b:.3f}")
    print(f" brightest finite pixel in stamp at ({bx}, {by}) value {stamp[jmax]:.1f}; offset from predicted pixel dx={bx-tx:+.2f} dy={by-ty:+.2f} px -> {sky_off(bx-tx,by-ty)} (arcsec total, dE, dN)")
    for rad in (4, 8, 16, 24):
        yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]
        rr = np.hypot(xx-tx, yy-ty)
        m = (rr <= rad) & np.isfinite(img)
        w = np.where(m, np.maximum(img-b, 0.0), 0.0)
        # restrict to stamp neighbourhood for speed equivalence (window already local via rr)
        sw = w[m].sum()
        cx = float((w[m]*(xx[m]-tx)).sum()/sw) if sw > 0 else np.nan
        cy = float((w[m]*(yy[m]-ty)).sum()/sw) if sw > 0 else np.nan
        print(f" centroid r<{rad}px: dx={cx:+.3f} dy={cy:+.3f} px -> offset {sky_off(cx,cy)} (arcsec total, dE, dN); quoted cen_off_arcsec={float(r.cen_off_arcsec):.3f}")
    cat = M.fetch_cat(str(r.prog), r.exp, int(r.det), r.filt)
    j = int(np.nanargmin(np.hypot(cat.x_psf.values-tx, cat.y_psf.values-ty)))
    crow = cat.iloc[j]
    print(f" catalogue nearest row x_psf,y_psf = ({float(crow.x_psf):.3f}, {float(crow.y_psf):.3f}); offset from predicted pixel dx={float(crow.x_psf)-tx:+.3f} dy={float(crow.y_psf)-ty:+.3f} px -> {sky_off(float(crow.x_psf)-tx,float(crow.y_psf)-ty)}")
    print(f" catalogue row ra_psf,dec_psf = ({float(crow.ra_psf):.6f}, {float(crow.dec_psf):.6f}) vs used ra,dec = ({float(r.ra_used):.6f}, {float(r.dec_used):.6f})")
    # brightest pixel offset also in plain px-to-arcsec scale (0.11 arcsec/px nominal)
    print(f" nominal scale check: J determinant->{abs(np.linalg.det(J)):.4f} px2/arcsec2; 1 px ~ {1/math.sqrt(abs(np.linalg.det(J))):.4f} arcsec")
    del img, dq
print("done")
