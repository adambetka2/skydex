"""52P edge-truncated pixel measurement (target 9.8 px from detector edge).
Clipped apertures: window clipped to the image, flux sum over available
pixels, background = median of available annulus (20-30 px) pixels.
Radii 2,4,8 px are fully on-detector; F16 is reported with its available-area
fraction and flagged truncated. Controls: same clipped code on the 04_measure
control stars is unnecessary -- their full-aperture F8/F4 from controls.csv
are the comparison (all control apertures are interior). Also prints the
52P catalogue row errors from catcache. Outputs clipped_52p.csv + summary."""
import os, sys, math
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, requests
import cometlib as C
from importlib import import_module
M = import_module("04_measure")
import asdf

L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)

def clipped_aperture(img, err, x, y, r, sub=3):
    x0 = max(int(np.floor(x-r-1)), 0); x1 = min(int(np.ceil(x+r+1)), img.shape[1]-1)
    y0 = max(int(np.floor(y-r-1)), 0); y1 = min(int(np.ceil(y+r+1)), img.shape[0]-1)
    yy, xx = np.mgrid[y0:y1+1, x0:x1+1]
    offs = (np.arange(sub)+0.5)/sub - 0.5
    w = np.zeros(yy.shape)
    for dy in offs:
        for dx in offs:
            w += ((xx+dx-x)**2 + (yy+dy-y)**2) <= r*r
    w /= sub*sub
    area_full = math.pi*r*r
    c = img[y0:y1+1, x0:x1+1].astype(float)
    f = float(np.nansum(w*np.where(np.isfinite(c), c, 0.0)))
    ee = err[y0:y1+1, x0:x1+1].astype(float) if err is not None else None
    sig = float(np.sqrt(np.nansum((w*np.where(np.isfinite(ee), ee, 0.0))**2))) if ee is not None else np.nan
    avail = float(w.sum()/area_full) if area_full else np.nan
    return f, avail, float(w.sum()), sig

def clipped_background(img, x, y, r1=20, r2=30):
    x0 = max(int(np.floor(x-r2-1)), 0); x1 = min(int(np.ceil(x+r2+2)), img.shape[1])
    y0 = max(int(np.floor(y-r2-1)), 0); y1 = min(int(np.ceil(y+r2+2)), img.shape[0])
    c = img[y0:y1, x0:x1].astype(float); yy, xx = np.mgrid[y0:y1, x0:x1]
    rr = np.hypot(xx-x, yy-y); v = c[(rr >= r1) & (rr <= r2)]
    return float(np.nanmedian(v)) if np.isfinite(v).sum() > 50 else np.nan

meas = pd.read_csv("work/muse_comets/measurements.csv", dtype={"prog": str})
r = meas[meas.desig.str.startswith("52P")].iloc[0]
ctrl = pd.read_csv("work/muse_comets/controls.csv")
ctrl52 = ctrl[ctrl.label == r.label]
g84 = (ctrl52.F8/ctrl52.F4).values.astype(float); g84 = g84[np.isfinite(g84) & (ctrl52.F4.values > 0)]
P(f"52P controls (n={len(g84)}): pixel F8/F4 median {np.median(g84):.3f} MAD-sigma {1.4826*np.median(np.abs(g84-np.median(g84))):.3f} p95 {np.percentile(g84,95):.3f}")
stem = f"{r.exp}_wfi{int(r.det):02d}_{r.filt.lower()}"
p = os.path.join(M.TMP, stem + "_cal.asdf")
resp = requests.get(M.B + f"{r.prog}/L2/{stem}_cal.asdf", headers=C.UA, timeout=900); resp.raise_for_status()
open(p, "wb").write(resp.content)
with asdf.open(p) as af:
    ro = af["roman"]; img = np.asarray(ro["data"]).astype(float); err = np.asarray(ro["err"]).astype(float)
os.remove(p)
tx, ty = float(r.x_pix), float(r.y_pix)
b = clipped_background(img, tx, ty)
P(f"52P target pixel ({tx:.1f},{ty:.1f}), clipped background {b:.3f} (image units)")
row = dict(desig=r.desig, exp=r.exp, det=int(r.det), x_pix=tx, y_pix=ty, bkg=b)
for rad in (2,4,8,16,24):
    f, avail, aw, sig = clipped_aperture(img, err, tx, ty, rad)
    row[f"F{rad}_clip"] = f - b*aw; row[f"avail{rad}"] = avail; row[f"E{rad}_clip"] = sig
    P(f" r={rad}px: F_clip-bkg {f-b*aw:.2f} +- {sig:.2f} pix-units available-area fraction {avail:.3f}")
scale = float(r.scale_njy_per_pix)
for rad in (2,4,8,16,24):
    row[f"F{rad}_nJy_clip"] = row[f"F{rad}_clip"]*scale; row[f"E{rad}_nJy_clip"] = row[f"E{rad}_clip"]*scale
row["F8_SN_clip"] = row["F8_nJy_clip"]/row["E8_nJy_clip"] if row["E8_nJy_clip"] > 0 else np.nan
P(f"clipped F8 S/N = {row['F8_SN_clip']:.2f}; F2/F4/F8 nJy: {row['F2_nJy_clip']:.0f}/{row['F4_nJy_clip']:.0f}/{row['F8_nJy_clip']:.0f}")
g84t = row["F8_clip"]/row["F4_clip"] if row["F4_clip"] else np.nan
med = float(np.median(g84)); mad = float(1.4826*np.median(np.abs(g84-med)))
P(f"pixel F8/F4 (clipped, both full apertures) = {g84t:.3f} vs controls median {med:.3f} MAD {mad:.3f}: excess {g84t-med:+.3f}")
row.update(dict(F8_F4=g84t, F8_F4_ctrl_median=med, F8_F4_ctrl_mad=mad, F8_F4_excess=g84t-med))
pd.DataFrame([row]).to_csv("work/muse_comets/clipped_52p.csv", index=False)
cat = M.fetch_cat(str(r.prog), r.exp, int(r.det), r.filt)
j = int(np.nanargmin(np.hypot(cat.x_psf.values-tx, cat.y_psf.values-ty)))
crow = cat.iloc[j]
P(f"catalogue row at target: aper04 {crow.aper04_flux:.0f}+-{crow.aper04_flux_err:.0f} aper08 {crow.aper08_flux:.0f}+-{crow.aper08_flux_err:.0f} aper16 {crow.aper16_flux:.0f}+-{crow.aper16_flux_err:.0f} psf {crow.psf_flux:.0f}+-{crow.psf_flux_err:.0f} nJy")
row.update(dict(cat_aper04=float(crow.aper04_flux), cat_aper04_err=float(crow.aper04_flux_err),
                cat_aper08=float(crow.aper08_flux), cat_aper08_err=float(crow.aper08_flux_err),
                cat_aper16=float(crow.aper16_flux), cat_aper16_err=float(crow.aper16_flux_err),
                cat_psf=float(crow.psf_flux), cat_psf_err=float(crow.psf_flux_err),
                cat_psf_sn=float(crow.psf_flux/crow.psf_flux_err) if crow.psf_flux_err else np.nan))
pd.DataFrame([row]).to_csv("work/muse_comets/clipped_52p.csv", index=False)
open("work/muse_comets/clipped_52p_summary.txt", "w").write("\n".join(L) + "\n")
print("wrote clipped_52p.csv")
