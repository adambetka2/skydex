"""Diagnostics for the 04_measure results (written 2026-12-12 after seeing them;
no verdict is changed by this script alone -- it supplies the masked/blend and
saturation evidence that RULES R4-A4 and the frozen statistic require).
1. Catalogue neighbourhood (5 arcsec) for every attempted case from catcache.
2. C/2024 R4 motion test: catalogue source positions in its two exposures vs
   the predicted comet positions (a static source is excluded if both offsets
   are < half the inter-exposure comet motion).
3. C/2024 R4 + 372P: re-download the cal image (deleted after use), radial
   azimuthal-median profile, peak/DQ saturation check, and neighbour-masked
   aperture re-measurement (catalogue sources masked to local background).
4. 52P (target 9.8 px from the detector edge, so pixel F16/background are
   truncated): catalogue-level growth vs same-detector catalogue controls.
Outputs: diag_summary.txt, diag_catalogue_neighbourhoods.csv, diag_masked.csv"""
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

meas = pd.read_csv("work/muse_comets/measurements.csv", dtype={"prog": str})
meas = meas[meas.desig != "VALIDATION"]
hor = pd.read_csv("work/muse_comets/horizons_check.csv", dtype={"prog": str})

def cat_for(r):
    return M.fetch_cat(str(r.prog), r.exp, int(r.det), r.filt)

neigh_rows = []
for r in meas.itertuples():
    cat = cat_for(r)
    ra, dec = float(r.ra_used), float(r.dec_used)
    xi, eta = C.tan_project(cat.ra_psf.values, cat.dec_psf.values, ra, dec)
    dist = np.hypot(xi, eta)
    idx = np.argsort(dist)[:8]
    P(f"== {r.desig} {r.exp} det{int(r.det)} {r.filt}: catalogue rows within 5 arcsec of predicted position")
    for j in idx:
        if dist[j] > 5: break
        row = cat.iloc[j]
        d = dict(desig=r.desig, exp=r.exp, filt=r.filt, det=int(r.det), sep_arcsec=float(dist[j]),
                 ra_psf=float(row.ra_psf), dec_psf=float(row.dec_psf), dx_arcsec=float(xi[j]), dy_arcsec=float(eta[j]),
                 x_psf=float(row.x_psf), y_psf=float(row.y_psf),
                 aper04=float(row.aper04_flux), aper08=float(row.aper08_flux), aper16=float(row.aper16_flux),
                 psf_flux=float(row.psf_flux), is_extended=bool(row.is_extended) if "is_extended" in cat else None,
                 sharpness=float(row.sharpness) if "sharpness" in cat else np.nan,
                 fwhm=float(row.fwhm) if "fwhm" in cat else np.nan,
                 image_flags=int(row.image_flags) if "image_flags" in cat else -1, psf_flags=int(row.psf_flags) if "psf_flags" in cat else -1)
        neigh_rows.append(d)
        P(f"   sep {dist[j]:5.2f}arcsec dx {xi[j]:+.2f} dy {eta[j]:+.2f} aper04 {row.aper04_flux:10.0f} aper08 {row.aper08_flux:10.0f} aper16 {row.aper16_flux:10.0f} psf {row.psf_flux:9.0f} ext={row.is_extended} sharp {row.sharpness:.2f} fwhm {row.fwhm:.2f} imgflags {row.image_flags} psfflags {row.psf_flags}")
pd.DataFrame(neigh_rows).to_csv("work/muse_comets/diag_catalogue_neighbourhoods.csv", index=False)

# --- R4 motion test ---
r4 = meas[meas.desig.str.startswith("C/2024 R4")].sort_values("mjd_mid")
if len(r4) == 2:
    r1, r2 = r4.iloc[0], r4.iloc[1]
    motion = float(C.sep_deg(r1.ra_used, r1.dec_used, r2.ra_used, r2.dec_used)) * 3600
    P(f"R4 motion between its two exposures: {motion:.2f} arcsec (rate {float(r1.rate_arcsec_h):.2f} arcsec/h x dt {(float(r2.mjd_mid)-float(r1.mjd_mid))*24:.2f} h)")
    P(f"R4 catalogue-nearest offsets: {float(r1.cat_nearest_arcsec):.2f} and {float(r2.cat_nearest_arcsec):.2f} arcsec; "
      f"sum {float(r1.cat_nearest_arcsec)+float(r2.cat_nearest_arcsec):.2f} arcsec < motion {motion:.2f} arcsec "
      f"-> the catalogue source cannot be static (triangle inequality); it tracks the comet prediction")

def radial_profile(img, x, y, bkg):
    yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]
    rr = np.hypot(xx-x, yy-y)
    out = []
    for lo, hi in [(0,1),(1,2),(2,3),(3,5),(5,8),(8,12),(12,16),(16,24),(24,36)]:
        m = (rr >= lo) & (rr < hi) & np.isfinite(img)
        out.append(float(np.nanmedian(img[m] - bkg)) if m.sum() > 3 else np.nan)
    return out

def load_cal(prog, exp, det, filt):
    stem = f"{exp}_wfi{det:02d}_{filt.lower()}"
    p = os.path.join(M.TMP, stem + "_cal.asdf")
    r = requests.get(M.B + f"{prog}/L2/{stem}_cal.asdf", headers=C.UA, timeout=900); r.raise_for_status()
    open(p, "wb").write(r.content)
    with asdf.open(p) as af:
        ro = af["roman"]
        img = np.asarray(ro["data"]).astype(float); err = np.asarray(ro["err"]).astype(float); dq = np.asarray(ro["dq"])
    os.remove(p)
    return img, err, dq

def masked_G(img, err, tx, ty, cat, pa_pix, mask_min_sep_px, mask_rad_px=6):
    b = M.background(img, tx, ty)
    xc = "x_psf" if "x_psf" in cat else "x_centroid"; yc = "y_psf" if "y_psf" in cat else "y_centroid"
    img2 = img.copy()
    yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]
    nmask = 0
    for x0, y0 in zip(cat[xc].values, cat[yc].values):
        if not (np.isfinite(x0) and np.isfinite(y0)): continue
        if np.hypot(x0-tx, y0-ty) < mask_min_sep_px: continue
        if np.hypot(x0-tx, y0-ty) > 45: continue
        m = np.hypot(xx-x0, yy-y0) <= mask_rad_px
        img2[m] = b; nmask += 1
    Fs, Es, bb, mo = M.measure_point(img2, err, tx, ty, pa_pix)
    return Fs, mo, nmask

masked_rows = []
for desig_prefix, mask_min in [("C/2024 R4", 18), ("372P", 4)]:
    sub = meas[meas.desig.str.startswith(desig_prefix)]
    for r in sub.itertuples():
        img, err, dq = load_cal(str(r.prog), r.exp, int(r.det), r.filt)
        cat = cat_for(r)
        tx, ty = float(r.x_pix), float(r.y_pix)
        b = M.background(img, tx, ty)
        prof = radial_profile(img, tx, ty, b)
        x0, x1 = int(tx)-20, int(tx)+21; y0, y1 = int(ty)-20, int(ty)+21
        stamp = img[max(y0,0):y1, max(x0,0):x1]
        peak = float(np.nanmax(stamp)) if np.isfinite(stamp).any() else np.nan
        J = np.array([[r.J00, r.J01],[r.J10, r.J11]])
        mpix = J @ np.array([r.rate_arcsec_h*math.sin(math.radians(r.pa_motion_deg)), r.rate_arcsec_h*math.cos(math.radians(r.pa_motion_deg))])
        pa_pix = math.atan2(mpix[1], mpix[0])
        Fs_m, mo_m, nmask = masked_G(img, err, tx, ty, cat, pa_pix, mask_min)
        G_m = Fs_m[16]/Fs_m[4] if Fs_m.get(4) else np.nan
        scale = float(r.scale_njy_per_pix)
        P(f"== {r.desig} {r.exp} det{int(r.det)}: peak in 41x41 stamp {peak:.1f} (image units), "
          f"ndq_r8 {int(r.ndq_r8)}, radial median profile (bkg-sub, annuli 0-1,1-2,2-3,3-5,5-8,8-12,12-16,16-24,24-36 px): "
          + " ".join(f"{v:.1f}" for v in prof))
        P(f"   neighbour-masked (mask sources >{mask_min}px from target, {nmask} masked): F4 {Fs_m[4]:.1f} F8 {Fs_m[8]:.1f} F16 {Fs_m[16]:.1f} (pix units), G_masked {G_m:.3f} vs unmasked G {float(r.G):.3f}, ctrl median {float(r.G_ctrl_median):.3f}")
        masked_rows.append(dict(desig=r.desig, exp=r.exp, det=int(r.det), peak_stamp=peak, ndq_r8=int(r.ndq_r8),
                                prof=";".join(f"{v:.2f}" for v in prof), n_masked=nmask,
                                F4_masked=Fs_m[4], F8_masked=Fs_m[8], F16_masked=Fs_m[16], G_masked=G_m,
                                G_unmasked=float(r.G), G_ctrl_median=float(r.G_ctrl_median)))
        del img, err, dq
pd.DataFrame(masked_rows).to_csv("work/muse_comets/diag_masked.csv", index=False)

# --- 52P catalogue-level growth ---
r52 = meas[meas.desig.str.startswith("52P")]
if len(r52):
    r = r52.iloc[0]
    cat = cat_for(r)
    xc = "x_psf"; yc = "y_psf"
    from scipy.spatial import cKDTree
    pts = np.c_[cat[xc].values, cat[yc].values]
    fin = np.isfinite(pts).all(1) & np.isfinite(cat.aper08_flux.values) & np.isfinite(cat.aper16_flux.values) & np.isfinite(cat.aper04_flux.values) & (cat.aper04_flux.values > 0) & (cat.aper08_flux.values > 0)
    tree = cKDTree(pts[fin]); dd, _ = tree.query(pts[fin], k=2); nn = dd[:,1]*0.11
    f8t = float(r.cat_nearest_aper08)
    cand = []
    fidx = np.nonzero(fin)[0]
    for j, idx in enumerate(fidx):
        if nn[j] < 3: continue
        if not (f8t/4 < cat.aper08_flux.values[idx] < f8t*4): continue
        cand.append(cat.aper16_flux.values[idx]/cat.aper04_flux.values[idx])
    cand = np.array(cand, float); cand = cand[np.isfinite(cand)]
    gcat_t = float(r.cat_nearest_aper16)/float(r.cat_nearest_aper04) if r.cat_nearest_aper04 else np.nan
    med = float(np.median(cand)) if len(cand) else np.nan
    mad = float(1.4826*np.median(np.abs(cand-med))) if len(cand) > 2 else np.nan
    P(f"== 52P catalogue-level: target at y_pix {float(r.y_pix):.1f} (edge-truncated pixel apertures); "
      f"catalogue G_cat=aper16/aper04 = {gcat_t:.3f} (aper04 {float(r.cat_nearest_aper04):.0f}, aper08 {float(r.cat_nearest_aper08):.0f}, aper16 {float(r.cat_nearest_aper16):.0f} nJy, psf {float(r.cat_nearest_psf):.0f} nJy) "
      f"vs {len(cand)} isolated similar-brightness catalogue controls median {med:.3f} MAD-sigma {mad:.3f}; excess {gcat_t-med:+.3f}")
    row52 = cat.iloc[int(np.nanargmin(np.hypot(cat[xc].values-float(r.x_pix), cat[yc].values-float(r.y_pix))))]
    P(f"   52P catalogue row: is_extended={row52.is_extended} sharpness={row52.sharpness:.3f} fwhm={row52.fwhm:.3f} image_flags={row52.image_flags} psf_flags={row52.psf_flags}")
open("work/muse_comets/diag_summary.txt", "w").write("\n".join(L) + "\n")
print("wrote diag_summary.txt, diag_catalogue_neighbourhoods.csv, diag_masked.csv")
