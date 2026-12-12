"""Pixel measurement of attempted comet intersections (RULES R3-R6).
For each (comet, exposure, detector) passing R3 (or, if none, a labelled
pipeline-validation sample exposure): download the L4 catalogue and the L2
cal image for that detector-exposure only, delete the cal image after use,
measure aperture growth F2..F24 and second moments at the predicted position
(Horizons position when available, else MPC), identical measurements for
same-exposure isolated-star controls and 4 displaced positions, catalogue
growth/blend check, pixel->nJy scale from control aper04 fluxes.
Outputs: measurements.csv, controls.csv, displaced.csv, cutouts/*.png,
measure_summary.txt. Latent test is script 05 (separate)."""
import os, sys, io, math
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, requests
import cometlib as C
from scipy.spatial import cKDTree

B = "https://stpubdata.s3.amazonaws.com/roman/public/"
TMP = "work/muse_comets/tmp_img"; CATC = "work/muse_comets/catcache"
os.makedirs(TMP, exist_ok=True); os.makedirs(CATC, exist_ok=True); os.makedirs("work/muse_comets/cutouts", exist_ok=True)
L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)

RADII = [2, 4, 8, 16, 24]
def aperture(img, err, x, y, r, sub=3):
    x0, x1 = int(np.floor(x-r-1)), int(np.ceil(x+r+1)); y0, y1 = int(np.floor(y-r-1)), int(np.ceil(y+r+1))
    if x0 < 0 or y0 < 0 or x1 >= img.shape[1] or y1 >= img.shape[0]:
        return np.nan, np.nan, 0.0
    yy, xx = np.mgrid[y0:y1+1, x0:x1+1]
    offs = (np.arange(sub)+0.5)/sub - 0.5
    w = np.zeros(yy.shape)
    for dy in offs:
        for dx in offs:
            w += ((xx+dx-x)**2 + (yy+dy-y)**2) <= r*r
    w /= sub*sub
    c = img[y0:y1+1, x0:x1+1].astype(float)
    f = float(np.nansum(w*np.where(np.isfinite(c), c, 0.0)))
    e = float(np.sqrt(np.nansum((w*np.where(np.isfinite(err[y0:y1+1, x0:x1+1]), err[y0:y1+1, x0:x1+1], 0.0))**2))) if err is not None else np.nan
    return f, e, float(w.sum())

def background(img, x, y, r1=20, r2=30):
    x0, x1 = int(np.floor(x-r2-1)), int(np.ceil(x+r2+2)); y0, y1 = int(np.floor(y-r2-1)), int(np.ceil(y+r2+2))
    if x0 < 0 or y0 < 0 or x1 > img.shape[1] or y1 > img.shape[0]:
        return np.nan
    c = img[y0:y1, x0:x1].astype(float); yy, xx = np.mgrid[y0:y1, x0:x1]
    rr = np.hypot(xx-x, yy-y); v = c[(rr >= r1) & (rr <= r2)]
    return float(np.nanmedian(v)) if np.isfinite(v).sum() > 50 else np.nan

def moments(img, x, y, bkg, pa_pix_rad, r=8):
    """second moments within r px of centre (x,y); widths along/perp to unit vector at pa_pix_rad (rad in pixel xy, from +x toward +y=down-image rows?)."""
    x0, x1 = int(np.floor(x-r-1)), int(np.ceil(x+r+1)); y0, y1 = int(np.floor(y-r-1)), int(np.ceil(y+r+1))
    if x0 < 0 or y0 < 0 or x1 >= img.shape[1] or y1 >= img.shape[0]:
        return dict(sig_along=np.nan, sig_perp=np.nan, ell=np.nan, pa_pix_deg=np.nan, cen_dx=np.nan, cen_dy=np.nan)
    yy, xx = np.mgrid[y0:y1+1, x0:x1+1]
    c = img[y0:y1+1, x0:x1+1].astype(float) - bkg
    m = np.hypot(xx-x, yy-y) <= r
    w = np.where(m & np.isfinite(c), np.maximum(c, 0.0), 0.0)
    sw = w.sum()
    if sw <= 0:
        return dict(sig_along=np.nan, sig_perp=np.nan, ell=np.nan, pa_pix_deg=np.nan, cen_dx=np.nan, cen_dy=np.nan)
    dx = xx - x; dy = yy - y
    cx = (w*dx).sum()/sw; cy = (w*dy).sum()/sw
    ux, uy = math.cos(pa_pix_rad), math.sin(pa_pix_rad)
    along = dx*ux + dy*uy; perp = -dx*uy + dy*ux
    sa = math.sqrt(max((w*(along-(w*along).sum()/sw)**2).sum()/sw, 0))
    sp = math.sqrt(max((w*(perp-(w*perp).sum()/sw)**2).sum()/sw, 0))
    cxx = (w*(dx-cx)**2).sum()/sw; cyy = (w*(dy-cy)**2).sum()/sw; cxy = (w*(dx-cx)*(dy-cy)).sum()/sw
    tr = cxx + cyy; disc = math.sqrt(max((cxx-cyy)**2/4 + cxy**2, 0))
    l1, l2 = tr/2 + disc, max(tr/2 - disc, 0)
    ell = 1 - math.sqrt(l2/l1) if l1 > 0 else np.nan
    pa = 0.5 * math.degrees(math.atan2(2*cxy, cxx-cyy))  # deg from +x axis in pixel coords (major axis, modulo 180 handled by caller)
    return dict(sig_along=sa, sig_perp=sp, ell=ell, pa_pix_deg=pa, cen_dx=cx, cen_dy=cy, maj_sigma=math.sqrt(l1), min_sigma=math.sqrt(l2))

def measure_point(img, err, x, y, pa_pix_rad):
    b = background(img, x, y)
    Fs, Es, areas = {}, {}, {}
    for r in RADII:
        f, e, a = aperture(img, err, x, y, r)
        Fs[r] = f - b*a if np.isfinite(f) and np.isfinite(b) else np.nan
        Es[r] = e
    mo = moments(img, x, y, b, pa_pix_rad)
    return Fs, Es, b, mo

def fetch_cat(prog, exp, det, filt):
    fpath = f"{CATC}/{exp}_wfi{det:02d}_{filt}_cat.parquet"
    if not os.path.exists(fpath):
        url = B + f"{prog}/L4/{exp}_wfi{det:02d}_{filt}_cat.parquet"
        r = requests.get(url, headers=C.UA, timeout=300); r.raise_for_status()
        open(fpath, "wb").write(r.content)
    return pd.read_parquet(fpath)

def process_case(prog, exp, det, filt, ra, dec, meta, label):
    """Returns dict(target=[row], controls=[rows], displaced=[rows])"""
    import asdf
    cat = fetch_cat(prog, exp, det, filt)
    xc = "x_psf" if "x_psf" in cat else "x_centroid"; yc = "y_psf" if "y_psf" in cat else "y_centroid"
    rac = "ra_psf" if "ra_psf" in cat else "ra"; decc = "dec_psf" if "dec_psf" in cat else "dec"
    # affine tangent(arcsec at target) -> pixel using stars within 60 arcsec
    xi, eta = C.tan_project(cat[rac].values, cat[decc].values, ra, dec)
    near = np.hypot(xi, eta) < 60
    ok = near & np.isfinite(cat[xc].values) & np.isfinite(cat[yc].values)
    if ok.sum() < 10:
        ok = (np.hypot(xi, eta) < 180) & np.isfinite(cat[xc].values) & np.isfinite(cat[yc].values)
    A_mat = np.c_[np.ones(ok.sum()), xi[ok], eta[ok]]
    cx_, *_ = np.linalg.lstsq(A_mat, cat[xc].values[ok], rcond=None)
    cy_, *_ = np.linalg.lstsq(A_mat, cat[yc].values[ok], rcond=None)
    resid = np.hypot(A_mat @ cx_ - cat[xc].values[ok], A_mat @ cy_ - cat[yc].values[ok])
    aff_rms_px = float(np.sqrt(np.mean(resid**2))) if len(resid) else np.nan
    J = np.array([[cx_[1], cx_[2]], [cy_[1], cy_[2]]])   # pixel per arcsec (xi,eta)
    def sky_to_pix(ra_, dec_):
        xi_, eta_ = C.tan_project(np.atleast_1d(ra_), np.atleast_1d(dec_), ra, dec)
        return np.array([cx_[0] + cx_[1]*xi_[0] + cx_[2]*eta_[0], cy_[0] + cy_[1]*xi_[0] + cy_[2]*eta_[0]])
    tx, ty = sky_to_pix(ra, dec)
    # motion PA pixel direction: sky rate vector (E,N arcsec/h) -> (xi,eta)=(E,N) -> pixel
    rateE, rateN = meta.get("rateE", 0.0), meta.get("rateN", 0.0)
    if rateE is None: rateE = 0.0
    if rateN is None: rateN = 0.0
    mpix = J @ np.array([rateE, rateN])
    pa_pix = math.atan2(mpix[1], mpix[0]) if np.hypot(*mpix) > 0 else 0.0
    # download cal image, measure, delete
    stem = f"{exp}_wfi{det:02d}_{filt.lower()}"
    p = os.path.join(TMP, stem + "_cal.asdf")
    P(f"  [{label}] {stem}: downloading L2 cal ({B}{prog}/L2/{stem}_cal.asdf)")
    r = requests.get(B + f"{prog}/L2/{stem}_cal.asdf", headers=C.UA, timeout=900); r.raise_for_status()
    open(p, "wb").write(r.content)
    with asdf.open(p) as af:
        ro = af["roman"]
        img = np.asarray(ro["data"]).astype(float)
        err = np.asarray(ro["err"]).astype(float) if "err" in ro else None
        dq = np.asarray(ro["dq"]) if "dq" in ro else None
    os.remove(p)
    # controls: isolated, similar brightness
    m_pred = meta.get("m_pred", np.nan)
    f8_pred_njy = 10**((31.4 - m_pred)/2.5) if np.isfinite(m_pred) else np.nan
    fluxcol = "aper08_flux" if "aper08_flux" in cat else "psf_flux"
    pts = np.c_[cat[xc].values, cat[yc].values]
    fin = np.isfinite(pts).all(1) & np.isfinite(cat[fluxcol].values) & (cat[fluxcol].values > 0)
    tree = cKDTree(pts[fin])
    dd, _ = tree.query(pts[fin], k=2)
    nn_arcsec = dd[:, 1] * 0.11
    fin_idx = np.nonzero(fin)[0]
    cand = []
    for j, idx in enumerate(fin_idx):
        if nn_arcsec[j] < 3.0: continue
        f8 = cat[fluxcol].values[idx]
        if np.isfinite(f8_pred_njy) and not (f8_pred_njy/4.0 < f8 < f8_pred_njy*4.0): continue
        if not (60 < pts[idx,0] < 4020 and 60 < pts[idx,1] < 4020): continue
        cand.append(idx)
    if len(cand) < 10 and np.isfinite(f8_pred_njy):
        # fallback: brightest 30 isolated
        cand = [idx for j, idx in enumerate(fin_idx) if nn_arcsec[j] >= 3.0 and 60 < pts[idx,0] < 4020 and 60 < pts[idx,1] < 4020]
        cand = sorted(cand, key=lambda i: -cat[fluxcol].values[i])[:30]
    cand = cand[:40]
    controls = []
    scale_ratios = []
    for idx in cand:
        x, y = pts[idx]
        Fs, Es, b, mo = measure_point(img, err, x, y, pa_pix)
        if Fs.get(4, np.nan) and Fs[4] > 0 and "aper04_flux" in cat and cat["aper04_flux"].values[idx] > 0:
            scale_ratios.append(cat["aper04_flux"].values[idx] / Fs[4])
        controls.append(dict(kind="control", label=label, exp=exp, filt=filt, det=det, x=float(x), y=float(y),
                             **{f"F{r}": Fs[r] for r in RADII}, **{f"E{r}": Es[r] for r in RADII},
                             G=(Fs[16]/Fs[4] if Fs.get(4) else np.nan), sig_perp=mo["sig_perp"], sig_along=mo["sig_along"],
                             ell=mo["ell"], pa_pix_deg=mo["pa_pix_deg"],
                             cat_aper04=float(cat["aper04_flux"].values[idx]) if "aper04_flux" in cat else np.nan,
                             cat_aper08=float(cat[fluxcol].values[idx]), cat_aper16=float(cat["aper16_flux"].values[idx]) if "aper16_flux" in cat else np.nan))
    scale = float(np.median(scale_ratios)) if scale_ratios else np.nan   # pixel units -> nJy
    # target
    Fs, Es, b, mo = measure_point(img, err, tx, ty, pa_pix)
    # centroid offset in arcsec: pixel offset -> sky via J inverse
    try:
        dsky = np.linalg.solve(J, np.array([mo["cen_dx"], mo["cen_dy"]]))
        cen_off_arcsec = float(np.hypot(*dsky)); cen_off = dsky
    except Exception:
        cen_off_arcsec = np.nan; cen_off = np.array([np.nan, np.nan])
    # displaced controls +-30 arcsec in xi/eta
    disp = []
    for name, (dxi, deta) in dict(N=(0,30), S=(0,-30), E=(30,0), W=(-30,0)).items():
        dpix = J @ np.array([dxi, deta]); x2, y2 = tx + dpix[0], ty + dpix[1]
        if not (60 < x2 < 4020 and 60 < y2 < 4020): continue
        Fd, Ed, bd, mod = measure_point(img, err, x2, y2, pa_pix)
        disp.append(dict(kind="displaced_"+name, label=label, exp=exp, filt=filt, det=det, x=float(x2), y=float(y2),
                         **{f"F{r}": Fd[r] for r in RADII}, **{f"E{r}": Ed[r] for r in RADII},
                         G=(Fd[16]/Fd[4] if Fd.get(4) else np.nan), sig_perp=mod["sig_perp"], sig_along=mod["sig_along"], ell=mod["ell"]))
    # catalogue nearest row (blend/Gcat)
    scat = np.hypot(cat[xc].values - tx, cat[yc].values - ty) * 0.11
    jmin = int(np.nanargmin(scat)) if np.isfinite(scat).any() else -1
    cat_row = cat.iloc[jmin] if jmin >= 0 else None
    # cutout png
    try:
        import matplotlib
        matplotlib.use("Agg"); import matplotlib.pyplot as plt
        h = 45; x0, x1 = int(tx)-h, int(tx)+h+1; y0, y1 = int(ty)-h, int(ty)+h+1
        sub = img[max(y0,0):y1, max(x0,0):x1]
        fig, ax = plt.subplots(figsize=(3.2,3.2))
        ax.imshow(np.arcsinh(sub/ (np.nanpercentile(sub,99) if np.isfinite(sub).any() else 1) * 5), cmap="gray", origin="lower")
        ax.plot([tx-x0], [ty-y0], "r+", ms=12, mew=2)
        ax.set_title(label[:60], fontsize=7); ax.axis("off")
        fig.savefig(f"work/muse_comets/cutouts/{label}.png", dpi=110, bbox_inches="tight"); plt.close(fig)
    except Exception as e:
        P(f"  cutout failed for {label}: {e!r}")
    ndq = np.nan
    if dq is not None:
        x0, x1 = int(tx)-8, int(tx)+9; y0, y1 = int(ty)-8, int(ty)+9
        ndq = int((dq[max(y0,0):y1, max(x0,0):x1] != 0).sum())
    # major-axis PA on the sky: pixel unit vector at pa_pix_deg -> sky (xi,eta) via inv(J)
    try:
        _u = np.array([math.cos(math.radians(mo["pa_pix_deg"])), math.sin(math.radians(mo["pa_pix_deg"]))])
        _skyv = np.linalg.solve(J, _u)
        pa_major_sky = float(math.degrees(math.atan2(_skyv[0], _skyv[1])) % 180)
    except Exception:
        pa_major_sky = np.nan
    trow = dict(kind="target", label=label, prog=str(prog), exp=exp, filt=filt, det=det, x_pix=float(tx), y_pix=float(ty),
                J00=float(J[0,0]), J01=float(J[0,1]), J10=float(J[1,0]), J11=float(J[1,1]), pa_major_sky_deg=pa_major_sky,
                aff_rms_px=aff_rms_px, scale_njy_per_pix=scale, n_controls=len(controls), ndq_r8=ndq,
                cen_off_arcsec=cen_off_arcsec, cen_dx_arcsec=float(cen_off[0]), cen_dy_arcsec=float(cen_off[1]),
                cat_nearest_arcsec=float(scat[jmin]) if jmin >= 0 else np.nan,
                cat_nearest_aper04=float(cat_row["aper04_flux"]) if cat_row is not None and "aper04_flux" in cat else np.nan,
                cat_nearest_aper08=float(cat_row["aper08_flux"]) if cat_row is not None and "aper08_flux" in cat else np.nan,
                cat_nearest_aper16=float(cat_row["aper16_flux"]) if cat_row is not None and "aper16_flux" in cat else np.nan,
                cat_nearest_psf=float(cat_row["psf_flux"]) if cat_row is not None and "psf_flux" in cat else np.nan,
                **{f"F{r}": Fs[r] for r in RADII}, **{f"E{r}": Es[r] for r in RADII},
                G=(Fs[16]/Fs[4] if Fs.get(4) else np.nan), sig_perp=mo["sig_perp"], sig_along=mo["sig_along"],
                ell=mo["ell"], pa_pix_deg=mo["pa_pix_deg"], pa_major_sigma_trail_note="see summary")
    del img, err, dq
    return trow, controls, disp

def aggregate_stats(trows, crows):
    """per (desig-level label prefix before '@') aggregate G_excess etc. -- done in summary script; here just per-row stats vs own controls."""
    out = []
    ctrl_by = {}
    for c in crows:
        ctrl_by.setdefault(c["label"], []).append(c)
    for t in trows:
        cs = ctrl_by.get(t["label"], [])
        Gs = np.array([c["G"] for c in cs], float); Gs = Gs[np.isfinite(Gs)]
        med = float(np.median(Gs)) if len(Gs) else np.nan
        mad = float(1.4826*np.median(np.abs(Gs-med))) if len(Gs) > 2 else np.nan
        sp = np.array([c["sig_perp"] for c in cs], float); sp = sp[np.isfinite(sp)]
        med_sp = float(np.median(sp)) if len(sp) else np.nan
        mad_sp = float(1.4826*np.median(np.abs(sp-med_sp))) if len(sp) > 2 else np.nan
        # formal G error
        def rel(F, E): return abs(E/F) if (F and np.isfinite(F) and np.isfinite(E) and F != 0) else np.nan
        fg = abs(t["G"]) * math.hypot(rel(t["F16"], t["E16"]), rel(t["F4"], t["E4"])) if np.isfinite(t["G"]) else np.nan
        sig_g = math.hypot(mad if np.isfinite(mad) else 0, fg if np.isfinite(fg) else 0) if len(Gs) else np.nan
        gex = t["G"] - med if np.isfinite(t["G"]) and np.isfinite(med) else np.nan
        z = gex / sig_g if (np.isfinite(gex) and sig_g and sig_g > 0) else np.nan
        sp_ex = t["sig_perp"] - med_sp if np.isfinite(t["sig_perp"]) and np.isfinite(med_sp) else np.nan
        t2 = dict(t)
        t2.update(dict(G_ctrl_median=med, G_ctrl_mad=mad, G_excess=gex, G_excess_formal=fg, G_excess_sigma=sig_g, G_excess_z=z,
                       sigperp_ctrl_median=med_sp, sigperp_ctrl_mad=mad_sp, sigperp_excess=sp_ex))
        # nJy fluxes
        sc = t.get("scale_njy_per_pix", np.nan)
        for r in RADII:
            t2[f"F{r}_nJy"] = t[f"F{r}"] * sc if np.isfinite(sc) else np.nan
            t2[f"E{r}_nJy"] = t[f"E{r}"] * sc if np.isfinite(sc) else np.nan
        t2["F8_SN"] = t2["F8_nJy"] / t2["E8_nJy"] if (np.isfinite(t2.get("F8_nJy", np.nan)) and t2.get("E8_nJy", 0) > 0) else np.nan
        t2["F8_AB"] = float(C.abmag(t2["F8_nJy"])) if np.isfinite(t2["F8_nJy"]) and t2["F8_nJy"] > 0 else np.nan
        t2["F8_lim3_AB"] = float(C.abmag(3*t2["E8_nJy"])) if np.isfinite(t2.get("E8_nJy", np.nan)) and t2["E8_nJy"] > 0 else np.nan
        out.append(t2)
    return out

def main():
    inter_p = "work/muse_comets/exact_intersections.csv"
    inter = pd.read_csv(inter_p, dtype={"prog": str}) if os.path.exists(inter_p) else pd.DataFrame()
    hor = pd.read_csv("work/muse_comets/horizons_check.csv", dtype={"prog": str}) if os.path.exists("work/muse_comets/horizons_check.csv") else pd.DataFrame()
    cases = []
    if len(inter):
        for r in inter.itertuples():
            dets = [int(x) for x in str(r.det_inside).split(";") if x and x != "nan"]
            if not dets: dets = [int(r.best_det)]
            m_pred = float(r.m_pred) if pd.notna(r.m_pred) else np.inf
            attempt = (r.m_pred <= 26.5) and (r.elong_deg >= 35) and (r.r_au <= 6.0) if pd.notna(r.m_pred) else (r.elong_deg >= 35 and r.r_au <= 6.0)
            P(f"{r.desig} {r.exp} det{dets}: m_pred={r.m_pred:.2f} elong={r.elong_deg:.1f} r={r.r_au:.2f} -> {'ATTEMPT' if attempt else 'below R3 (catalogue only, no L2)'}")
            if not attempt:
                continue
            for det in dets:
                # Horizons position preferred
                ra_, dec_ = float(r.ra), float(r.dec)
                if len(hor):
                    h = hor[(hor.desig == r.desig) & (hor.exp == r.exp)]
                    if len(h) and np.isfinite(h.ra_horizons.iloc[0]) and np.isfinite(h.dec_horizons.iloc[0]):
                        ra_, dec_ = float(h.ra_horizons.iloc[0]), float(h.dec_horizons.iloc[0])
                pa = float(r.pa_motion_deg) if pd.notna(r.pa_motion_deg) else 0.0
                rate = float(r.rate_arcsec_h)
                meta = dict(m_pred=m_pred, rateE=rate*math.sin(math.radians(pa)), rateN=rate*math.cos(math.radians(pa)))
                label = f"{r.desig.replace('/','_').replace(' ','_')}@{r.exp}_wfi{det:02d}_{r.filt}"
                cases.append(dict(prog=str(r.prog), exp=r.exp, det=det, filt=str(r.filt), ra=ra_, dec=dec_, meta=meta, label=label,
                                  desig=r.desig, m_pred=m_pred, elong=float(r.elong_deg), r_au=float(r.r_au), delta=float(r.delta_au),
                                  rate=float(r.rate_arcsec_h), pa_motion=pa, pa_antisolar=float(r.pa_antisolar_deg) if pd.notna(r.pa_antisolar_deg) else np.nan,
                                  mjd_mid=float(r.mjd_mid)))
    trows, crows_all, drows_all = [], [], []
    if cases:
        P(f"attempted intersections (detector-exposures): {len(cases)}")
        for cs in cases:
            t, cs_, ds = process_case(cs["prog"], cs["exp"], cs["det"], cs["filt"], cs["ra"], cs["dec"], cs["meta"], cs["label"])
            t.update(dict(desig=cs["desig"], m_pred=cs["m_pred"], elong_deg=cs["elong"], r_au=cs["r_au"], delta_au=cs["delta"],
                          rate_arcsec_h=cs["rate"], pa_motion_deg=cs["pa_motion"], pa_antisolar_deg=cs["pa_antisolar"], mjd_mid=cs["mjd_mid"],
                          ra_used=cs["ra"], dec_used=cs["dec"]))
            trows.append(t); crows_all += cs_; drows_all += ds
    else:
        P("NO attempted comet intersections. Running labelled pipeline validation on a sample exposure "
          "(a real field exposure; catalogue stars measured as if targets) to prove the statistic code.")
        # sample: first imaging wcs_first file
        import glob
        cand = sorted(glob.glob("data/index/wcs_first/*_wcs.asdf"))
        done_val = False
        import re as _re
        for wf in cand:
            stem = os.path.basename(wf).replace("_wcs.asdf", "")   # rXXXX..._0001_wfi01_f213
            mm = _re.match(r"(r\d{19}_\d{4})_wfi(\d\d)_([a-z0-9]+)$", stem)
            if not mm: continue
            exp = mm.group(1); det = int(mm.group(2)); filt = mm.group(3)
            if filt.lower().startswith(("dark", "grism", "prism")): continue
            prog = exp[1:5]
            # need a catalogue star as pseudo-target: fetch cat, pick a bright isolated star
            try:
                cat = fetch_cat(prog, exp, det, filt)
            except Exception as e:
                P(f" validation cat failed {stem}: {e!r}"); continue
            xc = "x_psf" if "x_psf" in cat else "x_centroid"; yc = "y_psf" if "y_psf" in cat else "y_centroid"
            rac = "ra_psf" if "ra_psf" in cat else "ra"; decc = "dec_psf" if "dec_psf" in cat else "dec"
            fc = cat["aper08_flux"].values if "aper08_flux" in cat else cat["psf_flux"].values
            order = np.argsort(-np.where(np.isfinite(fc), fc, -np.inf))
            j = int(order[min(14, len(order)-1)])   # 15th brightest: bright but not the saturated brightest
            ra_, dec_ = float(cat[rac].values[j]), float(cat[decc].values[j])
            m_fake = float(C.abmag(fc[j]))
            meta = dict(m_pred=m_fake, rateE=0.0, rateN=0.0)
            label = f"VALIDATION_star@{exp}_wfi{det:02d}_{filt}"
            P(f" validation target: catalogue star AB {m_fake:.2f} at {ra_:.5f},{dec_:.5f} in {stem}")
            t, cs_, ds = process_case(prog, exp, det, filt, ra_, dec_, meta, label)
            t.update(dict(desig="VALIDATION", m_pred=m_fake, elong_deg=np.nan, r_au=np.nan, delta_au=np.nan,
                          rate_arcsec_h=0.0, pa_motion_deg=0.0, pa_antisolar_deg=np.nan, mjd_mid=np.nan, ra_used=ra_, dec_used=dec_))
            trows.append(t); crows_all += cs_; drows_all += ds
            done_val = True
            break
        if not done_val:
            P("VALIDATION FAILED: no sample exposure could be processed (see above).")
    trows2 = aggregate_stats(trows, crows_all)
    pd.DataFrame(trows2).to_csv("work/muse_comets/measurements.csv", index=False)
    pd.DataFrame(crows_all).to_csv("work/muse_comets/controls.csv", index=False)
    pd.DataFrame(drows_all).to_csv("work/muse_comets/displaced.csv", index=False)
    for t in trows2:
        P(f"{t['label']}: F8_AB={t.get('F8_AB')} F8_SN={t.get('F8_SN')} G={t['G']:.3f} ctrl_med={t['G_ctrl_median']:.3f} "
          f"G_excess={t['G_excess']:.3f} +- {t['G_excess_sigma']:.3f} (z={t['G_excess_z']:.2f}) sigperp_excess_px={t.get('sigperp_excess')} "
          f"cen_off_arcsec={t['cen_off_arcsec']:.3f} nctrl={t['n_controls']} cat_nearest={t['cat_nearest_arcsec']:.2f}arcsec")
    if len(crows_all):
        Gs = np.array([c["G"] for c in crows_all], float); Gs = Gs[np.isfinite(Gs)]
        P(f"controls overall: n={len(Gs)} G median {np.median(Gs):.3f} MAD-sigma {1.4826*np.median(np.abs(Gs-np.median(Gs))):.3f} "
          f"p95 {np.percentile(Gs,95):.3f} max {Gs.max():.3f}")
    open("work/muse_comets/measure_summary.txt", "w").write("\n".join(L) + "\n")
    print("wrote measurements.csv / controls.csv / displaced.csv / measure_summary.txt")

if __name__ == "__main__":
    main()
