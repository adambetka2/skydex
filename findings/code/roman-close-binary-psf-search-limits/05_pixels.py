import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Step 5: pixel verification of catalogue candidates (RULES.md). Downloads L2 per
# needed exposure-detector, extracts stamps, deletes the file after use.
import sys, urllib.request
import numpy as np, pandas as pd
import asdf
from scipy import ndimage
from scipy.optimize import least_squares

BASE = "https://stpubdata.s3.amazonaws.com/roman/public"
PIXSCALE = 0.110  # arcsec/pix, WFI (0.916 pix = 0.1 arcsec aperture radii in L4 metadata)
HALF = 15

def download(key, dest):
    req = urllib.request.Request(key, headers={"User-Agent": "muse-binaries-search/1.0"})
    with urllib.request.urlopen(req, timeout=300) as r, open(dest, "wb") as f:
        while True:
            b = r.read(1 << 22)
            if not b: break
            f.write(b)

def extract(prog, exp, filt, det):
    """Return dict with data,dq,err arrays for one L2 file (downloaded, read, deleted)."""
    fl = filt.lower()
    key = f"{BASE}/{prog}/L2/{exp}_wfi{det:02d}_{fl}_cal.asdf"
    dest = f"work/muse_binaries/l2tmp/{exp}_wfi{det:02d}_{fl}_cal.asdf"
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    download(key, dest)
    with asdf.open(dest) as af:
        ro = af["roman"]
        out = {k: np.asarray(ro[k]) for k in ("data", "dq", "err")}
    os.remove(dest)
    return out

def stamp(arr, x, y, half=HALF):
    xi, yi = int(round(x)), int(round(y))
    s = arr[yi - half:yi + half + 1, xi - half:xi + half + 1]
    return s, xi, yi

def align(s, x, y, xi, yi):
    """Shift stamp so the source centre sits at array centre (spline shift)."""
    return ndimage.shift(s.astype(float), shift=(yi - y, xi - x), order=3, mode="nearest")

def shift_fft(a, dy, dx):
    fy = np.fft.fftfreq(a.shape[0])[:, None]; fx = np.fft.fftfreq(a.shape[1])[None, :]
    ph = np.exp(-2j * np.pi * (fy * dy + fx * dx))
    return np.real(np.fft.ifft2(np.fft.fft2(a) * ph))

def moments(s):
    """Second moments on a centred, background-subtracted stamp. Returns ellipticity, PA_pix(deg)."""
    s = np.nan_to_num(np.asarray(s, float), nan=0.0, posinf=0.0, neginf=0.0)
    bkg = np.median(np.concatenate([s[0, :], s[-1, :], s[:, 0], s[:, -1]]))
    w = np.clip(s - bkg, 0, None)
    pk = w.max()
    if pk <= 0: return np.nan, np.nan, bkg
    w = np.where(w > 0.02 * pk, w, 0.0)
    yy, xx = np.mgrid[0:s.shape[0], 0:s.shape[1]]
    cx = s.shape[1] // 2; cy = s.shape[0] // 2
    tot = w.sum()
    mx = (w * (xx - cx)).sum() / tot; my = (w * (yy - cy)).sum() / tot
    cxx = (w * (xx - cx - mx) ** 2).sum() / tot; cyy = (w * (yy - cy - my) ** 2).sum() / tot
    cxy = (w * (xx - cx - mx) * (yy - cy - my)).sum() / tot
    tr = cxx + cyy
    disc = np.sqrt(max(((cxx - cyy) / 2) ** 2 + cxy ** 2, 0.0))
    l1, l2 = tr / 2 + disc, max(tr / 2 - disc, 1e-9)
    ell = 1.0 - np.sqrt(l2 / l1)
    pa = np.degrees(np.arctan2(2 * cxy, cxx - cyy)) / 2.0  # CCW from +x, mod 180 handled by caller
    # arctan2(2cxy, cxx-cyy)/2 gives major-axis angle when l1 corresponds; normalise:
    pa = pa % 180.0
    return ell, pa, bkg

def fit_one(data, err, templ, pa_pix_deg):
    """Single vs two-template fits on centred 31x31 stamp. Returns dict."""
    templ = np.nan_to_num(np.asarray(templ, float), nan=0.0, posinf=0.0, neginf=0.0)
    c = 15; w2 = 10  # use central 21x21
    d = np.nan_to_num(data[c - w2:c + w2 + 1, c - w2:c + w2 + 1].astype(float), nan=0.0, posinf=0.0, neginf=0.0)
    eraw = err[c - w2:c + w2 + 1, c - w2:c + w2 + 1].astype(float)
    emed = np.nanmedian(eraw[np.isfinite(eraw) & (eraw > 0)]) if np.any(np.isfinite(eraw) & (eraw > 0)) else 1.0
    e = np.clip(np.nan_to_num(eraw, nan=float(emed), posinf=float(emed), neginf=float(emed)), 1e-6, None)
    # template recentred crop handled by shifting full template then cropping
    def model_single(p):
        a, dx, dy, b = p
        t = shift_fft(templ, dy, dx)
        return a * t[c - w2:c + w2 + 1, c - w2:c + w2 + 1] + b
    def model_two(p):
        a1, a2, cx0, cy0, sx, sy, b = p
        t1 = shift_fft(templ, cy0 - sy / 2, cx0 - sx / 2)
        t2 = shift_fft(templ, cy0 + sy / 2, cx0 + sx / 2)
        return a1 * t1[c - w2:c + w2 + 1, c - w2:c + w2 + 1] + a2 * t2[c - w2:c + w2 + 1, c - w2:c + w2 + 1] + b
    scale = max(d.max(), 1.0)
    try:
        r1 = least_squares(lambda p: ((model_single(p) - d) / e).ravel(), [scale, 0, 0, 0],
                           bounds=([0, -2, -2, -np.inf], [np.inf, 2, 2, np.inf]), xtol=1e-8)
    except Exception:
        return dict(chi1=np.nan, chi2=np.nan, dchi2=np.nan, sep_arcsec=np.nan, ratio=np.nan, pa_sep_pix=np.nan)
    chi1 = float(np.sum(r1.fun ** 2))
    best = None
    pa = np.deg2rad(pa_pix_deg)
    for sep0 in (0.7, 1.3, 2.2):
        for ang in (pa, pa + np.pi / 2):
            sx0, sy0 = sep0 * np.cos(ang), sep0 * np.sin(ang)
            p0 = [r1.x[0] * 0.6, r1.x[0] * 0.4, r1.x[1], r1.x[2], sx0, sy0, r1.x[3]]
            try:
                r2 = least_squares(lambda p: ((model_two(p) - d) / e).ravel(), p0,
                                   bounds=([0, 0, -2, -2, -4, -4, -np.inf], [np.inf, np.inf, 2, 2, 4, 4, np.inf]),
                                   xtol=1e-8)
            except Exception:
                continue
            chi2 = float(np.sum(r2.fun ** 2))
            if best is None or chi2 < best[0]:
                best = (chi2, r2)
    if best is None:
        return dict(chi1=chi1, chi2=np.nan, dchi2=np.nan, sep_arcsec=np.nan, ratio=np.nan, pa_sep_pix=np.nan)
    chi2, r2 = best
    a1, a2, cx0, cy0, sx, sy, b = r2.x
    sep_pix = np.hypot(sx, sy)
    ratio = min(a1, a2) / max(a1, a2) if max(a1, a2) > 0 else np.nan
    pa_sep = (np.degrees(np.arctan2(sy, sx))) % 180.0
    return dict(chi1=chi1, chi2=chi2, dchi2=chi1 - chi2, sep_arcsec=float(sep_pix * PIXSCALE),
                ratio=float(ratio), pa_sep_pix=float(pa_sep), a1=float(a1), a2=float(a2),
                cx=float(cx0), cy=float(cy0), sx=float(sx), sy=float(sy))

def axial_diff(a, b):
    d = (np.asarray(a) - np.asarray(b)) % 180.0
    return np.where(d > 90, 180 - d, d)

def main():
    cand = pd.read_csv("work/muse_binaries/candidates.csv")
    obs = pd.read_csv("work/muse_binaries/candidate_obs.csv")
    prim = pd.read_parquet("work/muse_binaries/primary_with_excess.parquet")
    if len(cand) == 0:
        print("no catalogue candidates; pixel stage skipped"); return
    # v2 amendment implementation note (2026-12-12): catalogue stage yields thousands of
    # candidates (controls fail to separate), so pixel verification is applied to a
    # ranked subset (top by de_med per program). Truncation is reported in the summary;
    # unchecked candidates are NOT claimed as binaries or non-binaries.
    SEL = {"1054": 6, "1018": 6, "1055": 6, "1049": 12}
    cand["prog_s"] = cand["prog"].astype(str).str.replace(r"\.0$", "", regex=True)
    cand = (cand.sort_values("de_med", ascending=False)
              .groupby("prog_s", group_keys=False)
              .head(30))  # placeholder replaced below
    cand = cand[cand.apply(lambda r: True, axis=1)]
    keep_idx = []
    for p, g in cand.groupby("prog_s"):
        keep_idx += list(g.sort_values("de_med", ascending=False).head(SEL.get(p, 6)).index)
    cand = cand.loc[sorted(set(keep_idx))]
    cand.to_csv("work/muse_binaries/pixel_checked_subset.csv", index=False)
    print(f"pixel-checking ranked subset: {len(cand)} candidates")
    IMG_CACHE = {}
    def get_img(prog_, exp_, filt_, det_):
        kk = (str(exp_), int(det_))
        if kk not in IMG_CACHE:
            if len(IMG_CACHE) >= 3:
                IMG_CACHE.clear()
            IMG_CACHE[kk] = extract(str(prog_), str(exp_), str(filt_), int(det_))
        return IMG_CACHE[kk]
    fits = []
    for _, cr in cand.iterrows():
        co = obs[obs["prog"] == cr["prog"]].copy()  # per-obs filt kept; 1049 pools filters
        # candidate obs are those of this master: match by position within 0.5 arcsec
        co = co[np.hypot((co["ra"] - cr["ra"]) * np.cos(np.deg2rad(cr["dec"])) * 3600,
                         (co["dec"] - cr["dec"]) * 3600) < 0.5]
        co = co.sort_values("start")
        picks = co[co["z_e"] > 6].head(3)
        if len(picks) < 2: picks = co.head(3)
        for _, o in picks.iterrows():
            img = get_img(o["prog"], o["exp"], o["filt"], int(o["det"]))
            # sky<->pix PA offset for this exposure-detector from primary rows
            pr = prim[(prim["exp"] == o["exp"]) & (prim["det"] == int(o["det"]))]
            off = np.median(((pr["orientation_sky"] - pr["orientation_pix"]) % 180.0).values) if len(pr) else 0.0
            # template singles: same exp/det, z_e<2, mag within 0.75, aligned stamps
            sg = pr[(pr["z_e"] < 2) & (np.abs(pr["mag"] - o["mag"]) < 0.75)].sort_values("mag").head(12)
            tstack = []
            sing_ell = []
            for _, srow in sg.iterrows():
                sraw, xi, yi = stamp(img["data"], srow["x_psf"], srow["y_psf"])
                if sraw.shape != (31, 31): continue
                sa = align(sraw, srow["x_psf"], srow["y_psf"], xi, yi)
                bkg = np.median(np.concatenate([sa[0, :], sa[-1, :], sa[:, 0], sa[:, -1]]))
                sa0 = np.nan_to_num(sa - bkg, nan=0.0, posinf=0.0, neginf=0.0)
                sc = sa0.sum()
                if not np.isfinite(sc) or sc <= 0: continue
                tstack.append(sa0 / sc)
                e_s, _, _ = moments(sa0); sing_ell.append(e_s)
            templ = np.median(np.stack(tstack), axis=0) * (tstack[0].sum() if tstack else 1.0)
            # candidate stamp
            craw, xi, yi = stamp(img["data"], o["x_psf"], o["y_psf"])
            eraw, _, _ = stamp(img["err"], o["x_psf"], o["y_psf"])
            dqraw, _, _ = stamp(img["dq"], o["x_psf"], o["y_psf"])
            ca = align(craw, o["x_psf"], o["y_psf"], xi, yi)
            ea = align(eraw, o["x_psf"], o["y_psf"], xi, yi)  # approx (err shift negligible)
            ell_c, pa_c_pix, _ = moments(ca - np.median(np.concatenate([ca[0, :], ca[-1, :]])))
            fr = fit_one(ca, ea, templ, o["orientation_pix"])
            pa_sky = (fr["pa_sep_pix"] + off) % 180.0 if np.isfinite(fr["pa_sep_pix"]) else np.nan
            peak = float(np.nanmax(craw))
            fits.append(dict(prog=o["prog"], filt=o["filt"], exp=o["exp"], det=int(o["det"]), start=o["start"],
                             ra=float(cr["ra"]), dec=float(cr["dec"]), mag=float(o["mag"]),
                             ell_pix=float(ell_c), ell_single_med=float(np.median(sing_ell)) if sing_ell else np.nan,
                             pa_sky_fit=float(pa_sky), pa_off=float(off), peak=peak,
                             dq_center_bad=int(np.sum((dqraw[13:18, 13:18] & (1 | 2 | (1 << 30))) != 0)),
                             **fr))
            print(fits[-1], flush=True)
        # free image arrays of this candidate
    fdf = pd.DataFrame(fits)
    fdf.to_csv("work/muse_binaries/pixel_fits.csv", index=False)
    verdicts = []
    for (ra, dec), g in fdf.groupby(["ra", "dec"]):
        ok = g[(g["dchi2"] > 50) & (g["sep_arcsec"] >= 0.04) & (g["sep_arcsec"] <= 0.40) &
               (g["ratio"] >= 0.15) & (g["ratio"] <= 1.0)]
        pas = ok["pa_sky_fit"].values
        cons = False
        if len(ok) >= 2 and len(pas) >= 2:
            cons = bool(np.max(axial_diff(pas, pas[0])) <= 20.0)
        verdicts.append(dict(ra=ra, dec=dec, n_ok=len(ok), n_tot=len(g), pa_consistent=cons,
                             pass_pixel=bool(len(ok) >= 2 and cons),
                             sep_med=float(ok["sep_arcsec"].median()) if len(ok) else np.nan,
                             ratio_med=float(ok["ratio"].median()) if len(ok) else np.nan,
                             pa_sky_med=float(ok["pa_sky_fit"].median()) if len(ok) else np.nan))
    pd.DataFrame(verdicts).to_csv("work/muse_binaries/pixel_verdicts.csv", index=False)
    print(pd.DataFrame(verdicts).to_string())

if __name__ == "__main__":
    main()
