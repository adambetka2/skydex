import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Step 6: empirical shifted-star injections through the SAME pixel code as 05_pixels.
# Usage: 06_inject.py <chunk_index>   (chunks split by separation value)
import sys, importlib.util
import numpy as np, pandas as pd
spec = importlib.util.spec_from_file_location("px", "code/muse_binaries/05_pixels.py")
px = importlib.util.module_from_spec(spec); spec.loader.exec_module(px)
from scipy import ndimage

SEPS = [0.05, 0.08, 0.11, 0.16, 0.22, 0.28, 0.35]
PAS = [0.0, 45.0, 90.0, 135.0]      # sky PA (deg, from north); converted with exposure offset
RATIOS = [0.25, 0.5, 1.0]
NBASE = 5

def get_bases(prog, filt):
    import os as _os
    _p = "work/muse_binaries/primary_with_excess.parquet"
    if not _os.path.exists(_p):
        _p = "work/muse_binaries/primary_with_excess_v1.parquet"
    prim = pd.read_parquet(_p)
    prim["prog"] = prim["prog"].astype(str)
    sel = pd.read_csv("work/muse_binaries/exposures_selected.csv", dtype={"prog": str})
    e0 = sel[(sel["prog"] == prog) & (sel["filt"] == filt)].iloc[0]
    pr = prim[(prim["exp"] == e0["exp"]) & (prim["det"] == 1)]
    off = float(np.median(((pr["orientation_sky"] - pr["orientation_pix"]) % 180.0).values))
    img = px.extract(prog, e0["exp"], filt, 1)
    sg = pr[(pr["z_e"] < 2) & (pr["mag"] > 18.0) & (pr["mag"] < 19.5)].sort_values("mag").head(20)
    tstack, bases = [], []
    rng = np.random.default_rng(7)
    for _, srow in sg.iterrows():
        sraw, xi, yi = px.stamp(img["data"], srow["x_psf"], srow["y_psf"])
        eraw, _, _ = px.stamp(img["err"], srow["x_psf"], srow["y_psf"])
        if sraw.shape != (31, 31): continue
        sa = px.align(sraw, srow["x_psf"], srow["y_psf"], xi, yi)
        ea = px.align(eraw, srow["x_psf"], srow["y_psf"], xi, yi)
        bkg = np.median(np.concatenate([sa[0, :], sa[-1, :], sa[:, 0], sa[:, -1]]))
        sa0 = sa - bkg; sc = sa0.sum()
        if sc <= 0: continue
        tstack.append(sa0 / sc); bases.append((sa0, ea, float(srow["mag"])))
        if len(bases) >= 12: break
    templ_norm = np.median(np.stack(tstack), axis=0)
    templ = templ_norm / templ_norm.sum()
    # empty background stamps from same image (random positions far from catalogue rows)
    bgstamps = []
    for _ in range(200):
        x = rng.integers(100, 3900); y = rng.integers(100, 3900)
        s = img["data"][y - 15:y + 16, x - 15:x + 16].astype(float)
        e = img["err"][y - 15:y + 16, x - 15:x + 16].astype(float)
        if s.shape != (31, 31) or not np.any(np.isfinite(s)):
            continue
        med = np.nanmedian(s)
        sig = 1.4826 * np.nanmedian(np.abs(s - med))
        if not np.isfinite(sig) or sig <= 0:
            continue
        s_clean = np.minimum(np.nan_to_num(s, nan=med), med + 3 * sig)  # clip out any stars
        bgstamps.append((s_clean, np.clip(np.nan_to_num(e, nan=sig), 1e-3, None)))
        if len(bgstamps) >= 6: break
    chosen = bases[:NBASE]
    sing_ells = [px.moments(b[0])[0] for b in chosen]
    return templ, chosen, bgstamps, off, float(np.median(sing_ells)), sing_ells, img

def run_chunk(ci):
    sep = SEPS[ci]
    rng = np.random.default_rng(1000 + ci)
    rows = []
    for prog, filt in [("1054", "F146"), ("1018", "F146")]:
        templ, bases, bgs, off, ell_med, sing_ells, img = get_bases(prog, filt)
        for bi, (base_stamp, base_err, bmag) in enumerate(bases):
            flux = base_stamp.sum()
            bgd, bge = bgs[bi % len(bgs)]
            for pa_sky in PAS:
                pa_pix = pa_sky - off
                th = np.deg2rad(pa_pix)
                dx = (sep / px.PIXSCALE) * np.cos(th); dy = (sep / px.PIXSCALE) * np.sin(th)
                # pixel PA convention: orientation_pix is CCW from +x in (x,y)=(col,row) coords.
                for ratio in RATIOS:
                    # RULES: empirical shifted-star sum (base stamp itself, not the median
                    # template used by the fitter). Base stamp is background-subtracted.
                    model = base_stamp + ratio * px.shift_fft(base_stamp, dy, dx)
                    noisy = model + bgd + rng.normal(0, 1, model.shape) * np.clip(base_err, 1e-3, None)
                    ell_b, pa_b, _ = px.moments(noisy - np.median(bgd))
                    # fit with template scaled to flux units
                    fr = px.fit_one(noisy, np.clip(base_err, 1e-3, None), templ * flux, pa_pix)
                    pa_fit_sky = (fr["pa_sep_pix"] + off) % 180.0 if np.isfinite(fr["pa_sep_pix"]) else np.nan
                    pa_ok = np.isfinite(pa_fit_sky) and float(px.axial_diff(np.array([pa_fit_sky]), np.array([pa_sky]))[0]) <= 20
                    sep_ok = np.isfinite(fr["sep_arcsec"]) and abs(fr["sep_arcsec"] - sep) <= 0.4 * sep
                    rec = bool(fr["dchi2"] > 50 and pa_ok and sep_ok and fr["ratio"] >= 0.15)
                    rows.append(dict(prog=prog, filt=filt, base=bi, base_mag=bmag, sep=sep, pa_sky=pa_sky,
                                     ratio=ratio, ell_single=sing_ells[bi], ell_bin=ell_b,
                                     ell_excess=ell_b - ell_med, dchi2=fr["dchi2"], sep_fit=fr["sep_arcsec"],
                                     pa_fit_sky=pa_fit_sky, ratio_fit=fr["ratio"], recovered=rec))
                    print(rows[-1], flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(f"work/muse_binaries/injections_sep{ci}.csv", index=False)
    print(out.groupby(["sep", "ratio"])["recovered"].mean().to_string())

if __name__ == "__main__":
    run_chunk(int(sys.argv[1]))
