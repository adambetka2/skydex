"""Channel A steps A2-A3: tile the binned cells of one (field, filter, visit) into one mosaic per projection region, subtract
the large-scale background, smooth with three Gaussian kernels, and list S/N >= 5 detections (also S/N >= 3 for
confirmation use). Runs on the real masked image ("b16"), on the two injection versions ("inj16_0", "inj16_1"), and on
the sign-inverted real image ("neg").
usage: a04_mosaic_detect.py <tag> <filt> <visit> [versions...]
outputs in work/dwarfgal/<tag>/mos_<filt>_<visit>/: <proj>_mosaic.npz (b16, g16, u16, bg, origin), <proj>_<version>_snr.npy
(float16, 3 kernels), det_<version>.csv"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import sys, re, glob, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
sys.path.insert(0, "code/dwarfgal"); import dwlib
NB = 300; PIX16 = 0.88; KERN = [1.5, 3.0, 6.0]   # arcsec
def proj_wcs(proj_row, ixmin, iymin, binf=16):
    """WCS of the binned mosaic whose pixel (0,0) is the first binned core pixel of cell (ixmin, iymin)"""
    from astropy.wcs import WCS
    x0 = (50 - ixmin) * 4800 + 2499.5 - 96; y0 = (50 - iymin) * 4800 + 2499.5 - 96
    w = WCS(naxis=2); w.wcs.ctype = ["RA---TAN", "DEC--TAN"]; w.wcs.crval = [proj_row["ra_proj"], proj_row["dec_proj"]]
    w.wcs.crpix = [(x0 + 0.5) / binf + 0.5, (y0 + 0.5) / binf + 0.5]; s = proj_row["pixel_scale"] * binf; w.wcs.cd = [[-s, 0], [0, s]]; return w
def fill_nearest(a):
    bad = ~np.isfinite(a)
    if not bad.any(): return a
    if bad.all(): return np.zeros_like(a)
    idx = ndi.distance_transform_edt(bad, return_distances=False, return_indices=True); return a[tuple(idx)]
def background(img):
    ny, nx = img.shape; n8y, n8x = -(-ny // 8), -(-nx // 8)
    if (n8y * 8, n8x * 8) != (ny, nx):      # pad to a multiple of 8 with empty pixels
        pad = np.full((n8y * 8, n8x * 8), np.nan, img.dtype); pad[:ny, :nx] = img; img = pad
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); b = np.nanmedian(img[:n8y * 8, :n8x * 8].reshape(n8y, 8, n8x, 8).transpose(0, 2, 1, 3).reshape(n8y, n8x, 64), axis=2)
    nfin = np.isfinite(img[:n8y * 8, :n8x * 8]).reshape(n8y, 8, n8x, 8).sum((1, 3)); b[nfin < 16] = np.nan
    bf = ndi.median_filter(fill_nearest(b), size=13, mode="nearest")
    return ndi.zoom(bf, 8, order=1, mode="nearest", grid_mode=True)[:ny, :nx]
def snr_maps(res, w):
    """res: background-subtracted masked image (NaN = empty); w: weight (unmasked fraction). Returns S/N cube and coverage cube"""
    v = np.where(np.isfinite(res), res, 0.0) * w; out = []; cov = []
    for ks in KERN:
        s = ks / PIX16; num = ndi.gaussian_filter(v, s, mode="constant"); den = ndi.gaussian_filter(w, s, mode="constant")
        S = np.where(den > 0.4, num / np.maximum(den, 1e-6), np.nan)
        # local scatter in 3 arcmin tiles
        T = 205; ny, nx = S.shape; ty, tx = max(1, ny // T), max(1, nx // T); sig = np.full((ty, tx), np.nan)
        for i in range(ty):
            for j in range(tx):
                t = S[i * ny // ty:(i + 1) * ny // ty, j * nx // tx:(j + 1) * nx // tx]; t = t[np.isfinite(t)]
                if t.size > 2000: m = np.median(t); sig[i, j] = 1.4826 * np.median(np.abs(t - m))
        if not np.isfinite(sig).any(): out.append(np.full(S.shape, np.nan, "f4")); cov.append(den); continue
        sig = fill_nearest(sig); sigf = ndi.zoom(sig, (ny / ty, nx / tx), order=1, mode="nearest", grid_mode=True)[:ny, :nx] if (ty > 1 or tx > 1) else np.full(S.shape, sig[0, 0])
        out.append((S / sigf).astype("f4")); cov.append(den.astype("f4"))
    return np.array(out), np.array(cov)
def detect(snr, thr=5.0):
    best = np.nanmax(np.where(np.isfinite(snr), snr, -99), axis=0); lab, n = ndi.label(best >= thr); rows = []
    if n == 0: return pd.DataFrame(columns=["x", "y", "snr", "kbest", "snr0", "snr1", "snr2", "npix"])
    pos = ndi.maximum_position(best, lab, np.arange(1, n + 1)); npx = ndi.sum(np.ones_like(best), lab, np.arange(1, n + 1))
    for (y, x), a in zip(pos, npx):
        s = snr[:, y, x]; rows.append(dict(x=x, y=y, snr=float(np.nanmax(s)), kbest=int(np.nanargmax(s)), snr0=float(s[0]), snr1=float(s[1]), snr2=float(s[2]), npix=int(a)))
    d = pd.DataFrame(rows).sort_values("snr", ascending=False).reset_index(drop=True); keep = np.ones(len(d), bool)
    for i in range(len(d)):
        if not keep[i]: continue
        close = (np.hypot(d.x - d.x[i], d.y - d.y[i]) < 10 / PIX16) & (np.arange(len(d)) > i); keep[close.values] = False
    return d[keep].reset_index(drop=True)
if __name__ == "__main__":
    tag, filt, vis = sys.argv[1:4]; versions = sys.argv[4:] or ["b16", "neg", "inj16_0"]
    I = "%s/%s/cells_%s_%s" % (dwlib.W, tag, filt, vis); O = "%s/%s/mos_%s_%s" % (dwlib.W, tag, filt, vis); os.makedirs(O, exist_ok=True)
    files = sorted(glob.glob(I + "/*.npz")); cells = [os.path.basename(f)[:-4] for f in files]; projs = sorted(set(c[:6] for c in cells))
    prog = {"FornaxA": 1060, "N1433": 1089, "C1061": 1061, "COSMOS": 1049, "C1062": 1062, "N300d": 1089, "N7145": 1020, "P14125": 1062, "P54545": 1020, "N3213": 1020}[tag]; CT = dwlib.cells_new(prog); allst = []; cells = [c for c in cells if c in set(CT[CT.visit == vis].cell)]; projs = sorted(set(c[:6] for c in cells))
    for pr in projs:
        cs = [c for c in cells if c[:6] == pr]; ij = {c: tuple(int(v) for v in re.match(r".{6}x(\d+)y(\d+)", c).groups()) for c in cs}
        ixmin = min(v[0] for v in ij.values()); ixmax = max(v[0] for v in ij.values()); iymin = min(v[1] for v in ij.values()); iymax = max(v[1] for v in ij.values())
        ny, nx = (iymax - iymin + 1) * NB, (ixmax - ixmin + 1) * NB; prow = CT[CT.cell.str[:6] == pr].iloc[0].to_dict(); w = proj_wcs(prow, ixmin, iymin)
        err = 0.0
        for c0 in cs:      # every cell centre must fall where the association file says it is
            chk = CT[(CT.cell == c0) & (CT.visit == vis)].iloc[0]; ix, iy = ij[c0]; rr, dd = w.all_pix2world([[(ix - ixmin) * NB + (2499.5 - 96 + 0.5) / 16 - 0.5, (iy - iymin) * NB + (2499.5 - 96 + 0.5) / 16 - 0.5]], 0)[0]
            err = max(err, np.hypot((rr - chk.ra_center) * np.cos(np.radians(dd)), dd - chk.dec_center) * 3600)
        print(pr, "cells", len(cs), "mosaic", (ny, nx), "WCS check, largest cell-centre error: %.3f arcsec" % err, flush=True); assert err < 0.5
        mos = {k: np.full((ny, nx), np.nan, "f4") for k in ["b16", "u16"] + [v for v in versions if v.startswith("inj")]}; g = np.zeros((ny, nx), "f4")
        for c in cs:
            z = np.load("%s/%s.npz" % (I, c), allow_pickle=True); ix, iy = ij[c]; sl = (slice((iy - iymin) * NB, (iy - iymin + 1) * NB), slice((ix - ixmin) * NB, (ix - ixmin + 1) * NB))
            mos["b16"][sl] = z["b16"]; g[sl] = z["g16"]; u4 = z["u4"].astype("f4")
            with np.errstate(all="ignore"):
                import warnings
                with warnings.catch_warnings(): warnings.simplefilter("ignore"); mos["u16"][sl] = np.nanmean(u4.reshape(NB, 4, NB, 4), axis=(1, 3))
            for v in versions:
                if v.startswith("inj"): mos[v][sl] = z[v]
            allst.append(eval(str(z["stats"][0]), {"nan": np.nan, "np": np}))
        bg = background(mos["b16"]); hdr = w.to_header()
        np.savez_compressed("%s/%s_mosaic.npz" % (O, pr), b16=mos["b16"], g16=g, u16=mos["u16"], bg=bg.astype("f4"), origin=np.array([ixmin, iymin]), wcs=np.array([hdr.tostring()]))
        for v in versions:
            if v == "b16": res = mos["b16"] - bg
            elif v == "neg": res = -(mos["b16"] - bg)
            else: res = mos[v] - background(mos[v])
            snr, cov = snr_maps(res, np.where(np.isfinite(res), g, 0.0)); np.save("%s/%s_%s_snr.npy" % (O, pr, v), snr.astype("f2"))
            d = detect(snr, 5.0); ra, de = w.all_pix2world(np.c_[d.x, d.y], 0).T if len(d) else (np.array([]), np.array([]))
            d["ra"] = ra; d["dec"] = de; d["proj"] = pr; d["xabs"] = d.x + ixmin * NB; d["yabs"] = d.y + iymin * NB
            d["cov"] = [float(cov[int(k), int(y), int(x)]) for k, y, x in zip(d.kbest, d.y, d.x)]
            # distance to the mosaic edge (nearest never-covered pixel)
            edge = ndi.distance_transform_edt(np.isfinite(mos["u16"])) * PIX16; d["edge_arcsec"] = [float(edge[int(y), int(x)]) for y, x in zip(d.y, d.x)]
            d.to_csv("%s/det_%s_%s.csv" % (O, pr, v), index=False); print(pr, v, "detections S/N>=5:", len(d), flush=True)
    pd.DataFrame(allst).to_csv(O + "/cell_stats.csv", index=False)
