"""Channel A step 2: stream the L3 visit coadds of one (program, visit) cell by cell (data array only, HTTP range requests),
mask compact sources, and write block-binned images. Nothing of the full-resolution image is kept.
Per cell (5000x5000 at 0.055 arcsec; unique core = pixels 96..4896, so that binned cores tile without gaps):
  b16      masked mean in 16x16 blocks (0.88 arcsec), NaN where less than 30% of the block is unmasked
  g16      unmasked fraction per block
  u4       plain mean in 4x4 blocks (0.22 arcsec), float16, for display and profile fits
  inj16_0  as b16 after adding nine synthetic Sersic models to the full-resolution pixels BEFORE masking
usage: a02_process_cells.py <prog> <visit> <tag> <i> <n>     (worker i of n)"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import sys, time, zlib, numpy as np, pandas as pd
from scipy import ndimage as ndi
sys.path.insert(0, "code/dwarfgal"); import dwlib
from dwlib import PIX
C0, C1 = 96, 4896; NB = 300
# ---- injection grid (fixed 2026-12-12 before any detection was run): Sersic n=1, axis ratio 0.7, in F158
INJ_RE = [2.0, 4.0, 8.0, 16.0]                 # effective radius, arcsec (semi-major)
INJ_MU = [23.0, 24.0, 25.0, 25.5, 26.0, 26.5, 27.0, 27.5]   # mean surface brightness within Re, AB mag/arcsec^2, in F158
COL = {"f062": 0.8, "f087": 0.45, "f106": 0.25, "f129": 0.10, "f146": 0.05, "f158": 0.0, "f184": -0.10, "f213": -0.25}   # assumed (filter - F158) AB colour of the injected models
BN = 1.678; Q = 0.7
def sersic_mjysr(x, y, x0, y0, re_as, mu_mean, pa, filt):
    """exponential profile; mu_mean = mean SB within the effective ellipse (AB/arcsec^2) in F158; returns MJy/sr on the pixel grid"""
    # <I>_e = I_e * f(n); for n=1: f = n*exp(b)*Gamma(2n)/b^(2n) = exp(1.678)/1.678^2 = 1.9017
    mu = mu_mean + COL[filt]; I_mean = 10 ** (-0.4 * mu) * 3631.0 * 4.254517e10 / 1e6; Ie = I_mean / 1.9017
    c, s = np.cos(pa), np.sin(pa); dx = (x - x0) * PIX; dy = (y - y0) * PIX
    r = np.hypot(dx * c + dy * s, (-dx * s + dy * c) / Q)
    return Ie * np.exp(-BN * (r / re_as - 1.0))
def inj_list(cell, k):
    """deterministic list of models for a cell and realisation k (same sky positions and parameters in every filter and visit)"""
    rng = np.random.default_rng(zlib.crc32(("%s_%d" % (cell, k)).encode())); L = []
    for gx in range(3):
        for gy in range(3):
            x0 = C0 + 800 + gx * 1600 + rng.uniform(-350, 350); y0 = C0 + 800 + gy * 1600 + rng.uniform(-350, 350)
            L.append(dict(cell=cell, k=k, x=x0, y=y0, re=float(rng.choice(INJ_RE)), mu=float(rng.choice(INJ_MU)), pa=float(rng.uniform(0, np.pi))))
    return L
def compact_mask(d, sig=None):
    """mask of compact sources: pixels above a local (4 arcsec median) background in a lightly smoothed image, grown by brightness"""
    nan = ~np.isfinite(d); med = np.nanmedian(d) if (~nan).any() else 0.0; v = np.where(nan, med, d)
    sm = ndi.gaussian_filter(v, 1.2)
    ny, nx = v.shape; b8 = np.median(v[:ny // 8 * 8, :nx // 8 * 8].reshape(ny // 8, 8, nx // 8, 8), axis=(1, 3)); b8 = ndi.median_filter(b8, size=9, mode="nearest")
    bg = ndi.zoom(b8, 8, order=1, mode="nearest", grid_mode=True)
    if bg.shape != v.shape:
        bg2 = np.full(v.shape, med, "f4"); bg2[:bg.shape[0], :bg.shape[1]] = bg; bg = bg2
    r = sm - bg
    if sig is None:
        g = r[~nan][::7]; sig = 1.4826 * np.median(np.abs(g - np.median(g))) if g.size else 1.0
    m = ndi.binary_dilation(r > 3.5 * sig, iterations=3)
    m2 = r > 40 * sig
    if m2.any(): m |= ndi.maximum_filter(m2, size=25)
    m3 = r > 400 * sig
    if m3.any(): m |= ndi.maximum_filter(m3, size=81)
    return m | nan, sig
def bin16(d, mask):
    v = np.where(mask, 0.0, d).astype("f8"); g = (~mask).astype("f8"); n, m = d.shape[0] // 16, d.shape[1] // 16
    s = v.reshape(n, 16, m, 16).sum((1, 3)); c = g.reshape(n, 16, m, 16).sum((1, 3))
    return np.where(c >= 0.3 * 256, s / np.maximum(c, 1), np.nan).astype("f4"), (c / 256).astype("f4")
def process(d, filt, cell, ninj=1):
    core = d[C0:C1, C0:C1]; mask, sig = compact_mask(d); mcore = mask[C0:C1, C0:C1]
    b16, g16 = bin16(core, mcore)
    with np.errstate(invalid="ignore"): u4 = np.nanmean(core.reshape(1200, 4, 1200, 4), axis=(1, 3))
    out = dict(b16=b16, g16=g16, u4=u4.astype("f2")); rows = []
    for k in range(ninj):
        di = d.copy()
        for mdl in inj_list(cell, k):
            half = int(6 * mdl["re"] / PIX) + 8; X1, X2 = max(0, int(mdl["x"]) - half), min(5000, int(mdl["x"]) + half); Y1, Y2 = max(0, int(mdl["y"]) - half), min(5000, int(mdl["y"]) + half)
            yy, xx = np.mgrid[Y1:Y2, X1:X2]; di[Y1:Y2, X1:X2] += sersic_mjysr(xx, yy, mdl["x"], mdl["y"], mdl["re"], mdl["mu"], mdl["pa"], filt).astype("f4"); rows.append(mdl)
        mi, _ = compact_mask(di, sig); out["inj16_%d" % k], _ = bin16(di[C0:C1, C0:C1], mi[C0:C1, C0:C1]); del di, mi
    fin = np.isfinite(core)
    stats = dict(cell=cell, sig_sm=float(sig), med=float(np.nanmedian(core[::5, ::5])) if fin.any() else np.nan, cover=float(fin.mean()), maskfrac=float((mcore & fin).sum() / max(fin.sum(), 1)))
    return out, stats, rows
if __name__ == "__main__":
    prog, vis, tag, wi, wn = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    C = dwlib.cells_new(prog); c = C[C.visit == vis].sort_values("cell").reset_index(drop=True); filt = c.filt.iloc[0]
    O = "%s/%s/cells_%s_%s" % (dwlib.W, tag, filt, vis); os.makedirs(O, exist_ok=True)
    for i, r in c.iterrows():
        if i % wn != wi: continue
        fn = "%s/%s.npz" % (O, r.cell)
        if os.path.exists(fn): continue
        t0 = time.time()
        try: a, y = dwlib.read_coadd(r.key, ("data",))
        except Exception as e:
            print("FAILED", r.cell, repr(e)[:200], flush=True); continue
        t1 = time.time(); d = np.array(a["data"], dtype="f4"); d[d == 0] = np.nan
        out, st, rows = process(d, filt, r.cell)
        st.update(prog=prog, visit=vis, filt=filt, nmem=int(r.nmem), t_read=round(t1 - t0, 1), t_proc=round(time.time() - t1, 1))
        np.savez_compressed(fn, stats=np.array([repr(st)]), **out)
        print(st, flush=True)
