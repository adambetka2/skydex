"""Channel A rule A8 and vetting sheets: Sersic fit on the masked 0.88 arcsec F158 mosaic and a multi-panel cutout sheet
(every Roman image of the field at 0.22 arcsec, the smoothed detection image, Legacy Surveys DR10 grz) per detection.
usage: a06_measure.py <tag> <det_filt>:<det_visit> <version> <which> [<filt>:<visit> ...]
  version = b16 | inj16_0 ; which = pass (all detections passing A4-A7) | all | a comma list of ids
outputs: work/dwarfgal/<tag>/fits_<version>.csv, sheets/<id>.png"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import sys, io, re, glob, warnings, numpy as np, pandas as pd, requests
from scipy import ndimage as ndi, optimize, special
sys.path.insert(0, "code/dwarfgal"); import dwlib
from astropy.wcs import WCS; from astropy.io import fits
PIX16 = 0.88; NB = 300; KERN = [1.5, 3.0, 6.0]
def bn(n): return 2 * n - 1 / 3 + 4 / (405 * n) + 46 / (25515 * n * n)
def sersic_img(p, yy, xx):
    """p = x0, y0, log10 Ie, log10 Re(pix), n, q, pa, bkg ; 3x3 sub-pixel sampling"""
    x0, y0, lie, lre, n, q, pa, bk = p; out = 0; c, s = np.cos(pa), np.sin(pa); b = bn(n); re = 10 ** lre
    for dx in (-1 / 3, 0, 1 / 3):
        for dy in (-1 / 3, 0, 1 / 3):
            u = (xx + dx - x0) * c + (yy + dy - y0) * s; v = (-(xx + dx - x0) * s + (yy + dy - y0) * c) / q
            out = out + np.exp(-b * ((np.hypot(u, v) / re) ** (1 / n) - 1))
    return 10 ** lie * out / 9 + bk
def fit_sersic(img, wgt, x0, y0, kern_as):
    """img: masked background-subtracted 0.88 arcsec image (NaN empty); returns dict of fitted quantities (surface brightness in MJy/sr)"""
    h = int(np.clip(8 * kern_as / PIX16, 20, 70)); ny, nx = img.shape; X0, Y0 = int(round(x0)), int(round(y0))
    y1, y2, x1, x2 = max(0, Y0 - h), min(ny, Y0 + h + 1), max(0, X0 - h), min(nx, X0 + h + 1); sub = img[y1:y2, x1:x2]; w = np.where(np.isfinite(sub), wgt[y1:y2, x1:x2], 0.0)
    if (w > 0).sum() < 50: return None
    yy, xx = np.mgrid[y1:y2, x1:x2].astype("f8"); good = w > 0; sig = 1.4826 * np.nanmedian(np.abs(sub[good] - np.nanmedian(sub[good]))) + 1e-9
    pk = np.nanmax(ndi.gaussian_filter(np.where(good, sub, 0), 1.5)[max(0, Y0 - y1 - 3):Y0 - y1 + 4, max(0, X0 - x1 - 3):X0 - x1 + 4])
    p0 = [x0, y0, np.log10(max(pk, sig) / 2), np.log10(max(kern_as, 2.0) / PIX16), 1.0, 0.8, 0.5, 0.0]
    lo = [x0 - 4, y0 - 4, np.log10(sig / 100), np.log10(0.5 / PIX16), 0.3, 0.3, -np.pi, -10 * sig]; hi = [x0 + 4, y0 + 4, np.log10(max(pk, sig) * 100), np.log10(60 / PIX16), 4.0, 1.0, np.pi, 10 * sig]
    def res(p): return ((sersic_img(p, yy, xx) - np.where(good, sub, 0)) * np.sqrt(w) / sig)[good]
    try: r = optimize.least_squares(res, p0, bounds=(lo, hi), x_scale=[1, 1, 0.3, 0.2, 0.5, 0.2, 0.5, sig], max_nfev=300)
    except Exception: return None
    x, y, lie, lre, n, q, pa, bk = r.x; Ie = 10 ** lie; re_as = 10 ** lre * PIX16; b = bn(n)
    f = n * np.exp(b) * special.gamma(2 * n) / b ** (2 * n)                 # <I>_e = Ie * f
    Imean = Ie * f; mu_mean = dwlib.ab_sb(Imean); mtot = mu_mean - 2.5 * np.log10(2 * np.pi * re_as ** 2 * q)
    return dict(fx=x, fy=y, re_as=re_as, n=n, q=q, pa_deg=np.degrees(pa) % 180, mu_e_mean=mu_mean, mu0=dwlib.ab_sb(Ie * np.exp(b)), mtot=mtot, bkg=bk, chi2r=float(np.mean(r.fun ** 2)), at_bound=bool((np.abs(r.x[3:6] - np.array(lo[3:6])) < 1e-3).any() or (np.abs(r.x[3:6] - np.array(hi[3:6])) < 1e-3).any()), ngood=int(good.sum()))
class Field:
    def __init__(self, tag, filt, vis):
        self.tag, self.filt, self.vis = tag, filt, vis; self.dir = "%s/%s/mos_%s_%s" % (dwlib.W, tag, filt, vis); self.cdir = "%s/%s/cells_%s_%s" % (dwlib.W, tag, filt, vis); self.M = {}; self.w = {}
        for f in glob.glob(self.dir + "/*_mosaic.npz"):
            p = os.path.basename(f)[:6]; self.M[p] = dict(np.load(f, allow_pickle=True)); self.w[p] = WCS(fits.Header.fromstring(str(self.M[p]["wcs"][0])))
    def u4_cut(self, p, ra, dec, half_as):
        """unmasked 0.22 arcsec cutout assembled from the cell files; pixel grid of projection region p"""
        if p not in self.M: return None
        o = self.M[p]["origin"]; x16, y16 = self.w[p].all_world2pix([[ra, dec]], 0)[0]; X4 = (x16 + 0.5) * 4 - 0.5 + o[0] * 1200; Y4 = (y16 + 0.5) * 4 - 0.5 + o[1] * 1200
        h = int(half_as / 0.22); xa, ya = int(round(X4)) - h, int(round(Y4)) - h; out = np.full((2 * h + 1, 2 * h + 1), np.nan, "f4")
        for ix in range(xa // 1200, (xa + 2 * h) // 1200 + 1):
            for iy in range(ya // 1200, (ya + 2 * h) // 1200 + 1):
                f = "%s/%sx%02dy%02d.npz" % (self.cdir, p, ix, iy)
                if not os.path.exists(f): continue
                u = np.load(f, allow_pickle=True)["u4"]; sx1, sx2 = max(xa, ix * 1200), min(xa + 2 * h + 1, (ix + 1) * 1200); sy1, sy2 = max(ya, iy * 1200), min(ya + 2 * h + 1, (iy + 1) * 1200)
                out[sy1 - ya:sy2 - ya, sx1 - xa:sx2 - xa] = u[sy1 - iy * 1200:sy2 - iy * 1200, sx1 - ix * 1200:sx2 - ix * 1200]
        return out
def legacy_jpg(ra, dec, half_as, layer="ls-dr10"):
    ps = max(0.262, 2 * half_as / 256.0)
    try:
        r = requests.get("https://www.legacysurvey.org/viewer/cutout.jpg", params=dict(ra="%.6f" % ra, dec="%.6f" % dec, layer=layer, pixscale="%.4f" % ps, size=int(2 * half_as / ps)), headers=dwlib.UA, timeout=60)
        if r.status_code == 200:
            from PIL import Image; return np.asarray(Image.open(io.BytesIO(r.content)))
    except Exception: pass
    return None
def stretch(a, lo=-2, hi=25):
    m = np.nanmedian(a); s = 1.4826 * np.nanmedian(np.abs(a - m)) + 1e-9; return np.arcsinh(np.clip((a - m) / s, lo, None) / 3), np.arcsinh(lo / 3), np.arcsinh(hi / 3)
if __name__ == "__main__":
    tag = sys.argv[1]; df, dv = sys.argv[2].split(":"); ver = sys.argv[3]; which = sys.argv[4]; others = [a.split(":") for a in sys.argv[5:]]
    W = dwlib.W + "/" + tag; C = pd.read_csv("%s/cand_%s.csv" % (W, ver), dtype={"proj": str})
    if which == "pass": C = C[C.pass_all]
    elif which != "all": C = C[C.id.isin(which.split(","))]
    F = Field(tag, df, dv); Fo = [Field(tag, f, v) for f, v in others]; rows = []; os.makedirs(W + "/sheets", exist_ok=True)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    key = "b16" if ver == "b16" else None
    if ver != "b16":      # injection version: rebuild the injected mosaic from the cell files
        IM = {}
        for p in F.M:
            o = F.M[p]["origin"]; a = np.full(F.M[p]["b16"].shape, np.nan, "f4")
            for f in glob.glob(F.cdir + "/%s*.npz" % p):
                c = os.path.basename(f)[:-4]; ix, iy = (int(v) for v in re.match(r".{6}x(\d+)y(\d+)", c).groups()); a[(iy - o[1]) * NB:(iy - o[1] + 1) * NB, (ix - o[0]) * NB:(ix - o[0] + 1) * NB] = np.load(f, allow_pickle=True)[ver]
            import importlib; a04 = importlib.import_module("a04_mosaic_detect"); IM[p] = a - a04.background(a)
    for r in C.itertuples():
        p = r.proj; img = (F.M[p]["b16"] - F.M[p]["bg"]) if ver == "b16" else IM[p]; kern = KERN[int(r.kbest)]
        with warnings.catch_warnings(): warnings.simplefilter("ignore"); ft = fit_sersic(img, F.M[p]["g16"], r.x, r.y, kern)
        rec = dict(id=r.id, ra=r.ra, dec=r.dec, snr=r.snr, kern=kern)
        if ft:
            fra, fde = F.w[p].all_pix2world([[ft["fx"], ft["fy"]]], 0)[0]; rec.update(ft, fit_ra=fra, fit_dec=fde, A8=bool(ft["re_as"] >= 2.0 and ft["mu_e_mean"] >= 23.0 and not ft["at_bound"]))
        else: rec.update(A8=False)
        rows.append(rec)
        if ver != "b16" or (which in ("pass", "all") and not rec["A8"]): continue      # sheets only for detections that pass A8 (or that were asked for by id)
        half = float(np.clip(6 * (ft["re_as"] if ft else kern), 20, 60)); panels = [("%s %s" % (df, dv[:5]), F.u4_cut(p, r.ra, r.dec, half))] + [("%s %s" % (f.filt, f.vis[:5]), f.u4_cut(p, r.ra, r.dec, half)) for f in Fo]
        h16 = int(half / PIX16); X, Y = int(r.x), int(r.y); sub = img[max(0, Y - h16):Y + h16 + 1, max(0, X - h16):X + h16 + 1]; wsub = np.where(np.isfinite(sub), F.M[p]["g16"][max(0, Y - h16):Y + h16 + 1, max(0, X - h16):X + h16 + 1], 0)
        sm = ndi.gaussian_filter(np.where(np.isfinite(sub), sub, 0) * wsub, kern / PIX16) / np.maximum(ndi.gaussian_filter(wsub, kern / PIX16), 0.05)
        ls = legacy_jpg(r.ra, r.dec, half); n = len(panels) + 3; fig, ax = plt.subplots(1, n, figsize=(3.4 * n, 3.7))
        for a, (t, im) in zip(ax, panels):
            if im is not None and np.isfinite(im).any():
                s, lo, hi = stretch(im.astype("f4")); a.imshow(s, origin="lower", cmap="gray", vmin=lo, vmax=hi, extent=(half, -half, -half, half))
            a.set_title(t, fontsize=9)
        s, lo, hi = stretch(sub, -2, 12); ax[n - 3].imshow(s, origin="lower", cmap="gray", vmin=lo, vmax=hi, extent=(half, -half, -half, half)); ax[n - 3].set_title("masked 0.88\" F158", fontsize=9)
        ax[n - 2].imshow(sm, origin="lower", cmap="gray", vmin=-2 * np.nanstd(sm), vmax=np.nanmax(sm[h16 - 3:h16 + 4, h16 - 3:h16 + 4]) * 1.2 + 1e-9, extent=(half, -half, -half, half)); ax[n - 2].set_title("smoothed sigma=%.1f\"" % kern, fontsize=9)
        if ls is not None: ax[n - 1].imshow(ls, extent=(half, -half, -half, half)); ax[n - 1].set_title("Legacy DR10 grz", fontsize=9)
        else: ax[n - 1].set_title("Legacy DR10: not fetched", fontsize=9)
        for a in ax: a.set_xticks([]); a.set_yticks([])
        fig.suptitle("%s  %.5f %+.5f  S/N %.1f  %s" % (r.id, r.ra, r.dec, r.snr, ("Re %.1f\"  n %.1f  <mu>e %.1f  m %.1f" % (ft["re_as"], ft["n"], ft["mu_e_mean"], ft["mtot"])) if ft else "no fit") + "   box %.0f\"" % (2 * half), fontsize=10)
        plt.tight_layout(); plt.savefig("%s/sheets/%s.png" % (W, r.id), dpi=60); plt.close(fig)
    R = pd.DataFrame(rows); R.to_csv("%s/fits_%s.csv" % (W, ver), index=False); print(len(R), "fitted; A8 pass:", int(R.A8.sum()))
