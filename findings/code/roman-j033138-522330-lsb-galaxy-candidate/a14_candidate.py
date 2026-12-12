"""Measurements for one class-D candidate: full-resolution cutouts in every Roman visit that covers it, aperture photometry
in a fixed ellipse (from the F158 fit) with a local sky annulus and compact sources masked, the single exposures and
detectors behind each coadd, and aperture photometry on the Legacy Surveys DR10 g, r, z images.
usage: a14_candidate.py <tag> <prog> <id> <visit prefix> [<visit prefix> ...]
outputs: work/dwarfgal/<tag>/detail/<id>_phot.csv, <id>_exposures.csv, <id>_filters.png, <id>_cut_<filt>_<visit>.npy"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import sys, io, warnings, numpy as np, pandas as pd, requests, importlib
from scipy import ndimage as ndi
from matplotlib.path import Path
warnings.simplefilter("ignore"); sys.path.insert(0, "code/dwarfgal"); import dwlib; a06 = importlib.import_module("a06_measure"); a02 = importlib.import_module("a02_process_cells")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
def ell_r(shape, x0, y0, q, pa_deg, pix):
    yy, xx = np.mgrid[:shape[0], :shape[1]]; pa = np.radians(pa_deg); dx = (xx - x0) * pix; dy = (yy - y0) * pix
    return np.hypot(dx * np.cos(pa) + dy * np.sin(pa), (-dx * np.sin(pa) + dy * np.cos(pa)) / q)
def ap_phot(im, mask, r, rap, rin, rout, pix):
    """flux (image units x arcsec^2) inside r < rap after subtracting the median of rin < r < rout; masked pixels inside are
    replaced by the mean of the unmasked pixels at the same elliptical radius bin; error from the annulus scatter in boxes"""
    ok = np.isfinite(im) & ~mask; sky = np.median(im[ok & (r > rin) & (r < rout)]); d = im - sky; tot = 0.0; npx = 0
    for a, b in zip(np.arange(0, rap, rap / 8), np.arange(0, rap, rap / 8) + rap / 8):
        s = (r >= a) & (r < b)
        if (s & ok).sum() >= 3: tot += d[s & ok].mean() * s.sum(); npx += s.sum()
    # empirical error: the same sum in boxes of equal area placed in the annulus
    side = int(np.sqrt(max(npx, 1))); vals = []
    for y in range(0, im.shape[0] - side, max(side // 2, 1)):
        for x in range(0, im.shape[1] - side, max(side // 2, 1)):
            rr = r[y:y + side, x:x + side]
            if rr.min() > rin * 0.9 and rr.max() < rout * 1.6:
                b = d[y:y + side, x:x + side]; o = ok[y:y + side, x:x + side]
                if o.mean() > 0.6: vals.append(b[o].mean() * side * side)
    err = 1.4826 * np.median(np.abs(np.array(vals) - np.median(vals))) if len(vals) >= 6 else np.nan
    return tot * pix * pix, err * pix * pix, float(sky), int(npx), len(vals)
if __name__ == "__main__":
    tag, prog, cid = sys.argv[1], int(sys.argv[2]), sys.argv[3]; pref = tuple(sys.argv[4:]); W = dwlib.W + "/" + tag; O = W + "/detail"; os.makedirs(O, exist_ok=True)
    F = pd.read_csv(W + "/fits_b16.csv"); f = F[F.id == cid].iloc[0]; ra, de = float(f.fit_ra), float(f.fit_dec); re_, q, pa = float(f.re_as), float(f.q), float(f.pa_deg)
    print("%s fit position %.5f %+.5f  Re %.2f  n %.2f  b/a %.2f  PA(image) %.0f  <mu>e %.2f  m %.2f" % (cid, ra, de, re_, f.n, q, pa, f.mu_e_mean, f.mtot), flush=True)
    C = dwlib.cells_new(prog); vis = sorted(C[C.visit.str.startswith(pref)].visit.unique()); half = float(os.environ.get("A14_HALF", max(25.0, 6 * re_))); rows = []; cuts = []
    for v in vis:
        filt = C[C.visit == v].filt.iloc[0]
        try: im, cell, xy = dwlib.coadd_cutout(prog, v, ra, de, half)
        except Exception as e: im = None; print("cutout failed", v, repr(e)[:100])
        if im is None or not np.isfinite(im).any(): rows.append(dict(visit=v, filt=filt, covered=False)); continue
        im = np.array(im, "f4"); im[im == 0] = np.nan; np.save("%s/%s_cut_%s_%s.npy" % (O, cid, filt, v), im)
        mask, sig = a02.compact_mask(im); x0 = y0 = (im.shape[0] - 1) / 2.0; r = ell_r(im.shape, x0, y0, q, pa, dwlib.PIX)
        fl, er, sky, npx, nb = ap_phot(im, mask, r, 2 * re_, 3 * re_, 5 * re_, dwlib.PIX)      # MJy/sr x arcsec^2
        jy = fl * 1e6 / 4.254517e10; ejy = er * 1e6 / 4.254517e10; m = -2.5 * np.log10(max(jy, 1e-30) / 3631.0)
        rows.append(dict(visit=v, filt=filt, covered=True, cell=cell, flux_uJy_2re=jy * 1e6, err_uJy=ejy * 1e6, snr=jy / ejy if ejy > 0 else np.nan, mag_2re=m if jy > 0 else np.nan, mag_err=1.0857 * ejy / jy if jy > 0 else np.nan, sky_mjysr=sky, masked_frac=float(mask[r < 2 * re_].mean()), n_err_boxes=nb))
        cuts.append((filt, v, im, mask)); print(rows[-1], flush=True)
    P = pd.DataFrame(rows); P.to_csv("%s/%s_phot.csv" % (O, cid), index=False)
    # exposures and detectors
    D = pd.read_parquet("work/dwarfgal/hosts/detectors.parquet"); d = D[(np.abs(D.decc - de) < 0.25) & (np.abs(D.rac - ra) < 0.4)]
    ok = [Path(np.c_[[r_.r1, r_.r2, r_.r3, r_.r4], [r_.d1, r_.d2, r_.d3, r_.d4]]).contains_point((ra, de)) for r_ in d.itertuples()]; d = d[ok]; d = d[d.visit.str[1:].str.startswith(tuple("%05d" % prog + p[:5] for p in pref)) | True]
    d[["visit", "exp", "filt", "det", "exptime", "start"]].sort_values(["filt", "start"]).to_csv("%s/%s_exposures.csv" % (O, cid), index=False)
    print("exposures covering the position:", len(d), "; detectors per filter:", d.groupby("filt").det.apply(lambda s: sorted(set(s))).to_dict(), flush=True)
    # figure
    n = len(cuts) + 1; nc = min(n, 8); nr = -(-n // nc); fig, ax = plt.subplots(nr, nc, figsize=(3.6 * nc, 3.9 * nr), squeeze=False)
    for a, (filt, v, im, mask) in zip(ax.flat, cuts):
        b = dwlib.block(im[:im.shape[0] // 4 * 4, :im.shape[1] // 4 * 4], 4); s, lo, hi = a06.stretch(b, -2, 25); a.imshow(s, origin="lower", cmap="gray", vmin=lo, vmax=hi, extent=(half, -half, -half, half)); a.set_title("%s %s" % (filt, v[:5]), fontsize=9)
    ls = a06.legacy_jpg(ra, de, half)
    if ls is not None: list(ax.flat)[len(cuts)].imshow(ls, extent=(half, -half, -half, half)); list(ax.flat)[len(cuts)].set_title("Legacy DR10 grz", fontsize=9)
    for a in ax.flat: a.set_xticks([]); a.set_yticks([])
    plt.tight_layout(); plt.savefig("%s/%s_filters.png" % (O, cid), dpi=60)
    # Legacy Surveys DR10 g, r, z aperture photometry (pixel scale 0.262 arcsec, zero point 22.5)
    try:
        r_ = requests.get("https://www.legacysurvey.org/viewer/cutout.fits", params=dict(ra="%.6f" % ra, dec="%.6f" % de, layer="ls-dr10", pixscale="0.262", size=int(2 * half / 0.262), bands="grz"), headers=dwlib.UA, timeout=120)
        from astropy.io import fits; cube = fits.open(io.BytesIO(r_.content))[0].data; np.save("%s/%s_legacy_grz.npy" % (O, cid), cube); L = []
        for i, b in enumerate("grz"):
            im = np.array(cube[i], "f4"); sm = ndi.gaussian_filter(im, 1.0); bg = ndi.median_filter(sm, 15); sg = 1.4826 * np.median(np.abs(sm - bg - np.median(sm - bg))); mask = ndi.binary_dilation((sm - bg) > 4 * sg, iterations=2)
            r = ell_r(im.shape, (im.shape[1] - 1) / 2.0, (im.shape[0] - 1) / 2.0, q, -pa, 0.262)      # Legacy cutouts have east to the left as well; x runs the same way as the Roman cell
            fl, er, sky, npx, nb = ap_phot(im, mask, r, 2 * re_, 3 * re_, 5 * re_, 1.0); L.append(dict(band=b, flux_nmgy=fl, err_nmgy=er, snr=fl / er if er > 0 else np.nan, mag=22.5 - 2.5 * np.log10(fl) if fl > 0 else np.nan, mag_err=1.0857 * er / fl if fl > 0 else np.nan, masked_frac=float(mask[r < 2 * re_].mean())))
        pd.DataFrame(L).to_csv("%s/%s_legacy_phot.csv" % (O, cid), index=False); print(pd.DataFrame(L).round(3).to_string(index=False))
    except Exception as e: print("Legacy FITS photometry failed:", repr(e)[:200])
