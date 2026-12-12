"""Trace geometry of one dispersed detector-exposure from its own compact bright sources (no dispersion model is in the release: the
_wcs.asdf is the imaging transform).  For each star-like source of work/highz/spec/sources.parquet on the detector (undispersed
position x0, y0 from the exposure's WCS): strip around x0, rows y0+T0..y0+T1 (grism -650..750, prism -330..380); the trace column is the peak of the median cross-profile over the central rows within the allowed offsets; per-row background = median of the strip columns
more than 25 px from the trace; trace line x = x0 + a + b (y - y0) from flux-weighted centroids in 40-row chunks (two passes, 9-px
window); 1-D profile = sum over +-4 px along the line; wavelength scale by fitting the profile with
[catalogue SED x pre-launch effective area of the detector x dispersion] (speclib.model_rate): t_ref = row offset of 1000 nm (grism) or
800 nm (prism), k = nm/px (grism) or a factor on the tabulated field-centre dispersion (prism), K = DN per predicted photon.  A star is 'clean' if the centroid scatter is below 0.7 px, both ends lie inside the strip, the wavelength fit is not at a grid edge and
leaves an rms below 25% of the plateau, and no other
catalogue source within 2 mag of it lies within 12 px in x and 1500 px in y.
usage: 44_spec_geom.py <exposure> [--plot N]  |  44_spec_geom.py <list.csv with column exposure>   ->  work/highz/spec/geom/<exposure>.csv"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, numpy as np, pandas as pd
sys.path.insert(0, "code/muse_grism"); import speclib as L
from scipy.ndimage import median_filter
GEO = dict(GRISM=dict(T0=-650, T1=750, P0=-300, P1=400, WIN=(-35, 35), CH=40), PRISM=dict(T0=-330, T1=380, P0=-40, P1=110, WIN=(-55, 105), CH=16))
# CH = rows per centroid chunk; the prism trace is only about 190 px long, so 40-row chunks gave fewer than the 6 needed (pilot 2026-12-12 05:35 UTC: 13 of 107 stars measured)      # strip rows, rows used to find the trace column, allowed column offsets
KG = dict(GRISM=np.arange(0.95, 1.1501, 0.005), PRISM=np.arange(0.90, 1.0601, 0.005)); TG = dict(GRISM=np.arange(-620, -260.1, 1.0), PRISM=np.arange(40, 160.1, 0.5))  # widened per work/highz/HANDOFF.md step 1 (2026-12-12)
def wavefit(one, t, mags, element, sca):
    """t_ref (row offset of 1000 nm for the grism, 800 nm for the prism) and scale k by least squares of the 5-px median-smoothed profile against
    K x model_rate on a grid; K (DN per photon, includes the 9-px aperture) solved linearly"""
    y = median_filter(np.nan_to_num(one), 5); ok = np.isfinite(one); best = (np.inf, np.nan, np.nan, np.nan); yo = y[ok]; to = t[ok]
    lg = np.arange(700.0, 2000.1, 1.0); w, a = L.aeff(sca, element); R = L.PHOT * L.fnu_njy(mags, lg) * np.interp(lg, w, a, left=0, right=0) / lg          # photons/s per nm
    def scan(ks, trs, best):
        for k in ks:
            for tr in trs:
                lam = L.lam_of_t(element, to, tr, k); m = np.interp(lam, lg, R, left=0, right=0) * np.abs(L.dlam_dt(element, to, tr, k)) if element == "PRISM" else np.interp(lam, lg, R, left=0, right=0) * k
                m = np.nan_to_num(m); den = (m * m).sum()
                if den <= 0: continue
                K = (m * yo).sum() / den; c = ((yo - K * m) ** 2).sum()
                if c < best[0]: best = (c, tr, k, K)
        return best
    best = scan(KG[element][::2], TG[element][::4], best)
    if np.isfinite(best[0]): best = scan(np.arange(best[2] - 0.01, best[2] + 0.0101, 0.0025), np.arange(best[1] - 4, best[1] + 4.01, 0.5), best)
    c, tr, k, K = best; edge = bool(not np.isfinite(c) or tr <= TG[element][0] + 1 or tr >= TG[element][-1] - 1 or k <= KG[element][0] + 1e-9 or k >= KG[element][-1] - 1e-9)
    return dict(t_ref=tr, k=k, K=K, wrms=float(np.sqrt(c / max(ok.sum(), 1)) / max(np.percentile(yo, 90), 1e-9)) if np.isfinite(c) and ok.sum() > 50 else np.nan, wedge=edge)
def measure(d, x0, y0, mags, element, sca, T0, T1, P0, P1, WIN, CH=40, half=None):
    half = max(abs(WIN[0]), abs(WIN[1])) + 30
    H, Wd = d.shape; xi = int(round(x0)); ys = np.arange(max(int(round(y0)) + T0, 4), min(int(round(y0)) + T1, H - 4)); xs = np.arange(xi - half, xi + half + 1)
    if xs[0] < 4 or xs[-1] > Wd - 5 or len(ys) < 300: return None
    s = d[ys[0]:ys[-1] + 1, xs[0]:xs[-1] + 1].astype(np.float64); dx = xs - x0; t = ys - y0
    pr = (t >= P0) & (t <= P1); prof = np.nanmedian(s[pr] - np.nanmedian(s[pr], axis=1)[:, None], axis=0); prof = np.where((dx >= WIN[0]) & (dx <= WIN[1]), median_filter(np.nan_to_num(prof), 3), -np.inf); a0 = dx[int(np.argmax(prof))]
    s = s - np.nanmedian(np.where(np.abs(dx - a0)[None, :] > 25, s, np.nan), axis=1)[:, None]
    a, b = a0, 0.0; cen = []
    for it in range(2):
        cen = []
        for j in range(0, len(ys) - CH, CH):
            tt = t[j:j + CH].mean(); c0 = a + b * tt; w = np.abs(dx - c0) <= 4.5; p = np.nansum(s[j:j + CH][:, w], axis=0); p = np.clip(p, 0, None)
            if p.sum() > 0 and np.isfinite(p).all(): cen.append((tt, (p * dx[w]).sum() / p.sum(), p.sum()))
        c = np.array(cen)
        if len(c) < 6: return None
        good = c[:, 2] > 0.3 * np.percentile(c[:, 2], 80)
        if good.sum() < 6: return None
        b, a = np.polyfit(c[good, 0], c[good, 1], 1)
    scat = float(1.4826 * np.median(np.abs(c[good, 1] - (a + b * c[good, 0]))))
    xc = a + b * t; one = np.array([np.nansum(s[i][np.abs(dx - xc[i]) <= 4.5]) for i in range(len(t))]); sm = median_filter(np.nan_to_num(one), 21); pl = np.percentile(sm, 90)
    if pl <= 0: return None
    on = np.where(sm > 0.5 * pl)[0]
    if len(on) < 50: return None
    wf = wavefit(one, t, mags, element, sca)
    return dict(a=a, b=b, scat=scat, **wf, t_lo=float(t[on[0]]), t_hi=float(t[on[-1]]), plateau=float(pl), in_strip=bool(on[0] > 15 and on[-1] < len(t) - 15), sig=float(np.sqrt(max(np.nansum(np.nanmedian(s[on[0]:on[-1]], axis=0)[np.abs(dx - a) <= 6] * (dx[np.abs(dx - a) <= 6] - a) ** 2) / max(np.nansum(np.nanmedian(s[on[0]:on[-1]], axis=0)[np.abs(dx - a) <= 6]), 1e-9), 0))), strip=(s, dx, t, one))
def run(exp, plot=0):
    if not os.path.exists(L.frame_path(exp)): L.fetch_frame(exp)
    d, meta = L.load_frame(exp); d = d - L.background(d); w = L.wcs_of(exp); g = GEO[str(meta["element"])]
    S = pd.read_parquet(L.W + "sources.parquet"); x, y = w.invert(S.ra.values, S.dec.values); S = S.assign(x0=x, y0=y); S = S[np.isfinite(S.x0) & (S.x0 > -100) & (S.x0 < 4188) & (S.y0 > -1500) & (S.y0 < 5600)]
    st = S[S.star & (S.x0 > 70) & (S.x0 < 4018) & (S.y0 > 0) & (S.y0 < 4088)]; rows = []; keepstrip = []
    for r in st.itertuples():
        nb = S[(S.m_f158 < r.m_f158 + 2) & (np.abs(S.x0 - r.x0) < 12) & (np.abs(S.y0 - r.y0) < 1500)]
        m = measure(d, r.x0, r.y0, dict(m_f106=r.m_f106, m_f129=r.m_f129, m_f158=r.m_f158, m_f184=r.m_f184), str(meta["element"]), int(exp.split("_wfi")[1][:2]), **g)
        if m is None: continue
        strip = m.pop("strip"); m.update(exposure=exp, ra=r.ra, dec=r.dec, x0=r.x0, y0=r.y0, m_f106=r.m_f106, m_f129=r.m_f129, m_f158=r.m_f158, m_f184=r.m_f184, isolated=len(nb) == 1)
        m["clean"] = bool(m["scat"] < 0.7 and m["in_strip"] and m["isolated"] and not m["wedge"] and m["wrms"] < 0.25); rows.append(m)
        if m["clean"]: keepstrip.append((r.m_f158, strip, m))
    R = pd.DataFrame(rows); os.makedirs(L.W + "geom", exist_ok=True); R.to_csv(L.W + "geom/%s.csv" % exp, index=False)
    c = R[R.clean] if len(R) else R
    print(exp, meta["element"], "stars on detector %d, measured %d, clean %d" % (len(st), len(R), len(c)), "| a med %.1f b med %.4f t_ref %.1f (MAD %.1f) k %.3f (MAD %.3f) photons/DN %.2f (MAD %.2f) sig %.2f" % (
          c.a.median(), c.b.median(), c.t_ref.median(), 1.4826 * (c.t_ref - c.t_ref.median()).abs().median(), c.k.median(), 1.4826 * (c.k - c.k.median()).abs().median(), (1 / c.K).median(), 1.4826 * (1 / c.K - (1 / c.K).median()).abs().median(), c.sig.median()) if len(c) else "", flush=True)
    if plot:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        n = plot; keepstrip.sort(key=lambda v: v[0]); fig, ax = plt.subplots(2, n, figsize=(3 * n, 9), gridspec_kw=dict(height_ratios=[3, 1]))
        for i, (mag, (s, dx, t, one), m) in enumerate(keepstrip[:n]):
            v = np.nanpercentile(s, 99.5); ax[0, i].imshow(s, origin="lower", aspect="auto", extent=(dx[0], dx[-1], t[0], t[-1]), vmin=-0.1 * v, vmax=v, cmap="gray_r"); ax[0, i].set_title("F158 %.1f a %.1f" % (mag, m["a"]), fontsize=8)
            ax[1, i].plot(t, one, lw=0.6); ax[1, i].plot(t, m["K"] * L.model_rate(str(meta["element"]), int(exp.split("_wfi")[1][:2]), dict(m_f106=m["m_f106"], m_f129=m["m_f129"], m_f158=m["m_f158"], m_f184=m["m_f184"]), t, m["t_ref"], m["k"]), "r", lw=0.8); ax[1, i].set_xlabel("y - y0 (px)")
        fig.tight_layout(); fig.savefig(L.W + "geom/%s_stars.png" % exp, dpi=70)

if __name__ == "__main__":
    import time
    if sys.argv[1].endswith(".csv"):          # one worker for a whole list: waits for each frame, skips finished exposures
        for exp in pd.read_csv(sys.argv[1]).exposure:
            if os.path.exists(L.W + "geom/%s.csv" % exp): continue
            if not os.path.exists(L.frame_path(exp)):
                try: L.fetch_frame(exp)
                except Exception as e: print("FETCH FAILED", exp, repr(e)[:200], flush=True); continue
            try: run(exp)
            except Exception as e: print("FAILED", exp, repr(e)[:200], flush=True)
        print("GEOM LIST DONE", flush=True)
    else: run(sys.argv[1], int(sys.argv[sys.argv.index("--plot") + 1]) if "--plot" in sys.argv else 0)
