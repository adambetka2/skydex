"""Rules S2, S3 (with amendments E1, E4): is the red star of the Roman fit in the optical spectrum?
usage: f11_spec.py <label> <iwd> <spectrum file (DESI npz or SDSS spec FITS)> <Teff> <logg> [ratio_from=<target iwd>:<Teff>:<logg>] [inject]
-> work/wd/fu/spec_<label>.json, spec_<label>.npz (binned spectrum and models for the plot)"""
import sys; sys.path.insert(0, "code/wd/fu")
from fumodel import *
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
label, i, path, Tw, lg = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5]); opt = sys.argv[6:]; inject = "inject" in opt; rf = [o for o in opt if o.startswith("ratio_from=")]
# ---- spectrum (vacuum wavelengths, 1e-17 erg/s/cm2/A)
if path.endswith(".npz"):
    z = np.load(path, allow_pickle=True); lam = np.concatenate([z[a + "_wave"] for a in "BRZ"]); fl = np.concatenate([z[a + "_flux"] for a in "BRZ"]); iv = np.concatenate([z[a + "_ivar"] for a in "BRZ"]); mk = np.concatenate([z[a + "_mask"] for a in "BRZ"])
    ef = pd.read_csv(os.path.dirname(path) + "/desi_exp_fibermap.csv"); meta = dict(survey="DESI DR1 main bright", ident="targetid %s, tile %d, night %d, exposure %d" % (z["targetid"], ef.TILEID.iloc[0], ef.NIGHT.iloc[0], ef.EXPID.iloc[0]), mjd=float(ef.MJD.iloc[0]), exptime=float(ef.EXPTIME.sum()), n_exposures=len(ef), fwhm_A=1.8, red_limit=9700.0)
else:
    h = fits.open(path); t = h[1].data; lam = 10 ** t["loglam"].astype(float); fl = t["flux"].astype(float); iv = t["ivar"].astype(float); mk = t["and_mask"].astype(float); hd = h[0].header
    meta = dict(survey="SDSS " + os.path.basename(path), ident="plate-MJD-fibre %s-%s-%s" % (hd.get("PLATEID"), hd.get("MJD"), hd.get("FIBERID")), mjd=float(hd.get("MJD")), exptime=float(hd.get("EXPTIME", np.nan)), n_exposures=int(hd.get("NEXP", 0)), fwhm_A=3.5, red_limit=9200.0)
k = np.argsort(lam); lam, fl, iv, mk = lam[k], fl[k], iv[k], mk[k]; good = (iv > 0) & (mk == 0) & np.isfinite(fl); er = np.where(good, 1 / np.sqrt(np.maximum(iv, 1e-30)), np.inf)
from astropy.time import Time
meta["date"] = Time(meta["mjd"], format="mjd").isot[:16]; sn = np.where(good, fl / er, np.nan); meta["sn_median"] = float(np.nanmedian(sn)); meta["sn_7000_9000"] = float(np.nanmedian(sn[(lam > 7000) & (lam < 9000)])); meta["wave_range"] = [float(lam[good].min()), float(lam[good].max())]
# ---- models at the fluxes of the Roman-only fit
if rf:   # null control: dwarf at the TARGET's dwarf-to-white-dwarf flux ratio at F158
    a = rf[0].split("=")[1].split(":"); ft = roman_only_fit(int(a[0]), float(a[1]), float(a[2])); bt = ft["best"]; ratio = bt.f158_dwarf / (bt.S * wdflux(float(a[1]), float(a[2]), ft["av"], "F158"))
    f0 = roman_only_fit(i, Tw, lg); S = f0["wd_only"]["S"]; av = f0["av"]; Td = float(bt.Teff); f158 = ratio * S * wdflux(Tw, lg, av, "F158"); spt = bt.spt + " (target's type and flux ratio)"; own = dict(chi2_wd_only=f0["wd_only"]["chi2"], chi2_with_dwarf=float(f0["best"].chi2), n=len(f0["bands"]))
else:
    f0 = roman_only_fit(i, Tw, lg); b0 = f0["best"]; S = float(b0.S); av = f0["av"]; Td = float(b0.Teff); f158 = float(b0.f158_dwarf); spt = b0.spt; own = dict(chi2_wd_only=f0["wd_only"]["chi2"], chi2_with_dwarf=float(b0.chi2), n=len(f0["bands"]))
def on_grid(l, f, fwhm):
    step = np.median(np.diff(l)); g = gaussian_filter1d(f, fwhm / 2.3548 / step); return np.interp(lam, l, g)
Wm = on_grid(LG, redden(LG, koester(Tw, lg), av) * S, meta["fwhm_A"]) / 1e-17
def Mtemp(Teff):
    l, f = dwarf_spectrum_at_earth(Teff, f158, av); return on_grid(l, f, meta["fwhm_A"]) / 1e-17
Mm = Mtemp(Td)
if inject: fl = fl + (np.nansum(fl[good] * Wm[good] / er[good] ** 2) / np.nansum(Wm[good] ** 2 / er[good] ** 2)) * Mm     # beta_rel = 1 added on the spectrum's own scale
TELL = [(6860, 6960), (7570, 7720), (8100, 8370), (8900, 9200), (9300, 9700)]; HA = 6564.6
def window(l): 
    m = (l >= 6000) & (l <= meta["red_limit"]) & (np.abs(l - HA) > 40)
    for a, b in TELL: m &= ~((l >= a) & (l <= b))
    return m
def fit(l, f, e, W, M, use):
    A = np.column_stack([W, W * (l - 7500.0) / 1000.0, M])[use]; y = f[use]; s = e[use]; Aw = A / s[:, None]; cov = np.linalg.inv(Aw.T @ Aw); p = cov @ Aw.T @ (y / s); r = (y - A @ p) / s; c2 = float(r @ r); dof = use.sum() - 3; cov = cov * c2 / dof
    A0 = A[:, :2] / s[:, None]; p0 = np.linalg.lstsq(A0, y / s, rcond=None)[0]; c0 = float(np.sum((y / s - A0 @ p0) ** 2))
    beta = p[2]; eb = np.sqrt(cov[2, 2]); br = p[2] / p[0]; ebr = abs(br) * np.sqrt(cov[2, 2] / p[2] ** 2 + cov[0, 0] / p[0] ** 2 - 2 * cov[0, 2] / (p[0] * p[2])) if p[2] != 0 else np.sqrt(cov[2, 2]) / abs(p[0])
    return dict(a0=float(p[0]), a1_per_1000A=float(p[1]), beta_abs=float(beta), e_beta_abs=float(eb), beta_rel=float(br), e_beta_rel=float(ebr), chi2_raw=c2, dof=int(dof), error_scale=float(np.sqrt(c2 / dof)), dchi2_scaled_vs_no_red_star=float((c0 - c2) / (c2 / dof)), n_pix=int(use.sum())), p, p0
use = good & window(lam); R, p, p0 = fit(lam, fl, er, Wm, Mm, use); res = dict(label=label, iwd=i, T_wd=Tw, logg=lg, av=av, dwarf_type=spt, dwarf_Teff=Td, dwarf_f158_njy=float(f158), wd_scale=float(S), roman_fit=own, injected=inject, spectrum=meta, fit=R)
res["template_dependence"] = {"%+d K" % dT: {k_: v for k_, v in fit(lam, fl, er, Wm, Mtemp(Td + dT), use)[0].items() if k_ in ("beta_rel", "e_beta_rel", "dchi2_scaled_vs_no_red_star")} for dT in (-300, 300) if 2600 <= Td + dT <= 3700}
# ---- 10 A bins (robustness)
edges = np.arange(6000.0, meta["red_limit"] + 10, 10.0); idx = np.digitize(lam, edges) - 1; lb, fb, eb_, Wb, Mb = [], [], [], [], []
for j in range(len(edges) - 1):
    s = good & (idx == j)
    if s.sum() < 3: continue
    wgt = 1 / er[s] ** 2; lb.append(edges[j] + 5); fb.append(np.sum(fl[s] * wgt) / wgt.sum()); eb_.append(1 / np.sqrt(wgt.sum())); Wb.append(np.sum(Wm[s] * wgt) / wgt.sum()); Mb.append(np.sum(Mm[s] * wgt) / wgt.sum())
lb, fb, eb_, Wb, Mb = map(np.array, (lb, fb, eb_, Wb, Mb)); res["fit_10A_bins"] = fit(lb, fb, eb_, Wb, Mb, window(lb))[0]
# ---- H-alpha (S3): white dwarf model times a quadratic within +-40 A (core excluded from the local fit), excess within +-6 A
hw = good & (np.abs(lam - HA) <= 40); core = np.abs(lam - HA) <= 6
if hw.sum() > 20:
    tot = p[0] * Wm + p[1] * Wm * (lam - 7500.0) / 1000.0 + p[2] * Mm; x = (lam - HA) / 40.0; s = hw & ~core; A = np.column_stack([tot, tot * x, tot * x * x]); q = np.linalg.lstsq(A[s] / er[s][:, None], fl[s] / er[s], rcond=None)[0]; loc = A @ q; c = hw & core
    dl = np.gradient(lam); cont = np.interp(HA, lam[s], loc[s]); esc = np.sqrt(np.mean(((fl[s] - loc[s]) / er[s]) ** 2)); ew = float(np.sum((fl[c] - loc[c]) * dl[c]) / cont); eew = float(np.sqrt(np.sum((er[c] * esc * dl[c]) ** 2)) / cont)
    res["halpha"] = dict(excess_EW_A=ew, e_EW_A=eew, sigma=ew / eew, n_pix=int(c.sum()), local_error_scale=float(esc))
res["verdict"] = "shows it" if R["beta_rel"] / R["e_beta_rel"] >= 3 else ("excludes it" if (1 - R["beta_rel"]) / R["e_beta_rel"] >= 3 else "consistent, not decisive")
json.dump(res, open(FU + "/spec_%s.json" % label, "w"), indent=1, default=str)
# binned arrays for the figure (20 A)
e2 = np.arange(3700.0, meta["wave_range"][1], 20.0); i2 = np.digitize(lam, e2) - 1; B = []
for j in range(len(e2) - 1):
    s = good & (i2 == j)
    if s.sum() >= 3: wgt = 1 / er[s] ** 2; B.append((e2[j] + 10, np.sum(fl[s] * wgt) / wgt.sum(), 1 / np.sqrt(wgt.sum()), np.mean(Wm[s]), np.mean(Wm[s] * (lam[s] - 7500) / 1000), np.mean(Mm[s])))
B = np.array(B); np.savez(FU + "/spec_%s.npz" % label, bins=B, p=p, p0=p0, ha_lam=lam[hw] if hw.sum() > 20 else np.array([]), ha_flux=fl[hw] if hw.sum() > 20 else np.array([]), ha_err=er[hw] if hw.sum() > 20 else np.array([]), ha_model=loc[hw] if hw.sum() > 20 else np.array([]))
print(label, "| %s %s %s exp %.0f s | S/N %.1f (7000-9000: %.1f) | type %s | beta_rel %.3f +- %.3f (abs %.3f +- %.3f, a0 %.3f) | 10A: %.3f +- %.3f | dchi2 %.0f | Halpha EW %.2f +- %.2f A | %s" % (meta["survey"], meta["ident"], meta["date"], meta["exptime"], meta["sn_median"], meta["sn_7000_9000"], spt,
      R["beta_rel"], R["e_beta_rel"], R["beta_abs"], R["e_beta_abs"], R["a0"], res["fit_10A_bins"]["beta_rel"], res["fit_10A_bins"]["e_beta_rel"], R["dchi2_scaled_vs_no_red_star"], res.get("halpha", {}).get("excess_EW_A", np.nan), res.get("halpha", {}).get("e_EW_A", np.nan), res["verdict"]), "| template +-300 K:", res["template_dependence"])
