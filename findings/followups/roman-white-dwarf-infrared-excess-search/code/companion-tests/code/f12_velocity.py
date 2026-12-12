"""POST HOC (amendment E5a): velocities of the three components in one DESI exposure: emission line, white dwarf Balmer lines, red star's absorption spectrum.
usage: f12_velocity.py <label> <iwd> <desi npz> <Teff> <logg> [ratio_from=<iwd>:<T>:<logg>] [inject=<v km/s>:<beta>]  -> work/wd/fu/vel_<label>.json"""
import sys; sys.path.insert(0, "code/wd/fu")
from fumodel import *
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import curve_fit
CKM = 299792.458; label, i, path, Tw, lg = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5]); opt = sys.argv[6:]; rf = [o for o in opt if o.startswith("ratio_from=")]; inj = [o for o in opt if o.startswith("inject=")]
hdu = [o for o in opt if o.startswith("hdu=")]; half = [o for o in opt if o.startswith("ext=")]
if path.endswith(".npz"):
    z = np.load(path, allow_pickle=True); lam = np.concatenate([z[a + "_wave"] for a in "BRZ"]); fl = np.concatenate([z[a + "_flux"] for a in "BRZ"]); iv = np.concatenate([z[a + "_ivar"] for a in "BRZ"]); mk = np.concatenate([z[a + "_mask"] for a in "BRZ"]); FWHM0 = 1.8
else:   # SDSS spec file: coadd (HDU 1) or individual exposures (hdu=<blue index>,<red index>)
    from astropy.io import fits
    h = fits.open(path); L_ = []
    for n_ in ([1] if not hdu else [int(x) for x in hdu[0].split("=")[1].split(",")]):
        t = h[n_].data; nm = t.dtype.names; L_.append((10 ** t["loglam"].astype(float), t["flux"].astype(float), t["ivar"].astype(float), (t["and_mask"] if "and_mask" in nm else t["mask"]).astype(float)))
    lam, fl, iv, mk = [np.concatenate([x[j] for x in L_]) for j in range(4)]; FWHM0 = 3.3
k = np.argsort(lam); lam, fl, iv, mk = lam[k], fl[k], iv[k], mk[k]; good = (iv > 0) & (mk == 0) & np.isfinite(fl); er = np.where(good, 1 / np.sqrt(np.maximum(iv, 1e-30)), np.inf); FW = FWHM0
if rf:
    a = rf[0].split("=")[1].split(":"); ft = roman_only_fit(int(a[0]), float(a[1]), float(a[2])); bt = ft["best"]; ratio = bt.f158_dwarf / (bt.S * wdflux(float(a[1]), float(a[2]), ft["av"], "F158")); f0 = roman_only_fit(i, Tw, lg); S = f0["wd_only"]["S"]; av = f0["av"]; Td = float(bt.Teff); f158 = ratio * S * wdflux(Tw, lg, av, "F158")
else:
    f0 = roman_only_fit(i, Tw, lg); b0 = f0["best"]; S = float(b0.S); av = f0["av"]; Td = float(b0.Teff); f158 = float(b0.f158_dwarf)
wfine = gaussian_filter1d(redden(LG, koester(Tw, lg), av) * S, FW / 2.3548) / 1e-17; lt, ftm = dwarf_spectrum_at_earth(Td, f158, av); mfine = gaussian_filter1d(ftm, FW / 2.3548) / 1e-17
def Wv(v): return np.interp(lam / (1 + v / CKM), LG, wfine)
def Mv(v): return np.interp(lam / (1 + v / CKM), lt, mfine)
res = dict(label=label, iwd=i, post_hoc=True, model_checks=dict(koester_Hbeta_minimum_A=float(LG[(LG > 4855) & (LG < 4870)][np.argmin(koester(Tw, lg)[(LG > 4855) & (LG < 4870)])]), btsettl_NaI_minimum_A=float(lt[(lt > 8190) & (lt < 8202)][np.argmin(ftm[(lt > 8190) & (lt < 8202)])])))
if inj:
    vi, bi = [float(x) for x in inj[0].split("=")[1].split(":")]; a0 = np.nansum(fl[good] * Wv(0)[good] / er[good] ** 2) / np.nansum(Wv(0)[good] ** 2 / er[good] ** 2); fl = fl + a0 * bi * Mv(vi); res["injected"] = dict(v=vi, beta_rel=bi)
def parab(v, c2, scale):
    j = int(np.argmin(c2)); 
    if j < 2 or j > len(v) - 3: return float(v[j]), np.nan, float(c2[j])
    q = np.polyfit(v[j - 2:j + 3], c2[j - 2:j + 3], 2); v0 = -q[1] / (2 * q[0]); return float(v0), float(np.sqrt(scale / q[0])) if q[0] > 0 else np.nan, float(c2[j])
# (2) white dwarf: Balmer lines, local quadratic x shifted model
LINES = dict(Hbeta=4862.68, Hgamma=4341.68, Hdelta=4102.89, Hepsilon=3971.20); vg = np.arange(-800, 801, 10.0)
def wd_velocity(cut_core):
    c2 = np.zeros(len(vg)); npx = 0
    for nm, l0 in LINES.items():
        s = good & (np.abs(lam - l0) <= 60) & ((np.abs(lam - l0) > 5) if cut_core else True); x = (lam[s] - l0) / 60.0
        if s.sum() < 30: continue
        npx += s.sum()
        for jv, v in enumerate(vg):
            m = Wv(v)[s]; A = np.column_stack([m, m * x, m * x * x]) / er[s][:, None]; p = np.linalg.lstsq(A, fl[s] / er[s], rcond=None)[0]; c2[jv] += np.sum((fl[s] / er[s] - A @ p) ** 2)
    sc = c2.min() / max(npx - 12, 1); v0, ev, cm = parab(vg, c2, sc); return dict(v=v0, e_v=ev, chi2=cm, n_pix=int(npx), error_scale=float(np.sqrt(sc)))
res["white_dwarf"] = dict(all_pixels=wd_velocity(False), without_central_5A=wd_velocity(True))
# (3) red star: S2 fit against a velocity shift of the template
TELL = [(6860, 6960), (7570, 7720), (8100, 8370), (8900, 9200), (9300, 9700)]; HA = 6564.61; use = good & (lam >= 6000) & (lam <= min(9700.0, lam[good].max())) & (np.abs(lam - HA) > 40)
for a, b in TELL: use &= ~((lam >= a) & (lam <= b))
vm = np.arange(-600, 601, 20.0); c2 = []; bet = []; W0 = Wv(0)
for v in vm:
    A = np.column_stack([W0, W0 * (lam - 7500.0) / 1000.0, Mv(v)])[use] / er[use][:, None]; p = np.linalg.lstsq(A, fl[use] / er[use], rcond=None)[0]; c2.append(np.sum((fl[use] / er[use] - A @ p) ** 2)); bet.append(p[2] / p[0])
c2 = np.array(c2); sc = c2.min() / (use.sum() - 3); v0, ev, cm = parab(vm, c2, sc); res["red_star"] = dict(v=v0, e_v=ev, beta_rel_at_best=float(bet[int(np.argmin(c2))]), dchi2_scaled_best_vs_zero_velocity=float((c2[len(vm) // 2] - c2.min()) / sc), dchi2_scaled_range=float((c2.max() - c2.min()) / sc))
# (1) emission lines: Gaussian on the residual of a local fit (model x quadratic, +-40 A, central +-9 A left out of the local fit)
p_ = np.linalg.lstsq((np.column_stack([W0, W0 * (lam - 7500.0) / 1000.0, Mv(0)])[use]) / er[use][:, None], fl[use] / er[use], rcond=None)[0]; tot = p_[0] * W0 + p_[1] * W0 * (lam - 7500.0) / 1000.0 + p_[2] * Mv(0)
def emission(l0, base):
    hw = good & (np.abs(lam - l0) <= 40); s = hw & (np.abs(lam - l0) > 9); x = (lam - l0) / 40.0; A = np.column_stack([base, base * x, base * x * x]); q = np.linalg.lstsq(A[s] / er[s][:, None], fl[s] / er[s], rcond=None)[0]; loc = A @ q; esc = np.sqrt(np.mean(((fl[s] - loc[s]) / er[s]) ** 2))
    c = hw & (np.abs(lam - l0) <= 14); g = lambda l, a, mu, sg: a * np.exp(-0.5 * ((l - mu) / sg) ** 2)
    try:
        j = int(np.argmax(gaussian_filter1d(np.where(c, (fl - loc) / er, 0), 2))); pp, cv = curve_fit(g, lam[c], (fl - loc)[c], p0=[max((fl - loc)[j], 1e-3), float(np.clip(lam[j], l0 - 11, l0 + 11)), 1.5], sigma=er[c] * esc, absolute_sigma=True, bounds=([0, l0 - 12, 0.7], [np.inf, l0 + 12, 5.0])); e = np.sqrt(np.diag(cv))
        cont = float(np.interp(pp[1], lam[hw], loc[hw])); return dict(rest_A=l0, centre_A=float(pp[1]), v=float((pp[1] - l0) / l0 * CKM), e_v=float(e[1] / l0 * CKM), amplitude_over_error=float(pp[0] / e[0]), sigma_A=float(pp[2]), e_sigma_A=float(e[2]), EW_A=float(pp[0] * pp[2] * np.sqrt(2 * np.pi) / cont), fwhm_kms=float(2.3548 * pp[2] / l0 * CKM))
    except Exception as ex: return dict(rest_A=l0, failed=str(ex)[:100])
res["emission"] = dict(Halpha=emission(6564.61, tot), Hbeta=emission(4862.68, Wv(0)), Hgamma=emission(4341.68, Wv(0)))
vw = res["white_dwarf"]["without_central_5A"]["v"]; Wd = Wv(vw if np.isfinite(vw) else 0.0); totd = p_[0] * Wd + p_[1] * Wd * (lam - 7500.0) / 1000.0 + p_[2] * Mv(0)
res["emission_wd_at_its_velocity"] = dict(Halpha=emission(6564.61, totd), Hbeta=emission(4862.68, Wd), Hgamma=emission(4341.68, Wd))
res["continuum_fit"] = dict(a0=float(p_[0]), a1=float(p_[1]), beta=float(p_[2]), wd_njy_per_unit_at_6565=float(np.interp(6565.0, LG, wfine)), dwarf_at_6565=float(np.interp(6565.0, lt, mfine)))
json.dump(res, open(FU + "/vel_%s.json" % label, "w"), indent=1); print(json.dumps(res, indent=None)[:1800])
