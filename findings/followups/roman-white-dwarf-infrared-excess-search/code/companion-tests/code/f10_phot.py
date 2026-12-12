"""Rules F1-F3: Roman-only two-component fit, predictions for photometry not used in it, white dwarf temperature and radius with the red star removed.
usage: f10_phot.py <iwd>:<Teff>:<e_Teff>:<logg>:<mass>   (published spectroscopic values)  -> work/wd/fu/phot_<iwd>.json, phot_<iwd>.csv"""
import sys; sys.path.insert(0, "code/wd/fu")
from fumodel import *
from scipy.optimize import nnls
a = sys.argv[1].split(":"); i = int(a[0]); Tsp, eT, lg, mass = [float(x) for x in a[1:5]]; d, e, gaia, w = roman_data(i); av = float(np.nan_to_num(w.get("meanAV", 0.0))); seq = sequence(); bands = [b for b in ALLF if b in d]
dat = np.array([d[b] for b in bands]); sig = np.array([e[b] for b in bands]); OPT = ["FUV", "NUV", "uS", "gS", "rS", "iS", "zS", "gP", "rP", "iP", "zP", "yP", "BP", "G", "RP", "W1", "W2"]
def wdflux(T, band): return njy(LG, redden(LG, koester(T, lg), av), band.upper() if band.startswith("f") else band)
wv = np.array([wdflux(Tsp, b) for b in bands]); fits_ = []
for s in seq.itertuples():
    c = comp10(s); v = np.array([c[b] for b in bands]); x, rn = nnls(np.column_stack([wv, v]) / sig[:, None], dat / sig); fits_.append(dict(spt=s.spt, chi2=rn ** 2, S=x[0], D=x[1], Teff=s.Teff))
H0 = [float(o.split("=")[1]) for o in sys.argv[2:] if o.startswith("h0=")]      # amendment E3: single photosphere at its own best temperature as the alternative
wv0 = np.array([wdflux(H0[0], b) for b in bands]) if H0 else wv
x0, rn0 = nnls((wv0 / sig)[:, None], dat / sig); F = pd.DataFrame(fits_); best = F.loc[F.chi2.idxmin()]; ok = F[F.chi2 < best.chi2 + 4]
res = dict(iwd=i, h0_T=H0[0] if H0 else None, T_spec=Tsp, e_T_spec=eT, logg=lg, mass=mass, av=av, roman_only=dict(bands=bands, wd_only_chi2=float(rn0 ** 2), chi2=float(best.chi2), dof=len(bands) - 2, spt=best.spt, types_within_dchi2_4="%s to %s" % (ok.spt.iloc[0], ok.spt.iloc[-1]),
           dwarf_distance_pc=float(10 / np.sqrt(best.D)) if best.D > 0 else None, dwarf_Teff=float(best.Teff), wd_scale=float(best.S)))
def dwarf_pred(row, band):
    s = seq[seq.spt == row.spt].iloc[0]; c = comp10(s)
    if band in ("W1", "W2", "G", "BP", "RP"): return row.D * c[band], "empirical"
    # templates on disk cover 2600-3700 K; types outside (only in the spread over allowed types of the two weaker objects) use the nearest
    lam, f = btsettl(float(np.clip(s.Teff, 2600, 3700))); f = redden(lam, f, av); return row.D * c["f158"] * njy(lam, f, band) / njy(lam, f, "F158"), "BT-Settl"
rows = []; obs = observed(i) + [dict(band=b, survey="Gaia DR3", njy=gaia[b][0], err=gaia[b][1], note="") for b in gaia]
FLOOR = {"SDSS": 0.02, "Pan": 0.02, "Gaia": 0.01, "unWISE": 0.05, "CatWISE": 0.05, "AllWISE": 0.05, "GALEX": 0.10, "Legacy": 0.03}
for o in obs:
    b = o["band"]; fw = best.S * wdflux(Tsp, b); fd, how = dwarf_pred(best, b); alt = [r_.S * wdflux(Tsp, b) + dwarf_pred(r_, b)[0] for r_ in ok.itertuples()]; spread = 0.5 * (max(alt) - min(alt))
    ew = fw * (0.10 if b in ("FUV", "NUV") else 0.03); 
    if b in ("FUV", "NUV"): ew = np.hypot(ew, 0.5 * abs(best.S * (wdflux(Tsp + eT, b) - wdflux(Tsp - eT, b))))
    ed = fd * (0.15 if b in ("W1", "W2") else 0.25); fl = [v for k, v in FLOOR.items() if o["survey"].startswith(k)][0] * (1.5 if b == "uS" else 1.0); eo = np.hypot(o["err"], fl * o["njy"])
    z1 = (o["njy"] - fw - fd) / np.sqrt(eo ** 2 + ew ** 2 + ed ** 2 + spread ** 2); f0_ = x0[0] * wdflux(H0[0], b) if H0 else fw; z0 = (o["njy"] - f0_) / np.hypot(eo, f0_ * (0.10 if b in ("FUV", "NUV") else 0.03))
    verdict = "favours the red star" if abs(z1) < 2 and z0 > 3 else ("disfavours the red star" if abs(z1) > 3 and abs(z0) < 2 else "does not discriminate")
    rows.append(dict(band=b, survey=o["survey"], observed_njy=o["njy"], observed_err=eo, wd_njy=fw, dwarf_njy=fd, dwarf_from=how, predicted_njy=fw + fd, pred_err=float(np.sqrt(ew ** 2 + ed ** 2 + spread ** 2)), dwarf_fraction=fd / (fw + fd), z_with=z1, z_without=z0, verdict=verdict, note=o.get("note", "")))
P = pd.DataFrame(rows); P.to_csv(FU + "/phot_%d.csv" % i, index=False); res["prediction_test"] = dict(n=len(P), chi2_with=float((P.z_with ** 2).sum()), chi2_without=float((P.z_without ** 2).sum()), favours=int((P.verdict == "favours the red star").sum()), disfavours=int((P.verdict == "disfavours the red star").sum()))
print(P[["band", "survey", "observed_njy", "observed_err", "wd_njy", "dwarf_njy", "predicted_njy", "pred_err", "z_with", "z_without", "verdict"]].round(2).to_string())
# F3: temperature of the white dwarf from optical colours with the dwarf fixed and subtracted
def tfit(sel):
    q = P[P.band.isin(sel) & (P.survey.str.startswith("SDSS") | P.survey.str.startswith("Gaia") | P.survey.str.startswith("GALEX"))]
    if len(q) < 3: return None
    y = (q.observed_njy - q.dwarf_njy).values; s_ = np.hypot(np.hypot(q.observed_err, 0.02 * q.observed_njy), 0.25 * q.dwarf_njy).values; tg = np.exp(np.linspace(np.log(8000), np.log(60000), 240)); c2 = []; S_ = []
    for t in tg:
        m = np.array([wdflux(t, b) for b in q.band]); S = np.sum(m * y / s_ ** 2) / np.sum(m * m / s_ ** 2); c2.append(np.sum(((y - S * m) / s_) ** 2)); S_.append(S)
    c2 = np.array(c2); k = int(np.argmin(c2)); sc = max(1.0, c2[k] / max(len(q) - 2, 1)); inside = tg[c2 <= c2[k] + sc]
    return dict(bands=list(q.band + ":" + q.survey.str.split().str[0]), T=float(tg[k]), T_lo=float(inside.min()), T_hi=float(inside.max()), chi2=float(c2[k]), dof=len(q) - 2, scale=float(S_[k]), errors_scaled_by=float(np.sqrt(sc)))
res["T_optical"] = tfit(["uS", "gS", "rS", "iS", "zS", "BP", "G", "RP"]); res["T_optical_uv"] = tfit(["FUV", "NUV", "uS", "gS", "rS", "iS", "zS", "BP", "G", "RP"])
def tfit_nodwarf():
    q = P[P.band.isin(["uS", "gS", "rS", "iS", "zS", "BP", "G", "RP"]) & (P.survey.str.startswith("SDSS") | P.survey.str.startswith("Gaia"))]
    if len(q) < 3: return None
    y = q.observed_njy.values; s_ = np.hypot(q.observed_err, 0.02 * q.observed_njy).values; tg = np.exp(np.linspace(np.log(8000), np.log(60000), 240)); c2 = []
    for t in tg:
        m = np.array([wdflux(t, b) for b in q.band]); S = np.sum(m * y / s_ ** 2) / np.sum(m * m / s_ ** 2); c2.append(np.sum(((y - S * m) / s_) ** 2))
    k = int(np.argmin(c2)); return dict(T=float(tg[k]), chi2=float(c2[k]), dof=len(q) - 2)
res["T_optical_no_dwarf_subtracted"] = tfit_nodwarf()
plx, eplx = float(w["Plx"]), float(w["e_Plx"]); dist = 1000.0 / plx; Rsp = np.sqrt(6.674e-8 * mass * 1.989e33 / 10 ** lg) / RSUN
def radius(S): return float(np.sqrt(S) * dist * PC / RSUN)
res["radius"] = dict(parallax_mas=plx, e_parallax=eplx, distance_pc=dist, R_wd_roman_fit_Rsun=radius(best.S), R_wd_optical_fit_Rsun=radius(res["T_optical"]["scale"]) if res["T_optical"] else None, frac_err_from_parallax=eplx / plx, R_from_published_logg_mass_Rsun=float(Rsp),
                     distance_if_published_radius_pc=float(Rsp * RSUN / np.sqrt(best.S) / PC), dwarf_radius_ratio_to_sequence=float(np.sqrt(best.D) * dist / 10.0))
g = pd.read_csv(FU + "/raw/%d/gaia_row.csv" % i).iloc[0]; res["gaia"] = {k: (None if pd.isna(g[k]) else (g[k].item() if hasattr(g[k], "item") else g[k])) for k in ("ruwe", "astrometric_excess_noise", "astrometric_excess_noise_sig", "ipd_frac_multi_peak", "phot_bp_rp_excess_factor", "phot_variable_flag", "has_epoch_photometry", "non_single_star", "phot_g_n_obs", "phot_g_mean_flux_over_error")}
json.dump(res, open(FU + "/phot_%d.json" % i, "w"), indent=1, default=str); print(json.dumps({k: v for k, v in res.items() if k != "prediction_test"}, indent=1, default=str)[:3000]); print(res["prediction_test"])
