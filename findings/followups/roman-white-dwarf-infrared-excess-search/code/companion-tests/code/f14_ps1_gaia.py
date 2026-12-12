"""Rules T6 (Pan-STARRS DR2 detections) and T7 (Gaia DR3 variability indicators).  usage: f14_ps1_gaia.py <iwd> -> work/wd/fu/ps1_gaia_<iwd>.json"""
import sys; sys.path.insert(0, "code/wd/fu")
from fumodel import *
i = int(sys.argv[1]); R = FU + "/raw/%d" % i; res = dict(iwd=i); FN = {1: "g", 2: "r", 3: "i", 4: "z", 5: "y"}
try:
    D = pd.read_csv(R + "/ps1_detections.csv"); D = D[(D.psfFlux > 0) & (D.psfFluxErr > 0) & (D.psfQfPerfect > 0.95)].copy(); D["mag"] = -2.5 * np.log10(D.psfFlux / 3631.0); D["e"] = np.hypot(1.0857 * D.psfFluxErr / D.psfFlux, 0.02); per = {}
    for f, q in D.groupby("filterID"):
        if len(q) < 3: per[FN[f]] = dict(n=len(q)); continue
        w = 1 / q.e ** 2; m = (w * q.mag).sum() / w.sum(); c = float((((q.mag - m) / q.e) ** 2).sum()); per[FN[f]] = dict(n=len(q), mean_mag=float(m), red_chi2=c / (len(q) - 1), largest_deviation_mag=float((q.mag - m).abs().max()), largest_deviation_sigma=float(((q.mag - m) / q.e).abs().max()), rsd_mag=float(1.4826 * np.median(np.abs(q.mag - q.mag.median()))), mjd_min=float(q.obsTime.min()), mjd_max=float(q.obsTime.max()))
    nb = sum(1 for v in per.values() if v.get("red_chi2", 0) > 3); res["ps1"] = dict(per_band=per, n_detections=len(D), bands_with_red_chi2_above_3=nb, verdict="variable" if nb >= 2 else "not variable by the rule")
except Exception as ex: res["ps1"] = dict(failed=str(ex)[:200])
g = pd.read_csv(R + "/gaia_row.csv").iloc[0]; c = pd.read_csv(R + "/gaia_cone.csv"); c = c[(c.phot_g_mean_mag - g.phot_g_mean_mag).abs() <= 0.15]; px = np.sqrt(c.phot_g_n_obs) / c.phot_g_mean_flux_over_error; pt = float(np.sqrt(g.phot_g_n_obs) / g.phot_g_mean_flux_over_error)
res["gaia"] = dict(phot_variable_flag=str(g.phot_variable_flag), has_epoch_photometry=bool(g.has_epoch_photometry), G=float(g.phot_g_mean_mag), scatter_proxy=pt, comparison_n=len(c), comparison_median=float(px.median()), comparison_p99=float(px.quantile(0.99)), percentile_of_target=float((px < pt).mean() * 100), verdict="excess scatter" if pt > px.quantile(0.99) else "no excess scatter",
                   ruwe=float(g.ruwe), astrometric_excess_noise=float(g.astrometric_excess_noise), astrometric_excess_noise_sig=float(g.astrometric_excess_noise_sig), ipd_frac_multi_peak=float(g.ipd_frac_multi_peak), non_single_star=int(g.non_single_star))
json.dump(res, open(FU + "/ps1_gaia_%d.json" % i, "w"), indent=1); p = res["ps1"]; print(i, "PS1:", {k: (v["n"], round(v.get("red_chi2", np.nan), 2), round(v.get("largest_deviation_sigma", np.nan), 1)) for k, v in p.get("per_band", {}).items()}, p.get("verdict", p.get("failed")), "| Gaia:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in res["gaia"].items()})
