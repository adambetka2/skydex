"""Rule B2: feasibility numbers for program 1087 (single F146 band) from the diagnostics already on disk. No per-object excess list is made.  -> work/wd/fu/prog1087_feasibility.json"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import sys, json; sys.path.insert(0, "code/wd")
from wdlib import *
import pandas as pd, warnings
from wdexcess import *
warnings.simplefilter("ignore"); FU = "work/wd/fu"
def rs(x): x = np.asarray(x, float); x = x[np.isfinite(x)]; return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) > 2 else np.nan
Z = pd.read_parquet(W + "/calib_zp_cat.parquet"); z7 = Z[Z.prog == 1087]; zo = Z[(Z.prog != 1087) & (Z.filt == "f146") & (Z.level == "catalogue")]; own = z7[z7.level == "catalogue"]
res = dict(catalogues_on_disk=int(len(z7)), zero_point_level=z7.level.value_counts().to_dict(), own_zero_point=dict(n=len(own), median_corr=float(own["corr"].median()), min=float(own["corr"].min()), max=float(own["corr"].max()), rsd=rs(own["corr"]), n_beyond_0p15=int((own["corr"].abs() > 0.15).sum()), median_stars=float(own.n.median()), median_err=float(own.zp_err.median())),
           other_programs_f146=dict(n=len(zo), rsd_corr=rs(zo["corr"]), n_beyond_0p15=int((zo["corr"].abs() > 0.15).sum())))
S_ = pd.read_parquet(W + "/calib_zp_stars.parquet"); s7 = S_[S_.prog == 1087]; so = S_[(S_.prog != 1087) & (S_.filt == "f146")]
def within(s): g = s.groupby("key").dm_g.agg(["size", rs, "median"]); g = g[g["size"] >= 20]; return dict(catalogues=int(len(g)), median_within_catalogue_rsd=float(g["rs"].median()), p90_within_catalogue_rsd=float(g["rs"].quantile(0.9)), between_catalogue_rsd_of_medians=rs(g["median"]))
def slope(s):
    out = []
    for k, t in s[np.isfinite(s.dm_g) & np.isfinite(s.pred_g)].groupby("key"):
        if len(t) >= 30 and t.pred_g.max() - t.pred_g.min() > 1.5: out.append(np.polyfit(t.pred_g, t.dm_g - t.dm_g.median(), 1)[0])
    return dict(n=len(out), median_slope_mag_per_mag=float(np.median(out)) if out else None, rsd=rs(out) if out else None)
res["stars"] = dict(program_1087=dict(rows=int(len(s7)), **within(s7), magnitude_trend=slope(s7)), other_programs_f146=dict(rows=int(len(so)), **within(so), magnitude_trend=slope(so)))
E = pd.read_parquet(W + "/phot_exposure.parquet"); S = pd.read_csv(W + "/sample_parent.csv", low_memory=False)
if os.path.exists(W + "/sample_extra.csv"): S = pd.concat([S, pd.read_csv(W + "/sample_extra.csv")], ignore_index=True)
S = S.set_index("iwd")
def wdres(e):
    e = e[e.matched & e.flag_ok & (e.psf_flux > 0) & (e.n1 == 1)].copy(); pred = {}
    for i in e.iwd.unique():
        if i in S.index:
            w = S.loc[i].to_dict(); P0 = predict_one(w, {}, {}, gaia_fluxes(w), {}, {}, allow_fit=False); pred[i] = P0["pred"].get("f146", np.nan) if P0 else np.nan
    e["pred"] = e.iwd.map(pred); e = e[np.isfinite(e.pred) & (e.pred > 0)]; e["r_psf"] = -2.5 * np.log10(e.psf_flux / e.pred); e["r_ap8"] = -2.5 * np.log10(e.aper08_flux.clip(lower=1e-9) / e.pred); e["sn"] = e.psf_flux / e.psf_flux_err; b = e[e.sn > 20]
    return dict(rows=int(len(e)), white_dwarfs=int(e.iwd.nunique()), median_sn=float(e.sn.median()), frac_sn_above_10=float((e.sn > 10).mean()), n_sn_above_20=int(len(b)), median_stat_err_mag=float(np.median(1.0857 / e.sn)),
                psf_residual_median=float(b.r_psf.median()), psf_residual_rsd=rs(b.r_psf), aper08_residual_median=float(b.r_ap8.median()), aper08_residual_rsd=rs(b.r_ap8), aper08_over_psf_median=float(b.q08.median()), aper08_over_psf_rsd=rs(b.q08), fwhm_median=float(b.fwhm.median()), fwhm_rsd=rs(b.fwhm),
                frac_one_exposure=float((e.groupby("iwd").size() == 1).mean()), exptime_median=float(e.exptime.median()))
res["white_dwarfs_1087"] = wdres(E[E.prog == 1087]); res["white_dwarfs_other_f146"] = wdres(E[(E.prog != 1087) & (E.filt == "f146") & E.valid])
res["note"] = "the exposure table holds fluxes already multiplied by the catalogue correction; in program 1087 that correction is the group value for most catalogues (no own star table), so the residual scatter above is the scatter left after a program-wide correction"
T = pd.read_csv(W + "/wd_table_all.csv"); t7 = T[T.progs.astype(str).str.contains("1087")]; res["sample"] = dict(n=int(len(t7)), G_median=float(t7.G.median()), G_p10=float(t7.G.quantile(0.1)), G_p90=float(t7.G.quantile(0.9)), with_TeffH=int(t7.TeffH.notna().sum()))
json.dump(res, open(FU + "/prog1087_feasibility.json", "w"), indent=1); print(json.dumps(res, indent=1))
