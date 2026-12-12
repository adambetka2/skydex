#!/usr/bin/env python
"""Physical quantities for the flare candidates, the searched star-hours by population, and the flare rate.

Inputs : work/flare/results/candidates.csv (10_classify.py), work/flare/search/<ds>/*_stars.parquet and .done,
         the transit search's target tables (population labels, Gaia astrometry, Roman colours),
         work/flare/results/final_status.csv if present (name, status) with the outcome of the pixel verification.
Outputs: work/flare/results/flare_catalogue.csv, star_hours_by_pop.csv, rate.txt

Equivalent duration  ED = integral of (F - F_quiet)/F_quiet dt.  Two estimates: from the fitted template
(1.827 x peak x t_half, the integral of the Davenport et al. 2014 shape) and by direct summation of the residuals
above the fitted baseline from 5 cadences before the fitted onset to t_peak + 6 t_half.
Energy in the band  E = ED x 4 pi d^2 x f_nu x dnu, with f_nu = 3631 Jy x 10^(-0.4 m_AB) taken as constant
across the band (F146: 0.927-2.000 um; F184: 1.683-2.000 um; edges read from the Roman WFI technical page).
A bolometric energy needs the flare spectrum, which one filter does not give: the multiplier for a blackbody of a
given temperature is computed numerically (blackbody_band_fraction.csv) and the result quoted for 10,000 K only as
an illustration.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, glob, json
import numpy as np, pandas as pd
from scipy import stats, integrate, constants as K
sys.path.insert(0, os.path.dirname(__file__))
import flib as L

ROOT = L.ROOT; RES = L.RES_DIR
BAND = {"lmc": (0.927e-6, 2.000e-6, "F146"), "m13": (0.927e-6, 2.000e-6, "F146"), "s1092": (1.683e-6, 2.000e-6, "F184")}
PC_CM = 3.0856775814913673e18
out = []
def say(*x):
    s = " ".join(str(v) for v in x); print(s); out.append(s)


def bb_frac(T, l1, l2):
    x1 = K.h * K.c / (l2 * K.k * T); x2 = K.h * K.c / (l1 * K.k * T)
    return integrate.quad(lambda x: x ** 3 / np.expm1(x), x1, x2)[0] / (np.pi ** 4 / 15)


def pois(n, cl=0.6827):
    """Central Poisson interval (Garwood) for n counts."""
    a = 1 - cl
    lo = 0.0 if n == 0 else stats.chi2.ppf(a / 2, 2 * n) / 2
    hi = stats.chi2.ppf(1 - a / 2, 2 * n + 2) / 2
    return lo, hi


def pops():
    P = {}
    for ds in ("lmc", "m13", "s1092"):
        t = pd.read_parquet(os.path.join(ROOT, "work", "exoplanet", "targets", f"{ds}.parquet"))
        keep = [c for c in ("det", "date", "sid", "pop", "parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "source_id", "mks", "rstar", "r_method", "col",
                            "m_f062", "m_f087", "m_f106", "m_f129", "m_f146", "m_f158", "m_f184", "m_f213", "dpm", "dpm_sig", "r_arcmin", "teff_gspphot", "distance_gspphot") if c in t.columns]
        P[ds] = t[keep]
    return P


def star_hours(P):
    rows = []
    for f in sorted(glob.glob(os.path.join(L.SEARCH_DIR, "*", "*.done"))):
        j = json.load(open(f)); ds, det, date = j["ds"], j["det"], int(j["date"])
        st = pd.read_parquet(f.replace(".done", "_stars.parquet"))
        st = st[st.qual].merge(P[ds][(P[ds].det == det) & (P[ds].date == date)][["sid", "pop"] + [c for c in ("m_f062", "m_f146", "bp_rp", "parallax", "parallax_error") if c in P[ds]]], on="sid", how="left")
        st["pop"] = st["pop"].fillna("not in target table")
        for pop, g in st.groupby("pop"):
            rows.append(dict(ds=ds, det=det, date=date, pop=pop, n=len(g), span_h=j["span_h"], star_hours=len(g) * j["span_h"], mag_med=float(g.mag.median()), sigma_med=float(g.sigma.median())))
    return pd.DataFrame(rows)


def main():
    P = pops()
    sh = star_hours(P)
    g = sh.groupby(["ds", "date", "pop"]).agg(light_curves=("n", "sum"), span_h=("span_h", "median"), star_hours=("star_hours", "sum"), mag_med=("mag_med", "median"), sigma_med=("sigma_med", "median")).reset_index()
    g.to_csv(os.path.join(RES, "star_hours_by_pop.csv"), index=False)
    say("light curves searched (quality stars) and star-hours by population:"); say(g.round(4).to_string(index=False))
    say(f"total {int(g.light_curves.sum())} light curves, {g.star_hours.sum():.5g} star-hours")
    cf = os.path.join(RES, "candidates.csv")
    c = pd.read_csv(cf) if os.path.exists(cf) and os.path.getsize(cf) > 5 else pd.DataFrame()
    stf = os.path.join(RES, "final_status.csv")
    if len(c) and os.path.exists(stf):
        c = c.merge(pd.read_csv(stf)[["name", "status", "status_note"]], on="name", how="left")
    rows = []
    lcs = {}
    for _, e in c.iterrows():
        k = (e.ds, e.det, int(e.date))
        if k not in lcs:
            lcs.clear(); lcs[k] = dict(np.load(os.path.join(L.SEARCH_DIR, e.ds, f"{e.det}_d{int(e.date)}_lc.npz")))
        Z = lcs[k]; j = np.flatnonzero(Z["sid"] == e.sid)[0]
        r = Z["r"][j].astype("f8"); mjd = Z["mjd"]; t_s = (mjd - mjd[0]) * 86400.0; cad = float(np.median(np.diff(t_s)))
        A = e.a * e.sigma; th_s = e.th * cad
        ed_fit = L.TMPL_INT * A * th_s
        i = np.arange(len(r)); lo = int(max(0, np.floor(e.tp - e.th - 5))); hi = int(min(len(r), np.ceil(e.tp + 6 * e.th) + 1))
        base = (e.b0 + e.b1 * (i - e.tp)) * e.sigma if np.isfinite(e.b0) else 0.0
        y = r - base; w = np.isfinite(y[lo:hi])
        ed_sum = float(np.nansum(y[lo:hi]) * cad) if w.any() else np.nan
        e_ed_sum = float(e.sigma * cad * np.sqrt(w.sum()))
        pk = float(np.nanmax(y[lo:hi])) if w.any() else np.nan
        l1, l2, band = BAND[e.ds]; dnu = K.c / l1 - K.c / l2
        fnu = 3631e-23 * 10 ** (-0.4 * e.mag)                       # erg s-1 cm-2 Hz-1
        plx, eplx = e.get("t_parallax", np.nan), e.get("t_parallax_error", np.nan)
        d_pc = 1000.0 / plx if np.isfinite(plx) and np.isfinite(eplx) and plx / eplx > 5 else np.nan
        row = dict(name=e["name"], ds=e.ds, det=e.det, date=int(e.date), sid=int(e.sid), ra=e.ra, dec=e.dec, band=band, mag_AB=e.mag, pop=e.get("t_pop", ""), cls=e.get("class", ""),
                   status=e.get("status", ""), status_note=e.get("status_note", ""),
                   t_peak_mjd=float(np.interp(e.tp_orig, i, mjd)), S=e.S, dchi2=e.dchi2, peak_frac_fit=A, peak_frac_obs=pk, sigma_frac=e.sigma, t_half_min=th_s / 60.0,
                   ED_fit_s=ed_fit, ED_sum_s=ed_sum, e_ED_sum_s=e_ed_sum, dchi2_rev=e.dchi2_rev, dchi2_sym=e.dchi2_sym, n_run=e.n_run,
                   gaia_source=e.get("t_source_id", ""), gaia_G=e.get("t_phot_g_mean_mag", np.nan), gaia_bp_rp=e.get("t_bp_rp", np.nan), parallax=plx, parallax_error=eplx,
                   pmra=e.get("t_pmra", np.nan), pmdec=e.get("t_pmdec", np.nan), F062_F146=e.get("t_m_f062", np.nan) - e.get("t_m_f146", np.nan), F087_F146=e.get("t_m_f087", np.nan) - e.get("t_m_f146", np.nan),
                   F146_F213=e.get("t_m_f146", np.nan) - e.get("t_m_f213", np.nan), d_pc_parallax=d_pc, lum_band_per_pc2_erg_s=4 * np.pi * PC_CM ** 2 * fnu * dnu,
                   V1_known=e.get("V1_known", ""), ls_power_out=e.get("ls_power_out", np.nan))
        row["E_band_erg_parallax"] = ed_sum * row["lum_band_per_pc2_erg_s"] * d_pc ** 2 if np.isfinite(d_pc) else np.nan
        rows.append(row)
    cat = pd.DataFrame(rows)
    cat.to_csv(os.path.join(RES, "flare_catalogue.csv"), index=False)
    say(f"\ncandidates in flare_catalogue.csv: {len(cat)}")
    if len(cat): say(cat[["name", "mag_AB", "pop", "cls", "status", "peak_frac_obs", "t_half_min", "ED_fit_s", "ED_sum_s", "d_pc_parallax", "E_band_erg_parallax"]].round(4).to_string(index=False))
    say("\nblackbody fraction of bolometric flux inside the band (numerical): " + "; ".join(f"{T} K: F146 {bb_frac(T, 0.927e-6, 2e-6):.4f}, F184 {bb_frac(T, 1.683e-6, 2e-6):.5f}" for T in (6000, 10000, 20000)))
    open(os.path.join(RES, "rate.txt"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
