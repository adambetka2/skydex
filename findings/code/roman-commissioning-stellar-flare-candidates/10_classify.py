#!/usr/bin/env python
"""Classification of the survivors of every mode (rules V1-V3; not cuts) and candidate bookkeeping.

 V1 known variable within 1.5 arcsec in the local lists (LMC: OGLE-III/IV, MACHO, EROS-2, VSX, Gaia DR3 variables,
    SIMBAD, VMC, and the published Roman LMC periodic-variable catalogue; M13: Clement catalogue, Gaia variables)
 V2 Lomb-Scargle power >= 0.3 (periods 0.1 h to the series length) with the event window removed
 V3 catalogue centroid shift during the event >= 0.1 pix and >= 5 sigma
plus the population label and colours of each star from the transit search's target tables, and a name.

Usage: 10_classify.py   -> work/flare/results/classified_<mode>.csv, candidates.csv, pixvet_input.csv, known_input.csv
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, glob
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import flib as L
from astropy.timeseries import LombScargle

ROOT = L.ROOT; RES = L.RES_DIR


def sep_as(ra1, dec1, ra2, dec2):
    a1, d1, a2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    return np.degrees(2 * np.arcsin(np.sqrt(np.sin((d1 - d2) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((a1 - a2) / 2) ** 2))) * 3600


_lc = {}
def lcfile(ds, det, date):
    k = (ds, det, int(date))
    if k not in _lc:
        _lc.clear(); _lc[k] = dict(np.load(os.path.join(L.SEARCH_DIR, ds, f"{det}_d{int(date)}_lc.npz")))
    return _lc[k]


def ls_power(c):
    Z = lcfile(c.ds, c.det, c.date)
    j = np.flatnonzero(Z["sid"] == c.sid)
    if not len(j): return np.nan, np.nan
    y = L.to_mode(Z["r"][j[0]], c["mode"], Z["perm"]).astype("f8")
    ne = len(y); i = np.arange(ne)
    lo = int(max(0, np.floor(c.tp - c.th - 5))); hi = int(min(ne, np.ceil(c.tp + 6 * c.th) + 1))
    m = np.isfinite(y); m[lo:hi] = False
    if m.sum() < 50: return np.nan, np.nan
    t_h = (Z["mjd"] - Z["mjd"][0]) * 24.0
    if L.MODE_REV[c["mode"]]: t_h = t_h[-1] - t_h[::-1]
    if c["mode"] == "scr": t_h = np.arange(ne) * np.median(np.diff(t_h))
    T = t_h[-1] - t_h[0]
    f = np.linspace(1.0 / T, 10.0, 4000)
    p = LombScargle(t_h[m], y[m] - np.median(y[m])).power(f)
    k = int(np.argmax(p))
    return float(p[k]), float(1.0 / f[k])


def main():
    ext = pd.read_parquet(os.path.join(ROOT, "work", "lmcvar", "ext", "ext_all.parquet"))
    rl = []
    for f in sorted(glob.glob(os.path.join(ROOT, "work", "lmcvar", "catalogue", "periodic_*.csv"))):
        t = pd.read_csv(f, low_memory=False)
        if "ra" in t and "dec" in t: rl.append(t[["ra", "dec"]].assign(src=os.path.basename(f).replace(".csv", "")))
    rl = pd.concat(rl, ignore_index=True)
    mk = pd.read_csv(os.path.join(ROOT, "work", "m13", "ext", "known_all.csv"))
    pops = {}
    for ds in ("lmc", "m13", "s1092"):
        cols = ["det", "date", "sid", "pop", "parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "source_id", "mks", "rstar", "r_method", "col"]
        cols += [c for c in ("m_f062", "m_f087", "m_f106", "m_f129", "m_f146", "m_f158", "m_f184", "m_f213", "dpm", "dpm_sig", "r_arcmin") if True]
        t = pd.read_parquet(os.path.join(ROOT, "work", "exoplanet", "targets", f"{ds}.parquet"))
        pops[ds] = t[[c for c in cols if c in t.columns]]
    allc = []
    for mode in L.MODES:
        f = os.path.join(RES, f"survivors_{mode}.csv")
        if not os.path.exists(f): continue
        s = pd.read_csv(f)
        if not len(s):
            s.to_csv(os.path.join(RES, f"classified_{mode}.csv"), index=False); continue
        out = []
        for _, c in s.iterrows():
            r = c.to_dict()
            r["name"] = f"{c.ds}_{c.det}_d{int(c.date)}_{int(c.sid)}"
            p, per = ls_power(c); r["ls_power_out"] = p; r["ls_period_h"] = per
            r["V2_periodic"] = bool(np.isfinite(p) and p >= 0.3)
            if c.ds == "lmc":
                d = sep_as(c.ra, c.dec, ext.ra.values, ext.dec.values); m = d <= 1.5
                r["V1_known"] = "; ".join(f"{a} {v} P={q}" for a, v, q in zip(ext.cat[m], ext.vtype[m], ext.period[m])) if m.any() else ""
                d = sep_as(c.ra, c.dec, rl.ra.values, rl.dec.values); m = d <= 1.0
                r["in_roman_lmc_var"] = "; ".join(sorted(set(rl.src[m]))) if m.any() else ""
            elif c.ds == "m13":
                d = sep_as(c.ra, c.dec, mk.ra.values, mk.dec.values); m = d <= 1.5
                r["V1_known"] = "; ".join(f"{a} {b} {v}" for a, b, v in zip(mk.src[m], mk.name[m], mk.type[m])) if m.any() else ""
                r["in_roman_lmc_var"] = ""
            else:
                r["V1_known"] = ""; r["in_roman_lmc_var"] = ""
            cs = np.nanmax([abs(c.cdx) if np.isfinite(c.cdx) else 0, abs(c.cdy) if np.isfinite(c.cdy) else 0]); cg = np.nanmax([abs(c.cdx_sig) if np.isfinite(c.cdx_sig) else 0, abs(c.cdy_sig) if np.isfinite(c.cdy_sig) else 0])
            r["V3_centroid_fail"] = bool(cs >= 0.1 and cg >= 5)
            t = pops[c.ds]; q = t[(t.det == c.det) & (t.date == int(c.date)) & (t.sid == int(c.sid))]
            if len(q):
                for k in q.columns:
                    if k not in ("det", "date", "sid"): r["t_" + k] = q.iloc[0][k]
            out.append(r)
        o = pd.DataFrame(out)
        o["class"] = np.where(o.V1_known.astype(str).str.len() > 0, "known variable", np.where(o.in_roman_lmc_var.astype(str).str.len() > 0, "Roman periodic-variable catalogue",
                              np.where(o.V2_periodic, "periodic (V2)", "flare-shaped event")))
        o.to_csv(os.path.join(RES, f"classified_{mode}.csv"), index=False)
        print(f"{mode}: {len(o)} survivors;", o["class"].value_counts().to_dict(), "| by set:", o.groupby(["ds", "date"]).size().to_dict())
        allc.append(o)
    if allc:
        a = pd.concat(allc, ignore_index=True)
        real = a[a["mode"] == "real"]
        real.to_csv(os.path.join(RES, "candidates.csv"), index=False)
        # pixel verification: every real survivor that is not a known or periodic variable, and every control survivor of the same classes
        # (amendment 9: real survivors of every class are tested; control survivors only if classified flare-shaped)
        pv = a[(a["class"] == "flare-shaped event") | (a["mode"] == "real")][["name", "ds", "det", "date", "sid", "row", "tp_orig", "th", "mode", "ra", "dec", "mag"]]
        pv = pv[pv["mode"].isin(["real", "rev", "inv", "invrev"])].copy()
        pv["name"] = np.where(pv["mode"] == "real", pv["name"], pv["name"] + "_" + pv["mode"])
        pv.to_csv(os.path.join(RES, "pixvet_input.csv"), index=False)
        real[["name", "ra", "dec", "ds"]].to_csv(os.path.join(RES, "known_input.csv"), index=False)


if __name__ == "__main__":
    main()
