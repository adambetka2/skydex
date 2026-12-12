#!/usr/bin/env python
"""Cross-check against flare candidates found independently in program 1055 (M13) by the M13 time-series search
of the same project (its own pipeline; table work/m13/vet/vet_summary_flare.csv, read-only).  Not used for tuning:
run only after this search's M13 list was final.

For each of those events: is the star in this search's quality sample, was an event evaluated near that time, which
cuts did it pass, and what are the fitted parameters, in both runs (v1, v2).
Output: work/flare/final/m13_crosscheck.csv and .txt
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(ROOT, "work", "flare"); FIN = os.path.join(WORK, "final")
RUNS = {"v1": ("search", "results"), "v2": ("search_v2", "results_v2")}
out = []
def say(*x):
    s = " ".join(str(v) for v in x); print(s); out.append(s)


def main():
    os.makedirs(FIN, exist_ok=True)
    ext = pd.read_csv(os.path.join(ROOT, "work", "m13", "vet", "vet_summary_flare.csv"))
    rows = []
    for _, e in ext.iterrows():
        for run, (sd, rd) in RUNS.items():
            r = dict(ext_det=e.det, ext_date=int(e.date), ext_sid=int(e.sid), ext_ra=e.ra, ext_dec=e.dec, ext_mag=e.mag, ext_mjd_centre=e.mjd_centre, ext_width_exp=e.width_exp, run=run)
            stf = os.path.join(WORK, sd, "m13", f"{e.det}_d{int(e.date)}_stars.parquet")
            if not os.path.exists(stf):
                r["outcome"] = "set not processed"; rows.append(r); continue
            st = pd.read_parquet(stf)
            d = np.hypot((st.ra - e.ra) * np.cos(np.radians(e.dec)), st.dec - e.dec) * 3600
            j = int(np.argmin(d)); s = st.iloc[j]
            r.update(sid=int(s.sid), sep_arcsec=float(d.iloc[j]), mag=float(s.mag), sigma=float(s.sigma), qual=bool(s.qual), sig_ratio=float(s.get("sig_ratio", np.nan)), iso_frac=float(s.get("iso_frac", np.nan)))
            if d.iloc[j] > 0.2:
                r["outcome"] = "star not in the light-curve matrix"; rows.append(r); continue
            Z = np.load(os.path.join(WORK, sd, "m13", f"{e.det}_d{int(e.date)}_lc.npz")); mjd = Z["mjd"]
            ev = pd.read_parquet(os.path.join(WORK, rd, "evaluated_real.parquet"))
            ev = ev[(ev.ds == "m13") & (ev.det == e.det) & (ev.date == int(e.date)) & (ev.sid == int(s.sid))].copy()
            if not len(ev):
                r["outcome"] = "no event evaluated on this star (not triggered at S >= 6.5, or star fails F0)" if s.qual else "star fails the quality cut F0"; rows.append(r); continue
            ev["mjd_peak"] = np.interp(ev.tp_orig, np.arange(len(mjd)), mjd)
            ev["dt_h"] = (ev.mjd_peak - e.mjd_centre) * 24
            k = ev.iloc[int(np.argmin(np.abs(ev.dt_h)))]
            cad = float(np.median(np.diff(mjd)) * 86400)
            fails = [c for c in ("ok_F0", "ok_F1", "ok_F2", "ok_F3", "ok_F4", "ok_F5", "ok_F6", "ok_F7", "ok_F8") if c in k and not bool(k[c])]
            r.update(outcome="passes all cuts" if bool(k.pass_all) else "fails " + ",".join(f[3:] for f in fails), mjd_peak=float(k.mjd_peak), dt_peak_minus_ext_centre_h=float(k.dt_h), S=float(k.S), dchi2=float(k.dchi2),
                     peak_frac=float(k.a * k.sigma), t_half_min=float(k.th * cad / 60), ED_fit_s=float(1.827 * k.a * k.sigma * k.th * cad), dchi2_rev=float(k.dchi2_rev), dchi2_sym=float(k.dchi2_sym), n_run=float(k.n_run),
                     S_opp_else=float(k.S_opp_else), sig_ratio_out=float(k.get("sig_ratio_out", np.nan)))
            rows.append(r)
    o = pd.DataFrame(rows); o.to_csv(os.path.join(FIN, "m13_crosscheck.csv"), index=False)
    say("events of the independent M13 search against this search (matched by position):")
    say(o[[c for c in ("ext_det", "ext_date", "ext_sid", "ext_mag", "run", "sid", "sep_arcsec", "qual", "outcome", "S", "dchi2", "peak_frac", "t_half_min", "ED_fit_s", "mjd_peak", "dt_peak_minus_ext_centre_h") if c in o]].round(4).to_string(index=False))
    open(os.path.join(FIN, "m13_crosscheck.txt"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
