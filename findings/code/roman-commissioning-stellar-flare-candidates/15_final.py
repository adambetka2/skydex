#!/usr/bin/env python
"""Merge of the two runs of the flare search and the final tables.

Runs: v1 = the pipeline as frozen before unblinding (work/flare/results); v2 = the same with the fit also seeded
at the brightest point of the window (amendment 6, made after unblinding; work/flare/results_v2).  In each run the
survivors are listed under the frozen opposite-sign rule (amendment 3) and under the relative one (amendment 4,
made after unblinding).  The catalogue is the union of the real-mode survivors of the four variants, each row
flagged with the variants it passes; parameters are those of v2 where the event is in v2, else of v1.

  15_final.py --prep    -> work/flare/final/pixvet_input.csv (real survivors and flare-shaped control survivors of
                           both runs), known_input.csv, and work/flare/vet/pixvet_all.csv seeded with the events
                           already verified with the same fitted time
  15_final.py           -> work/flare/final/survivor_counts.csv, catalogue.csv, control_survivors.csv, final.txt
                           (needs 11_physics.py and 14_describe.py run for both runs after 12_verdict.py)
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, glob
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(ROOT, "work", "flare"); FIN = os.path.join(WORK, "final"); VET = os.path.join(WORK, "vet")
RUNS = {"v1": os.path.join(WORK, "results"), "v2": os.path.join(WORK, "results_v2")}
MODES = ("real", "inv", "rev", "invrev", "scr")
out = []
def say(*x):
    s = " ".join(str(v) for v in x); print(s); out.append(s)


def rd(f):
    return pd.read_csv(f) if os.path.exists(f) and os.path.getsize(f) > 5 else pd.DataFrame()


def key(d):
    md = d["mode"].astype(str) if "mode" in d else "real"
    return d.ds + "_" + d.det + "_d" + d.date.astype(int).astype(str) + "_" + d.sid.astype(int).astype(str) + np.where(md == "real", "", "_" + md)


def _hms(ra, dec):
    h = ra / 15.0; hh = int(h); mm = int((h - hh) * 60); ss = ((h - hh) * 60 - mm) * 60
    a = abs(dec); dd = int(a); dm = int((a - dd) * 60); ds = ((a - dd) * 60 - dm) * 60
    return "%02d%02d%05.2f%s%02d%02d%04.1f" % (hh, mm, int(ss * 100) / 100.0, "+" if dec >= 0 else "-", dd, dm, int(ds * 10) / 10.0)


def prep():
    os.makedirs(FIN, exist_ok=True)
    pin = []
    for run in ("v2", "v1"):
        d = rd(os.path.join(RUNS[run], "pixvet_input.csv"))
        if len(d): d["run"] = run; d["vname"] = key(d); pin.append(d)
    pin = pd.concat(pin, ignore_index=True)
    both = pin.groupby("vname").run.apply(lambda s: "+".join(sorted(set(s)))).rename("runs")
    pin = pin.drop_duplicates("vname").merge(both, on="vname")
    pin = pin.sort_values("mode", key=lambda m: (m != "real")).reset_index(drop=True)          # real events first
    prev = rd(os.path.join(FIN, "pixvet_input.csv"))                                           # list used by the previous call
    pin.to_csv(os.path.join(FIN, "pixvet_input.csv"), index=False)
    say(f"pixel verification list: {len(pin)} events ({(pin['mode'] == 'real').sum()} real, {(pin['mode'] != 'real').sum()} control); by runs: {pin.runs.value_counts().to_dict()}")
    # events already verified: keep if the fitted time used then agrees with the one in the list (2 cadences, or half t_half)
    tabs = sorted(glob.glob(os.path.join(VET, "pixvet_all*.csv")))
    # lists that earlier pixel-test calls were given (the extra list of amendment 9 and the previous to-do list included:
    # leaving them out made a call of 04:27Z drop the rows of two tested real events, which were then tested again)
    old_in = pd.concat([rd(f) for f in sorted(glob.glob(os.path.join(VET, "pixvet_input_v1*.csv")))] + [prev, rd(os.path.join(FIN, "pixvet_extra.csv")), rd(os.path.join(FIN, "pixvet_todo.csv"))], ignore_index=True)
    done = pd.concat([rd(os.path.join(VET, f)) for f in ("pixvet_first3.csv", "pixvet_p0.csv", "pixvet_p1.csv")] + [rd(f) for f in tabs], ignore_index=True)
    done = done[~done.status.astype(str).str.startswith("ERROR")].drop_duplicates("name", keep="last")
    keep = []
    if len(old_in):
        old_in["vname"] = key(old_in); old_in = old_in.drop_duplicates("vname", keep="last").set_index("vname")
    for _, r in pin.iterrows():
        if r.vname in set(done.name) and len(old_in) and r.vname in old_in.index:
            o = old_in.loc[r.vname]
            if abs(o.tp_orig - r.tp_orig) <= max(2.0, 0.5 * r.th) and 0.5 <= o.th / r.th <= 2.0: keep.append(r.vname)
    seed = done[done.name.isin(keep)]
    for f in tabs: os.remove(f)
    seed.to_csv(os.path.join(VET, "pixvet_all.csv"), index=False)        # 07_pixvet.py --table pixvet_all.csv skips these and appends the rest
    pin[~pin.vname.isin(keep)].to_csv(os.path.join(FIN, "pixvet_todo.csv"), index=False)
    say(f"already verified with the same fitted time: {len(keep)}; to do: {len(pin) - len(keep)}")
    kin = pd.concat([rd(os.path.join(RUNS[r], "known_input.csv")) for r in ("v2", "v1")], ignore_index=True).drop_duplicates("name")
    kin.to_csv(os.path.join(FIN, "known_input.csv"), index=False)
    say(f"known-object check list: {len(kin)} positions")


def final():
    os.makedirs(FIN, exist_ok=True)
    rows = []; S = {}
    for run, res in RUNS.items():
        for rule, pat in (("frozen (amendment 3)", "survivors_frozen_%s.csv"), ("amended (amendment 4)", "survivors_%s.csv")):
            for m in MODES:
                d = rd(os.path.join(res, pat % m))
                if len(d): d["mode"] = m; d["vname"] = key(d)
                S[(run, rule, m)] = d
                for (ds, date), n in (d.groupby(["ds", "date"]).size().items() if len(d) else []):
                    rows.append(dict(run=run, rule=rule, mode=m, ds=ds, date=int(date), n=int(n)))
                rows.append(dict(run=run, rule=rule, mode=m, ds="all", date=-1, n=len(d)))
    cnt = pd.DataFrame(rows); cnt.to_csv(os.path.join(FIN, "survivor_counts.csv"), index=False)
    say("survivors of all cuts F0-F8, all data sets (run / rule against mode):")
    say(cnt[cnt.ds == "all"].pivot_table(index=["run", "rule"], columns="mode", values="n")[list(MODES)].astype(int).to_string())
    say("\nby data set and date:")
    say(cnt[cnt.ds != "all"].pivot_table(index=["run", "rule", "ds", "date"], columns="mode", values="n", fill_value=0).reindex(columns=list(MODES), fill_value=0).astype(int).to_string())
    # catalogue: union of real survivors
    st = pd.concat([rd(os.path.join(RUNS[r], "final_status.csv")) for r in ("v2",)], ignore_index=True)
    cats = {r: rd(os.path.join(RUNS[r], "flare_catalogue.csv")) for r in RUNS}
    desc = {r: rd(os.path.join(RUNS[r], "described_real.csv")) for r in RUNS}
    c = pd.concat([cats["v2"].assign(params_from="v2"), cats["v1"].assign(params_from="v1")], ignore_index=True).drop_duplicates("name").reset_index(drop=True)
    for run in RUNS:
        for rule, tag in (("frozen (amendment 3)", "frozen"), ("amended (amendment 4)", "amended")):
            d = S[(run, rule, "real")]
            c[f"pass_{run}_{tag}"] = c.name.isin(set(d.vname) if len(d) else set())
    dd = pd.concat([desc["v2"], desc["v1"]], ignore_index=True).drop_duplicates("name") if len(desc["v2"]) or len(desc["v1"]) else pd.DataFrame()
    if len(dd):
        c = c.merge(dd[["name", "rise_cad", "decay_cad", "n_ctrl_ge_inv", "n_ctrl_ge_rev", "n_ctrl_ge_invrev", "n_ctrl_ge_scr", "xdet_n"]], on="name", how="left")
    if len(st):
        c = c.drop(columns=[k for k in ("status", "status_note") if k in c]).merge(st[["name", "status", "status_note", "P1", "P2", "P3", "P4", "P5", "P1a_off", "P1a_err", "P1b_off", "P1b_err", "snr_ap1.5", "snr_ap3", "snr_ap5", "comp_snr_max", "sb_n", "sb_status", "n_ev"]], on="name", how="left")
        c["status"] = c.status.fillna("pixel test not run")
    # tiers: A passes P1-P5; B the excess is real by P2-P5 but significantly displaced from the catalogue star (P1 fail with a
    # centroid error <= 0.3 pix): an on-sky brightening next to the star, on an unresolved neighbour; C everything else
    def tier(r):
        if str(r.get("status", "")).startswith("flare candidate"): return "A"
        if str(r.get("P1")) == "fail" and all(str(r.get(k)).startswith("pass") for k in ("P2", "P3", "P4", "P5")) and r.get("P1b_err", 9) <= 0.3: return "B"
        return "C"
    c["tier"] = c.apply(tier, axis=1)
    # energies in the band: E = ED x L_band, with L_band = 4 pi d^2 f_nu dnu.  Distances are assumptions, not measurements:
    # the values adopted in the project's target tables (LMC distance modulus 18.48; M13 7.1 kpc), used for stars whose
    # population label is consistent with membership.  For every star the energy per kpc^2 is given as well.
    D_KPC = {"lmc": 10 ** ((18.48 + 5) / 5) / 1000.0, "m13": 7.1}
    memb = {"lmc": ("lmc_or_unknown",), "m13": ("m13_ms", "m13_evolved", "m13_nocolour")}
    c["d_assumed_kpc"] = [D_KPC[d] if d in D_KPC and str(p_) in memb[d] else np.nan for d, p_ in zip(c.ds, c["pop"])]
    c["L_band_erg_s_per_kpc2"] = c.lum_band_per_pc2_erg_s * 1e6
    c["E_band_erg_per_kpc2"] = c.ED_sum_s * c.L_band_erg_s_per_kpc2
    c["E_band_erg_at_d_assumed"] = c.E_band_erg_per_kpc2 * c.d_assumed_kpc ** 2
    c["L_band_erg_s_at_d_assumed"] = c.L_band_erg_s_per_kpc2 * c.d_assumed_kpc ** 2
    c["M_band_AB_at_d_assumed"] = c.mag_AB - 5 * np.log10(c.d_assumed_kpc * 100.0)
    c["designation"] = ["Roman J" + _hms(a, d) for a, d in zip(c.ra, c.dec)]
    # where each LMC-direction host sits in colour among the LMC field stars of the same brightness (+-0.5 mag in F146)
    tl = pd.read_parquet(os.path.join(ROOT, "work", "exoplanet", "targets", "lmc.parquet"), columns=["date", "pop", "m_f062", "m_f146"])
    tl = tl[(tl.date == 1) & (tl["pop"] == "lmc_or_unknown")].dropna(subset=["m_f062", "m_f146"]); tl["col"] = tl.m_f062 - tl.m_f146
    hc = []
    for _, r in c[c.ds == "lmc"].iterrows():
        q = tl[np.abs(tl.m_f146 - r.mag_AB) < 0.5].col.values
        if len(q) < 100 or not np.isfinite(r.get("F062_F146", np.nan)): continue
        pc = np.percentile(q, [5, 25, 50, 75, 95, 99])
        hc.append(dict(name=r["name"], mag_AB=r.mag_AB, F062_F146=r.F062_F146, n_field=len(q), percentile_of_star=100.0 * float((q < r.F062_F146).mean()),
                       field_p5=pc[0], field_p25=pc[1], field_p50=pc[2], field_p75=pc[3], field_p95=pc[4], field_p99=pc[5]))
    hc = pd.DataFrame(hc); hc.to_csv(os.path.join(FIN, "host_colour_percentiles.csv"), index=False)
    if len(hc): c = c.merge(hc[["name", "percentile_of_star"]].rename(columns={"percentile_of_star": "F062_F146_percentile_in_LMC_field"}), on="name", how="left")
    km = rd(os.path.join(WORK, "known", "known_matches.csv"))
    if len(km):
        c = c.merge(km[[k for k in km.columns if k not in ("ra", "dec", "simbad_30")]], on="name", how="left")
    c = c.sort_values("dchi2", ascending=False).reset_index(drop=True)
    c.to_csv(os.path.join(FIN, "catalogue.csv"), index=False)
    say(f"\ncatalogue: {len(c)} real-mode survivors in the union; status: {c.status.value_counts().to_dict() if 'status' in c else ''}")
    show = [k for k in ("name", "tier", "band", "mag_AB", "pop", "dchi2", "peak_frac_obs", "t_half_min", "ED_sum_s", "rise_cad", "pass_v1_frozen", "pass_v1_amended", "pass_v2_frozen", "pass_v2_amended", "status") if k in c]
    say(c[show].round(3).to_string(index=False))
    # control survivors with their pixel verdicts
    cs = []
    for (run, rule, m), d in S.items():
        if m != "real" and len(d): cs.append(d.assign(run=run, rule=rule))
    if cs:
        cs = pd.concat(cs, ignore_index=True)
        g = cs.groupby("vname").agg(mode=("mode", "first"), ds=("ds", "first"), det=("det", "first"), date=("date", "first"), sid=("sid", "first"), mag=("mag", "first"), dchi2=("dchi2", "max"), th=("th", "first"), a=("a", "first"), n_run=("n_run", "first"),
                                    variants=("run", lambda s: ""), ).reset_index()
        v = cs.assign(v=cs.run + " " + cs.rule.str.split(" ").str[0]).groupby("vname").v.apply(lambda s: "; ".join(sorted(set(s))))
        g["variants"] = g.vname.map(v)
        cl = pd.concat([rd(os.path.join(RUNS[r], f"classified_{m}.csv")).assign(mode=m) for r in ("v2", "v1") for m in MODES[1:]], ignore_index=True)
        if len(cl):
            cl["vname"] = key(cl); g = g.merge(cl.drop_duplicates("vname")[["vname", "class"]], on="vname", how="left")
        if len(st): g = g.merge(st[["name", "status", "status_note"]].rename(columns={"name": "vname"}), on="vname", how="left")
        say(f"\ncontrol survivors in the union: {len(g)}; by mode {g['mode'].value_counts().to_dict()}")
        if "status" in g:
            say("pixel verdicts of control survivors (flare-shaped ones were sent to the pixel test):")
            lab = np.where(g["mode"] == "scr", "not testable (a scrambled light curve has no time order to test in the images)",
                           np.where(g["class"].astype(str) != "flare-shaped event", "not sent to the pixel test (classified periodic or known variable)", "not tested (queue stopped before this event; inverted modes were last)"))
            g["status"] = g.status.where(g.status.notna(), pd.Series(lab, index=g.index))
            say(g.groupby(["mode", "status"]).size().to_string())
        g.sort_values(["mode", "dchi2"], ascending=[True, False]).to_csv(os.path.join(FIN, "control_survivors.csv"), index=False)
        # rank of every catalogue row against the control survivors of the same data set and date, counted in the union of
        # both runs and both rule sets (the per-run counts of 14_describe.py are replaced: a control event that passes in
        # the frozen run and not in the final one still counts against the real event)
        for m in MODES[1:]:
            gm = g[g["mode"] == m]
            c[f"n_ctrl_ge_{m}"] = [int(((gm.ds == r.ds) & (gm.date == r.date) & (gm.dchi2 >= r.dchi2)).sum()) for r in c.itertuples()]
        c.to_csv(os.path.join(FIN, "catalogue.csv"), index=False)
        say("\nreal events with no control survivor (any run, any rule) of the same data set and date at least as strong: "
            + ", ".join(c[(c[[f"n_ctrl_ge_{m}" for m in MODES[1:]]].sum(axis=1) == 0)].name))
        say("tier-A events and the control survivors at least as strong (inv / rev / invrev / scr): "
            + "; ".join(f"{r.name} {r.n_ctrl_ge_inv}/{r.n_ctrl_ge_rev}/{r.n_ctrl_ge_invrev}/{r.n_ctrl_ge_scr}" for r in c[c.tier == "A"].itertuples()))
    open(os.path.join(FIN, "final.txt"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    prep() if "--prep" in sys.argv else final()
