"""Assemble the Skydex entry of the Roman flare search from the result files of the search.
usage (from the project root, after make_assets.py): python skydex/flare/roman-commissioning-stellar-flare-candidates/make_entry.py
Every number in the entry is read here from a result file; the per-candidate remarks in NOTES are the only hand-written text
about individual stars and each states what was looked at."""
import os, json, glob, re
import numpy as np, pandas as pd, yaml

ID = "roman-commissioning-stellar-flare-candidates"
D = "skydex/flare/%s/" % ID; W = "work/flare/"; FIN = W + "final/"; R1 = W + "results/"; R2 = W + "results_v2/"
F = "findings/code/%s/" % ID; A = "findings/assets/%s/" % ID


def rd(f):
    return pd.read_csv(f) if os.path.exists(f) and os.path.getsize(f) > 5 else pd.DataFrame()


def n_(x):
    return "n/a" if not np.isfinite(x) else f"{int(round(x)):,}"


def sig(x, n=2):
    return "n/a" if not np.isfinite(x) else f"{x:.{n}g}"


def sci(x):
    if not np.isfinite(x): return "n/a"
    e = int(np.floor(np.log10(abs(x)))); return f"{x / 10 ** e:.1f}e{e}"


def bundle(name, files, head):
    """Concatenate small tables into one text file with '### <original name>' lines."""
    o = [head, ""]
    for label, f in files:
        if os.path.exists(f):
            o += ["### " + label, open(f).read().rstrip("\n"), ""]
    open(D + name, "w").write("\n".join(o) + "\n")


# ---------------------------------------------------------------- inputs
cat = pd.read_csv(FIN + "catalogue.csv")
cnt = pd.read_csv(FIN + "survivor_counts.csv")
ctrl = rd(FIN + "control_survivors.csv")
meta = json.load(open(D + "assets.json")); series = json.load(open(D + "plot_series.json"))
sh = pd.read_csv(R2 + "star_hours_by_pop.csv"); sh1 = pd.read_csv(R1 + "star_hours_by_pop.csv")
eff = pd.read_csv(R2 + "effective_star_hours.csv"); eff1 = pd.read_csv(R1 + "effective_star_hours.csv")
ed50 = pd.read_csv(R2 + "eff_ed50_by_mag.csv")
inj2 = pd.read_parquet(R2 + "injections_all.parquet", columns=["ds", "date", "rec", "A_inj", "th_s_inj", "sigma0"]); inj1 = pd.read_parquet(R1 + "injections_all.parquet", columns=["ds", "date", "rec", "A_inj", "th_s_inj", "sigma0"])
bb = pd.read_csv(R1 + "blackbody_band_fraction.csv", comment="#")
klog = pd.read_csv(W + "known/known_query_log.csv"); km = pd.read_csv(W + "known/known_matches.csv")
m13x = rd(FIN + "m13_crosscheck.csv")
notes = json.load(open(D + "notes.json")) if os.path.exists(D + "notes.json") else {}
NLC = int(sh.light_curves.sum()); SH = float(sh.star_hours.sum())
assert NLC == int(sh1.light_curves.sum()), "the two runs searched different numbers of light curves"
tA = cat[cat.tier == "A"].reset_index(drop=True); tB = cat[cat.tier == "B"].reset_index(drop=True); tC = cat[cat.tier == "C"].reset_index(drop=True)
NA, NB, NC = len(tA), len(tB), len(tC)


def cn(run, rule, mode, ds="all", date=-1):
    q = cnt[(cnt.run == run) & cnt.rule.str.startswith(rule) & (cnt["mode"] == mode) & (cnt.ds == ds) & (cnt.date == date)]
    return int(q.n.iloc[0]) if len(q) else 0


MODES = ["real", "inv", "rev", "invrev", "scr"]
MLAB = {"real": "real", "inv": "flux-inverted", "rev": "time-reversed", "invrev": "inverted and reversed", "scr": "time-scrambled"}
SETS = [("lmc", 1, "LMC, 2026-11-29/30 (F146, 21.2 h)"), ("lmc", 0, "LMC, 2026-11-17 (F146, 6.9 h)"), ("m13", 0, "M13, 2026-10-02 (F146, 17.6 h)"), ("m13", 1, "M13, 2026-11-04/05 (F146, 16.7 h)"), ("s1092", 0, "program 1092 field (F184, 15.7 h)")]


def count_table():
    o = ["| data set | rules | real | flux-inverted | time-reversed | inverted and reversed | time-scrambled |", "|---|---|---|---|---|---|---|"]
    for ds, date, lab in SETS + [("all", -1, "**all**")]:
        for run, rule, rl in (("v1", "frozen", "frozen before unblinding"), ("v1", "amended", "amendment 4"), ("v2", "amended", "amendments 4 and 6 (final)")):
            o.append(f"| {lab} | {rl} | " + " | ".join(str(cn(run, rule, m, ds, date)) for m in MODES) + " |")
    return "\n".join(o)


def cat_table(t):
    o = ["| designation | table name | band, AB mag | peak | t_half (min) | ED (s) | dchi2 | rise (exposures) | frozen / amended / final rules | pixel tests P1 to P5 |", "|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in t.iterrows():
        yn = lambda b: "yes" if bool(b) else "no"
        o.append(f"| {r.designation} | {r['name']} | {r.band} {r.mag_AB:.2f} | {100 * r.peak_frac_obs:.0f} % | {r.t_half_min:.1f} | {r.ED_sum_s:.0f} ± {r.e_ED_sum_s:.0f} | {r.dchi2:.0f} | {'' if not np.isfinite(r.get('rise_cad', np.nan)) else int(r.rise_cad)} | "
                 f"{yn(r.pass_v1_frozen)} / {yn(r.pass_v1_amended)} / {yn(r.pass_v2_amended)} | {' '.join(str(r.get(k, '?')).split(' ')[0] for k in ('P1', 'P2', 'P3', 'P4', 'P5'))} |")
    return "\n".join(o)


def stats_inj(inj):
    o = {}
    for (ds, date), g in inj.groupby(["ds", "date"]):
        o[(ds, int(date))] = (len(g), float(g.rec.mean()))
    return o


I1, I2 = stats_inj(inj1), stats_inj(inj2)


def big_flare_recovery(inj, ds, date):
    g = inj[(inj.ds == ds) & (inj.date == date) & (inj.A_inj / inj.sigma0 > 50)]
    o = []
    for lo, hi in ((2, 8), (8, 30), (30, 120)):
        q = g[(g.th_s_inj / 60 > lo) & (g.th_s_inj / 60 <= hi)]
        o.append((lo, hi, len(q), float(q.rec.mean()) if len(q) else np.nan))
    return o


def ed50_line(ds, date, lo, hi):
    q = ed50[(ed50.ds == ds) & (ed50.date == date) & (ed50.th_lo_min == lo) & (ed50.th_hi_min == hi)]
    return "; ".join(f"{r.mag_lo:.0f}-{r.mag_hi:.0f}: {'not reached' if not np.isfinite(r.ED50_s) else f'{r.ED50_s:.0f} s'} (plateau {r.plateau:.2f})" for _, r in q.iterrows())


# ---------------------------------------------------------------- supporting files copied or bundled into the draft directory
keepc = [k for k in cat.columns if k not in ("lum_band_per_pc2_erg_s",)]
cat[keepc].to_csv(D + "flare_catalogue.csv", index=False)
if len(ctrl): ctrl.to_csv(D + "control_survivors.csv", index=False)
cnt.to_csv(D + "survivor_counts.csv", index=False)
for src, dst in ((R2 + "star_hours_by_pop.csv", "star_hours_by_population.csv"), (R2 + "effective_star_hours.csv", "effective_star_hours_final.csv"), (R1 + "effective_star_hours.csv", "effective_star_hours_frozen.csv"),
                 (R2 + "eff_ed50_by_mag.csv", "completeness_ED50_by_magnitude_final.csv"), (R1 + "eff_ed50_by_mag.csv", "completeness_ED50_by_magnitude_frozen.csv"),
                 (R2 + "final_status.csv", "pixel_verdicts.csv"), (R1 + "blackbody_band_fraction.csv", "blackbody_band_fraction.csv"), (W + "ext/roman_filters/band_edges.csv", "roman_band_edges.csv"),
                 (W + "known/known_matches.csv", "known_matches.csv"), (W + "known/known_query_log.csv", "known_query_log.csv"), (FIN + "m13_crosscheck.csv", "m13_crosscheck.csv"), (FIN + "artefact_m13_wfi10_d1_2343.csv", "artefact_m13_wfi10_d1_2343.csv"), (FIN + "host_colour_percentiles.csv", "host_colour_percentiles.csv"),
                 (FIN + "latent_check.csv", "latent_check.csv"), (FIN + "latent_pixels.csv", "latent_pixels.csv"), (FIN + "latent_check.txt", "latent_check.txt")):
    if os.path.exists(src): open(D + dst, "w").write(open(src).read())
pv = pd.concat([rd(f) for f in sorted(glob.glob(W + "vet/pixvet_all*.csv"))], ignore_index=True)
pv.drop_duplicates("name", keep="last").to_csv(D + "pixel_measurements.csv", index=False)
bundle("cutflow_tables.txt", [("cutflow of the run frozen before unblinding (v1)", R1 + "cutflow.txt"), ("cutflow of the final run (v2: fit also seeded at the brightest point)", R2 + "cutflow.txt"),
                               ("comparison of the runs and rules; catalogue; control survivors", FIN + "final.txt")] +
       [("control-only threshold check " + os.path.basename(f), f) for f in sorted(glob.glob(W + "tune_controls_*.txt"))],
       "Cut-flow tables of the Roman flare search: events passing each cut, real against the four controls.")
bundle("efficiency_tables.txt", [("injection recovery, run frozen before unblinding (v1)", R1 + "efficiency.txt"), ("injection recovery, final run (v2)", R2 + "efficiency.txt")],
       "Injection and recovery: recovered fraction of injected template flares by amplitude, signal-to-noise and duration.")
bundle("rates.txt", [("rates, effective star-hours and expected numbers, final run (v2)", R2 + "rate_summary.txt"), ("the same for the run frozen before unblinding (v1)", R1 + "rate_summary.txt"),
                     ("star-hours by population and candidate physics, final run", R2 + "rate.txt")],
       "Flare rates, effective star-hours and the comparison with Davenport et al. 2012 (arXiv:1202.1902).")
bundle("known_checks.txt", [("Transient Name Server through the Fink mirror, with the control", W + "known/tns_mirror_check.txt"), ("Skydex position index, 30 arcsec, with the control", W + "known/skydex_index_check.txt"), ("Skydex by topic and by Roman program", W + "known/skydex_topic_check.txt"), ("extra catalogue queries for the program-1092 candidates", W + "known/extra/summary.txt"),
                            ("the X-ray source within 15 arcsec of m13_wfi11_d0_3973", W + "known/extra/xray_detail_m13_wfi11_d0_3973.txt"),
                            ("small-body search positive control (Ceres)", W + "known/sb_control.txt"), ("independent M13 search: cross-check", FIN + "m13_crosscheck.txt"),
                            ("pixel verdicts", R2 + "pixel_verdicts.txt")],
       "Known-object checks that are not tables, each with its control.")
bundle("survivor_tables.txt", [(f"{run} survivors, {lab}, mode {m}", (R1 if run == "v1" else R2) + pat % m) for run in ("v1", "v2") for lab, pat in (("frozen opposite-sign rule", "survivors_frozen_%s.csv"), ("amended rule", "survivors_%s.csv")) for m in MODES],
       "Every event that passes all cuts, per run, rule set and mode (real and the four controls), with all fitted quantities.")

# ---------------------------------------------------------------- text blocks
lead = (tA if NA else cat).iloc[0]
tot = {m: cn("v2", "amended", m) for m in MODES}; tot1 = {m: cn("v1", "frozen", m) for m in MODES}
ctrl_pix = ""
if len(ctrl) and "status" in ctrl:
    sent = ctrl[ctrl.status.notna()]
    ctrl_pix = (f"{len(sent)} control survivors classified as flare-shaped were put through the same pixel tests: {int(sent.status.astype(str).str.startswith('flare candidate').sum())} pass all five, "
                f"{int((sent.status == 'not verified at pixel level').sum())} fail at least one, {int(sent.status.astype(str).str.startswith('pixel test not').sum())} could not be tested")


def grp(lab_start):
    q = eff[eff.group.str.startswith(lab_start)]
    return q.iloc[0] if len(q) else None


def rate_lines():
    o = []
    for _, r in eff.iterrows():
        cols = [c for c in eff.columns if c.startswith("effh_A0.1000")]
        e10 = {c.split("_", 2)[2]: r[c] for c in cols}
        ul = {k: (3.0 / v if v > 0 else np.inf) for k, v in e10.items()}
        o.append(f"| {r.group} | {n_(r.light_curves)} | {n_(r.star_hours)} | {int(r.n_verified)} | {sig(r.rate, 2)} ({sig(r.rate_lo68, 2)} to {sig(r.rate_hi68, 2)}) | {sig(r.rate_ul95, 2)} | "
                 + " / ".join(f"{n_(e10[k])}" for k in e10) + " | " + " / ".join(sig(ul[k], 2) for k in ul) + (f" | {sig(r.n_expected_low, 2)} to {n_(r.n_expected_high)} |" if np.isfinite(r.n_expected_low) else " | not computed (the published rate is for field M dwarfs) |"))
    return "\n".join(["| population | light curves | star-hours | tier-A candidates | rate per star-hour (68 % Poisson) | 95 % upper limit | effective star-hours for a 10 % flare, t_half 2-8 / 8-30 / 30-120 min | 95 % upper limit on the rate of such flares | expected at the published rate (bracket) |",
                      "|---|---|---|---|---|---|---|---|---|"] + o)


def note(name):
    return notes.get(name, "")


lat = rd(FIN + "latent_check.csv"); latpix = rd(FIN + "latent_pixels.csv")


def latent_line(name):
    """Outcome of the latent-image and pointing-change test for one catalogue row, from 19_latent.py."""
    if not len(lat) or name not in set(lat["name"]): return " Latent-image test: NOT RUN."
    q = lat[lat["name"] == name].iloc[0]
    b6 = "none" if not np.isfinite(q.brightest_other_AB_within6) else f"AB {q.brightest_other_AB_within6:.1f}"
    s = (f" Latent-image test: {q.pointing}; at the onset: {q.onset}. Reference stars that lay on the star's pixels one and two exposures earlier, through {int(q.event_exposures_checked)} event exposures: brightest within 6 pixels {b6}, "
         f"within 40 pixels AB {q.brightest_other_AB_within40:.1f}; a latent equal to the peak excess of {q.peak_excess_nJy:,.0f} nJy would need a saturating star of AB {q.AB_of_star_whose_latent_equals_the_excess:.1f} on those pixels.")
    if len(latpix):
        g = latpix[(latpix["name"] == name) & (latpix.status == "ok")]
        if len(g):
            own = g[g.back == 0]; pre = g[g.back > 0]
            s += (f" Pixels read one and two exposures earlier at the star's position, from two exposures before the rise to the peak ({pre.exposure_k.nunique()} exposures): saturated pixels within 3 pixels in {int((pre.n_sat_r3 > 0).sum())} of {len(pre)} reads "
                  f"and within 6 pixels in {int((pre.n_sat_r6 > 0).sum())}; brightest pixel within 3 pixels {pre.max_pixel_r3_nJy.max():,.0f} nJy, against {own.max_pixel_r3_nJy.max():,.0f} nJy in the event exposures themselves.")
            nf = int((latpix[latpix["name"] == name].status != "ok").sum())
            if nf: s += f" {nf} reads failed."
    return s


def cand_block(t, title):
    if not len(t): return ""
    o = [f"**{title}**", ""]
    for _, r in t.iterrows():
        e = ""
        if np.isfinite(r.get("E_band_erg_at_d_assumed", np.nan)):
            e = f" At the assumed distance of {r.d_assumed_kpc:.1f} kpc the star has M({r.band}) = {r.M_band_AB_at_d_assumed:+.1f} AB and the event released {sci(r.E_band_erg_at_d_assumed)} erg inside the band."
        else:
            e = f" No distance: the energy inside the band is {sci(r.E_band_erg_per_kpc2)} erg times (d / 1 kpc) squared."
        col = "" if not np.isfinite(r.get("F062_F146", np.nan)) else f", F062 - F146 = {r.F062_F146:.2f}"
        o.append(f"- **{r.designation}** ({r['name']}; ICRS {r.ra:.6f} {r.dec:+.6f}; {r.band} {r.mag_AB:.2f} AB{col}; population label {r['pop']}). Peak at MJD {r.t_peak_mjd:.4f}, {100 * r.peak_frac_obs:.1f} % above the star "
                 f"({r.peak_frac_obs / r.sigma_frac:.0f} times the per-exposure scatter), t_half {r.t_half_min:.1f} min, equivalent duration {r.ED_sum_s:.0f} ± {r.e_ED_sum_s:.0f} s by direct summation ({r.ED_fit_s:.0f} s from the fitted template). "
                 f"Pixel tests: aperture signal-to-noise {r.get('snr_ap1.5', np.nan):.1f} / {r.get('snr_ap3', np.nan):.1f} / {r.get('snr_ap5', np.nan):.1f} (radii 1.5, 3, 5 pixels), excess {r.get('P1b_off', np.nan):.2f} ± {r.get('P1b_err', np.nan):.2f} pixel from the catalogue position "
                 f"({r.get('P1a_off', np.nan):.2f} ± {r.get('P1a_err', np.nan):.2f} from the star's own first-moment centroid), strongest comparison-star change {r.get('comp_snr_max', np.nan):.1f} sigma, known small bodies within 10 arcsec: {'' if not np.isfinite(r.get('sb_n', np.nan)) else int(r.sb_n)}.{e}{latent_line(r['name'])} {note(r['name'])}".rstrip())
    return "\n".join(o) + "\n"


json.dump(dict(NLC=NLC, SH=SH, NA=NA, NB=NB, NC=NC, tot=tot, tot1=tot1), open(D + "entry_numbers.json", "w"), indent=1)
exec(open(D + "entry_text.py").read())          # builds front (dict) and body (str) from the variables above
open(D + ID + ".md", "w").write("---\n" + yaml.safe_dump(front, sort_keys=False, allow_unicode=True, width=200) + "---\n\n" + body)
print("wrote", D + ID + ".md", len(body), "characters of body;", NA, "tier A,", NB, "tier B,", NC, "tier C")
