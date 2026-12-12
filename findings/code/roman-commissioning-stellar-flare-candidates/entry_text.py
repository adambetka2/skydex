# Text of the entry.  Executed by make_entry.py, which defines every variable used here from the result files.
# (Kept apart from make_entry.py only so that the numbers and the wording can be read separately.)

PIX = 1.0 / 9.17                      # arcsec per pixel (from the catalogue's nearest-neighbour distances in both units)
desA = ", ".join(tA.designation) if NA else "none"
g_fg = grp("foreground dwarfs toward the LMC"); g_m13f = grp("field dwarfs toward M13"); g_m13 = grp("M13 main-sequence"); g_lmc = grp("LMC field"); g_92 = grp("program 1092")
ctl_final = ", ".join(f"{tot[m]} {MLAB[m]}" for m in MODES[1:]); ctl_frozen = ", ".join(f"{tot1[m]} {MLAB[m]}" for m in MODES[1:])
long_A = tA[tA.t_half_min > 30]; short_A = tA[tA.t_half_min <= 30]
lmcA = tA[tA.ds == "lmc"]; pA = tA[tA.ds == "s1092"]; mA = tA[tA.ds == "m13"]
m_x = mA[mA["name"] == "m13_wfi18_d1_5755"]; m_w = mA[mA["name"] != "m13_wfi18_d1_5755"]      # the flare found by two pipelines; other M13 candidates
assert len(m_x) == 1 and len(m_w) == 1 and len(long_A) == len(lmcA) == 3 and len(pA) == 2, "the text is written for 3 long LMC events, the two-pipeline M13 flare, one weak M13 event and two program-1092 events"
mw = m_w.iloc[0]
kdate = str(klog.utc.max())[:10]
big1 = big_flare_recovery(inj1, "lmc", 1); big2 = big_flare_recovery(inj2, "lmc", 1)
ninj1, ninj2 = len(inj1), len(inj2)
above = cat[(cat[[c for c in cat.columns if c.startswith("n_ctrl_ge_")]].fillna(0).sum(axis=1) == 0)]
above_A = above[above.tier == "A"]; above_notA = above[above.tier != "A"]
fg_h = float(g_fg.star_hours + g_m13f.star_hours); fg_n = int(g_fg.light_curves + g_m13f.light_curves)
E10 = lambda g, lab: float(g[f"effh_A0.1000_t_half {lab}"]); E20 = lambda g, lab: float(g[f"effh_A0.2000_t_half {lab}"]); E50 = lambda g, lab: float(g[f"effh_A0.5000_t_half {lab}"])
fg10 = E10(g_fg, "2-8 min") + E10(g_m13f, "2-8 min"); fg20 = E20(g_fg, "2-8 min") + E20(g_m13f, "2-8 min"); fg50 = E50(g_fg, "2-8 min") + E50(g_m13f, "2-8 min")
fg10b = E10(g_fg, "8-30 min") + E10(g_m13f, "8-30 min"); fg20b = E20(g_fg, "8-30 min") + E20(g_m13f, "8-30 min"); fg50b = E50(g_fg, "8-30 min") + E50(g_m13f, "8-30 min")
exp_lo = float(g_fg.n_expected_low + g_m13f.n_expected_low); exp_hi = float(g_fg.n_expected_high + g_m13f.n_expected_high)
bbr = bb.set_index("T_K")
art_txt = open(FIN + "artefact_m13_wfi10_d1_2343.csv").read()
art = pd.read_csv(FIN + "artefact_m13_wfi10_d1_2343.csv", comment="#")
art_dist = re.search(r"\), ([\d.]+) pixels from the star", art_txt).group(1)
a_pre = art[art.kind == "pre"]; a_sat = art[(art.hit_pixel_dq & 2) > 0]; a_jump = art[(art.hit_pixel_dq & 4) > 0]
assert len(a_sat) == 1 and len(a_jump) == 1 and int(a_jump.exposure.iloc[0]) == int(a_sat.exposure.iloc[0]) + 1
a_after = art[art.exposure > int(a_jump.exposure.iloc[0])]
cpu_h = {tag: sum(json.load(open(f))["seconds"] for f in glob.glob(W + f"{tag}/*/*.done")) / 3600.0 for tag in ("search", "search_v2")}
mm = lambda ds, pop: sh[(sh.ds == ds) & (sh["pop"] == pop)].mag_med
_rows = [r for _, r in cat.iterrows()]
same_star = [(a["name"], b["name"]) for i, a in enumerate(_rows) for b in _rows[i + 1:] if a.ds == b.ds and 3600.0 * np.hypot((a.ra - b.ra) * np.cos(np.radians(a.dec)), a.dec - b.dec) < 1.0]
assert len(same_star) == 0, same_star
below_A = tA[~tA["name"].isin(above["name"])]
below_txt = "; ".join(f"{r['name']} has {int(r.n_ctrl_ge_inv)} flux-inverted, {int(r.n_ctrl_ge_rev)} time-reversed, {int(r.n_ctrl_ge_invrev)} inverted and reversed and {int(r.n_ctrl_ge_scr)} scrambled control survivors of its data set with a dchi2 at least as large (counted over both runs)" for _, r in below_A.iterrows())
g_m13all = grp("all light curves toward M13")

SHORT = f"{NA} pixel-verified flare candidates in Roman near-infrared time series, with controls, completeness and rates"
assert len(SHORT) <= 120, len(SHORT)
CLAIM = (f"A search of {n_(NLC)} Roman WFI light curves ({sci(SH)} star-hours; F146 toward the LMC and M13, F184 in a parallel field) for brightenings with a fast rise and a slower decay finds {tot1['real']} events under rules frozen before any result was opened "
         f"({tot['real']} after two later amendments), no more than the control searches of inverted, reversed and scrambled light curves pass ({ctl_frozen}). {NA} events also pass five pixel-level tests and are flare candidates: {len(long_A)} hour-long events of {100 * long_A.peak_frac_obs.min():.0f} to {100 * long_A.peak_frac_obs.max():.0f} percent "
         f"on stars of the LMC field, one of {100 * m_x.peak_frac_obs.iloc[0]:.0f} percent toward M13 found independently by two pipelines, {len(pA)} in the program-1092 field, and one of {100 * mw.peak_frac_obs:.0f} percent lasting three exposures on an M13 main-sequence star, which is no stronger than control events of its night. No flare is verified on {n_(fg_n)} colour- or Gaia-selected foreground dwarfs in {n_(fg_h)} star-hours. Each event is a single-filter brightening and a candidate, not a confirmed flare.")
SUMMARY = [
    dict(label="searched", value=f"{n_(NLC)} light curves", dim=f"{sci(SH)} star-hours; three programs, five nights, cadence 1.4 to 5.4 min"),
    dict(label="pass the frozen rules", value=f"{tot1['real']} real events", dim=f"controls under the same rules: {ctl_frozen}; with the two amendments made after unblinding {tot['real']} real against {ctl_final}"),
    dict(label="pixel-verified", value=f"{NA} flare candidates", dim=f"pass tests P1 to P5 (on the star, two of three apertures, not one pixel, not moving, not shared); the other {NB + NC} are listed as not verified"),
    dict(label="long events", value=f"{len(long_A)} with t_half over 30 min", dim=f"LMC-field stars of F146 {long_A.mag_AB.min():.1f} to {long_A.mag_AB.max():.1f}; equivalent durations {long_A.ED_sum_s.min():.0f} to {long_A.ED_sum_s.max():.0f} s"),
    dict(label="foreground dwarfs", value=f"0 verified in {n_(fg_h)} star-hours", dim=f"{n_(fg_n)} light curves toward the LMC and M13; effective star-hours for a 10 % flare of a few minutes: {n_(fg10)}"),
    dict(label="detector events", value="look like flares", dim="the cleanest short flare-shaped light curve toward M13 is a cosmic-ray hit and a decaying pixel beside the star; see Evidence")]

# ---------------------------------------------------------------- latent-image test (19_latent.py)
latA = lat[lat["name"].isin(tA["name"])].set_index("name").loc[list(tA["name"])]
is_stare = latA.pointing.str.startswith("undithered")
safeA = latA[is_stare & latA.onset.str.startswith("no pointing change")]; visA = latA[is_stare & ~latA.onset.str.startswith("no pointing change")]; dithA = latA[~is_stare]
assert len(visA) == 1 and len(safeA) + len(visA) + len(dithA) == NA, "the latent-test text assumes one candidate at a visit start"
argA = pd.concat([visA, dithA])
lp = latpix[(latpix.status == "ok") & (latpix.back > 0) & latpix["name"].isin(argA.index)]
assert int(lp.n_sat_r6.max()) == 0 and int((latpix.status != "ok").sum()) == 0, "saturated pixels or failed reads in the latent test: rewrite the text"
lat_txt = open(FIN + "latent_check.txt").read()
_m = re.search(r"m13 date 1: real-mode triggers.*?median (\d+).*?" + str(int(visA.rise_start_exposure.iloc[0]) - 1) + r": ([\d/]+)", lat_txt)
vis_med, vis_counts = _m.group(1), _m.group(2)
_m = re.search(r"m13 date 1: (\d+) visit starts inside the series of (\d+) exposures.*?first three of a visit ([\d.]+); real: (\d+) of (\d+) triggers \(([\d.]+)\)", lat_txt)
vis_n, vis_ne, vis_chance, vis_real_n, vis_real_tot, vis_real_frac = _m.groups()
cadence = {(ds, date): json.load(open(W + f"search_v2/{ds}/wfi01_d{date}.done"))["cad"] for ds, date, _ in SETS}
th_exp = lambda r: r.t_half_min * 60.0 / cadence[(r.ds, int(r.date))]
argT = tA[tA["name"].isin(argA.index)]
lcs = pd.read_csv(D + "lightcurves.csv"); _l = lcs[lcs["name"] == visA.index[0]]; n_near_peak = int((_l.psf_flux_residual > 0.8 * _l.psf_flux_residual.max()).sum())
b6 = argA.brightest_other_AB_within6.dropna()
slowT = argT[[th_exp(r) >= 5 for _, r in argT.iterrows()]]; fastT = argT[[th_exp(r) < 5 for _, r in argT.iterrows()]]
assert len(fastT) == 1 and fastT["name"].iloc[0] == mw["name"] and fastT["name"].iloc[0] in dithA.index, "the latent text is written for one short event, in a dithered series"
fastL = latA.loc[mw["name"]]; _lf = lcs[lcs["name"] == mw["name"]].set_index("exposure").psf_flux_residual
kpf = int(_lf.loc[int(fastL.peak_exposure) - 1:int(fastL.peak_exposure) + 3].idxmax()); f_ev = [100 * float(_lf.loc[k]) for k in range(kpf - 2, kpf + 3)]
assert f_ev[0] < 1.0 and min(f_ev[1:4]) > 3.0 and f_ev[4] < 1.0, f_ev                         # before, three event exposures, after
_out = _lf.drop(range(kpf - 1, kpf + 2)); f_scat = 100 * 1.4826 * float((_out - _out.median()).abs().median()); f_npos = int((_out > 0.03).sum()); f_nneg = int((_out < -0.03).sum())
SUMMARY.insert(len(SUMMARY) - 1, dict(label="pointing at the onset", value=f"{len(safeA)} in a stare, {len(visA)} at a visit start, {len(dithA)} dithered",
               dim=f"latent images of saturated stars: the safe case for {len(safeA)} candidates; for the other {len(argA)} no saturated pixel or bright star on the star's pixels in the exposures before; {len(slowT)} of those are far slower than a latent, one is not; see Evidence"))
LATENT = (f"- **Latent images of saturated stars.** A star that saturates a pixel leaves a latent image on it in the next exposure (about 1.2e-4 of its flux, falling to about a fifth of that one exposure later, as measured by the project's transient search in program 1084): a fast rise and a decay wherever the pointing has just changed. "
          f"This test was added at 04:30 UT at the project's request, after the catalogue was closed; it removed nothing. `latent_check.csv` gives for every catalogue row the pointing around the onset, the brightest catalogued star that lay on the star's pixels one and two exposures earlier through the event, and the star whose latent would equal the peak excess; `latent_pixels.csv` gives pixel reads for the candidates. "
          f"The series differ: program 1092 and the second M13 night are undithered stares (the candidates there move by at most {latA[is_stare].step_pix_max_in_series.max():.2f} pixel between exposures), while both LMC nights and the first M13 night are dithered at every exposure by 1 to 3 pixels. "
          f"Outcome: {', '.join(safeA.index)} lie in the middle of a stare with no pointing change, visit start or gap, which is the safe case. {visA.index[0]} is in a stare with no pointing step (at most {visA.step_pix_max_in_window.iloc[0]:.2f} pixel), but its first brightened exposure is the first exposure of a new visit, after an idle of {visA.idle_s_max_in_window.iloc[0]:.0f} s where {visA.idle_s_median.iloc[0]:.0f} s is usual. "
          f"{', '.join(dithA.index)} are in a series dithered at every exposure, where the safe case cannot arise. For these {len(argA)} the case against a latent is measured, not given by the pointing. No pixel within 6 pixels of the star's position carries the saturation flag in any of the {len(lp)} reads of the one and two exposures before each exposure from two before the rise to the peak (the rest of each event was not read). "
          f"The brightest catalogued star on those pixels one and two exposures earlier, through {int(argA.event_exposures_checked.min())} to {int(argA.event_exposures_checked.max())} event exposures, is AB {b6.max():.1f} to {b6.min():.1f} for the events in dithered series and absent within 6 pixels for {visA.index[0]}, where a latent as large as the excess would need a star of AB {argA.AB_of_star_whose_latent_equals_the_excess.max():.1f} to {argA.AB_of_star_whose_latent_equals_the_excess.min():.1f}. "
          f"{len(slowT)} of these events are also slow: fitted t_half of {th_exp(argT[argT['name'] == visA.index[0]].iloc[0]):.0f} exposures for {visA.index[0]}, which stays within a fifth of its peak for {n_near_peak} exposures, and {min(th_exp(r) for _, r in argT[argT.ds == 'lmc'].iterrows()):.0f} exposures for the LMC ones, while a latent falls to a fifth after one. "
          f"{mw['name']} is not slow: its excess is {f_ev[1]:.1f}, {f_ev[2]:.1f} and {f_ev[3]:.1f} percent in three consecutive exposures and {f_ev[4]:.1f} percent in the next, with a dither step of about {fastL.step_pix_median:.1f} pixel before each. One latent would fade faster than that, but a short event in a dithered series is the case the project's rule calls unsafe, and for this candidate the test rests on the absence of saturated pixels and of bright catalogued stars alone. "
          f"At the visit start where {visA.index[0]} begins the number of triggers over all stars and detectors is ordinary ({vis_counts} in its first four exposures, against a median of {vis_med} per exposure), and over that night {vis_real_n} of {vis_real_tot} real-mode triggers ({100 * float(vis_real_frac):.1f} percent) peak in the first three exposures of a visit where {100 * float(vis_chance):.1f} percent is expected by chance. "
          f"What I cannot see is what the telescope did in the {visA.idle_s_max_in_window.iloc[0]:.0f} s before that visit. An onset in the first exposure of one of the {vis_n} visit starts among {vis_ne} exposures has a chance of about {100 * int(vis_n) / int(vis_ne):.0f} percent for a random time; that coincidence stays as a caveat on this candidate.")

# ---------------------------------------------------------------- pieces of the body that depend on the outcome
tested = ctrl[ctrl.status.astype(str).str.contains("flare candidate|not verified at pixel level|pixel test not possible")] if len(ctrl) and "status" in ctrl else ctrl.iloc[:0]
n_ctrl_tested = len(tested)
n_ctrl_pass = int(tested.status.astype(str).str.startswith("flare candidate").sum())
ctrl_pass_names = ", ".join(tested[tested.status.astype(str).str.startswith("flare candidate")].vname)
ctrl_by_mode = "; ".join(f"{MLAB[m]}: {int((tested['mode'] == m).sum())} tested, {int(((tested['mode'] == m) & tested.status.astype(str).str.startswith('flare candidate')).sum())} pass" for m in ("rev", "invrev", "inv"))
n_ctrl_flare_shaped = int(((ctrl['class'].astype(str) == "flare-shaped event") & (ctrl['mode'] != "scr")).sum()) if len(ctrl) else 0
n_real_tested = int((~cat.status.astype(str).str.startswith("pixel test not")).sum()); n_real_untestable = len(cat) - n_real_tested
x5755 = m13x[(m13x.ext_det == "wfi18") & (m13x.ext_sid == 5755)].set_index("run") if len(m13x) else pd.DataFrame()
xo = m13x[~((m13x.ext_det == "wfi18") & (m13x.ext_sid == 5755))] if len(m13x) else pd.DataFrame()
def xdesc(r):
    return f"{r.outcome}" + (f" (dchi2 {r.dchi2:.0f}, peak {100 * r.peak_frac:.0f} %, t_half {r.t_half_min:.1f} min, fitted equivalent duration {r.ED_fit_s:.0f} s, peak at MJD {r.mjd_peak:.4f})" if np.isfinite(r.get("dchi2", np.nan)) else "")
M13_NOTE = ("The M13 time-series search of the same project, a separate pipeline, found one flare in program 1055 on its own (star 5755 on wfi18, second night; it reported onset MJD 61348.9970, peak +38 percent, equivalent duration 670 ± 20 s). "
            "I had seen its name in a log of that search before writing the rules (no measurement read; the rules file says so), was given its parameters at 02:05 UT while this search was running, changed nothing because of it, and used it only as a cross-check after the M13 list was final. This search recovers it: with the frozen rules it " + xdesc(x5755.loc["v1"]) + "; with the final rules it " + xdesc(x5755.loc["v2"]) + ". It is carried below as detected independently by two pipelines. "
            + ("The same search had listed two weaker flare-like events, which this search does not keep: " + "; ".join(f"{r.ext_det} star {int(r.ext_sid)} (F146 {r.ext_mag:.1f}): {r.outcome.replace('fails ', 'fails cuts ')}" for _, r in xo[xo.run == "v2"].iterrows()) + " (cut names as in RULES.md)." if len(xo) else ""))
hc = rd(FIN + "host_colour_percentiles.csv")
hcA = hc[hc.name.isin(long_A["name"])] if len(hc) else hc
r_m13 = 60.0 * np.hypot((mA.ra - 250.4218) * np.cos(np.radians(36.4599)), mA.dec - 36.4599)      # arcmin from the centre adopted in the project's target table
lim3 = (long_A.P1b_off + 3 * long_A.P1b_err) * PIX
pl92 = lambda lo, hi: ed50[(ed50.ds == "s1092") & (ed50.th_lo_min == lo) & (ed50.th_hi_min == hi)].plateau
f146_10k = float(bbr.loc[10000, "bol_over_F146"]); f146_6k = float(bbr.loc[6000, "bol_over_F146"]); f146_20k = float(bbr.loc[20000, "bol_over_F146"]); f184_10k = float(bbr.loc[10000, "bol_over_F184"])
ul = lambda e: "no sensitivity" if e <= 0 else sig(3.0 / e, 2)
RATE_PUB = 2e-2
INFERRED = f"""- **Energies, and what they assume.** The energy inside the band is the equivalent duration times the star's luminosity in the band, L = 4 pi d^2 f_nu delta-nu, with f_nu from the AB magnitude taken as constant across the band (F146 0.927 to 2.000 micron, F184 1.683 to 2.000 micron; edges read from the Roman WFI technical page on 2026-12-12). Distances are assumptions and not measurements: the values adopted in the project's target tables, distance modulus 18.48 for stars labelled as LMC field and 7.1 kpc for M13 members; they were not fetched again for this entry. A bolometric energy needs the spectrum of the flare, which one filter does not give. For a blackbody the band holds {100 / f146_6k:.0f}, {100 / f146_10k:.1f} and {100 / f146_20k:.1f} percent of the total at 6,000, 10,000 and 20,000 K in F146 (multiply the band energy by {f146_6k:.1f}, {f146_10k:.1f}, {f146_20k:.0f}), and {100 / f184_10k:.2f} percent at 10,000 K in F184 (multiply by {f184_10k:.0f}); these fractions are my own numerical integrals and the temperature is an assumption.
- **The hour-long events toward the LMC.** The {len(long_A)} long events ({', '.join(long_A.designation)}) are on stars with F062 - F146 between {long_A.F062_F146.min():.2f} and {long_A.F062_F146.max():.2f}, redder than {hcA.percentile_of_star.min():.0f} to {hcA.percentile_of_star.max():.0f} percent of LMC-field stars of the same F146 magnitude (median colour {hcA.field_p50.median():.2f}), and too blue for the foreground M-dwarf selection. No Gaia DR3 source lies within 1 arcsec of them. If they are in the LMC they have M(F146) between {long_A.M_band_AB_at_d_assumed.min():+.1f} and {long_A.M_band_AB_at_d_assumed.max():+.1f} AB, which I take to be brighter than a main-sequence star of that colour (a judgment: no stellar model was fitted), and each event released {sci(long_A.E_band_erg_at_d_assumed.min())} to {sci(long_A.E_band_erg_at_d_assumed.max())} erg inside F146 alone. Flares that last hours are known from active close binaries with an evolved component, and that is the reading I find most natural; it is a judgment from colour, luminosity and duration, not a measurement. If instead they are foreground dwarfs the energies fall with the square of the distance (the table gives erg per kpc squared). The centroid test puts the source of each excess within {lim3.min():.2f} to {lim3.max():.2f} arcsec of the catalogue position (measured offset plus three times its error); it cannot tell the star from an unresolved companion.
- **Rate in the LMC field.** {int(g_lmc.n_verified)} verified events in {n_(g_lmc.star_hours)} star-hours of {n_(g_lmc.light_curves)} light curves: {sig(g_lmc.rate, 2)} per star-hour (68 percent Poisson interval {sig(g_lmc.rate_lo68, 2)} to {sig(g_lmc.rate_hi68, 2)}). This is a rate of events as large as the three found (peaks of {100 * long_A.peak_frac_obs.min():.0f} to {100 * long_A.peak_frac_obs.max():.0f} percent lasting more than an hour) among all stars that pass the quality cut; it is not corrected for completeness and is not a rate per active star.
- **M13 and the parallel field.** {int(g_m13.n_verified)} candidate among M13 main-sequence members in {n_(g_m13.star_hours)} star-hours ({sig(g_m13.rate, 2)} per star-hour, 68 percent interval {sig(g_m13.rate_lo68, 2)} to {sig(g_m13.rate_hi68, 2)}): the weak event {mw['name']}, which is no stronger than control events of its night, so this figure is better read as an upper bound ({sig(g_m13.rate_ul95, 2)} per star-hour at 95 percent) than as a rate. {int(g_92.n_verified)} in the program-1092 field in {n_(g_92.star_hours)} star-hours ({sig(g_92.rate, 2)} per star-hour, {sig(g_92.rate_lo68, 2)} to {sig(g_92.rate_hi68, 2)}). The {100 * m_x.peak_frac_obs.iloc[0]:.0f}-percent flare toward M13 is on a star without a population label; over all {n_(g_m13all.light_curves)} light curves toward M13 there are {int(g_m13all.n_verified)} candidates in {n_(g_m13all.star_hours)} star-hours ({sig(g_m13all.rate, 2)} per star-hour, {sig(g_m13all.rate_lo68, 2)} to {sig(g_m13all.rate_hi68, 2)}). The stars of the parallel field have one Roman band only, so their types are unknown; neither flaring star has a Gaia DR3, CatWISE or 2MASS counterpart. The program-1092 search recovers fewer than half of even the strongest injected flares (see Completeness), so its rate is a lower bound.
- **Foreground dwarfs: a null, and the published rate.** No verified flare on {n_(fg_n)} light curves of colour- or Gaia-selected foreground dwarfs ({n_(g_fg.light_curves)} toward the LMC, {n_(g_m13f.light_curves)} toward M13) in {n_(fg_h)} star-hours. The colour-selected stars are faint (median F146 {mm('lmc', 'fg_colour').min():.1f} to {mm('lmc', 'fg_colour').max():.1f} toward the LMC and {mm('m13', 'field_colour').min():.1f} to {mm('m13', 'field_colour').max():.1f} toward M13, by night; the Gaia-selected ones {min(mm('lmc', 'fg_gaia').min(), mm('m13', 'field_gaia').min()):.1f} to {max(mm('lmc', 'fg_gaia').max(), mm('m13', 'field_gaia').max()):.1f}) and the search needs a peak of several times the per-exposure scatter, so it is sensitive to flares of several percent and more: the effective star-hours are {n_(fg10)} for a 10 percent flare with t_half of 2 to 8 minutes, {n_(fg20)} for 20 percent and {n_(fg50)} for 50 percent ({n_(fg10b)}, {n_(fg20b)} and {n_(fg50b)} for t_half of 8 to 30 minutes). The 95 percent upper limits on the rate of such flares are therefore {ul(fg10)}, {ul(fg20)} and {ul(fg50)} per star-hour (2 to 8 minutes), each 3.0 divided by the effective star-hours. The published comparison is Davenport et al. 2012 (ApJ 748, 58; arXiv:1202.1902, read on 2026-12-12): "Flares in the J-band are predicted to be detected most frequently in spectral types from M4 to M6, with rates of ~ 2 x 10^-2 hr^-1", for an amplitude of 0.01 mag in J. If every one of these stars were such a dwarf, {RATE_PUB} x {n_(fg_h)} star-hours = {n_(exp_hi)} flares of 0.01 mag or more would have occurred during the observations; the number this search could have detected lies between {sig(exp_lo, 2)} (the same rate times the effective star-hours for a flare of exactly 0.01 mag) and that figure. The paper gives no J-band amplitude distribution, so the bracket cannot be narrowed from it, and the null does not contradict the published rate. What the null does say is that flares of 10 percent or more lasting a few minutes are at least {RATE_PUB / (3.0 / fg10):.0f} times rarer on these stars than the published rate of 0.01 mag flares on active mid-M dwarfs ({RATE_PUB} divided by the upper limit). The stars here were selected by colour or Gaia astrometry, not by activity or spectral type, and need not be active at all.
"""
n_frozen_A = int(tA.pass_v1_frozen.sum())
CONFIDENCE = f"""- **That the candidates are real brightenings on the star.** All {NA} appear at {tA['snr_ap3'].min():.0f} to {tA['snr_ap3'].max():.0f} sigma in the 3-pixel aperture and at 3 sigma or more in at least one other, are centred on the star, have a stellar profile in the difference image, and are not shared by comparison stars. This is computed, not judged. {len(above_A)} of them ({', '.join(above_A['name'])}) are also stronger than every control survivor of their data set in either run{('; ' + below_txt) if len(below_A) else ''}. The two weakest are {mw['name']} and s1092_wfi01_d0_1847. The first is three exposures of about {max(f_ev):.0f} percent on a star whose light curve has {f_npos} other single exposures above 3 percent and {f_nneg} below minus 3 percent (scatter {f_scat:.1f} percent); it joined the list late, after 04:39 UT, when the small-body query that had failed for it was repeated and came back empty, and it is the kind of event the control searches also produce. The second rests on two event exposures, with a bad pixel 5 pixels away. I hold both with less confidence than the others and would not rely on either without a second event.
- **That they are flares: a judgment from shape.** One filter cannot show the blue colour of a flare. The shapes (rise within one to ten exposures, decay several times longer) are those of flares; the alternatives I could not exclude are listed per object.
- **Rules changed after unblinding.** {n_frozen_A} of the {NA} candidates pass the rules exactly as frozen before unblinding; all {NA} pass the final rules. The counts under both are in the table. The pixel tests were given numbers after the first three pixel results had been seen and were amended three times after more had been seen (7, 8, 9); with the first centroid reference {int((tA.P1a_off > 0.3).sum())} of the {NA} would fail P1 (the first-moment centroid of a blended star is pulled by its neighbour), and both centroid figures are given for each.
- **Latent images.** {len(safeA)} candidates meet the project's safe case (middle of an undithered stare). {visA.index[0]} starts at the first exposure of a visit and {len(dithA)} candidates lie in series dithered at every exposure; for these {len(argA)} a latent is argued against by measurement (no saturated pixel or bright star on the star's pixels in the preceding exposures; for {len(slowT)} of them also events tens of exposures long) and not excluded by the pointing. For the short event {mw['name']} only the first argument holds. The unverified short events of the dithered series have no such protection.
- **The count as a whole is not evidence.** The real search does not find more events than the control searches. Nothing in this entry rests on the number of weak, short events.
- **Completeness is that of template flares.** Real flares with a slow second phase or several peaks are fitted less well than the injected shape; the program-1092 flare of 29 percent was flagged by the periodicity test for that reason.
"""
LEFT_OUT = f"""- **Programs 1054 and 1087** of the same release were not searched (too few exposures per flare in the first, mostly saturated stars in the second; the rules file says so before the search).
- **Stars outside the quality cut**: brighter than AB 16, with fewer than half of the exposures valid, saturated in more than a tenth of them, or within 20 pixels of a detector edge. The {n_(NLC)} light curves are those that pass.
- **Noisy and variable stars.** The quiet-star cut removes stars whose scatter is more than twice that of stars of the same brightness, and events on stars with opposite-sign events. The most active stars may be exactly those; the rates above refer to stars that pass.
- **Flares cut by the ends of a series, longer than 64 cadences in t_half, or shorter than three exposures.** A flare confined to one or two exposures cannot be told from a cosmic ray in these data and is not searched for.
- **Events at the same time on several stars of a detector** (three or more) are vetoed as instrumental.
- **{NB + NC} events that pass the rules and not the pixel tests** are in the table and in `flare_catalogue.csv`, not in the count of candidates.{(' ' + str(n_real_untestable) + ' of them could not be tested at pixel level.') if n_real_untestable else ''} Some may be real flares on blended stars; none is claimed.
- **Control events in the pixel tests.** {n_ctrl_tested} of the {n_ctrl_flare_shaped} control survivors classified as flare-shaped were tested. The {int((ctrl['mode'] == 'scr').sum())} scrambled ones cannot be (their exposures have no order to look for in the images), and the {int(((ctrl['mode'] != 'scr') & (ctrl['class'].astype(str) != 'flare-shaped event')).sum())} classified as periodic or as known variables were not sent. Each is marked in `control_survivors.csv`.
- **Program 1092 is searched with low completeness.** With 104 exposures at a 5.4-minute cadence the recovered fraction of even the strongest injected flares is at or below one half at every magnitude and duration.
- **The drift part of P4** needs four event exposures; {int((tA.n_ev < 4).sum())} of the candidates have fewer and pass P4 on the small-body query alone.
"""
OPEN_Q = f"""- A spectrum or a blue-band light curve of any of the candidates during quiescence would say what the stars are; none exists that I found. For the LMC stars the question is whether they are active binaries in the LMC, which radial velocities, an orbital period in OGLE photometry, or X-ray emission would test. The five X-ray catalogues queried have no source within 15 arcsec of any of them, which at the distance of the LMC is not constraining.
- Do the same stars flare again? Each field was observed on one or two nights only; no star of the catalogue has a second event that passes the rules (positions compared within 1 arcsec).
- What are the two flaring stars of the parallel field? They have one Roman band. The services I tried for deeper colours (VISTA VHS, the NOIRLab Source Catalog, DES, SkyMapper) returned nothing even for control cones, so those are not checked; the earlier Skydex entry on this stare mentions an unlocated flare, and its authors may know one of these stars.
- How common are cosmic-ray events with decaying pixels in Roman time series, and can the L4 catalogues flag them? This search found one clean case beside a star; fainter ones would pass as weak flares, and {int((pd.concat([tB, tC]).P3.astype(str) == 'fail').sum())} of the {NB + NC} unverified events of the catalogue fail the single-pixel test P3.
- The flare-energy scale needs the flare's near-infrared spectrum. Simultaneous F146 and a bluer band, which the commissioning time series do not have, would give it.
"""

# ---------------------------------------------------------------- body
def data_table():
    o = ["| data set | band | exposures, cadence | light curves searched | star-hours | injected flares recovered (final run) |", "|---|---|---|---|---|---|"]
    info = {("lmc", 1): ("LMC, program 1018, 2026-11-29/30", "F146"), ("lmc", 0): ("LMC, program 1018, 2026-11-17", "F146"),
            ("m13", 0): ("M13, program 1055, 2026-10-02", "F146"), ("m13", 1): ("M13, program 1055, 2026-11-04/05", "F146"),
            ("s1092", 0): ("parallel field at 09h12m -70.4°, program 1092, 2026-11-12/13", "F184")}
    for (ds, date), (lab, band) in info.items():
        j = json.load(open(W + f"search_v2/{ds}/wfi01_d{date}.done"))
        ex = f"{j['nexp']} × {j['texp']:.0f} s, every {j['cad']:.1f} s"
        q = sh[(sh.ds == ds) & (sh.date == date)]
        o.append(f"| {lab} | {band} | {ex} | {n_(q.light_curves.sum())} | {n_(q.star_hours.sum())} | {100 * I2[(ds, date)][1]:.0f} % of {n_(I2[(ds, date)][0])} |")
    o.append(f"| **all** | | | **{n_(NLC)}** | **{n_(SH)}** | {100 * inj2.rec.mean():.0f} % of {n_(ninj2)} |")
    return "\n".join(o)


def big_line(b):
    return ", ".join(f"{100 * r:.0f} % for t_half {lo}-{hi} min ({n} injections)" for lo, hi, n, r in b)


def c_tab(t):
    o = ["| table name | band, AB mag | peak | t_half (min) | dchi2 | control events of the same data set at least as strong (inv / rev / invrev / scr) | why it is not verified |", "|---|---|---|---|---|---|---|"]
    for _, r in t.iterrows():
        g = lambda k: "" if not np.isfinite(r.get(k, np.nan)) else str(int(r[k]))
        o.append(f"| {r['name']} | {r.band} {r.mag_AB:.2f} | {100 * r.peak_frac_obs:.0f} % | {r.t_half_min:.1f} | {r.dchi2:.0f} | {g('n_ctrl_ge_inv')} / {g('n_ctrl_ge_rev')} / {g('n_ctrl_ge_invrev')} / {g('n_ctrl_ge_scr')} | {(str(r.get('status_note', '')) if str(r.get('status_note', '')) != 'nan' else str(r.status)).replace('P1 centroid error nan pix > 0.3', 'P1 centroid of the excess not measurable')} |")
    return "\n".join(o)


m13_note = M13_NOTE
BODY = f"""## Evidence
- **What this is.** A search for stellar flares, brightenings with a fast rise and a slower decay lasting minutes to hours, in every Roman time series of the first public release that I had light curves for: {n_(NLC)} light curves and {n_(SH)} star-hours in three programs. The outcome is a short list. {tot['real']} events pass the selection rules; {NA} of them also pass five tests on the images themselves and are the flare candidates of this entry. The remaining {NB + NC} are listed with the reason each one is not verified. Every candidate is a brightening in one filter; none has a spectrum or a second band during the event.
- **Rules first.** The selection rules were written on 2026-12-12 between 00:36 and 00:43 UT, before any of the code had been run on a light curve, and are attached unchanged with nine dated amendments (`RULES.md`). Three amendments were made before any real-mode result was opened, from a test on synthetic noise and from the inverted and scrambled control searches and the injected flares of one detector; the rules were then frozen at 01:28 UT. Six were made after results had been seen, and each says so: (4) the test for opposite-sign events became relative to the size of the event, after a flare known in advance failed only because its star declines slowly by 1 to 2 percent; (5) the five pixel tests were given numerical definitions after the first three pixel results; (6) the fit is also started at the brightest point, after injections showed that very strong flares were being fitted at the wrong time; (7) the centroid test refers to the catalogue position, after the first-moment centroid of a blended star was seen to be pulled by its neighbour; (8) very short events get up to four event exposures in the pixel test, and an error in how the time-reversed controls were tested was corrected; (9) real events that the periodicity test had flagged are put through the pixel tests as well, after the strongest program-1092 flare was seen to be flagged because of its slow second phase. Amendments 4 and 6 change which events pass the selection; 5, 7, 8 and 9 concern the pixel tests. The whole search was therefore run twice, as frozen and with amendment 6, and all counts are given for the frozen rules and for the final ones. Three of the candidates (the long LMC events) were known to me before the rules were written: the project's search for dimming events had found them as brightenings in its flux-inverted control, and they were named in my brief. The rules file lists at the top what I had seen of them (table rows; no light curve or image).
- **Controls.** Every light curve was searched five times with identical code: as observed, flux-inverted (dips instead of brightenings), time-reversed (slow rise and fast decay), inverted and reversed, and with its exposures in random order. Survivors of all cuts:

{count_table()}

- **What the controls say.** The thresholds were set from the controls of one detector with the aim of about one control survivor per mode in the whole survey; the whole survey gave {min(tot1[m] for m in MODES[1:])} to {max(tot1[m] for m in MODES[1:])}, so that aim was missed; the flux-inverted ones are concentrated on the short LMC night of 2026-11-17 ({cn('v1', 'frozen', 'inv', 'lmc', 0)} of {tot1['inv']}, and {cn('v1', 'frozen', 'invrev', 'lmc', 0)} of {tot1['invrev']} inverted and reversed). Taken as a count, the real search does not exceed its controls: short, weak events (three or four exposures, a few percent) pass the rules about as often in the reversed and inverted searches as in the real one, so a short event in the catalogue is not established by the light curve alone. Two things separate real flares from the controls. The first is strength: {len(above)} real events have a larger dchi2 than every control survivor of their data set in either run ({', '.join(above['name'])}){('; ' + below_txt) if len(below_A) else ''}. The second is the images: see the next point.
- **Tests on the images.** For all {n_real_tested} real events and for {n_ctrl_tested} of the {n_ctrl_flare_shaped} control events classified as flare-shaped I fetched cutouts of the calibrated exposures before, during and after the event and measured the excess myself, with six comparison stars of similar brightness on the same detector rows. The tests are: P1 the excess is centred on the star (within 0.3 pixel and 3 sigma of the catalogue position); P2 it is present at 3 sigma in at least two of three apertures (radii 1.5, 3, 5 pixels); P3 it has the shape of a star and not of a single pixel, with no saturated or newly flagged core pixel; P4 no known small body lies within 10 arcsec and the centroid does not drift; P5 no comparison star brightens with it. {NA} of the {n_real_tested} real events pass all five. Of the {n_ctrl_tested} control events tested the same way ({ctrl_by_mode}), {n_ctrl_pass} {'passes' if n_ctrl_pass == 1 else 'pass'} all five{(' (' + ctrl_pass_names + ')') if n_ctrl_pass else ''}. For an inverted control the tests look for missing light, so a control that passes is a real dip of its star: the tests show that a change is on the star, not what the change is. The difference images of the candidates are shown above.
- **A detector event that looks exactly like a flare.** The cleanest flare-shaped light curve of the M13 field (m13_wfi10_d1_2343, F146 22.4: a rise within one exposure and a smooth decay over about ten exposures, in both PSF and aperture photometry) fails P1 and P3. The images show why (`artefact_m13_wfi10_d1_2343.csv`). In exposure {int(a_sat.exposure.iloc[0])} the three pixels tabulated (the star's brightest and two beside it) carry the saturation flag. In the next exposure a pixel {art_dist} pixels from the star's position, {a_pre.hit_pixel.median():.0f} nJy before the event, reads {a_jump.hit_pixel.iloc[0]:,.0f} nJy with the jump flag, and then {a_after.hit_pixel.iloc[0]:.0f}, {a_after.hit_pixel.iloc[1]:.0f}, {a_after.hit_pixel.iloc[2]:.0f} and {a_after.hit_pixel.iloc[3]:.0f} in the following exposures, back to {a_after.hit_pixel.iloc[-1]:.0f} after {len(a_after)} exposures; the pixel that is the star's brightest stays between {art.star_peak_pixel.min():.0f} and {art.star_peak_pixel.max():.0f} throughout. I read this as a cosmic-ray hit followed by decaying charge in the pixel, not as light from the sky. Catalogue photometry alone would have listed it as the best short flare of the field. The short events that fail the single-pixel test P3 should be read with this in mind.
{LATENT}
- **Injection and recovery.** {n_(ninj2)} flares of the Davenport et al. (2014) shape (peak 0.5 to 500 percent of the star, t_half 1 to 240 minutes) were added to the raw fluxes of random stars before detrending and carried through the whole chain, in each run. The recovered fractions are in the data table below and by amplitude and duration in `efficiency_tables.txt`. Recovery of very strong flares (peak above 50 times the scatter) on the LMC main night was {big_line(big1)} in the frozen run and is {big_line(big2)} with amendment 6.
- **An independent detection.** {m13_note}

## Measured
- **Data searched.**

{data_table()}

- **The flare candidates (pass P1 to P5).**

{cat_table(tA)}

{cand_block(tA, 'Each candidate, with what was looked at')}
- **Events that pass the selection rules and are not verified.** These are not flare candidates. They are listed so that the count above can be checked and because some may be real.

{c_tab(pd.concat([tB, tC]))}

- **Completeness.** Equivalent duration (ED, the time the quiet star needs to emit the energy of the flare in the band) at which half of the injected flares are recovered, for t_half between 2 and 10 minutes, by F146 magnitude on the LMC main night: {ed50_line('lmc', 1, 2, 10)}. For t_half between 10 and 60 minutes: {ed50_line('lmc', 1, 10, 60)}. M13, first night, 2 to 10 minutes: {ed50_line('m13', 0, 2, 10)}. "Plateau" is the recovered fraction for the strongest injected flares; it stays below one because flares on stars removed by the cuts, or cut by the ends of the series, are counted as missed, and where it is below one half no ED50 exists. That is the case for program 1092 (F184, 104 exposures every 5.4 minutes) in nearly every bin: the plateau is {pl92(2, 10).min():.2f} to {pl92(2, 10).max():.2f} for t_half of 2 to 10 minutes and {pl92(10, 60).min():.2f} to {pl92(10, 60).max():.2f} for 10 to 60 minutes, so fewer than half of even the strongest template flares are recovered there. All magnitude bins and both runs are in the completeness tables. The fitted t_half is one of a grid of values a factor 1.3 apart, which is why several events share a value.
- **Rates.** Counting only the candidates that pass P1 to P5:

{rate_lines()}

"Effective star-hours" weight each star's hours by the recovered fraction of injected flares of that peak size relative to its own scatter; they are what an upper limit on flares of a stated size must be divided by.

## Inferred
{INFERRED}

## Confidence
{CONFIDENCE}

## Left out
{LEFT_OUT}

## Open questions
{OPEN_Q}

## Reproduce
The command sequence is `run_all.sh` in the attached code; it starts from the per-exposure light-curve matrices built from the Roman L4 catalogues by earlier steps of the project and from the public L2 images for the pixel tests. `make_assets.py` and `make_entry.py` then build the cutouts, the plotted points and this text from the result files. The search of all 90 detector-nights took {cpu_h['search']:.1f} and {cpu_h['search_v2']:.1f} CPU-hours in the two runs.

## Corrections
- 2026-12-12: first version.
"""

# ---------------------------------------------------------------- known check
def kc(src):
    q = klog[(klog.source == src) & ~klog.target.astype(str).str.startswith("CONTROL")]
    c = klog[(klog.source == src) & klog.target.astype(str).str.startswith("CONTROL")]
    okc = (len(c) > 0) and (c.status == "OK").all() and (c.n > 0).all()
    return len(q), int((q.status == "OK").sum()), int(q[q.status == "OK"].n.gt(0).sum()), okc, (str(c.target.iloc[-1]).replace("CONTROL ", "") if len(c) else "none")

def kline(src, label, radius):
    n, ok, hit, okc, ctl = kc(src)
    s = f"{label} ({radius}): {ok} of {n} positions queried successfully, {hit} with at least one row; control ({ctl}) {'returned' if okc else 'NOT returned'}"
    return s

hosts = klog[klog.source == "hosts"].detail.iloc[-1] if (klog.source == "hosts").any() else "see the query log"
tns_txt = open(W + "known/tns_mirror_check.txt").read()
tns_ctrl = "AT 2026amvp" in tns_txt.split("# candidates")[0]
tns_hits = [l for l in tns_txt.split("# candidates")[-1].splitlines() if " within " in l and ": 0 within" not in l]
sky_txt = open(W + "known/skydex_index_check.txt").read()
sky_commit = re.search(r"skydex commit: (\w{7})\w* (\S+)", sky_txt)
simbad5 = int(km.simbad.astype(str).str.startswith("none").sum()); nk = len(km)
gaia_hit = km[~km.gaia_dr3.astype(str).str.startswith("none") & ~km.gaia_dr3.astype(str).str.startswith("NOT")]
xray_hit = km[km.xray.astype(str).str.contains(r": [1-9]", regex=True)] if "xray" in km else km.iloc[:0]
notchecked = sorted(set(klog[klog.status != "OK"].source))
ver_txt = open("work/skydex_index/VERSION.txt").read()
sky_n = re.search(r"findings: (\d+)", ver_txt).group(1); sky_p = re.search(r"positions: (\d+)", ver_txt).group(1)
sky_rows = [l.split() for l in sky_txt.split("# candidates")[-1].splitlines() if len(l.split()) > 4 and re.match(r"^\d+\.\d+$", l.split()[1])]
sky_close = sorted(set((w[0], w[2]) for w in sky_rows if float(w[1]) < 1.0))
sky_ctrl = "roman-j052226-692032-hour-long-brightening" in sky_txt.split("# candidates")[0]
closeA = [f"{n} in {f}" for n, f in sky_close if n in set(tA["name"])]; closeC = [f"{n} in {f}" for n, f in sky_close if n not in set(tA["name"])]
SKYDEX_LINE = (f"Skydex position index refreshed at {sky_commit.group(2)[:16].replace('T', ' ')} UT (commit {sky_commit.group(1)}, {sky_n} findings, {int(sky_p):,} positions; control position of a published entry {'returned' if sky_ctrl else 'NOT returned'}), 30 arcsec around all {nk} positions: "
               f"no catalogue row is the subject of an existing entry. Rows of tables attached to earlier entries of the same group coincide within 1 arcsec with: {'; '.join(closeA) if closeA else 'no candidate'}"
               + (f"; and with events that are not verified here: {'; '.join(closeC)}" if closeC else "")
               + ". By topic (frontmatter of every entry searched for 'flare', control word 'periodic' found; entries naming programs 1018, 1055 and 1092 listed): no entry is a flare search of these data. "
               "roman-1092-stare-variables (Ashar Ahmed Fazal, 2026-12-10), an entry on eclipsing-binary candidates in the same program-1092 stare, mentions 'a flare (#1841)' among objects it held back, with no position that I could find in its text or tables; it may be one of the two program-1092 flares here and I could not tell which, if either")
vsx_hit = km[~km.aavso_vsx.astype(str).str.startswith("none")]
xrayA = xray_hit[xray_hit["name"].isin(tA["name"])]; xrayC = xray_hit[~xray_hit["name"].isin(tA["name"])]
other_hits = (" Matches of rows that are not verified: " + "; ".join([f"{r['name']} has a VSX object within 5 arcsec" for _, r in vsx_hit.iterrows()] + [f"{r['name']} has an X-ray catalogue source within 15 arcsec" for _, r in xrayC.iterrows()]) + ".") if len(vsx_hit) + len(xrayC) else ""
assert not set(vsx_hit["name"]) & set(tA["name"])
xa = []
for _, r in xrayA.iterrows():                    # distance and position error of the X-ray source, from 20_xray_detail.py
    w = [l.split() for l in open(W + f"known/extra/xray_detail_{r['name']}.txt").read().splitlines() if re.match(r"^\s*\d+\.\d+\s+\d+\s+J\d", l)]
    assert len(w) == 1 and float(w[0][0]) > 5 * float(w[0][5]), "an X-ray source may coincide with a candidate: rewrite the text"
    xa.append(f"4XMM {w[0][2]}, {float(w[0][0]):.1f} arcsec from {r['name']} with a position error of {float(w[0][5]):.1f} arcsec")
assert len(xa) == len(xrayA) <= 1
xrayA_txt = (f" (the one catalogued within 15 arcsec of a candidate, {xa[0]}, is not the star)" if xa else "")
gaiaA = km[km["name"].isin(tA["name"]) & ~km.gaia_dr3.astype(str).str.startswith("none")]
assert all(float(re.search(r"sep ([\d.]+)", g).group(1)) > 1.0 for g in gaiaA.gaia_dr3), "a candidate has a Gaia source within 1 arcsec: rewrite the text"
KNOWN_RESULT_TEXT = (f"None of the {NA} flare candidates is a catalogued variable, flare star or transient in the sources queried, none has a Gaia DR3 source within 1 arcsec, and none coincides with an X-ray source{xrayA_txt}.{other_hits} Of the three LMC events, lmc_wfi01_d1_23745 and lmc_wfi04_d1_21040 were already listed, undescribed, as rows named flare_... in the cross-match table of "
                     "roman-j052226-692032-hour-long-brightening, and lmc_wfi01_d1_23745 and lmc_wfi18_d1_29637 are rows of the unvetted slow-variable table of roman-lmc-short-period-variable-candidates (both entries by the same group, 2026-12-11); the three are rows of the flux-inverted control list of the same group's search for dimming events, whose entry roman-wise-infrared-excess-dimming-null counts '3 inverted (stellar flares)' without positions; I take those to be these three. They were known to me before the rules were written, and this entry is their first description and vetting as flares. "
                     f"The M13 flare of {100 * m_x.peak_frac_obs.iloc[0]:.0f} percent was found first by the project's M13 search, which does not publish it separately. The weak M13 event {mw['name']} and the two program-1092 flares were found by this search; an earlier entry by another group mentions an unlocated flare in the same stare.")
KNOWN_SOURCES = [
    f"Method: every catalogue row ({nk} positions: all real-mode survivors of any rule set) was queried by cone search; each service was first asked for a control object it is known to contain. Services answered from {hosts} (Strasbourg was tried first)",
    kline("SIMBAD", "SIMBAD", "5 arcsec, and 30 arcsec for context") + f"; {simbad5} of {nk} positions have no SIMBAD object within 5 arcsec",
    kline("AAVSO VSX", "AAVSO VSX (VizieR B/vsx)", "5 arcsec"),
    kline("Gaia DR3", "Gaia DR3 (VizieR I/355)", "1.5 arcsec") + f"; rows with a Gaia source within 1.5 arcsec: {len(gaia_hit)}",
    kline("Gaia DR3 variability classifier", "Gaia DR3 variability classifier (I/358/vclassre)", "1.5 arcsec"),
    kline("Gaia DR3 variability summary", "Gaia DR3 variability summary (I/358/varisum)", "1.5 arcsec"),
    kline("4XMM-DR13", "XMM-Newton 4XMM-DR13", "15 arcsec"), kline("Chandra CSC 2.1", "Chandra Source Catalog 2.1", "15 arcsec"), kline("eROSITA eRASS1 main", "eROSITA eRASS1 main catalogue", "15 arcsec"),
    kline("ROSAT 2RXS", "ROSAT 2RXS", "15 arcsec"), kline("Swift 2SXPS", "Swift 2SXPS", "15 arcsec"),
    "Local copies of the variable-star lists gathered by the project's LMC and M13 searches (OGLE-III and OGLE-IV, MACHO, EROS-2, VSX, Gaia DR3 variables, SIMBAD variables, VMC; Clement catalogue for M13), 1.5 arcsec: no catalogue row matches; and the project's own Roman periodic-variable catalogue of the LMC field, 1 arcsec, used as classification V1",
    f"Transient Name Server, checked through the Fink mirror (control AT 2026amvp {'returned' if tns_ctrl else 'NOT returned'}): {len(tns_hits)} of {nk} positions have an object within 30 arcsec. The Transient Name Server itself refuses scripted requests and was not queried directly",
    SKYDEX_LINE,
    "CatWISE2020 and 2MASS point sources through IRSA, 3 arcsec, for the two program-1092 candidates only: no row; control cones of 60 arcsec around the same positions return 55 and 70 CatWISE rows (2MASS without a control: it is too shallow for these stars)",
    "JPL small-body identification (sb_ident, observer at the spacecraft position from the image header) at the time and place of every event put through the pixel test, 10 arcsec; positive control: Ceres returned at its Horizons position and not one degree away",
    "NOT CHECKED: " + ("; ".join(notchecked) + " (queries failed, see the query log). " if notchecked else "") + "VISTA VHS, NOIRLab Source Catalog DR2, DES DR2 and SkyMapper for the program-1092 candidates (the services returned no rows even for a control cone, or refused the connection; listed in known_checks.txt). VizieR and SIMBAD at Strasbourg (not answering; the CfA mirrors were used). No X-ray pointing archive was searched beyond the five catalogues. OGLE, MACHO and EROS light curves of the LMC stars were not extracted. ZTF, ATLAS, ASAS-SN and TESS do not reach these magnitudes at this crowding and were not queried. No spectroscopic catalogue was queried"]
KNOWN_RESULT = KNOWN_RESULT_TEXT

cut = []
for im in meta["cutouts"]:
    r = cat[cat["name"] == im["name"]].iloc[0]
    cut.append(dict(src=A + im["before"], label=f"{r.designation} · {r.band} {r.mag_AB:.1f} · median of {im['n_pre']} exposures before the event"))
    cut.append(dict(src=A + im["difference"], label=f"{r.designation} · event minus before (median of {im['n_event']} event exposures); red is brighter"))

front = dict(
    id=ID, name="Stellar flare candidates in the Roman commissioning time series",
    short_description=SHORT,
    claim=CLAIM,
    claim_type="new discovery", status="candidate", kind="stellar-flare-candidates", moving=False,
    discoverer="@pmcao, Anna Cao, Alex Cao", discovered_date="2026-12-12", viewer="data-plot",
    images=dict(cutouts=cut, cutout_label="Roman WFI, programs 1018, 1055 and 1092 · each candidate as the image before the event and as the difference image · detector orientation (not north-up) · 32 native pixels across",
                fov_arcsec=round(32 * PIX, 2), scale_label='1" (9.2 Roman pixels)'),
    coords=dict(ra_deg=round(float(lead.ra), 6), dec_deg=round(float(lead.dec), 6), epoch_mjd=round(float(lead.t_peak_mjd), 4)),
    identifiers=[f"{r.designation} (table name {r['name']}; ICRS {r.ra:.6f} {r.dec:+.6f})" for _, r in tA.iterrows()],
    summary_rows=SUMMARY,
    viewer_data=dict(export_pill=f"{NA} flare candidates · Roman WFI F146 and F184", plot=dict(mode="timeseries", x_label="Hours from the fitted peak", y_label="Fractional flux excess over the star", y_ref=0, legend_pos="top-right", series=series)))
if NA >= 2: front = dict(list(front.items())[:2] + [("batch_count", NA)] + list(front.items())[2:])

LABELS = {
    "flare_catalogue.csv": "Catalogue: every real-mode survivor of any rule set, with tier, pixel-test results, fitted and summed quantities, energies and catalogue matches",
    "lightcurves.csv": "Per-exposure light curves (PSF and aperture residuals) of every catalogue row",
    "control_survivors.csv": "Every control-mode survivor (inverted, reversed, scrambled) with class and pixel verdict",
    "survivor_counts.csv": "Real against control counts after all cuts, per run, rule set, data set and date",
    "cutflow_tables.txt": "Cut flow at every cut, real against the four controls, for both runs; control-only threshold checks",
    "survivor_tables.txt": "All fitted quantities of every survivor in every mode, both runs and rule sets",
    "efficiency_tables.txt": "Injection recovery by amplitude, signal-to-noise and duration, both runs",
    "completeness_ED50_by_magnitude_final.csv": "Equivalent duration at 50 % recovery against magnitude, final run",
    "completeness_ED50_by_magnitude_frozen.csv": "The same for the run frozen before unblinding",
    "star_hours_by_population.csv": "Light curves and star-hours searched, by data set, date and population",
    "effective_star_hours_final.csv": "Rates, Poisson limits, efficiency-weighted star-hours and expected numbers, final run",
    "effective_star_hours_frozen.csv": "The same for the run frozen before unblinding",
    "rates.txt": "Rate calculation written out, with the published rate and the bracket for the expected number",
    "pixel_verdicts.csv": "Pixel tests P1 to P5 for every event tested (real and control), with the reason for each failure",
    "pixel_measurements.csv": "Raw pixel measurements behind the verdicts (aperture excesses, centroids, flags, small-body query)",
    "known_matches.csv": "Catalogue matches per catalogue row: SIMBAD, VSX, Gaia DR3 and its variability tables, five X-ray catalogues, local variable lists",
    "known_query_log.csv": "Every catalogue query with time, service, status and the control queries",
    "known_checks.txt": "Transient Name Server mirror and Skydex index checks with controls; small-body control; cross-check with the independent M13 search; pixel verdict listing",
    "m13_crosscheck.csv": "Events of the independent M13 search against this search, both runs",
    "blackbody_band_fraction.csv": "Fraction of a blackbody's bolometric flux inside F146 and F184 (numerical)",
    "artefact_m13_wfi10_d1_2343.csv": "The cosmic-ray example: three detector pixels through the event of M13 wfi10 star 2343",
    "host_colour_percentiles.csv": "Colour of each LMC-direction host against LMC-field stars of the same brightness",
    "latent_check.csv": "Latent-image and pointing-change test for every catalogue row", "latent_pixels.csv": "Pixel reads one and two exposures before each onset exposure of the candidates",
    "latent_check.txt": "The latent-image test written out, with the control on triggers at visit starts",
    "roman_band_edges.csv": "Roman filter band edges as read from the WFI technical page",
    "plot_series.json": "The plotted points", "assets.json": "Counts and metadata of the cutouts and plotted light curves",
    "entry_numbers.json": "Headline counts used in the entry", "notes.json": "Hand-written remarks on individual stars (what was looked at)",
    "RULES.md": "Selection rules written before any light curve was processed, with nine dated amendments and which of them came after results were seen",
    "cuts.json": "Thresholds", "run_all.sh": "Command sequence",
    "make_assets.py": "Cutouts, plotted points and the light-curve table", "make_entry.py": "Assembles this entry from the result files", "entry_text.py": "Wording of this entry, with the numbers filled in by make_entry.py",
    "flib.py": "Library: detrending call, flare template, matched filter, fit, cuts", "pix.py": "Cutout photometry helpers",
    "01_search.py": "Per-detector search in five modes with injections", "02_run_all.py": "Queue runner with the load gate",
    "03_tune_controls.py": "Control-only threshold check", "04_select.py": "Cuts and cut flow, frozen and amended rules", "05_efficiency.py": "Injection recovery tables",
    "06_lcfig.py": "Light-curve sheets", "07_pixvet.py": "Pixel-level verification and small-body query", "08_known.py": "Catalogue checks with controls",
    "09_sbcontrol.py": "Positive control of the small-body query (Ceres)", "10_classify.py": "Known-variable, periodic and centroid classification",
    "11_physics.py": "Equivalent durations, energies, star-hours by population", "12_verdict.py": "Pixel tests P1 to P5", "13_rate.py": "Rates, effective star-hours, expected numbers",
    "14_describe.py": "Rise and decay times, rank against controls, cross-detector simultaneity", "15_final.py": "Merge of the two runs, tiers, final tables",
    "16_m13check.py": "Cross-check against the independent M13 search", "17_artefact.py": "Pixel history of the cosmic-ray example", "18_skydex_topic.py": "Skydex check by topic and by Roman program", "19_latent.py": "Latent-image and pointing-change test", "20_xray_detail.py": "Distance of the X-ray source nearest a candidate", "tns_mirror.py": "Cone search of the Fink copy of the Transient Name Server catalogue",
    "tlib.py": "Detrending library of the project's transit search (imported)", "pixlib.py": "Cutout reader of the project's M13 search (imported)", "common.py": "HTTP range reader used by the cutout reader (imported)"}
staged = sorted(set([os.path.basename(f) for f in glob.glob(D + "*.csv") + glob.glob(D + "*.json") + glob.glob(D + "*.txt")] + ["make_assets.py", "make_entry.py", "entry_text.py", "RULES.md", "cuts.json", "run_all.sh", "flib.py", "pix.py", "tns_mirror.py", "tlib.py", "pixlib.py", "common.py"]
                    + [os.path.basename(f) for f in glob.glob("code/flare/0*.py") + glob.glob("code/flare/1*.py") + glob.glob("code/flare/2*.py")]))
order = [f for f in LABELS if f in staged] + [f for f in staged if f not in LABELS]
front["reproduce"] = dict(command=f"sh {F}run_all.sh", files=[dict(path=F + f, label=LABELS.get(f, "Supporting table")) for f in order],
                          data_inputs="Roman public bucket (STScI): L2 calibrated images and L4 catalogues of programs 1018, 1055 and 1092; the per-exposure light-curve matrices were built from the L4 catalogue fluxes by earlier steps of the project")
front["credit"] = dict(
    observed_by="NASA Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1018 'CAR 166: Crowded Field Time Series' (PI Thomas Barclay), 1055 'CAR-912 Time series of a second crowded field' (PI Thomas Barclay) and 1092 'CAR-218: Parallels to CGI Limited HOWFSC Test' (PI James Rhoads); data processed and served by the Roman Science Operations Center at STScI (MAST).",
    measured_by="@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products",
    found_by="@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)")
front["data"] = dict(survey="Roman Space Telescope WFI commissioning data, programs 1018 (LMC), 1055 (M13) and 1092 (parallel field)", release="First public commissioning release; bucket listing of 2026-12-11",
                     usage_rules="Public, non-proprietary data served from the STScI public bucket. Cutouts are derived from the public L2 images.")
front["known_check"] = dict(date=kdate, sources=KNOWN_SOURCES, result=KNOWN_RESULT)
front["reported_to"] = "not yet"
body = BODY
