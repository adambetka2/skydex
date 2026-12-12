"""Assemble the follow-up (kind: correction) to roman-commissioning-close-quasar-pair-search-null.
Every number is read from work/qsopair/fu/summary.json (written by code/qsopair/26_followup_summary.py from the pipeline
tables); nothing is typed in by hand. Parts of the follow-up programme that were not run are written as "not done".
usage (from the project root): python skydex/qsopair/followup-controls-corrected/make_followup.py"""
import os, sys, json, shutil, glob
import numpy as np, pandas as pd, yaml
PARENT = "roman-commissioning-close-quasar-pair-search-null"; SLUG = "controls-corrected"
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
os.chdir(ROOT)
W = "work/qsopair"; SEL = W + "/sel"; SEL2 = W + "/sel2"; D = "skydex/qsopair/followup-controls-corrected"; AT = D + "/attach"; AS = D + "/assets"
for d in (AT, AS):
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
S = json.load(open(W + "/fu/summary.json"))
P = S["published_sample"]; U = S["updated_sample"] if isinstance(S.get("updated_sample"), dict) else None
PS = S["published_summary"]; US = S.get("updated_summary") if isinstance(S.get("updated_summary"), dict) else None
GC = S["galaxy_control"] if isinstance(S.get("galaxy_control"), dict) else None
I35 = S["injection_F35"] if isinstance(S.get("injection_F35"), dict) else None; I19 = S["injection_F19"]
OC = S["open_cases"]; VA = S["variability"] if isinstance(S.get("variability"), dict) else None
NEW = S.get("new_fields") if isinstance(S.get("new_fields"), dict) else None
F = "findings/followups/%s/code/%s/" % (PARENT, SLUG)
n = lambda x: format(int(x), ",")
oe = lambda r: "%d against %.1f +- %.1f" % (r["obs"], r["exp"], r["err"])
B = ["0.27-0.60", "0.60-1.20", "1.20-2.50", "2.50-5.00"]; IN, ALL, WIDE = "0.27-1.20", "0.27-5.00", "2.50-5.00"
sfp, sfe = P["P_T1|same_field_published"], P["P_T1|same_field_eligible"]; pop, poe, pom = P["P_T1|pooled_published"], P["P_T1|pooled_eligible"], P["P_T1|pooled_eligible_exposure_matched"]
E = {r["cls"]: r for r in P["eligibility"]}
ctl_el = (E["S"]["n"] * E["S"]["eligible"] + E["F"]["n"] * E["F"]["eligible"]) / (E["S"]["n"] + E["F"]["n"])
CK = pd.read_csv(SEL + "/compare/control_companions_by_kind.csv"); ckin = CK[np.isclose(CK.sep_hi, 1.2) & (CK.sep_lo < 0.3)].set_index("kind")
ul = P["upper_limit_T1_same_field_eligible"]; ulp = P["upper_limit_T1_same_field_published"]
AQ = P["allq|P_T1+P_T2|pooled_twoA"]; AQp = P["allq|P_T1+P_T2|pooled_published"]; AQf = P["allq|P_T1+P_T2|same_field_twoA"]
AF = pd.read_csv(SEL + "/compare_allfields/g1like_SF.csv"); af = lambda comp, cls: AF[(AF.comparison == comp) & (AF.cls == cls) & np.isclose(AF.sep_hi, 5.0) & (AF.sep_lo < 0.3)].iloc[0]

# ---------------------------------------------------------------- text
title = "Correction: the companion excess at 2.5 to 5 arcsec was a counting artefact; still no quasar pair candidate"
summary = ("The entry's control expectation counted control objects that lack the exposures a companion needs. Counted over objects that have them, strong parents have "
           "%d similar-colour companions at 2.5-5 arcsec against %.1f +- %.1f expected (entry: %d against %.1f). No pair candidate."
           % (sfe[WIDE]["obs"], sfe[WIDE]["exp"], sfe[WIDE]["err"], sfp[WIDE]["obs"], sfp[WIDE]["exp"]))
assert 8 <= len(title) <= 140 and 24 <= len(summary) <= 280, (len(title), len(summary))
ev = []
ev.append(("What was wrong", "a companion can pass only if its primary has two usable exposures in the search filter and one in the second filter; %.0f per cent of strong parents have them but only %.0f per cent of the control objects "
           "(%.0f per cent of the stars, %.0f per cent of the faint sources), and the entry divided the controls' companions by every control object" % (100 * E["P_T1"]["eligible"], 100 * ctl_el, 100 * E["S"]["eligible"], 100 * E["F"]["eligible"])))
ev.append(("Corrected, 2.5 to 5 arcsec", "%s expected from controls of the same field (%s eligible strong parents); the entry had %s" % (oe(sfe[WIDE]), n(sfe[WIDE]["n_parents"]), oe(sfp[WIDE]))))
ev.append(("Corrected, 0.27 to 5 arcsec", "%s (entry: %s); with controls pooled over fields %s (entry: %s)" % (oe(sfe[ALL]), oe(sfp[ALL]), oe(poe[ALL]), oe(pop[ALL]))))
ev.append(("Corrected, inside 1.2 arcsec", "%s (same field), %s (pooled): fewer than the controls, whose close companions are mostly binary stars (%d of %d are around Gaia stars with measured motion)"
           % (oe(sfe[IN]), oe(poe[IN]), int(ckin.companions["S"]), int(ckin.companions.sum()))))
ev.append(("Corrected limit", "no more than %.0f similar-colour companions beyond the control expectation (95 per cent), %.1f per cent of the %s eligible strong parents; the entry had %.0f, 1.2 per cent"
           % (ul["n"], 100 * ul["frac_of_eligible_parents"], n(ul["n_parents"]), ulp["n"])))
ev.append(("Companions of any colour", "an excess remains beyond 1.2 arcsec but smaller than stated: %s at 1.2 to 2.5 arcsec and %s at 2.5 to 5 (entry: %d against %.0f and %d against %.0f)"
           % (oe(AQ["1.20-2.50"]), oe(AQ["2.50-5.00"]), AQp["1.20-2.50"]["obs"], AQp["1.20-2.50"]["exp"], AQp["2.50-5.00"]["obs"], AQp["2.50-5.00"]["exp"])))
body = []
body.append("This follow-up corrects one result of the entry and reports the checks the entry listed as open. The null result stands: no object in which both components carry independent evidence of an active nucleus.\n")
body.append("## Findings")
body.append("- **The error.** The entry compares the companions of parents with those of control objects (Gaia stars with measured motion and faint unresolved sources in the same exposures). A companion passes the measurement rules only when it is "
            "confirmed in two exposures in the search filter and seen in a second filter, so only a primary with at least two usable exposures in the first and one in the second can have one. The entry's expected count divided the controls' "
            "companions by every control object with one usable exposure. Parents were cut out of every exposure that covers them; control objects were cut only from the image rows fetched for a parent, and most lack the second filter or a second exposure. "
            "The needed exposures exist for %.0f per cent of strong parents (%s of %s), %.0f per cent of the weaker tier, %.0f per cent of the control stars and %.0f per cent of the faint control sources, %.0f per cent of all control objects. "
            "The controls' rate per object, and with it the expected count for the parents, was too low by about %.1f times."
            % (100 * E["P_T1"]["eligible"], n(round(E["P_T1"]["n"] * E["P_T1"]["eligible"])), n(E["P_T1"]["n"]), 100 * E["P_T2"]["eligible"], 100 * E["S"]["eligible"], 100 * E["F"]["eligible"], 100 * ctl_el, E["P_T1"]["eligible"] / ctl_el))
body.append("- **Corrected comparison, same sample as the entry** (strong parents, companions passing the measurement rules, both sides restricted to objects with the needed exposures; observed against expected from controls of the same field, filter and S/N class): "
            + "; ".join("%s arcsec %s" % (b.replace("-", " to ").replace("0.27", "0.27").replace(".00", "").replace("0.60", "0.6").replace("1.20", "1.2").replace("2.50", "2.5"), oe(sfe[b])) for b in B)
            + "; all separations %s. The entry had %s. With controls pooled over the fields: %s at 2.5 to 5 arcsec and %s in all (entry: %s and %s). Matching the controls also in the number of usable exposures gives %s and %s. "
              "For the weaker tier the corrected totals are %s (same field) and %s (pooled). With no field left out the pooled total for strong parents is %d against %.1f +- %.1f (entry: 129 against 112.5 +- 9.1)."
            % (oe(sfe[ALL]), "; ".join(oe(sfp[b]) for b in B) + "; all " + oe(sfp[ALL]), oe(poe[WIDE]), oe(poe[ALL]), oe(pop[WIDE]), oe(pop[ALL]), oe(pom[WIDE]), oe(pom[ALL]),
               oe(P["P_T2|same_field_eligible"][ALL]), oe(P["P_T2|pooled_eligible"][ALL]), af("pooled, eligible objects only", "P_T1").obs, af("pooled, eligible objects only", "P_T1").exp_from_controls, af("pooled, eligible objects only", "P_T1").exp_err))
body.append("- **Reading.** There is no excess of similar-colour companions around the parents at any separation; the surplus at 2.5 to 5 arcsec that the entry reported (and its claim sentence repeats) came from the unequal exposure coverage. "
            "Inside 1.2 arcsec the parents have fewer such companions than the controls (%s same field, %s pooled). That is not a loss of real pairs: %d of the %d control companions there are around Gaia stars with measured motion "
            "(%.1f per 1,000 eligible stars, against %.1f per 1,000 faint control sources and %.1f per 1,000 strong parents), so the control count at small separations is mostly binary stars. "
            "At 2.5 to 5 arcsec the two control classes differ the other way (%.1f per 1,000 stars, %.1f per 1,000 faint sources), so the expectation depends on the mix of controls and should not be read more finely than its error."
            % (oe(sfe[IN]), oe(poe[IN]), int(ckin.companions["S"]), int(ckin.companions.sum()), ckin.per_1000["S"], ckin.per_1000["F"], 1000 * sfe[IN]["obs"] / sfe[IN]["n_parents"],
               float(CK[np.isclose(CK.sep_lo, 2.5) & (CK.kind == "S")].per_1000.iloc[0]), float(CK[np.isclose(CK.sep_lo, 2.5) & (CK.kind == "F")].per_1000.iloc[0])))
body.append("- **Companions of any colour** (flux ratio 0.1 or more, confirmed in two exposures; needs two usable exposures in the search filter only, both sides restricted accordingly; strong and weaker tiers together, pooled controls): "
            + "; ".join("%s to %s arcsec %s" % (b.split("-")[0].rstrip("0").rstrip("."), b.split("-")[1].rstrip("0").rstrip("."), oe(AQ[b])) for b in sorted(AQ) if float(b.split("-")[0]) >= 0.29)
            + ". Against controls of the same field: %s at 1.2 to 2.5 arcsec and %s at 2.5 to 5. An excess beyond 1.2 arcsec remains, at 1.3 to 1.6 times the control expectation rather than the 2.3 to 2.4 times of the entry (%d against %.0f and %d against %.0f there)."
            % (oe(AQf["1.20-2.50"]), oe(AQf["2.50-5.00"]), AQp["1.20-2.50"]["obs"], AQp["1.20-2.50"]["exp"], AQp["2.50-5.00"]["obs"], AQp["2.50-5.00"]["exp"]))

# ---- galaxy control
if GC:
    g1 = pd.DataFrame(GC["g1like"]); aq = pd.DataFrame(GC["allq"]); GS = S["galaxy_sample"]
    gr = lambda comp, lo, cls="P_T1", T=g1: T[(T.comparison == comp) & np.isclose(T.sep_lo, lo) & (T.cls == cls) & (T.sep_hi > lo)].sort_values("sep_hi").iloc[0]
    oeg = lambda r: "%d against %.1f +- %.1f" % (r.obs, r.exp_from_controls, r.exp_err)
    gw, sw = gr("galaxy control", 2.5), gr("star and faint-source control, same fields", 2.5)
    gall = g1[(g1.comparison == "galaxy control") & (g1.cls == "P_T1") & (g1.sep_lo < 0.3) & np.isclose(g1.sep_hi, 5.0)].iloc[0]
    aqg = lambda lo, comp="galaxy control", cls="P_T1+P_T2": aq[(aq.comparison == comp) & np.isclose(aq.sep_lo, lo) & (aq.cls == cls)].iloc[0]
    reading = {"attributed to galaxy neighbours": "by the rule fixed in advance the parents' count is attributed to galaxy neighbours", "not attributed": "by the rule fixed in advance the parents exceed what galaxies show, so the count is not attributed to galaxy neighbours",
               "undecided": "by the rule fixed in advance the result is undecided"}[GC["reading"]]
    ev.append(("Inactive-galaxy control", "%s galaxies in no AGN catalogue, matched to the parents of %s in PSF magnitude (and photometric redshift in COSMOS): at 2.5 to 5 arcsec strong parents have %s expected from the galaxies; %s"
               % (n(GC["galaxies_measured"]), " and ".join(GC["fields"]), oeg(gw), GC["reading"])))
    body.append("- **Inactive-galaxy control.** For the parents of %s, %s galaxies were chosen from the same per-exposure catalogues: flagged extended, in no AGN catalogue used here, within 0.3 mag of the parent in PSF magnitude (median difference %.2f mag), "
                "15 to 150 arcsec from it (median %.0f arcsec), covered by the same exposures, and in COSMOS with a COSMOS2015 photometric redshift within 0.2 (1 + z) of the parent's (median redshift %.2f against %.2f for the parents). They went through the same cutting, "
                "fitting, thresholds and confirmation as the parents; %s were measured and %s have the needed exposures. Similar-colour companions of strong parents against the expectation from the galaxies, by field, filter and S/N class: "
                "%s arcsec; all separations %s. The same parents against stars and faint sources: %s at 2.5 to 5 arcsec. The galaxies' rate at 2.5 to 5 arcsec is %.1f sigma %s the stars' and faint sources'; %s. "
                "Companions of any colour, both tiers: %s at 1.2 to 2.5 arcsec and %s at 2.5 to 5 against galaxies, where stars and faint sources give %s and %s."
                % (" and ".join(GC["fields"]), n(GS["n"]), GS["median_abs_dm"], GS["median_dist_arcsec"], GS["median_z_gal"], GS["median_z_parent_cosmos"], n(GC["galaxies_measured"]), n(GC["galaxies_eligible"]),
                   "; ".join("%s to %s %s" % (("%.2f" % lo).rstrip("0").rstrip("."), ("%.1f" % hi).rstrip("0").rstrip("."), oeg(gr("galaxy control", lo))) for lo, hi in ((0.274, 0.6), (0.6, 1.2), (1.2, 2.5), (2.5, 5.0))), oeg(gall), oeg(sw),
                   abs(GC["galaxy_minus_star_rate_sigma"]), "above" if GC["galaxy_minus_star_rate_sigma"] > 0 else "below", reading,
                   oeg(aqg(1.2)), oeg(aqg(2.5)), oeg(aqg(1.2, "star and faint-source control, same fields")), oeg(aqg(2.5, "star and faint-source control, same fields"))))
else:
    ev.append(("Inactive-galaxy control", "not done"))
    body.append("- **Inactive-galaxy control.** Not done: the matched galaxies were chosen (%s in COSMOS and F35) but not measured." % n(S["galaxy_sample"]["n"]) if "galaxy_sample" in S else "- **Inactive-galaxy control.** Not done.")

# ---- new fields
if NEW:
    ev.append(("Fields added", NEW["evidence"])); body.append(NEW["text"])
else:
    ev.append(("Fields not read in the entry", "not done: %s (%s parents) and the rest of %s remain unread" % (", ".join(PS["fields_not_read"]), n(PS["parents_not_read"]), ", ".join(PS["fields_partly_read"]))))
    body.append("- **Fields not read in the entry.** Not done: %s (%s parents) and the unread part of %s remain unread." % (", ".join(PS["fields_not_read"]), n(PS["parents_not_read"]), ", ".join(PS["fields_partly_read"])))

# ---- injection outside COSMOS
if I35:
    fl = sorted(k.split("_")[-1] for k in I35 if k.startswith("n_F"))
    per = "; ".join("%s: half recovered at %s arcsec, %.0f per cent between 0.6 and 5 arcsec (%s injections with primary S/N of 60 or more and flux ratio 0.3 to 1)" % (
        f, ("%.2f" % I35["limit50_arcsec_q0.3_sn60_" + f]) if I35.get("limit50_arcsec_q0.3_sn60_" + f) else "no measurable separation", 100 * I35["plateau_eff_0.6_5_" + f], n(I35["n_" + f])) for f in fl)
    ev.append(("Sensitivity outside COSMOS", "injected companions on %s parents of field F35 (%s injections): %s; in COSMOS F158 the entry has %.2f arcsec and %.0f per cent" % (n(I35["model_objects"]), n(I35["model_injections"]), per, I19["limit50_arcsec_q0.3_sn60_all"], 100 * I19["plateau_eff_0.6_5_all"])))
    body.append("- **Sensitivity outside COSMOS and in F146.** The entry tested recovery only in COSMOS in F158. Here PSF-model companions were injected on %s parents of field F35 (%s injections; all search-filter exposures of each parent harvested again, measured, and selected with the thresholds of the entry). "
                "%s. In COSMOS the entry found %.2f arcsec and %.0f per cent. Recovered flux ratios have a median ratio of %.2f to the injected ones and separations scatter by %.3f arcsec."
                % (n(I35["model_objects"]), n(I35["model_injections"]), per[0].upper() + per[1:], I19["limit50_arcsec_q0.3_sn60_all"], 100 * I19["plateau_eff_0.6_5_all"], I35["q_rec_over_q_median"], I35["sep_rec_minus_sep_rms_arcsec"]))
else:
    ev.append(("Sensitivity outside COSMOS", "not done")); body.append("- **Sensitivity outside COSMOS and in F146.** Not done.")

# ---- the open companions
cv = OC["coverage"]; g5 = OC["gaia_star_5sigma"]; g3 = OC["gaia_3to5sigma"]
cvt = "; ".join("%s %d" % (k.split(" (")[0], v["with_rows_within_3arcmin"]) for k, v in cv.items())
ev.append(("The %d companions of unknown nature: redshifts" % OC["n"], "%d have a public redshift at the companion (DESI DR1, SDSS DR16, 2dFGRS, 6dFGS, GAMA DR3 and DR4, SIMBAD, NED); %d primaries do; DESI DR2 is not public" % (OC["redshift_at_companion"], OC["redshift_at_primary"])))
ev.append(("Gaia at the companion", "%d of %d companions have a Gaia DR3 source within 0.25 arcsec; %s" % (OC["gaia_at_companion"], OC["n"],
           ("%d with motion or parallax above 5 sigma (stars): %s" % (len(g5), ", ".join(t[3:] for t in g5))) if g5 else "none has a proper motion or parallax above 3 sigma (highest %.1f sigma), so none is shown to be a star" % max([abs(x) for r in OC["gaia_rows"] for x in (r["gaia_pm_sigma"], r["gaia_plx_sigma"]) if x is not None and x == x] + [0]))))
body.append("- **The %d companions of unknown nature: public redshifts.** Each position was looked up in DESI DR1 (all spectral classes), SDSS DR16 spectra, 2dFGRS, 6dFGS, GAMA DR3 and DR4, and the SIMBAD and NED answers kept from the entry. "
            "A redshift counts for a component when the catalogue position is within 0.5 arcsec of it and nearer to it than to the other. Result: %d companions have a redshift; %d primaries do (their own catalogue redshifts). "
            "Number of the %d positions with any row of each table within 3 arcmin, which shows where a survey could have answered at all: %s. Each query form was checked on a position known to be in the table. "
            "DESI DR2 is not public: neither VizieR nor the NOIRLab table service lists it. The SDSS table that answers at VizieR is DR16, not DR17 as the rules said; it holds the same optical spectra."
            % (OC["n"], OC["redshift_at_companion"], OC["redshift_at_primary"], OC["n"], cvt))
gt = "; ".join("%s (G = %.1f, proper motion %s, parallax %s)" % (r["tag"][3:], r["gaia_G"], ("%.1f sigma" % r["gaia_pm_sigma"]) if r["gaia_pm_sigma"] is not None and r["gaia_pm_sigma"] == r["gaia_pm_sigma"] else "not measured",
                                                                 ("%.1f sigma" % r["gaia_plx_sigma"]) if r["gaia_plx_sigma"] is not None and r["gaia_plx_sigma"] == r["gaia_plx_sigma"] else "not measured") for r in OC["gaia_rows"])
body.append("- **Gaia at the companion.** %d of the %d companions have a Gaia DR3 source within 0.25 arcsec: %s. %s The other %d companions are not in Gaia."
            % (OC["gaia_at_companion"], OC["n"], gt, ("Above 5 sigma, and so stars: %s." % ", ".join(t[3:] for t in g5)) if g5 else "None reaches 3 sigma in motion or parallax, so Gaia shows none of them to be a star, and for those without a measured motion it says nothing.", OC["n"] - OC["gaia_at_companion"]))
if VA:
    rows = pd.DataFrame(VA["rows"]); op = rows[rows.group == "open"]; st = rows[rows.group == "star"]
    nboth = len(VA["open_both_independently_variable"])
    ev.append(("Variability over the Roman dates", "%d of the %d could be tested (two dates with two exposures in one filter); companion variable in %d, primary in %d, both independently in %d; of %d tests on components known to be stars, %d come out variable"
               % (VA["open_objects_tested"], OC["n"], len(VA["open_companion_variable"]), len(VA["open_primary_variable"]), nboth, VA["star_component_filter_tests"], VA["star_component_filter_tests_variable"])))
    body.append("- **Variability over the Roman dates.** For every object whose field has a filter observed on two or more dates, both components were fitted in every exposure of those filters (up to three exposures per filter and date). A date counts with two usable exposures; "
                "a component is called variable when its brightest and faintest dates differ by 5 sigma and 0.10 mag, with the PSF-model term of each filter added to the errors. %d of the %d objects could be tested (%d filter series). "
                "Primary variable: %s. Companion variable: %s. Both variable in the same filter with different fractional changes: %s. The same test on %d filter series of components already classed as stars calls %d variable, "
                "which is the false-alarm level of the test. %s"
                % (VA["open_objects_tested"], OC["n"], len(op), (", ".join(t[3:] for t in VA["open_primary_variable"]) or "none"), (", ".join(t[3:] for t in VA["open_companion_variable"]) or "none"),
                   (", ".join(t[3:] for t in VA["open_both_independently_variable"]) or "none"), VA["star_component_filter_tests"], VA["star_component_filter_tests_variable"],
                   "No object acquires AGN evidence for both components from variability." if not nboth else "See the note below on the objects where both vary."))
else:
    ev.append(("Variability over the Roman dates", "not done")); body.append("- **Variability over the Roman dates.** Not done.")
LT = S["latent"] if isinstance(S.get("latent"), dict) else None
if LT:
    ev.append(("Latent-image test", "%d of the %d open companions are detected on two or more dates; for the other %d the catalogues of the one or two preceding exposures on the same detector (%d read) show no source of AB 18 or brighter within 6 pixels of the companion's pixel (brightest: AB %.1f)"
               % (LT["detected_on_two_dates"], LT["n"], LT["single_date_tested"], LT["predecessor_catalogues_checked"], LT["brightest_ab_within_6px"])))
    body.append("- **Latent images (persistence).** A saturated star leaves a latent image at the same detector pixel in the next one or two exposures, which can imitate a faint source seen in several filters of one visit. "
                "%d of the %d open companions were detected in the search on two or more dates and cannot be that. For each of the other %d, the companion's detector pixel was computed in up to six of its detection exposures, and the L4 catalogue of the same detector "
                "was read for the one or two exposures taken just before (%d catalogues; %d preceding exposures could not be checked). %s The brightest source within 6 pixels in any of them is AB %.1f (%s), far too faint to saturate. "
                "A star so saturated that the catalogue omits it would escape this test."
                % (LT["detected_on_two_dates"], LT["n"], LT["single_date_tested"], LT["predecessor_catalogues_checked"], LT["predecessors_not_checked"],
                   "None has a source of AB 18 or brighter within 6 pixels of that pixel." if not LT["latent_possible"] else "A source of AB 18 or brighter lies within 6 pixels for: %s." % ", ".join(t[3:] for t in LT["latent_possible"]),
                   LT["brightest_ab_within_6px"], LT["brightest_ab_within_6px_tag"][3:]))
f42 = OC["F42_00075"]
ev.append(("F42_00075", "unchanged: no public spectrum or redshift of either component beyond the Gaia quasar-candidate redshift of the primary; no survey queried has any row within 3 arcmin; the companion is not in Gaia; one Roman date only, so no variability test"))
body.append("- **F42_00075** (322.21388, -25.02848; companion at 1.23 arcsec). Nothing new: none of the redshift tables has any row within 3 arcmin of it (SDSS and DESI DR1 have no source of any kind there; 2dFGRS, 6dFGS and GAMA have no galaxy there), "
            "SIMBAD has nothing within 10 arcsec and NED only the WISE source of the primary. The companion is not in Gaia DR3 (the nearest Gaia source, %.2f arcsec from it, is the primary). The field was observed on one date, so variability cannot be tested. "
            "%sIt remains a quasar candidate with a compact companion of unknown nature; a spectrum of the companion is still what would decide it."
            % (f42["summary"]["nearest_gaia_to_companion_arcsec"], ("It is not a latent image: in its %d detection exposures it sits at two detector positions about %s pixels apart, and none of the %d preceding exposures has any catalogued source within 6 pixels of either (brightest within 40 pixels: AB %.1f). "
               % (LT["F42_00075"]["n_detection_exposures"], n(round(max(np.hypot(a["x"] - b["x"], a["y"] - b["y"]) for a in LT["F42_00075_pixels"] for b in LT["F42_00075_pixels"]), -2)), LT["F42_00075"]["predecessors_checked"], LT["F42_00075"]["brightest_ab_within_40px"])) if LT else ""))

body.append("\n## Statements of the entry that this replaces")
body.append("- Claim sentence and evidence row \"Against controls, 2.5 to 5 arcsec\": \"45 against 19.1 +- 2.7\" becomes %s; there is no excess." % oe(sfe[WIDE]))
body.append("- Evidence row \"Against controls, inside 1.2 arcsec\": \"3 seen, 9.1 expected\" becomes %s." % oe(sfe[IN]))
body.append("- \"Real against control\": the same-field series 3 / 9.1, 13 / 7.5, 45 / 19.1 becomes %s; the pooled series 4 / 10.8, 15 / 14.6, 50 / 29.5 becomes %s. The weaker-tier totals 8 against 10.3 and 8 against 9.9 become %s and %s."
            % (", ".join("%d / %.1f" % (sfe[b]["obs"], sfe[b]["exp"]) for b in (IN, "1.20-2.50", WIDE)), ", ".join("%d / %.1f" % (poe[b]["obs"], poe[b]["exp"]) for b in (IN, "1.20-2.50", WIDE)),
               oe(P["P_T2|same_field_eligible"][ALL]), oe(P["P_T2|pooled_eligible"][ALL])))
body.append("- \"What the excess is\": 75 against 37, 276 against 114 and 806 against 344 become %s, %s and %s; the excess of companions of any colour beyond 1.2 arcsec is real in direction but about half as large."
            % (oe(AQ["0.60-1.20"]), oe(AQ["1.20-2.50"]), oe(AQ["2.50-5.00"])))
body.append("- \"Inferred\": \"no more than 40 companions beyond the control expectation, 1.2 per cent of 3,218\" becomes no more than %.0f, which is %.1f per cent of the %s strong parents that have the needed exposures and a control cell. "
            "The remark that most of the excess lies beyond 2.5 arcsec falls away." % (ul["n"], 100 * ul["frac_of_eligible_parents"], n(ul["n_parents"])))
body.append("- The rules file attached to the entry says, in a note dated 2026-12-12 03:47 UTC, that two objects fetched only as positive controls were in the pooled comparison. They were not: rerun with both removed, every table is identical. The note is corrected in the rules file attached here.")
body.append("- Not changed: the parent counts, the 61 companions and their outcomes, the grades, the thresholds, the injection results in COSMOS, the positive controls, the search without a parent catalogue.")

body.append("\n## Limits and what was not checked")
A8 = S["a8_per_eligible_control"]
lim = ["Amendment A8 of the entry (three fields left out because their controls have such companions at more than 0.10 per object) was decided with the uncorrected per-object rates and is not re-decided here. Looked at after the fact, per eligible control object the fields above 0.10 are %s; the highest of the others is %s at %.3f (%d companions on %d eligible controls)."
       % (", ".join("%s (%.2f)" % (r["field"], r["per_eligible_control"]) for r in A8["fields_above_0p10"]), A8["highest_other"][0]["field"], A8["highest_other"][0]["per_eligible_control"], A8["highest_other"][0]["control_companions"], A8["highest_other"][0]["controls_eligible"]),
       "Stars and faint unresolved sources are still not a control for the neighbours galaxies have, and the two classes differ from each other by up to three times in companion rate. The corrected comparison removes a bias; it does not make the controls a fair model of the parents."]
if GC:
    lim.append("The galaxy control is matched in PSF magnitude, not in stellar mass or environment; outside COSMOS it is not matched in redshift; the galaxies are brighter in total light than in PSF flux (median %.1f against %.1f mag), so a companion of a given flux is a smaller fraction of the galaxy. Field F33, the third field with a second filter and many parents, was not done." % (S["galaxy_sample"]["median_m_kron"], S["galaxy_sample"]["median_m_psf"]))
lim.append(("No spectrum of any companion exists in the surveys queried. %d of the %d open companions could not be tested for variability (one date only, or fewer than two usable exposures on a second date): %s."
            % (len(VA["open_not_testable"]), OC["n"], ", ".join(t[3:] for t in VA["open_not_testable"]))) if VA else "No spectrum of any companion exists in the surveys queried.")
lim.append("The steps were run one by one under a shared machine's load limit; the sequence in `run_all.sh` records the order but was not re-executed end to end.")
lim += S.get("extra_limits", [])
body += ["- " + x for x in lim]

# ---------------------------------------------------------------- plot: observed against the two expectations
cen = {"0.27-0.60": 0.405, "0.60-1.20": 0.849, "1.20-2.50": 1.732, "2.50-5.00": 3.536}        # geometric centres of the bins
series = [dict(label="Strong parents with the needed exposures (observed)", color="#257de0", style="points", points=[[cen[b], sfe[b]["obs"], round(float(np.sqrt(max(sfe[b]["obs"], 1))), 2)] for b in B]),
          dict(label="Expected from controls with the needed exposures (corrected)", color="#f47230", style="line+points", points=[[cen[b], round(sfe[b]["exp"], 2), round(sfe[b]["err"], 2)] for b in B]),
          dict(label="Expected as in the entry, for all its strong parents (every control counted)", color="#00b894", style="line+points", points=[[cen[b], round(sfp[b]["exp"], 2), round(sfp[b]["err"], 2)] for b in B])]
plot = dict(mode="scatter", x_label="Separation (arcsec, bin centre)", y_label="Similar-colour companions per separation bin", x_log=True, series=series)
json.dump(plot, open(AT + "/plot_series.json", "w"), indent=1)

# ---------------------------------------------------------------- attachments
shutil.copy(W + "/RULES_followup_2026-12-12.md", AT + "/RULES_followup_2026-12-12.md"); shutil.copy(W + "/RULES_2026-12-11.md", AT + "/RULES_2026-12-11_with_corrected_note.md")
shutil.copy(W + "/fu/summary.json", AT + "/followup_summary.json")


def bundle(out, files):
    """Concatenate small tables into one text file, each under a line '### <original name>'."""
    with open(out, "w") as f:
        for src, name in files:
            if os.path.exists(src):
                f.write("### %s\n" % name); f.write(open(src).read().rstrip("\n") + "\n\n")


comp = [(SEL + "/compare/eligibility.csv", "published sample: eligibility.csv"), (SEL + "/compare/g1like_SF.csv", "published sample: g1like_SF.csv"), (SEL + "/compare/rates_allq_SF.csv", "published sample: rates_allq_SF.csv"),
        (SEL + "/compare/control_companions_by_kind.csv", "published sample: control_companions_by_kind.csv"), (SEL + "/compare_allfields/g1like_SF.csv", "published sample, no field left out: g1like_SF.csv"),
        (W + "/sel_pubfix/g1like_vs_controls.csv", "published sample, the two positive-control-only objects removed (14_grade.py --dropobj): g1like_vs_controls.csv"),
        (W + "/sel_pubfix/g1like_field_matched.csv", "published sample, the two positive-control-only objects removed: g1like_field_matched.csv")]
for nm in ("eligibility.csv", "g1like_SF.csv", "rates_allq_SF.csv", "control_companions_by_kind.csv", "g1like_G.csv", "rates_allq_G.csv", "galaxy_reading.json"):
    comp.append((SEL2 + "/compare/" + nm, "updated sample (new fields, galaxy control): " + nm))
bundle(AT + "/comparison_tables.txt", comp)
shutil.copy(SEL + "/open_cases/summary.csv", AT + "/open_companions.csv")
bundle(AT + "/open_companions_tables.txt", [(SEL + "/open_cases/redshifts.csv", "redshifts.csv (every catalogue redshift within 6 arcsec)"), (SEL + "/open_cases/coverage.csv", "coverage.csv (rows of each table within 3 arcmin; control queries)"),
                                            (SEL + "/open_cases/gaia.csv", "gaia.csv"), (SEL + "/open_cases/latent_summary.csv", "latent_summary.csv"), (SEL + "/open_cases/latent.csv", "latent.csv (every preceding exposure checked)"), (SEL + "/open_cases/desi_dr2_check.txt", "desi_dr2_check.txt"), (W + "/fu/variability_targets.csv", "variability_targets.csv"),
                                            (SEL + "/open_cases/variability.csv", "variability.csv"), (SEL + "/open_cases/variability_dates.csv", "variability_dates.csv")])
labels = {"RULES_followup_2026-12-12.md": "Rules of this follow-up, written before any new measurement, with dated amendments and whether results had been seen",
          "RULES_2026-12-11_with_corrected_note.md": "Rules file of the entry with the corrected note appended", "followup_summary.json": "Every number quoted here",
          "comparison_tables.txt": "Parents against controls in the published and the corrected form, per separation bin; eligibility; control companions by class; the galaxy control (concatenated tables)",
          "open_companions.csv": "The companions of unknown nature: redshifts and Gaia at each component", "open_companions_tables.txt": "Catalogue rows, survey coverage, control queries, Gaia, and the date-by-date photometry (concatenated tables)",
          "plot_series.json": "The plotted points"}
if os.path.exists(W + "/gal/galaxies.csv"):
    G = pd.read_csv(W + "/gal/galaxies.csv"); G.round(5).to_csv(AT + "/galaxy_control_sample.csv", index=False); labels["galaxy_control_sample.csv"] = "The matched galaxies: position, parent, magnitudes, redshifts"
if os.path.exists(W + "/inj_F35/efficiency.csv"):
    shutil.copy(W + "/inj_F35/efficiency.csv", AT + "/injection_efficiency_F35.csv"); labels["injection_efficiency_F35.csv"] = "Recovery of injected companions in field F35 by filter, separation, flux ratio and primary S/N"
for src, name, lab in S.get("extra_attachments", []):
    if os.path.exists(src): shutil.copy(src, AT + "/" + name); labels[name] = lab
os.makedirs(AT + "/code")
code = {"run_all.sh": "Command sequence of the entry and of this follow-up", "05_harvest.py": "Cutouts (data-quality array now read one request at a time)", "07_select.py": "Selection (frozen thresholds, extra objects)",
        "10_dossier.py": "All-exposure photometry of one object (filter option)", "14_grade.py": "Grades and the published control statistics (object removal, galaxy class)", "19_report.py": "Counts (follow-up harvest included)",
        "21_galaxies.py": "Choice of the matched inactive galaxies", "22_open_cases.py": "Public redshifts and Gaia at the open companions", "24_compare.py": "Corrected comparison with controls; galaxy control",
        "25_variability.py": "Date-to-date variability of both components", "27_latent.py": "Latent-image test of the open companions", "26_followup_summary.py": "Collects the numbers", "gated.sh": "Load-gated job starter"}
for c in code: shutil.copy("code/qsopair/" + c, AT + "/code/" + c)
shutil.copy(D + "/make_followup.py", AT + "/code/make_followup.py"); code["make_followup.py"] = "Assembles this follow-up from the tables"
front = dict(parent=PARENT, id=SLUG, title=title, kind="correction", author="@pmcao, Anna Cao, Alex Cao", date="2026-12-12", summary=summary, plot=plot,
             evidence=[dict(label=a, value=b) for a, b in ev],
             reproduce=dict(command="sh %scode/run_all.sh" % F, files=[dict(path=F + a, label=b) for a, b in labels.items()] + [dict(path=F + "code/" + a, label=b) for a, b in code.items()],
                            data_inputs="Roman WFI L2 calibrated images and L4 per-exposure catalogues of the commissioning programs (public STScI bucket, roman/public), read 2026-12-11 and 2026-12-12; the tables of the entry; "
                                        "DESI DR1, SDSS DR16, 2dFGRS, 6dFGS, GAMA DR3/DR4, COSMOS2015 and Gaia DR3 through VizieR mirrors; SIMBAD and NED answers kept from the entry"))
txt = "---\n" + yaml.safe_dump(front, sort_keys=False, allow_unicode=True, width=200) + "---\n\n" + "\n".join(body) + "\n"
open(D + "/%s.md" % SLUG, "w").write(txt)
nf = sum(len(fs) for _, _, fs in os.walk(AT)) + len(glob.glob(AS + "/*")); nb = sum(os.path.getsize(os.path.join(r, f)) for r, _, fs in os.walk(D) for f in fs if "/attach" in r or "/assets" in r)
print(len(title), "chars in title;", len(summary), "chars in summary;", len(ev), "evidence rows;", nf, "attached files;", nb // 1024, "KB; not done:", [a for a, b in ev if b.startswith("not done")])
