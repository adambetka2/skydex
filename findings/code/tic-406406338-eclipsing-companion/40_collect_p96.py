"""[p96 copy of 40_collect_p99.py (published with tic-121288508-eclipsing-companion); changed: star 406406338, sector 96, the TOIs/CTOIs in the vetting queue, all 6 unlisted pixel-clean stars in the all-sector check.] Merges the per-candidate outputs for
TIC 406406338 into one results file and one novelty file, and the sector-level numbers (selection counts, mirrored-flux control,
blind TOI recovery, triage and pixel verdicts, all-sector check of the 6 unlisted pixel-clean stars, centroid-method control on 6 known TOIs
of sector 96) into search_s96.json. Differences from the p93 version: star and sector, no pre-vetting pass (the official run had no
lookup errors), Gaia DR3 FLAME parameters, the hand-run lookups (cand/extra_lookups_<tic>.json). Usage: 40_collect_p96.py <outdir>"""
import sys, os, json, glob, csv
o = sys.argv[1]; os.makedirs(o, exist_ok=True); tic = "406406338"
J = lambda f: json.load(open(f)) if os.path.exists(f) else "missing: " + f
rows = lambda f: list(csv.DictReader(open(f))) if os.path.exists(f) else []
def mc(f):
    x = J(f)
    if not isinstance(x, dict): return x
    return {k: v for k, v in x.items() if k not in ("b_hist",)} | dict(b_hist=x.get("b_hist"))
deep = {r["tic"]: r for r in rows("deep_a/deep.csv") + rows("deep_b/deep.csv")}; vet = {r["tic"]: r for r in rows("vetted.csv")}
R = dict(tic=int(tic), detection_sector_96=vet.get(tic), all_sector_check=deep[tic], transit_fit_grid_28=J("deep/fit_%s.json" % tic),
         density_prior_mcmc=dict(prior_TIC=mc("arch/fitmc_%s_TIC.json" % tic), prior_Gaia_FLAME=mc("arch/fitmc_%s_Gaia.json" % tic), free_density=mc("arch/fitmc_%s_free.json" % tic)),
         per_transit=J("cand/candidate_%s.json" % tic), per_transit_chi2_null=J("cand/pertransit_null_%s.json" % tic),
         ephemeris_timing=J("cand/timing_%s.json" % tic), secondary_odd_even=J("cand/secondary_%s.json" % tic), centroid_sky=J("cand/centroid_%s.json" % tic),
         host_cmd=J("cand/hr_p96.json").get(tic) if isinstance(J("cand/hr_p96.json"), dict) else None,
         stellar_TIC=open("tic_params.txt").read().splitlines()[-2:] if os.path.exists("tic_params.txt") else None, stellar_gaia_dr3_flame=J("cand/flame_%s.json" % tic),
         gaia_dr4_dr3=J("gaia_dr4_p96.json")["stars"][tic], ground_archives=J("cand/archives_%s.json" % tic),
         gaia_dr4_epoch_photometry=J("cand/gaia_epochs_%s.json" % tic))
json.dump(R, open(os.path.join(o, "results_%s.json" % tic), "w"), indent=1, default=str)
nov = {r["tic"]: r for r in rows("novelty_p96.csv")}; NL = J("novelty_log_p96.json"); PT = J("planet_tables_p96.json"); PO = J("positional_p96.json"); DC = J("cand/dr4_cone.json")
N = dict(tic=int(tic), per_star_lookups=nov.get(tic), lookup_controls=NL.get("controls") if isinstance(NL, dict) else NL,
         planet_lists_by_tic=next((r for r in rows("planet_lists_p96.csv") if r["tic"] == tic), None), planet_list_controls=J("planet_lists_p96_controls.json"),
         positional_60as=PO["stars"].get(tic), positional_controls=PO["controls"], vizier_planet_tables=PT["stars"].get(tic), vizier_planet_tables_controls=PT["controls"],
         gaia_dr4_cone_21as=DC["stars"][tic], gaia_dr4_cone_controls=DC["controls"], gaia_dr4_flag_control_FU_Pup=J("gaia_dr4_p96.json").get("control_FU_Pup"),
         hand_run_lookups=J("cand/extra_lookups_%s.json" % tic))
json.dump(N, open(os.path.join(o, "novelty_%s.json" % tic), "w"), indent=1, default=str)
sel = open("select.log").read(); i = sel.index("{"); j = sel.index("\n}\n", i) + 2; S = dict(selection_mirror_recovery=json.loads(sel[i:j]))
try: S["rule_E"] = json.loads(sel.split("\n}\n")[1].strip().splitlines()[0])
except Exception: pass
S["triage"] = J("counts_triage.json"); S["vetting"] = J("counts_vet.json")
S["official_run"] = "proc_sector.sh 96 s0096 via p96_run.sh, 2026-12-12 04:38-05:02 EST: six VizieR positive controls passed before and after, kostov.csv written, 0 lookup errors"
S["clean"] = [r["tic"] for r in rows("clean.csv")]
S["tois_ctois_in_queue"] = {"141768070": "TOI 842.01 / CTOI", "399571743": "TOI 6845.01", "20897611": "TOI 2383.01", "89544985": "TOI 2389.01", "453100296": "TOI 2650.01", "358070912": "TOI 3261.01", "230980206": "TOI 2649.01 / CTOI", "139357541": "TOI 328.01", "231833236": "TOI 2648.01", "234489976": "TOI 2308.01", "229810162": "CTOI 229810162.01", "150105822": "CTOI 150105822.01", "305048116": "TOI 362.01 (search at half period)", "326522874": "TOI 2376.01", "144276942": "TOI 361.01", "9102327": "TOI 313.01 (FP)"}
S["all_sector_check_unlisted_leads"] = [{k: r.get(k) for k in ("tic", "qlp_sectors", "P", "depth", "depth_snr", "odd_even_sigma", "secondary_sigma", "secondary_phase", "per_sector", "rp_rjup", "ruwe", "grade", "trap_T14_d", "trap_flat_fraction")} | dict(pixel_verdict=vet.get(r["tic"], {}).get("verdict"), nearest_capable_sep=vet.get(r["tic"], {}).get("nearest_capable_sep")) for r in deep.values()]
S["centroid_method_control_known_TOIs_s96"] = {}
for f in sorted(glob.glob("cand/ctrl_centroid_*.json")):
    c = json.load(open(f)); s = c["sectors"][0]; p = c["positions"][0] if c["positions"] else {}
    S["centroid_method_control_known_TOIs_s96"][str(c["tic"])] = dict(east=s.get("east_arcsec"), north=s.get("north_arcsec"), err_east=s.get("err_east"), err_north=s.get("err_north"), star_east=p.get("east"), star_north=p.get("north"), events=s.get("events"))
json.dump(S, open(os.path.join(o, "search_s96.json"), "w"), indent=1, default=str)
print("ok", os.listdir(o))
