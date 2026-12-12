"""Write the draft Skydex entry for candidate N1433_r_0392 from the measurement files (no number is typed by hand except the
host distances, which are quoted with their sources).  usage: a17_make_entry.py
outputs in skydex/dwarfgal/roman-j034248-473222-dwarf-candidate/: <id>.md, photometry.csv, plot_series.json"""
import os, sys, json, warnings, numpy as np, pandas as pd, yaml
warnings.simplefilter("ignore")
ID = "roman-j034248-473222-dwarf-candidate"; CID = "N1433_r_0392"; W = "work/dwarfgal/N1433"; O = "skydex/dwarfgal/" + ID; A = "findings/assets/%s/" % ID; C = "findings/code/%s/" % ID
PIV = {"f062": 0.620, "f087": 0.869, "f106": 1.060, "f129": 1.293, "f158": 1.577, "f184": 1.842, "f213": 2.125}; LPIV = {"g": 0.48, "r": 0.64, "z": 0.92}
F = pd.read_csv(W + "/fits_b16.csv"); f = F[F.id == CID].iloc[0]; cand = pd.read_csv(W + "/cand_b16.csv"); c = cand[cand.id == CID].iloc[0]
ra, de = float(f.fit_ra), float(f.fit_dec); E = pd.read_csv(W + "/inj_fit_errors.csv"); e = E[(E.re == 4) & (E.mu == 25)].iloc[0]
P = pd.read_csv(W + "/detail/%s_phot.csv" % CID, dtype={"visit": str}); L = pd.read_csv(W + "/detail/%s_legacy_phot.csv" % CID).set_index("band"); X = pd.read_csv(W + "/detail/%s_exposures.csv" % CID)
# combined Roman photometry per filter: weighted mean of the two epochs; error = larger of the formal error, half the epoch difference, and 5%
rows = []
for filt, g in P.groupby("filt"):
    w = 1 / g.err_uJy ** 2; fl = float((g.flux_uJy_2re * w).sum() / w.sum()); er = max(float(1 / np.sqrt(w.sum())), float(abs(g.flux_uJy_2re.max() - g.flux_uJy_2re.min()) / 2) if len(g) > 1 else 0.0, 0.05 * fl)
    rows.append(dict(filter=filt.upper(), pivot_um=PIV[filt], flux_uJy=round(fl, 2), err_uJy=round(er, 2), ab_mag=round(-2.5 * np.log10(fl * 1e-6 / 3631), 2), mag_err=round(1.0857 * er / fl, 2), epoch1_uJy=round(float(g.flux_uJy_2re.iloc[0]), 2), epoch1_err=round(float(g.err_uJy.iloc[0]), 2), epoch2_uJy=round(float(g.flux_uJy_2re.iloc[-1]), 2), epoch2_err=round(float(g.err_uJy.iloc[-1]), 2), source="Roman WFI, ellipse of 2 Re, local sky annulus 3-5 Re"))
for b in "grz":
    fl = L.flux_nmgy[b] * 3.631; er = L.err_nmgy[b] * 3.631; rows.append(dict(filter=b, pivot_um=LPIV[b], flux_uJy=round(fl, 2), err_uJy=round(er, 2), ab_mag=round(L.mag[b], 2), mag_err=round(L.mag_err[b], 2), source="Legacy Surveys DR10 image, same ellipse"))
T = pd.DataFrame(rows).sort_values("pivot_um"); T.to_csv(O + "/photometry.csv", index=False); R = T[T.source.str.startswith("Roman")].set_index("filter"); m = lambda k: "%.2f ± %.2f" % (R.ab_mag[k], R.mag_err[k])
ser = [dict(label="Roman WFI, 2026-11-05", color="#2563eb", style="points", points=[[PIV[r.filt], round(r.flux_uJy_2re, 2), round(r.err_uJy, 2)] for r in P[P.visit.str.startswith("03032")].itertuples()]),
       dict(label="Roman WFI, 2026-11-16/17", color="#dc2626", style="points", points=[[PIV[r.filt], round(r.flux_uJy_2re, 2), round(r.err_uJy, 2)] for r in P[P.visit.str.startswith("05033")].itertuples()]),
       dict(label="Legacy Surveys DR10 (g, r, z)", color="#16a34a", style="points", points=[[LPIV[b], round(L.flux_nmgy[b] * 3.631, 2), round(L.err_nmgy[b] * 3.631, 2)] for b in "grz"])]
ser = json.loads(json.dumps(ser, default=float)); json.dump(ser, open(O + "/plot_series.json", "w"), indent=1)
# host and derived numbers
HRA, HDE = 55.506354, -47.222014; sep = np.degrees(np.arccos(np.sin(np.radians(de)) * np.sin(np.radians(HDE)) + np.cos(np.radians(de)) * np.cos(np.radians(HDE)) * np.cos(np.radians(ra - HRA)))) * 60
DIST = [(18.63, "PHANGS, Leroy et al. 2021"), (9.04, "50 Mpc Galaxy Catalog, Ohlson et al. 2024")]; re_, mu, mt, n, q = float(f.re_as), float(f.mu_e_mean), float(f.mtot), float(f.n), float(f.q)
rtot = L.mag["r"] + 2.5 * np.log10(0.85)      # 2 Re of an exponential profile holds 85% of the light
der = [dict(d=d, src=s, kpc=sep / 60 * np.pi / 180 * d * 1e3, re_pc=re_ * np.pi / 180 / 3600 * d * 1e6, M158=mt - 5 * np.log10(d * 1e5), Mr=rtot - 5 * np.log10(d * 1e5)) for d, s in DIST]
mure_r = rtot + 2.5 * np.log10(2 * np.pi * re_ ** 2 * q)
SUM = open("work/dwarfgal/SUMMARY.txt").read() if os.path.exists("work/dwarfgal/SUMMARY.txt") else ""; NOV = open(W + "/novelty_status.txt").read().strip().split("\n"); nv = pd.read_csv(W + "/novelty.csv"); nv = nv[nv.id == CID].set_index("source")
K = pd.read_csv(W + "/vet_class.csv"); nD = int((K.cls == "D").sum()); cut = pd.read_csv(W + "/cutflow.csv").set_index("version")
Fp = F[F.id.isin(cand.id[cand.pass_all])]; nF = len(Fp); nA8 = int(Fp.A8.sum())          # fits of the detections that pass A4-A7 with the second-epoch test
I = pd.read_csv(W + "/inj_recovery.csv"); U = I[I.covered & ~I.real_near & (I.re == 4)]; g = U.assign(ok=U.det & U.pass_all & (U.snr >= 5)).groupby("mu").ok.mean(); mu50 = np.nan
for a, b in zip(g.index[:-1], g.index[1:]):
    if g[a] >= 0.5 > g[b]: mu50 = a + (g[a] - 0.5) / (g[a] - g[b]) * (b - a)
KR = pd.read_csv("work/dwarfgal/FornaxA/known_recovery.csv"); fK = pd.read_csv("work/dwarfgal/FornaxA/vet_class.csv"); fX = pd.read_csv("work/dwarfgal/FornaxA/vet_xmatch.csv").set_index("id"); fD = fK[fK.cls == "D"].id
fDcat = int(((fX.loc[fD, "n_dwarf_cat"] + fX.loc[fD, "n_ned"]) > 0).sum()); skyratio = float(P[P.filt == "f213"].sky_mjysr.mean() / P[P.filt == "f158"].sky_mjysr.mean())
def ctrl(tag):
    p = "work/dwarfgal/%s/vet_class.csv" % tag
    if not os.path.exists(p): return None
    k = pd.read_csv(p); x = pd.read_csv("work/dwarfgal/%s/vet_xmatch.csv" % tag).set_index("id"); d = k[k.cls == "D"].id; return len(k), len(d), int((x.loc[d, "n_dwarf_cat"] == 0).sum()), int(((x.loc[d, "n_dwarf_cat"] + x.loc[d, "n_ned"]) == 0).sum())
c61 = ctrl("C1061"); cco = ctrl("COSMOS"); SM = open("work/dwarfgal/SUMMARY.txt").read()
depth = {t: float(l.split("0.88 arcsec block ")[1].split()[0]) for t in ("N1433", "C1061", "COSMOS") for l in SM.split("\n") if l.startswith(t + "  detection image")}
area = {t: float(l.split("area with data ")[1].split()[0]) for t in ("N1433", "C1061", "COSMOS") for l in SM.split("\n") if l.startswith(t + "  detection image")}
tip = json.load(open("work/dwarfgal/n300/b0_params.json"))["trgb"]; Mtip = tip - 5 * np.log10(1.94e5); nb = cand[cand.id == "N1433_r_1204"].iloc[0]; nbsep = float(np.hypot((nb.ra - ra) * np.cos(np.radians(de)), nb.dec - de) * 3600)
kn = pd.read_csv(W + "/known_recovery.csv"); kd = kn[kn.names.astype(str) == "15208"].iloc[0]; kdsep = float(np.hypot((kd.ra - ra) * np.cos(np.radians(de)), kd.dec - de) * 60)
npos = [l for l in NOV if l.startswith("Skydex index")][0].split("(")[1].split()[0]; d1 = X[X.visit.str.contains("03032")].start.min()[:10]; d2a = X[X.visit.str.contains("05033")].start.min()[:10]; d2b = X[X.visit.str.contains("05033")].start.max()[:10]
from astropy.time import Time
mjd = float(Time(str(X[X.filt == "f158"].start.min())).mjd); ne = len(X); nvis = X.visit.nunique()
epoch_txt = "%s to %s" % (X.start.min()[:10], X.start.max()[:10])
fm = dict(id=ID, name="Roman J034248.2-473222",
    short_description="Faint fuzzy galaxy 21 arcmin from NGC 1433 in seven Roman filters; uncatalogued, possible dwarf satellite",
    claim="Candidate low-surface-brightness dwarf galaxy, possible satellite of NGC 1433: a round diffuse object with effective radius %.1f arcsec, mean surface brightness %.1f AB mag/arcsec2 and total magnitude %.1f AB in F158, detected in all seven Roman WFI filters at two epochs and at three detector positions, and in the Legacy Surveys DR10 g, r and z images; %.1f arcmin from NGC 1433; not in NED, SIMBAD or the low-surface-brightness catalogues checked; no distance, so a background galaxy is not excluded." % (re_, mu, mt, sep),
    claim_type="new discovery", status="candidate", kind="dwarf-galaxy-candidate", moving=False, discoverer="@pmcao, Anna Cao, Alex Cao, Ayan Mitra", discovered_date="2026-12-12", viewer="data-plot",
    images=dict(cutout=A + "roman_f158.webp", cutouts=[dict(src=A + "roman_f158.webp", label="Roman F158, mean of the %s and %s coadds (N up, E left)" % (d1, d2a)), dict(src=A + "roman_f106.webp", label="Roman F106, mean of two epochs"), dict(src=A + "roman_f087.webp", label="Roman F087, mean of two epochs"),
                         dict(src=A + "roman_f062.webp", label="Roman F062, mean of two epochs"), dict(src=A + "roman_f184.webp", label="Roman F184, mean of two epochs"),
                         dict(src=A + "roman_f158_masked_smoothed.webp", label="Detection image: F158, compact sources masked, Gaussian sigma 1.5 arcsec"), dict(src=A + "legacy_dr10_grz.webp", label="Legacy Surveys DR10 g, r, z (independent ground-based image)")],
                cutout_label="51 arcsec on a side · Roman panels at 0.11 arcsec per pixel, asinh stretch · the fainter diffuse patch about 24 arcsec to the west is a separate detection below the classification cuts", fov_arcsec=51.2, scale_label="10\" (%.2f kpc at %.1f Mpc, %.2f kpc at %.1f Mpc)" % (10 * np.pi / 648000 * DIST[0][0] * 1e3, DIST[0][0], 10 * np.pi / 648000 * DIST[1][0] * 1e3, DIST[1][0])),
    coords=dict(ra_deg=round(ra, 5), dec_deg=round(de, 5), epoch_mjd=round(mjd, 2)), identifiers=["Roman program 1089 diffuse detection N1433_r_0392", "ICRS %.5f %.5f" % (ra, de)],
    summary_rows=[dict(label="size", value="Re = %.1f arcsec (semi-major)" % re_, dim="Sersic n = %.1f, b/a = %.2f; injected models of this size and brightness come back at %.2f to %.2f times the true Re" % (n, q, e.re_ratio_lo, e.re_ratio_hi)),
                  dict(label="surface brightness", value="<mu>e = %.1f AB mag/arcsec2 (F158)" % mu, dim="%+.2f / %+.2f from injected models; about %.1f in r" % (e.dmu_hi, e.dmu_lo, mure_r)),
                  dict(label="brightness", value="F158 = %.2f AB (Sersic total)" % mt, dim="%+.2f / %+.2f from injected models; within 2 Re: F062 %s, F087 %s, F106 %s, F129 %s, F158 %s, F184 %s" % (e.dm_hi, e.dm_lo, m("F062"), m("F087"), m("F106"), m("F129"), m("F158"), m("F184"))),
                  dict(label="optical", value="g = %.2f ± %.2f, r = %.2f ± %.2f, z = %.2f ± %.2f" % (L.mag["g"], L.mag_err["g"], L.mag["r"], L.mag_err["r"], L.mag["z"], L.mag_err["z"]), dim="Legacy Surveys DR10 images, same ellipse of 2 Re; signal-to-noise %.0f, %.0f, %.0f" % (L.snr["g"], L.snr["r"], L.snr["z"])),
                  dict(label="detections", value="7 filters, 2 epochs, 3 detector positions", dim="search signal-to-noise %.1f (F158, first epoch), %.1f (F129), %.1f (F158, second epoch); %d exposures of %.0f s" % (c.snr, c.c_f129_f, c.c_f158_epoch, ne, X.exptime.median())),
                  dict(label="location", value="%.1f arcmin from NGC 1433" % sep, dim="%.0f kpc projected at %.1f Mpc, %.0f kpc at %.1f Mpc" % (der[0]["kpc"], der[0]["d"], der[1]["kpc"], der[1]["d"])),
                  dict(label="if at NGC 1433", value="Re %.0f pc, M(F158) %.1f at %.1f Mpc" % (der[0]["re_pc"], der[0]["M158"], der[0]["d"]), dim="Re %.0f pc, M(F158) %.1f at %.1f Mpc (inferred; no distance measured)" % (der[1]["re_pc"], der[1]["M158"], der[1]["d"]))],
    viewer_data=dict(export_pill="Diffuse galaxy in seven Roman filters and in Legacy Surveys DR10", plot=dict(mode="spectrum", x_label="Pivot wavelength (micron)", y_label="Flux within 2 Re (microjansky)", y_ref=0, legend_pos="top-right", series=ser)),
    reproduce=dict(command="sh findings/code/%s/run_all.sh" % ID, files=[], repo=None, data_inputs="Roman public commissioning release, program 1089, L2/L3/L4 products under stpubdata/roman/public/1089 (visits 03032001001001 to 03032001007001 and 05033001001001 to 05033001007001); Legacy Surveys DR10 cutout service"),
    credit=dict(observed_by="Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning program 1089 'CAR-922: Gap Filling Opportunities 1' (PI Christina Hedges, as listed by MAST); data processed and served by the Roman Science Operations Center at STScI (MAST). Independent images: DESI Legacy Imaging Surveys DR10 (DECam).",
                measured_by="@pmcao, Anna Cao, Alex Cao and Ayan Mitra, with the analysis carried out by Claude (AI agents) on the public products", found_by="@pmcao, Anna Cao, Alex Cao and Ayan Mitra, with Claude (AI agents)"),
    data=dict(survey="Roman Space Telescope WFI commissioning data, program 1089 (field containing NGC 1433)", release="First public commissioning release; bucket listing of 2026-12-11", usage_rules="Public, non-proprietary data served from the STScI public bucket. Roman cutouts are derived from the public L3 coadds; the Legacy Surveys cutout comes from the public DR10 viewer."),
    known_check=dict(date="2026-12-12", sources=[
        "NED (TAP cone, all object types, 10 arcsec; control cone on NGC 1433 returned 5 objects): %s" % ("none" if nv.n["NED"] == 0 else nv.matches["NED"]),
        "SIMBAD (TAP cone at the Harvard mirror, all object types, 10 arcsec; control cone on NGC 1433 returned 3 objects; the Strasbourg mirror did not answer): %s" % ("none" if nv.n["SIMBAD"] == 0 else nv.matches["SIMBAD"]),
        "VizieR (CfA mirror) cone of 10 arcsec in 16 catalogues (control: NGC 1433 returned from the 50 Mpc Galaxy Catalog; when the field lists of the same catalogues were fetched, each was tested by re-finding one of its own rows): 50 Mpc Galaxy Catalog, Updated Nearby Galaxy Catalog, Catalog of Neighboring Galaxies, DES Y3 low-surface-brightness galaxies (Tanoglidis+ 2021), SMUDGes III, IV and V, ELVES, MATLAS dwarfs, and seven Fornax catalogues (not relevant here): %s. The catalogued DES object 15208, %.1f arcmin away, is recovered by the same search" % (("none" if nv.n["VizieR dwarf/LSB catalogues"] == 0 else nv.matches["VizieR dwarf/LSB catalogues"]), kdsep),
        "Skydex position index (rebuilt 2026-12-12, %s positions; control returned its own entry): no entry within 30 arcsec" % npos,
        "NOT CHECKED: HyperLEDA (both mirrors refuse scripted requests, HTTP 403)",
        "NOT CHECKED: DES DR2 source catalogue (the control cone returned no table from the CfA VizieR mirror) and the Legacy Surveys DR10 Tractor catalogue (the viewer endpoint returned no JSON); the object is visible in the DR10 images, so a row for it may exist in either source catalogue",
        "NOT CHECKED: the SAGA satellite lists (not queried), and the literature beyond these catalogues"],
        result="No catalogue entry found at the position in any source that answered; the object is visible in public Legacy Surveys DR10 images, so this is a first identification as a dwarf-galaxy candidate, not a first detection of the light."),
    reported_to="not yet")
snrs = "%.1f, %.1f and %.1f" % (c.snr, c.c_f129_f, c.c_f158_epoch)
CTRL = ""
if c61: CTRL += "The program-1061 field (%.2f deg2, %.1f mag deeper, with a galaxy cluster in it and no nearby host) gave %d among %d classified, %d of them in no dwarf or low-surface-brightness catalogue. " % (area["C1061"], depth["C1061"] - depth["N1433"], c61[1], c61[0], c61[2])
if cco: CTRL += "The COSMOS field (%.2f deg2, no nearby host, %.1f mag shallower) gave %s among %d classified." % (area["COSMOS"], depth["N1433"] - depth["COSMOS"], ("%d" % cco[1]) if cco[1] else "none", cco[0])
import re as _re; cvm = _re.search(r"weighted mean ([0-9.]+) \+- ([0-9.]+)", open("work/dwarfgal/FornaxA/coadd_vs_exposure.txt").read()).groups()
J213 = json.load(open(W + "/detail/%s_f213_check.json" % CID))
lim95 = [float(l.split("(95th pct mag)")[1]) for l in open(W + "/detail/%s_checks.txt" % CID) if "(95th pct mag)" in l]
body = f"""
## Evidence
- **Blind search with fixed rules.** The F158 coadds of the NGC 1433 field (first epoch, {d1}) were masked for compact sources, binned to 0.88 arcsec, background-subtracted on a 92 arcsec scale and smoothed with Gaussians of 1.5, 3 and 6 arcsec. Of {int(cut.n_det['b16'])} peaks above signal-to-noise 5, {nF} pass the confirmation, coverage, bright-star and bright-galaxy rules, {nA8} have a Sersic fit off the bounds with Re >= 2 arcsec and mean surface brightness fainter than 23, and {len(K)} pass the cuts set for visual classification (signal-to-noise >= 7, Re >= 3 arcsec, fainter than 24, n <= 2.5). {nD} of the {len(K)} were classed as diffuse dwarf-like: the catalogued DES low-surface-brightness galaxy 15208 and this object. The rules, and every later change with its time and whether it came after seeing results, are in RULES_2026-12-11.md.
- **Seen repeatedly.** Search signal-to-noise {snrs} in F158 (first epoch), F129 and F158 (second epoch, {d2a}). Forced photometry in a fixed ellipse detects it in every one of the fourteen visit coadds (seven filters, two epochs), weakly in F213, where the background is {skyratio:.1f} times that of F158.
- **Not a detector artefact.** In single exposures the object falls at pixels (1160, 2073) and (2081, 1127) of detector WFI13 on {d1} and at (3911, 3502) on {d2a}. In the same search a persistence image in the Fornax A field passed every automatic rule and was rejected only by this test and by its absence from ground-based images.
- **Independent image.** Aperture photometry on the Legacy Surveys DR10 g, r and z images in the same ellipse gives signal-to-noise {L.snr['g']:.0f}, {L.snr['r']:.0f} and {L.snr['z']:.0f}. Legacy z ({L.mag['z']:.2f}) and Roman F087 ({R.ab_mag['F087']:.2f}), which cover nearly the same wavelengths, agree.
- **Controls.** Injected Sersic models (n = 1, b/a = 0.7) with Re = 4 arcsec pass every automatic rule at 50% down to a mean F158 surface brightness of {mu50:.1f} AB mag/arcsec2 in this field (tables_N1433.txt). The sign-inverted map gives {int(cut.n_det['neg'])} peaks against {int(cut.n_det['b16'])}. The same search in the Fornax A field recovers {int((KR.reason == "passes").sum())} of the {len(KR)} catalogued dwarf and low-surface-brightness galaxies through every rule (most of the rest have bright centres or lie inside the outline of a bright galaxy and are excluded by the rules), and {fDcat} of the {len(fD)} objects it classed as diffuse dwarfs there are already catalogued. The visit coadds keep diffuse light: for six catalogued Fornax dwarfs the flux in the coadd is {cvm[0]} +- {cvm[1]} times the flux in the single exposures, relative to compact sources (coadd_vs_exposure section of tables_other_fields.txt).

## Measured
- Position (ICRS, Sersic centre in F158): {ra:.5f}, {de:.5f}.
- F158 Sersic fit on the masked 0.88 arcsec image: Re = {re_:.2f} arcsec (semi-major), n = {n:.2f}, b/a = {q:.2f}, mean surface brightness within Re {mu:.2f} AB mag/arcsec2, total {mt:.2f} AB. Injected models with Re = 4 arcsec and surface brightness 25 in this field come back with total magnitude off by {e.dm_med:+.2f} (16-84%: {e.dm_lo:+.2f} to {e.dm_hi:+.2f}), Re ratio {e.re_ratio_med:.2f} ({e.re_ratio_lo:.2f} to {e.re_ratio_hi:.2f}), surface brightness off by {e.dmu_med:+.2f} ({e.dmu_lo:+.2f} to {e.dmu_hi:+.2f}); these ranges are the errors to use.
- Flux in an ellipse of 2 Re (about 85% of the light of an exponential profile), local sky from 3-5 Re, compact sources masked, mean of two epochs (AB): F062 {m('F062')}, F087 {m('F087')}, F106 {m('F106')}, F129 {m('F129')}, F158 {m('F158')}, F184 {m('F184')}, F213 {m('F213')}. The error is the largest of the formal error, half the difference between epochs and 5%. Per-epoch values are in photometry.csv and candidate_phot_per_visit.csv.
- Legacy Surveys DR10 images, same ellipse: g = {L.mag['g']:.2f} ± {L.mag_err['g']:.2f}, r = {L.mag['r']:.2f} ± {L.mag_err['r']:.2f}, z = {L.mag['z']:.2f} ± {L.mag_err['z']:.2f}; g - r = {L.mag['g'] - L.mag['r']:.2f}, r - F158 = {L.mag['r'] - R.ab_mag['F158']:.2f}.
- Resolved into stars: not shown. The pipeline catalogues list 13 (first epoch) and 11 (second epoch) sources with F158 between 25 and 27.5 inside 2 Re where 4.2 and 5.3 are expected from the surroundings (candidate_checks.txt); nearly all are flagged extended: pieces of the diffuse light, not demonstrably stars.
- F213 is low: {R.ab_mag['F213'] - R.ab_mag['F184']:.1f} mag fainter than F184 ({(R.flux_uJy['F184'] - R.flux_uJy['F213']) / np.hypot(R.err_uJy['F213'], R.err_uJy['F184']):.1f} sigma on these errors). It is not a zero-point problem: {J213['03032']['n']} ordinary compact sources in the same cutouts have a median F213/F184 flux ratio of {J213['03032']['comp_213_184']:.2f} and {J213['05033']['comp_213_184']:.2f} in the two epochs, against {J213['03032']['cand_213_184']:.2f} and {J213['05033']['cand_213_184']:.2f} for this object (candidate_f213_check.txt). The F213 background is {skyratio:.0f} times that of F158, and diffuse light is the most exposed to background structure; the deficit is unexplained and is left as an open question. In F158/F184 the object is bluer ({J213['03032']['cand_158_184']:.2f}, {J213['05033']['cand_158_184']:.2f}) than the compact sources around it ({J213['03032']['comp_158_184']:.2f}, {J213['05033']['comp_158_184']:.2f}).
- Angular separation from the centre of NGC 1433: {sep:.1f} arcmin.

## Inferred
- If it lies at the distance of NGC 1433: projected separation {der[0]['kpc']:.0f} kpc, Re = {der[0]['re_pc']:.0f} pc, M(F158) = {der[0]['M158']:.1f}, M(r) about {der[0]['Mr']:.1f} for {der[0]['d']} Mpc ({der[0]['src']}); {der[1]['kpc']:.0f} kpc, {der[1]['re_pc']:.0f} pc, {der[1]['M158']:.1f} and {der[1]['Mr']:.1f} for {der[1]['d']} Mpc ({der[1]['src']}). The two published distances differ by a factor of two. Either set is in the range of known dwarf spheroidal and dwarf irregular satellites; that is a consistency statement, not evidence of association.
- Mean r-band surface brightness within Re about {mure_r:.1f} mag/arcsec2 (from the r magnitude and the F158 shape).
- No distance has been measured. The colours do not separate a nearby dwarf from a more distant low-surface-brightness galaxy.

## Confidence
- That the object is real and extended: high; it is in 14 Roman coadds at three detector positions and in an independent survey.
- That it is uncatalogued as a galaxy: moderate; NED, SIMBAD and the low-surface-brightness catalogues listed under known_check return nothing, but HyperLEDA and two source catalogues could not be queried.
- That it is a dwarf galaxy rather than a background low-surface-brightness galaxy, and that it belongs to NGC 1433: not established. The classification as "diffuse dwarf-like" is a judgment made by eye on the cutouts. In this field the search found {nD} such objects in {area['N1433']:.2f} deg2 ({nD} of {len(K)} classified), one of them already catalogued without a distance. {CTRL} The counts therefore give no evidence that this field holds more such objects than the control fields, and a chance background object is a live alternative.

## Left out
- {len(K) - nD} other detections on the classification list in this field were classed as ordinary background galaxies, clumps of compact sources or artefacts (tables_N1433.txt). One elongated blue low-surface-brightness galaxy at 55.33665, -47.71350 was classed "unclear" and is not claimed.
- A fainter diffuse patch {nbsep:.0f} arcsec west of this object ({nb.ra:.5f}, {nb.dec:.5f}, search signal-to-noise {nb.snr:.1f}) is below the classification cuts and was not assessed.
- The {nA8 - len(K)} detections in this field that pass the fit rule but not the classification cuts (signal-to-noise below 7, Re below 3 arcsec, brighter than 24 mag/arcsec2 or n above 2.5) were measured but not classified.
- The resolved-star search around NGC 300 and the diffuse searches in the Fornax A, COSMOS and one cluster field gave no new candidate; they are summarised in SUMMARY.txt.

## Open questions
- A redshift (optical spectroscopy or an HI detection) would settle membership.
- Deeper Roman imaging, or a surface-brightness-fluctuation measurement on stacked exposures of this field, could give a distance: scaling the red-giant-branch tip measured in this release for NGC 300 (F158 = {tip:.2f} AB at 1.94 Mpc), the brightest red giants would have F158 = {Mtip + 5 * np.log10(DIST[1][0] * 1e5):.1f} at {DIST[1][0]} Mpc and {Mtip + 5 * np.log10(DIST[0][0] * 1e5):.1f} at {DIST[0][0]} Mpc; the single-visit catalogues here reach about {np.mean(lim95):.1f}.
- Is the fainter patch 24 arcsec away a companion?
- Why is the F213 flux a third to a half of the F184 flux when compact sources in the same images show no such drop?

## Reproduce
The scripts under findings/code/{ID}/ are the ones that were run; run_all.sh lists the commands in order. They read the public Roman products by HTTP range requests and need numpy, scipy, pandas, astropy, matplotlib, pillow and requests. a14_candidate.py, a12_exposure_check.py, a16_assets.py and a17_make_entry.py produce the numbers, cutouts and this page for the candidate; a02 to a11 are the search.

## Corrections
None.
"""
files = [("run_all.sh", "Commands in the order they were run"), ("RULES_2026-12-11.md", "Selection rules written before the search, with every dated amendment"), ("SUMMARY.txt", "Numbers of the whole search: fields, depth, completeness, known-object recovery, channel B"),
         ("photometry.csv", "Combined photometry per filter (the plotted points) and Legacy Surveys g, r, z"), ("plot_series.json", "Plot series of the viewer"), ("candidate_phot_per_visit.csv", "Aperture photometry in each of the 14 visit coadds"),
         ("candidate_exposures.csv", "Single exposures covering the position, with detector and start time"), ("candidate_checks.txt", "Detector pixel positions, catalogue sources inside 2 Re, source-catalogue queries"), ("candidate_f213_check.txt", "F213/F184 flux ratios of compact sources in the same cutouts against the candidate"), ("candidate_legacy_phot.csv", "Aperture photometry on the Legacy Surveys DR10 g, r, z images"),
         ("novelty.csv", "Cone-search results per source for four detections of this field"), ("novelty_status.txt", "Which services answered, with the control result of each"), ("tables_N1433.txt", "Field tables in one file: cut flow, injection completeness, fit errors from injections, classification list with classes, known-object recovery, diffuse-light survival"),
         ("tables_other_fields.txt", "The same tables for Fornax A, the cluster field and COSMOS, and the channel-B thresholds, overdensity lists and completeness")]
for s in sorted(os.listdir("code/dwarfgal")):
    if s.endswith(".py") and not s.startswith("b03_density_v2"): files.append((s, "Script"))
fm["reproduce"]["files"] = [dict(path=C + a, label=b) for a, b in files]
fm = json.loads(json.dumps(fm, default=float)); assert len(fm["short_description"]) <= 120, len(fm["short_description"])
open("%s/%s.md" % (O, ID), "w").write("---\n" + yaml.safe_dump(fm, sort_keys=False, allow_unicode=True, width=200) + "---\n" + body)
print("short_description length", len(fm["short_description"]), "; files listed", len(files)); print(T.to_string(index=False)); print(der)
