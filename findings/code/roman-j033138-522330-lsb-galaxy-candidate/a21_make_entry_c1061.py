"""Write the draft Skydex entry for the low-surface-brightness galaxy C1061_r_0861 in the Abell 3128 field (program 1061)
from the measurement files (no number typed by hand except the cosmology, H0 = 70 km/s/Mpc, Omega_m = 0.3).
usage: a21_make_entry_c1061.py
outputs in skydex/dwarfgal/roman-j033138-522330-lsb-galaxy-candidate/: <id>.md, photometry.csv, plot_series.json"""
import os, sys, json, warnings, numpy as np, pandas as pd, yaml
from astropy.cosmology import FlatLambdaCDM
from astropy.time import Time
warnings.simplefilter("ignore")
ID = "roman-j033138-522330-lsb-galaxy-candidate"; CID = "C1061_r_0861"; W = "work/dwarfgal/C1061"; O = "skydex/dwarfgal/" + ID; A = "findings/assets/%s/" % ID; C = "findings/code/%s/" % ID; os.makedirs(O, exist_ok=True)
PIV = {"f062": 0.620, "f087": 0.869, "f106": 1.060, "f129": 1.293, "f146": 1.464, "f158": 1.577, "f184": 1.842, "f213": 2.125}; LPIV = {"g": 0.48, "r": 0.64, "z": 0.92}
F = pd.read_csv(W + "/fits_b16.csv"); f = F[F.id == CID].iloc[0]; cand = pd.read_csv(W + "/cand_b16.csv"); c = cand[cand.id == CID].iloc[0]; ra, de = float(f.fit_ra), float(f.fit_dec)
P = pd.read_csv(W + "/detail/%s_phot.csv" % CID, dtype={"visit": str}); L = pd.read_csv(W + "/detail/%s_legacy_phot.csv" % CID).set_index("band"); X = pd.read_csv(W + "/detail/%s_exposures.csv" % CID)
def hms(ra, de):
    h = ra / 15; hh = int(h); mm = int((h - hh) * 60); ss = ((h - hh) * 60 - mm) * 60; a = abs(de); dd = int(a); dm = int((a - dd) * 60); ds = ((a - dd) * 60 - dm) * 60
    ds = round(ds); dm, ds = (dm + 1, 0) if ds == 60 else (dm, ds); return "J%02d%02d%04.1f%s%02d%02d%02d" % (hh, mm, round(ss, 1), "-" if de < 0 else "+", dd, dm, ds)
NAME = "Roman " + hms(ra, de)
rows = []
for r in P.itertuples():
    er = max(r.err_uJy, 0.05 * r.flux_uJy_2re); rows.append(dict(filter=r.filt.upper(), pivot_um=PIV[r.filt], flux_uJy=round(r.flux_uJy_2re, 2), err_uJy=round(er, 2), ab_mag=round(-2.5 * np.log10(r.flux_uJy_2re * 1e-6 / 3631), 2), mag_err=round(1.0857 * er / r.flux_uJy_2re, 2), snr=round(r.flux_uJy_2re / r.err_uJy, 1), source="Roman WFI visit coadd, ellipse of 2 Re, local sky annulus 3-5 Re"))
for b in "grz":
    fl = L.flux_nmgy[b] * 3.631; er = L.err_nmgy[b] * 3.631; rows.append(dict(filter=b, pivot_um=LPIV[b], flux_uJy=round(fl, 2), err_uJy=round(er, 2), ab_mag=round(L.mag[b], 2), mag_err=round(L.mag_err[b], 2), snr=round(L.snr[b], 1), source="Legacy Surveys DR10 image, same ellipse"))
T = pd.DataFrame(rows).sort_values("pivot_um"); T.to_csv(O + "/photometry.csv", index=False); R = T[T.source.str.startswith("Roman")].set_index("filter"); m = lambda k: "%.2f ± %.2f" % (R.ab_mag[k], R.mag_err[k])
ser = [dict(label="Roman WFI, 2026-10-26/27", color="#2563eb", style="points", points=[[PIV[r.filt], round(r.flux_uJy_2re, 2), round(max(r.err_uJy, 0.05 * r.flux_uJy_2re), 2)] for r in P.sort_values("filt").itertuples()]),
       dict(label="Legacy Surveys DR10 (g, r, z)", color="#16a34a", style="points", points=[[LPIV[b], round(L.flux_nmgy[b] * 3.631, 2), round(L.err_nmgy[b] * 3.631, 2)] for b in "grz"])]
ser = json.loads(json.dumps(ser, default=float)); json.dump(ser, open(O + "/plot_series.json", "w"), indent=1)
# the cluster and the nearest catalogued nearby galaxy
CL = pd.read_csv(W + "/ned_clusters.csv"); cl = CL[CL.prefname == "ABELL 3128"].iloc[0]; zcl = float(cl.z); zmed = float(open(W + "/ned_redshifts.txt").read().split("median z")[1].split()[0]); nz = int(open(W + "/ned_redshifts.txt").read().split("0.05<z<0.07:")[1].split(",")[0])
sep = lambda a, d, a2, d2: np.degrees(np.arccos(np.clip(np.sin(np.radians(d)) * np.sin(np.radians(d2)) + np.cos(np.radians(d)) * np.cos(np.radians(d2)) * np.cos(np.radians(a - a2)), -1, 1)))
cos = FlatLambdaCDM(H0=70, Om0=0.3); DL = float(cos.luminosity_distance(zcl).value); kpc_as = float(cos.kpc_proper_per_arcmin(zcl).value) / 60; sepcl = sep(ra, de, cl.ra, cl.dec) * 60
re_, mu, mt, n, q = float(f.re_as), float(f.mu_e_mean), float(f.mtot), float(f.n), float(f.q); rtot = L.mag["r"] + 2.5 * np.log10(0.85); mure_r = rtot + 2.5 * np.log10(2 * np.pi * re_ ** 2 * q)
H = pd.read_csv("work/dwarfgal/hosts/hosts_near.csv"); H = H[(H.dist_mpc <= 30) & (H.dist_mpc >= 1) & H.progs_within_300kpc.astype(str).str.contains("1061")].copy(); H["sep_deg"] = [sep(ra, de, a, d) for a, d in zip(H.ra, H.dec)]; H["kpc"] = np.radians(H.sep_deg) * H.dist_mpc * 1e3; H = H.sort_values("kpc"); hn = H.iloc[0]; hcat = {"50MGC": "50 Mpc Galaxy Catalog", "LVG2013": "Updated Nearby Galaxy Catalog"}[hn["cat"]]
NOV = open(W + "/novelty_status.txt").read().strip().split("\n"); nv = pd.read_csv(W + "/novelty.csv"); nv = nv[nv.id == CID].set_index("source"); N20 = pd.read_csv(W + "/ned_20arcsec.csv"); N20 = N20[N20.id == CID].sort_values("sep_as")
K = pd.read_csv(W + "/vet_class.csv"); nD = int((K.cls == "D").sum()); cut = pd.read_csv(W + "/cutflow.csv").set_index("version"); Fp = F[F.id.isin(cand.id[cand.pass_all])]; nF = len(Fp); nA8 = int(Fp.A8.sum())
I = pd.read_csv(W + "/inj_recovery.csv"); U = I[I.covered & ~I.real_near & (I.re == 4)]; g = U.assign(ok=U.det & U.pass_all & (U.snr >= 5)).groupby("mu").ok.mean(); mu50 = np.nan
for a, b in zip(g.index[:-1], g.index[1:]):
    if g[a] >= 0.5 > g[b]: mu50 = a + (g[a] - 0.5) / (g[a] - g[b]) * (b - a)
SM = open("work/dwarfgal/SUMMARY.txt").read(); sl = [l for l in SM.split("\n") if l.startswith("C1061  detection image")][0]; depth = float(sl.split("0.88 arcsec block ")[1].split()[0]); area = float(sl.split("area with data ")[1].split()[0])
E = pd.read_csv("work/dwarfgal/N1433/inj_fit_errors.csv"); e = E[(E.re == 4) & (E.mu == 25)].iloc[0]; npos = [l for l in NOV if l.startswith("Skydex index")][0].split("(")[1].split()[0]
f14 = F[F.id == "C1061_r_1484"].iloc[0]; f08 = F[F.id == "C1061_r_0830"].iloc[0]; L14 = pd.read_csv(W + "/detail/C1061_r_1484_legacy_phot.csv").set_index("band"); dN = float([l for l in SM.split("\n") if l.startswith("N1433  detection image")][0].split("0.88 arcsec block ")[1].split()[0])
mjd = float(Time(str(X[X.filt == "f158"].start.min())).mjd); dets = sorted(X.det.unique()); d1, d2 = X.start.min()[:10], X.start.max()[:10]; others = K[(K.cls == "D") & (K.id != CID)]
ned_near = "; ".join("%s (%s) at %.1f arcsec" % (r.prefname, r.prefphytype if isinstance(r.prefphytype, str) else "no type", r.sep_as) for r in N20.itertuples())
fm = dict(id=ID, name=NAME,
    short_description="Uncatalogued diffuse galaxy in the Abell 3128 field in five Roman filters; no distance: cluster member or foreground",
    claim="Candidate low-surface-brightness galaxy in the field of the galaxy cluster Abell 3128 (z = %.3f): a diffuse object with effective radius %.1f arcsec, mean surface brightness %.1f AB mag/arcsec2 and total magnitude %.1f AB in F158, detected in five Roman WFI filters on two detectors and in the Legacy Surveys DR10 g and r images; %.0f arcmin from the cluster centre; not in NED, SIMBAD or the low-surface-brightness catalogues checked. No distance is measured: at the cluster it would be an ultra-diffuse galaxy of Re about %.1f kpc; a foreground dwarf is not excluded." % (zcl, re_, mu, mt, sepcl, re_ * kpc_as),
    claim_type="new discovery", status="candidate", kind="low-surface-brightness-galaxy-candidate", moving=False, discoverer="@pmcao, Anna Cao, Alex Cao", discovered_date="2026-12-12", viewer="data-plot",
    images=dict(cutout=A + "roman_f158.webp", cutouts=[dict(src=A + "roman_f158.webp", label="Roman F158 visit coadd, %s (N up, E left)" % d2), dict(src=A + "roman_f106.webp", label="Roman F106"), dict(src=A + "roman_f062.webp", label="Roman F062"), dict(src=A + "roman_f146.webp", label="Roman F146 (wide filter)"), dict(src=A + "roman_f213.webp", label="Roman F213"),
                         dict(src=A + "roman_f158_masked_smoothed.webp", label="Detection image: F158, compact sources masked, Gaussian sigma 1.5 arcsec"), dict(src=A + "legacy_dr10_grz.webp", label="Legacy Surveys DR10 g, r, z (independent ground-based image)")],
                cutout_label="50 arcsec on a side · Roman panels at 0.11 arcsec per pixel, asinh stretch", fov_arcsec=50.0, scale_label="10\" (%.0f kpc at z = %.3f)" % (10 * kpc_as, zcl)),
    coords=dict(ra_deg=round(ra, 5), dec_deg=round(de, 5), epoch_mjd=round(mjd, 2)), identifiers=["Roman program 1061 diffuse detection C1061_r_0861", "ICRS %.5f %.5f" % (ra, de)],
    summary_rows=[dict(label="size", value="Re = %.1f arcsec (semi-major)" % re_, dim="Sersic n = %.1f, b/a = %.2f, F158 fit on the masked 0.88 arcsec image" % (n, q)),
                  dict(label="surface brightness", value="<mu>e = %.1f AB mag/arcsec2 (F158)" % mu, dim="about %.1f in r (from the r magnitude and the F158 shape)" % mure_r),
                  dict(label="brightness", value="F158 = %.2f AB (Sersic total)" % mt, dim="within 2 Re: F062 %s, F106 %s, F146 %s, F158 %s, F213 %s" % (m("F062"), m("F106"), m("F146"), m("F158"), m("F213"))),
                  dict(label="optical", value="g = %.2f ± %.2f, r = %.2f ± %.2f" % (L.mag["g"], L.mag_err["g"], L.mag["r"], L.mag_err["r"]), dim="Legacy Surveys DR10 images, same ellipse of 2 Re; signal-to-noise %.1f, %.1f; z not detected (%.1f)" % (L.snr["g"], L.snr["r"], L.snr["z"])),
                  dict(label="detections", value="5 Roman filters, 2 detectors, 1 date", dim="search signal-to-noise %.1f in F158 and %.1f in F146; %d exposures of %.0f to %.0f s on detectors WFI%02d and WFI%02d" % (c.snr, c.c_f146_f, len(X), X.exptime.min(), X.exptime.max(), dets[0], dets[1])),
                  dict(label="location", value="%.0f arcmin from the centre of Abell 3128" % sepcl, dim="%.2f Mpc projected at z = %.3f (NED; H0 = 70, flat, Omega_m = 0.3)" % (sepcl * 60 * kpc_as / 1e3, zcl)),
                  dict(label="if in the cluster", value="Re %.1f kpc, M(F158) %.1f" % (re_ * kpc_as, mt - 5 * np.log10(DL * 1e5)), dim="luminosity distance %.0f Mpc (inferred from the cluster redshift; no distance measured for the object)" % DL)],
    viewer_data=dict(export_pill="Diffuse galaxy in five Roman filters and in Legacy Surveys DR10", plot=dict(mode="spectrum", x_label="Pivot wavelength (micron)", y_label="Flux within 2 Re (microjansky)", y_ref=0, legend_pos="top-right", series=ser)),
    reproduce=dict(command="sh findings/code/%s/run_all.sh" % ID, files=[], repo=None, data_inputs="Roman public commissioning release, program 1061, L2/L3 products under stpubdata/roman/public/1061 (visits 01001001003001 to 01001001007001); Legacy Surveys DR10 cutout service; NED TAP"),
    credit=dict(observed_by="Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning program 1061 'CAR 169.3: Mosaics and Dithers - BOXGAP9 and SUB4/2, Imaging and Spectroscopy' (investigator Joshua Schlieder, as given in the product headers); data processed and served by the Roman Science Operations Center at STScI (MAST). Independent images: DESI Legacy Imaging Surveys DR10 (DECam). Cluster name and redshifts: NASA/IPAC Extragalactic Database.",
                measured_by="@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products", found_by="@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)"),
    data=dict(survey="Roman Space Telescope WFI commissioning data, program 1061 (field containing the galaxy cluster Abell 3128)", release="First public commissioning release; bucket listing of 2026-12-11", usage_rules="Public, non-proprietary data served from the STScI public bucket. Roman cutouts are derived from the public L3 coadds; the Legacy Surveys cutout comes from the public DR10 viewer."),
    known_check=dict(date="2026-12-12", sources=[
        "NED (TAP cone, all object types, 10 arcsec; control cone on NGC 1433 returned 5 objects): %s. Within 20 arcsec NED lists: %s; all are separate compact sources or galaxies visible in the cutouts, none at the position of the diffuse object" % ("none" if nv.n["NED"] == 0 else nv.matches["NED"], ned_near),
        "SIMBAD (TAP cone at the Harvard mirror, all object types, 10 arcsec; control cone on NGC 1433 returned 3 objects): %s" % ("none" if nv.n["SIMBAD"] == 0 else nv.matches["SIMBAD"]),
        "VizieR (CfA mirror) cone of 10 arcsec in 16 catalogues (control: NGC 1433 returned from the 50 Mpc Galaxy Catalog; each field list was tested by re-finding one of its own rows): 50 Mpc Galaxy Catalog, Updated Nearby Galaxy Catalog, Catalog of Neighboring Galaxies, DES Y3 low-surface-brightness galaxies (Tanoglidis+ 2021), SMUDGes III, IV and V, ELVES, MATLAS dwarfs, and seven Fornax catalogues (not relevant here): %s. Two other diffuse galaxies of this field are in the DES catalogue (14601, 14599) and are recovered by the same search" % ("none" if nv.n["VizieR dwarf/LSB catalogues"] == 0 else nv.matches["VizieR dwarf/LSB catalogues"]),
        "Skydex position index (rebuilt 2026-12-12, %s positions; control returned its own entry): no entry within 30 arcsec" % npos,
        "NOT CHECKED: HyperLEDA (refuses scripted requests, HTTP 403)",
        "NOT CHECKED: the WINGS / OmegaWINGS photometric catalogues of this cluster beyond what NED holds (NED lists WINGS sources in this field, none at this position), the DES DR2 and Legacy Surveys DR10 source catalogues (the object is visible in the DR10 images, so a row for it may exist), and the literature on ultra-diffuse galaxies in Abell 3128"],
        result="No catalogue entry found at the position in any source that answered. The object is visible in public Legacy Surveys DR10 images, so this is a first identification as a low-surface-brightness galaxy candidate, not a first detection of the light."),
    reported_to="not yet")
body = f"""
## Evidence
- **Blind search with fixed rules.** The F158 coadd of the program 1061 field (one visit, {d2}) was masked for compact sources, binned to 0.88 arcsec, background-subtracted on a 92 arcsec scale and smoothed with Gaussians of 1.5, 3 and 6 arcsec; this is the search that produced the entry roman-j034248-473222-dwarf-candidate, run here as a control field. Of {int(cut.n_det['b16'])} peaks above signal-to-noise 5, {nF} pass the confirmation, coverage, bright-star and bright-galaxy rules, {nA8} have a Sersic fit off the bounds with Re >= 2 arcsec and mean surface brightness fainter than 23, and {len(K)} pass the cuts set for visual classification (signal-to-noise >= 7, Re >= 3 arcsec, fainter than 24, n <= 2.5). {nD} of the {len(K)} were classed by eye as diffuse dwarf-like. Two are in the DES Y3 low-surface-brightness catalogue, one is a WINGS source in NED, one (C1061_r_1484) fails the rule below on the ground-based image, and this is the fifth.
- **Rule for an entry, fixed before measuring** (RULES_followup_2026-12-12.md, rule O): detected in the Roman filters, at two or more detector positions, signal-to-noise >= 5 in at least one Legacy Surveys band, Sersic fit off the bounds, nothing in NED, SIMBAD or the dwarf catalogues within 10 arcsec.
- **Five filters, two detectors.** Signal-to-noise {c.snr:.1f} in the F158 search image and {c.c_f146_f:.1f} in F146. Aperture photometry in a fixed ellipse of 2 Re gives signal-to-noise {R.snr['F062']:.1f} (F062), {R.snr['F106']:.1f} (F106), {R.snr['F146']:.1f} (F146), {R.snr['F158']:.1f} (F158) and {R.snr['F213']:.1f} (F213). In each filter the position was observed on two detectors, WFI{dets[0]:02d} and WFI{dets[1]:02d}, in exposures one to two and a half hours apart ({len(X)} exposures of {X.exptime.min():.0f} to {X.exptime.max():.0f} s); the coadds are the product measured, the single exposures were not measured separately.
- **Independent image; not a latent image.** Aperture photometry on the Legacy Surveys DR10 g, r and z images in the same ellipse gives signal-to-noise {L.snr['g']:.1f}, {L.snr['r']:.1f} and {L.snr['z']:.1f}. A ground-based detection from other years rules out a persistence image or other detector artefact; the Roman data are from one date ({d1} to {d2}), and the preceding-exposure persistence test was not run because of this.
- **Controls of the search.** Injected Sersic models (n = 1, b/a = 0.7) with Re = 4 arcsec pass every automatic rule at 50% down to a mean F158 surface brightness of {mu50:.1f} AB mag/arcsec2 in this field (tables_C1061.txt); 1 sigma per 0.88 arcsec block is {depth:.2f} AB mag/arcsec2 over {area:.2f} deg2. The sign-inverted map gives {int(cut.n_det['neg'])} peaks against {int(cut.n_det['b16'])}.

## Measured
- Position (ICRS, Sersic centre in F158): {ra:.5f}, {de:.5f}.
- F158 Sersic fit on the masked 0.88 arcsec image: Re = {re_:.2f} arcsec (semi-major), n = {n:.2f}, b/a = {q:.2f}, mean surface brightness within Re {mu:.2f} AB mag/arcsec2, total {mt:.2f} AB. Fit errors were calibrated with injected models only in the NGC 1433 field of the same search (Re = 4 arcsec, surface brightness 25: total magnitude {e.dm_lo:+.2f} to {e.dm_hi:+.2f}, Re ratio {e.re_ratio_lo:.2f} to {e.re_ratio_hi:.2f}); this field is {depth - dN:.1f} mag deeper, so those ranges are upper bounds here, not a measurement.
- Flux in an ellipse of 2 Re (about 85% of the light of an exponential profile), local sky from 3-5 Re, compact sources masked (AB): F062 {m('F062')}, F106 {m('F106')}, F146 {m('F146')}, F158 {m('F158')}, F213 {m('F213')}. Errors are the scatter of equal-area boxes in the sky annulus, with a floor of 5%.
- Legacy Surveys DR10 images, same ellipse: g = {L.mag['g']:.2f} ± {L.mag_err['g']:.2f}, r = {L.mag['r']:.2f} ± {L.mag_err['r']:.2f}; z is not detected ({L.snr['z']:.1f} sigma). g - r = {L.mag['g'] - L.mag['r']:.2f} ± {np.hypot(L.mag_err['g'], L.mag_err['r']):.2f}; r - F158 = {L.mag['r'] - R.ab_mag['F158']:.2f}.
- Angular separation from the NED position of Abell 3128: {sepcl:.1f} arcmin.

## Inferred
- The cluster. NED gives z = {zcl:.4f} for Abell 3128; {nz} galaxies with NED redshifts within 0.45 degrees of the field centre lie at 0.05 < z < 0.07 (median {zmed:.4f}). At that redshift (H0 = 70 km/s/Mpc, flat, Omega_m = 0.3) the luminosity distance is {DL:.0f} Mpc and 1 arcsec is {kpc_as:.2f} kpc.
- If the object is in the cluster: Re = {re_ * kpc_as:.1f} kpc, M(F158) = {mt - 5 * np.log10(DL * 1e5):.1f}, M(r) about {rtot - 5 * np.log10(DL * 1e5):.1f}, projected {sepcl * 60 * kpc_as / 1e3:.2f} Mpc from the cluster centre. With a mean r-band surface brightness of about {mure_r:.1f} mag/arcsec2 within Re that is the size and surface brightness of an ultra-diffuse galaxy. This is a consistency statement, not a measurement of membership.
- If it is in the foreground: the catalogued galaxy between 1 and 30 Mpc with the smallest projected separation is {hn['name']} ({hn.dist_mpc:.1f} Mpc in the {hcat}), {hn.sep_deg * 60:.0f} arcmin away, {hn.kpc:.0f} kpc projected; at that distance Re would be {re_ * np.pi / 648000 * hn.dist_mpc * 1e6:.0f} pc and M(F158) {mt - 5 * np.log10(hn.dist_mpc * 1e5):.1f}.
- No distance has been measured, and the colours do not separate the two cases.

## Confidence
- That the object is real and extended: high; five Roman filters, two detectors, and an independent ground-based survey.
- That it is uncatalogued as a galaxy: moderate; NED, SIMBAD and the low-surface-brightness catalogues listed under known_check return nothing, but HyperLEDA, the deeper WINGS photometric catalogues and two source catalogues could not be queried.
- That it belongs to Abell 3128: plausible from the position in a rich cluster field, where {nD} of the {len(K)} classified detections are diffuse galaxies, but not established.
- The class "diffuse dwarf-like" is a judgment made by eye on the cutouts.

## Left out
- C1061_r_1484 ({others[others.id == 'C1061_r_1484'].note.iloc[0] if (others.id == 'C1061_r_1484').any() else ''}), at {f14.fit_ra:.5f}, {f14.fit_dec:.5f}, Re {f14.re_as:.1f} arcsec, mean surface brightness {f14.mu_e_mean:.1f}: uncatalogued, but its Legacy Surveys signal-to-noise is {L14.snr['g']:.1f}, {L14.snr['r']:.1f} and {L14.snr['z']:.1f} in g, r and z, below the rule, and it lies next to two compact galaxies; not claimed (other_objects.txt).
- C1061_r_0830 at {f08.fit_ra:.5f}, {f08.fit_dec:.5f} (Re {f08.re_as:.1f} arcsec, surface brightness {f08.mu_e_mean:.1f}) is the NED source WINGS J032930.00-524722.8: already catalogued.
- The {len(K) - nD} other classified detections of this field are ordinary galaxies, clumps of compact sources or artefacts (tables_C1061.txt). The {nA8 - len(K)} detections that pass the fit rule but not the classification cuts were not classified.

## Open questions
- A redshift, or a count of such objects against cluster-centric radius in a wider field, would settle membership.
- F213 is low against F158 ({R.flux_uJy['F213'] / R.flux_uJy['F158']:.2f} in flux; signal-to-noise {R.snr['F213']:.1f}). A similar low F213 flux in the parent search's candidate was traced to the choice of sky annulus in that filter (follow-up to roman-j034248-473222-dwarf-candidate); the same may apply here and it was not tested.

## Reproduce
The scripts under findings/code/{ID}/ are the ones that were run; run_all.sh lists the commands in order (the lines for tag C1061 and a21_make_entry_c1061.py concern this object). They read the public Roman products by HTTP range requests and need numpy, scipy, pandas, astropy, matplotlib, pillow, pyyaml and requests.

## Corrections
None.
"""
files = [("run_all.sh", "Commands in the order they were run"), ("RULES_2026-12-11.md", "Selection rules of the search, written before it was run, with every dated amendment"), ("RULES_followup_2026-12-12.md", "Rules for this follow-up work, including rule O for further objects"),
         ("photometry.csv", "Photometry per filter (the plotted points) and Legacy Surveys g, r, z"), ("plot_series.json", "Plot series of the viewer"), ("candidate_exposures.csv", "Single exposures covering the position, with detector and start time"),
         ("novelty.csv", "Cone-search results per source for three detections of this field"), ("novelty_status.txt", "Which services answered, with the control result of each"), ("cluster_ned.txt", "NED clusters and groups within 0.6 degrees, NED objects within 20 arcsec of the three detections, redshift count"),
         ("other_objects.txt", "Photometry of the two diffuse detections not claimed (C1061_r_1484, C1061_r_0830)"), ("tables_C1061.txt", "Field tables in one file: cut flow, injection completeness, classification list with classes and cross-matches, known-object recovery")]
for s in ("a02_process_cells.py", "a03_known.py", "a04_mosaic_detect.py", "a05_candidates.py", "a06_measure.py", "a08_novelty.py", "a10_pages.py", "a11_vet_xmatch.py", "a14_candidate.py", "a16_assets.py", "a21_make_entry_c1061.py", "dwlib.py", "l3io.py", "a01_hosts.py"): files.append((s, "Script"))
fm["reproduce"]["files"] = [dict(path=C + a, label=b) for a, b in files]
fm = json.loads(json.dumps(fm, default=float)); assert len(fm["short_description"]) <= 120, len(fm["short_description"])
open("%s/%s.md" % (O, ID), "w").write("---\n" + yaml.safe_dump(fm, sort_keys=False, allow_unicode=True, width=200) + "---\n" + body)
print(NAME, "; short_description length", len(fm["short_description"]), "; files listed", len(files)); print(T.to_string(index=False))
