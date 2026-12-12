---
id: roman-short-occultation-dip-search-limits
name: 'Roman short occultation dips: search and rate limits from the commissioning time series'
batch_count: 6
short_description: '6 unresolved 1–3 exposure dip(s) in 7740346 star time series; rate limits at 10–20% depth (see entry)'
claim: 'A search for serendipitous short occultation dips (1–3 exposures) in Roman''s high-cadence commissioning time series (LMC program 1018, M13 program 1055, program 1092, and the bulge program 1054 second night) found 6 event(s) passing the frozen catalogue cuts and pixel-level whole-PSF vetting; the nature of each is not established (a short eclipse and, for the single-exposure events, a blend or catalogue artefact are not excluded), and they are listed individually below. The counts against time-scrambled and inverted controls are in the attached tables. Injected box and trapezoid dips of 5–40% depth are recovered with the measured efficiencies in the attached tables, giving efficiency-weighted exposures and 95% per-star rate limits for dips of at least 10% and 20% depth lasting 1, 2 and 3 exposures. This is the dip counterpart of the published brightening searches and does not duplicate them; it limits fading events consistent with distant small-body occultations, with no occulter population assumed.'
claim_type: null-result
status: candidate
kind: short-occultation-dip-limits
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: figure
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 36
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: findings/assets/roman-short-occultation-dip-search-limits/efficiency.webp
  figure_caption: 'Catalogue-level recovery efficiency for injected 1–3 exposure dips (5–40% depth), pooled over fields and magnitudes.'
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman programs 1018 (LMC), 1055 (M13), 1092, 1054 night 2 (bulge), F146/F184 high-cadence time series
summary_rows:
- label: rate limit (95%), depth ≥10%, 1 exp
  value: '< 4.06e-02 per star per year'
  dim: 'efficiency-weighted exposure 2.55e+06 star-hours; 6 pixel-pass candidate(s) counted in every cell (conservative)'
- label: rate limit (95%), depth ≥10%, 2 exp
  value: '< 5.93e-03 per star per year'
  dim: 'efficiency-weighted exposure 1.75e+07 star-hours; 6 pixel-pass candidate(s) counted in every cell (conservative)'
- label: rate limit (95%), depth ≥10%, 3 exp
  value: '< 3.98e-03 per star per year'
  dim: 'efficiency-weighted exposure 2.61e+07 star-hours; 6 pixel-pass candidate(s) counted in every cell (conservative)'
- label: rate limit (95%), depth ≥20%, 1 exp
  value: '< 5.46e-03 per star per year'
  dim: 'efficiency-weighted exposure 1.90e+07 star-hours; 6 pixel-pass candidate(s) counted in every cell (conservative)'
- label: rate limit (95%), depth ≥20%, 2 exp
  value: '< 2.23e-03 per star per year'
  dim: 'efficiency-weighted exposure 4.65e+07 star-hours; 6 pixel-pass candidate(s) counted in every cell (conservative)'
- label: rate limit (95%), depth ≥20%, 3 exp
  value: '< 2.09e-03 per star per year'
  dim: 'efficiency-weighted exposure 4.97e+07 star-hours; 6 pixel-pass candidate(s) counted in every cell (conservative)'
- label: star time series searched
  value: '7740346'
  dim: 'usable light curves; raw exposure 7.778e+07 star-hours'
- label: cuts frozen
  value: '2026-12-12 06:20 UTC'
  dim: 'before any dip survivor was examined; Amendment A1 at 07:05 UTC (centroid cut, tighter triggers) documented in the tables'
reproduce:
  command: sh findings/code/roman-short-occultation-dip-search-limits/run_all.sh
  files:
  - path: findings/code/roman-short-occultation-dip-search-limits/tables.txt
    label: 'Concatenated result tables: cutflow summary, efficiency cells, rate limits, pixel vetting, catalogue checks, latent checks'
  - path: findings/code/roman-short-occultation-dip-search-limits/run_all.sh
    label: 'Full chain: gated search (2 workers, load<26), injections, collect, pixel vetting, rate, entry build'
  - path: findings/code/roman-short-occultation-dip-search-limits/01_search.py
    label: 'Matrix-set dip search (real/inverted/scrambled)'
  - path: findings/code/roman-short-occultation-dip-search-limits/02_bulge.py
    label: 'Bulge night-2 dip search'
  - path: findings/code/roman-short-occultation-dip-search-limits/03_inject.py
    label: 'Box/trapezoid dip injections and efficiency'
  - path: findings/code/roman-short-occultation-dip-search-limits/04_collect.py
    label: 'Cutflow, cluster veto, bycatch matches'
  - path: findings/code/roman-short-occultation-dip-search-limits/05_pixelvet.py
    label: 'Pixel-level vetting on L2 cutouts'
  - path: findings/code/roman-short-occultation-dip-search-limits/05b_vet_failed.py
    label: 'Re-vetting of bulge NaN-offset survivors'
  - path: findings/code/roman-short-occultation-dip-search-limits/06_rate.py
    label: 'Efficiency-weighted exposure and rate limits'
  - path: findings/code/roman-short-occultation-dip-search-limits/07_entry.py
    label: 'This entry generator'
  - path: findings/code/roman-short-occultation-dip-search-limits/08_cand_checks.py
    label: 'Neighbour and other-date checks for candidates'
  - path: findings/code/roman-short-occultation-dip-search-limits/08b_neigh_check.py
    label: 'Same-epoch neighbour trigger check'
  - path: findings/code/roman-short-occultation-dip-search-limits/09_catalogue_checks.py
    label: 'SIMBAD/Gaia/VSX/OGLE checks with controls'
  - path: findings/code/roman-short-occultation-dip-search-limits/10_figures_latent.py
    label: 'Candidate figures and same-pixel latent check'
  - path: findings/code/roman-short-occultation-dip-search-limits/calcut_copy.py
    label: 'L2 cutout range-request reader copied from code/lmcshort/calcut.py'
  - path: findings/code/roman-short-occultation-dip-search-limits/common.py
    label: 'Search script'
  - path: findings/code/roman-short-occultation-dip-search-limits/dipbox.py
    label: 'Box filter, metrics and frozen cuts (Amendment A1)'
  - path: findings/code/roman-short-occultation-dip-search-limits/lcprep.py
    label: 'Detrending copied from code/lmcshort/lcsearch.py'
  - path: findings/code/roman-short-occultation-dip-search-limits/make_jobs.py
    label: 'Job list builder'
  - path: findings/code/roman-short-occultation-dip-search-limits/run_all.sh
    label: 'Search script'
  - path: findings/code/roman-short-occultation-dip-search-limits/run_queue.py
    label: 'Load-gated job queue (max 2 workers, load<26)'
  - path: findings/code/roman-short-occultation-dip-search-limits/vizier_copy.py
    label: 'Search script'
  data_inputs: Roman WFI L4 per-exposure catalogues via sister-search light-curve matrices (programs 1018, 1055, 1092) and L4-derived bulge units (1054 night 2) from the public bucket s3://stpubdata/roman/public/ (anonymous), as rebuilt by the scripts; L2 calibrated images read by HTTP range request for vetting; SIMBAD (Harvard mirror TAP), local OGLE-IV ident tables; Gaia DR3 and VSX queries attempted and recorded as failed in the tables
credit:
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  observed_by: 'Nancy Grace Roman Space Telescope, programs 1018, 1055, 1092 and 1054 (public commissioning release)'
reported_to: not yet
---

# Roman short occultation dips: search and rate limits

## What was searched
sets searched: 198
usable stars bulge1054: 3669710
usable stars lmc: 3509828
usable stars m13: 453945
usable stars p1092: 106863
total usable star-sets: 7740346
raw star-hours bulge1054: 1.891e+07
raw star-hours lmc: 4.942e+07
raw star-hours m13: 7.780e+06
raw star-hours p1092: 1.669e+06
raw star-hours total: 7.778e+07
real: triggered 241454  pass_all 354  by_src {'bulge1054': 88, 'lmc': 243, 'm13': 8, 'p1092': 15}
  fail stages real: {'aperture': 20727, 'baseline_count': 5472, 'baseline_step': 675, 'centroid': 3663, 'mad_out': 2681, 'pass': 354, 'repeating': 525, 'trigger_W1': 177741, 'trigger_W2': 19150, 'trigger_W3': 10466}
inverted: triggered 738233  pass_all 476  by_src {'bulge1054': 24, 'lmc': 169, 'm13': 280, 'p1092': 3}
  fail stages inverted: {'aperture': 90312, 'baseline_count': 15469, 'baseline_step': 127, 'centroid': 2618, 'mad_out': 9622, 'pass': 476, 'repeating': 177, 'trigger_W1': 541111, 'trigger_W2': 60014, 'trigger_W3': 18307}
scrambled: triggered 238379  pass_all 239  by_src {'bulge1054': 49, 'lmc': 181, 'm13': 8, 'p1092': 1}
  fail stages scrambled: {'aperture': 23081, 'baseline_count': 3762, 'baseline_step': 154, 'centroid': 5457, 'mad_out': 656, 'pass': 239, 'repeating': 2551, 'trigger_W1': 176248, 'trigger_W2': 19938, 'trigger_W3': 6293}
real pass_all survivors: 354; cluster-vetoed: 0
bycatch position matches (<2 arcsec): 6
vet list (real, pass, not cluster-vetoed): 354


## Efficiency and rate limits
injections total 23200 sets=29
eff bulge1054 W=1 depth=0.05: overall 0/418 = 0.000
eff bulge1054 W=1 depth=0.1: overall 0/374 = 0.000
eff bulge1054 W=1 depth=0.2: overall 34/399 = 0.085
eff bulge1054 W=1 depth=0.4: overall 161/398 = 0.405
eff bulge1054 W=2 depth=0.05: overall 1/452 = 0.002
eff bulge1054 W=2 depth=0.1: overall 12/390 = 0.031
eff bulge1054 W=2 depth=0.2: overall 117/414 = 0.283
eff bulge1054 W=2 depth=0.4: overall 234/392 = 0.597
eff bulge1054 W=3 depth=0.05: overall 1/389 = 0.003
eff bulge1054 W=3 depth=0.1: overall 28/423 = 0.066
eff bulge1054 W=3 depth=0.2: overall 136/375 = 0.363
eff bulge1054 W=3 depth=0.4: overall 262/376 = 0.697
eff lmc W=1 depth=0.05: overall 0/643 = 0.000
eff lmc W=1 depth=0.1: overall 33/653 = 0.051
eff lmc W=1 depth=0.2: overall 217/660 = 0.329
eff lmc W=1 depth=0.4: overall 567/717 = 0.791
eff lmc W=2 depth=0.05: overall 10/642 = 0.016
eff lmc W=2 depth=0.1: overall 216/684 = 0.316
eff lmc W=2 depth=0.2: overall 525/690 = 0.761
eff lmc W=2 depth=0.4: overall 587/669 = 0.877
eff lmc W=3 depth=0.05: overall 56/653 = 0.086
eff lmc W=3 depth=0.1: overall 309/680 = 0.454
eff lmc W=3 depth=0.2: overall 513/651 = 0.788
eff lmc W=3 depth=0.4: overall 569/658 = 0.865
eff m13 W=1 depth=0.05: overall 0/637 = 0.000
eff m13 W=1 depth=0.1: overall 0/650 = 0.000
eff m13 W=1 depth=0.2: overall 78/670 = 0.116
eff m13 W=1 depth=0.4: overall 192/653 = 0.294
eff m13 W=2 depth=0.05: overall 1/668 = 0.001
eff m13 W=2 depth=0.1: overall 59/707 = 0.083
eff m13 W=2 depth=0.2: overall 172/670 = 0.257
eff m13 W=2 depth=0.4: overall 296/665 = 0.445
eff m13 W=3 depth=0.05: overall 7/691 = 0.010
eff m13 W=3 depth=0.1: overall 111/663 = 0.167
eff m13 W=3 depth=0.2: overall 212/672 = 0.315
eff m13 W=3 depth=0.4: overall 356/654 = 0.544
eff p1092 W=1 depth=0.05: overall 0/190 = 0.000
eff p1092 W=1 depth=0.1: overall 1/195 = 0.005
eff p1092 W=1 depth=0.2: overall 39/189 = 0.206
eff p1092 W=1 depth=0.4: overall 74/209 = 0.354
eff p1092 W=2 depth=0.05: overall 1/208 = 0.005
eff p1092 W=2 depth=0.1: overall 42/189 = 0.222
eff p1092 W=2 depth=0.2: overall 66/198 = 0.333
eff p1092 W=2 depth=0.4: overall 81/175 = 0.463
eff p1092 W=3 depth=0.05: overall 8/184 = 0.043
eff p1092 W=3 depth=0.1: overall 52/221 = 0.235
eff p1092 W=3 depth=0.2: overall 81/230 = 0.352
eff p1092 W=3 depth=0.4: overall 126/212 = 0.594
pixel-pass survivors: 6; after bycatch exclusion: 6 (Skydex matches handled in entry stage)
depth>=0.1 W=1: eff exposure 2.555e+06 star-h (raw 7.778e+07); 95% rate < 4.063e-02 per star-year (N=6)
depth>=0.1 W=2: eff exposure 1.750e+07 star-h (raw 7.778e+07); 95% rate < 5.932e-03 per star-year (N=6)
depth>=0.1 W=3: eff exposure 2.607e+07 star-h (raw 7.778e+07); 95% rate < 3.983e-03 per star-year (N=6)
depth>=0.2 W=1: eff exposure 1.900e+07 star-h (raw 7.778e+07); 95% rate < 5.462e-03 per star-year (N=6)
depth>=0.2 W=2: eff exposure 4.648e+07 star-h (raw 7.778e+07); 95% rate < 2.233e-03 per star-year (N=6)
depth>=0.2 W=3: eff exposure 4.974e+07 star-h (raw 7.778e+07); 95% rate < 2.087e-03 per star-year (N=6)


## Candidates (nature not established for any of them)
Six events pass the frozen (Amendment A1) catalogue cuts and the pixel-level
whole-PSF vetting. For each, the light curve and the baseline / in-dip /
deficit stamps are in the attached figure; the short eclipsing-binary and
artefact readings are not excluded. Catalogue checks were run 2026-12-12 by
position (10 arcsec radius) with must-return controls: SIMBAD via the Harvard
mirror TAP (control: Algol returned) and the local OGLE-IV ident tables
(control: OGLE-LMC-ECL-13794 recovered at 0.2 arcsec). Gaia DR3 (ESA TAP) failed
DNS resolution from the search host and VSX (VizieR TAP) timed out, including
their Algol controls, so Gaia and VSX are recorded as not checked, not as
non-matches. The latent (persistence) statement for each candidate reports two
checks: (a) during vetting, no saturated pixel within 3 px of the predicted
star position in the preceding exposure; (b) a fuller same-detector-pixel
check in the two preceding exposures at the first dip exposure's star pixel
(script 10_figures_latent.py). Seventy-five other catalogue survivors were
excluded as undetermined-latent under check (a).

1. RA 137.990708, Dec -70.686599; p1092 wfi11 date 0, sid 875, mag 20.14; W=3 exposures, depth 27.9%, S_box=50.4, istart=16 (MJD 61356.71032, r0109202001001001001_0246); pixel depth (6 px) 19.2%, (2.5 px)/(6 px)=1.14, single-pixel share 0.16, deficit offset 0.11 px; nearest catalogued neighbour 4.14 arcsec. Latent: same-detector-pixel predecessor check (exposures −1,−2 at the star pixel in the first dip exposure): saturated at that pixel in a preceding exposure = False — passes; the earlier sky-position saturation check during vetting also passed (pix_sat_prev=0, all six). Catalogue checks: SIMBAD: no match; Gaia DR3: not checked (control failed); VSX: not checked (control failed); OGLE (local ident tables): not in OGLE LMC footprint check (non-LMC candidate); local tables are LMC-only. Figure: findings/assets/roman-short-occultation-dip-search-limits/cand1.webp (light curve and baseline/in-dip/deficit stamps).
2. RA 80.394736, Dec -69.183662; lmc wfi08 date 0, sid 294, mag 18.32; W=1 exposures, depth 20.3%, S_box=27.6, istart=94 (MJD 61361.80144, r0101801003001001095_0001); pixel depth (6 px) 18.7%, (2.5 px)/(6 px)=1.18, single-pixel share 0.22, deficit offset 0.74 px; nearest catalogued neighbour 0.87 arcsec. Latent: same-detector-pixel predecessor check (exposures −1,−2 at the star pixel in the first dip exposure): saturated at that pixel in a preceding exposure = True — FAILS the fuller check; a latent-contaminated baseline cannot be excluded for this event; the earlier sky-position saturation check during vetting also passed (pix_sat_prev=0, all six). Catalogue checks: SIMBAD: no match; Gaia DR3: not checked (control failed); VSX: not checked (control failed); OGLE (local ident tables): no match within 10 arcsec in local OGLE ident files. Figure: findings/assets/roman-short-occultation-dip-search-limits/cand2.webp (light curve and baseline/in-dip/deficit stamps).
3. RA 79.822831, Dec -69.863158; lmc wfi18 date 0, sid 8034, mag 19.33; W=1 exposures, depth 15.2%, S_box=22.2, istart=98 (MJD 61361.80688, r0101801003001001099_0001); pixel depth (6 px) 15.0%, (2.5 px)/(6 px)=1.40, single-pixel share 0.38, deficit offset 0.86 px; nearest catalogued neighbour 1.27 arcsec. Latent: same-detector-pixel predecessor check (exposures −1,−2 at the star pixel in the first dip exposure): saturated at that pixel in a preceding exposure = False — passes; the earlier sky-position saturation check during vetting also passed (pix_sat_prev=0, all six). Catalogue checks: SIMBAD: no match; Gaia DR3: not checked (control failed); VSX: not checked (control failed); OGLE (local ident tables): no match within 10 arcsec in local OGLE ident files. Figure: findings/assets/roman-short-occultation-dip-search-limits/cand3.webp (light curve and baseline/in-dip/deficit stamps).
4. RA 80.353087, Dec -69.307889; lmc wfi05 date 0, sid 9222, mag 19.81; W=1 exposures, depth 19.9%, S_box=19.8, istart=83 (MJD 61361.78668, r0101801003001001084_0001); pixel depth (6 px) 10.6%, (2.5 px)/(6 px)=2.04, single-pixel share 0.59, deficit offset 0.48 px; nearest catalogued neighbour 0.64 arcsec. Latent: same-detector-pixel predecessor check (exposures −1,−2 at the star pixel in the first dip exposure): saturated at that pixel in a preceding exposure = False — passes; the earlier sky-position saturation check during vetting also passed (pix_sat_prev=0, all six). Catalogue checks: SIMBAD: no match; Gaia DR3: not checked (control failed); VSX: not checked (control failed); OGLE (local ident tables): no match within 10 arcsec in local OGLE ident files. Figure: findings/assets/roman-short-occultation-dip-search-limits/cand4.webp (light curve and baseline/in-dip/deficit stamps).
5. RA 79.832929, Dec -69.721079; lmc wfi15 date 0, sid 12456, mag 19.91; W=1 exposures, depth 22.3%, S_box=18.6, istart=171 (MJD 61361.90413, r0101801003001001172_0001); pixel depth (6 px) 13.0%, (2.5 px)/(6 px)=1.81, single-pixel share 0.39, deficit offset 0.37 px; nearest catalogued neighbour 0.91 arcsec. Latent: same-detector-pixel predecessor check (exposures −1,−2 at the star pixel in the first dip exposure): saturated at that pixel in a preceding exposure = False — passes; the earlier sky-position saturation check during vetting also passed (pix_sat_prev=0, all six). Catalogue checks: SIMBAD: no match; Gaia DR3: not checked (control failed); VSX: not checked (control failed); OGLE (local ident tables): no match within 10 arcsec in local OGLE ident files. Figure: findings/assets/roman-short-occultation-dip-search-limits/cand5.webp (light curve and baseline/in-dip/deficit stamps).
6. RA 79.976126, Dec -69.873584; lmc wfi18 date 0, sid 5637, mag 19.12; W=1 exposures, depth 13.7%, S_box=18.1, istart=127 (MJD 61361.84555, r0101801003001001128_0001); pixel depth (6 px) 14.1%, (2.5 px)/(6 px)=1.31, single-pixel share 0.38, deficit offset 0.80 px; nearest catalogued neighbour 1.39 arcsec. Latent: same-detector-pixel predecessor check (exposures −1,−2 at the star pixel in the first dip exposure): saturated at that pixel in a preceding exposure = False — passes; the earlier sky-position saturation check during vetting also passed (pix_sat_prev=0, all six). Catalogue checks: SIMBAD: 1 object(s): OGLE LMC-RRLYR-11611 [RR*]; Gaia DR3: not checked (control failed); VSX: not checked (control failed); OGLE (local ident tables): OGLE-LMC-RRLYR-11611 (rrlyr_ident.dat, sep 7.8 arcsec) FLAG: a catalogued RR Lyrae variable lies 7.8 arcsec from the target (a distinct catalogue star, not at the target position). Figure: findings/assets/roman-short-occultation-dip-search-limits/cand6.webp (light curve and baseline/in-dip/deficit stamps).

## Method in brief
Cuts were frozen (2026-12-12T06:20Z) before any dip survivor was examined;
Amendment A1 (07:05Z, after the first two sets showed artefact-dominated
single-exposure passers with no real excess over scrambled) added a
centroid-shift cut and tighter triggers, applied identically to real,
scrambled and inverted data and to the injections. Detrending follows the
sister brightening searches (per-star median, per-exposure common mode by
magnitude and detector position, per-star pixel-phase decorrelation); the dip
search is a 1–3 exposure box with baseline, aperture-confirmation, centroid,
non-repetition and detector-cluster requirements. Survivors were vetted on
Level-2 pixel cutouts (whole-PSF dimming, not a single pixel, centred on the
star, predecessor-exposure saturation checks as above). Injected box/trapezoid
dips set the efficiency; cells without injections contribute zero. A
pixel-level injection subset was not run, so efficiencies are catalogue-level
only, as stated in the tables.

## Boundary with published searches
This entry is the dip counterpart of the published LMC, bulge and M13 short
brightening searches and the primordial-black-hole microlensing search:
those look for brightening events. A 1–3 exposure fade is the signature of a
distant small body occulting a background star for minutes. No occulter
population is assumed, so the result is a per-star dip rate limit, not a
density or mass limit. Programmes in the high-cadence inventory without built
light curves (1028, 1083, 1089, 1096 and shorter stamps) were not searched and
are listed here so the boundary is explicit.

## Files
- findings/assets/roman-short-occultation-dip-search-limits/efficiency.webp — injection efficiency figure
- findings/assets/roman-short-occultation-dip-search-limits/cand1.webp — candidate 1: light curve and baseline/in-dip/deficit stamps
- findings/assets/roman-short-occultation-dip-search-limits/cand2.webp — candidate 2: light curve and baseline/in-dip/deficit stamps
- findings/assets/roman-short-occultation-dip-search-limits/cand3.webp — candidate 3: light curve and baseline/in-dip/deficit stamps
- findings/assets/roman-short-occultation-dip-search-limits/cand4.webp — candidate 4: light curve and baseline/in-dip/deficit stamps
- findings/assets/roman-short-occultation-dip-search-limits/cand5.webp — candidate 5: light curve and baseline/in-dip/deficit stamps
- findings/assets/roman-short-occultation-dip-search-limits/cand6.webp — candidate 6: light curve and baseline/in-dip/deficit stamps
- findings/code/roman-short-occultation-dip-search-limits/tables.txt — concatenated result tables (cutflow, efficiency cells, rate limits, pixel vetting, catalogue checks, latent checks)
- Script bundle (search, injection, vetting and rate scripts; rebuild every table; bulky per-set outputs are regenerated, not bundled):
- findings/code/roman-short-occultation-dip-search-limits/01_search.py
- findings/code/roman-short-occultation-dip-search-limits/02_bulge.py
- findings/code/roman-short-occultation-dip-search-limits/03_inject.py
- findings/code/roman-short-occultation-dip-search-limits/04_collect.py
- findings/code/roman-short-occultation-dip-search-limits/05_pixelvet.py
- findings/code/roman-short-occultation-dip-search-limits/05b_vet_failed.py
- findings/code/roman-short-occultation-dip-search-limits/06_rate.py
- findings/code/roman-short-occultation-dip-search-limits/07_entry.py
- findings/code/roman-short-occultation-dip-search-limits/08_cand_checks.py
- findings/code/roman-short-occultation-dip-search-limits/08b_neigh_check.py
- findings/code/roman-short-occultation-dip-search-limits/09_catalogue_checks.py
- findings/code/roman-short-occultation-dip-search-limits/10_figures_latent.py
- findings/code/roman-short-occultation-dip-search-limits/calcut_copy.py
- findings/code/roman-short-occultation-dip-search-limits/common.py
- findings/code/roman-short-occultation-dip-search-limits/dipbox.py
- findings/code/roman-short-occultation-dip-search-limits/lcprep.py
- findings/code/roman-short-occultation-dip-search-limits/make_jobs.py
- findings/code/roman-short-occultation-dip-search-limits/run_all.sh
- findings/code/roman-short-occultation-dip-search-limits/run_queue.py
- findings/code/roman-short-occultation-dip-search-limits/vizier_copy.py
