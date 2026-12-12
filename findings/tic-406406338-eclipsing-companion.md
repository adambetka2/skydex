---
id: tic-406406338-eclipsing-companion
name: TIC 406406338 (eclipsing companion candidate)
batch_count: null
short_description: "A shallow V-shaped 2 ppt dip every 3.71 days on a G star with Gaia RUWE 5.7; grazing eclipsing companion candidate"
claim: "TIC 406406338 (Tmag 11.6, a G star about 385 pc away) shows a V-shaped 2.1 ppt, 1.7 h dip every 3.712536 d in 3 TESS QLP sectors (2023 and 2025; 17 transits, 14 at 3 sigma or more) and in TESScut pixels of sectors 29 (2020) and 42 (2021). Difference images in 5 sectors centre the dip 2.4 arcsec from the Gaia position of the star, within the 0.7 to 4.5 arcsec spread of 6 known TOIs measured the same way; the nearest other Gaia source is 28.6 arcsec away and would need a 97 per cent eclipse. Per-transit depths agree (chi-square 16.6 for 16 dof), odd and even depths agree (1.5 sigma) and there is no secondary eclipse (below 0.40 ppt at 3 sigma). The star is absent from the TOI, CTOI, NASA Exoplanet Archive, MAST TCE, VSX, SIMBAD, VizieR variable-star and eclipsing-binary tables (including the Kostov et al. 2025 TESS list), Villanova, Gaia eclipsing-binary, orbit and exoplanet tables and Skydex on 2026-12-12. Every limb-darkened fit puts the chord on the stellar limb (grazing), Gaia RUWE is 5.7 and the star sits 0.9 mag above the main sequence, so it is most likely an unresolved pair: this is an eclipsing companion candidate, not a planet. Which star of the pair is eclipsed is not known."
claim_type: new discovery
status: candidate
kind: eclipsing companion candidate
moving: false
discoverer: "Tim Lantin (@timlantin)"
discovered_date: "2026-12-12"
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 120
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: findings/assets/tic-406406338-eclipsing-companion/tic-406406338.png
  figure_caption: "Left: QLP sectors 69, 92 and 96 folded on the period. Second panel: the dip, 15-minute median bins. Right: difference images (out of transit minus in transit) of sectors 96, 42 and 69, 11x11 TESS pixels (21 arcsec each); x marks the Gaussian centroid of the dip. A second figure (sky centroids, depth by sector and reduction, phase 0.5, odd/even) is in the Evidence section."
coords:
  ra_deg: 341.858810
  dec_deg: -18.662945
  epoch_mjd: 57388.0
identifiers:
  - "TIC 406406338"
  - "Gaia DR3 2401512512379264896"
summary_rows:
  - label: period
    value: "3.712536 d"
    dim: "+- 0.000018 d; straight line through the mid-times of sectors 69, 92 and 96 (2023 to 2025), errors scaled by the reduced chi-square (4.1)"
  - label: mid-transit
    value: "BTJD 3919.2155"
    dim: "+- 0.0018 d; last observed epoch (BJD - 2457000). Reference BTJD 3715.0260 +- 0.0015"
  - label: depth
    value: "2.08 ppt"
    dim: "+- 0.14 ppt; box depth of the 3 joined QLP sectors. V-shaped: trapezoid depth 2.8 ppt, flat fraction 0.1"
  - label: duration
    value: "1.70 h"
    dim: "1.61 to 1.79 h; first to last contact, limb-darkened MCMC fit with the TIC density prior"
  - label: transits measured
    value: "17 in 3 QLP sectors, 14 at 3 sigma or more; dip also in TESScut pixels of sectors 29 and 42"
    dim: "per-transit chi-square 16.6 for 16 dof; 200 off-transit null phases reach that value 55 per cent of the time"
  - label: star
    value: "G 12.09, BP-RP 0.87, parallax 2.61 +- 0.08 mas, RUWE 5.73 (DR3) / 5.94 (DR4)"
    dim: "TIC 8.2: Teff 5704 K, 1.48 Rsun, 1.02 Msun; Gaia DR3 GSP-Phot 5441 K, [M/H] -0.65; FLAME 1.42 Rsun, 0.94 Msun (single-star models); no Gaia orbit"
  - label: host in the colour-magnitude diagram
    value: "0.87 mag above the 50-pc median at its colour (DR3; 0.91 in DR4)"
    dim: "no extinction correction (Gaia A_G 0.002); with RUWE 5.7, screen (b) sends it to the eclipsing-companion track"
  - label: odd/even
    value: "2.17 +- 0.19 ppt odd, 1.79 +- 0.19 ppt even"
    dim: "1.45 sigma apart"
  - label: secondary eclipse
    value: "none: 0.09 +- 0.11 ppt at phase 0.5"
    dim: "3-sigma limit 0.40 ppt; calibrated scan of all phases, maximum 2.1 sigma, p = 0.86"
  - label: shape
    value: "grazing: P(b + k > 1) = 1.00 (TIC density prior), 1.00 (Gaia FLAME prior), 0.96 (free density)"
    dim: "b = 1.35 (1.10 to 1.62) with the TIC prior; the best non-grazing fit (b = 0.9, k = 0.058) is worse by 22.6 (TIC prior), 39.0 (Gaia prior) or 7.6 (free density) in -2 ln L"
  - label: difference image
    value: "on or next to the star in 5 of 5 sectors; mean centroid 2.4 arcsec from the Gaia position"
    dim: "chi-square 18.2 for 10 dof about the star, 1,707 about the nearest Gaia neighbour (G 18.8 at 28.6 arcsec); 6 known TOIs measured the same way in sector 96: 0.7 to 4.5 arcsec"
  - label: Gaia radial velocities
    value: "DR4: 30 epochs over 5.1 yr, scatter 2.6 km/s, equal to the per-epoch errors (ratio 0.93)"
    dim: "a star of 0.1 Msun or more orbiting the bright star every 3.7 d would make about 9 km/s of scatter; see Derived"
  - label: status
    value: "eclipsing companion candidate; one declared rule override (screen a)"
viewer_data:
  plot:
    mode: phase
    x_label: "Orbital phase (P = 3.712536 d), within 6 h of mid-transit"
    y_label: "Relative flux (ppt)"
    series:
      - label: "TIC 406406338 - QLP sectors 69, 92, 96, 15-minute bins (mean, standard error)"
        points: [[-0.06594, -0.1, 0.28], [-0.06313, 0.02, 0.37], [-0.06033, 0.47, 0.3], [-0.05752, 0.27, 0.28], [-0.05471, 0.42, 0.31], [-0.05191, 0.2, 0.33], [-0.0491, -0.22, 0.3], [-0.0463, 0.31, 0.36], [-0.04349, -0.02, 0.35], [-0.04068, 0.23, 0.28], [-0.03788, 0.05, 0.33], [-0.03507, 0.24, 0.27], [-0.03227, 0.46, 0.27], [-0.02946, 0.55, 0.29], [-0.02666, 0.2, 0.27], [-0.02385, -0.29, 0.33], [-0.02104, 0.06, 0.32], [-0.01824, -0.17, 0.35], [-0.01543, 0.32, 0.35], [-0.01263, -0.07, 0.28], [-0.00982, 0.55, 0.34], [-0.00701, -0.95, 0.32], [-0.00421, -1.67, 0.31], [-0.0014, -2.03, 0.36], [0.0014, -2.37, 0.32], [0.00421, -1.75, 0.31], [0.00701, -0.43, 0.32], [0.00982, 0.62, 0.28], [0.01263, -0.34, 0.3], [0.01543, 0.17, 0.36], [0.01824, -0.24, 0.3], [0.02104, 0.18, 0.31], [0.02385, 0.11, 0.35], [0.02666, 0.18, 0.34], [0.02946, 0.02, 0.27], [0.03227, -0.18, 0.33], [0.03507, 0.1, 0.35], [0.03788, -0.09, 0.26], [0.04068, -0.11, 0.36], [0.04349, -0.27, 0.29], [0.0463, 0.19, 0.27], [0.0491, 0.05, 0.35], [0.05191, 0.21, 0.27], [0.05471, 0.25, 0.36], [0.05752, -0.16, 0.25], [0.06033, 0.07, 0.27], [0.06313, 0.14, 0.35], [0.06594, 0.27, 0.29]]
reproduce:
  command: "bash findings/code/tic-219329329-transit-candidate/proc_sector.sh 96 <dir with the sector-96 search results> && bash findings/code/tic-406406338-eclipsing-companion/run_s96.sh"
  files:
    - path: findings/code/tic-406406338-eclipsing-companion/results_406406338.json
      label: "Every measured number for this star: detection, all-sector check, transit fits (grid and three MCMC runs), per-transit depths and their null calibration, ephemeris, secondary and odd/even, sky centroids, colour-magnitude position, Gaia FLAME parameters, Gaia DR3/DR4 rows, ground archives"
    - path: findings/code/tic-406406338-eclipsing-companion/novelty_406406338.json
      label: "Catalogue lookups for this star with the result of each positive control, including the hand-run Kostov+ 2025, SIMBAD, ExoFOP and Skydex checks and the Gaia DR4 classifier and radial-velocity rows"
    - path: findings/code/tic-406406338-eclipsing-companion/search_s96.json
      label: "Sector-96 search: counts at each stage, mirrored-flux control, blind TOI recovery, triage and pixel-vetting counts, all-sector check of the 6 unlisted pixel-clean stars, centroid control on 6 known TOIs"
    - path: findings/code/tic-406406338-eclipsing-companion/vetted_s96.csv
      label: "All 61 pixel-vetted sector-96 periodic hits with their verdicts"
    - path: findings/code/tic-406406338-eclipsing-companion/epochs_406406338.csv
      label: "Depth at each predicted transit time"
    - path: findings/code/tic-406406338-eclipsing-companion/fold_406406338.csv
      label: "Folded light curve, 15-minute bins (the viewer data)"
    - path: findings/code/tic-406406338-eclipsing-companion/CRITERIA_transits.txt
      label: "Search rules, the pre-set host screens, every sector-96 change and the declared override"
    - path: findings/code/tic-406406338-eclipsing-companion/run_s96.sh
      label: "Every post-processing command run for sector 96, in order"
    - path: findings/code/tic-406406338-eclipsing-companion/40_collect_p96.py
      label: "Merges the outputs into the three JSON files"
    - path: findings/code/tic-406406338-eclipsing-companion/38_fig_p96.py
      label: "Second figure (centroids, depth by sector, phase 0.5, odd/even)"
    - path: findings/code/tic-219329329-transit-candidate/proc_sector.sh
      label: "Search post-processing pipeline (published with an earlier finding)"
    - path: findings/code/tic-349197137-eclipsing-companion/25_deep_p93.py
      label: "All-sector check (published with an earlier finding, unchanged)"
    - path: findings/code/tic-349197137-eclipsing-companion/fit_p93.py
      label: "Density-prior MCMC transit fit (published with an earlier finding, unchanged)"
    - path: findings/code/tic-349197137-eclipsing-companion/33_centroid_sky.py
      label: "Sky-frame difference-image centroids (published with an earlier finding, unchanged)"
    - path: findings/code/tic-121288508-eclipsing-companion/43_pertransit_null_p99.py
      label: "Null calibration of the per-transit depth chi-square (published with an earlier finding, unchanged)"
  repo: null
  data_inputs: "TESS QLP light curves (HLSP, sectors 69, 92, 96) and TESScut FFI cutouts (sectors 2, 29, 42, 69, 92, 96) from MAST; TIC 8.2; Gaia DR3 and DR4 (ESA archive); ExoFOP-TESS TOI and CTOI tables; NASA Exoplanet Archive; ASAS-SN Sky Patrol V3; all public"
credit:
  observed_by: "NASA TESS; ESA Gaia"
  measured_by: "Tim Lantin, from light curves made by the MIT Quick-Look Pipeline (QLP; Huang et al. 2020; Kunimoto et al. 2021) and TESS full-frame images served by MAST TESScut; TESS Input Catalog and SPOC-calibrated full-frame images (TESS Science Processing Operations Center); ASAS-SN Sky Patrol"
  found_by: "Tim Lantin (@timlantin), with AI assistance (Claude Code)"
data:
  survey: "NASA TESS"
  release: "QLP sectors 69, 92 and 96 and TESScut cutouts as held at MAST on 2026-12-12; Gaia DR3 and DR4"
  usage_rules: "Public archive data; no restrictions"
known_check:
  date: "2026-12-12"
  sources:
    - "ExoFOP TOI table (8,183 rows) and CTOI table (5,139 rows), downloaded 2026-12-12, by TIC and within 21 arcsec (control: pi Men = TOI 144.01 by TIC and by position); and the pipeline's own TOI/CTOI lookups by TIC and within 60 arcsec; read only"
    - "NASA Exoplanet Archive ps and toi tables, by TIC and within 60 arcsec (control pi Men; negative control TIC 123)"
    - "MAST TESS TCE list for the TIC (control pi Men; negative control TIC 123)"
    - "AAVSO VSX live API, 10 and 63 arcsec (control FU Pup)"
    - "SIMBAD, CfA mirror TAP (simbad.cfa.harvard.edu), 30-arcsec cone, with pi Men before and after and an empty-field negative control; also the pipeline's CfA lookup (control FU Pup passed); its Strasbourg attempt failed its control (HTTP 404) and is not counted"
    - "VizieR (Harvard mirror), 21 variability and eclipsing-binary tables (VSX, GCVS, ASAS-SN, ASAS-3, ATLAS, ZTF, WISE, Prsa+ 2022 TESS EBs, Kostov+ 2025 TESS EB candidates, Gaia DR3 variability, OGLE and others) at 21 arcsec, each table self-tested immediately before its cone (20 passed; J/MNRAS/503/200 failed and is not counted); triage cones at 42 arcsec (63 arcsec for Kostov+ 2025)"
    - "Kostov+ 2025 TESS EB candidates (J/ApJS/279/50) again by hand at 21 arcsec, with control TIC 1051 recovered before and after in the same session"
    - "Villanova TESS eclipsing-binary catalogue page for the TIC (positive and negative controls passed)"
    - "Gaia DR3 nss_two_body_orbit, vari tables and vari_planetary_transit; Gaia DR4 main-table flags and every DR4 vari_ and nss_ table for the source; DR4 vari_eclipsing_binary, nss_two_body_orbit, gaia_exoplanet_candidates, vari_planetary_transit and nss_multiplicity within 21 arcsec (each cone self-tested on a row of its table)"
    - "7 VizieR planet-candidate tables (5 others failed their self-tests and are not counted)"
    - "arXiv full-text search for the TIC and Gaia identifiers (positive control passed)"
    - "Skydex repository findings including code/ tables (by TIC and Gaia ID; control TIC 349197137 found), and pull requests: search in all states (control TIC 349197137 -> #559) and the diffs of all 7 open pull requests"
    - "ALeRCE ZTF alert broker, detections of ZTF20acxlchd (0.7 arcsec) and ZTF24abavtnw (0.9 arcsec), folded on the TESS ephemeris"
    - "Ground archives at the TESS ephemeris: ASAS-SN Sky Patrol V3, SuperWASP DR1 (CERIT-SC), KELT (NASA Exoplanet Archive); control WASP-4 b recovered in ASAS-SN (S/N 18.6) and SuperWASP (S/N 36.6)"
  result: "No entry for TIC 406406338 or any source within the search radius in the TOI, CTOI, Exoplanet Archive, TCE, VSX, SIMBAD, VizieR, Kostov+ 2025, Villanova, Gaia eclipsing-binary, orbit, exoplanet or multiplicity, arXiv or Skydex lookups; every counted lookup's positive control passed. Gaia DR4 flags the star VARIABLE (score 0.98) with no best class (highest classifier probabilities SOLARLIKE 0.60 and OTHER 0.55; eclipsing classes below 0.001); DR3 has no variability flag. ASAS-SN g gives 1.3 +- 1.6 ppt at the TESS ephemeris (not informative at this depth); SuperWASP has no object within 20 arcsec and KELT no light curve. ALeRCE lists two single-detection ZTF alerts on the star, neither within 24 h of a predicted mid-transit. Not checked: Gaia DR4 vari_summary row (archive time-out), Gaia DR4 epoch photometry, ATLAS forced photometry, ZTF light curves, 5 VizieR planet-candidate tables and 1 variability table (J/MNRAS/503/200) whose self-tests failed."
reported_to: "not yet"
---
## Evidence

![Sky-frame centroids per sector, depth by sector and reduction, phase 0.5, odd and even transits](assets/tic-406406338-eclipsing-companion/tic-406406338-checks.png)

**Search and funnel.** Found in the sector-96 Transit Least Squares search of 216,943 dwarfs (TIC radius up to 1.5 Rsun, |b| > 20 deg) at P = 3.7152 d, SDE 13.7, S/N 10.4, depth 2.2 ppt, 5 transits. Rule T passed 218 real against 142 mirrored-flux detections (7 in both, dropped); the shared-ephemeris rule E dropped 57 of the remaining 211 (and 47 of the mirrored ones), leaving 154 periodic hits against 95. In the blind recovery, of the 186 not-false-positive TOIs with P = 0.6 to 8.9 d on searched stars, the period was found for 117 (102 at SDE >= 9) and 43 passed the full rule T (73 without the 1 per cent depth ceiling). Catalogue triage queued 61 hits (93 dropped as catalogued targets, Kostov+ 2025 EBs or their neighbours, Gaia DR3 NSS, or a variable neighbour at the same period; no lookup errors) and pixel vetting (rules V1 to V7, unchanged) passed 13. Seven of the 13 are known TOIs, recovered at their catalogue periods (TOI 842, 2649, 2308, 2376, 361 and 6845 within 0.2 per cent, TOI 362 at half its period); five more TOIs failed one pixel rule. The other 6 went to the all-sector check; this star is the only one staged (the others are held: three with odd/even differences of 6.5 to 12.5 sigma, two of them also changing depth between sectors and one with a 43-sigma secondary; one at low S/N with a 4.6-sigma odd/even difference; and one whose spectroscopic orbit at the same period is already in Gaia DR4).

**All sectors.** QLP sectors 69 (2023), 92 (2025) and 96 (2025) joined: the dip is at >= 4 sigma in each (box depths 2.14 +- 0.24, 2.16 +- 0.25 and 1.90 +- 0.20 ppt). Of 17 transits, 14 are individually at 3 sigma or more; the per-transit chi-square (16.6 for 16 dof) is matched or exceeded by the same statistic at random off-transit phases 55 per cent of the time. QLP files of sectors 2, 29 and 42 use an older format; the TESScut pixels show the dip at 2.1 ppt in sector 42 (2021) and 1.2 ppt in sector 29 (2020, noisier) in 3x3 pixels on the 2023 to 2025 ephemeris; sector 2 (30-minute cadence) had too few usable transits. The three QLP mid-times scatter by a few minutes about a straight line (chi-square 4.1 for 1 dof; the period error above is scaled up accordingly).

**On target, sector by sector** (`33_centroid_sky.py`; offsets east and north in arcsec from the TIC position; the Gaia DR3 position is at 0.48, -0.34).

| Sector | Transits | Centroid east, north (arcsec) | Depth 1x1 / 3x3 / 5x5 px (ppt) |
|---|---|---|---|
| 29 | 6 | -2.47 +- 3.22, 3.92 +- 3.60 | 0.9 / 1.2 / 0.9 |
| 42 | 5 | -4.88 +- 4.28, -2.62 +- 1.57 | 2.9 / 2.1 / 2.1 |
| 69 | 5 | -2.44 +- 0.93, 2.05 +- 4.11 | 2.2 / 2.1 / 2.3 |
| 92 | 7 | -1.05 +- 1.89, 1.21 +- 1.37 | 1.8 / 1.9 / 2.0 |
| 96 | 5 | -0.13 +- 1.71, -0.69 +- 2.43 | 1.9 / 2.2 / 2.2 |

Weighted mean (-1.90 +- 0.72, -0.09 +- 0.90) arcsec, 2.4 arcsec from the Gaia position; chi-square 18.2 for 10 dof about the star. The same code on the six known TOIs that passed pixel vetting in sector 96 (TOI 842, 2649, 2308, 2376, 361, 6845; 5 to 14 transits each) puts their dips 0.7 to 4.5 arcsec from their Gaia positions, so an offset of this size is within the method's systematic error. The only Gaia DR3 sources within 42 arcsec are G 18.8 at 28.6 arcsec (chi-square 1,707; it would need a 97 per cent eclipse), G 20.0 at 37.9 and G 20.8 at 40.1 arcsec. The depth does not grow with aperture size, as it would for a source outside the central pixel. The companion implied by the high RUWE is unresolved and lies far inside one TESS pixel; these centroids cannot tell it apart from the bright star.

**Host star.** Gaia DR3 RUWE 5.73 and DR4 RUWE 5.94, ipd_frac_multi_peak 0, DR4 astrometric excess noise 0.74 mas and ipd_gof_harmonic_amplitude 1.77: the astrometry does not fit a single star, which points to an unresolved companion (or a pair unresolved by Gaia's window). No Gaia NSS orbit in DR3 or DR4 and no DR4 multiplicity row within 21 arcsec. M_G = 4.17, 0.87 mag above the median of Gaia DR3 stars within 50 pc at its BP - RP of 0.87 (DR4: 0.91 mag), without an extinction correction (Gaia A_G 0.002). Near-equal twins sit 0.75 mag above a single star, so the position fits an unresolved pair of similar G stars; it also fits a slightly evolved single star, which FLAME (single-star models) prefers. The RUWE-affected parallax (2.61 +- 0.08 mas) adds uncertainty to M_G. Screen (b) fires on both counts.

**Shape, secondary, odd/even.** Limb-darkened fit (quadratic, emcee, 32 walkers x 4,000 steps, QLP sectors 69, 92, 96; `fit_p93.py`) with a stellar-density prior: with the TIC value (0.31 solar, +-0.11 dex), every posterior sample is grazing, b = 1.35 (16th to 84th percentile 1.10 to 1.62), k = 0.41 (0.17 to 0.67); with the Gaia FLAME density (0.33 solar, +-0.05 dex) every sample is grazing as well. Left free, the density stays at 0.35 (0.27 to 0.47) solar and 96 per cent of samples are grazing. The best non-grazing solution (b = 0.9, k = 0.055 to 0.058, about 0.8 Rjup) is worse than the best grazing one by 22.6 (TIC prior), 39.0 (Gaia prior) and 7.6 (free) in -2 ln L, and the pipeline grid fit (`28_fit.py`) allows no non-grazing solution at all. Autocorrelation times are 80 to 170 steps. Secondary at phase 0.5: 0.09 +- 0.11 ppt (0.8 sigma; 3-sigma limit 0.40 ppt); the deepest box at any other phase reaches 2.1 sigma, matched by time-shifted copies of the light curve 86 per cent of the time. Odd 2.17 +- 0.19, even 1.79 +- 0.19 ppt (1.45 sigma).

**Velocities.** Gaia DR4 gives a mean of -13.3 +- 0.5 km/s from 31 transits; its variability row lists 30 epochs over 1,876 days with a standard deviation of 2.58 km/s, 0.93 times the typical per-epoch error (DR3: 18 transits, chi-square p = 0.25). The velocities are consistent with a constant. This measures the bright star (it dominates the spectrum); it does not constrain a fainter companion's orbit.

**Gaia variability.** Gaia DR4 phot_variable_flag VARIABLE (score 0.98) with no best class; the classifier's highest probabilities are SOLARLIKE 0.60 and OTHER 0.55, and every eclipsing class is below 0.001. DR3 NOT_AVAILABLE. Screen (a) fires; see the override below.

**Ground photometry (archival, 2026-12-12).**
- ASAS-SN Sky Patrol V3 (AV3_224726.11-183946.6, 0.57 arcsec; 4,446 g and 1,022 V points, 2017 to 2026): box depth at the TESS ephemeris 1.3 +- 1.6 ppt in g and 4.4 +- 2.8 ppt in V. Neither detects nor excludes a 2 ppt dip. Control: WASP-4 b recovered at 22 ppt (S/N 18.6).
- SuperWASP DR1: no object within 20 arcsec (control WASP-4 b recovered at S/N 36.6). KELT: no light curve (control position returned its rows).
- ALeRCE: two single-detection ZTF alert objects lie on the star (ZTF20acxlchd at 0.7 arcsec, MJD 59197.11, positive difference; ZTF24abavtnw at 0.9 arcsec, MJD 60534.27, negative difference), 24 and 40 h from the nearest predicted mid-transit; not eclipse-related.
- Not checked: Gaia DR4 epoch photometry, ATLAS forced photometry, ZTF light curves.

**Declared rule override (one).** Screen (a) of 2026-12-10 says a Gaia DR4 VARIABLE flag or a non-transit best class stops the deep-dive; the 21:00 amendment exempts SOLARLIKE or class-less flags on M and late-K dwarfs only, and this host is a G star (5440 to 5700 K). The deep-dive was done anyway, as for the merged TIC 349197137. The reasons are that the flag carries no class, eclipsing classes score below 0.001, and the astrometry marks an unresolved pair. Gaia photometry of such pairs can vary with scan direction; that is a plausible cause, not a tested one. The all-sector check grades the star "not staged: RUWE 5.7", which bars planet wording. It is framed as an eclipsing companion candidate (grazing fit, high RUWE, host above the main sequence). All sector-96 changes are listed in `CRITERIA_transits.txt`.

## Numbers

- Period 3.712536 +- 0.000018 d; mid-transit BTJD 3715.0260 +- 0.0015 (epoch 142 from BTJD 3187.8483), last observed BTJD 3919.2155 +- 0.0018 (epoch 197).
- Box depth 2.08 +- 0.14 ppt (3 sectors joined; per-transit mean 1.84 ppt); trapezoid depth 2.8 ppt, flat fraction 0.1; duration 1.70 h (1.61 to 1.79 h; MCMC, TIC prior); a/R 6.9.
- Star: TIC 406406338, Gaia DR3 2401512512379264896, RA 341.858810, Dec -18.662945 (ICRS, epoch 2016.0), Tmag 11.63, G 12.09, BP - RP 0.87, parallax 2.610 +- 0.081 mas (DR3), 2.594 +- 0.070 mas (DR4); TIC 8.2 Teff 5704 K, 1.48 Rsun, 1.02 Msun, density 0.31 solar.

## Derived, with assumptions

If the eclipser orbits the bright star (TIC: 1.48 Rsun, 1.02 Msun): orbital distance 0.047 AU (a/R 6.9). The chord is grazing in every fit with the catalogued density, so only a lower limit on the eclipser's size follows; the grazing posterior runs from about 2.5 to 9.6 Rjup (k 0.17 to 0.67), i.e. a low-mass star. On the bright star, such a companion of 0.1 Msun or more would give a velocity semi-amplitude of about 13 km/s and a scatter near 9 km/s in the Gaia velocities, against the observed 2.6 km/s. That is a rough reading of summary statistics, not an orbit fit. With the high RUWE and the position above the main sequence, it suggests the eclipse happens on a fainter star of the unresolved pair rather than on the bright star. The eclipse would then be diluted, and deeper on its own star. If instead the dip comes from an unrelated background binary within about an arcsecond, nothing about its components follows.

## False positives not excluded

A stellar eclipsing binary that is part of the unresolved pair (a hierarchical triple) or behind it, closer than about 1 arcsec; a grazing stellar eclipse at twice the period with equal eclipses (odd and even agree to 1.5 sigma, so this cannot be told apart); a grazing low-mass star on the bright star, which the Gaia velocity scatter argues against only roughly. None of these is a planet. The dip is real and comes from within a few arcseconds of the star; which star is eclipsed is open.

## Confidence

That the periodic dip exists: high (3 QLP sectors at >= 4 sigma each, plus TESScut sector 42; 17 transits with consistent depths). That it comes from this star system (within about 1 arcsec): moderate to high (5 sectors; offsets inside the control spread; no catalogued neighbour can produce it). Which component is eclipsed, and by what: not established. These are judgments.

## What would settle it

High-resolution imaging or speckle (to resolve the pair suggested by RUWE 5.7), high-resolution spectra (a second set of lines, and velocities at the two quadratures; a 0.1 Msun companion of the bright star would give about 13 km/s), and multi-colour transit photometry (a diluted eclipse on a cooler companion changes depth with colour). Next transits: BTJD 3919.2155 + n x 3.712536.

## Code

`findings/code/tic-406406338-eclipsing-companion/`: the post-processing commands in order (`run_s96.sh`), the two sector-96 copies of scripts that were changed (`*_p96.py`, with the change stated in each header), the merged result tables, the vetting verdicts and the rules. The search pipeline (`proc_sector.sh`, steps 05 to 30) is the one published in `findings/code/tic-219329329-transit-candidate/`. The centroid, secondary, timing, colour-magnitude, archive and MCMC fit scripts are the ones published in `findings/code/tic-349197137-eclipsing-companion/`, and the per-transit null and two lookup scripts are in `findings/code/tic-121288508-eclipsing-companion/`, all unchanged (MD5-checked).

## Log

- 2026-12-12: staged. Not submitted anywhere; nothing sent to any party.
