---
id: roman-commissioning-comet-activity-candidate
name: 'C/2024 R4 (PANSTARRS): extended coma in Roman commissioning images'
short_description: 'Measured extended coma in Roman commissioning images of a known comet inside the footprint'
claim: 'A known comet inside Roman commissioning footprints shows measured extended coma in the Roman images, passing the frozen activity cuts (detection, growth-curve excess over same-exposure point-source controls, tail-direction and repeatability checks, and the latent-image test). See the Evidence section for the per-exposure measurements.'
claim_type: confirmation
status: candidate
kind: comet-activity-search
moving: true
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: figure
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 120
  survey: auto
  blink_surveys: []
  scale_label: null
  cutouts:
  - src: findings/assets/roman-commissioning-comet-activity-candidate/C_2024_R4__PANSTARRS__r0108702036001001016_0001_det18_f146.webp
    label: 'C/2024 R4 (PANSTARRS): red cross = predicted ephemeris position, white circle = brightest pixel (about 1.1 arcsec along-track from the prediction), cyan cross = r8 windowed centroid; r0108702036001001016_0001 detector 18 f146, 91x91 px cutout from the L2 cal image'
  - src: findings/assets/roman-commissioning-comet-activity-candidate/C_2024_R4__PANSTARRS__r0108702036001001017_0002_det16_f146.webp
    label: 'C/2024 R4 (PANSTARRS): red cross = predicted ephemeris position, white circle = brightest pixel (about 1.1 arcsec along-track from the prediction), cyan cross = r8 windowed centroid; r0108702036001001017_0002 detector 16 f146, 91x91 px cutout from the L2 cal image'
  figure: findings/assets/roman-commissioning-comet-activity-candidate/growth_curves.webp
  figure_caption: 'Aperture growth curves F(r)/F(4px) for the measured positions (right: growth index G=F16/F4 for same-exposure control stars, ticks are the measured positions). Targets are the attempted comets.'
coords:
  ra_deg: 295.065425
  dec_deg: 43.637156
  epoch_mjd: 61347.79270
identifiers:
- MPC comet elements file CometEls.txt, epoch 20261211 (983 rows)
- Roman commissioning release, all 53 programs, 2026-09-15 to 2026-12-08
summary_rows:
- label: comet population
  value: '983 comets'
  dim: every row of MPC CometEls.txt (20261211); C/, P/, D/ and A/ rows as listed
- label: coverage
  value: '16745405 comet-exposures'
  dim: '983 comets x 17035 exposures (exp,filter) in the release; 85032 comet-days over the 87-day window'
- label: screen flags
  value: '97 comet-visits'
  dim: daily coarse pass then exact propagation per flagged visit against the first-last pointing segment with the frozen margin
- label: exact intersections
  value: '9 (comet, exposure)'
  dim: point inside a real detector s_region polygon at mid-exposure, Roman observer, light-time corrected
- label: activity passes
  value: '1'
  dim: frozen cuts A1-A5 plus latent test; per-comet verdicts in the staged tables
- label: cuts frozen
  value: '2026-12-12'
  dim: RULES.md in the staged code, written before any comet was measured; dated amendments inside
viewer_data:
  export_pill: Roman commissioning comet activity search - 983 comets screened, 9 intersections, 1 activity passes
reproduce:
  command: sh findings/code/roman-commissioning-comet-activity-candidate/run_all.sh
  files:
  - path: findings/code/roman-commissioning-comet-activity-candidate/run_all.sh
    label: Commands in the order they were run
  - path: findings/code/roman-commissioning-comet-activity-candidate/RULES.md
    label: Frozen rules (2026-12-12) with dated amendments
  - path: findings/code/roman-commissioning-comet-activity-candidate/tables_bundle.txt
    label: 'Summary tables and logs in one file: screen, exact footprints, Horizons check, measurements, latent test, Skydex check, observer calibration, verdicts, limits'
  - path: findings/code/roman-commissioning-comet-activity-candidate/cometlib.py
    label: Script (shared library)
  - path: findings/code/roman-commissioning-comet-activity-candidate/00_observer_calibration.py
    label: Script
  - path: findings/code/roman-commissioning-comet-activity-candidate/01_screen.py
    label: Script
  - path: findings/code/roman-commissioning-comet-activity-candidate/02_exact.py
    label: Script
  - path: findings/code/roman-commissioning-comet-activity-candidate/03_horizons.py
    label: Script
  - path: findings/code/roman-commissioning-comet-activity-candidate/04_measure.py
    label: Script
  - path: findings/code/roman-commissioning-comet-activity-candidate/05_latent.py
    label: Script
  - path: findings/code/roman-commissioning-comet-activity-candidate/06_skydex_check.py
    label: Script
  - path: findings/code/roman-commissioning-comet-activity-candidate/07_summary.py
    label: Script
  - path: findings/code/roman-commissioning-comet-activity-candidate/03b_sbdb_52p.py
    label: Script (SBDB diagnostic for the 52P edge case)
  - path: findings/code/roman-commissioning-comet-activity-candidate/03c_sbident_52p.py
    label: Script (sb_ident adjudication of the 52P edge case)
  - path: findings/code/roman-commissioning-comet-activity-candidate/04b_diag.py
    label: Script (catalogue neighbourhoods, masking, saturation diagnostics)
  - path: findings/code/roman-commissioning-comet-activity-candidate/04c_52p_clipped.py
    label: Script (52P detector-edge clipped measurement)
  - path: findings/code/roman-commissioning-comet-activity-candidate/04d_crosscheck.py
    label: Script (cutout cross/centroid/brightest-pixel verification for the passing comet)
  - path: findings/code/roman-commissioning-comet-activity-candidate/04e_cutouts_r4.py
    label: Script (regenerated cutouts with predicted/brightest/centroid markers)
  repo: null
  data_inputs: MPC CometEls.txt epoch 20261211; JPL Horizons (read-only, Sun-centred vectors and daily Earth/Sun states); Roman public commissioning release (L2 _wcs.asdf footprints and ephemeris, L2 _cal.asdf and L4 catalogues for attempted intersections only); existing Skydex position index (not rebuilt)
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs (all 53 in the first public release); data processed and served by the Roman Science Operations Center at STScI (MAST). Comet elements: Minor Planet Center. Independent ephemeris check: JPL Horizons.'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
data:
  survey: Roman Space Telescope WFI commissioning data, first public release (2026-09-15 to 2026-12-08)
  release: First public commissioning release, bucket listing 2026-12-11
  usage_rules: Public, non-proprietary data served from the STScI public bucket.
known_check:
  date: '2026-12-12'
  sources:
  - 'MPC CometEls epoch 20261211: the comet population and elements used for the sweep (983 rows)'
  - 'JPL Horizons (read-only): Sun-centred comet state vectors at the emission epochs of intersections/near approaches, and daily Earth/Sun barycentric states for the screen observer. MPC-minus-Horizons offset: 0.38 arcsec median, 5.32 max. Roman-versus-geocentre control offsets are recorded per row in the staged tables (control only; geocentric positions were never used for matching).'
  - 'Skydex index (existing index, not rebuilt): 0 match(es) within 30 arcsec of exact-intersection/attempted positions; none found.'
  result: 'Comet identities and elements are MPC/Horizons known objects by construction; this entry claims no new comet. no position match in the Skydex index'
reported_to: not yet
---

## Evidence
- **Population and window.** Every row of the MPC comet-elements file (epoch 20261211, 983 comets) was propagated with two-body Kepler motion from its elements. The Roman window is the commissioning release (first exposure-header time 2026-09-14 to last 2026-12-08); exposure metadata times are whole-minute starts, handled by using mid-exposure times plus a 60 s allowance in the screen margin.
- **Observer position.** All reported predictions use Roman's own barycentric state from each exposure's wcs ephemeris record. The screen used Earth plus a nominal 0.0100 au anti-sunward L2 offset with a parallax allowance calibrated on the cached header ephemerides (see code/tables_bundle.txt, observer_calibration). Geocentric positions were computed only as a labelled control: Roman-versus-geocentre offsets reach arcminutes for nearby comets, which is why they were not used for matching.
- **Footprints.** Stage 1 screened every comet against every visit (first/last headers, segment plus a measured intra-visit excursion bound and frozen margins); stage 2 streamed the real per-detector s_region polygons of flagged visits and tested the light-time-corrected Roman-observer position at each exposure mid-time. 97 comet-visit pairs were flagged; 9 (comet, exposure) intersections lie inside a detector.
- **Attempt criteria (frozen before measuring).** A pixel measurement was attempted for every exact intersection with predicted magnitude at most 26.5 (comet law from the MPC H), solar elongation at least 35 deg from Roman, and heliocentric distance at most 6 au. 7 detector-exposures were attempted; 2 intersections were below these criteria and are reported ephemeris-only.
- **Extendedness statistic (frozen).** Aperture growth index G = F(16px)/F(4px) on the L2 cal image at the predicted position, minus the median G of isolated same-exposure stars of similar brightness measured identically; second-moment widths (perpendicular to the motion when trailing exceeds 0.30 arcsec), centroid offset, catalogue growth and blend checks. An activity pass required detection, aggregated G excess at least 0.20 at 5 sigma, tail-direction consistency when the ellipticity excess is significant, no blend explanation, repeatability, and the predecessor-exposure latent-image test.
- Same-exposure isolated-star controls (n=270): growth index G=F16/F4 median 1.184, robust scatter 0.265, 95th percentile 2.927.
- **Latent-image (persistence) test.** Latent-image test: see the latent_summary.txt section of the staged tables; any FAIL label is reported in verdicts.csv. (Per-exposure predecessor pairs are in the latent_summary.txt section of the staged tables: for the passing comet, no catalogue source lies within 6 px of its pixel in either preceding exposure on either detector; the brightest source within 40 px is AB 16.7, whose expected latent (1.2e-4 of its flux) is roughly three orders of magnitude below the measured signal.)
- **Novelty.** Skydex index (existing index, not rebuilt): 0 match(es) within 30 arcsec of exact-intersection/attempted positions; none found. Comet activity measured in Roman data is not a published Skydex entry type; any position match above is a coincidence with another entry to be reported, not a comet claim.
 **Passing comet:** C/2024 R4 (PANSTARRS) on 2 detector-exposure(s) (r0108702036001001016_0001 det18 f146; r0108702036001001017_0002 det16 f146), F8 AB 18.23, 18.15, aggregated growth excess 12.95 +- 0.061 (z=211), the brightest pixel lies 1.09 and 1.16 arcsec from the predicted position, displaced along-track toward PA 308 degrees (motion PA 303 degrees; script 04d_crosscheck.py), while the r=8px windowed centroid about the predicted pixel (the cen_off values in the tables, 0.21 and 0.23 arcsec) is pulled toward the window centre for this offset extended source (r=24px centroids: 0.66 and 0.61 arcsec). In the cutouts the red cross is the predicted ephemeris position and the white circle is the brightest pixel; the cross is correctly placed, and the visible offset is the coma peak displacement just stated. The catalogue source tracks the comet ephemeris between the two exposures (offsets 0.25 and 0.34 arcsec, sum below the 1.15 arcsec inter-exposure motion, excluding a static source), its growth is unchanged when neighbouring catalogue sources are masked, displaced positions show no comparable flux, and the predecessor-exposure latent test passes (no catalogue source within 6 px in the preceding exposures on either detector). 372P/McNaught fails the blend/crowd cut (displaced positions in its crowded bulge field reproduce its large-aperture flux; no centred radial profile), 52P/Harrington-Abell is detected at catalogue level with no significant growth excess, and P/2024 J1 is not detected (per-exposure 3-sigma F8 limits in the staged tables).

## Measured
- Intersections and per-object measurements or limits are in code/tables_bundle.txt (verdicts.csv and limits_table.csv sections): for each attempted intersection, F8 flux and AB magnitude or 3-sigma limit, growth-index excess and its 3-sigma upper limit, centroid offset from the ephemeris position, and the frozen-cut verdict per comet. Centroid offset here means the flux-weighted centroid within r=8px of the predicted pixel (weights max(pixel-background,0)), converted to arcsec with the fitted sky-to-pixel Jacobian; for an extended source whose peak is offset from the prediction this windowed centroid is pulled toward the window centre and is not the peak offset (for the passing comet the brightest-pixel offsets are 1.09 and 1.16 arcsec, along-track; see the crosscheck_r4.txt section of the staged tables).
- Horizons independent check: 0.38 arcsec median, 5.32 max. Where a Horizons position was available it was used as the measurement centre; MPC and Horizons positions are both tabulated.

## Inferred
- The passing comet's measured growth curve and catalogue aperture fluxes (see staged tables) show most of its detected flux outside 0.44 arcsec (4 px), i.e. an extended coma at the fitted ephemeris position, at heliocentric distance about 5.3 au and geocentric (Roman) distance about 5.2 au during these exposures. No coma size, production rate or nucleus magnitude is inferred here; the catalogue FWHM (about 4.4-4.8 arcsec for the pipeline segment) and the aperture fluxes are the measurements, and any physical coma model would be a further step. For the non-passing attempted comets, the stated limits bound any extended component in these exposures; they do not prove those comets were inactive.

## Confidence
- Coverage completeness rests on the screen margins stated in RULES.md (mosaic half-diagonal, calibrated Roman screen-parallax allowance, measured intra-visit excursion bound, 60 s timing allowance, 0.05 deg element allowance) and on the exact s_region test for every flagged visit. Two-body propagation from MPC elements over months to years from perihelion is the main ephemeris risk; it is mitigated by the Horizons check for every intersection and near approach, and any large MPC-Horizons disagreement would have been reported as ephemeris-uncertain.
- Sensitivity rests on the same-exposure control-star growth distribution in the staged tables; no synthetic coma injections were run (stated in RULES.md as the frozen plan for a pure non-detection sweep), so the limits are control-scatter based, not injection-efficiency based.

## Left out
- Comets not in the MPC CometEls file of 2026-12-11 (including any comet discovered after that epoch, and objects classed only as asteroids) are outside the stated population.
- Intersections below the frozen attempt criteria have no pixel limit claimed.
- A published point-like mover as an in-frame negative control (RULES R5) was NOT checked: no published-mover position was tested against the measured exposures. The controls actually used are same-exposure isolated stars and displaced positions, plus the neighbour-masked re-measurements in the diagnostics.
- Imaging that exists only as Level 1 or is unreleased was not searched. Nothing was sent to the Minor Planet Center, the Transient Name Server, the AAVSO or GCN.

## Open questions
- Whether the coordinator wishes to publish this scoped search as an entry, hold it as a by-product, or extend the population (for example to asteroid-classed objects with cometary elements, or to a later MPC epoch).
