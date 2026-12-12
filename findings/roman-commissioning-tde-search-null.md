---
id: roman-commissioning-tde-search-null
name: 'Roman commissioning fields: no tidal disruption event in 192,789 galaxy nuclei'
batch_count: null
short_description: No tidal disruption event among 192,789 galaxy nuclei in 4 repeat-visit Roman fields; 0.23 expected
claim: A search for a new, brightening or fading point source at the nuclei of 192,789 galaxies in 4 Roman WFI commissioning
  fields observed on two to four dates finds no object that meets the pre-set conditions for a tidal disruption event candidate
  (nuclear within the measured positional error, no sign of an active nucleus, blue). In the one field where the colour condition
  could not be applied as written, because the two filters were taken on different dates, one galaxy shows a blue brightening
  at its nucleus over two months; it is listed as an open nuclear transient for which a tidal disruption event, a flare of
  an active nucleus and a supernova near the nucleus all remain possible. With the efficiency measured from injected sources,
  a published luminosity function predicts 0.23 detections (0.18 to 0.26 over the light-curve and temperature ranges tried),
  so finding none is the expected outcome and sets no limit on the rate.
claim_type: null-result
status: candidate
kind: tidal-disruption-event-search-null-result
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  cutouts:
  - src: findings/assets/roman-commissioning-tde-search-null/c1020_6690_f062_low.webp
    label: 'Closest object 1 (RA 140.68692, Dec +27.09357): F062, 2026-10-24, N up, E left'
  - src: findings/assets/roman-commissioning-tde-search-null/c1020_6690_f062_high.webp
    label: 'Closest object 1: F062, 2026-11-01'
  - src: findings/assets/roman-commissioning-tde-search-null/c1020_6690_f062_diff.webp
    label: 'Closest object 1: F062 difference (later minus earlier)'
  - src: findings/assets/roman-commissioning-tde-search-null/hltds1062_9197_f062_high.webp
    label: 'Closest object 2 (RA 58.41650, Dec -49.35384): F062, 2026-09-29'
  - src: findings/assets/roman-commissioning-tde-search-null/hltds1062_9197_f062_low.webp
    label: 'Closest object 2: F062, 2026-10-11'
  - src: findings/assets/roman-commissioning-tde-search-null/hltds1062_9197_f062_diff.webp
    label: 'Closest object 2: F062 difference (earlier minus later)'
  - src: findings/assets/roman-commissioning-tde-search-null/cosmos1049_23349_f062_low.webp
    label: 'Closest object 3 (RA 150.49805, Dec +2.20435): F062, 2026-11-12'
  - src: findings/assets/roman-commissioning-tde-search-null/cosmos1049_23349_f062_high.webp
    label: 'Closest object 3: F062, 2026-12-08'
  - src: findings/assets/roman-commissioning-tde-search-null/cosmos1049_23349_f062_diff.webp
    label: 'Closest object 3: F062 difference (later minus earlier)'
  - src: findings/assets/roman-commissioning-tde-search-null/pfac1084_9166_f087_low.webp
    label: 'Open nuclear transient (RA 264.71734, Dec +73.07223): F087, 2026-10-14'
  - src: findings/assets/roman-commissioning-tde-search-null/pfac1084_9166_f087_high.webp
    label: 'Open nuclear transient: F087, 2026-12-06'
  - src: findings/assets/roman-commissioning-tde-search-null/pfac1084_9166_f087_diff.webp
    label: 'Open nuclear transient: F087 difference (later minus earlier)'
  - src: findings/assets/roman-commissioning-tde-search-null/pfac1084_9166_f129_diff.webp
    label: 'Open nuclear transient: F129 difference, 2026-12-01 minus 2026-10-07'
  crosshair: false
  fov_arcsec: 2.25
  survey: auto
  blink_surveys: []
  scale_label: 2.25" across, 0.055"/pixel
  figure: null
  figure_caption: null
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman WFI program 1049
- Roman WFI program 1020
- Roman WFI program 1062
- Roman WFI program 1084
summary_rows:
- label: Searched
  value: 192,789 galaxy nuclei, 4 fields
  dim: 1.75 square degrees outside bright-star masks; 47,315 compact objects measured too but not eligible
- label: Above threshold
  value: 61 galaxies
  dim: 'galaxy and date-pair combinations: 9 in two filters, 80 in one; scrambled dates: 0 and 0; same-night halves: 0 and
    0'
- label: Passing all three conditions
  value: '0'
  dim: nuclear within the positional limit, no active-nucleus sign, blue; after the checks listed in Evidence
- label: Open nuclear transient
  value: RA 264.71734, Dec +73.07223
  dim: F087 +1125 +- 69 nJy and F129 +598 nJy at the nucleus of a red galaxy; no claim under the pre-set rules
- label: 50% recovery of an injected nuclear source
  value: COSMOS 24.5; 1020 25.6; 1062 25.9; 1084 25.4 AB
  dim: magnitude of the new source in F062/F087; plateau 1.00, 1.00, 0.90, 0.92
- label: Expected number of events
  value: '0.23'
  dim: 0.18 to 0.26 over the cases tried; 0.07 at z < 0.5; luminosity function of Yao et al. 2023
- label: Differential photometry floor
  value: COSMOS F062 1.9%; 1020 F062 0.6%; 1062 F062 1.5%; 1084 F087 1.2%
  dim: scatter of the fractional change of galaxies of AB 19 to 20 between dates
viewer_data:
  export_pill: No tidal disruption event in 192,789 Roman galaxy nuclei; 0.23 expected
  plot:
    mode: line
    x_label: AB magnitude of the injected nuclear point source (blue filter of the field)
    y_label: Fraction recovered by the frozen rules
    y_ref: 0.5
    series:
    - label: COSMOS, F062
      color: '#257de0'
      style: line
      points:
      - - 20.75
        - 1.0
        - 0.0
      - - 21.25
        - 0.995
        - 0.003
      - - 21.75
        - 0.993
        - 0.004
      - - 22.25
        - 0.993
        - 0.004
      - - 22.75
        - 0.985
        - 0.006
      - - 23.25
        - 0.969
        - 0.008
      - - 23.75
        - 0.934
        - 0.012
      - - 24.25
        - 0.708
        - 0.022
      - - 24.75
        - 0.227
        - 0.021
      - - 25.25
        - 0.012
        - 0.005
      - - 25.75
        - 0.0
        - 0.0
      - - 26.25
        - 0.0
        - 0.0
    - label: 1020, F062
      color: '#f47230'
      style: line
      points:
      - - 20.75
        - 0.998
        - 0.002
      - - 21.25
        - 1.0
        - 0.0
      - - 21.75
        - 1.0
        - 0.0
      - - 22.25
        - 0.998
        - 0.002
      - - 22.75
        - 0.995
        - 0.003
      - - 23.25
        - 0.989
        - 0.005
      - - 23.75
        - 0.984
        - 0.006
      - - 24.25
        - 0.96
        - 0.009
      - - 24.75
        - 0.925
        - 0.013
      - - 25.25
        - 0.885
        - 0.015
      - - 25.75
        - 0.405
        - 0.024
      - - 26.25
        - 0.028
        - 0.008
    - label: 1062, F062
      color: '#2aa56b'
      style: line
      points:
      - - 20.75
        - 0.911
        - 0.014
      - - 21.25
        - 0.897
        - 0.016
      - - 21.75
        - 0.897
        - 0.016
      - - 22.25
        - 0.873
        - 0.017
      - - 22.75
        - 0.911
        - 0.015
      - - 23.25
        - 0.886
        - 0.016
      - - 23.75
        - 0.874
        - 0.017
      - - 24.25
        - 0.88
        - 0.016
      - - 24.75
        - 0.83
        - 0.019
      - - 25.25
        - 0.803
        - 0.02
      - - 25.75
        - 0.626
        - 0.025
      - - 26.25
        - 0.207
        - 0.02
    - label: 1084, F087
      color: '#9b5de5'
      style: line
      points:
      - - 20.75
        - 0.922
        - 0.015
      - - 21.25
        - 0.934
        - 0.013
      - - 21.75
        - 0.891
        - 0.018
      - - 22.25
        - 0.917
        - 0.016
      - - 22.75
        - 0.898
        - 0.017
      - - 23.25
        - 0.842
        - 0.02
      - - 23.75
        - 0.842
        - 0.02
      - - 24.25
        - 0.72
        - 0.027
      - - 24.75
        - 0.663
        - 0.027
      - - 25.25
        - 0.553
        - 0.027
      - - 25.75
        - 0.344
        - 0.027
      - - 26.25
        - 0.123
        - 0.019
    legend_pos: bottom-left
reproduce:
  command: sh findings/code/roman-commissioning-tde-search-null/run_all.sh
  files:
  - path: findings/code/roman-commissioning-tde-search-null/RULES_tde_2026-12-12.txt
    label: Selection and classification rules as frozen, with nine dated changes and whether each came after seeing results
  - path: findings/code/roman-commissioning-tde-search-null/RULES_tde_2026-12-12.json
    label: Thresholds
  - path: findings/code/roman-commissioning-tde-search-null/literature.txt
    label: Published values used, with the page each was read from
  - path: findings/code/roman-commissioning-tde-search-null/fields_summary.csv
    label: 'Per field: dates, counts, controls, efficiency, floors, positional accuracy, expected number'
  - path: findings/code/roman-commissioning-tde-search-null/all_objects.csv
    label: Every object above threshold in every field with its measurements, checks and verdict
  - path: findings/code/roman-commissioning-tde-search-null/expected.csv
    label: Expected number of events per field and model
  - path: findings/code/roman-commissioning-tde-search-null/expected.txt
    label: The calculation behind expected.csv, spelled out
  - path: findings/code/roman-commissioning-tde-search-null/luminosity.csv
    label: Luminosity of the change of the closest objects at the host's catalogue redshift
  - path: findings/code/roman-commissioning-tde-search-null/known_recovery.csv
    label: Known transients and transient-search candidates that are sample objects, and what this search measured for them
  - path: findings/code/roman-commissioning-tde-search-null/leads_recovery.csv
    label: Leads passed on by our general transient search, run through the rules of this search
  - path: findings/code/roman-commissioning-tde-search-null/tables_common.txt
    label: 'Minor tables concatenated, each under a line ''### name'': program metadata, host redshifts, the three pilot leads,
      Skydex index matches'
  - path: findings/code/roman-commissioning-tde-search-null/tables_cosmos1049.txt
    label: 'COSMOS (program 1049): cut flows, efficiency by magnitude, PSF check, noise model, scatter floors, calibration
      by date, positional accuracy, AGN recovery, local checks, nuclear test, light curves, notes, verdicts, known objects'
  - path: findings/code/roman-commissioning-tde-search-null/tables_c1020.txt
    label: 'program 1020 field: cut flows, efficiency by magnitude, PSF check, noise model, scatter floors, calibration by
      date, positional accuracy, AGN recovery, local checks, nuclear test, light curves, notes, verdicts, known objects'
  - path: findings/code/roman-commissioning-tde-search-null/tables_hltds1062.txt
    label: 'HLTDS demonstration field (program 1062): cut flows, efficiency by magnitude, PSF check, noise model, scatter
      floors, calibration by date, positional accuracy, AGN recovery, local checks, nuclear test, light curves, notes, verdicts,
      known objects'
  - path: findings/code/roman-commissioning-tde-search-null/tables_pfac1084.txt
    label: 'PFAC deep field (program 1084): cut flows, efficiency by magnitude, PSF check, noise model, scatter floors, calibration
      by date, positional accuracy, AGN recovery, local checks, nuclear test, light curves, notes, verdicts, known objects'
  - path: findings/code/roman-commissioning-tde-search-null/external_cosmos1049.txt
    label: 'COSMOS (program 1049): geometry of each object, alert-broker answers and catalogue answers with their coverage
      controls'
  - path: findings/code/roman-commissioning-tde-search-null/external_c1020.txt
    label: 'program 1020 field: geometry of each object, alert-broker answers and catalogue answers with their coverage controls'
  - path: findings/code/roman-commissioning-tde-search-null/external_hltds1062.txt
    label: 'HLTDS demonstration field (program 1062): geometry of each object, alert-broker answers and catalogue answers
      with their coverage controls'
  - path: findings/code/roman-commissioning-tde-search-null/external_pfac1084.txt
    label: 'PFAC deep field (program 1084): geometry of each object, alert-broker answers and catalogue answers with their
      coverage controls'
  - path: findings/code/roman-commissioning-tde-search-null/plot_series.json
    label: The plotted efficiency curves
  - path: findings/code/roman-commissioning-tde-search-null/run_all.sh
    label: Commands in order
  - path: findings/code/roman-commissioning-tde-search-null/00_programs.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/01_sample.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/01b_gaia.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/02_stamps.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/03_measure.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/04_diff.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/04b_psfcheck.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/05_select.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/05b_after_select.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/06_inject.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/06b_efficiency.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/07_cand.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/08_known.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/09_expected.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/10_lightcurve.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/11_nuclear.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/12_classify.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/13_hostresidual.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/14_luminosity.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/15_summaries.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/16_assets.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/17_local.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/18_fieldsummary.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/19_pfac_colour.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/20_make_entry.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/21_leads.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/bblib.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/extlib.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/p01_leads.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/p02_rubin_leads.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/p03_pilot_summary.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/stacklib.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/tdelib.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/x01_external.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/x02_brokers.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/x03_fieldcats.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/x04_legacy.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/x05_rubin_summary.py
    label: Code
  - path: findings/code/roman-commissioning-tde-search-null/x06_skydex.py
    label: Code
  repo: null
  data_inputs: Roman WFI L2 calibrated images (read by HTTP range request) and L4 per-exposure catalogues of programs 1049,
    1020, 1062, 1084 from the public bucket s3://stpubdata/roman/public/ (anonymous), as listed on 2026-12-11; Gaia DR3 for
    the star mask; catalogue and broker queries as logged in the external_*.txt files
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1049 ''RAPID CAR-198 Implementation''
    (Jencson, Jacob); 1020 ''CAR-168: Backgrounds'' (Barclay, Thomas); 1062 ''CAR-915: Early Demonstration of HLTDS observation
    strategy and performance'' (Hounsell, Rebekah); 1084 ''CAR-917: PFAC Deep Field'' (Barclay, Thomas), titles and investigators
    as given in the file metadata; data processed and served by the Roman Science Operations Center at STScI (MAST)'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1049, 1020, 1062, 1084
  release: First public commissioning release; bucket listing of 2026-12-11
  usage_rules: Public, non-proprietary data served from the STScI public bucket. Cutouts are derived from the public L2 images.
known_check:
  date: '2026-12-12'
  sources:
  - 'Transient Name Server, checked through the Fink mirror (not queried directly: it refuses scripted requests), every object
    above threshold, 3 arcsec, 2026-12-12; controls (TNS mirror: a 10 arcsec cone at 263.03981 +73.05540 must return AT 2026amvp;
    Rubin and ZTF: a known object must come back): ALeRCE LSST passed in all 4 runs; ALeRCE ZTF passed in all 4 runs; TNS
    (Fink mirror) passed in all 4 runs'
  - ALeRCE brokers for the Rubin and ZTF alert streams, every object above threshold, 2026-12-12; controls on known objects
    as above; the Rubin stream cannot contain the PFAC field (declination +73, never above the horizon of a site at latitude
    -30), so an empty answer there is not a test
  - SIMBAD and NED cone searches (10 arcsec) for every object above threshold, 2026-12-12
  - VizieR (CfA mirror) cone searches of Gaia DR3, Pan-STARRS1, SDSS DR16, DES DR2, Legacy Surveys DR8 photometric redshifts,
    AllWISE, CatWISE2020, Chandra CSC 2.1, 4XMM-DR13, eRASS1, 2RXS, NVSS, RACS-mid, Milliquas, and in COSMOS the COSMOS2020,
    Chandra COSMOS Legacy, VLA-COSMOS 3 GHz and zCOSMOS tables; each with a wider cone at the same position as coverage control
  - Legacy Surveys DR10 catalogue through the public sky viewer for the closest objects, 2026-12-12; frame checked on 24 neighbouring
    galaxies
  - 'Skydex index at commit 26d3d1f3 (504 findings): all positions within 30 arcsec, and a topic search for tidal disruption,
    nuclear transient and changing-look entries'
  result: 'No tidal disruption event candidate, so nothing to compare with the alert streams as a discovery. The open nuclear
    transient (RA 264.71734, Dec +73.07223) has no counterpart on the TNS mirror, in the ZTF stream, in SIMBAD or NED within
    10 arcsec, or on Skydex within 30 arcsec. Of the objects above threshold, the TNS mirror has AT 2026akgk, AT 2026amqv,
    AT 2026amra and AT 2026amvq (PFAC-SN-R2 on Skydex, by another contributor); the Rubin stream has objects at the positions
    of the COSMOS closest object (flagged bogus there) and of several active nuclei. The first closest object (RA 140.68692,
    Dec +27.09357) is object C of the Skydex finding roman-wfi-transients-hendrik by another contributor, where it is described
    as nuclear; the measurements here place it about 0.2 arcsec from the centre of its host''s light. Skydex has no tidal
    disruption entry (topic search: one changing-look quasar entry from Gaia). NOT CHECKED: the Transient Name Server itself
    (mirror only); catalogues for which the mirror returned no rows in the control cone, so that absence of a match means
    nothing: at every position queried: DESI DR1 redshifts, RACS-mid, ROSAT 2RXS, zCOSMOS bright DR3; at some positions (a
    survey that does not cover the field gives the same answer): 2MASS PSC (3 of 100), AllWISE (1 of 100), COSMOS2020 Classic
    (82 of 100), CatWISE2020 (48 of 100), Chandra COSMOS Legacy (Civano 2016) (83 of 100), Chandra COSMOS Legacy optical IDs
    (Marchesi 2016) (83 of 100), Chandra CSC 2.1 (82 of 100), DES DR2 (86 of 100), FIRST 2014 (80 of 100), GALEX GR6+7 AIS/MIS
    (89 of 100), Gaia DR3 (1 of 100), Legacy Surveys DR8 photo-z (Duncan 2022) (45 of 100), Legacy Surveys DR8 photo-z south
    (57 of 100), Milliquas v8 (31 of 100), NVSS (25 of 100), Pan-STARRS1 DR1 (73 of 100), SDSS DR16 photo (74 of 100), VLA-COSMOS
    3 GHz (Smolcic 2017) (84 of 100), VLASS QL epoch 1 (Gordon 2021) (24 of 100), XMM 4XMM-DR13 (81 of 100), ZTF DR variables
    (Chen 2020) (39 of 100), eROSITA eRASS1 main (57 of 100); X-ray data deeper than eRASS1 outside COSMOS (none exists in
    the catalogues queried); NOIRLab Data Lab TAP (connection-pool error, the sky viewer was used instead); the Legacy Surveys
    record of 11 objects (HTTP 500 from the viewer); SIMBAD for the three pilot leads (HTTP 404 on 2026-12-12).'
reported_to: not yet
---

## Evidence
This is a null result with a measured sensitivity. Nothing here is a detection of a tidal disruption event, and no object is called a candidate for one.

- **What was looked for.** A star torn apart by a galaxy's central black hole shows up as a new, blue point source exactly at the galaxy's nucleus that brightens over days to weeks and fades over months; ASASSN-19bt, which TESS caught in 2019 while it was still rising, is the model case (Holoien et al. 2019, arXiv:1904.09293). The search asks whether the nucleus of any galaxy in the Roman fields that were visited on more than one date became brighter or fainter by a point source between visits.
- **Data.** 4 fields of the first public Roman commissioning release with repeat visits in two filters (table below): 192,789 galaxies with a nuclear measurement on at least two dates outside the bright-star masks, 1.75 square degrees. The flux inside 0.3 arcsec of each catalogue position is measured on every exposure from the L2 pixels (0.2, 0.4 and 0.6 arcsec as well, and two apertures displaced by 0.6 arcsec); dates are compared pair by pair in each filter.
- **Rules fixed first.** The cuts and the three conditions for a candidate (N: at the nucleus within the positional error from injections; A: no sign of an active nucleus; B: change bluer than an 8000 K blackbody and not reddening) were written to a dated file at 2026-12-12 01:25 UTC, before any individual object outside the star masks had been looked at. The file states what had been seen by then. 10 later changes are logged in it with time and reason; all of them came after results were seen. Three change the calibration or the efficiency measurement and no threshold (noise model refit; zero-point surface with a cross-date floor; a corrupted empirical PSF used for injections in two fields). Five make the classification stricter (host must exist in a pre-event catalogue; colour test extended to alert-stream photometry bluer than the Roman filter; single-pixel events; a point-like core already present at the low state; a change shared by the neighbours). One corrects the "moving object" label, which had been given to two X-ray active nuclei. No selection threshold was changed.
- **Real against control.** Galaxy and date-pair combinations above threshold in two filters / in one filter at 7 sigma: 9 / 80 in the real comparisons (61 different galaxies), 0 / 0 when the exposures of two dates are scrambled, 0 / 0 for same-night halves. Brightening and fading are both present (47 and 42). Among compact objects the scrambled and split controls do produce objects (6 and 4, all one-filter, all compact sources of AB 16.7 to 17.6), so one-filter changes of bright compact sources are not trusted; compact objects were never eligible.
- **A calibration finding that mattered.** In the three fields observed in F062 the F062 fluxes of bright compact sources differ between dates by 7 to 9 per cent while the redder filter changes by 0.4 to 3.2 per cent (table below; the 0.3 and 0.6 arcsec apertures move together and the concentration does not change, so it is the calibration and not the image quality). In the program 1062 field the offset also varies across each detector. Before this was fitted out with a quadratic zero-point surface per detector and exposure, that field gave 540 objects above threshold, 456 brightening against 84 fading (table kept in the work directory); after it, 24.
- **Injected sources.** 6000 point sources per field, built from the field's own stars, were added to the pixels at galaxy nuclei (within 0.03 arcsec) on one date, scaled by the fitted zero points, and passed through the identical chain. The curves in the plot are the fraction recovered against the magnitude of the injected source.
- **Known objects.** Three transients that are on the Transient Name Server (seen through the Fink mirror) coincide with sample objects and all three are recovered in two filters: AT 2026akgk (COSMOS, z 26 in F062), AT 2026amqv and AT 2026amra (program 1062 field, reported by the RAPID team; z 42 and 12). AT 2026amvq in the PFAC field (PFAC-SN-R2 on Skydex) is recovered in F087 at z 29 and in three F129 pairs. Object C of the Skydex finding roman-wfi-transients-hendrik is recovered at z 85. Active nuclei: of 2,670 galaxies with an X-ray, Milliquas or WISE-colour indicator (W1-W2 >= 0.8, Stern et al. 2012), 56 (2.1%) change at 5 sigma or more in some comparison, against 943 of 190,119 (0.50%) without one.
- **What the 61 galaxies above threshold are** (`all_objects.csv`, one class each): 21 variable nuclei with an active-nucleus indicator or a long-lived point-like core; 19 transients on objects with no pre-event catalogue detection (most of them 24th-magnitude galaxies in the PFAC field, too faint for the ground-based catalogues); 6 off-centre transients (supernova candidates); 6 nuclear changes that are not blue; 3 known transients; 4 artefacts; 2 left open (below). The 39 compact objects are quasars, stars, 17 single-pixel events (in the program 1062 field the two filters share pointings, so a warm pixel repeats in both filters there), AT 2026amqv, and a moving object already published on Skydex (roman-cosmos-distant-object-ct1).
- **The closest objects, and why none is a candidate.**
  1. *c1020_6690* (RA 140.68692, Dec +27.09357; object C of roman-wfi-transients-hendrik). A point source at a compact galaxy brightened by 3975 +- 47 nJy in F062 and 2359 +- 35 nJy in F129 in 8 days, colour -0.57 +- 0.02 (bluer than the -0.50 threshold), 0.019 arcsec from the peak of the earlier image. But the earlier image already contains a point-like core (width 0.075 arcsec against 0.078 for injected point sources), so that peak is the transient itself. Legacy Surveys DR10 (ext/legacy_dr10.csv; imaging MJD 57019-58908, i.e. 2015-2020): object of type PSF with g 776 +- 201, r 1207 +- 257, i 1185 +- 183, z 2513 +- 440 nJy, centred 0.197 +- 0.070 arcsec north and 0.021 +- 0.062 arcsec west of the Roman point source. Frame check with 24 galaxies within 175 arcsec (ext/frame_check_gal_summary.csv): Legacy minus Roman = +0.019 +- 0.008 arcsec east, -0.002 +- 0.008 north, scatter 0.032 per axis; so the northward offset is 2.8 sigma of the ground-based position error. Roman first date (2026-10-24): 2670 nJy in F062 within 0.6 arcsec, about twice the archival r and i flux, so the point source was already on. Removing the point source from the first-date image leaves light centred 0.07-0.27 arcsec north of it (hostresidual_6690.csv). Object C of the Skydex finding roman-wfi-transients-hendrik (another contributor), listed as C1020_F00 (known) by the transient search. Verdict: transient already on at the first Roman date and still rising, about 0.2 arcsec south of the centre of its host's light: off-centre, supernova candidate rather than a nuclear event; already on Skydex as object C of roman-wfi-transients-hendrik.
  2. *hltds1062_9197* (RA 58.41650, Dec -49.35384). A fading of 485 +- 49 nJy in F062 and 187 +- 73 nJy in F129 in 12 days. Fading of 17% in F062 in all 4+4 exposures (three pixel sets, two detectors), 1.6% in F129; neighbours within 60 arcsec show no common change (local_check.csv). Offset from the host peak 0.084 arcsec against a limit of 0.082; 13% of the matched injected nuclear sources show a larger offset. Host: red galaxy, DES g 24.1, r 22.6, i 21.6, z 21.1; photometric redshift 0.741 +- 0.088 (Legacy Surveys DR8); CatWISE W1-W2 = 0.12 (Vega); no X-ray catalogue deeper than eRASS1 covers the position; no Rubin, ZTF or TNS-mirror object. The stacked difference image is patchy rather than a clean point source. With two dates a fading source cannot be tested for reddening: the change being blue is what a supernova past maximum also gives. Verdict: blue fading source 0.08 arcsec from the nucleus of a red galaxy, formally just outside the positional limit: tidal disruption event, AGN variability and a supernova past maximum near the nucleus all remain open; no claim.
  3. *cosmos1049_23349* (RA 150.49805, Dec +2.20435). A new source of 585 +- 59 nJy in F062 on 2026-12-08 at 0.072 arcsec from the centre of a small galaxy (limit 0.078), blue in the Roman filters (-0.89 +- 0.34). Rubin alert object 171312768036110459 at 0.04 arcsec (4 detections MJD 61381.30-61383.33, broker class 'bogus'); nightly means in ext/rubin_nightly_23349.csv: forced photometry on MJD 61381.3 g 71 +- 77 nJy, i 594 +- 51 nJy, u 131 +- 121 nJy; detections i 1201 +- 171, r 810 +- 160 (MJD 61382.3). The source is faint at observed 0.37-0.48 micron (rest-frame 0.20-0.26 micron at the photometric redshift 0.81) while a hot blackbody would be as bright there as in i. Rule B as amended in change [2] fails. Verdict: transient within the positional limit of the centre of a small galaxy, faint in the rest-frame ultraviolet: supernova candidate, not consistent with a tidal disruption event (rule B as amended fails); already an alert object in the Rubin stream (flagged bogus there), not on the TNS mirror.
  4. *pfac1084_9166* (RA 264.71734, Dec +73.07223), **the open nuclear transient**. A galaxy of AB 21.6 brightened at its nucleus by 1125 +- 69 nJy in F087 (2026-10-14 to 12-06, z 16) and by 598 nJy in F129 (2026-10-07 to 12-01). Light curve in cand_lightcurves.csv (0.3-arcsec aperture, nJy): F129 6670 +- 28, 6678 +- 28, 6835 +- 28, 7209 +- 51 on 2026-10-03, 10-07, 11-06, 12-01; F087 3892 +- 22 on 10-14 and 4893 +- 35 on 12-06. Every one of the two F129 and three F087 late exposures (five detector positions) lies above every earlier exposure. The F087 change grows with aperture as a point source does: 902, 1000, 1064, 1068 nJy within 0.2, 0.3, 0.4, 0.6 arcsec. Neighbours within 60 arcsec show no common change (local_check.csv). Offset of the difference source from the host peak 0.006, 0.010 and 0.034 arcsec in the three selected pairs, limits 0.075, 0.062 and 0.098 (nuclear_cand.csv). The low-state core (width 0.094 arcsec against 0.079 for a point source) is compact but resolved. The difference images are not clean: the dates differ in roll angle and the residuals around the bright core show it, and apertures displaced by 0.6 arcsec change by 100-200 nJy. Host: Legacy Surveys DR10 object of type REX (half-light radius 0.29 arcsec), g 590 +- 151, r 2581 +- 293, z 9073 +- 389 nJy from imaging of 2017-11 to 2018-07 (ext/legacy_dr10.csv): a red galaxy; photometric redshift 0.69 +- 0.07 (Legacy Surveys DR8). CatWISE W1-W2 = -0.55 +- 0.25 (Vega), below the 0.8 of an active nucleus. No VLASS or NVSS source. No X-ray catalogue served by the mirror covers the position (NOT CHECKED). Milliquas: no rows in the control cone (NOT CHECKED). The Rubin stream does not reach this declination; no ZTF object; not on the TNS mirror; not in the transient-search list; no Skydex entry within 30 arcsec. Approximate colour of the change -0.68 +- 0.16 (raw) or -0.52 +- 0.14 (F129 moved to the F087 end date): bluer than the 8000 K threshold (-0.39) both ways and 2.7 sigma bluer than F_nu ~ nu^(1/3) in the redder version (luminosity.csv). Whether the colour reddens with time cannot be tested (two F087 dates). A supernova near maximum is as blue in these rest-frame bands (0.51 and 0.76 micron), and an active nucleus too faint for the WISE test is not excluded. Verdict: nuclear change, blue in filters taken 5 to 7 days apart (approximate colour, change [10]); colour evolution not testable: open nuclear transient (tidal disruption event, supernova near the nucleus or AGN flare), no claim under the frozen rules. It is not a candidate under the pre-set rules because those need a colour from a single pair of dates; with the approximate colour of change [10], which was defined after this object had been seen, it would pass the three conditions as far as they can be tested, and the test for reddening cannot be made.

| Field | Dates | Galaxies | Masked | deg2 | Real (2 filters / 1) | Scrambled | Same night | Expected events |
|---|---|---|---|---|---|---|---|---|
| COSMOS (program 1049) | F062 on 2026-10-24, 2026-11-12, 2026-12-08; F158 on 2026-10-24, 2026-11-12, 2026-12-08 | 58,483 | 13% | 0.61 | 4 / 11 | 0 / 0 | 0 / 0 | 0.06 |
| program 1020 field | F062 on 2026-10-24, 2026-11-01; F129 on 2026-10-24, 2026-11-01 | 28,976 | 12% | 0.29 | 1 / 1 | 0 / 0 | 0 / 0 | 0.02 |
| HLTDS demonstration field (program 1062) | F062 on 2026-09-29, 2026-10-11; F129 on 2026-09-29, 2026-10-11 | 56,479 | 19% | 0.48 | 4 / 6 | 0 / 0 | 0 / 0 | 0.05 |
| PFAC deep field (program 1084) | F087 on 2026-10-14, 2026-12-06; F129 on 2026-10-03, 2026-10-07, 2026-11-06, 2026-12-01 | 48,851 | 23% | 0.37 | 0 / 62 | 0 / 0 | 0 / 0 | 0.10 |

## Measured
Efficiency for a point source appearing at a galaxy nucleus, from the injections (magnitudes are those of the new source in the bluer filter of the field):

| Field | 50% | 80% | Plateau | 50% by host nucleus brightness: < 22.5 / 22.5-24 / 24-25 / > 25 | 50%, two filters | Injections measured |
|---|---|---|---|---|---|---|
| COSMOS (program 1049) | 24.47 | 24.05 | 1.00 | 24.25 / 24.52 / 24.50 / 24.07 | 23.43 | 5121 |
| program 1020 field | 25.65 | 25.34 | 1.00 | 25.44 / 25.68 / 25.69 / 25.47 | 24.68 | 5191 |
| HLTDS demonstration field (program 1062) | 25.90 | 25.26 | 0.90 | 24.92 / 25.84 / 26.04 / 25.62 | 24.82 | 4686 |
| PFAC deep field (program 1084) | 25.38 | 23.92 | 0.92 | 23.21 / 24.85 / 25.56 / 25.94 | not possible | 3843 |

Calibration, scatter floor and positional accuracy (bluer filter first):

| Field | Relative flux of bright compact sources by date | Scatter of the change, galaxies AB 19-20 / 20-21 / 21-22, bluer filter (%) | Same, redder filter (%) | Cross-date floor added (%) | Position error of the difference source, 68%, S/N 12-16 / > 40 (arcsec) | Offset from the host peak, 95% of injected nuclear sources (arcsec) |
|---|---|---|---|---|---|---|
| COSMOS (program 1049) | 1.053, 0.970, 0.996; 1.013, 1.000, 0.981 | 1.9 / 4.2 / 9.8 | 0.7 / 1.2 / 2.0 | 0.00; 0.00 | 0.014 / 0.006 | 0.078 / 0.122 |
| program 1020 field | 0.968, 1.035; 1.003, 0.998 | 0.6 / 1.3 / 2.5 | 0.4 / 0.6 / 0.8 | 0.00; 0.00 | 0.011 / 0.006 | 0.120 / 0.117 |
| HLTDS demonstration field (program 1062) | 0.955, 1.042; 1.002, 0.998 | 1.5 / 1.8 / 2.7 | 0.7 / 0.7 / 0.9 | 1.47; 0.38 | 0.015 / 0.006 | 0.092 / 0.138 |
| PFAC deep field (program 1084) | 1.006, 0.968; 1.000, 1.009, 0.999, 0.988 | 1.2 / 1.2 / 1.8 | 0.7 / 0.7 / 0.9 | 1.04; 0.61 | 0.012 / 0.005 | n/a / n/a |

The position of the difference source itself is good to 0.003 to 0.029 arcsec (68%, by filter and signal-to-noise); what limits the "nuclear" test is where the host's peak is, which is why the last column is ten times larger. Rule N uses, for each object, injections matched in signal-to-noise and host brightness.

Galaxies above threshold (compact objects and all measurements are in `all_objects.csv`):

| Object | RA | Dec | Filters above threshold in one pair of dates | Direction | Verdict |
|---|---|---|---|---|---|
| cosmos1049_1928 | 150.24459 | +2.43228 | 1 | fading | nuclear variable in a galaxy with active-nucleus indicators (AGN variability) |
| cosmos1049_6732 | 150.17133 | +2.56404 | 1 | brightening | nuclear variable in a galaxy with active-nucleus indicators (AGN variability) |
| cosmos1049_8469 | 150.06214 | +2.45504 | 2 | brightening | nuclear variable in a galaxy with active-nucleus indicators (AGN variability) |
| cosmos1049_16831 | 150.33052 | +2.22569 | 1 | brightening | artefact: bright blended pair of point sources (the regime in which the controls also produce objects) |
| cosmos1049_20093 | 150.53614 | +2.27325 | 1 | fading | nuclear variable in a galaxy with active-nucleus indicators (AGN variability) |
| cosmos1049_23349 | 150.49805 | +2.20435 | 1 | brightening | transient within the positional limit of the centre of a small galaxy, faint in the rest-frame ultraviolet: supernova candidate, not consistent with a tidal disruption event (rule B as amended fails); already an alert object in the Rubin stream (flagged bogus there), not on the TNS mirror |
| cosmos1049_38024 | 150.30805 | +2.43004 | 1 | fading | nuclear variable in a galaxy with active-nucleus indicators (AGN variability) |
| cosmos1049_47729 | 149.93680 | +2.14923 | 1 | brightening | nuclear variable in a galaxy with active-nucleus indicators (AGN variability) |
| cosmos1049_61185 | 150.16204 | +2.11703 | 2 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| cosmos1049_64746 | 150.25340 | +1.99657 | 2 | fading | nuclear variable in a galaxy with active-nucleus indicators (AGN variability) |
| cosmos1049_85095 | 149.76150 | +2.31844 | 1 | fading | nuclear variable in a galaxy with active-nucleus indicators (AGN variability) |
| cosmos1049_89175 | 150.00531 | +2.29620 | 2 | brightening | known transient AT 2026akgk, 0.14 arcsec from the host peak (outside the positional limit): supernova-like, not nuclear |
| c1020_6690 | 140.68692 | +27.09357 | 2 | brightening | transient already on at the first Roman date and still rising, about 0.2 arcsec south of the centre of its host's light: off-centre, supernova candidate rather than a nuclear event; already on Skydex as object C of roman-wfi-transients-hendrik |
| c1020_19916 | 140.81388 | +26.80368 | 1 | brightening | variable long-lived point-like nucleus: low-amplitude nuclear variability of AGN type (candidate; no X-ray or radio data to confirm), not a new source |
| hltds1062_1492 | 58.71807 | -49.35865 | 2 | fading | probable single-pixel artefact away from the host peak; not a candidate |
| hltds1062_9197 | 58.41650 | -49.35384 | 1 | fading | blue fading source 0.08 arcsec from the nucleus of a red galaxy, formally just outside the positional limit: tidal disruption event, AGN variability and a supernova past maximum near the nucleus all remain open; no claim |
| hltds1062_23427 | 58.42330 | -49.56714 | 2 | brightening | nuclear brightening, red: AGN variability or a supernova near the nucleus; fails rule B, no claim |
| hltds1062_26797 | 58.87544 | -49.56975 | 1 | fading | off-nuclear change of a 24th-magnitude object, possibly a pixel artefact; not a candidate |
| hltds1062_37065 | 58.72628 | -49.79227 | 1 | brightening | off-nuclear transient (supernova candidate) |
| hltds1062_65361 | 59.22133 | -49.35348 | 1 | brightening | change shared by the neighbouring objects on the sky: local calibration error (detector edge or flat-field pattern), below threshold once it is removed |
| hltds1062_80385 | 58.45407 | -49.02986 | 2 | brightening | known transient AT 2026amra at the host peak (0.038 arcsec), not blue (F062-F129 = +0.05 +- 0.16): fails rule B; supernova candidate |
| hltds1062_81109 | 58.34211 | -49.07736 | 2 | brightening | off-nuclear transient (supernova candidate) |
| hltds1062_86927 | 58.49454 | -49.17171 | 1 | fading | transient point source without a resolved host, fading in F062 and flat in F129: supernova candidate; not a nuclear event |
| hltds1062_106265 | 59.28289 | -49.30646 | 1 | brightening | red change at the nucleus in one filter; a Rubin transient at this position three weeks later reddens with time: supernova-like, not a tidal-disruption candidate |
| pfac1084_481 | 264.17909 | +72.97153 | 1 | fading | nuclear change seen in one filter only: colour not measured, no claim |
| pfac1084_735 | 264.23230 | +73.00344 | 1 | fading | nuclear variable in a galaxy with active-nucleus indicators (AGN variability) |
| pfac1084_3234 | 264.40550 | +73.12551 | 1 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_5022 | 264.37064 | +73.27950 | 1 | fading | change in a point-like core that was already there at the low state: variable nucleus (AGN), or a transient already on at the first date; the galaxy centre cannot be taken from the low state |
| pfac1084_6207 | 264.25193 | +73.20757 | 1 | brightening | known transient AT 2026amvq (PFAC-SN-R2 on Skydex, by another contributor): new source after 2026-11-06 within the positional limit of the centre of a compact 24th-magnitude galaxy; approximate colour not blue once the dates are aligned; supernova candidate as reported; independent detection, no claim |
| pfac1084_9166 | 264.71734 | +73.07223 | 1 | brightening | nuclear change, blue in filters taken 5 to 7 days apart (approximate colour, change [10]); colour evolution not testable: open nuclear transient (tidal disruption event, supernova near the nucleus or AGN flare), no claim under the frozen rules |
| pfac1084_11683 | 264.63609 | +73.13283 | 1 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_11692 | 264.70745 | +73.13758 | 1 | brightening | nuclear change, not blue in the approximate colour (filters taken 5 to 7 days apart): supernova candidate or AGN variability, no claim |
| pfac1084_12841 | 264.78483 | +72.75256 | 1 | brightening | nuclear variable in a galaxy with active-nucleus indicators (AGN variability) |
| pfac1084_14460 | 264.79461 | +72.81896 | 1 | brightening | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_19155 | 263.69402 | +73.06183 | 1 | brightening | change in a point-like core that was already there at the low state: variable nucleus (AGN), or a transient already on at the first date; the galaxy centre cannot be taken from the low state |
| pfac1084_23884 | 263.72172 | +73.24741 | 1 | brightening | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_25790 | 263.87560 | +73.25870 | 1 | brightening | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_33789 | 262.70859 | +73.17327 | 1 | fading | off-nuclear transient (supernova candidate) |
| pfac1084_34735 | 262.91015 | +73.15174 | 1 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_35670 | 262.99703 | +73.28047 | 1 | fading | change in a point-like core that was already there at the low state: variable nucleus (AGN), or a transient already on at the first date; the galaxy centre cannot be taken from the low state |
| pfac1084_38845 | 263.87541 | +73.25881 | 1 | brightening | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_40463 | 264.26975 | +72.98146 | 1 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_40899 | 264.49284 | +73.09905 | 1 | brightening | nuclear change seen in one filter only: colour not measured, no claim |
| pfac1084_41067 | 264.51108 | +73.11069 | 1 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_42020 | 264.45258 | +72.80505 | 1 | brightening | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_44136 | 263.72028 | +73.28129 | 1 | brightening | change in a galaxy with active-nucleus indicators, measured away from the host peak: not a nuclear-transient candidate, no claim |
| pfac1084_46902 | 262.63228 | +73.28363 | 1 | brightening | nuclear change seen in one filter only: colour not measured, no claim |
| pfac1084_49717 | 263.87105 | +72.90770 | 1 | fading | change in a galaxy with active-nucleus indicators, measured away from the host peak: not a nuclear-transient candidate, no claim |
| pfac1084_64232 | 263.08555 | +72.96617 | 1 | fading | change in a point-like core that was already there at the low state: variable nucleus (AGN), or a transient already on at the first date; the galaxy centre cannot be taken from the low state |
| pfac1084_78664 | 264.84195 | +73.34324 | 1 | brightening | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_82152 | 265.26947 | +73.12865 | 1 | fading | nuclear change seen in one filter only: colour not measured, no claim |
| pfac1084_83209 | 265.49888 | +73.11390 | 1 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_84293 | 265.33406 | +73.29818 | 1 | brightening | change in a galaxy with active-nucleus indicators, measured away from the host peak: not a nuclear-transient candidate, no claim |
| pfac1084_84605 | 265.56113 | +73.29127 | 1 | brightening | off-nuclear transient (supernova candidate) |
| pfac1084_86667 | 263.80816 | +73.39788 | 1 | brightening | change in a galaxy with active-nucleus indicators, measured away from the host peak: not a nuclear-transient candidate, no claim |
| pfac1084_87925 | 263.72322 | +73.24752 | 1 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_89869 | 264.98029 | +73.17672 | 1 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_90270 | 263.72207 | +73.00192 | 1 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_90319 | 263.71017 | +73.24722 | 1 | fading | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |
| pfac1084_92716 | 265.12300 | +73.14675 | 1 | fading | off-nuclear transient (supernova candidate) |
| pfac1084_164150 | 265.29301 | +73.23812 | 1 | brightening | transient without an established host (no pre-event catalogue object within 0.5 arcsec) |

Later leads from our pixel-difference transient search (8 sources it calls nuclear brightenings on galaxies, all in the program 1062 field; `leads_recovery.csv`) were run through the same rules, not added to them: 6 are measured here on both dates and 2 are above the thresholds of this search (off-nuclear transient (supernova candidate); nuclear brightening, red); the rest change by less than 5 sigma once the scatter of non-varying galaxies is in the error. None passes.

Three leads handed over from the general transient search were examined first as a pilot and are not part of the counts: one is a red fading source 0.72 arcsec from its galaxy's centre (supernova candidate, a Rubin alert object), one is displaced 0.060 +- 0.008 arcsec from the peak of a compact red galaxy, and one is a fading, reddening transient on a 26th-magnitude dwarf where a nucleus cannot be defined (also a Rubin alert object). Numbers are in the pilot section of `tables_common.txt`.

## Inferred
- **Expected number.** N = area x sum over redshift of the comoving volume element / (1+z) x sum over luminosity of the rest-frame g-band luminosity function of Yao et al. 2023 (arXiv:2303.06523; double power law, their Eq. 16) x sum over peak dates of the detection probability. The detection probability is the injection efficiency at the magnitude of the *change* between the dates, for a blackbody of fixed temperature with a Gaussian rise and exponential decline. Baseline (20,000 K, rise 15 d, decline 30 d rest frame): 0.232 events in all fields together, of which 0.074 at z < 0.5. Other cases (12,000 and 30,000 K; the fastest and slowest light curves of their sample): 0.177 to 0.260. The calculation assumes a rate per comoving volume constant with redshift and that every host is in the galaxy sample, which makes it an upper bound. The expected number is far below one: this search could not have been expected to find an event, and its null says nothing about the rate.
- **Luminosities of the closest objects** at the catalogue redshift of the host (`luminosity.csv`; flat cosmology, H0 = 70, Omega_m = 0.3). Object 1: photometric redshift 0.81 +- 0.23 from ground-based photometry of an unresolved 23rd-magnitude object, so weak; if right, the 8-day increase alone is nu L_nu = 6.0e+43 erg/s at 0.34 micron rest (M_AB = -20.5), and the offset of 0.197 arcsec is 1.5 kpc. Object 3: photometric redshift 0.81; nu L_nu = 8.7e+42 erg/s at 0.34 micron rest (M_AB = -18.4), in the range of a Type Ia supernova near maximum. Object 2: photometric redshift 0.74 +- 0.09 (Legacy Surveys DR8); the change alone is nu L_nu = 5.9e+42 erg/s at 0.36 micron rest; the luminosity of the source itself is not known because only a change between two dates is measured. Open nuclear transient (object 4): photometric redshift 0.69 +- 0.07; the F087 change is nu L_nu = 8.1e+42 erg/s at 0.51 micron rest (M_AB = -18.8) and was still rising at the last date; the approximate colour corresponds to a blackbody of 13,000 to 29,000 K in the rest frame (68% range of the redder version of the colour), and is 2.7 sigma bluer than F_nu ~ nu^(1/3). A tidal disruption event, a supernova near maximum and a flare of a weak active nucleus all fit these numbers.

## Confidence
- That no object passes the three conditions: this is a count under written rules, with every object above threshold listed. Judgment enters in two verdicts that were set by hand from stated measurements (objects 1 and 2 above) and in the five classification rules added after seeing results; all five make it harder to pass, so they cannot have removed a candidate that the original rules would have accepted, except in one way: object 1 passed the original N, A and B and was rejected by the later "point-like core already present" rule together with the offset of its host's light. A reader who rejects that rule should treat object 1 as an open nuclear-transient candidate that is already on Skydex under another contributor's name.
- The open nuclear transient (object 4): that the nucleus brightened is measured (five late exposures on five detector positions, two filters, neighbours unchanged). That it is blue rests on filters taken 5 to 7 days apart. What it is cannot be decided with these data, and the frozen rules make no claim for it; the label it carries was written after it had been seen.
- That the controls are clean for galaxies: computed (zero scrambled and zero same-night objects among galaxies in every field).
- Efficiency: computed from injections, but with a PSF that ignores variation across the field, and only for sources within 0.03 arcsec of the catalogue position. In the program 1062 field the plateau is 0.90 rather than 1 because a tenth of the objects sit on a single pixel set with a flagged pixel.
- Expected number: an order-of-magnitude statement. The luminosity function is extrapolated from z < 0.5 to the redshifts Roman reaches, and the spectrum is a single blackbody.

## Left out
- Galaxies inside the bright-star masks (13%, 12%, 19%, 23% of the sample objects in the 4 fields).
- Compact objects: measured and listed, never eligible, because a quasar or star cannot be told from a compact host with these data.
- Changes of an extended kind (failing the point-source concentration test) and one-filter changes below 7 sigma.
- Other fields of the release with repeat visits (the programs 1009/1093 standard field, the program 1089 field, the north ecliptic pole programs, and the star-dominated or grism fields) were not searched here. No statement is made about them.
- In the PFAC field the two filters were never taken on the same pair of dates, so only one-filter detections were possible there.

## Open questions
- Object 1: a spectrum would give the redshift and the type; a later Roman or ground-based image after it fades would show where the host's centre is.
- Object 4 (open nuclear transient): later epochs in two filters on the same date would show whether it stays blue as it evolves (tidal disruption event), reddens within weeks (supernova) or flickers (active nucleus); a spectrum of the host would give the redshift and show any emission lines.
- Object 2: a third epoch would say whether the fading continues and reddens (supernova) or flickers (active nucleus); an X-ray or radio observation of the host would test for an active nucleus, which no existing catalogue can do at that position.
- The F062 calibration differences between dates are handled empirically here; an official flat-field or zero-point update would remove the largest systematic.

## Reproduce
`run_all.sh` lists the commands in order; the code reads the public bucket anonymously. Rules: `RULES_tde_2026-12-12.txt`. Per-field numbers: `fields_summary.csv`. Objects: `all_objects.csv`. The index of Skydex used for the duplicate check is commit 26d3d1f3.

## Corrections

- `2026-12-12`: hltds1062_37065 (listed as an off-nuclear supernova candidate) and pfac1084_104260 (listed as a compact object) are single-pixel detector artefacts. Counts become: off-centre transients 6 -> 5, artefacts among the 61 galaxies 4 -> 5, single-pixel events among the 39 compact objects 17 -> 18. No candidate is gained or lost; the null result stands. Details in the follow-up `correction-single-pixel-artefacts`.
