---
id: roman-commissioning-close-quasar-pair-search-null
name: 'Roman commissioning fields: close quasar pair search'
short_description: No close quasar pair candidate among 6,663 quasars and AGN in Roman commissioning images; resolved from 0.27 arcsec
claim: A search of the first public Roman WFI commissioning images for a second compact source 0.27 to 5 arcsec from 6,663 catalogued quasars and AGN in 40 fields finds no candidate close quasar pair. 61
  companions of 60 objects pass the registered measurement rules (seen in two exposures and two filters, flux ratio at least 0.1, colours within 0.5 mag). Tested one by one against public catalogues, 18
  involve a star, 4 have a companion at a different redshift, 4 have a galaxy companion with no sign of activity, and 35 have a companion of unknown nature; in none do both components carry independent
  evidence of an active nucleus. Parents have more such companions than control objects of the same fields beyond 1.2 arcsec (45 against 19.1 +- 2.7 expected at 2.5 to 5 arcsec) and no more inside 1.2 arcsec
  (3 against 9.1 +- 3.1). Artificial companions of flux ratio 0.3 or more are recovered in half the cases at 0.27 arcsec on the parents (0.08 arcsec on stars) and in 97 per cent between 0.6 and 5 arcsec.
claim_type: null-result
status: candidate
kind: close-quasar-pair-search-null-result
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 36
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: null
  figure_caption: null
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers: []
summary_rows:
- label: Parents searched
  value: 6,663 quasars and AGN
  dim: 5,636 with strong evidence (spectrum, X-ray, Gaia or WISE R90), 1,027 weaker; 40 fields; 3,218 with a second filter
- label: Resolving limit
  value: 0.27 arcsec
  dim: 50 % recovery of injected companions with flux ratio >= 0.3 on the parents; 0.08 arcsec on stars; 97 % from 0.6 to 5 arcsec
- label: Pass the measurement rules
  value: 61 companions of 60 objects
  dim: two exposures, two filters, flux ratio >= 0.1, colours within 0.5 mag, strong parent, no Gaia motion, not a catalogued lens
- label: After the tests of alternatives
  value: 0 candidates
  dim: 18 involve a star, 4 at another redshift, 4 inactive galaxy companions, 35 companions of unknown nature
- label: Against controls, inside 1.2 arcsec
  value: 3 seen, 9.1 expected
  dim: similar-colour companions of strong parents against control objects of the same field, filter and S/N; +- 3.1
- label: Against controls, 2.5 to 5 arcsec
  value: 45 seen, 19.1 expected
  dim: an excess, +- 2.7 on the expectation; stars are not a control for galaxy neighbours
- label: Catalogue-only search
  value: 0 pairs within 5 arcsec
  dim: 746 point sources with quasar colours in 26 fields; 0.26 expected by chance
- label: Known systems
  value: CID-42 recovered at 0.49 arcsec
  dim: two cores, flux ratio 0.23, colours differ by 0.91 mag (grade 2); 3 of 6 listed systems inside 5.5 arcsec confirmed, the others seen in one exposure only
viewer_data:
  export_pill: No close quasar pair candidate among 6,663 Roman-imaged quasars
  plot:
    mode: scatter
    x_label: Separation of the injected companion (arcsec)
    y_label: Fraction recovered (confirmed in two exposures)
    x_log: true
    y_ref: 0.5
    highlight_x:
    - 0.274
    series:
    - label: On the parents, flux ratio 0.3 to 1 (primary S/N >= 60)
      color: '#257de0'
      style: line+points
      points:
      - - 0.0592
        - 0.032
        - 0.032
      - - 0.0837
        - 0.143
        - 0.054
      - - 0.1183
        - 0.158
        - 0.059
      - - 0.1673
        - 0.156
        - 0.064
      - - 0.2366
        - 0.184
        - 0.063
      - - 0.3347
        - 0.923
        - 0.043
      - - 0.4899
        - 0.98
        - 0.02
      - - 0.7348
        - 0.976
        - 0.024
      - - 1.1225
        - 0.965
        - 0.024
      - - 1.755
        - 0.978
        - 0.022
      - - 2.735
        - 1.0
        - 0.015
      - - 4.1231
        - 0.93
        - 0.039
    - label: On the parents, flux ratio 0.1 to 0.3 (primary S/N >= 60)
      color: '#f47230'
      style: line+points
      points:
      - - 0.0592
        - 0.0
        - 0.013
      - - 0.0837
        - 0.0
        - 0.012
      - - 0.1183
        - 0.083
        - 0.056
      - - 0.1673
        - 0.107
        - 0.058
      - - 0.2366
        - 0.364
        - 0.084
      - - 0.3347
        - 0.81
        - 0.061
      - - 0.4899
        - 0.913
        - 0.042
      - - 0.7348
        - 0.914
        - 0.047
      - - 1.1225
        - 0.976
        - 0.024
      - - 1.755
        - 0.976
        - 0.024
      - - 2.735
        - 1.0
        - 0.011
      - - 4.1231
        - 0.956
        - 0.031
    - label: On control stars, flux ratio 0.3 to 1 (primary S/N >= 60)
      color: '#00b894'
      style: line+points
      points:
      - - 0.0592
        - 0.037
        - 0.036
      - - 0.0837
        - 0.5
        - 0.102
      - - 0.1183
        - 0.905
        - 0.064
      - - 0.1673
        - 0.909
        - 0.05
      - - 0.2366
        - 0.593
        - 0.095
      - - 0.3347
        - 0.844
        - 0.064
      - - 0.4899
        - 0.976
        - 0.024
      - - 0.7348
        - 0.971
        - 0.029
      - - 1.1225
        - 1.0
        - 0.012
      - - 1.755
        - 0.975
        - 0.025
      - - 2.735
        - 1.0
        - 0.014
      - - 4.1231
        - 0.967
        - 0.033
reproduce:
  command: sh findings/code/roman-commissioning-close-quasar-pair-search-null/run_all.sh
  files:
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/RULES_2026-12-11.md
    label: Selection rules written before any parent was measured, with every dated amendment and whether results had been seen
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/summary.json
    label: Every number quoted in this entry
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/fields.csv
    label: Fields, filters, exposures read, parents and controls measured, companions per field
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/grade1_tests_of_alternatives.csv
    label: 'The companions passing the measurement rules: positions, photometry of both components, tests of each alternative, outcome'
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/grade1_catalogue_matches.csv
    label: Catalogue sources within 6 arcsec of those objects, with the component each can be assigned to
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/graded_companions.csv
    label: Every grade 1 and grade 2 companion (grade 2 was treated statistically only)
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/positive_controls.csv
    label: Catalogued pairs, dual-AGN candidates and lensed quasars in the footprints and how each scored
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/injection_efficiency.csv
    label: Recovery of injected companions by separation, flux ratio and primary S/N
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/plot_series.json
    label: The plotted points
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/minor_tables.txt
    label: Comparisons with controls (pooled, per field, with and without the fields left out), chance projections, thresholds, the three-band star test, reverse-search counts, SIMBAD/NED answers and other
      small tables, concatenated
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/run_all.sh
    label: Command sequence
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/make_entry.py
    label: Assembles this entry from the tables
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/qlib.py
    label: 'Shared helpers: ASDF range reads, geometry'
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/catq.py
    label: Catalogue queries (VizieR mirrors, TAP), logged
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/cover.py
    label: Footprint coverage
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/psfphot.py
    label: 'PSF fitting: one PSF, two PSFs, one resolved source, matched filter'
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/sel.py
    label: Thresholds from controls, detections, confirmation
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/01_exposures.py
    label: Exposure index
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/02_fields.py
    label: Field definition
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/03_parents.py
    label: Parent catalogues
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/04_targets.py
    label: Parent table and exposure choice
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/04b_known_jobs.py
    label: Known pair members that are not parents
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/05_harvest.py
    label: Cutouts from the L2 files by range requests
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/05b_prefetch_psf.py
    label: PSF references
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/06_measure.py
    label: Companion search on each cutout
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/06b_calib_sys.py
    label: PSF-model systematic term per filter
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/06c_extfit.py
    label: Resolved-source fit (amendment A7)
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/07_select.py
    label: Selection
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/08_inject.py
    label: Injections
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/09_known.py
    label: Literature tables of pairs and lenses
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/10_dossier.py
    label: All-exposure photometry and panels of one object
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/11_revcat.py
    label: Catalogues for the reverse search
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/12_revmerge.py
    label: Four-band merge
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/13_reverse.py
    label: Reverse search and chance rates
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/14_grade.py
    label: Grades and control statistics
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/15_inject_summary.py
    label: Injection efficiency and resolving limit
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/16_checks.py
    label: Tests of the alternatives
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/17_pair_f35.py
    label: Three-band star test of two objects in one field
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/18_controls.py
    label: Positive controls
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/19_report.py
    label: Numbers and figures
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/20_sheets.py
    label: Contact sheets for the viewing step
  - path: findings/code/roman-commissioning-close-quasar-pair-search-null/queue.sh
    label: Load-gated job starter
  repo: null
  data_inputs: 'Roman WFI L2 calibrated images and L4 per-exposure catalogues of the commissioning programs listed in the rules file, from the public STScI bucket (stpubdata: roman/public), read 2026-12-11
    and 2026-12-12; CRDS ePSF references; parent and comparison catalogues through VizieR mirrors, SIMBAD and NED TAP services (every query is listed in the pipeline log, which is not attached)'
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1009, 1012, 1013, 1015, 1016, 1020, 1023, 1028, 1033, 1034, 1042, 1049, 1060, 1093, 1096; data processed by
    the Roman Science Operations Center and served from the public STScI bucket. Parent catalogues: SDSS DR16Q, DESI DR1, Million Quasars, Gaia DR3, Quaia, WISE AGN (Assef et al. 2018), Chandra COSMOS-Legacy,
    CSC 2.1, 4XMM-DR13, eRASS1, VLA-COSMOS 3 GHz, FIRST, VLASS; COSMOS2015; SIMBAD; NED'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
data:
  survey: Roman Space Telescope WFI commissioning data, 40 high-latitude fields
  release: First public commissioning release; bucket listing of 2026-12-11
  usage_rules: Public, non-proprietary data served from the STScI public bucket. Cutouts are derived from the public L2 images.
known_check:
  date: '2026-12-12'
  sources:
  - 'Skydex index (skydex commit: 11f3cc31896fddde436e4074b15be9e982a3444f 2026-12-12T03:42:33Z; 510 findings): searched by kind and name for quasar pairs, dual AGN and binary quasars (4 entries, 0 of them
    in a field used here, none a Roman search); position match within 30 arcsec of the parent of each of the 61 companions (3 have a table row of an unrelated finding within 30 arcsec, none about the object)'
  - 'VizieR (mirrors): 32 literature tables of binary and dual quasars, quasar pairs and lensed quasars matched to the footprints (literature_tables.csv in minor_tables.txt); 65 listed members fall inside,
    47 of them in pairs wider than 5.5 arcsec'
  - SIMBAD and NED cone searches of 10 arcsec around each of the 60 parents; lens catalogue (lenscat) entries within 3 arcsec of any parent; the 23 tables of the strong-lens search made on the same release
  - 'arXiv listing API: dual quasar, quasar pair, binary quasar or dual AGN with Roman; dual AGN with COSMOS and COSMOS-Web'
  - 'NOT CHECKED: the candidate list of the JWST COSMOS-Web dual and offset AGN search (Li et al. 2024, arXiv:2405.14980), which was not found as a public table; ADS full text; the Transient Name Server
    (not relevant to a static search)'
  result: No search for close quasar pairs in Roman images was found on Skydex or in the arXiv listings. In COSMOS, pairs of nuclei around X-ray AGN have been searched with HST and JWST (Li et al. 2024)
    to greater depth than here; CID-42, the known two-core system there, is recovered as two sources (grade 2). None of the objects passing the measurement rules is a catalogued dual AGN, quasar pair or
    lens.
reported_to: not yet
---

## Evidence
This is a null result with a measured sensitivity. Nothing here is a detection, and no object is called a candidate.

- **What was looked for.** Two active nuclei at the same redshift a few tenths of an arcsecond to a few arcseconds apart: in the images, a second compact source 0.27 to 5 arcsec from a known quasar or AGN, with at least a tenth of its flux and a similar colour.
- **Rules fixed first, and what changed later.** Parent samples, the fitting method, thresholds, grades and controls were written to a dated file before any parent object was measured (`RULES_2026-12-11.md`); every later change is logged there with time and reason. Two changes were made after results had been seen, both on aggregate counts and before any image of the objects concerned had been looked at. Amendment A7 requires two point sources to fit better than one resolved source; without it resolved host galaxies were read as close pairs. Amendment A8 leaves out three fields (F01, F13, F27) in which the control objects themselves have such companions at more than one in ten: F01 0.54 per control object; F13 0.12 per control object; F27 0.27 per control object; the highest of the other fields is 0.038. F01 is centred on the nearby galaxy NGC 300, whose stars and X-ray binaries fill the parent list; F27 is a staring sequence in which detector artefacts repeat at the same sky offset; F13 lies 9 degrees from the centre of the Large Magellanic Cloud. In these the comparison cannot be made, and in the first lie many of the passing companions (59 of the 129 found around strong parents with no field left out). The tests of alternatives were also extended after outcomes had been seen (a K-excess star test, and a three-band star test for two objects of one field); each extension is dated in the rules file, and the one that would have created a candidate was replaced by the stricter registered definition.
- **Data.** 40 fields of the commissioning programs at Galactic latitude above 30 degrees (`fields.csv`); 12,179 of the 16,583 detector-exposures needed were read by range requests from the L2 files. Each parent is measured in up to four exposures of a search filter (F158 for 4,864, F146 for 1,784) and of a second filter where the field has one. Fields F03, F05, F09, F37 (3,636 parents) were not read for lack of time and are not part of this result; F34 was read in part (13 of its 1,111 detector-exposures, 0 of its 458 parents measured in the search filter).
- **Parents.** 15,887 catalogued quasars and AGN lie inside the footprints under the rules. 6,663 were measured in the fields kept, with at least two usable exposures at S/N of 20 or more: 5,636 with strong evidence (a quasar spectrum, an X-ray source with a counterpart, a Gaia or Quaia quasar candidate, or WISE R90 colours) and 1,027 weaker (WISE C75, radio or XMM only); 3,218 of them have a second filter, which the colour test needs. The strong tier still contains stars and galaxies, as the objects below show.
- **Method.** On each exposure the parent is fitted with the pipeline's PSF model: one PSF, two PSFs, and one resolved source, in the same pixels with the same weights; farther out, matched-filter peaks are fitted after the primary is subtracted. Thresholds come only from control objects in the same exposures (5,528 Gaia stars with measured motion and 7,078 faint unresolved sources). A companion counts when it is found at the same sky offset in at least two exposures.
- **Real against control.** Companions passing the measurement rules (two exposures, second filter, flux ratio at least 0.1, colour difference at most 0.5 mag, 0.27 to 5 arcsec), around strong parents, against control objects of the same field, filter and S/N class: 3 against 9.1 +- 3.1 inside 1.2 arcsec; 13 against 7.5 +- 1.6 at 1.2 to 2.5 arcsec; 45 against 19.1 +- 2.7 at 2.5 to 5 arcsec. Against controls pooled over the fields and matched in filter and S/N only: 4 against 10.8 +- 1.9, 15 against 14.6 +- 4.2 and 50 against 29.5 +- 3.7. Both comparisons give no excess inside 1.2 arcsec and an excess at 2.5 to 5 arcsec; in between they disagree. For the weaker tier the totals are 8 against 10.3 +- 2.6 (same field) and 8 against 9.9 +- 0.9 (pooled). With no field left out the pooled totals are 129 against 112.5 +- 9.1 for strong parents and 75 against 34.8 +- 3.1 for weak ones, the surplus being in F01.
- **What the excess is.** Counting every confirmed companion with flux ratio of 0.1 or more, whatever its colour, parents have more than S/N-matched controls beyond 0.6 arcsec (75 against 37 +- 6 at 0.6 to 1.2 arcsec, 276 against 114 +- 9 at 1.2 to 2.5, 806 against 344 +- 16 at 2.5 to 5) and no more below (30 against 31 +- 6 at 0.3 to 0.6). The controls are stars and faint unresolved sources: they measure chance alignments, not the neighbours that galaxies have. Parents sit in galaxies and in groups, so an excess of companions a few arcseconds away is expected without any second nucleus. No sample of inactive galaxies matched to the parents was measured, so the share of the excess that belongs to activity is not known.
- **The 61 companions, one by one** (`grade1_tests_of_alternatives.csv`). Each was fitted in every exposure of both filters and compared with every catalogue source within 6 arcsec, with SIMBAD and NED, with the COSMOS2015 photometric redshifts in COSMOS, and with the stellar locus where the field has the filters for it. Outcome: 18 involve a star (Gaia motion, a stellar spectrum or SED, or a point source on the stellar locus: 12 by the four-band K-excess test, 3 by the three-band test); 4 have the companion at a different catalogued redshift, including 1 where the X-ray or radio position falls on the fainter component, so that the catalogue position had pointed at an unrelated brighter object; 4 have a galaxy companion at the same or a possibly similar redshift with no AGN evidence of its own; 35 have a companion of unknown nature. Both components carry catalogue AGN evidence in 2 entries, the two halves of one pair described below, where the evidence for the fainter member does not hold up.
- **Those closer than 2.5 arcsec** (17 of the 61; cutouts in the assets folder, north up and east left, image and image minus the primary's PSF; flux ratios and colour differences are the registered search measurement):
  - `F19_05863` (150.11563, +1.95110; milliquas, catalogue z = 0.265): companion at 0.60 arcsec, position angle 255 deg, flux ratio 0.11 in F158, 0.13 in F062, colour difference -0.12 mag. Not a pair candidate: AGN evidence for the primary only; companion is unclassified. In the image the companion is a clump in an irregular galaxy.
  - `F35_00287` (268.82725, +65.02828; gaiaqso, catalogue z = 2.288): companion at 0.73 arcsec, position angle 97 deg, flux ratio 0.49 in F158, 0.44 in F062, colour difference +0.11 mag. Rejected: star (both components). Both are point sources. In the three filters F062, F146, F184 the parent lies +0.04 mag and the companion +0.02 mag from the locus of unresolved sources of the field, and both fade from F087 to F184 (by 0.51 and 0.35 mag); 1 of 10 spectroscopic quasars of the field lie that close to the locus (their median offset is +0.34 mag). The Gaia quasar classification of this faint source is not supported: most likely two stars.
  - `F24_00425` (206.66623, +49.11272; desi, catalogue z = 2.201): companion at 0.93 arcsec, position angle 260 deg, flux ratio 0.22 in F158, 0.21 in F062, colour difference +0.01 mag. Not a pair candidate: AGN evidence for the primary only; companion is unclassified. In the image the parent is faint and diffuse.
  - `F42_00075` (322.21388, -25.02848; gaiaqso, wise_c75, catalogue z = 2.393): companion at 1.23 arcsec, position angle 246 deg, flux ratio 0.12 in F158, 0.12 in F062, colour difference -0.03 mag. Not a pair candidate: AGN evidence for the primary only; companion is unclassified. Fitted in all seven filters of the field, the flux ratio runs from 0.10 to 0.15 without a trend (F062 0.14, F087 0.10, F106 0.12, F129 0.15, F158 0.14, F184 0.14, F213 0.10), which argues against two images of one source. The companion has a K-band excess over the stellar locus of 0.49 +- 0.05 mag: a star would not show it, a compact galaxy or an AGN would. It is fainter than the limit of the registered colour selection and is flagged extended in the catalogue, so the excess is not counted as evidence of activity. Of the open cases this is the one a spectrum would decide most directly.
  - `F35_00819` (267.61688, +64.79771; desi, milliquas, wise_c75, catalogue z = 0.753): companion at 1.32 arcsec, position angle 210 deg, flux ratio 0.18 in F146, 0.22 in F062, colour difference -0.25 mag. Not a pair candidate: AGN evidence for the primary only; companion is unclassified. In the image the companion sits on a curved arm of the host, which looks disturbed.
  - `F24_00339` (206.88052, +49.62549; dr16q, milliquas, catalogue z = 2.001): companion at 1.38 arcsec, position angle 184 deg, flux ratio 0.11 in F158, 0.12 in F062, colour difference -0.10 mag. Not a pair candidate: AGN evidence for the primary only; companion is unclassified.
  - `F14_00129` (74.93213, -56.59758; gaiaqso, wise_c75, catalogue z = 2.474): companion at 1.46 arcsec, position angle 236 deg, flux ratio 0.13 in F158, 0.16 in F062, colour difference -0.27 mag. Rejected: star (companion).
  - `F19_05843` (149.87672, +2.44431; milliquas, catalogue z = 1.964): companion at 1.48 arcsec, position angle 123 deg, flux ratio 0.33 in F158, 0.43 in F062, colour difference -0.28 mag. Rejected: companion at a different redshift.
  - `F19_05850` (149.93210, +2.22453; milliquas, catalogue z = 2.442): companion at 1.55 arcsec, position angle 256 deg, flux ratio 0.18 in F158, 0.13 in F062, colour difference +0.34 mag. Rejected: companion at a different redshift.
  - `F35_00216` (267.56411, +64.25637; gaiaqso, catalogue z = 2.398): companion at 1.61 arcsec, position angle 222 deg, flux ratio 4.23 in F146, 3.68 in F062, colour difference +0.15 mag. Rejected: star (primary). This is the pair of `F35_00217` seen from its fainter member; see that entry.
  - `F35_00217` (267.56343, +64.25604; gaiaqso, wise_c75, wise_r90, catalogue z = 0.637): companion at 1.61 arcsec, position angle 42 deg, flux ratio 0.20 in F146, 0.25 in F062, colour difference -0.26 mag. Rejected: star (companion). This is one pair entered twice: two Gaia DR3 quasar candidates 1.61 arcsec apart (G=17.80 and G=19.83), each the other's companion. The brighter one has WISE AGN colours, is classed AGN by Gaia's variability classifier and lies +0.33 mag off the stellar locus in F062, F146, F184. The fainter one lies on that locus (+0.02 mag) and has a Gaia proper motion of 2.8 sigma; Gaia gives it a quasar probability of 0.98 but lists no BP-RP colour, its spectrum-based class is "unclassified", and its redshift estimate carries a warning flag (30). Most likely a quasar and a foreground star; a quasar at another redshift is not excluded (1 of 10 spectroscopic quasars of the field lie as close to the locus).
  - `F19_00479` (150.10868, +2.15698; csc21, desi, marchesi, milliquas, xmm, catalogue z = 1.819): companion at 1.70 arcsec, position angle 252 deg, flux ratio 0.32 in F158, 0.28 in F062, colour difference +0.13 mag. Not a pair candidate: AGN evidence for the primary only; companion is a galaxy at a possibly similar redshift.
  - `F19_00049` (150.79956, +2.24069; gaiaqso, catalogue z = 0.452): companion at 1.81 arcsec, position angle 15 deg, flux ratio 0.40 in F158, 0.28 in F062, colour difference +0.40 mag. Rejected: star (both components).
  - `F35_01020` (268.65833, +65.56812; desi, milliquas, wise_c75, catalogue z = 1.804): companion at 1.84 arcsec, position angle 310 deg, flux ratio 6.33 in F158, 4.43 in F087, colour difference +0.39 mag. Not a pair candidate: AGN evidence for the primary only; companion is unclassified.
  - `F19_02343` (150.78259, +2.19303; csc21, marchesi, milliquas, vla3, vlass, xmm, catalogue z = 0.582): companion at 2.13 arcsec, position angle 111 deg, flux ratio 0.17 in F158, 0.26 in F062, colour difference -0.49 mag. Not a pair candidate: AGN evidence for the primary only; companion is a galaxy at a possibly similar redshift.
  - `F40_00202` (319.26067, -15.95354; wise_c75, wise_r90): companion at 2.26 arcsec, position angle 250 deg, flux ratio 0.73 in F158, 0.70 in F062, colour difference +0.05 mag. Not a pair candidate: AGN evidence for the primary only; companion is unclassified.
  - `F36_00239` (304.66051, -29.77079; wise_c75, wise_r90): companion at 2.43 arcsec, position angle 208 deg, flux ratio 2.62 in F158, 1.89 in F062, colour difference +0.36 mag. Not a pair candidate: AGN evidence for the primary only; companion is unclassified.
- **Fragility of the colour test.** The all-exposure two-PSF fit made afterwards for each object gives a colour difference more than 0.3 mag away from the search measurement for 13 of the 61, and with it 11 would fail the 0.5 mag criterion. The grades were not changed; the list is therefore generous, not strict.
- **Grade 2** (866 companions: single filter, weaker parent tier, or colours differing by 0.5 to 1 mag) was treated statistically only; they are listed in `graded_companions.csv` and were not examined one by one. This departs from the registered plan, which foresaw tests for each.
- **Known systems.** 65 members of catalogued pairs, dual-AGN candidates and lensed quasars fall in the footprints; 47 belong to pairs wider than 5.5 arcsec, outside the range, and 11 have no listed separation. Of the rest: CID-42 (two cores proposed as a dual AGN at z = 0.36 by Comerford et al. 2009, arXiv:0906.3517; Li et al. 2023, arXiv:2307.05852, conclude from JWST imaging that only one core hosts an AGN) is recovered at 0.49 arcsec with flux ratio 0.23 in F062; its colour difference of 0.91 mag puts it in grade 2; MGQPC high-probability pairs (Zhu+ 2026) F29_00398 (listed 3.55 arcsec) is recovered at 3.55 arcsec, grade 0 (one filter only); Gaia-WISE candidate double AGN F18_00035 (listed 0.90 arcsec) has 1 usable exposure and is seen in 1 of them at the listed separation (F158 0.86 arcsec q=2.09 (W)) but not confirmed, since two detections with a flux ratio of at least 0.1 are required; Gaia-WISE candidate double AGN F35_00184 (listed 0.99 arcsec) is recovered at 1.05 arcsec, grade 2; Gaia-WISE candidate double AGN K0072 (listed 1.68 arcsec) has 2 usable exposures and is seen in 1 of them at the listed separation (F106 1.66 arcsec q=0.04 (W)) but not confirmed, since two detections with a flux ratio of at least 0.1 are required; Gaia-WISE candidate double AGN F37_00662 (listed 1.34 arcsec) has 1 usable exposure and is seen in 1 of them at the listed separation (F106 1.24 arcsec q=0.97 (W)) but not confirmed, since two detections with a flux ratio of at least 0.1 are required; the lensed quasar COSMOS5921+0638 is not fitted by two point sources (the lens galaxy dominates in F158), but 2 companions at 0.73 and 0.72 arcsec are confirmed in F062 at the positions of its images; it is excluded as a catalogued lens. Full list in `positive_controls.csv`.
- **Sensitivity.** Artificial companions built from the PSF model were added to the real images of 834 parents in the COSMOS field in F158 (3,329 injections, all exposures of an object at the same offset) and run through the whole chain; F146, the search filter of 1,784 parents in other fields, was not tested. For flux ratios of 0.3 to 1 and primary S/N of 60 or more, half are recovered at 0.27 arcsec and 97 per cent between 0.6 and 5 arcsec; for flux ratios of 0.1 to 0.3 the half-recovery point is 0.26 arcsec. The same injections on 276 control stars reach half recovery at 0.08 arcsec: the limit on the parents is set by their resolved hosts and by amendment A7, not by the telescope. Recovered flux ratios are unbiased (median ratio 1.01) and separations scatter by 0.010 arcsec. A second test with images of real stars in place of the model (3,104 injections, single exposures) puts the half-recovery point at 0.33 arcsec against 0.26 for the model in the same single-exposure test, so the quoted limit is optimistic by about 0.07 arcsec.
- **Search without a parent catalogue.** In the 26 fields with F062, F106, F158 and F213, point-like sources with a K-band excess over the stellar locus and no Gaia motion were selected from the per-exposure catalogues: 746 of 80,210 point sources to F158 = 22 (the cut keeps 86 per cent of spectroscopic quasars by colour, 44 per cent after the point-source flag, and 0.16 per cent of proper-motion stars). Pairs of two selected sources within 5 arcsec: 0, where 0.26 are expected by chance. Selected source plus any point source: 50 against 52.4. The catalogues list both members of a pair only above about 0.5 to 0.8 arcsec. 4 selected pairs lie at 5 to 10 arcsec (0.77 expected by chance), outside the registered range; one, at 6.0 arcsec in field F20 (155.4303 +19.5737), is a confirmed quasar pair listed by Eftekharzadeh et al. (2017), so that known pair is recovered by this route.
- **Overlap with the strong-lens search of the same release.** None of the companions passing the measurement rules is in its candidate or target tables. 6 grade 2 parents lie within 0.5 arcsec of an entry in that search's tables (targets it viewed and graded as not lenses, or published lens candidates it had collected): F19_01270, F19_01563, F19_02054, F19_02104, F19_02320, F19_04925.

## Measured
- Counts of companions per separation bin for parents and controls, pooled and per field, with and without the three fields left out (`minor_tables.txt`).
- Positions, separations, position angles, flux ratios and magnitudes of both components of the 61 companions (`grade1_tests_of_alternatives.csv`); positions are from the Roman fits, with a scatter between exposures of 0.08 arcsec at most.
- Recovery fractions of injected companions (`injection_efficiency.csv`).
- PSF-model systematic term per filter, from control stars: F062 0.084, F158 0.050, F087 0.072, F106 0.042, F146 0.042, F129 0.042, F184 0.042, F213 0.042.

## Inferred
- No more than 40 companions of similar colour beyond the control expectation (95 per cent, 0.27 to 5 arcsec, strong parents, same-field controls), which is 1.2 per cent of the 3,218 measured parents that have a second filter. This is a limit on compact companions, not on second AGN: the images cannot tell an active nucleus from a compact galaxy or a star, and most of the excess lies beyond 2.5 arcsec.
- The measured fraction of double quasars among luminous quasars at redshift 1.5 to 3.5 is about 6 in 10,000 over 0.3 to 3 arcsec (Shen et al. 2023, ApJ 943, 38). Applied to those 3,218 parents that would be 2.0 pairs, and fewer for this mixed sample of mostly fainter AGN; a null result is the expected outcome and does not constrain that fraction.

## Confidence
The counts, the control comparisons and the injection recovery are computed. The outcomes for single objects rest on public catalogues and on colour tests: "different redshift" on photometric or catalogued redshifts is likely but not certain, a point source on the stellar locus is most likely a star but one spectroscopic quasar in ten of the test field lies there too, and for the companions of unknown nature a second AGN is not excluded, only unsupported. No spectrum of any companion was available. The comparison with controls depends on which controls are used, as the two versions above show.

## Left out
- Fields not read: F03, F05, F09, F37 (3,636 parents); F37_01295 was fetched there only as a member of a listed dual-AGN candidate and is not counted as searched. Fields read and left out by amendment A8: F01, F13, F27 (911 measured parents).
- Parents below S/N 20, with fewer than two usable exposures, or within 55 pixels of a detector edge; parents with one filter only can appear in grade 2 at most.
- Parents selected only by WISE C75 colours were not searched outside COSMOS (amendment A4).
- Separations below 0.27 arcsec, and flux ratios below 0.1. The resolving limit was measured in F158 in one field only.
- Pairs in which neither member is in a parent catalogue and which lie outside the 26 four-filter fields or below about 0.8 arcsec.
- The five non-stellar variable nuclei of the Roman variability search: one is already a parent, four are fainter than the S/N floor.
- Outside COSMOS only a third of the faint control sources were measured, chosen by a hash of their identifier.

## Open questions
- A control sample of inactive galaxies matched in magnitude and redshift would show how much of the companion excess beyond 1.2 arcsec belongs to AGN.
- Spectra of the companions of unknown nature, F42_00075 first, would settle them; none has AGN evidence now.
- The JWST COSMOS-Web dual and offset AGN candidates of Li et al. (2024) were not available as a table; a comparison object by object was not made.
- The reverse search could be repeated in pixels below 0.8 arcsec, where the catalogues blend pairs.

## Reproduce
`sh findings/code/roman-commissioning-close-quasar-pair-search-null/run_all.sh` from a directory with Python 3.12, numpy, scipy, pandas, pyarrow, requests, lz4, matplotlib, PyYAML and Pillow. The images are read from the public bucket by range requests (at most 10 at a time); catalogue queries go to public VizieR mirrors, SIMBAD and NED. Row-level tables (parent list, per-exposure measurements, cutouts) are not attached; the scripts rebuild them.

## Corrections

- `2026-12-12`: The companion excess at 2.5 to 5 arcsec was a counting artefact of the control expectation. Corrected: 37 against 32.6 +- 5.1 expected (was 45 against 19.1), 52 against 55.3 +- 6.8 overall (was 61 against 35.8); the upper limit is 13 companions, not 40. The conclusion (no quasar pair candidate) is unchanged. Details in the follow-up `controls-corrected`.
