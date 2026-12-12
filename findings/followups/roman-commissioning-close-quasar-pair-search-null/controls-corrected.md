---
parent: roman-commissioning-close-quasar-pair-search-null
id: controls-corrected
title: 'Correction: the companion excess at 2.5 to 5 arcsec was a counting artefact; still no quasar pair candidate'
kind: correction
author: '@pmcao, Anna Cao, Alex Cao'
date: '2026-12-12'
summary: 'The entry''s control expectation counted control objects that lack the exposures a companion needs. Counted over objects that have them, strong parents have 37 similar-colour companions at 2.5-5
  arcsec against 32.6 +- 5.1 expected (entry: 45 against 19.1). No pair candidate.'
plot:
  mode: scatter
  x_label: Separation (arcsec, bin centre)
  y_label: Similar-colour companions per separation bin
  x_log: true
  series:
  - label: Strong parents with the needed exposures (observed)
    color: '#257de0'
    style: points
    points:
    - - 0.405
      - 2
      - 1.41
    - - 0.849
      - 1
      - 1.0
    - - 1.732
      - 12
      - 3.46
    - - 3.536
      - 37
      - 6.08
  - label: Expected from controls with the needed exposures (corrected)
    color: '#f47230'
    style: line+points
    points:
    - - 0.405
      - 3.48
      - 1.44
    - - 0.849
      - 7.67
      - 3.42
    - - 1.732
      - 11.61
      - 2.65
    - - 3.536
      - 32.57
      - 5.11
  - label: Expected as in the entry, for all its strong parents (every control counted)
    color: '#00b894'
    style: line+points
    points:
    - - 0.405
      - 2.0
      - 0.75
    - - 0.849
      - 7.14
      - 3.01
    - - 1.732
      - 7.53
      - 1.62
    - - 3.536
      - 19.12
      - 2.66
evidence:
- label: What was wrong
  value: a companion can pass only if its primary has two usable exposures in the search filter and one in the second filter; 42 per cent of strong parents have them but only 24 per cent of the control
    objects (48 per cent of the stars, 12 per cent of the faint sources), and the entry divided the controls' companions by every control object
- label: Corrected, 2.5 to 5 arcsec
  value: 37 against 32.6 +- 5.1 expected from controls of the same field (2,340 eligible strong parents); the entry had 45 against 19.1 +- 2.7
- label: Corrected, 0.27 to 5 arcsec
  value: '52 against 55.3 +- 6.8 (entry: 61 against 35.8 +- 4.4); with controls pooled over fields 69 against 78.1 +- 7.2 (entry: 69 against 54.8 +- 5.9)'
- label: Corrected, inside 1.2 arcsec
  value: '3 against 11.2 +- 3.7 (same field), 4 against 15.9 +- 2.8 (pooled): fewer than the controls, whose close companions are mostly binary stars (39 of 44 are around Gaia stars with measured motion)'
- label: Corrected limit
  value: no more than 13 similar-colour companions beyond the control expectation (95 per cent), 0.6 per cent of the 2,340 eligible strong parents; the entry had 40, 1.2 per cent
- label: Companions of any colour
  value: 'an excess remains beyond 1.2 arcsec but smaller than stated: 276 against 174.9 +- 11.7 at 1.2 to 2.5 arcsec and 806 against 539.0 +- 21.0 at 2.5 to 5 (entry: 276 against 114 and 806 against 344)'
- label: Inactive-galaxy control
  value: not done
- label: Fields not read in the entry
  value: 'not done: F03, F05, F09, F37 (3,636 parents) and the rest of F34 remain unread'
- label: Sensitivity outside COSMOS
  value: not done
- label: 'The 35 companions of unknown nature: redshifts'
  value: 0 have a public redshift at the companion (DESI DR1, SDSS DR16, 2dFGRS, 6dFGS, GAMA DR3 and DR4, SIMBAD, NED); 18 primaries do; DESI DR2 is not public
- label: Gaia at the companion
  value: 5 of 35 companions have a Gaia DR3 source within 0.25 arcsec; none has a proper motion or parallax above 3 sigma (highest 2.6 sigma), so none is shown to be a star
- label: Variability over the Roman dates
  value: not done
- label: Latent-image test
  value: '13 of the 35 open companions are detected on two or more dates; for the other 22 the catalogues of the one or two preceding exposures on the same detector (165 read) show no source of AB 18 or
    brighter within 6 pixels of the companion''s pixel (brightest: AB 19.3)'
- label: F42_00075
  value: 'unchanged: no public spectrum or redshift of either component beyond the Gaia quasar-candidate redshift of the primary; no survey queried has any row within 3 arcmin; the companion is not in Gaia;
    one Roman date only, so no variability test'
reproduce:
  command: sh findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/run_all.sh
  files:
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/RULES_followup_2026-12-12.md
    label: Rules of this follow-up, written before any new measurement, with dated amendments and whether results had been seen
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/RULES_2026-12-11_with_corrected_note.md
    label: Rules file of the entry with the corrected note appended
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/followup_summary.json
    label: Every number quoted here
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/comparison_tables.txt
    label: Parents against controls in the published and the corrected form, per separation bin; eligibility; control companions by class; the galaxy control (concatenated tables)
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/open_companions.csv
    label: 'The companions of unknown nature: redshifts and Gaia at each component'
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/open_companions_tables.txt
    label: Catalogue rows, survey coverage, control queries, Gaia, and the date-by-date photometry (concatenated tables)
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/plot_series.json
    label: The plotted points
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/galaxy_control_sample.csv
    label: 'The matched galaxies: position, parent, magnitudes, redshifts'
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/run_all.sh
    label: Command sequence of the entry and of this follow-up
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/05_harvest.py
    label: Cutouts (data-quality array now read one request at a time)
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/07_select.py
    label: Selection (frozen thresholds, extra objects)
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/10_dossier.py
    label: All-exposure photometry of one object (filter option)
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/14_grade.py
    label: Grades and the published control statistics (object removal, galaxy class)
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/19_report.py
    label: Counts (follow-up harvest included)
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/21_galaxies.py
    label: Choice of the matched inactive galaxies
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/22_open_cases.py
    label: Public redshifts and Gaia at the open companions
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/24_compare.py
    label: Corrected comparison with controls; galaxy control
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/25_variability.py
    label: Date-to-date variability of both components
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/27_latent.py
    label: Latent-image test of the open companions
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/26_followup_summary.py
    label: Collects the numbers
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/gated.sh
    label: Load-gated job starter
  - path: findings/followups/roman-commissioning-close-quasar-pair-search-null/code/controls-corrected/code/make_followup.py
    label: Assembles this follow-up from the tables
  data_inputs: Roman WFI L2 calibrated images and L4 per-exposure catalogues of the commissioning programs (public STScI bucket, roman/public), read 2026-12-11 and 2026-12-12; the tables of the entry; DESI
    DR1, SDSS DR16, 2dFGRS, 6dFGS, GAMA DR3/DR4, COSMOS2015 and Gaia DR3 through VizieR mirrors; SIMBAD and NED answers kept from the entry
---

This follow-up corrects one result of the entry and reports the checks the entry listed as open. The null result stands: no object in which both components carry independent evidence of an active nucleus.

## Findings
- **The error.** The entry compares the companions of parents with those of control objects (Gaia stars with measured motion and faint unresolved sources in the same exposures). A companion passes the measurement rules only when it is confirmed in two exposures in the search filter and seen in a second filter, so only a primary with at least two usable exposures in the first and one in the second can have one. The entry's expected count divided the controls' companions by every control object with one usable exposure. Parents were cut out of every exposure that covers them; control objects were cut only from the image rows fetched for a parent, and most lack the second filter or a second exposure. The needed exposures exist for 42 per cent of strong parents (2,837 of 6,795), 32 per cent of the weaker tier, 48 per cent of the control stars and 12 per cent of the faint control sources, 24 per cent of all control objects. The controls' rate per object, and with it the expected count for the parents, was too low by about 1.7 times.
- **Corrected comparison, same sample as the entry** (strong parents, companions passing the measurement rules, both sides restricted to objects with the needed exposures; observed against expected from controls of the same field, filter and S/N class): 0.27 to 0.6 arcsec 2 against 3.5 +- 1.4; 0.6 to 1.2 arcsec 1 against 7.7 +- 3.4; 1.2 to 2.5 arcsec 12 against 11.6 +- 2.7; 2.5 to 5 arcsec 37 against 32.6 +- 5.1; all separations 52 against 55.3 +- 6.8. The entry had 2 against 2.0 +- 0.7; 1 against 7.1 +- 3.0; 13 against 7.5 +- 1.6; 45 against 19.1 +- 2.7; all 61 against 35.8 +- 4.4. With controls pooled over the fields: 50 against 41.9 +- 4.9 at 2.5 to 5 arcsec and 69 against 78.1 +- 7.2 in all (entry: 50 against 29.5 +- 3.7 and 69 against 54.8 +- 5.9). Matching the controls also in the number of usable exposures gives 50 against 41.0 +- 5.4 and 69 against 81.7 +- 7.5. For the weaker tier the corrected totals are 8 against 6.3 +- 0.9 (same field) and 8 against 10.3 +- 1.0 (pooled). With no field left out the pooled total for strong parents is 129 against 161.5 +- 10.4 (entry: 129 against 112.5 +- 9.1).
- **Reading.** There is no excess of similar-colour companions around the parents at any separation; the surplus at 2.5 to 5 arcsec that the entry reported (and its claim sentence repeats) came from the unequal exposure coverage. Inside 1.2 arcsec the parents have fewer such companions than the controls (3 against 11.2 +- 3.7 same field, 4 against 15.9 +- 2.8 pooled). That is not a loss of real pairs: 39 of the 44 control companions there are around Gaia stars with measured motion (9.7 per 1,000 eligible stars, against 2.7 per 1,000 faint control sources and 1.3 per 1,000 strong parents), so the control count at small separations is mostly binary stars. At 2.5 to 5 arcsec the two control classes differ the other way (9.2 per 1,000 stars, 26.7 per 1,000 faint sources), so the expectation depends on the mix of controls and should not be read more finely than its error.
- **Companions of any colour** (flux ratio 0.1 or more, confirmed in two exposures; needs two usable exposures in the search filter only, both sides restricted accordingly; strong and weaker tiers together, pooled controls): 0.3 to 0.6 arcsec 30 against 44.7 +- 8.7; 0.6 to 1.2 arcsec 75 against 52.4 +- 7.0; 1.2 to 2.5 arcsec 276 against 174.9 +- 11.7; 2.5 to 5 arcsec 806 against 539.0 +- 21.0. Against controls of the same field: 250 against 159.4 +- 12.1 at 1.2 to 2.5 arcsec and 732 against 558.9 +- 27.9 at 2.5 to 5. An excess beyond 1.2 arcsec remains, at 1.3 to 1.6 times the control expectation rather than the 2.3 to 2.4 times of the entry (276 against 114 and 806 against 344 there).
- **Inactive-galaxy control.** Not done: the matched galaxies were chosen (3,333 in COSMOS and F35) but not measured.
- **Fields not read in the entry.** Not done: F03, F05, F09, F37 (3,636 parents) and the unread part of F34 remain unread.
- **Sensitivity outside COSMOS and in F146.** Not done.
- **The 35 companions of unknown nature: public redshifts.** Each position was looked up in DESI DR1 (all spectral classes), SDSS DR16 spectra, 2dFGRS, 6dFGS, GAMA DR3 and DR4, and the SIMBAD and NED answers kept from the entry. A redshift counts for a component when the catalogue position is within 0.5 arcsec of it and nearer to it than to the other. Result: 0 companions have a redshift; 18 primaries do (their own catalogue redshifts). Number of the 35 positions with any row of each table within 3 arcmin, which shows where a survey could have answered at all: 2dFGRS 0; 6dFGS 2; DESI DR1 24; GAMA DR3 0; GAMA DR4 0; SDSS DR16 21. Each query form was checked on a position known to be in the table. DESI DR2 is not public: neither VizieR nor the NOIRLab table service lists it. The SDSS table that answers at VizieR is DR16, not DR17 as the rules said; it holds the same optical spectra.
- **Gaia at the companion.** 5 of the 35 companions have a Gaia DR3 source within 0.25 arcsec: F33_00250 (G = 21.0, proper motion not measured, parallax not measured); F33_00828 (G = 20.9, proper motion 0.8 sigma, parallax 1.2 sigma); F31_00262 (G = 21.0, proper motion not measured, parallax not measured); F35_00969 (G = 21.1, proper motion not measured, parallax not measured); F35_00758 (G = 20.7, proper motion 2.6 sigma, parallax -2.1 sigma). None reaches 3 sigma in motion or parallax, so Gaia shows none of them to be a star, and for those without a measured motion it says nothing. The other 30 companions are not in Gaia.
- **Variability over the Roman dates.** Not done.
- **Latent images (persistence).** A saturated star leaves a latent image at the same detector pixel in the next one or two exposures, which can imitate a faint source seen in several filters of one visit. 13 of the 35 open companions were detected in the search on two or more dates and cannot be that. For each of the other 22, the companion's detector pixel was computed in up to six of its detection exposures, and the L4 catalogue of the same detector was read for the one or two exposures taken just before (165 catalogues; 0 preceding exposures could not be checked). None has a source of AB 18 or brighter within 6 pixels of that pixel. The brightest source within 6 pixels in any of them is AB 19.3 (F02_00308), far too faint to saturate. A star so saturated that the catalogue omits it would escape this test.
- **F42_00075** (322.21388, -25.02848; companion at 1.23 arcsec). Nothing new: none of the redshift tables has any row within 3 arcmin of it (SDSS and DESI DR1 have no source of any kind there; 2dFGRS, 6dFGS and GAMA have no galaxy there), SIMBAD has nothing within 10 arcsec and NED only the WISE source of the primary. The companion is not in Gaia DR3 (the nearest Gaia source, 1.19 arcsec from it, is the primary). The field was observed on one date, so variability cannot be tested. It is not a latent image: in its 4 detection exposures it sits at two detector positions about 4,400 pixels apart, and none of the 8 preceding exposures has any catalogued source within 6 pixels of either (brightest within 40 pixels: AB 21.2). It remains a quasar candidate with a compact companion of unknown nature; a spectrum of the companion is still what would decide it.

## Statements of the entry that this replaces
- Claim sentence and evidence row "Against controls, 2.5 to 5 arcsec": "45 against 19.1 +- 2.7" becomes 37 against 32.6 +- 5.1; there is no excess.
- Evidence row "Against controls, inside 1.2 arcsec": "3 seen, 9.1 expected" becomes 3 against 11.2 +- 3.7.
- "Real against control": the same-field series 3 / 9.1, 13 / 7.5, 45 / 19.1 becomes 3 / 11.2, 12 / 11.6, 37 / 32.6; the pooled series 4 / 10.8, 15 / 14.6, 50 / 29.5 becomes 4 / 15.9, 15 / 20.2, 50 / 41.9. The weaker-tier totals 8 against 10.3 and 8 against 9.9 become 8 against 6.3 +- 0.9 and 8 against 10.3 +- 1.0.
- "What the excess is": 75 against 37, 276 against 114 and 806 against 344 become 75 against 52.4 +- 7.0, 276 against 174.9 +- 11.7 and 806 against 539.0 +- 21.0; the excess of companions of any colour beyond 1.2 arcsec is real in direction but about half as large.
- "Inferred": "no more than 40 companions beyond the control expectation, 1.2 per cent of 3,218" becomes no more than 13, which is 0.6 per cent of the 2,340 strong parents that have the needed exposures and a control cell. The remark that most of the excess lies beyond 2.5 arcsec falls away.
- The rules file attached to the entry says, in a note dated 2026-12-12 03:47 UTC, that two objects fetched only as positive controls were in the pooled comparison. They were not: rerun with both removed, every table is identical. The note is corrected in the rules file attached here.
- Not changed: the parent counts, the 61 companions and their outcomes, the grades, the thresholds, the injection results in COSMOS, the positive controls, the search without a parent catalogue.

## Limits and what was not checked
- Amendment A8 of the entry (three fields left out because their controls have such companions at more than 0.10 per object) was decided with the uncorrected per-object rates and is not re-decided here. Looked at after the fact, per eligible control object the fields above 0.10 are F01 (1.06), F27 (0.67), F13 (0.14); the highest of the others is F02 at 0.086 (3 companions on 35 eligible controls).
- Stars and faint unresolved sources are still not a control for the neighbours galaxies have, and the two classes differ from each other by up to three times in companion rate. The corrected comparison removes a bias; it does not make the controls a fair model of the parents.
- No spectrum of any companion exists in the surveys queried.
- The steps were run one by one under a shared machine's load limit; the sequence in `run_all.sh` records the order but was not re-executed end to end.
