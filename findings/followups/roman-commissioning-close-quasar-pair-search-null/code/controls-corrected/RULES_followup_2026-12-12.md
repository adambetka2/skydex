# Follow-up to the close-quasar-pair search: rules written before any new measurement (2026-12-12T03:56Z)

The published entry is roman-commissioning-close-quasar-pair-search-null. Its rules (RULES_2026-12-11.md, with
amendments A1 to A8) stay in force unchanged. This file fixes what is added. Nothing below had been measured when it
was written; the pixel cutouts of the first run had been deleted, so every new measurement starts from a new harvest.

## F1. Fields not read in the first run
- F03, F05, F09, F37 and the unread part of F34 are harvested from the same job rows (jobs_rest.csv; the 13
  detector-exposures of F34 already read are not read again), measured with the same script and options as the other
  fields outside COSMOS (one third of the control objects), and selected with the SAME thresholds as the published run:
  thresholds.json of the published selection is frozen and applied (07_select.py --thresholds). Consequence: no grade
  or companion of the published sample can change. Controls of the new fields do not enter the thresholds.
- Grades with --minsep 0.274 as published. Amendment A8 is applied to the new fields by its own criterion (a field
  whose controls pass the grade-1 measurement criteria at more than 0.10 per object is left out).
- Every new grade 1 companion gets the same tests of alternatives (16_checks.py, including the star tests added in the
  first run). F37 has one filter only, so nothing there can be grade 1.
- The two F37 parents fetched as positive controls in the first run (cut_pc) are now ordinary parents of F37; the
  positive-control measurement set is dropped from the selection so that they are not counted twice.
- Order of harvest: F03, F09, F05, F34, then F37. If time runs out, what was not reached is reported.

## F2. Inactive-galaxy control
Purpose: the published entry finds more similar-colour companions around strong parents than around stars and faint
unresolved sources at 2.5 to 5 arcsec (45 against 19.1 +- 2.7, same-field controls) and says that stars are not a
control for galaxy neighbours. This measures the same companion rate around galaxies that are in no AGN catalogue.
- Fields: F19 (COSMOS) and F35, the two fields kept in the result that have a second filter and the most measured
  parents. (F33, the third, only if time allows; said plainly if not.)
- Parents matched: searched T1/T2 parents with at least two usable filter-A exposures in the published selection and
  a second filter.
- For each such parent, in the L4 catalogue of the detector-exposure of its first filter-A job row: sources with
  is_extended true, PSF-flux S/N >= 10, PSF magnitude within 0.3 mag of the parent's PSF magnitude in the same
  catalogue (the PSF flux is what sets the S/N and the flux-ratio scale of the companion measurement), between 15 and
  150 arcsec from the parent, at least 6 arcsec from every entry of the full parent table (all 47,251, including the
  WISE C75-only tier) and of the known pair/lens table, and at least 6 arcsec from a galaxy already chosen.
- In COSMOS the galaxy must also have a COSMOS2015 (Laigle et al. 2016) entry within 0.6 arcsec classed as a galaxy
  with a photometric redshift, and, when the parent has a catalogue redshift, |z_gal - z_parent| <= 0.2 (1 + z_parent).
  Outside COSMOS there is no redshift condition (no photometric redshifts were available to this search).
- The two candidates nearest in PSF magnitude are taken (ties by a hash of the position). A galaxy is used only if
  every job exposure of its parent (both filters) covers it at least 55 pixels from the detector edge; it is then cut
  and measured in exactly those exposures, with the parent's two filters, the same S/N pre-filter, the same
  measurement and the frozen thresholds. Galaxies are not used for any threshold.
- Comparison (fields with galaxies only): companions passing the grade-1 measurement criteria (confirmed in filter A,
  seen in filter B, flux ratio >= 0.10, colour difference <= 0.5 mag) in the bins 0.274-0.6, 0.6-1.2, 1.2-2.5, 2.5-5
  arcsec. Expected count for the parents = sum over cells (field, filter, S/N class 20-50, 50-150, > 150) of
  n_parents x k_galaxies / n_galaxies; cells with fewer than 10 galaxies are dropped and their parents left out of
  both counts. Primary sample: T1 parents. Also reported: T1+T2; the same split by whether the parent is flagged
  extended in the L4 catalogue; and all confirmed companions with flux ratio >= 0.10 whatever the colour.
- Reading of the result, fixed now, for the 2.5-5 arcsec bin: "attributed to galaxy neighbours" if the parents' count
  lies within 2 sigma of the galaxy expectation (Poisson error of the observed count and error of the expectation in
  quadrature) and the galaxy expectation is more than 2 sigma above the star/faint-source expectation of the same
  parents; "not attributed" if the parents exceed the galaxy expectation by more than 2 sigma; otherwise "undecided".
  The numbers are reported whichever way it falls.
- Known limits, stated in advance: a galaxy matched to a point-like quasar in PSF magnitude is not matched in
  stellar mass or environment; outside COSMOS the galaxies are not matched in redshift; the galaxies are fainter in
  total light than they are in PSF flux, so a companion of a given flux is a smaller fraction of the galaxy.

## F3. Corrections and sensitivity
- The pooled comparison of the published sample is rerun with the two positive-control-only objects (F37_01295,
  F37_00662) removed (14_grade.py --dropobj); nothing else changes.
- Injection test outside COSMOS and in F146: all filter-A exposures of the F35 parents are harvested again (parents
  only), measured and selected with the frozen thresholds; PSF-model companions are injected on 300 parents chosen by
  hash (4 injections each; 08_inject.py as in the first run, model mode) and on the same pipeline. The 50 per cent
  point (flux ratio >= 0.3, primary S/N >= 60) and the plateau from 0.6 to 5 arcsec are reported per filter with the
  definitions of 15_inject_summary.py.

## F4. F42_00075 and the 35 companions of unknown nature
- Redshift or spectrum: a catalogue redshift counts for a component if the catalogue position lies within 0.5 arcsec
  of it and nearer to it than to the other component. Sources: DESI DR1 (all spectral types; DR2 if a public table
  answers), SDSS DR17 spectra, 2dFGRS, 6dFGS, GAMA, and the SIMBAD and NED answers already cached. A companion
  redshift within 0.01 (1 + z) of the parent's is "same redshift"; that alone is a galaxy at the same redshift, not
  AGN evidence. AGN evidence needs a spectral class of quasar/AGN or the variability test below.
- Gaia DR3 at the companion position (0.25 arcsec): parallax or proper motion of 5 sigma or more makes it a star (as
  in the published grades); 3 to 5 sigma is reported and decides nothing.
- Variability, for objects whose field has at least two dates: both components are fitted with two PSFs at fixed
  offset in every exposure of every filter (10_dossier.py, up to 40 exposures). Dates are calendar days; a date
  counts in a filter if it has at least two usable exposures. Flux of a date = mean over its exposures; error = the
  larger of the formal error of the mean and the scatter of its exposures divided by sqrt(n), with the filter's
  PSF-model systematic term s (sys.json) times the flux added in quadrature for each date. A component is "variable"
  in a filter if, between its brightest and faintest date, the difference is at least 5 times its error and at least
  0.10 mag. Both components are "independently variable" only if both are variable in the same filter and their
  fractional changes between those dates differ by at least 3 sigma or have opposite sign (a zero-point shift between
  dates would move both by the same factor). Only that counts as AGN evidence for both. Control of the test: the same
  statistic for the components classed as stars in the published table that have several dates.
- If a companion acquires independent AGN evidence it is reported first and drafted as its own candidate entry.

## Amendments and notes (each dated; each says whether results had been seen)
- FA1 (2026-12-12T03:58Z; AFTER seeing its effect on the published comparison, BEFORE any new field, galaxy or injection was
  measured). While rerunning the pooled comparison for F3 it was found that the published parent-against-control
  tables (14_grade.py) count every object with one usable filter-A exposure, although a companion can pass the
  grade-1 measurement criteria only if its primary has at least two usable exposures in filter A and at least one in
  filter B. Parents have these far more often than the controls (strong parents 41.8 per cent, control stars 48.0
  per cent, faint control sources 11.7 per cent; fields left out by A8 excluded), because parents were given up to
  four exposures per filter and controls were whatever fell in the same image chunks. The published expectation from
  controls is therefore too low. Corrected comparison, used from now on for every parent-against-control number
  (24_compare.py): both sides are restricted to objects with at least two usable filter-A exposures and at least one
  usable filter-B exposure ("eligible"); for the single-filter companion rates, to at least two usable filter-A
  exposures. Seen before this was written: with the restriction the published sample gives, for strong parents
  against same-field controls, 37 against 32.6 +- 5.1 at 2.5 to 5 arcsec (published: 45 against 19.1 +- 2.7) and 52
  against 55.3 +- 6.8 over 0.274 to 5 arcsec (published: 61 against 35.8 +- 4.4). The published excess is therefore
  not supported. A further variant matched in the number of usable exposures is reported as a robustness check.
  This applies to the galaxy control of F2 as well: both sides eligible.
- Note (2026-12-12T03:58Z): the F3 rerun without F37_01295 and F37_00662 changes nothing, because those two objects were never in the
  pooled comparison: its 6,773 strong-parent entries are those measured in F158 and F146; entries in other search
  filters (22, among them the two F37 objects in F106) have no control cell. The bookkeeping note of 03:47Z in
  RULES_2026-12-11.md, which said the two objects were in the denominator, was wrong on that point.
- Note (2026-12-12T04:04Z; no result involved): F4 names SDSS DR17 spectra; the VizieR table that answers is SDSS
  DR16 (V/154/sdss16), which holds the same BOSS/eBOSS optical spectra. DR16 is what was queried.
- FA2 (2026-12-12T04:04Z; before any multi-date photometry was made): F4 says "up to 40 exposures" for the
  all-exposure fit. The dossier script spreads its exposures over filters and dates, so 40 would leave one exposure
  per date in the fields with many dates, and no date would count. The cap is raised to 120 for the variability fits.
- Note (2026-12-12T04:35Z; no result of the stages concerned existed): order of the downloads changed. The
  machine's link was saturated by all users (my 10 requests got about 12 MB/s), which makes the full programme about
  seven hours. Order now: injection-test exposures of F35, the multi-date fits of rule F4, the new fields F03, F05, F09,
  F34, the galaxy control (F19, F35), and F37 last. What is not reached is reported as not done.
- Note (same time): 05_harvest.py now reads the data-quality array one request at a time. Before, each of a worker's
  two threads could open 4 requests for about a third of a second while reading that array, so 4 or 5 workers could
  exceed 10 simultaneous requests to the bucket for moments (also in the first run). The four workers of the first
  attempt at the F35 harvest were stopped and restarted with the corrected script.
- Note (2026-12-12T04:43Z): machine limit lowered by the coordinator: workers start only while the 1-minute load is
  below 27 (was 28); nothing starts at 32 or above. gated.sh, fu/lane.sh and queue.sh changed accordingly.

## F5. Latent-image test (added 2026-12-12T04:44Z, before it was run; required by the common rule of 04:30 UTC)
- For each of the 35 companions of unknown nature: the search exposures in which it was detected (a detection within
  0.08 arcsec of the confirmed offset) and their dates. Detected on two or more dates: not a latent image of one visit;
  nothing more is done. Otherwise, for up to 6 detection exposures spread over the filters: the one or two exposures
  taken just before on the same detector (any program or filter, within 120 minutes), and in the L4 catalogue of that
  detector the sources within 6 pixels of the companion's pixel. "Latent image possible" if a source of AB 18 or
  brighter lies there; a preceding exposure that is not an image (no catalogue) is reported as not checked.
