---
id: roman-faint-pm-runaway-search-limits
name: 'Runaway-speed transverse velocities in Roman faint proper-motion samples: search and limits'
batch_count: 55
short_description: '55 photometric candidates above 250 km/s, 0 Gaia-confirmed; velocity tail quantified in COSMOS, EDFS, Kepler tile'
claim: '55 rows pass the frozen photometric-distance cuts for a transverse velocity of at least 250 km/s (54 Kepler-tile halo-subdwarf candidates plus one already-published COSMOS object), but ZERO have independent distance confirmation: Gaia DR3 was queried for the 60 vetted objects at 200 km/s or above and returned no parallax for any of them. No runaway population is established. The velocity tail is consistent with ordinary halo subdwarfs plus photometric-distance/class systematics. The 55 are candidates requiring independent distance or spectroscopic confirmation, not confirmed runaways.'
claim_type: null-result
status: candidate
kind: runaway-proper-motion-search
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
credit:
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument commissioning programs 1049 (COSMOS), 1062 (Euclid Deep Field South) and 1087 (Kepler tile), public products via STScI MAST; proper motions from the pm search products (COSMOS PR 532/533, EDFS PR 564, Kepler-tile second pass); Gaia DR3 and SIMBAD read-only checks'
reproduce:
  command: "sh findings/code/roman-faint-pm-runaway-search-limits/run_all.sh (plus run_rest.sh, run_bow2.sh, run_simbad.sh, run_rev.sh for the bow-shock, SIMBAD and recount steps)"
  files:
    - path: findings/code/roman-faint-pm-runaway-search-limits/run_all.sh
      label: "Gated pipeline: consolidate (01), novelty (02), Gaia+traceback (03), bow targets (08) and bow-shock (04 v2), SIMBAD (07), summary (05), figure (06)"
    - path: findings/assets/roman-faint-pm-runaway-search-limits/tables_bundle.txt
      label: "All result tables: velocity statistics, candidate list, Gaia checks, tracebacks, bow-shock sectors, SIMBAD checks, Skydex matches, novelty greps"
  data_inputs: "pm-search products in the project work/pm tables (COSMOS final + full catalogue, EDFS candidates, Kepler-tile second-pass lists); frozen rules file RULES.md with Amendments A1-A6 (cuts fixed before ranking; A6 bracket range applied at revision); Gaia DR3 TAP and SIMBAD Harvard TAP read-only queries; Roman L2/L3 images from the public bucket (deleted after use)."
discovered_date: '2026-12-12'
viewer: figure
images:
  cutouts: []
  figure: findings/assets/roman-faint-pm-runaway-search-limits/vtan_distribution.webp
  figure_caption: 'Class-appropriate transverse-velocity distributions per sample, uniform 25 km/s bins (0-1100 km/s). Dashed lines at 200, 250 and 400 km/s.'
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman programs 1049, 1062, 1087 (proper-motion inputs)
- Skydex PR 532 (J100000.94+023101.1, already published), PR 533, PR 564 (faint proper-motion claims; no runaway analysis)
summary_rows:
- label: headline result
  value: '55 pass photometric cuts; 0 Gaia-confirmed'
  dim: 'No runaway population established; tail consistent with halo subdwarfs and distance/class systematics.'
- label: samples
  value: 'COSMOS + EDFS + Kepler-tile second pass (91.7% of tile)'
  dim: 'Kepler 772-list is the completed second pass of the paused pm search; full-tile batch unpublished. This entry claims only the velocity-tail analysis, not the movers.'
- label: runaway threshold
  value: '250 km/s transverse (400 km/s sub-tier)'
  dim: 'Class-appropriate distances only; halo-subdwarf bracket v_low=0.50*v_ms (A6).'
---

# 55 rows pass the frozen photometric-distance cuts for a transverse velocity of at least 250 km/s (54 Kepler-tile halo-subdwarf candidates plus one already-published COSMOS object), but ZERO have independent distance confirmation: Gaia DR3 was queried for the 60 vetted objects at 200 km/s or above and returned no parallax for any of them. No runaway population is established. The velocity tail is consistent with ordinary halo subdwarfs plus photometric-distance/class systematics. The 55 are candidates requiring independent distance or spectroscopic confirmation, not confirmed runaways.

## Evidence

Consolidated proper motions from three Roman fields (13,017 rows): COSMOS vetted
final list (76) and full matched catalogue (3,812), Euclid Deep Field South (15
rows, 10 pre-registered candidates), and the Kepler tile second pass (772-list;
234 of 314 cones, 91.7% of the tile area). The Kepler 772-list is the completed
second pass of the paused pm search whose full-tile batch is unpublished; this
entry claims only the velocity-tail/population analysis of those movers, not the
movers themselves as new. Transverse velocities use class-appropriate distances
only: rows whose pm distance assumes the wrong stellar class (COSMOS WD/FAST rows
with solar-sequence distances; Kepler white-dwarf and ultracool rows whose class
was itself derived from the MS-assumption velocity) are reported as upper bounds
or distance-needed limits, never as velocities. The COSMOS full catalogue and the
8,342-row Kepler confirmed list without distances are bulk/limits samples only.

## Measured

- Velocity recomputation matches pm tables to at most 1.4 km/s.
- Class-appropriate distributions (uniform 25 km/s bins in the figure):
  COSMOS final (n=71) median 64, p99 140, max 281 km/s; EDFS (n=12) median 192,
  max 870; Kepler772 class-ok (n=442) median 168, p99 768, max 1,032 km/s.
- 55 vetted rows pass the frozen cuts at v_low>=250 km/s: 54 Kepler halo-subdwarf
  candidates and 1 COSMOS object (J100000.94+023101.1, v=281 km/s; already
  published in PR 532, flagged, not claimed new). The three EDFS rows above
  250 km/s under their nearer class assumption (870/649/414 km/s) collapse to
  14-22 km/s under the white-dwarf alternative and are class-ambiguous.
- Gaia DR3 (read-only TAP): the 60 vetted class-ok objects at 200 km/s or above
  were queried at their 2016.0 propagated positions. Result: no parallax for any
  of them (most have no Gaia source; matched ones are two-parameter sources
  without parallax at G about 21). Zero independent distance confirmations.
- SIMBAD (Harvard TAP, control cone KIC 8462852 returned its known star): no
  match for the top 20 primary candidates. Skydex index (10 arcsec): only the
  PR 532 object matches.
- Bow-shock sector test (forward sector on the motion direction vs backward and
  perpendicular sectors, 1.5-6 arcsec annulus, same-image offset controls):
  8 targets measured (7 Kepler L2cal exposures, 1 EDFS L3 coadd); fwd-back from
  -1.8 to +2.5 sigma, controls showing comparable excursions. No target passes
  the frozen 3-sigma criteria. Latent-image (persistence) test: not performed;
  all bow-shock rows are labelled latent=NOT_CHECKED (single-visit imaging).
- Straight-line tracebacks (no Galactic potential, no radial velocities -
  approximate): 100-Myr offsets at most 3.8 degrees; no track approaches the
  Galactic centre or a named birth cluster.

## Inferred

The >=250 km/s tail in the vetted Kepler list is the expected halo-subdwarf tail
once photometric distances (1.6-5.4 kpc) and the subdwarf bracket are applied:
a halo subdwarf 1-1.5 mag brighter than a solar-metallicity star at fixed colour
is 0.63-0.50 times closer, so v_low=0.50*v_ms is the conservative end of the
bracket range (v_high=0.63*v_ms). Only rows with v_low>=250 are counted (55;
7 further rows at v_ms 468-498 km/s drop out at the 0.50 end). With zero Gaia
parallax confirmations, no runaway or hypervelocity population is established;
the data are consistent with halo subdwarfs plus distance/class systematics.

## Confidence

- High that no confirmed runaway is present in these samples: the only
  class-appropriate COSMOS velocity above 250 km/s is the already-published
  PR 532 object (281 km/s, WD-sequence distance, no parallax).
- Moderate on the 55 as photometric candidates: their velocities scale linearly
  with photometric distances that carry class and metallicity systematics of
  tens of percent; the bracket range is stated per candidate in the tables.
- Bow-shock non-detections are single-visit measurements with the latent test
  not performed; they exclude bright forward arcs at the measured surface-
  brightness level only.

## Left out

- Kepler full-tile final run: no finished candidate list exists (stopped at
  20 of 24 match parts at pause, later steps not completed); not rerun here.
  The Kepler selection is also blind to white dwarfs hotter than about
  10,000 K (magnitude window), inherited from the pm search.
- COSMOS full-catalogue and Kepler 8,342-row tails: bulk distributions and
  distance-needed limits only (their photometric tails are dominated by
  class/distance errors; SIMBAD identifies top rows as galaxies).
- Radial velocities, Galactic-potential traceback, and the latent-image test:
  not done. Kepler pm "confirmed" status means the mover passed pm's
  third-epoch and band tests; the transverse velocity is photometric-distance
  only and is not independently confirmed for any Kepler row.

## Open questions

- Do any of the 54 Kepler halo-subdwarf candidates have spectroscopic
  metallicities/gravities confirming the subdwarf class and distance?
- Can Gaia DR4 (or targeted parallax) confirm distances for the brightest of
  the 55? Until then they remain candidates requiring independent confirmation.
- Would deeper imaging detect bow shocks below the single-visit limits reported
  here, for the candidates that survive distance confirmation?

## Reproduce

`run_all.sh` (gated: load <26, max 2 workers, nice/ionice, single-threaded)
runs 01 consolidate, 02 novelty greps + Skydex index match, 03 Gaia checks and
tracebacks, 08 bow targets, 04_bowshock2, 07 SIMBAD, 05 summary (A6 recount),
06 figure (uniform 25 km/s bins). Frozen cuts and Amendments A1-A6 are in the
rules file described in the reproduce block. Full per-object tables are in
tables_bundle.txt.

## Candidates at or above 250 km/s (v_low, photometric distances only)

- Kepler772 Roman J191426.58+480623.1 mu=40.4 mas/yr d=5391 pc v_ms=1032 km/s v_low(0.50)=516 v_high(0.63)=650 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192750.64+464134.9 mu=54.2 mas/yr d=3114 pc v_ms=800 km/s v_low(0.50)=400 v_high(0.63)=504 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J190905.04+491008.0 mu=41.3 mas/yr d=4027 pc v_ms=789 km/s v_low(0.50)=394 v_high(0.63)=497 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191645.35+415609.5 mu=50.1 mas/yr d=3309 pc v_ms=786 km/s v_low(0.50)=393 v_high(0.63)=495 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192745.48+413004.8 mu=46.0 mas/yr d=3525 pc v_ms=768 km/s v_low(0.50)=384 v_high(0.63)=484 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J190420.03+381035.5 mu=43.5 mas/yr d=3680 pc v_ms=759 km/s v_low(0.50)=379 v_high(0.63)=478 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191851.46+474225.0 mu=69.2 mas/yr d=2287 pc v_ms=750 km/s v_low(0.50)=375 v_high(0.63)=472 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J193348.91+415852.1 mu=53.1 mas/yr d=2955 pc v_ms=743 km/s v_low(0.50)=372 v_high(0.63)=468 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J194712.12+415152.6 mu=50.4 mas/yr d=3024 pc v_ms=722 km/s v_low(0.50)=361 v_high(0.63)=455 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J193947.83+453442.7 mu=41.2 mas/yr d=3657 pc v_ms=715 km/s v_low(0.50)=357 v_high(0.63)=450 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191241.37+482418.8 mu=45.0 mas/yr d=3319 pc v_ms=707 km/s v_low(0.50)=354 v_high(0.63)=446 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192943.24+421627.1 mu=44.6 mas/yr d=3336 pc v_ms=706 km/s v_low(0.50)=353 v_high(0.63)=445 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J185223.56+463339.8 mu=41.3 mas/yr d=3536 pc v_ms=692 km/s v_low(0.50)=346 v_high(0.63)=436 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191837.80+514714.3 mu=40.7 mas/yr d=3587 pc v_ms=692 km/s v_low(0.50)=346 v_high(0.63)=436 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J184725.17+483551.9 mu=41.6 mas/yr d=3501 pc v_ms=690 km/s v_low(0.50)=345 v_high(0.63)=435 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J194439.27+432621.0 mu=45.4 mas/yr d=3193 pc v_ms=687 km/s v_low(0.50)=343 v_high(0.63)=433 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J194924.63+491518.4 mu=50.6 mas/yr d=2835 pc v_ms=680 km/s v_low(0.50)=340 v_high(0.63)=429 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J185641.13+485507.8 mu=48.2 mas/yr d=2934 pc v_ms=670 km/s v_low(0.50)=335 v_high(0.63)=422 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J195036.08+395347.1 mu=63.4 mas/yr d=2225 pc v_ms=669 km/s v_low(0.50)=334 v_high(0.63)=421 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J185023.12+462249.6 mu=42.2 mas/yr d=3326 pc v_ms=665 km/s v_low(0.50)=333 v_high(0.63)=419 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191757.20+463531.4 mu=47.1 mas/yr d=2955 pc v_ms=659 km/s v_low(0.50)=330 v_high(0.63)=415 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192950.25+422730.6 mu=57.8 mas/yr d=2393 pc v_ms=656 km/s v_low(0.50)=328 v_high(0.63)=413 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J184334.42+425229.3 mu=40.2 mas/yr d=3423 pc v_ms=653 km/s v_low(0.50)=327 v_high(0.63)=412 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191536.91+503351.6 mu=60.4 mas/yr d=2257 pc v_ms=646 km/s v_low(0.50)=323 v_high(0.63)=407 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J190950.18+490907.2 mu=50.0 mas/yr d=2722 pc v_ms=645 km/s v_low(0.50)=322 v_high(0.63)=406 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J190741.83+375216.9 mu=45.7 mas/yr d=2926 pc v_ms=634 km/s v_low(0.50)=317 v_high(0.63)=399 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J193737.94+412909.0 mu=45.4 mas/yr d=2913 pc v_ms=627 km/s v_low(0.50)=314 v_high(0.63)=395 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191608.25+493531.5 mu=40.3 mas/yr d=3284 pc v_ms=627 km/s v_low(0.50)=313 v_high(0.63)=395 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J195430.39+480253.1 mu=52.8 mas/yr d=2463 pc v_ms=616 km/s v_low(0.50)=308 v_high(0.63)=388 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191951.40+412042.3 mu=52.0 mas/yr d=2478 pc v_ms=611 km/s v_low(0.50)=306 v_high(0.63)=385 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J193719.19+432246.0 mu=135.1 mas/yr d=954 pc v_ms=611 km/s v_low(0.50)=305 v_high(0.63)=385 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J185133.22+431355.6 mu=41.8 mas/yr d=3078 pc v_ms=610 km/s v_low(0.50)=305 v_high(0.63)=384 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192857.35+504456.6 mu=48.6 mas/yr d=2630 pc v_ms=606 km/s v_low(0.50)=303 v_high(0.63)=382 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J195142.57+470529.5 mu=55.9 mas/yr d=2248 pc v_ms=595 km/s v_low(0.50)=298 v_high(0.63)=375 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192201.22+424630.1 mu=45.2 mas/yr d=2754 pc v_ms=591 km/s v_low(0.50)=295 v_high(0.63)=372 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J185409.46+464311.4 mu=40.2 mas/yr d=3055 pc v_ms=583 km/s v_low(0.50)=291 v_high(0.63)=367 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J195105.65+482855.8 mu=55.6 mas/yr d=2211 pc v_ms=582 km/s v_low(0.50)=291 v_high(0.63)=367 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192626.59+505416.9 mu=43.9 mas/yr d=2787 pc v_ms=580 km/s v_low(0.50)=290 v_high(0.63)=365 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J194116.30+484235.1 mu=47.1 mas/yr d=2576 pc v_ms=575 km/s v_low(0.50)=288 v_high(0.63)=362 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J190844.45+501249.0 mu=43.6 mas/yr d=2780 pc v_ms=575 km/s v_low(0.50)=287 v_high(0.63)=362 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J193211.92+400824.1 mu=61.8 mas/yr d=1891 pc v_ms=554 km/s v_low(0.50)=277 v_high(0.63)=349 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J190911.88+465631.3 mu=40.5 mas/yr d=2837 pc v_ms=545 km/s v_low(0.50)=272 v_high(0.63)=343 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192517.91+504110.8 mu=45.1 mas/yr d=2529 pc v_ms=540 km/s v_low(0.50)=270 v_high(0.63)=341 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J194844.21+435723.2 mu=55.3 mas/yr d=2041 pc v_ms=535 km/s v_low(0.50)=268 v_high(0.63)=337 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J194206.25+485511.6 mu=41.5 mas/yr d=2695 pc v_ms=530 km/s v_low(0.50)=265 v_high(0.63)=334 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191522.73+405301.6 mu=42.8 mas/yr d=2606 pc v_ms=529 km/s v_low(0.50)=265 v_high(0.63)=333 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J190441.99+481636.5 mu=44.6 mas/yr d=2468 pc v_ms=522 km/s v_low(0.50)=261 v_high(0.63)=329 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192548.99+405620.8 mu=59.0 mas/yr d=1861 pc v_ms=521 km/s v_low(0.50)=260 v_high(0.63)=328 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192641.75+385427.8 mu=48.5 mas/yr d=2254 pc v_ms=518 km/s v_low(0.50)=259 v_high(0.63)=327 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J193841.33+493540.8 mu=41.1 mas/yr d=2647 pc v_ms=516 km/s v_low(0.50)=258 v_high(0.63)=325 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191710.95+393623.3 mu=45.2 mas/yr d=2392 pc v_ms=513 km/s v_low(0.50)=256 v_high(0.63)=323 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J195930.15+471637.5 mu=47.1 mas/yr d=2293 pc v_ms=512 km/s v_low(0.50)=256 v_high(0.63)=323 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J191827.62+411631.9 mu=41.0 mas/yr d=2612 pc v_ms=508 km/s v_low(0.50)=254 v_high(0.63)=320 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- Kepler772 Roman J192248.30+402541.8 mu=61.7 mas/yr d=1728 pc v_ms=506 km/s v_low(0.50)=253 v_high(0.63)=319 class=halo subdwarf candidate pm second-pass confirmed mover; transverse velocity NOT independently confirmed (photometric distance only)
- COSMOS_final J100000.94+023101.1 [already published: PR 532] mu=106.6 mas/yr d=557 pc v_ms=281 km/s class=WD candidate

## Bow-shock checks (all fail the frozen criteria; latent test not performed)

- Roman J191426.58+480623.1: L2cal r0108702031001001020_0001 det7 xy=(1702,2403) latent=NOT_CHECKED fwd=0.0156 back=-0.0135 fwd-back_sigma=2.46 controls=0.02375;-0.04273;0.00065;0.33364;-0.33664;-0.00511;0.01275;0.0601
- Roman J035338.86-492854.2: L3coadd roman/public/1062/L3/r01062_p_v01001001002002_057m50x40y51_f106_coadd.asdf orient=0 latent=NOT_CHECKED fwd=0.0001 back=0.0002 fwd-back_sigma=-0.06 controls=-0.01796;0.00555;0.00062;0.00058;0.00683;-0.0008;-0.00076;-0.00074
- Roman J192750.64+464134.9: L2cal r0108701016001001021_0002 det11 xy=(878,1774) latent=NOT_CHECKED fwd=-0.0313 back=-0.046 fwd-back_sigma=0.36 controls=-0.00959;0.02795;-0.01826;0.01759;0.04545;-0.06104;-0.02303;-0.40174
- Roman J190905.04+491008.0: L2cal r0108702030001001003_0002 det13 xy=(461,666) latent=NOT_CHECKED fwd=-0.0089 back=-0.0283 fwd-back_sigma=1.46 controls=-0.00627;-0.01362;0.34306;0.0032;-0.03139;-0.0422
- Roman J191645.35+415609.5: L2cal r0108702026001001020_0002 det10 xy=(1887,977) latent=NOT_CHECKED fwd=-0.0357 back=-0.0365 fwd-back_sigma=0.05 controls=0.05592;0.21976;0.01909;-0.08365;0.81994;-0.08783;0.03069;-0.05279
- Roman J192745.48+413004.8: L2cal r0108702033001001015_0002 det10 xy=(1981,2188) latent=NOT_CHECKED fwd=0.0431 back=-0.0495 fwd-back_sigma=1.47 controls=-0.04732;0.09477;-0.01632;0.03072;-0.24106;0.00702;-0.07833;-0.03433
- Roman J190420.03+381035.5: L2cal r0108702024001001014_0001 det6 xy=(1687,2734) latent=NOT_CHECKED fwd=0.0731 back=-0.0791 fwd-back_sigma=2.27 controls=-0.12808;0.05369;0.00267;0.06299;0.02623;-0.01304;0.05885;-0.05322
- Roman J191851.46+474225.0: L2cal r0108702031001001006_0001 det8 xy=(2091,2837) latent=NOT_CHECKED fwd=-0.0747 back=0.0421 fwd-back_sigma=-1.78 controls=0.00464;0.17628;-0.03475;-0.04703;-0.02226;-0.02257;0.00616;-0.01968

## Per-sample velocity statistics

```
total consolidated rows 13017
COSMOS_final: n=76 with_dist=76 mu_med=15.9 mu_max=119.6 | vtan med=66.3 p90=133.0 p99=371.1 max=438.3 | >=100:15 >=200:3 >=250:3 >=400:1
  A1 class-appropriate only: n_dist=71 med=63.7 p99=139.9 max=281.1 >=200:1 >=250:1 >=400:0
COSMOS_pmstars: n=3812 with_dist=3807 mu_med=7.4 mu_max=46.8 | vtan med=203.1 p90=900.3 p99=4638.5 max=14339.1 | >=100:2775 >=200:1925 >=250:1661 >=400:1082
  A1 class-appropriate only: n_dist=2957 med=141.5 p99=478.5 max=496.4 >=200:1075 >=250:811 >=400:232
EDFS: n=15 with_dist=12 mu_med=57.0 mu_max=243.7 | vtan med=192.2 p90=649.3 p99=869.8 max=869.8 | >=100:8 >=200:5 >=250:3 >=400:3
  A1 class-appropriate only: n_dist=12 med=192.2 p99=869.8 max=869.8 >=200:5 >=250:3 >=400:3
Kepler772: n=772 with_dist=770 mu_med=46.8 mu_max=278.3 | vtan med=197.2 p90=1018.3 p99=3045.8 max=8884.6 | >=100:579 >=200:382 >=250:335 >=400:257
  A1 class-appropriate only: n_dist=442 med=168.0 p99=768.4 max=1031.8 >=200:193 >=250:149 >=400:82
Kepler8342_nodist: n=8342 with_dist=0 mu_med=25.2 mu_max=278.3 | vtan med=nan p90=nan p99=nan max=nan | >=100:0 >=200:0 >=250:0 >=400:0
  A1 class-appropriate only: n_dist=0 med=nan p99=nan max=nan >=200:0 >=250:0 >=400:0
vtan recompute vs pm table: max_abs_diff=1.42 km/s (n=4665)
```
