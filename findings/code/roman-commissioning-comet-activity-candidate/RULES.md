# muse_comets rules — frozen 2026-12-12 (before any comet measurement)

Search: activity (coma/extendedness) of known comets inside Roman commissioning
footprints, 2026-09-15..2026-12-08. Distinct from movers/satellite searches.
Machines rules per AGENTS_COMMON.md newest sections: cap 3 computing workers
this wave, start a worker only while 1-min load <27, nothing at >=32,
`nice -n 19 ionice -c3`, thread vars=1 set before numpy/scipy import,
no process >~20 GB, retained disk <~30 GB (delete L2 after use).

## R1 Comet population and ephemeris source (frozen)
- Population: every row of the Minor Planet Center comet-elements file
  `MPCORB/CometEls.txt` downloaded 2026-12-12 (file header epoch 20261211),
  all designations (C/, P/, D/, A/ rows present in the file are kept and
  counted; no perihelion/distance pre-filter). The downloaded file, its
  checksum and line count are archived in work/muse_comets/.
- Screening propagation: two-body Kepler propagation of the MPC elements
  (T, q, e, omega, Omega, i) to each exposure mid-time. Metadata times are
  whole-minute exposure starts (README caveat); the visit-index
  `mjd_mid` (mid-exposure) is used, and a 60 s timing allowance is included
  in the screen margin (R2).
- Independent check for every screened/exact candidate: JPL Horizons
  (read-only API, generic User-Agent, sequential) heliocentric/barycentric
  state vectors (VECTORS, centre 500@0 Sun barycentre for Sun, and element/
  vector ephemeris for the comet) at an epoch within 30 d of the exposure,
  propagated with the same Kepler code to light-time-corrected emission,
  OR direct Horizons ephemeris where observer specification permits.
  Disagreement > screen margin demotes the candidate to "ephemeris-
  uncertain" and both positions are reported; no activity claim rests on
  MPC-only propagation alone.
- Observer: ROMAN's own position only for all reported predictions.
  Roman barycentric state comes from the exposure's own `_wcs.asdf`
  `meta.ephemeris` (spatial/velocity + ephemeris time), extrapolated
  linearly to mid-exposure and light-time iterated (pattern of
  code/transients/l2lib.py, copied into code/muse_comets/). Geocentric
  positions are computed only as a labelled sanity control, never for
  matching. Earth (for the screen, R2) comes from Horizons/Astropy;
  Roman-screen position = Earth barycentre + 0.0100 au anti-sunward
  (nominal L2 offset along Earth-Sun line). The screen margin (R2) must
  exceed the measured Roman-minus-screen offset for a sample of cached
  `_wcs.asdf` files across the window (observer sanity check, reported
  with numbers); if it does not, R2 is amended (dated) BEFORE the sweep
  output is unblinded/used.

## R2 Footprint matching (frozen)
Stage 1 (screen, completeness): for every imaging exposure row of the
release-wide visit index (work/transients/followup/CT1_third_roman_visits.csv,
9151 rows) and every comet, two-body position at mid-exposure (screen
observer, R1) is compared with the exposure reference pointing
(ra_ref/dec_ref). A pair is SCREEN-FLAGGED if angular separation <
  R_screen = 1.00 deg (WFI mosaic half-diagonal allowance)
              + degrees(0.006 au / delta_screen)   [Roman-vs-screen parallax allowance]
              + degrees(rate_screen * 60 s)        [whole-minute start allowance]
              + 0.05 deg                           [MPC two-body allowance]
where delta and rate are the screen values. All flags are written out;
no flag is dropped at this stage.
Stage 2 (exact): for each flagged (comet, exposure), download that
exposure's `_wcs.asdf` files (all 18 detectors; ~51 KB each) to get
(a) Roman ephemeris state, (b) each detector's `wcsinfo.s_region`
polygon. Recompute the light-time-corrected Roman-observer position at
mid-exposure and test point-in-polygon per detector. INTERSECTION =
inside at least one detector polygon (not just bounding circle).
Near-misses within 0.2 deg outside a polygon are tabulated separately
("adjacent") and are not measurements. Coverage bookkeeping:
comet-days = sum over comets of days in window with a valid screen
position; exposure-footprint-days = number of (exposure) epochs tested
x comets in population, and unique-exposure count; footprint area per
exposure from s_region polygons (deg2) is recorded for flagged cases
and estimated from detector count (18 x median detector s_region area
from flagged/sample files) for the coverage total, labelled estimated.

## R3 Attempt criteria (frozen; applied to Stage-2 exact intersections)
A pixel/catalogue measurement is ATTEMPTED for every exact intersection
with ALL of:
  - predicted total magnitude m_pred <= 26.5, where
    m_pred = H_MPC + 5*log10(delta_au) + 10*log10(r_au)
    (standard comet law; H from CometEls; if H missing, attempt anyway
    and flag, subject to elongation),
  - solar elongation from Roman >= 35 deg,
  - heliocentric distance r <= 6.0 au.
Every exact intersection failing these is still recorded with a
catalogue-level check (R6 limits from L4 forced aperture at the
predicted position where a catalogue file is fetched for a passing
neighbour, else ephemeris-only limit stated as such). Intersections
passing R3 MUST all be measured (no stopping at the sweep).

## R4 Extendedness statistic and frozen activity threshold (frozen)
Data: L2 `_cal.asdf` detector-exposure cutouts (downloaded only for
attempted intersections, deleted after measurement) and, in parallel,
L4 catalogue aperture fluxes where a catalogue row lies within 2 arcsec
of the predicted position.
Primary (pixel) statistic, per exposure:
  - Cutout 81x81 px (0.11 arcsec/px) centred on the predicted position
    mapped through the detector WCS; local background = median of an
    annulus 20-30 px; background subtracted.
  - Aperture fluxes F2,F4,F8,F16,F24 at radii 2,4,8,16,24 px, with
    noise from the detector noise array propagated through the same
    apertures (or from displaced apertures if no variance plane).
  - Growth index G = F16 / F4. G_excess = G_comet - median(G_controls),
    controls per R5. Sigma(G_excess) from control robust scatter
    (1.4826*MAD of controls, min 200 control-equivalent... i.e. no
    smaller than the formal aperture-noise sigma), combined in
    quadrature with the comet's own F16/F4 formal error.
  - Moment widths: background-subtracted second moments within r=8 px
    give sigma_along, sigma_perp relative to the ephemeris motion PA,
    and ellipticity/PA of the excess. Because trailing smears a point
    source along motion by L = rate * exptime, if L > 0.30 arcsec the
    primary width test uses sigma_perp (trailing does not broaden
    perpendicular to motion); the along-motion width is then reported
    only as a tail diagnostic after subtracting the expected trail
    contribution in quadrature.
  - Centroid offset of the r=4 px flux-weighted centroid from the
    ephemeris position is reported (arcsec) with the WCS allowance.
ACTIVITY PASS (all required):
  A1 Detection: F8 (r=8 px) S/N >= 8 in >=2 independent exposures, or
     S/N >= 15 in one exposure. "Independent" = different exposures
     (different detector pixels allowed). Single-visit detections must
     additionally pass R7 latent test.
  A2 Extendedness: aggregated G_excess >= 0.20 AND significance >=5 sigma
     (aggregate = inverse-variance weighted mean over exposures in the
     same filter group; per-exposure values also reported). If the
     trailing rule above applies, sigma_perp excess vs controls must
     also be >=4 sigma in the aggregate.
  A3 Tail direction: IF ellipticity excess is >=3 sigma (aggregate),
     the measured major-axis PA must lie within 35 deg of the predicted
     anti-solar PA (projected -(Sun-Roman) direction) OR within 35 deg
     of the motion/trailing PA. If ellipticity is not significant, A3
     is waived (round coma) but this is stated.
  A4 No blend explanation: no L4 catalogue source within 1.5 arcsec of
     the predicted position brighter than (comet F8 - 1 mag) in the same
     exposure, OR if such a source exists the measurement is repeated
     sky-subtracted with that source masked and A2 must still pass.
  A5 Repeatability: G_excess positive (>=+2 sigma) in at least two
     exposures, or >=5 sigma in one exposure with a second exposure at
     >=+1 sigma (fainter-filter cases stated explicitly).
Anything failing any of A1-A5 is reported as a measured limit (R6),
not as activity. Thresholds are frozen by this file; changes require a
dated amendment stating what had already been seen.

## R5 Controls (frozen)
  - Same-exposure point-source controls: L4 catalogue stars on the same
    detector-exposure, isolated (no neighbour within 3 arcsec), with
    aperture magnitude within 1.5 mag of the comet's predicted F8
    magnitude (fallback: brightest 30 isolated stars), minimum 10,
    measured with the identical pixel code at their catalogue positions.
    Their G and moment-width distributions define the null.
  - Displaced-position controls: the comet measurement repeated at
    4 positions offset by 30 arcsec (N/E/S/W) in the same cutout frame;
    reported as false-extendedness trials.
  - Positive/negative mover control: if a published point-like mover
    (Skydex movers/satellite entries) falls inside a measured exposure,
    measure it identically and report its G; otherwise state not
    available for these exposures (not silently omitted).
  - Injection check (feasibility): synthetic coma+PSF injections are
    performed on a control cutout from a measured exposure only if a
    comet is detected/attempted in real data; for a pure non-detection
    sweep, sensitivity is stated from the control-star G scatter
    (R6) and this limitation is stated. (Amendment not needed: this is
    the frozen plan; if injections are added they are dated.)

## R6 Non-detections -> limits (frozen)
For every attempted intersection without an activity pass: report
  - F8 and F16 flux (nJy and AB) or 3-sigma upper limits
    (3 * aperture noise, background-subtracted, at the predicted
    position; AB = 31.4 - 2.5 log10(F_nJy)),
  - G_excess 3-sigma upper limit = measured + 3*sigma (or 3*sigma if
    flux is an upper limit, stated),
  - implied coma constraint in words: excess flux beyond 4 px is
    < (G_excess_limit) x F4, i.e. extended-component AB limit from
    G_excess_limit * F4 (or from F16 limit if F4 is undetected).
For intersections failing R3: ephemeris + predicted magnitude only,
labelled "below attempt criteria — no pixel limit claimed" unless an
L4 catalogue of that exposure was already fetched, in which case a
forced catalogue limit is added and labelled catalogue-level.

## R7 Latent-image (persistence) test (frozen, AGENTS_COMMON 04:30)
For any claimed or attempted single-visit/single-date signal: run the
pattern of code/transients2/21_latent_check.py (copied/adapted into
code/muse_comets/): in the 1-2 preceding exposures on the same detector
(any filter/target), list catalogue sources within 6 px of the comet's
pixel; a source AB < 19 there fails A1 unless the measured signal
exceeds 100x the expected latent (~1.2e-4 of predecessor flux) by
>=10x. Outcome stated per candidate. For multi-date repeated signals
the test is still run on the first detection exposure.

## R8 Novelty / known-object checks (frozen)
- Comet identity/elements: MPC CometEls (R1) + Horizons check (R1).
- Skydex index (existing work/skydex_index/, code/skydex/match.py; do
  NOT rebuild concurrently): cone-match every attempted comet position
  (and any activity candidate) before any novelty wording; record hits
  (expected: none, since comet activity in Roman data is not a
  published entry type, but position matches to other entries near the
  comet position must be reported).
- No submission to MPC/TNS/AAVSO/GCN. Outside queries read-only,
  generic User-Agent, <=4 concurrent per host (Horizons sequential).

## R9 Deliverables and draft-entry rule (frozen)
- Scripts code/muse_comets/ + run_all.sh; tables/figures in
  work/muse_comets/; HANDOFF.md kept current.
- Skydex draft ONLY for a MEASURED activity pass (R4 A1-A5) OR, if the
  sweep is complete with zero passes, a scoped limits/non-detection
  draft (coordinator decides publication). Staging script with
  leftover test written `if grep ...; then exit 1; fi`, proven with a
  planted bad file in a scratch dry-run; offline validator run;
  staged limits <=95 files, <4 MB total, <=500 KB/file, <=150 KB/image,
  short_description <=120 chars. Credit defaults per AGENTS_COMMON:
  discoverer "@pmcao, Anna Cao, Alex Cao"; found_by "@pmcao, Anna Cao
  and Alex Cao, with Claude (AI agents)"; measured_by "@pmcao, Anna
  Cao and Alex Cao, with the analysis carried out by Claude (AI
  agents) on the public products".

## Amendments
- 2026-12-12 (resource amendment, coordinator relaying the user's instruction):
  cap tightened from 3 to 2 computing workers for this search; start a worker
  only while 1-min load < 26 (re-checked before each launch). Supersedes the
  machine paragraph above. Recorded in HANDOFF.md.
- 2026-12-12 (screen parameters calibrated before any comet screen was run;
  no comet positions had been looked at): script 00_observer_calibration.py
  compared Roman's header ephemeris state with the Earth+0.0100au screen
  approximation for 10,012 usable visit-index headers (53 programs).
  Roman-minus-screen offset: median 0.005048 au, max 0.005665 au. The frozen
  0.006 au allowance is therefore above the measured max but without buffer;
  ADOPTED allowance = 0.008 au (measured max + 0.002 au buffer, rounded up).
  Intra-visit excursion from the 14 full per-program exposure indexes
  (2,811 intermediate exposures): max distance to the first-last segment
  0.081 deg, to nearest endpoint 0.114 deg. Across all 3,342 multi-header
  visits in the full visit index, first-last pointing separation is at most
  0.411 deg. ADOPTED E_bound = 0.20 deg (above both measured maxima, buffer
  for program types not in the sampled indexes). Stage 1 is run as
  `01_screen.py 0.008 0.20`. R2's formula is otherwise unchanged.
- 2026-12-12 (edge-straddle adjudication, before any pixel measurement):
  52P/Harrington-Abell in exposure r0108601001004001004_0003 (f106) lies
  0.49 arcsec outside the detector-7 s_region under the MPC-elements
  position, but 2.14 arcsec away under the JPL sb_ident ephemeris (N-body,
  Roman observer from the header ephemeris, script 03c_sbident_52p.py),
  where it falls inside detector 7. Horizons vector queries for 52P failed
  under every designation form tried (03_horizons.py, recorded failed
  rows); SBDB two-body elements from their 2016 epoch miss by ~19 arcmin
  over a decade (03b_sbdb_52p.py) and cannot adjudicate. AMENDED: this one
  (comet, exposure) is treated as an exact intersection, measured at the
  sb_ident position (script 03c appends it to exact_intersections.csv).
  All other outside rows within 30 arcsec were checked against their
  Horizons positions: none flips in or out (offsets 0.08-5.32 arcsec;
  inside rows remain inside in the same detector). No other rule changes.
- 2026-12-12 (A4 blend interpretation and 52P edge case; written after the
  04_measure results and the 04b diagnostics were seen, before any verdict
  was evaluated in 07_summary):
  (i) A4 crowd criterion, applied uniformly to every attempted comet:
  a verdict fails A4 if the median F16 flux of the four displaced-position
  controls (R5, same exposure) is >= the target F16 flux -- i.e. the
  large-aperture flux is reproduced at positions with no comet, so the
  growth excess is field contamination, not a centred coma. This uses
  only the frozen displaced controls. (372P/McNaught: displaced F16
  822/1083/16183 pix-units vs target 795, azimuthal-median radial profile
  ~0 at the centre, 8 catalogue sources within 5 arcsec including bright
  neighbours at 1.45-2.2 arcsec -- fails A4 by this criterion. C/2024 R4:
  displaced F16 ~0 vs target 12608-15631 -- unaffected. P/2024 J1 already
  fails A1.)
  (ii) 52P/Harrington-Abell sits 9.8 px from the detector edge, so the
  frozen pixel F16 aperture and 20-30 px background annulus are truncated
  (04_measure returns NaN). For this one row the verdict uses the frozen
  secondary statistic (R4: L4 catalogue apertures, G_cat=aper16/aper04 vs
  same-detector catalogue controls) plus a clipped pixel F8/F4 measurement
  (script 04c_52p_clipped.py; radii 2/4/8 px fully on-detector) as a
  supporting check. No other row is affected.
- 2026-12-12 (centroid definition clarified after coordinator review of the
  R4 cutouts; verification script 04d_crosscheck.py, cutouts regenerated by
  04e_cutouts_r4.py): R4's text says "r=4 px flux-weighted centroid" but
  04_measure's moments() used an r=8 px window. For C/2024 R4 the r=4px
  centroid offsets are 0.045/0.061 arcsec, the r=8px values quoted in the
  entry are 0.214/0.232 arcsec, r=24px centroids are 0.66/0.61 arcsec, and
  the brightest-pixel offsets are 1.09/1.16 arcsec along-track (PA ~308 deg
  vs motion PA 303 deg). The red cross in the cutouts is correctly at the
  predicted (Horizons, affine-fitted) pixel -- display coords
  (45.10,45.28) and (45.41,45.12) in the 91x91 stamps -- the visible offset
  is the coma peak displacement. Centroid offset was a reported diagnostic,
  not an A1-A5 cut, so no verdict changes; the entry text and cutout labels
  now state all three quantities. No other row is affected.
