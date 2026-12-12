# RULES — muse_binaries: unresolved close binaries via PSF elongation/sharpness excess
Frozen 2026-12-12, BEFORE any survivor statistics were examined. Only the L4 schema
(rows/head) of one bulge catalogue and exposure inventories had been seen.
Any later change = dated amendment at the end of this file, stating what had been seen.

## Resource amendment (2026-12-12, coordinator, supersedes earlier caps for this search)
Cap 2 computing workers (tightened from 3). Start a worker only while 1-min load
(cut -d' ' -f1 /proc/loadavg) < 26, re-checked before EACH launch. nice -n 19 ionice -c3,
OMP/OPENBLAS/MKL/NUMEXPR threads =1 set in os.environ before numpy/scipy import.
No process > ~20 GB. <=4 concurrent requests/host (<=10 Roman bucket).

## Novelty / overlap assessment (recorded before unblinding)
- Skydex index (work/skydex_index/findings.csv, via code/skydex/match.py only, no rebuild):
  checked 2026-12-12 for binary/elongation terms. Existing binary entries are Gaia/TESS
  spectroscopic/eclipsing systems, the trapezium quadruple search, close quasar pairs
  (resolved >=0.27 arcsec), and movers/KBO binary candidates. None is a Roman PSF-shape
  (ellipticity/sharpness excess) search of stellar catalogues.
- work/trapezium/HANDOFF.md: Gaia DR3 resolved-star geometry (proper motions/parallax),
  separations >=~1.5 arcsec. Distinct: this search uses Roman L4 image-moment/PSF-shape
  columns and pixels for unresolved (<0.4 arcsec) companions.
- work/pm/HANDOFF.md: two-epoch proper motions of resolved sources. Distinct: no motion
  information is used; shape only.
- Overlap risk: a candidate found here may already be a published Skydex object at the
  same position; every survivor is checked with match.py before any claim.

## Fields / exposures (selection algorithm frozen, applied by code/muse_binaries/01_select.py)
Programs: 1054 (bulge, F146), 1018 (LMC, F146), 1055 (M13, F146), 1049 (COSMOS, F062+F158).
From data/index/exposures_<prog>.csv: quality == OK; for 1054 require start >= 2026-09-29
(excludes the trailed 2026-09-15/16 first exposures noted in AGENTS_COMMON.md).
Group exposures by (round(target_ra,3), round(target_dec,3)); take the largest group
(main time-series pointing); sort by start; take up to 8 evenly spaced exposures
(1054: 8, 1018: 6, 1055: 6, 1049: up to 8 per filter). All 18 detectors per exposure.
No exposure is dropped after seeing star statistics; dropped exposures (missing L4 file)
are logged.

## Catalogue sample (per exposure-detector row of L4 _cat.parquet)
Columns used: ra_psf/dec_psf (0.5*(ra_psf,dec_psf) fallback ra/dec if NaN), x_psf/y_psf,
psf_flux/psf_flux_err, ellipticity, orientation_sky, orientation_pix, semimajor, semiminor,
fwhm, sharpness, roundness1, psf_gof, nn_distance, is_extended, aper01/02/04/08_flux,
image_flags, warning_flags, psf_flags.
AB magnitude mag = 31.4 - 2.5*log10(psf_flux).
Primary sample cuts (star must pass in a given exposure to enter that exposure's locus):
- 17.5 <= mag <= 21.0 and psf_flux > 0 and psf_flux_err/psf_flux < 0.02 (S/N > 50)
- nn_distance > 1.0 arcsec (no catalogued neighbour that could elongate the moments)
- is_extended == False
- x_psf,y_psf at least 20 pix from detector edge (stamp available at pixel stage)
Flags: image_flags/warning_flags/psf_flags are NOT used as primary cuts.
The cost of each flag bit is measured and reported, in particular image_flags bit 30
(OTHER_BAD_PIXEL in roman_datamodels dqflags, 2**30): fraction of the primary sample
carrying it, and the survivor count with/without it. Saturated stars are excluded by the
bright mag cut (17.5); pixel stage records peak counts as a check.

## Null calibration (per detector, per exposure, per 0.5-mag bin)
Complex ellipticity e = ellipticity * exp(2i*orientation_sky_rad).
Locus: median vector e_med (per detector-exposure-magbin, bins with >=30 stars; else
detector-exposure pooled over mag). Robust sigma: 1.4826*MAD of (e - e_med) components
pooled. Excess statistic for a row: z_e = |e - e_med| / sigma_e, and de = |e - e_med|.
Also recorded: semimajor and fwhm excess vs locus median (in sigma units),
sharpness deviation vs locus median (diagnostic only, not a cut).
Detector anisotropy is characterised per detector: |e_med|, PA of e_med, and its
dependence on detector position quadrant (x,y halves) — reported, not cut on.

## Frozen catalogue candidate cuts (star matched across exposures by sky position, 0.3 arcsec)
A matched star is a catalogue candidate iff:
- matched (>=1 primary-sample row) in >=3 exposures of the same program/filter,
- z_e > 6 and de > 0.12 in >=3 of those exposures (same star),
- semimajor excess > +3 sigma (locus units) in >=2 of those exposures,
- sky-PA consistency: circular dispersion of orientation_sky over the z_e>6 exposures
  <= 25 deg (axial, modulo 180), AND mean resultant length R >= 0.80,
- not carried by a single detector: exposures span >=2 distinct detector positions
  (dither) or >=2 filters/dates if available; if all exposures share one roll, this is
  flagged "roll-degenerate" (instrumental PA cannot be excluded by catalogue data alone)
  and pixel verification must address it.
Sensitivity range claimed: separations ~0.05-0.35 arcsec, flux ratio >= ~0.2 (to be
quantified by injections; the nn_distance and is_extended cuts blind us to companions
the pipeline already deblends or flags extended — stated in all outputs).

## Controls (run before candidate pixel follow-up)
(a) Single-star locus: the z_e/de distributions of the primary sample itself per
    detector-magbin (expected Gaussian-core counts above cuts vs observed).
(b) PA-scrambled control: for matched stars, shuffle orientation_sky among stars within
    the same exposure-detector-magbin (preserves |e| distribution, destroys per-star PA
    coherence and the e_med subtraction coherence); recompute candidate rate.
    Repeat 20 scrambles with fixed seeds 1..20; report mean candidates.
(c) Identity-scrambled control: match each star in exposure 2..n to a different star's
    measurements (permute rows within detector-magbin before matching); same cuts.
(d) Detector-frame control: recompute PA consistency using orientation_pix instead of
    orientation_sky. A real binary is sky-coherent; a purely instrumental signal is
    detector-coherent. Where roll varies between exposures this discriminates; where it
    does not, both are consistent and the candidate is labelled roll-degenerate.
Real vs control candidate counts are reported at every cut.

## Injections (through the SAME pixel measurement code as verification)
Empirical shifted-star sums: from downloaded L2 images, take bright isolated primary
singles (catalogue z_e < 2 in all exposures), extract 31x31 stamps; binary stamp =
stamp + ratio * (stamp shifted by sep vector, subpixel via Fourier shift), on a real
empty background stamp from the same detector. Grid: sep = 0.05, 0.08, 0.11, 0.16, 0.22,
0.28, 0.35 arcsec; sky PA = 0, 45, 90, 135 deg (converted to pixel shift with the
exposure WCS rotation); flux ratio = 0.25, 0.5, 1.0; >=5 base stars per cell.
Measurement: (i) moment ellipticity excess vs the same detector locus measured on the
real singles (same code as pixel verification moments), (ii) single- vs two-template
fit (below). Efficiency reported per grid cell for each measurement, honestly,
including cells with ~0 recovery. The catalogue (L4) ellipticity efficiency is NOT
claimed from these injections; instead the moment code is validated against L4
ellipticity on real singles (correlation reported) and the injection efficiency is
stated as applying to the pixel-moment measurement, with the L4 search sensitivity
described only qualitatively unless the validation supports more.

## Pixel verification (a catalogue candidate becomes a binary candidate only if ALL pass)
Download L2 _cal.asdf only for needed exposure-detectors; delete after use.
- Own moments on the stamp show ellipticity excess vs neighbouring bright singles on
  the same detector (same locus logic, pixel code).
- Template fits: empirical PSF template = median stamp of bright isolated singles on
  the same detector/filter/exposure (scaled). Fit single PSF (flux, dx, dy, bkg) vs two
  PSFs (flux1, flux2, separation vector; template shifted by Fourier/interpolation).
  Require in >=2 exposures (or >=2 filters): delta-chi2 (single - two) > 50,
  fitted sep in [0.04, 0.40] arcsec, flux ratio in [0.15, 1.0], fitted PA (sky) within
  20 deg of the catalogue mean PA and mutually consistent within 20 deg.
- No catalogued neighbour within 1.0 arcsec (already a cut) and no second peak in the
  stamp not accounted for by the two-PSF model (residual peak < 5 sigma).
- Peak pixel not saturated (recorded); no DQ-bad pixel within 3 pix of centre
  (OTHER_BAD_PIXEL bit30 in the stamp DQ is recorded, not an automatic reject;
  DO_NOT_USE/SATURATED bits at the centre are a reject).
- Roll test: if exposures span >5 deg roll range, sky-PA must be more consistent than
  detector-PA (dispersion smaller in sky frame); if roll range <=5 deg, label
  roll-degenerate and require the fitted PA to differ from the detector locus PA
  (orientation of e_med) by >30 deg OR the excess to persist after subtracting the
  locus anisotropy at both detector positions (different field positions via dither).
- Latent-image test: if the source rests on a single date/visit, run the
  predecessor-exposure test (code/transients2/21_latent_check.py logic): same detector
  pixel in preceding 1-2 exposures on that detector checked for a saturated/very bright
  star; also exp1-absent/exp2-3-present signature. Outcome stated either way.
- Known-object checks: Skydex match.py by position (10 arcsec); Gaia DR3 cone
  (read-only TAP, control query returning a known star first); SIMBAD Harvard TAP cone
  (control query first). Failures recorded as "not checked" with reason and date.
  Query client: generic "muse-binaries-search/1.0", no personal details, <=4/host.

## Upper limit (if no candidate passes)
95% Poisson upper limit on the close-binary fraction =
3.0 / (N_matched_stars * eps_bar), eps_bar = mean injection efficiency over the stated
sep/ratio range (pixel-measurement efficiency; catalogue-stage efficiency addressed by
the L4-vs-pixel moment validation). N and eps_bar reported per program.

## Deliverable staging (only if a candidate passes everything above)
skydex/muse_binaries/<entry-id>/ via a staging script with the if-form leftover-path
test proven by a planted bad file; dry-run into a scratch skydex_repo copy; offline
validator (.venv/bin/python ... --offline). Limits: <=95 files, <4 MB total,
<=500 KB/file, <=150 KB/image, short_description <=120 chars, no local paths.
Credit: discoverer "@pmcao, Anna Cao, Alex Cao";
found_by "@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)";
measured_by "@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products".
Latent test outcome stated in the entry if single-date/visit based.

## Amendments
- 2026-12-12 (before any star statistics were examined; only the exposure inventory
  and one catalogue's schema had been seen): COSMOS (1049) exposures form a mosaic of
  24 unique pointings per filter (largest pointing group = 1), so the frozen
  largest-group rule would select 1 exposure per filter and COSMOS could never yield
  a >=3-exposure match. Amendment: for 1049 select ALL quality-OK exposures in F062
  and F158 (24 each); treat F062+F158 as one matched group (per-exposure-detector
  locus unchanged, since each exposure is its own locus); the >=3-observation and
  PA-consistency candidate rules then count observations across both filters.
  All other programs unchanged. Reason recorded here; no star-level data seen yet.
- 2026-12-12 (v2 amendment, AFTER seeing v1 frozen-catalogue counts): v1 (per
  exposure-detector-magbin locus) gave 4,799 catalogue candidates vs PA-scrambled
  mean 4,671 (20 scrambles) and identity-scrambled mean 1,270 (5), detector-frame
  10,696; 7.7% of primary rows have z_e>6. The v1 locus is therefore insufficient:
  ellipticity excess is position-population dependent (and in no-dither series the
  same pixels/blends repeat). v1 is retained as the frozen primary and is reported
  as failing calibration. Amendment v2 (code 03b_analysis_v2.py): locus bins become
  (exposure, detector, magbin, detector-quadrant x/y halves), same thresholds and
  same candidate cuts otherwise; controls rerun with 10 PA scrambles and 3 identity
  scrambles (quadrant-aware). Pixel verification (05_pixels.py unchanged except NaN
  sanitisation in the fitter) applies to v2 candidates. Any candidate claimed must
  pass pixel verification; bulge/LMC crowding is assessed at pixel level via the
  template-from-neighbouring-singles test already frozen. No threshold was loosened.
