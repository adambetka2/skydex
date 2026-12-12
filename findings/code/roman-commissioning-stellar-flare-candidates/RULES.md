# Stellar-flare search in the Roman commissioning time series: rules fixed before any candidate was looked at

Written 2026-12-12 between 00:36Z and 00:43Z (UTC), before any of my code had been run on a light curve. (The time
first typed here, 00:55Z, was an estimate made without reading the clock and was wrong; corrected at 00:45Z from
`date -u`. All later times in this file are read from the clock.)

## What I had seen when this was written
- Code and aggregate outputs of earlier searches of the same light-curve matrices (LMC microlensing search, LMC
  variable catalogue, dimming search, M13 time-series search, transit search): cut files, cut-flow counts,
  injection tables.
- Rows of other agents' tables that were printed while I read those outputs: the header and first two rows of
  `work/lmc/results/bycatch_flares.csv` (wfi01 9916, an OGLE RR Lyrae; wfi01 23745), the head of the dimming
  search's inverted-control list (seven rows; three of them, wfi04 21040, wfi01 23745 and wfi18 29637 on LMC date B,
  are the "three flares" named in my brief: 7-9 % brightenings lasting 3-4 h with a fast rise), and the names of three
  M13 flare-selection objects in a log (wfi18 5755, wfi09 1917, wfi05 59; no measurements read).
- The M13 search's aggregate flare cut flow (1 real, 1 time-reversed, 0 scrambled after its cuts, trigger S >= 11).
- No light curve, plot or cutout of any of these objects, and no output of the statistics defined below.

## Data searched
| set | filter | exposures | cadence | span |
|---|---|---|---|---|
| LMC program 1018, date A (2026-11-17), 18 detectors | F146 | 216 x 66 s | 113.7 s | 6.9 h |
| LMC program 1018, date B (2026-11-29/30) | F146 | 648 x 66 s | 116.8 s | 21.2 h |
| M13 program 1055, date 0 (2026-10-02, dithered) | F146 | 720 x 66 s | 82.1 s | 17.5 h |
| M13 program 1055, date 1 (2026-11-04/05, staring) | F146 | 728 x 66 s | 82.1 s (136 s every 91) | 16.7 h |
| program 1092 stare (2026-11-12/13), secondary | F184 | 104 x 307 s | 322 s, with gaps of 1-2 h among the first 28 | 15.6 h |
Light-curve matrices are those built by the earlier agents from the per-exposure L4 catalogues (PSF flux and
0.2 arcsec aperture flux per reference star and exposure); they are read, not rebuilt.
Not searched: program 1054 (bulge; 35 exposures at about 9 min cadence, a flare shorter than half an hour has
fewer than three points) and program 1087 (Kepler field; bright, mostly saturated stars on three dates). If time
allows they are added later under an amendment; otherwise they are listed as not searched.

## Detrending (unchanged from the earlier searches; `code/exoplanet/tlib.py`, imported read-only)
Median normalisation per star; per-exposure common mode in 5 magnitude bins x 4x4 detector cells from quiet stars;
per-star position decorrelation (LMC: 13-term pixel-phase Fourier fit with 4 sigma clipping; M13 date 0: median per
position of the 72-step dither cycle; M13 date 1 and 1092: none); robust per-star scatter sigma (1.4826 MAD);
per-exposure noise scale; exposures with noise scale > 2 or common mode < -1 % rejected. No PCA cotrending.
z = residual / sigma. Time coordinate for the search = exposure index.

## Flare model
Davenport et al. (2014) empirical white-light flare template (coefficients checked on 2026-12-12 against the
public AltaiPony source, `aflare`): polynomial rise over one t_half before the peak, two-exponential decay,
t_half = full width at half maximum; integral of the unit template = 1.827 t_half. The template is averaged over
each 66 s (307 s) exposure. This is an optical template; using it in the near-infrared is an assumption
(the decay of the hot blackbody component dominates both).

## Trigger (F1)
Matched filter on z, bank of templates with t_half = 0.5, 1, 2, 4, 8, 16, 32, 64 cadences, peak at every exposure
(and at half-cadence phase for t_half <= 2), each kernel = [n_b pre-flare points, template truncated at
min(8 t_half, half the series)] minus its mean (local baseline; n_b = 12 for t_half <= 8, 30 above), unit norm.
Before filtering: z clipped at +-10, and a point may exceed its larger neighbour by at most 3 (single-exposure
spikes cannot trigger). S = maximum over the bank. Stars with S >= 6.5 in a mode are evaluated; the cut F1 is
S >= S_trig.

## Per-event fit and metrics
Window: 40 exposures before the trigger onset to max(30, 6 t_half,trig) after. Models, all with a linear baseline:
(a) flare template, grid of peak time (+-2 cadences, +-4 for long templates, step 0.25) and t_half (0.25 to 96
cadences, 24 log steps), amplitude linear; (b) the same template time-reversed about the peak; (c) Gaussian bump.
- dchi2 = chi2(line) - chi2(flare); A = fitted peak height (sigma units and fractional).
- n_run = longest run of consecutive valid exposures each >= 2.5 sigma above the fitted baseline between
  t_peak - 1 and t_peak + 6 t_half.
- drop1 = fraction of dchi2 kept when the highest in-flare point is removed (shape fixed).
- dchi2_rev = chi2(reversed) - chi2(flare); dchi2_sym = chi2(Gaussian) - chi2(flare).
- baseline counts before the onset (t_peak - t_half) and after t_peak + 4 t_half.
- equivalent duration ED = 1.827 A_frac t_half (in seconds, from real exposure times).

## Cuts (identical for real and every control and for injections)
- F0 star: >= 50 % valid points; >= 90 % of non-rejected exposures valid; median AB >= 16.0; saturated-exposure
  fraction <= 0.1; reference position >= 20 pix from the detector edge.
- F1 trigger S >= S_trig.
- F2 dchi2 >= dchi2_min and A >= 3.0 sigma.
- F3 resolved, not one point: n_run >= 3 and drop1 >= 0.4.
- F4 flare-shaped: dchi2_rev >= 9 and dchi2_sym >= 4.
- F5 contained: >= 8 valid exposures among the 12 before the onset; >= 8 valid exposures after t_peak + 4 t_half;
  t_half <= 64 cadences; no gap longer than 1.5 cadences between onset - 3 and t_peak + 2 t_half.
- F6 quiet star: sigma <= 2.0 x the median sigma of quality stars within +-0.25 mag in the same set; no trigger
  of the opposite sign (either time direction) with S >= S_trig outside [onset - 5, t_peak + 6 t_half];
  isolated-outlier fraction (|z| > 5 with both neighbours < 3) <= 1 %.
- F7 second aperture: the same shape fitted to the 0.2 arcsec aperture light curve has S/N >= 3 and the ratio of
  flux excess aperture/PSF is within [0.35, 1.5].
- F8 simultaneity veto: fewer than 3 other F0-F7 survivors of the same set and mode with t_peak within +-2 cadences.
Provisional thresholds: S_trig = 7.5, dchi2_min = 60. They are to be fixed (raised or kept, not lowered below
6.5 / 40) from the inverted, inverted-and-reversed and scrambled controls of detector wfi01 only (LMC both dates,
M13 both dates), aiming at about one control survivor or fewer per mode for the whole survey (wfi01 count x 18),
and recorded in an amendment below BEFORE any real-mode or time-reversed-mode table is opened. The search driver
writes one file per mode so that this can be honoured.
Other positive flare-like triggers on the same star are allowed (repeated flares) and recorded.
LMC date A (roll drift, stars move across pixels): same cuts, reported separately, never merged silently.

## Controls
- inv: -z (dips with fast ingress, slow egress).  - rev: time-reversed z (slow rise, fast decay).
- invrev: -z time-reversed.  - scr: exposure order permuted with one permutation per set (seeded), which keeps
  simultaneity (so F8 acts alike) and destroys time correlation.
Real and control counts are reported at every cut. Caveats written in advance: scr removes correlated noise and
is a lower bound; inv contains real eclipses; rev contains real flares mirrored and any slow-rise/fast-decline
variable.

## Classification after the cuts (not cuts; applied to real and control survivors alike)
- V1 known variable: OGLE, the published Roman LMC periodic-variable catalogue, VSX, Gaia DR3 variables,
  SIMBAD within 1.5 arcsec.
- V2 periodic: Lomb-Scargle power >= 0.3 (periods 0.1 h to the series length) of the light curve with the event
  window removed -> "flare-shaped maximum of a periodic variable", not a flare candidate.
- V3 centroid from the catalogue offsets (dx, dy) during the event: |shift| < 0.1 pix or < 5 sigma to pass; a
  failure sends the object to pixel-level localisation rather than rejecting it.

## Pixel-level verification (every real survivor that is not V1/V2-periodic; and control survivors if any)
From calibrated-image cutouts (HTTP range requests) of exposures before and during the event:
- P1 difference image (event minus pre-event median) shows a point source; its centroid is within 0.3 pix and
  3 sigma of the star, the error taken from the scatter of the per-exposure difference centroids and from the
  same measurement on comparison stars' direct images scaled to the flare flux.
- P2 light curve from pixels (apertures of radius 1.5, 3 and 5 pix) reproduces the event in at least two apertures.
- P3 no DO_NOT_USE/saturation flags appear in the core during the event; jump-flag rate in the event not above the
  pre-event rate in a way that tracks the flux; the excess is not confined to one pixel (brightest-pixel share of
  the difference consistent with the PSF).
- P4 moving object: no displaced or trailed source in the difference cutouts of exposures before, during and after
  the event; per-exposure difference centroid does not move; JPL small-body identification at the time and
  place with Roman as observer.
- P5 comparison stars within the cutout show no simultaneous brightening.
A candidate "passes" only with P1-P5. Failures are reported with the reason.

## Injection and recovery
Davenport-template flares added to the raw flux of random F0-quality stars before detrending: peak amplitude
log-uniform 0.005-5 (fraction of the star's flux), t_half log-uniform 1-240 min, peak time uniform over the series
(events cut by the ends are counted as missed), exposure-averaged with the real exposure times. The whole chain
(detrending with the ensemble's common mode and noise scales, trigger, fit, F0-F8) is run. Reported: recovered
fraction versus amplitude and t_half, versus peak/sigma, and the equivalent duration at 50 % recovery versus
magnitude.

## Physics and rate
Gaia DR3, Roman multi-filter colours (program 1006 for the LMC field, program 1055 coadds for M13), SIMBAD, VSX,
X-ray catalogues for each survivor. Rate per star-hour for foreground dwarfs = N / (stars x hours), with the star
list taken from the transit search's foreground-dwarf table and Poisson interval; compared with a published rate
fetched from a live source. Energy in F146 = ED x quiescent band luminosity where a distance exists; bolometric
conversion stated with the assumed flare temperature (9,000-10,000 K blackbody) and its range.

## What counts as a result
A vetted list of flare candidates (single filter: "candidate" throughout) with real versus control counts and
completeness, or a null with the measured sensitivity and the expected number from a cited rate.

## Amendments (dated; each says whether it was made after seeing results)

### Amendment 1, 2026-12-12T00:44Z (before any real light curve was processed; from a unit test on synthetic noise)
A synthetic template flare of 30 sigma peak and t_half = 1.5 cadences gave drop1 = 0.39: for a short, strong flare
the peak exposure legitimately carries most of the chi-square, so a fractional rule rejects exactly the clearest
short flares. F3 is changed to: n_run >= 3 AND the chi-square improvement that remains after removing the highest
in-flare point is >= 25 (the other points alone are a 5 sigma detection). A cosmic-ray hit followed by persistence
would still pass this; that case is left to the pixel-level test P3 (excess confined to one pixel).

### Amendment 2, 2026-12-12T01:08Z (before any real-mode or time-reversed-mode table was opened; made from the wfi01
### control tables (inv, invrev, scr) and the wfi01 injection tables only)
What had been seen: `tune_controls_20261212T0105Z.txt` (controls of LMC wfi01 date A, M13 wfi01 both dates, and the
inverted control of LMC wfi01 date B; the other two date-B controls were not finished), the four inverted-control
survivors' numbers (not yet their light curves), and the injection tables of three wfi01 sets.
(a) F4 scaled with event strength. The four control survivors (all LMC date B, inverted: dips 1.4-1.9 h long with
    S 18-31) pass the absolute shape thresholds by small margins relative to their size (dchi2_sym/dchi2 = 0.02-0.13,
    dchi2_rev/dchi2 = 0.04-0.29), while injected template flares have medians 0.11-0.14 and 0.32-0.36. F4 becomes
    dchi2_rev >= max(9, 0.10 dchi2) AND dchi2_sym >= max(4, 0.05 dchi2). Cost measured on the injections:
    637 -> 581 (LMC wfi01 date A) and 849 -> 808 (M13 wfi01 date 0) recovered; three of the four control events fail.
(b) F6 measured outside the event. Injections showed that a strong or long flare fails "sigma <= 2 x typical" by
    inflating its own star's robust scatter (98 % of injected flares with peak > 50 sigma and t_half 8-32 cadences
    failed it), and that the decay tail beyond the masked window can trigger the opposite-sign test. The fitted
    flare is now subtracted over the whole series, and the scatter (sigma_out = sigma x MAD of z outside
    [onset - 5, t_peak + 6 t_half]) and the opposite-sign trigger are measured on what remains outside that window.
    For a star without an event the two definitions agree.
(c) F5 gap limit 1.5 -> 2.5 cadences. M13 date 1 has a 136 s step (1.65 cadences) every 91 exposures, which the
    1.5 limit treated as a gap and so rejected every injected flare crossing one; the limit was meant for the
    hour-long gaps of program 1092.
(d) Computational: templates for the fit are cached per quarter-cadence phase (peak times on a 0.25-cadence
    lattice for all three shapes); no intended change of any statistic.
S_trig = 7.5 and dchi2_min = 60 are kept as provisional; the wfi01 sets are re-run with this code and the control
check repeated before they are frozen. Because every statistic is stored per event and the cuts are applied
afterwards (`04_select.py`), the other detectors are processed in the same run; their real-mode and
time-reversed-mode files are not opened before the freeze.

### Amendment 3 and FREEZE, 2026-12-12T01:28Z (before any real-mode or time-reversed-mode table was opened)
Input: `tune_controls_20261212T0127Z.txt` (inverted, inverted-and-reversed and scrambled controls of detector wfi01,
LMC and M13, both dates, processed with the amendment-2 code), the light-curve sheets of the three control
survivors (`fig/tune_controls/`), and the wfi01 injection tables.
- Scrambled control: 0 survivors in all four wfi01 sets at S_trig = 7.5, dchi2_min = 60 (1 at S_trig 6.5).
  S_trig = 7.5 and dchi2_min = 60 are KEPT and frozen.
- Inverted controls: 3 survivors, all LMC date B (1 inverted, 2 inverted-and-reversed), none elsewhere. Their
  sheets show real, slow, asymmetric dips of 4-6 % lasting 1.5-3 h (one with a second dip in the same night, i.e.
  an eclipsing or pulsating variable), fitted with t_half 34-57 cadences and a peak of only 3.1-4.1 times the
  per-exposure scatter. S_trig and dchi2_min cannot remove them (S 8-18, dchi2 89-241). They are the inverted
  image of the contamination expected in real mode from slow variables with a fast-rise, slow-decline shape.
- Change: F2 amplitude floor a_min 3 -> 5 (fitted peak at least 5 times the per-exposure scatter of the star).
  All three control survivors fail it; wfi01 controls then give 0/0/0. Cost on the wfi01 injections:
  recovered 727 -> 705 (LMC A), 990 -> 922 (LMC B), 913 -> 853 (M13 date 0), 717 -> 667 (M13 date 1) of 3000 each.
  Alternatives measured and not taken: t_half <= 30 cadences (also 0/0/0, cost 990 -> 810 in LMC B).
- Caveat recorded now: this floor was chosen on three control events of one detector; the other 17 detectors'
  controls are the independent test, and their counts are reported at every cut whatever they turn out to be.
  The pre-registered aim (about one control survivor or fewer per mode for the survey) may not be met for the
  inverted modes in the LMC, where real dips of variable stars are numerous; the scrambled control is the measure
  of the noise false-alarm rate, the inverted controls of shape confusion with real variability.
All thresholds in `cuts.json` are frozen from this time. Any later change is listed below with its time and
whether it was made after seeing real-mode results.

### Amendment 4, 2026-12-12T01:30Z: MADE AFTER SEEING REAL-MODE RESULTS (the five wfi01 sets; all other sets unopened)
What had been seen: the real-mode cut flow and survivor list of the five wfi01 sets (2 real survivors, 0 in every
control), and the row and light-curve sheet of the pre-declared test flare, LMC wfi01 star 23745 (date B). That
flare (11 % peak, t_half 86 min, S 37.5, dchi2 1179, seen in both apertures) passed every cut except the
opposite-sign part of F6: S_opp_else = 9.2 >= 7.5. The cause is a slow 1-2 % decline of the star across the
night, which the long-kernel trigger registers as a "dip" once the flare is removed. Active M dwarfs commonly
vary slowly as well as flare, so the absolute test rejects the stars most likely to flare; this is a design
error exposed by the declared test case, not a threshold that happened to exclude an event.
Change: the opposite-sign test becomes relative: S_opp_else < max(S_trig, 0.5 S) (the largest opposite-sign
excursion elsewhere must be less than half as significant as the event). `cuts.json` key `opp_frac` = 0.5; the
frozen rule is `opp_frac` = 0.
Effect measured on the five wfi01 sets: real 2 -> 3 (the test flare added), controls 0 -> 0 in all four modes.
Removing the opposite-sign test altogether would have admitted 5 scrambled-control events and was not done.
Because this change was made after unblinding, every count in the results is given under BOTH rule sets
(frozen = amendment 3, and amended = amendment 4), for real mode and for every control.

### Amendment 5, 2026-12-12T01:47Z: operational definitions for P1-P5 (written AFTER the pixel results of the first three
### real survivors, all on wfi01, had been seen; applied identically to every candidate by `12_verdict.py`)
The pixel tests were registered in words. The numbers used to apply them, fixed now:
- P1 pass: excess-centroid offset <= 0.3 pix AND <= 3 sigma, sigma = the larger of the bootstrap error over
  exposures and the comparison-star error scaled to the flare flux. If sigma itself exceeds 0.3 pix the test is
  "not demonstrated" (counts as not passed, reported separately from a measured displacement).
- P2 pass: excess >= 3 sigma (pre-event scatter of the same aperture) in at least two of the three apertures.
- P3 pass: no saturated core pixel in an event exposure; no more DO_NOT_USE core pixels in the event exposures than
  before; brightest-pixel share of the difference image <= pre-event share + 0.20; and the brightest event
  exposure does not both carry jump flags in the core and have a brightest-pixel share > pre-event share + 0.20.
- P4 pass: JPL sb_ident returns no known object within 10 arcsec at the event time (Roman as observer), and the
  per-exposure excess centroid does not drift by more than 0.3 pix across the event exposures (only testable with
  >= 4 event exposures; otherwise "not testable" and the difference cutouts are inspected by eye).
- P5 pass: no comparison star brightens by >= 3 sigma AND by >= 0.3 times the candidate's fractional excess.
First three results under these definitions: LMC wfi01 23745 passes P1-P5; program-1092 wfi01 1847 passes (with a
saturated star 5 pix away, noted as a caveat); M13 wfi01 19072 fails P2 (one aperture) and P3 (63 % of the
excess in one pixel in an exposure with jump flags in the core: cosmic-ray-like).

### Amendment 6, 2026-12-12T02:04Z: fit seeding ("v2"); MADE AFTER real-mode results of 13 finished sets had been seen
What had been seen: cut flows and survivor lists of all five modes for the 13 sets finished at the time (6 real
survivors; controls inv 2, rev 4, invrev 2, scr 4, all of the control survivors in LMC date B), their light-curve
sheets, the pixel results of three wfi01 candidates, and the injection tables of those sets.
Reason (from the injections only, not from any real event): injected flares peaking above 50 times the
per-exposure scatter were recovered at only 13 % for t_half 8-30 min (67 % for 2-8 min, 44 % for 30-120 min) in
LMC date B, and similarly in M13. Cause: the trigger works on light curves clipped at +-10 sigma; a flare far above
the clip looks flat-topped, the best trigger template is a long one peaking 5-13 cadences late, and the fit only
searched +-4 cadences around the trigger time, so it converged on a wrong, long template that then failed the
shape cut F4. A synthetic test (7 flares of 20-300 sigma) reproduced it: 4 of 7 mis-fitted before, 0 of 7 after.
Change: the fit also tries peak times within +-3 cadences of the brightest point of the window (3-point running
median), for the flare, reversed and symmetric shapes alike and in every mode. No threshold is changed.
Because this is after unblinding, the whole search is run twice: "v1" (the pipeline as frozen, outputs in
search/ and results/) and "v2" (this change, FLARE_FITSEED=1, outputs in search_v2/ and results_v2/). Real and
control counts at every cut, the survivor lists and the injection efficiency are reported for both.

### Note, 2026-12-12T02:05Z: an independent detection to be used as a cross-check only
The coordinator passed on that the M13 time-series search found one flare in program 1055 with its own pipeline:
RA 250.24099, Dec +36.38596, F146 22.86, detector wfi18, date 1, its star id 5755 (a name already listed at the top of
this file among the things seen before the rules were written), onset MJD 61348.9970, peak +38 %, equivalent
duration 670 +/- 20 s. No rule or threshold is changed because of it. Both rule sets (v1, v2) were fixed before this
note; M13 wfi18 date 1 had not been processed by either run when the note arrived. Whether this search recovers it,
and with what parameters, is reported in the results.

### Amendment 7, 2026-12-12T02:25Z: reference position for the centroid test P1; MADE AFTER SEEING pixel results of 17 survivors
What had been seen: pixel results of 13 real-mode and control survivors, among them the three strongest flares.
Under amendment 5 the excess centroid was compared with the star's own first-moment centroid before the event,
measured in the same 3-pixel aperture. For LMC wfi04 21040 this gave 0.32 +/- 0.07 pix (fail), although the
brightest difference pixel is the star's own and the excess sits 0.08 pix from the catalogue (PSF-fit) position:
the pre-event first-moment centroid is itself 0.24 pix from the catalogue position, pulled by light of a neighbour
inside the aperture. In a field this crowded the first-moment centroid of all the light is not "the star".
Change: the reference is the catalogue (PSF-fit) position, corrected for the local offset between first-moment
centroid and catalogue position measured on the comparison stars in the same exposures; the error adds the
scatter of that offset among the comparison stars. Limits unchanged (0.3 pix and 3 sigma).
This changes the verdict of two of the three strongest events and is therefore reported both ways for every
candidate (columns P1a = amendment 5 reference, P1b = this one):
  wfi04 21040: P1a 0.32 +/- 0.07 (fail)  P1b 0.15 +/- 0.07 (pass)
  wfi01 23745: P1a 0.10 +/- 0.09 (pass)  P1b 0.14 +/- 0.11 (pass)
  wfi18 29637: P1a 0.40 +/- 0.15 (fail)  P1b 0.30 +/- 0.17 (pass, at the limit)
For wfi18 29637 the excess lies 0.3-0.4 pix (0.03-0.04 arcsec) from the star by either reference, at about two
sigma: an unresolved neighbour at that separation cannot be told from the star and is stated as an open alternative.
Also fixed now: a candidate whose event covers fewer than two exposures above 30 % of the fitted peak cannot be
tested at pixel level and is listed as "pixel test not possible", which counts as not verified.

### Correction and amendment 8, 2026-12-12T02:47Z: exposures used by the pixel test; MADE AFTER SEEING pixel results and light curves
(a) Correction of an error that affected only the time-reversed controls (rev, invrev). The pixel test picked the
event exposures with the forward flare shape after the fitted peak. For a time-reversed control the event, in the
observed time order, is the mirror image (slow rise, sharp fall), so the test was looking mostly at exposures after
the fall. All pixel results of rev and invrev control survivors obtained before this time are discarded and redone
with the exposures picked on the mirrored time axis (reference exposures after the event). Real-mode and inv-mode
events are not affected.
(b) Amendment. The pixel test needs at least two event exposures, defined as exposures where the fitted template
exceeds 30 % of its peak. Of the 78 survivors of the first run (18 real, 60 control), 21 (4 real, 17 control) have
fewer than two, because the fitted t_half is below one cadence, and came back as "too few exposures". What had been
seen: this list, and the light curve of the real-mode survivor M13 wfi10 2343 (a 44 % brightening in one exposure
with a tail of about eight exposures in PSF and aperture photometry), which the earlier definition would have left
untested. Change, applied to every mode alike: if fewer than two exposures exceed 30 % of the fitted peak, the
event exposures are the up to four exposures above 10 % of the fitted peak. The sentence in amendment 7 that such
events count as "pixel test not possible" now applies only to events with fewer than two exposures above 10 %.
With two to four event exposures the centroid error is usually above 0.3 pix, so P1 often cannot be demonstrated;
that outcome stays "not verified".

### Amendment 9, 2026-12-12T03:23Z: which real survivors get the pixel test; MADE AFTER SEEING the real-mode list of the complete first run
The rules sent to the pixel test "every real survivor that is not V1/V2-periodic". In the complete first run two
real survivors carry such a class: LMC wfi10 (date 0) 60750, which is in the project's Roman periodic-variable
catalogue (V1), and program-1092 wfi11 1111, flagged periodic by the Lomb-Scargle test V2 (power above 0.3 outside
the event). What had been seen: the light curve of 1111, a 29 % rise within one 5.4-minute cadence followed by a
decay over about 20 exposures with a fast and a slow phase; the single-component template leaves the slow phase in
the residual, and that residual is what V2 measures. Change: real survivors of every class are put through the
pixel test, and the class is kept as a column. This removes no event and adds tests. Whether an event with a
V1/V2 class is called a flare candidate is stated per object in the catalogue, with the class.

### Note, 2026-12-12T04:14Z: how real events are ranked against the controls (a reporting choice, made AFTER SEEING the results of both runs)
No rule changes. `14_describe.py` counts, for each real event, the control survivors of the same data set and
date with a dchi2 at least as large, within one run. With the two runs complete, the LMC main night has six
flux-inverted control survivors in the frozen run and two in the run with amendment 6, and the candidate LMC
wfi18 29637 (dchi2 659) is exceeded by two flux-inverted controls of the frozen run (dchi2 861 and 667, both on
stars classified periodic by V2) and by none of the final run. The catalogue and the entry count control
survivors over the union of both runs and both rule sets (`15_final.py`), which is the less favourable number
for the real events; the per-run counts stay in the per-run tables.

### Note, 2026-12-12T04:14Z: state of the work when the catalogue was closed
Both runs complete (90 of 90 detector-nights each). The catalogue is the union of the real-mode survivors of
the two runs under the frozen and the amended opposite-sign rule. After the freeze of 01:28Z the only change to
`cuts.json` is the parameter `opp_frac` of amendment 4 (file last written 01:30Z); `04_select.py` reports the
survivors with it and without it. Programs 1054 and 1087 of the same release were not searched.

### Note, 2026-12-12T04:46Z: a test added on the project's request AFTER the catalogue was closed (latent images)
The project asked every search at 04:30Z to test its candidates against latent (persistence) images of saturated
stars: such a latent appears on a pixel in the exposure after a star saturated it and fades from exposure to
exposure, which is a flare shape where the pointing has just changed. `19_latent.py` reports for every catalogue
row the pointing around the onset (stare or dithered, visit start, idle time, pointing step), the brightest
catalogued star on the star's pixels one and two exposures earlier through the event, the star a latent equal to
the excess would need, and for the six candidates the pixels and saturation flags read one and two exposures
before each exposure of the onset. The test is reported per candidate; it is not a cut and removed nothing. What it
showed that I had not looked at before: the LMC series and the first M13 night are dithered at every exposure
(1 to 3 pixels), and the M13 flare candidate begins in the first exposure of a new visit of an undithered stare.

### Correction, 2026-12-12T04:46Z: the neighbour of program-1092 wfi01 1847 is a bad pixel, not a saturated star
Amendment 5 above describes this candidate as having "a saturated star 5 pix away". The pixel values and flags
read for the latent test show a single strongly negative pixel flagged do-not-use, with flagged neighbours, 5.2
pixels from the star, and no saturated pixel within 6 pixels in any exposure read. The caveat stays (the 5-pixel
aperture is unusable for this star); its description is corrected here and in the catalogue notes.

### Note, 2026-12-12T04:57Z: a seventh event passes the pixel tests after a failed query was repeated (AFTER results)
The small-body query (part of test P4) had failed for five events: one real (M13 wfi11 date 0 star 3973) and four
controls. They were listed as "P4 not checked". The queries were repeated between 04:39Z and 04:49Z and all
returned no object. No rule or threshold was changed. The four controls still fail other tests; the real event
passes P1 to P5 as defined and is therefore a flare candidate under these rules, the seventh. It is the weakest
of the list (dchi2 61, three exposures of about 5 percent), 13 control survivors of its night are at least as
strong, and its series is dithered at every exposure. I report it as passing and say in the entry that I would
not count it without a second event; demoting it by a new rule after seeing it would be a change made to fit.
The 4XMM source counted within 15 arcsec of it was looked up (20_xray_detail.py): 9.9 arcsec away, position
error 1.2 arcsec, not the star. The latent test was run for it separately (19_latent.py --only).

### Note, 2026-12-12T04:57Z: a bookkeeping error and its repair (no result changed)
At 04:27Z a merge step of 15_final.py (--prep) dropped the pixel-test rows of two real events (program 1092
wfi11 star 1111 and LMC wfi10 date 0 star 60750) that had been tested through a side list. Both were tested
again from the images; all 52 numeric columns of both rows agree with the rows recovered from the earlier
staged copy. The merge step was corrected.
