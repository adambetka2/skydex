---
id: roman-1054-bulge-ir-variables
name: "15 Infrared Variable-Star Candidates 13′ from the Galactic Centre in an Early Roman Bulge-Survey Field"
batch_count: 15
short_description: "15 faint stars near the Galactic Centre that changed brightness within 5 hours in Roman infrared images"
claim: "15 point sources in one Roman WFI F146 field 13′ from Sgr A* (program 1054, 2026-09-29/30, 35 exposures over 5.0 h) vary by 0.11–0.33 mag with time-correlated light curves that survive a visit-group-shuffle control (16 real passes incl. a known binary vs 1.0 expected by chance); none is listed in SIMBAD, Gaia DR3 or AAVSO VSX as of 2026-12-12. They are candidates; roughly one may be a statistical false positive."
claim_type: new discovery
status: candidate
kind: variable-star-candidates
moving: false
discoverer: "Ruturaj Bhosale (@RUTURAJROCks) with Claude (Anthropic)"
discovered_date: "2026-12-12"
viewer: data-plot

images:
  cutouts:
    - src: findings/assets/roman-1054-bulge-ir-variables/lead_max.webp
      label: "Lead candidate 15817 at its brightest · Roman WFI01 F146 · 2026-09-30 01:37 UT"
    - src: findings/assets/roman-1054-bulge-ir-variables/lead_min.webp
      label: "Lead candidate 15817 at its faintest · same scale · 2026-09-29 22:17 UT"
  cutout_label: "Roman WFI F146 (WFI01), detector frame, not rotated · same display stretch in both frames"
  crosshair: [0.50, 0.50]
  fov_arcsec: 2.75
  scale_label: "2.75″ across · 25 × 25 native 0.11″ pixels, enlarged without smoothing"

coords:
  ra_deg: 266.675883
  dec_deg: -29.209017
  epoch_mjd: 61312.96

identifiers:
  - "Roman-1054 WFI01 star 15817 (lead)"
  - "OGLE-BLG-ECL-098452 (known eclipsing binary, recovered blind as a canary; not claimed)"

summary_rows:
  - label: batch
    value: "15 variable-star candidates · Δ 0.11–0.33 mag in 5 h"
    dim: "from 15,781 stars with ≥ 80% coverage on one Roman detector (WFI01) of a repeated bulge pointing"
  - label: lead
    value: "15817 · eclipse-like 0.26 mag dip, minimum ~1.7 h into the window"
    dim: "pixel-level aperture ratio 1.33 vs catalog 1.39 after local-sky subtraction"
  - label: control
    value: "16 pass vs 1.0 expected (visit groups shuffled as blocks)"
    dim: "range 0–3 per permutation, 20 permutations, 15,781 stars · a point-by-point shuffle gives 0 but is too lenient for grouped cadence"
  - label: known variable recovered blind
    value: "OGLE-BLG-ECL-098452 (only testable one; 18 of 35 points partly saturated)"
    dim: "other 41 VSX objects in the field are saturated, flagged or off-detector in F146"
  - label: not listed in
    value: "SIMBAD (2″) · Gaia DR3 (1″) · AAVSO VSX (5″)"
    dim: "checked 2026-12-11/12 UTC with a canary on every query path · VVV: 12 of 15 detected as VIRAC2 sources, none in the VVV variable list (unverified: that list lacks the canary)"
  - label: data
    value: "Roman WFI program 1054 (CAR-910 Early GBTDS) · F146 · 35 × 66 s"
    dim: "2026-09-29 20:37 to 2026-09-30 01:38 UT · public commissioning data (AWS open data)"

viewer_data:
  export_pill: "15 IR variable candidates near the Galactic Centre · Roman WFI program 1054"
  plot:
    mode: time
    x_label: "Hours since 2026-09-29 20:38 UT (mid-exposure)"
    y_label: "Relative flux, Roman F146 (ensemble-calibrated)"
    y_ref: 1.0
    legend_pos: bottom-right
    series:
    - label: "Lead candidate 15817 · 35 exposures, PSF flux ± 1σ"
      color: "#2563eb"
      style: points
      points:
      - [0.0000, 1.09780, 0.00559]
      - [0.0228, 1.06362, 0.00541]
      - [0.0456, 1.08667, 0.00602]
      - [0.0684, 1.07792, 0.00536]
      - [0.0912, 1.07453, 0.00552]
      - [0.7843, 1.00000, 0.00824]
      - [0.8071, 0.98223, 0.00587]
      - [0.8299, 0.97869, 0.00573]
      - [0.8527, 0.98078, 0.00568]
      - [0.8755, 0.98650, 0.00564]
      - [1.5692, 0.93417, 0.00608]
      - [1.5920, 0.95182, 0.00560]
      - [1.6148, 0.95506, 0.00608]
      - [1.6376, 0.93265, 0.00585]
      - [1.6604, 0.90847, 0.00641]
      - [2.3548, 0.95821, 0.00570]
      - [2.3776, 0.93551, 0.00579]
      - [2.4003, 0.97283, 0.00660]
      - [2.4231, 0.92971, 0.00676]
      - [2.4459, 0.94786, 0.00588]
      - [3.1385, 0.97754, 0.00634]
      - [3.1613, 0.98841, 0.00561]
      - [3.1841, 0.99769, 0.00547]
      - [3.2069, 1.02037, 0.00543]
      - [3.2297, 1.02686, 0.00593]
      - [3.5666, 1.04901, 0.00579]
      - [3.5894, 1.05235, 0.00544]
      - [3.9225, 1.09492, 0.00578]
      - [3.9453, 1.07689, 0.00539]
      - [4.2775, 1.11565, 0.00582]
      - [4.3003, 1.12950, 0.00512]
      - [4.6301, 1.17093, 0.00550]
      - [4.6529, 1.18579, 0.00498]
      - [4.9841, 1.26315, 0.00597]
      - [5.0069, 1.18867, 0.00609]

reproduce:
  command: python3 findings/code/roman-1054-bulge-ir-variables/recompute.py
  files:
    - path: findings/code/roman-1054-bulge-ir-variables/recompute.py
      label: "Recomputes amplitude, von Neumann eta, and group-shuffle and point-shuffle controls per star (numpy + pandas)"
    - path: findings/code/roman-1054-bulge-ir-variables/lightcurves.csv
      label: "Light curves of the 15 candidates + canary: MJD start/mid, RA/Dec, PSF flux, calibrated mag, errors, saturation flag, pixel x/y"
    - path: findings/code/roman-1054-bulge-ir-variables/candidates.csv
      label: "Candidates: positions, amplitude, eta, shape, confidence, which pass only via the later-added rule"
    - path: findings/code/roman-1054-bulge-ir-variables/known_check_log.csv
      label: "Every catalog query with status (match / no-match / error / not-checked), radius and canary"
    - path: findings/code/roman-1054-bulge-ir-variables/virac2_scatter_comparison.csv
      label: "VIRAC2 long-term Ks scatter of each matched candidate vs same-Ks field stars within 4′ (24,975 stars)"
  repo: null
  data_inputs: "Public NASA Roman WFI program 1054 on the AWS open-data bucket: https://stpubdata.s3.amazonaws.com/roman/public/1054/L4/r01054020020010030??_000?_wfi01_f146_cat.parquet (35 per-exposure source catalogs); pixel checks from the matching L2 *_cal.asdf images"

credit:
  observed_by: "NASA Roman Space Telescope (WFI), commissioning program 1054, PI T. Barclay"
  measured_by: "STScI Roman pipeline L4 source catalogs (PSF photometry); pixel checks by the submitter"
  found_by: "Ruturaj Bhosale with a Claude (Anthropic) agent pipeline"

data:
  survey: "Roman Space Telescope WFI"
  release: "Public commissioning data, AWS s3://stpubdata/roman/public/1054 (files dated 2026-12-09)"
  usage_rules: "Public, non-proprietary"

known_check:
  date: "2026-12-12"
  sources: ["SIMBAD (2″)", "Gaia DR3 (1″)", "AAVSO VSX (5″)", "VVV via ESO TAP: VIRAC2, VVV_VAR_V2, MW_BULGE_PSFPHOT (1″)"]
  result: "No candidate matched SIMBAD, Gaia DR3 or VSX; each path returned the canary. VVV (via ESO TAP, 2026-12-12): 12 of 15 candidates have a VIRAC2 source within 0.5″ (Ks 15.7–17.2), so VVV detects them as stars, but none is in the VVV variable list (VVV_VAR_V2). That list also omits the in-field canary, so its non-matches are unverified. VIRAC2 long-term Ks scatter does not single the candidates out (median 59th percentile of same-Ks field stars; none ≥ 90th), but the known binary itself ranks only 82nd, so this test is inconclusive in either direction. A Gaia non-detection is expected: these stars are heavily reddened near the Galactic Centre. OGLE II/213 and Dong+2017 were also queried, but neither returned the in-field canary, so they are not counted. OGLE-IV bulge catalogs were not queried."

reported_to: "not yet"
---

## Evidence
- **The visit-group control (the main test).** The 35 exposures fall into 10 visit groups (5,5,5,5,5,2,2,2,2,2). Shuffling single points breaks those groups up and makes a control too easy to pass, so whole groups were permuted instead, with the order inside each group kept, 20 times over all 15,781 field stars. At the original cut (η < 0.838) about 12 random stars passed per permutation (range 5–17) against 19 real, **so that cut was too loose**. With the cut recalibrated to η < 0.390 (≤ 1 false positive per permutation), **16 real stars pass (these 15 plus the canary) against 1.0 expected (range 0–3)**. Two earlier candidates, 17469 and 12481, failed and were dropped. In 1,000 per-star group shuffles (`recompute.py`), at most 3.2% of shuffles beat any candidate's own η (that maximum is 12785).
- **Blind recovery of a known variable.** OGLE-BLG-ECL-098452 (P = 0.3397 d) is the only catalogued variable on this detector that can be tested. It is partly saturated in 18 of its 35 exposures and passes only in the tier that keeps those points. The pipeline found it without being told where it was: a 0.54 mag eclipse (5–95%) at 2.4 h. Its faintest group comes 80 min before the minimum predicted from the OGLE ephemeris, 12,697 cycles later. That is within the ±45 min gaps between groups plus the drift in the ephemeris, so it confirms the time stamps only to that level.
- **The pixels agree.** At each candidate's brightest and faintest exposure, I took aperture photometry straight from the L2 images, with radius 2 and 3 pixels and the median of a 6–10 pixel sky annulus subtracted. The pixel ratio matches the catalog ratio for every kept candidate (e.g. lead 1.33 vs 1.39; canary 1.62 vs 1.68). Star 20618 failed this test (1.04–1.09 vs 1.20) and was removed.
- **Not a dither or neighbour effect (checked by the pipeline's second, adversarial AI agent; not independent confirmation).** The 5-position dither (about ±2 px) repeats between the two observing blocks. After removing a time trend, 11 of the original 17 candidates have repeating residuals of 0.02 mag or less. Those with larger repeats were dropped (17469, 12481) or marked lower confidence (5974). For each candidate, the median light curve of similar-brightness stars within 20″ varies by only 0.01–0.02 mag. Correlation with individual neighbours never exceeds 0.47. No candidate stands out in its correlation with x/y position, FWHM, sharpness, background or fit quality.
- **Not a bad pixel.** No candidate has a data-quality flag other than "jump detected" in its central 5 × 5 pixels at either epoch, except one pixel (value 4096) on 17751 at faint epoch. Candidates are spread across the detector (x 108–3881, y 953–3961).
- **Positions are accurate.** 906 Gaia DR3 stars with G < 19, propagated to epoch 2026.75, match with a median offset of (+4, −17) mas and a robust scatter of 24 mas.
- **One correlation noted.** Most candidates (16 of 18 before cuts) look brighter in exposures where their catalog FWHM is larger (median r = −0.38). The known binary shows the same (−0.60), so this is most likely a side effect of the brightness change, not its cause.

## Measured
| star | RA (deg) | Dec (deg) | F146 inst. mag | Δmag (5–95%) | η | light curve in the 5.0 h window | confidence |
|---|---|---|---|---|---|---|---|
| 12718 | 266.644722 | -29.226361 | -11.365 | 0.248 | 0.086 | steady brightening over 5 h (0.26 mag) | normal |
| 16720 | 266.572750 | -29.249633 | -12.463 | 0.264 | 0.096 | steady fading over 5 h (0.26 mag) | normal |
| 22454 | 266.577703 | -29.154019 | -10.598 | 0.177 | 0.117 | steady fading over 5 h (0.18 mag) | normal |
| 20321 | 266.591163 | -29.171481 | -10.281 | 0.222 | 0.140 | steady fading over 5 h (0.24 mag) | lower (pixel ratio below catalog) |
| 20392 | 266.664256 | -29.217600 | -10.077 | 0.303 | 0.149 | 0.3 mag rise over 2.5 h, then flat | lower (pixel ratio below catalog) |
| 15817 | 266.675883 | -29.209017 | -11.022 | 0.263 | 0.151 | single dip (eclipse-like) inside the window | normal |
| 20271 | 266.651865 | -29.245238 | -11.309 | 0.264 | 0.161 | single dip (eclipse-like) inside the window | normal |
| 15081 | 266.542427 | -29.179858 | -11.949 | 0.333 | 0.184 | flat for ~2.5 h, then fading 0.3 mag | normal |
| 16744 | 266.657676 | -29.193222 | -11.010 | 0.295 | 0.186 | smooth 0.3 mag dip, minimum at ~2.4 h (eclipse-like or pulsation) | normal (brighter neighbour at 1.47" is itself flat) |
| 5974 | 266.592305 | -29.154062 | -12.275 | 0.280 | 0.222 | flat, then 0.25 mag drop starting ~3.5 h (possible eclipse ingress) | lower (passes only via the later-added range rule; 29 points; dither residuals repeat) |
| 24625 | 266.585021 | -29.209198 | -10.706 | 0.145 | 0.228 | fading 0.15 mag in steps over 5 h | normal |
| 18966 | 266.649152 | -29.226137 | -10.532 | 0.106 | 0.290 | 0.1 mag fade then partial recovery (shallow dip) | lower (equal-brightness neighbour at 0.88") |
| 11502 | 266.575058 | -29.222086 | -12.765 | 0.186 | 0.302 | single 0.19 mag brightening, peak at ~2.5 h | normal |
| 17751 | 266.556368 | -29.215067 | -12.185 | 0.145 | 0.322 | 0.17 mag rise over 3.5 h, then slight fall | normal |
| 12785 | 266.625890 | -29.226423 | -11.617 | 0.182 | 0.378 | short ~1 h dip of 0.17 mag at ~1.6 h (eclipse-like) | normal |

Instrumental magnitude is −2.5 log₁₀(PSF flux in the L2 calibrated units), with a per-exposure ensemble zero-point applied. Not yet converted to AB magnitudes. For scale, the canary is −13.63 on this system and I = 18.6 in OGLE.

## Inferred
Nothing physical is claimed. A 5-hour window cannot pin down periods longer than about 10 hours or separate eclipsing binaries from pulsators. The shapes in the table are descriptions only. 12785, 15817 and 16744 look eclipse-like.

## Confidence
**Computed:** the group-shuffle control predicts about 1 false positive among the 16 passes, so most, but probably not all, of these candidates are real. **Judgment:** that each candidate is a single star rather than a blend in this extremely crowded field. Four candidates are marked lower confidence:
- 20321 and 20392: their pixel ratios fall below their catalog ratios.
- 5974: passes only through the later-added range rule, has 29 points, and its dither residuals repeat.
- 18966: has an equal-brightness neighbour 0.88″ away.

## Left out
- **Dropped:** 20618 (failed the pixel test), and 17469 and 12481 (failed the group-shuffle cut, with dither-correlated residuals).
- **Rule changed after looking (disclosed).** The first rules required a median-based excess scatter above 2. That missed the known binary, because an eclipse affects only 5 of 35 points, so a 5–95% range excess above 2 was then also accepted. Stars that pass only through that later rule: 5974, 12785, 15081 (and the canary).
- **Control replaced after review (disclosed).** The first draft reported a point-by-point shuffle (0 hits). The pipeline's adversarial AI reviewer showed it was too lenient for grouped exposures, so the claim now rests on the visit-group shuffle.
- 41 VSX objects in the field could not be tested (saturated, flagged or off the detector).
- Only one of WFI's 18 detectors (WFI01) and one pointing were analysed.

## Open questions
- Program 1054 revisits other bulge pointings on 2026-09-15 and 2026-10-07/12/19 in other filters. Can those pin down periods and colours?
- Are any of these stars in the OGLE-IV bulge variable catalogs, which were not queried?
- Do the other 17 detectors of this pointing hold more candidates?

## Reproduce
`python3 findings/code/roman-1054-bulge-ir-variables/recompute.py` recomputes the statistics and both controls from `lightcurves.csv`. The full pipeline (catalog download, cross-match, controls, canaried known-object checks, pixel stamps) is in the submitter's `roman-agent` code.

## Corrections
