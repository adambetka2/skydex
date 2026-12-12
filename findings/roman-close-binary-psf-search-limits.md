---
id: roman-close-binary-psf-search-limits
name: 'Roman commissioning images: close-binary search from PSF shapes, and its limits'
short_description: 'PSF-shape search for unresolved close binaries in four Roman fields: no pixel-verified excess; limits stated'
claim: 'A search for unresolved close binaries (separations about 0.05 to 0.35 arcsec) using PSF ellipticity/sharpness excess in the Roman commissioning Level-4 catalogues, calibrated per detector, finds no pixel-verified excess above the matched-singles control rate. In 68 exposures across four dense fields (1,571,821 primary rows, 249,597 stars matched in at least three observations), the frozen catalogue cuts return 4,831 candidates against 4,726.9 ± 55 expected from PA-scrambled controls — an excess of about 2%, consistent with position-dependent instrumental anisotropy and crowding in no-dither time series. Pixel verification (single- versus two-PSF template fits) applied to the top-ranked 30 catalogue candidates passes 9, but the identical pixel pipeline passes 2 of 10 matched single-star controls, and Δchi²>50 occurs in 59% of candidate fits through template mismatch alone, so the fit criteria do not separate candidates from singles. The data are therefore consistent with instrumentals and crowding blends at the few-percent level of the catalogue candidate rate, and no close-binary candidate is claimed. Empirical shifted-star injections through the pixel fitter recover 43–58% at 0.08 arcsec separation, 70–85% at 0.11 arcsec and about 80–100% at 0.16 arcsec and above (flux ratio at least 0.25).'
claim_type: null-result
status: candidate
kind: close-binary-psf-search-limits
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  cutouts:
  - src: findings/assets/roman-close-binary-psf-search-limits/null_locus.png
    label: 'Left: distribution of the per-detector ellipticity-excess statistic z_e over 1,571,821 primary catalogue rows (red line at the frozen z_e=6 candidate threshold; the clipped bar at right is above 15). Right: median anisotropy amplitude |e_med| by detector, 0.008 to 0.030.'
  - src: findings/assets/roman-close-binary-psf-search-limits/bulge_passer_fit.png
    label: 'Pixel fit to a bulge catalogue candidate that passes the fit criteria (RA 268.4121, Dec -28.3558, separation 0.235 arcsec, ratio 0.80): data, single-PSF residuals, two-PSF residuals and the two-PSF model in program 1054 F146 detector wfi15. The field is crowded and the exposure series has a single roll and no dither, so a chance blend at this separation cannot be excluded.'
  - src: findings/assets/roman-close-binary-psf-search-limits/cosmos_passer_fit.png
    label: 'Pixel fit to the COSMOS catalogue candidate that passes (RA 149.8360, Dec +2.4605, separation 0.073 arcsec in this exposure, ratio 0.85, Δchi²=188): data, single-PSF residuals, two-PSF residuals and model in program 1049 F158 detector wfi07. The fitted separation is subpixel and inconsistent across exposures (0.042 arcsec and 0.000 arcsec in the other two), so this is not a credible binary.'
  crosshair: false
  fov_arcsec: null
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: null
  figure_caption: null
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman WFI program 1054
- Roman WFI program 1018
- Roman WFI program 1055
- Roman WFI program 1049
summary_rows:
- label: Searched
  value: 68 exposures, 4 fields, 18 detectors; 1,571,821 primary rows
  dim: 'AB 17.5–21.0, S/N>50, neighbour >1 arcsec; 249,597 stars matched in ≥3 observations'
- label: Catalogue candidates (frozen cuts)
  value: 4,831 real vs 4,726.9 ± 55 PA-scrambled
  dim: 'identity-scrambled 1,303; detector-frame 10,805; v1 (first locus): 4,799 vs 4,670.8'
- label: Pixel verification (ranked subset)
  value: 9 of 30 pass fit criteria; 2 of 10 control singles also pass
  dim: 'Δchi²>50 in 59% of candidate fits from template mismatch; 1 of 9 roll-degenerate'
- label: Injection recovery (flux ratio ≥0.25)
  value: '0.05″: 3–8%; 0.08″: 43–58%; 0.11″: 70–85%; ≥0.16″: 80–100%'
  dim: '840 empirical shifted-star trials through the pixel fitter; 0.08–0.35″ mean 0.833'
- label: Idealised upper limit (see caveat)
  value: '1.4×10⁻⁵ all fields; 9.5×10⁻⁴ COSMOS (0.08–0.35″)'
  dim: 'frozen Poisson formula; optimistic — pixel stage covered a ranked subset only'
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1054, 1018, 1055 and 1049; data processed and served by the Roman Science Operations Center at STScI (MAST). Known-object positions: Gaia DR3 and SIMBAD (Harvard mirror TAP).'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1054, 1018, 1055, 1049
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: No pixel-verified excess above the singles control rate; recovery ~50% at 0.08 arcsec, ~90% at ≥0.16 arcsec
  plot:
    mode: line
    x_label: Injected separation (arcsec)
    y_label: Fraction recovered by the pixel fitter (ratio ≥0.25, averaged)
    y_ref: 0.5
    series:
    - label: "Empirical injections (840 trials)"
      color: "#257de0"
      points:
      - [0.05, 0.058, 0.0]
      - [0.08, 0.517, 0.0]
      - [0.11, 0.783, 0.0]
      - [0.16, 0.908, 0.0]
      - [0.22, 0.950, 0.0]
      - [0.28, 0.950, 0.0]
      - [0.35, 0.892, 0.0]
reproduce:
  command: 'See run_all.sh in the attached code bundle; it lists every step in order and rebuilds the tables from the public bucket catalogues.'
  data_inputs: 'Public Roman bucket L4 source catalogues and L2 calibrated images (anonymous read-only, downloaded per exposure and deleted after use); Gaia DR3 TAP and SIMBAD Harvard TAP cone searches; the Skydex index in this repository'
---

## Evidence

The search uses the ellipticity, orientation, semimajor-axis and sharpness columns of the Roman Level-4 per-exposure source catalogues. For each exposure, detector and half-magnitude bin, a robust locus of the complex ellipticity e = ellipticity·exp(2i·PA) was measured from isolated bright stars (AB 17.5–21.0, S/N>50, nearest catalogue neighbour beyond 1 arcsec, not flagged extended); a star's excess is its deviation from that locus. A catalogue candidate must show excess z_e>6 with |Δe|>0.12 in at least three exposures of the same field, a semimajor-axis excess, and a consistent sky position angle across those exposures. Fields are the bulge time series (program 1054, F146), the LMC time series (program 1018, F146), M13 (program 1055, F146; two epochs with rolls differing by 33°) and COSMOS (program 1049, F062+F158 mosaic). No catalogue flag was used as a cut: the cost was measured instead, following the lesson from the transient search. The OTHER_BAD_PIXEL image flag (bit 30) is carried by 3.54% of primary rows, and only 15.4% of primary rows have image_flags=0 at all, so flag-based rejection would have discarded most of the sample for no measured benefit. The attached figure shows the excess distribution (7.8% of all primary rows exceed z_e>6 — already far above Gaussian expectations, indicating a genuinely elongated subpopulation of blends, galaxies and systematics) and the per-detector anisotropy amplitudes, 0.008 to 0.030.

## Measured

- **Catalogue stage, real against controls.** The frozen v1 locus (per exposure-detector-magbin) gave 4,799 candidates against a PA-scrambled mean of 4,670.8 (20 scrambles). A dated v2 amendment (per-detector-quadrant locus, same thresholds) gave 4,831 real candidates — 1054: 3,654 of 155,787 matched stars; 1018: 578 of 72,189; 1055: 531 of 17,849; 1049: 68 of 3,772 — against PA-scrambled 4,726.9 ± 55 (10 scrambles; counts 4,641–4,846), identity-scrambled 1,303 (3 scrambles; measurements permuted between stars, which destroys per-star persistence) and a detector-frame count of 10,805. The small excess over PA scramble (~104 candidates, ~2%) shows that per-star elongation persists (identity scramble), but most of that persistence is detector-frame (the detector-frame count is more than double the sky-frame count) and is consistent with position-dependent aberrations repeated at the same pixels in no-dither series plus faint crowding neighbours below the catalogue limit.
- **Pixel stage on a ranked subset.** The top 30 catalogue candidates by excess (6 per dense field, 12 in COSMOS) were each fit in up to three exposures with an empirical template built from neighbouring bright singles on the same detector (single-PSF versus two-PSF fits). Nine pass the frozen fit criteria (Δchi²>50, separation 0.04–0.40 arcsec, flux ratio 0.15–1.0, consistent PA). They fall into three groups: six with subpixel separations of 0.06–0.10 arcsec (two in the LMC, one in COSMOS, three in M13), whose fitted separations are often inconsistent between exposures (for example the COSMOS passer fits 0.042, 0.000 and 0.073 arcsec in its three exposures); and three bulge stars at 0.21–0.29 arcsec from a single-roll, no-dither series, where a chance blend at that separation is expected for thousands of stars (see the attached figure). One of the nine is roll-degenerate (fitted PA within 30° of the detector locus PA at essentially zero roll range). The latent-image (persistence) test was run on all nine: 68 predecessor-exposure pairs are clean in the relevant sense — every passer is present from the first exposure of its series, so a latent image of a saturated predecessor star cannot explain the persistent sources.
- **Singles control through the identical pixel pipeline.** Matched bright isolated singles (catalogue excess z_e<2 in all exposures) were fit with the same code and criteria: 2 of 10 distinct control singles pass all pixel criteria (both in the crowded LMC field), and Δchi²>50 occurs in 47% of control fits versus 59% of candidate fits, because template mismatch alone produces large Δchi² for bright stars. The 9-of-30 candidate pass rate therefore does not separate the ranked candidates from singles (Fisher comparison is not significant at these counts).
- **Known-object checks on the nine passers** (2026-12-12): the Skydex index (10 arcsec) returns no binary entry at any passer position (two M13 passers lie 7.9–9.1 arcsec from rows of the M13 short-brightening limits entry, unrelated table positions); Gaia DR3 cone searches (control cone returning 5 sources) find Gaia sources at all nine positions; SIMBAD (Harvard TAP) returns named cluster/catalogue objects for five passers (including COSMOS2015 766628 for the COSMOS passer) and nothing within 10 arcsec for the bulge trio and one M13 star — the SIMBAD control cone itself returned zero rows, so those four empties are weak evidence and are recorded as checked with that caveat in the attached tables.

## Inferred

An unresolved companion at 0.16–0.35 arcsec with flux ratio at least 0.25 would usually (80–100% in injections) produce a pixel-fit signature of the kind used here, and at 0.11 arcsec in 70–85% of trials (840 empirical shifted-star trials; one early chunk that reused the fitting template as the injection truth was discarded and is archived separately in the project repository, not bundled). At 0.05 arcsec (below half a pixel) recovery is only 3–8%, so this search has essentially no sensitivity there. The catalogue stage would flag such a companion only if it also survived the isolation cuts (nearest catalogue neighbour >1 arcsec, not flagged extended): companions the pipeline already deblends or flags extended are blind spots of this search, and are excluded from the sensitivity statement. Given the controls, the measured candidate excess is attributed to instrumental anisotropy that repeats at fixed detector pixels and to crowding blends, not to a population of close binaries.

## Confidence

The headline statement — no pixel-verified excess above the singles control rate among the top-ranked candidates, with the data consistent with instrumentals/crowding at the few-percent level of the catalogue candidate rate — rests on three independent controls (PA scramble, identity scramble, matched singles through the pixel fitter) that agree. Confidence in the injection recovery fractions is moderate: injections use real single-star stamps (with their noise and occasional blends) on real background stamps, which is conservative for the fit criteria but does not capture colour-dependent PSF differences between an arbitrary binary's components. For reference only, the frozen Poisson formula 3/(N·ε) with ε=0.833 (mean recovery, 0.08–0.35 arcsec) gives 1.4×10⁻⁵ over all 249,597 matched stars and 9.5×10⁻⁴ for COSMOS alone; these figures are idealised and optimistic because pixel verification covered only the ranked subset of 30 and catalogue-stage efficiency was not directly measured, and they should not be quoted without that caveat.

## Left out

- The remaining 4,801 catalogue candidates were **not** pixel-checked; only the top 30 by ellipticity excess were. No statement is made about any individual unchecked candidate.
- Companions already deblended by the pipeline (nearest neighbour within 1 arcsec) or flagged extended by the catalogue pipeline are outside the search by construction.
- Separations below ~0.08 arcsec (recovery <~50%, and <10% at 0.05 arcsec) and flux ratios below 0.25 are not constrained.
- Known-object checks are 10-arcsec cones in Gaia DR3 and SIMBAD only (with the weak SIMBAD control caveat above); no literature binary catalogue was searched object-by-object.
- The latent-image test applies to the nine passers; it does not certify the unchecked catalogue candidates.

## Open questions

- A position-dependent (not just per-detector) PSF locus from the Roman ePSF models, applied at catalogue level, might reduce the instrumental candidate rate enough to make a catalogue-level excess measurable; that recalibration was not attempted here because the frozen v2 locus already failed its controls.
- Pixel verification of all catalogue candidates in the sparse COSMOS field (68 candidates) would tighten the COSMOS limit and test whether any passer survives with consistent separation across filters; the COSMOS passer examined here does not.
- Whether any of the nine fit-passing stars is a physical pair cannot be decided from these data; the bulge three are exactly at the separation and density where chance blends dominate, and the subpixel six are in the regime where template mismatch mimics companions in the control sample as well.

## Reproduce

The attached code bundle contains the exposure selection, catalogue fetch/extraction, the v1 and v2 analysis (null locus, matching, frozen cuts, PA/identity/detector-frame controls), the pixel fitter and ranked-subset verification, the matched-singles pixel control, the roll-degeneracy and latent-image checks, the known-object checks, the injection script, the figure scripts and the summary/table builders, plus the dated rules file with both amendments. `run_all.sh` lists the commands in order (each step gated on machine load in the original environment). L2 images are not bundled; the pixel scripts download only the needed exposure-detectors from the public bucket and delete them after use. Output tables for every number in this entry are concatenated in the attached `tables.txt`.
