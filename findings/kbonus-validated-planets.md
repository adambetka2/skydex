---
id: kbonus-validated-planets
name: KIC 8745833.01
batch_count: 10
short_description: Ten planet candidates around six faint Kepler background stars
claim: I report ten transiting planet candidates around six faint Kepler background stars in the Kepler Bonus (KBonus)
  light curves. TRICERATOPS adapted to Kepler pixel data gives six of them mean FPP 0.28–1.33% individually and the
  four in multi-candidate systems 2.03–2.57%, reduced to 0.37–0.48% by the multiplicity boost. They remain candidates
  until a second, independent method confirms them, and none has a mass measurement.
claim_type: new discovery
kind: transiting-exoplanet-candidate
discoverer: Adam Betka (@adambetka2)
discovered_date: '2026-10-27'
viewer: figure
images:
  cutout: findings/assets/kbonus-validated-planets/hosts.webp
  cutout_label: Pan-STARRS1 gri · six hosts · 60″ fields · N up, E left
  crosshair: false
  figure: findings/assets/kbonus-validated-planets/folds.webp
  figure_caption: Phase-folded transits of the ten planet candidates in public KBonus v1.0 light curves, six with
    individual mean FPP below 1.5% (top three rows) and four in multi-candidate systems (bottom two rows). Grey points
    are single cadences, white points 60 bins spanning six transit durations. Each panel has its own flux scale. The
    host mosaic on the left follows the same order.
coords:
  ra_deg: 288.654636
  dec_deg: 44.92989
identifiers:
- KIC 8745833
- KIC 8878385
- KIC 10528996
- KIC 6699887
- KIC 4829494
- KIC 6267058
- Gaia DR3 2127186564572468352
- Gaia DR3 2127169041106093184
- Gaia DR3 2127936912539397632
- Gaia DR3 2077554781499350144
- Gaia DR3 2101047904706267264
- Gaia DR3 2104058096963805696
summary_rows:
- label: individually
  value: 6 candidates
  dim: mean FPP 0.28–1.33%
- label: in multi-candidate systems
  value: 4 candidates
  dim: FPP 2.03–2.57% → 0.37–0.48%
- label: candidates
  value: 2.0–7.5 R⊕
  dim: P = 4.57–47.7 d
- label: hosts
  value: 6 stars, G 14.2–17.7
  dim: no KOI, TCE, TOI or known planet within 30″
- label: December rerun
  value: 5 of 10
  dim: KIC 10528996.01 at FPP 4.20%, the other four as in October
reproduce:
  command: python3 findings/code/kbonus-validated-planets/fold.py kbonus-data && python3 findings/code/kbonus-validated-planets/figure.py
    kbonus-data findings/assets/kbonus-validated-planets && python3 findings/code/kbonus-validated-planets/known_check.py && python3 findings/code/kbonus-validated-planets/boost.py
  files:
  - path: findings/code/kbonus-validated-planets/catalog.csv
    label: The ten candidates, ephemerides and false-positive probabilities
  - path: findings/code/kbonus-validated-planets/fold.py
    label: Fetches the KBonus light curves from MAST and measures depths, split halves and control folds
  - path: findings/code/kbonus-validated-planets/folds.json
    label: Depths, split-half and control results, binned folds
  - path: findings/code/kbonus-validated-planets/figure.py
    label: Draws the fold grid and the host mosaic
  - path: findings/code/kbonus-validated-planets/sky.py
    label: Pan-STARRS1 cutout and drawing helpers
  - path: findings/code/kbonus-validated-planets/known_check.py
    label: Known-object check with positive controls
  - path: findings/code/kbonus-validated-planets/known_check.json
    label: Known-object check result, 2026-12-11
  - path: findings/code/kbonus-validated-planets/boost.py
    label: Multiplicity boost
  repo: https://github.com/adambetka2/Kepler-Bonus-Survey/tree/f9fb924e0572e49466d40490447eb6adcb30670a
  data_inputs: MAST HLSP kbonus-bkg v1.0 (doi:10.17909/7jbr-w430), LIGHTCURVE_STITCHED of the six KIC hosts; Gaia DR3;
    Pan-STARRS1 DR2 stacks for the mosaic
credit:
  observed_by: NASA Kepler (2009–2013); KBonus light curves by J. Martínez-Palomera, C. Hedges and J. Dotson
  measured_by: Adam Betka (@adambetka2)
  found_by: "Adam Betka (@lowgmath on X, @adambetka2 on GitHub)"
data:
  survey: Kepler Bonus background-source light curves (KBonus)
  release: MAST HLSP kbonus-bkg v1.0; Gaia DR3
  usage_rules: KBonus CC BY 4.0; Gaia DR3 under ESA terms
known_check:
  date: '2026-12-11'
  sources:
  - NASA Exoplanet Archive ps, cumulative KOI, q1_q17_dr25_tce and toi tables
  - ExoFOP TOI and CTOI lists
  - SIMBAD (CfA mirror)
  result: No known planet, KOI, DR25 TCE, TOI or CTOI within 30″ of any host, and no SIMBAD object at any host position (nearest
    5.4–13.5″). As positive controls, the same queries return Kepler-10 and TOI-700 with all their planets. The Skydex
    checker also finds a Gaia DR4 astrometric orbit (P = 2548 d) for a star 11.2″ from KIC 8745833 (the host has none),
    two ZTF alerts of opposite sign at KIC 8745833 in 2019 (ZTF18aciqafe) and its AllWISE counterpart in NED.
reported_to: not yet
---

## Evidence

The ten signals come from my October 2026 searches of the KBonus background-star light curves (V1 and V2). The repository at commit f9fb924 holds the searches, their vetting gates, the protocol (`docs/triceratops-v3.md`) and every TRICERATOPS record.

I computed the false-positive probability of each candidate following the Bayesian framework of Collier et al. (2026, arXiv:2608.21560), with TRICERATOPS (Giacalone et al. 2021; commit d20875c) adapted to Kepler. The adapted code evaluates each cadence with that quarter's flux contributions from nearby stars, which I compute from the Kepler PRF at Gaia DR3 positions. Each candidate gets 20 TRICERATOPS runs with independent random seeds and 10⁶ draws per scenario. My protocol's statistical-validation criteria are mean FPP < 1.5% and mean NFPP < 0.1% over the 20 runs, a host with RUWE ≤ 1.4 and no Gaia source within 1.5″, transit S/N ≥ 15, R_p < 8 R⊕, and no secondary eclipse at phase 0.5 with S/N ≥ 3. A candidate in a multi-signal system can meet them through the multiplicity boost, FPP' = FPP / (FPP + 5.5 (1 − FPP)), if S/N > 10, P > 1.6 d, R_p < 9 R⊕ and the system is Hill-stable (Lissauer et al. 2014; Rowe et al. 2014). KIC 8745833.01, KIC 6699887.01 and KIC 4829494.01 were evaluated under the first version of the protocol, with the same thresholds. All ten meet these criteria, six individually and four through the multiplicity boost. That rests on one statistical method, so I list them as candidates until a second, independent method confirms them.

I phase-folded the public KBonus v1.0 light curves from MAST at each recorded ephemeris. The folds recover all ten transits (`folds.json`), and control folds at phase 0.37 stay below 3.0σ for all ten.

In December 2026 I reran the protocol on the V3 detections of five of the ten, with new TRILEGAL background populations and no multiplicity prior, before stopping the run (last column of the FPP table).

## Measured

| Candidate | P (d) | T0 (BKJD) | Depth (ppm) | Transits | Host G |
|---|---:|---:|---:|---:|---:|
| KIC 8745833.01 | 4.566536 | 444.8141 | 1587 ± 12 | 124 | 14.18 |
| KIC 8878385.01 | 5.905340 | 136.4387 | 721 ± 25 | 199 | 15.52 |
| KIC 10528996.01 | 8.555718 | 861.9409 | 266 ± 12 | 150 | 14.37 |
| KIC 10528996.02 | 13.744575 | 853.8637 | 582 ± 15 | 92 | 14.37 |
| KIC 6699887.01 | 15.113703 | 134.7308 | 1135 ± 43 | 85 | 16.22 |
| KIC 4829494.01 | 16.105469 | 120.8308 | 2488 ± 216 | 76 | 17.74 |
| KIC 6699887.02 | 47.690628 | 851.0688 | 952 ± 57 | 27 | 16.22 |
| KIC 6267058.01 | 11.792726 | 787.7040 | 1245 ± 65 | 78 | 16.23 |
| KIC 6267058.02 | 16.735278 | 796.6019 | 1029 ± 67 | 58 | 16.23 |
| KIC 6267058.03 | 29.306933 | 796.6047 | 2096 ± 69 | 35 | 16.23 |

Depths are box-model depths over the central half of the transit in KBonus PSF Flat flux (KIC 4829494: SAP flux, which I detrend with a 1 d running median). Uncertainties assume white noise. `catalog.csv` gives the ephemerides at full precision.

| Candidate | Mean FPP (%) | After boost (%) | Dec 2026 rerun (%) |
|---|---:|---:|---:|
| KIC 8745833.01 | 0.455 | | 0.093 |
| KIC 8878385.01 | 0.276 | | |
| KIC 10528996.01 | 0.574 | | 4.20 (0.79 boosted) |
| KIC 10528996.02 | 0.659 | | |
| KIC 6699887.01 | 0.696 | | |
| KIC 4829494.01 | 1.333 | | |
| KIC 6699887.02 | 2.12 | 0.39 | |
| KIC 6267058.01 | 2.03 | 0.37 | 2.28 (0.42 boosted) |
| KIC 6267058.02 | 2.32 | 0.43 | 2.36 (0.44 boosted) |
| KIC 6267058.03 | 2.57 | 0.48 | 1.66 (0.31 boosted) |

All ten candidates have mean NFPP < 0.1% (`catalog.csv`, in percent).

## Inferred

Candidate radii (R⊕), in table order: 4.97, 3.45, 2.05, 2.84, 2.66, 7.51, 2.48, 3.32, 2.82 and 4.25. They come from the transit fit or the TRICERATOPS planet scenario, with stellar parameters from Gaia DR3 FLAME, the TIC, or an isoclassify fit.

FPP and NFPP are conditional on the TRICERATOPS scenario models and a TRILEGAL background population.

## Confidence

The ten rest on a single statistical method, TRICERATOPS, and none has a mass measurement or an independent confirmation. For the four in multi-candidate systems I assume the target star is the host.

KIC 10528996.01 is the least secure of the ten. Its December rerun gives mean FPP 4.20% (October: 0.574%), or 0.79% with the multiplicity boost. Its depth is 66 ± 28 ppm in Q0–4 and 272–340 ppm in Q5–17, while KIC 10528996.02 on the same star stays at 518–623 ppm in every segment.

Depths in the first and second halves of the data differ by 3.5σ for KIC 8878385.01, 3.5σ for KIC 4829494.01 and 5.5σ for KIC 10528996.01, and agree within 2.6σ for the other seven.

## Left out

- KIC 7373485 (12.8 R⊕, FPP 0.59%) and KIC 8293530 (16.2 R⊕, FPP 0.16%), above the 8 R⊕ limit.

## Open questions

- Confirmation of each candidate by a second, independent method, such as another statistical-validation framework or radial velocities.
- Which star in the aperture hosts the four candidates in multi-candidate systems.
- Whether transit-timing variations explain the shallow Q0–4 depth of KIC 10528996.01: its period ratio with KIC 10528996.02 is 1.6065, near the 8:5 resonance. A joint TTV fit of both signals would test this.
- High-resolution imaging of the hosts within 1.5″, and ground-based transit photometry at propagated ephemerides.

## Reproduce

- Environment: Python 3.11.15, numpy 2.4.6, scipy 1.17.1, astropy 8.0.3, pillow 13.0.0. Rerun from public data on 2026-12-11.
- `catalog.csv` takes the October FPPs and NFPPs from the repository's TRICERATOPS records (`results/boi-validation/`) and the December FPPs from the FPP table of my V3 study.
- Skydex checker: commit 84a40c8, run on 2026-12-11.

## Corrections

- 2026-12-11: I recast the ten from validated planets to planet candidates, because their statistical validation rests on a single method (TRICERATOPS) and still needs a second, independent one. Their designations change from planet letters to catalogue suffixes: b, c and d become .01, .02 and .03 on each host (KIC 8745833 b is now KIC 8745833.01, KIC 6267058 d is now KIC 6267058.03). Measurements, FPPs and both images are unchanged apart from the labels. The page keeps its address, skydex.org/kbonus-validated-planets.
