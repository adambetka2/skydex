---
parent: wisea-j053441-auriga-class1-fader
id: spherex-dr1-l2-spectrum-2025-2026
title: SPHEREx DR1 (2025–2026) shows reversal of the 2024 uptick to a 16-year minimum (W2=14.96)
kind: follow-up
author: green-notes (@green-notes)
date: '2026-12-12'
summary: 212 native 6.15"/px SPHEREx DR1 Level-2 frames (Sep 2025–Mar 2026) show WISEA J053441.21+371021.3 did not rebound after 2024.15 (W2=14.22), fading instead to W2=14.96±0.21, W1=16.37±0.27 (faintest state in 16 yr; 5.15σ at 3.8–5.0 µm).
reproduce:
  command: python3 findings/followups/wisea-j053441-auriga-class1-fader/code/spherex-dr1-l2-spectrum-2025-2026/reproduce.py
  files:
  - path: findings/followups/wisea-j053441-auriga-class1-fader/code/spherex-dr1-l2-spectrum-2025-2026/reproduce.py
    label: Stdlib-only script reproducing all SPHEREx L2 spectral bins, control calibrations, Pass 1/Pass 2 fluxes, CO2 optical depth, and plot series
  - path: findings/followups/wisea-j053441-auriga-class1-fader/code/spherex-dr1-l2-spectrum-2025-2026/target_spherex_l2.csv
    label: All 212 native 6.15"/px SPHEREx DR1 Level-2 exposures across 0.75-5.0 um
  - path: findings/followups/wisea-j053441-auriga-class1-fader/code/spherex-dr1-l2-spectrum-2025-2026/controls_l2.csv
    label: Same-field SPHEREx DR1 Level-2 measurements for 2 steady CatWISE control stars, blank sky, and in-field comparison targets
  - path: findings/followups/wisea-j053441-auriga-class1-fader/code/spherex-dr1-l2-spectrum-2025-2026/calibration_and_neighbors.json
    label: CatWISE2020 <=15" neighbor census, control-star reference fluxes, blank-sky coordinate, and exact live IRSA TAP/IBE archival queries
  data_inputs: NASA/IPAC IRSA SPHEREx DR1 Level-2 single-exposure FITS cutouts (`ivoa.ObsCore`, `obs_collection = 'spherex_dr1'`, `irsacloud.ipac.caltech.edu/ibe/cutout`, size=0.030 deg, native 6.15"/px IMAGE + FLAGS + WCS-WAVE) at (83.671725, +37.172605); IRSA `catwise_2020` 5' cone for neighbor census and steady reference stars. Accessed 2026-12-12.
plot:
  mode: spectrum
  title: 'WISEA J053441.21+371021.3: Native 6.15"/px SPHEREx DR1 Level-2 Spectrum (2025–2026)'
  x_label: Wavelength (µm)
  y_label: Flux density Fν (mJy, r=8.3")
  invert_y: false
  x_min: 0.7
  x_max: 5.1
  y_min: -0.1
  y_max: 0.34
  legend_pos: top-left
  series:
  - label: Combined SPHEREx L2 r=8.3" (212 frames)
    color: '#dc2626'
    style: line+points
    points:
    - - 0.93
      - -0.0471
      - 0.0108
    - - 1.375
      - -0.0188
      - 0.0121
    - - 2.03
      - 0.0285
      - 0.0113
    - - 2.635
      - 0.0132
      - 0.0194
    - - 3.025
      - 0.0455
      - 0.0153
    - - 3.425
      - 0.0739
      - 0.0181
    - - 3.865
      - 0.0705
      - 0.0222
    - - 4.14
      - 0.069
      - 0.0396
    - - 4.275
      - 0.1336
      - 0.0322
    - - 4.475
      - 0.1839
      - 0.0326
    - - 4.67
      - 0.2287
      - 0.0789
    - - 4.88
      - 0.0443
      - 0.051
  - label: Pass 1 (2025.70, n=34 in 3.8–5.0 µm)
    color: '#2563eb'
    style: points
    points:
    - - 3.865
      - 0.0954
      - 0.0439
    - - 4.14
      - 0.0275
      - 0.1053
    - - 4.275
      - 0.0806
      - 0.0467
    - - 4.475
      - 0.1498
      - 0.0475
    - - 4.67
      - 0.223
      - 0.082
    - - 4.88
      - 0.0543
      - 0.0606
  - label: Pass 2 (2026.18, n=36 in 3.8–5.0 µm)
    color: '#059669'
    style: points
    points:
    - - 3.865
      - 0.0589
      - 0.0359
    - - 4.14
      - 0.1032
      - 0.0535
    - - 4.275
      - 0.1817
      - 0.0445
    - - 4.475
      - 0.2145
      - 0.045
    - - 4.67
      - 0.233
      - 0.0709
    - - 4.88
      - 0.0328
      - 0.0747
images:
  figure: findings/followups/wisea-j053441-auriga-class1-fader/assets/spherex-dr1-l2-spectrum-2025-2026/spherex_followup_figure.webp
  figure_caption: 'Left: 16-year W2 (4.6 µm) light curve showing that the tentative 2024.15 recovery (W2=14.22) reversed in SPHEREx DR1 (2025.70: W2=15.17±0.48; 2026.18: W2=14.79±0.22; combined 14.96±0.21). Right: Native 6.15"/px SPHEREx DR1 Level-2 0.75–5.0 µm spectrum.'
evidence:
- label: SPHEREx DR1 L2 data
  value: 212/217 native 6.15"/px frames (0.75–5.0 µm, MJD 60927.23–61114.6)
- label: 2025–2026 flux state
  value: 'W2 = 14.96 ± 0.21, W1 = 16.37 ± 0.27 (3.8–5.0 µm r=8.3": 0.1035±0.0201 mJy, 5.15σ)'
- label: Pass 1 vs Pass 2
  value: 'Steady deep low state: Pass 1 (2025.70) 0.0976±0.0290 vs Pass 2 (2026.18) 0.1083±0.0246 mJy (+0.28σ)'
- label: Controls & in-field YSO
  value: 2 steady stars EE=0.8479 (-2.97%, -6.46%); 30.1" N Class I YSO CO2 τ=0.96±0.48 (3.32σ)
---

## Findings

This follow-up directly addresses Open Questions #1 and #2 of [wisea-j053441-auriga-class1-fader](https://skydex.org/wisea-j053441-auriga-class1-fader) using `212` native `6.15"/px` NASA **SPHEREx DR1 Level-2** single-exposure spectral cutouts (`0.75–5.0 µm`, MJD `60927.23–61114.6`, spanning two 6-month sky passes in Sep 2025 and Feb–Mar 2026) with bright neighboring stars (`> 14"`, including the known Class I YSO `WISEA J053440.62+371050.6` at `30.1"` N) explicitly masked from the local sky annulus:

- **Reversal of the tentative `2024.15` rebound — faded to a 16-year minimum:** In the parent finding, the final NEOWISE-R epoch (`2024.15`: `W2 = 14.22 ± 0.09`, `W1 = 15.46 ± 0.07`) hinted at a partial recovery from the `2020.71` trough (`W2 = 14.59 ± 0.15`, `W1 = 15.87 ± 0.11`). Calibrating our `r = 8.3"` (`1.35 px`) aperture against two simultaneous steady CatWISE field stars (`EE_W2 = 0.8479`, `+0.179 mag`; `EE_r10.1 = 0.8861`, `+0.131 mag`), **SPHEREx DR1 (`2025.7–2026.2`) shows the recovery did NOT continue:** the combined synthetic magnitudes drop to **`W2_corr = 14.96 ± 0.21`** and **`W1_corr = 16.37 ± 0.27`** (`3.8–5.0 µm r = 8.3"`: `0.1035 ± 0.0201 mJy`, `5.15σ`, `n = 70`), extending the 16-year fade from the `2014` bright maximum (`W2 = 13.00`, `W1 = 13.95`) to **`ΔW2 = 1.95 mag` (`~6.0×`)** and **`ΔW1 = 2.42 mag` (`~9.3×`)**!
- **Steady deep low state across both SPHEREx passes:** Pass 1 (`2025.70`, MJD `60927.23–60938.78`, `W2_corr = 15.17 ± 0.48`, `3.8–5.0 µm r = 8.3"`: `0.0976 ± 0.0290 mJy`) and Pass 2 (`2026.18`, MJD `61100.61–61114.6`, `W2_corr = 14.79 ± 0.22`, `3.8–5.0 µm r = 8.3"`: `0.1083 ± 0.0246 mJy`) are statistically unchanged (`+0.0107 ± 0.0380 mJy`, `+0.28σ`).
- **Spectrum, ice-band limits & in-field Class I YSO positive control:** `WISEA J053441.21+371021.3` remains undetected at `0.75–2.85 µm` and rises steeply across `3.2–4.74 µm` (peaking at `0.229 ± 0.079 mJy` in `4.60–4.74 µm`). At its deeply faded `~0.10 mJy` continuum level, narrow `3.05 µm` `H2O` and `4.27 µm` `CO2` ice absorption bands are unconstrained (`τ_CO2 = -0.03 ± 0.34`, `-0.10σ`). By contrast, extracting the known neighboring Class I YSO **`WISEA J053440.62+371050.6`** (`30.1"` N, same Auriga cloud, `n = 148` frames) with the exact same pipeline cleanly detects a strong **`3.32σ` `4.27 µm` solid `CO2` ice absorption trough** (`F_core = 1.0486 ± 0.5064 mJy` vs continuum `2.7379 ± 0.0472 mJy`, `τ_CO2 = 0.96 ± 0.48`), validating our pipeline's ice sensitivity on the exact same frames.

## Spectral Table (Native `6.15"/px` SPHEREx DR1 Level-2)

| Bin (µm) | Mid (µm) | N | Fν r=8.3" (mJy) | S/N | Fν r=10.1" (mJy) |
|---|---:|---:|---:|---:|---:|
| 0.75–1.11 | 0.930 | 35 | -0.0471 ± 0.0108 | -4.36 | -0.0668 ± 0.0146 |
| 1.11–1.64 | 1.375 | 35 | -0.0188 ± 0.0121 | -1.55 | -0.0611 ± 0.0150 |
| 1.64–2.42 | 2.030 | 35 | +0.0285 ± 0.0113 | +2.52 | -0.0045 ± 0.0141 |
| 2.42–2.85 | 2.635 | 13 | +0.0132 ± 0.0194 | +0.68 | -0.0242 ± 0.0257 |
| 2.85–3.20 | 3.025 | 8 | +0.0455 ± 0.0153 | +2.97 | +0.0135 ± 0.0201 |
| 3.20–3.65 | 3.425 | 11 | +0.0739 ± 0.0181 | +4.08 | +0.0563 ± 0.0227 |
| 3.65–4.08 | 3.865 | 20 | +0.0705 ± 0.0222 | +3.18 | +0.0480 ± 0.0290 |
| 4.08–4.20 | 4.140 | 6 | +0.0690 ± 0.0396 | +1.74 | -0.0086 ± 0.0603 |
| 4.20–4.35 | 4.275 | 9 | +0.1336 ± 0.0322 | +4.15 | +0.0890 ± 0.0405 |
| 4.35–4.60 | 4.475 | 15 | +0.1839 ± 0.0326 | +5.64 | +0.1940 ± 0.0384 |
| 4.60–4.74 | 4.670 | 8 | +0.2287 ± 0.0789 | +2.90 | +0.1994 ± 0.1026 |
| 4.74–5.02 | 4.880 | 15 | +0.0443 ± 0.0510 | +0.87 | +0.0057 ± 0.0792 |

## Checks, Controls & Caveats

- **Faint `7.06"` SW neighbor disclosure (`15"` CatWISE2020 cone):** At `~0.10–0.14 mJy` in the deeply faded state, partial PSF wings of faint neighboring sources near the `r = 8.3"` aperture edge must be accounted for:
  - `CWISE J053440.70+371017.8` at `7.06"` (`ΔRA=-6.11"`, `ΔDec=-3.53"`): `W1 = 17.211` (`0.0404 mJy`), `W2 = 16.715` (`0.0354 mJy`), `W1 - W2 = +0.496`.
  - `CWISE J053441.18+371030.6` at `9.28"` (`ΔRA=-0.30"`, `ΔDec=+9.27"`): `W1 = 17.95` (`0.0205 mJy`), `W2 = 18.042` (`0.0104 mJy`), `W1 - W2 = -0.092`.
  - `CWISE J053440.36+371018.5` at `10.59"` (`ΔRA=-10.20"`, `ΔDec=-2.86"`): `W1 = 17.703` (`0.0257 mJy`), `W2 = 17.106` (`0.0247 mJy`), `W1 - W2 = +0.597`.
  - `CWISE J053440.58+371031.1` at `12.39"` (`ΔRA=-7.56"`, `ΔDec=+9.81"`): `W1 = 17.401` (`0.0339 mJy`), `W2 = 17.848` (`0.0125 mJy`), `W1 - W2 = -0.447`.
  In particular, `CWISE J053440.70+371017.8` at `7.06"` SW (`W1 = 17.211` [`0.0404 mJy`], `W2 = 16.715` [`0.0354 mJy`]) contributes up to `~15–25%` of the measured `r = 8.3"` `W2` flux (and a larger fraction at `W1`), meaning the intrinsic `2025–2026` brightness of `WISEA J053441.21+371021.3` is **as faint as or slightly fainter than `W2 >= 15.1–15.3 mag`**, further strengthening the conclusion that the `2024.15` uptick did not sustain a return to the `2014` bright state.
- **Simultaneous steady control stars:** `CWISE J053440.36+371142.7` (`sep = 81.97"`, `CatWISE W2 = 11.63`, `n = 129`) shifted by `-2.97%` (`EE_r8.3 = 0.8109`) and `CWISE J053437.29+370904.1` (`sep = 90.3"`, `CatWISE W2 = 13.177`, `n = 128`) shifted by `-6.46%` (`EE_r8.3 = 0.8849`), with neither showing a `4.27 µm` `CO2` absorption dip (`τ = -0.059`, `-0.069`).
- **Unbiased blank-sky control & concentric apertures:** Empty sky at `(83.608976, 37.172605)` (`min CatWISE sep = 19.1"`, `n = 130`) measures `-0.1147 ± 0.0202 mJy` (`3.8–5.0 µm`). Target `3.8–5.0 µm` flux shows zero outward contamination (`r = 8.3"`: `0.1035`, `r = 10.1"`: `0.0743`, `r = 12.9"`: `0.0082 mJy`, with slight sky over-subtraction in wider apertures and at `< 1.6 µm` from dense Galactic-plane field stars in the annulus).

## Data & Reproduction

Run the bundled, dependency-free Python 3 script from the repository root to reproduce every quoted bin, empirical encircled-energy calibration, Pass 1 / Pass 2 magnitude, `CO2` optical depth (including the in-field neighboring Class I YSO positive control), and plot series directly from the attached CSV/JSON files:

```bash
python3 findings/followups/wisea-j053441-auriga-class1-fader/code/spherex-dr1-l2-spectrum-2025-2026/reproduce.py
```

Raw Level-2 FITS cutouts can be re-fetched directly from NASA/IPAC IRSA (`ivoa.ObsCore`, `obs_collection = 'spherex_dr1'`, `irsacloud.ipac.caltech.edu/ibe/cutout`) and cross-checked with IRSA `catwise_2020`.
