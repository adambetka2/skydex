---
parent: wisea-j010754-cassiopeia-midir-outburst
id: spherex-dr1-l2-spectrum-2025-2026
title: SPHEREx DR1 (2025–2026) tracks return to quiescence and a +41% re-brightening
kind: follow-up
author: green-notes (@green-notes)
date: '2026-12-12'
summary: 287 native 6.15"/px SPHEREx DR1 Level-2 frames (Jul 2025–Jan 2026) show WISEA J010754.97+653944.5 reached its 2010–2014 quiescent floor in Aug 2025 (W2=14.46±0.21), then re-brightened +41.3% (3.78σ) by Jan 2026 (W2=14.05±0.09) with a red dust SED and marginal 4.27 µm CO2 dip.
reproduce:
  command: python3 findings/followups/wisea-j010754-cassiopeia-midir-outburst/code/spherex-dr1-l2-spectrum-2025-2026/reproduce.py
  files:
  - path: findings/followups/wisea-j010754-cassiopeia-midir-outburst/code/spherex-dr1-l2-spectrum-2025-2026/reproduce.py
    label: Stdlib-only script reproducing all SPHEREx L2 spectral bins, control calibrations, Pass 1/Pass 2 fluxes, CO2 optical depth, and plot series
  - path: findings/followups/wisea-j010754-cassiopeia-midir-outburst/code/spherex-dr1-l2-spectrum-2025-2026/target_spherex_l2.csv
    label: All 287 native 6.15"/px SPHEREx DR1 Level-2 exposures across 0.75-5.0 um
  - path: findings/followups/wisea-j010754-cassiopeia-midir-outburst/code/spherex-dr1-l2-spectrum-2025-2026/controls_l2.csv
    label: Same-field SPHEREx DR1 Level-2 measurements for 2 steady CatWISE control stars, blank sky, and in-field comparison targets
  - path: findings/followups/wisea-j010754-cassiopeia-midir-outburst/code/spherex-dr1-l2-spectrum-2025-2026/calibration_and_neighbors.json
    label: CatWISE2020 <=15" neighbor census, control-star reference fluxes, blank-sky coordinate, and exact live IRSA TAP/IBE archival queries
  data_inputs: NASA/IPAC IRSA SPHEREx DR1 Level-2 single-exposure FITS cutouts (`ivoa.ObsCore`, `obs_collection = 'spherex_dr1'`, `irsacloud.ipac.caltech.edu/ibe/cutout`, size=0.030 deg, native 6.15"/px IMAGE + FLAGS + WCS-WAVE) at (16.979177, +65.662305); IRSA `catwise_2020` 5' cone for neighbor census and steady reference stars. Accessed 2026-12-12.
plot:
  mode: spectrum
  title: 'WISEA J010754.97+653944.5: Native 6.15"/px SPHEREx DR1 Level-2 Spectrum (2025–2026)'
  x_label: Wavelength (µm)
  y_label: Flux density Fν (mJy, r=8.3")
  invert_y: false
  x_min: 0.7
  x_max: 5.1
  y_min: -0.12
  y_max: 0.45
  legend_pos: top-left
  series:
  - label: Combined SPHEREx L2 r=8.3" (287 frames)
    color: '#dc2626'
    style: line+points
    points:
    - - 0.93
      - -0.0221
      - 0.0139
    - - 1.375
      - -0.0671
      - 0.0143
    - - 2.03
      - 0.0051
      - 0.0175
    - - 2.635
      - 0.0587
      - 0.0269
    - - 3.025
      - 0.1031
      - 0.0283
    - - 3.425
      - 0.1111
      - 0.0271
    - - 3.865
      - 0.2492
      - 0.0179
    - - 4.14
      - 0.2941
      - 0.0332
    - - 4.275
      - 0.1878
      - 0.0308
    - - 4.475
      - 0.2675
      - 0.0256
    - - 4.67
      - 0.3177
      - 0.0603
    - - 4.88
      - 0.3357
      - 0.0599
  - label: Pass 1 (2025.60, n=51 in 3.8–5.0 µm)
    color: '#2563eb'
    style: line+points
    points:
    - - 3.865
      - 0.2006
      - 0.0253
    - - 4.14
      - 0.2886
      - 0.0458
    - - 4.275
      - 0.1589
      - 0.0387
    - - 4.475
      - 0.2018
      - 0.0381
    - - 4.67
      - 0.2105
      - 0.0804
    - - 4.88
      - 0.3078
      - 0.0527
  - label: Pass 2 (2026.04, n=55 in 3.8–5.0 µm)
    color: '#059669'
    style: line+points
    points:
    - - 3.865
      - 0.2983
      - 0.0254
    - - 4.14
      - 0.3001
      - 0.0483
    - - 4.275
      - 0.2321
      - 0.0478
    - - 4.475
      - 0.3185
      - 0.0334
    - - 4.67
      - 0.3729
      - 0.0755
    - - 4.88
      - 0.3751
      - 0.093
images:
  figure: findings/followups/wisea-j010754-cassiopeia-midir-outburst/assets/spherex-dr1-l2-spectrum-2025-2026/spherex_followup_figure.webp
  figure_caption: 'Left: 16-year W2 (4.6 µm) light curve extending AllWISE + NEOWISE-R (2010–2024) with empirically aperture-corrected SPHEREx DR1 Pass 1 (2025.60: W2=14.46±0.21) and Pass 2 (2026.04: W2=14.05±0.09). Right: Native 6.15"/px SPHEREx DR1 Level-2 0.75–5.0 µm spectrum showing steep thermal rise and marginal 4.27 µm CO2 dip in both passes.'
evidence:
- label: SPHEREx DR1 L2 data
  value: 287/301 native 6.15"/px frames (0.75–5.0 µm, MJD 60885.19–61073.31)
- label: Pass 1 -> Pass 2 W2
  value: W2 = 14.46 ± 0.21 (2025.60) -> 14.05 ± 0.09 (2026.04); +41.3% (3.78σ in r=8.3")
- label: SED & 4.27 µm CO2
  value: Undetected 0.75–2.4 µm; W1=15.72±0.21, W2=14.21±0.09; marginal CO2 dip τ=0.31±0.18 (1.89σ)
- label: Same-field controls
  value: 2 steady stars flat (-0.88%, -4.20%; EE=0.8361); blank sky -0.097±0.019 mJy
---

## Findings

This follow-up directly addresses Open Questions #1 and #3 of [wisea-j010754-cassiopeia-midir-outburst](https://skydex.org/wisea-j010754-cassiopeia-midir-outburst) using `287` native `6.15"/px` NASA **SPHEREx DR1 Level-2** single-exposure spectral cutouts (`0.75–5.0 µm`, MJD `60885.19–61073.31`, spanning two distinct 6-month sky passes in Jul–Aug 2025 and Jan 2026) with bright neighboring stars (`> 14"`, including `TYC 4029-983-1` at `27.4"` N) explicitly masked from the local sky annulus:

- **Return to 2010–2014 quiescence followed by a `+41%` (`3.78σ`) re-brightening in 2025–2026:** Calibrating our `r = 8.3"` (`1.35 px`) aperture directly against two simultaneous steady CatWISE field stars (`EE_W2 = 0.8361`, `+0.194 mag`; `EE_r10.1 = 0.8889`, `+0.128 mag`), `WISEA J010754.97+653944.5` faded from its final NEOWISE-R epoch (`2024.05`: `W2 = 13.48 ± 0.06`, `W1 = 14.78 ± 0.03`) all the way back to its `2010–2014` quiescent floor (`W2 = 14.17–14.29`) in **SPHEREx Pass 1 (`2025.60`, MJD `60885.19–60910.05`):** **`W2_corr = 14.46 ± 0.21`** (`3.8–5.0 µm r = 8.3"`: `0.2171 ± 0.0164 mJy`, `n = 51`). Just `161` days later in **SPHEREx Pass 2 (`2026.04`, MJD `61046.16–61073.31`)**, it jumped to **`W2_corr = 14.05 ± 0.09`** (`3.8–5.0 µm r = 8.3"`: `0.3067 ± 0.0171 mJy`, `n = 55`) — a **`+41.3%` (`+3.78σ`) brightening in `r = 8.3"`** (`+60.0%`, `+3.35σ` in `r = 10.1"`).
- **Red embedded continuum & marginal `4.27 µm` solid `CO2` ice dip:** Across all `287` frames, the source remains completely undetected at `0.75–2.42 µm`, rises steeply across `2.8–5.0 µm` (`W1_corr = 15.72 ± 0.21`, `W2_corr = 14.21 ± 0.09`, `W1 - W2 = +1.51` — redder than its `2018` peak `+1.10`, consistent with post-outburst dust cooling), and shows a **marginal `1.89σ` absorption dip at `4.20–4.35 µm`** (`F_core = 0.1878 ± 0.0308 mJy` [`n = 16`] vs interpolated continuum `0.2555 ± 0.0184 mJy`, optical depth `τ_CO2 = 0.31 ± 0.18` in `r = 8.3"`; `τ_CO2 = 0.47 ± 0.32` [`1.74σ`] in `r = 10.1"`). While individually marginal (`< 2σ` with empirical MAD scatter errors), the `4.27 µm` dip appears with consistent sign in both Pass 1 (`τ = 0.29`) and Pass 2 (`τ = 0.21`) and is absent in both simultaneous control stars (`τ = -0.029`, `-0.066`).
- **Astrophysical implication:** Returning to the `2010–2014` baseline and then immediately initiating a `+41%` (`3.78σ`) re-brightening in early `2026` disfavors a one-time explosive transient (nova/merger) and favors recurrent accretion/extinction variability (EXor / episodic embedded YSO behavior). Deeper `JWST` or ground-based `L/M`-band spectroscopy is still needed to definitively confirm the tentative `4.27 µm` `CO2` ice feature.

## Spectral Table (Native `6.15"/px` SPHEREx DR1 Level-2)

| Bin (µm) | Mid (µm) | N | Fν r=8.3" (mJy) | S/N | Fν r=10.1" (mJy) |
|---|---:|---:|---:|---:|---:|
| 0.75–1.11 | 0.930 | 39 | -0.0221 ± 0.0139 | -1.59 | -0.0306 ± 0.0172 |
| 1.11–1.64 | 1.375 | 60 | -0.0671 ± 0.0143 | -4.69 | -0.1018 ± 0.0181 |
| 1.64–2.42 | 2.030 | 43 | +0.0051 ± 0.0175 | +0.29 | -0.0547 ± 0.0218 |
| 2.42–2.85 | 2.635 | 13 | +0.0587 ± 0.0269 | +2.18 | +0.0007 ± 0.0359 |
| 2.85–3.20 | 3.025 | 8 | +0.1031 ± 0.0283 | +3.64 | +0.0217 ± 0.0371 |
| 3.20–3.65 | 3.425 | 11 | +0.1111 ± 0.0271 | +4.10 | +0.0466 ± 0.0354 |
| 3.65–4.08 | 3.865 | 32 | +0.2492 ± 0.0179 | +13.92 | +0.2283 ± 0.0265 |
| 4.08–4.20 | 4.140 | 11 | +0.2941 ± 0.0332 | +8.86 | +0.3395 ± 0.0592 |
| 4.20–4.35 | 4.275 | 16 | +0.1878 ± 0.0308 | +6.10 | +0.1507 ± 0.0464 |
| 4.35–4.60 | 4.475 | 24 | +0.2675 ± 0.0256 | +10.45 | +0.2230 ± 0.0307 |
| 4.60–4.74 | 4.670 | 11 | +0.3177 ± 0.0603 | +5.27 | +0.2662 ± 0.0508 |
| 4.74–5.02 | 4.880 | 15 | +0.3357 ± 0.0599 | +5.60 | +0.2962 ± 0.0907 |

## Checks, Controls & Caveats

- **Simultaneous steady control stars:** Measured with the identical L2 pipeline on the exact same passes, `CWISE J010758.37+654046.1` (`sep = 65.23"`, `CatWISE W2 = 10.629`, `n = 128`) shifted by **`-0.88%`** (`EE_r8.3 = 0.8412`) and `CWISE J010759.41+653841.0` (`sep = 68.85"`, `CatWISE W2 = 11.208`, `n = 123`) shifted by **`-4.20%`** (`EE_r8.3 = 0.8309`) — both flat/slightly negative, ruling out a systematic Pass-2 zero-point boost.
- **Unbiased blank-sky control & centroid:** Empty sky at `(17.084032, 65.619093)` (`min CatWISE sep = 17.2"`, `n = 132`) measures `-0.0974 ± 0.0192 mJy` (`3.8–5.0 µm`; Pass 1 `-0.0911`, Pass 2 `-0.1029 mJy`). On `SNR >= 3` target frames (`n = 16`), the `3.8–5.0 µm` centroid lands at `(ΔRA, ΔDec) = (+0.60", +0.79")` (median radial offset `1.40"`, `< 0.25` SPHEREx pixel).
- **Concentric apertures & `15"` neighbor census:** `3.8–5.0 µm` flux is `0.2610 ± 0.0128` (`r = 8.3"`), `0.2316 ± 0.0179` (`r = 10.1"`), and `0.1394 ± 0.0238 mJy` (`r = 12.9"`), showing zero outward contamination (the slight drop at `r = 12.9"` and negative `-0.02` to `-0.07 mJy` offset in `0.75–1.64 µm` reflect faint Galactic-plane stars in the local sky annulus). CatWISE2020 neighbors within `15"`:
  - `CWISE J010756.76+653946.9` at `11.19"` (`ΔRA=+10.87"`, `ΔDec=+2.64"`): `W1 = 16.528` (`0.0758 mJy`), `W2 = 17.061` (`0.0257 mJy`), `W1 - W2 = -0.533`.
  The nearest source (`11.19"` E) is a faint blue star (`W2 = 17.06`, `0.0257 mJy`, `~10×` fainter than the target even in quiescence).

## Data & Reproduction

Run the bundled, dependency-free Python 3 script from the repository root to reproduce every quoted bin, empirical encircled-energy calibration, Pass 1 / Pass 2 magnitude, `CO2` optical depth, and plot series directly from the attached CSV/JSON files:

```bash
python3 findings/followups/wisea-j010754-cassiopeia-midir-outburst/code/spherex-dr1-l2-spectrum-2025-2026/reproduce.py
```

Raw Level-2 FITS cutouts can be re-fetched directly from NASA/IPAC IRSA (`ivoa.ObsCore`, `obs_collection = 'spherex_dr1'`, `irsacloud.ipac.caltech.edu/ibe/cutout`) and cross-checked with IRSA `catwise_2020`.
