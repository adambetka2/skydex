---
parent: spherex-wd-j180159-draco-debris-disk
id: euclid-dr1-and-neowise-pm-lock
title: ESA Euclid DR1 0.1"/px imaging, 10-yr NEOWISE-R proper-motion lock & 2024 catalog attribution
kind: follow-up
author: green-notes (@green-notes)
date: '2026-12-12'
summary: ESA Euclid DR1 0.1"/px imaging (tile 102162571) and 1011-frame NEOWISE-R astrometry confirm J180159+7232 moves with the WD (dchi2=+21.4, p_static=1.8e-06), rule out bright blends <2.26", and attribute the 2024 CatWISE flag.
reproduce:
  command: python3 findings/followups/spherex-wd-j180159-draco-debris-disk/code/euclid-dr1-and-neowise-pm-lock/reproduce.py
  files:
  - path: findings/followups/spherex-wd-j180159-draco-debris-disk/code/euclid-dr1-and-neowise-pm-lock/reproduce.py
    label: Stdlib-only script reproducing Euclid DR1 SED, sub-pixel centroids, NEOWISE-R 10-yr PM fit, and plot series
  - path: findings/followups/spherex-wd-j180159-draco-debris-disk/code/euclid-dr1-and-neowise-pm-lock/euclid_mer_15as.csv
    label: ESA Euclid DR1 MER catalog within 15" (tile 102162571, 28 sources)
  - path: findings/followups/spherex-wd-j180159-draco-debris-disk/code/euclid-dr1-and-neowise-pm-lock/neowise_astrometry.csv
    label: 1,011 clean NEOWISE-R single-exposure astrometry & photometry epochs (2014-2024)
  - path: findings/followups/spherex-wd-j180159-draco-debris-disk/code/euclid-dr1-and-neowise-pm-lock/euclid_band_summary.json
    label: Euclid DR1 0.1"/px band centroids, target parameters, and Madurga Favieres+2024 catalog record
  data_inputs: ESA Euclid DR1 MER wide-survey catalog (eas.esac.esa.int TAP dr1.mer_catalogue_wide_survey, tile 102162571) and IRSA S3 BGSUB mosaics (VIS, NIR-Y, NIR-J, NIR-H, 0.1"/px, observed 2025-08-09); NASA/IPAC IRSA NEOWISE-R Single Exposure Source Table (neowiser_p1bs_psd via Gator, 4" cone, qual_frame>0, qi_fact>=0.9, saa_sep>=5, moon_masked='00', nb=1, na=0); VizieR Harvard CfA J/A+A/688/A168/table3 (Madurga Favieres et al. 2024). Accessed 2026-12-12.
plot:
  mode: timeseries
  title: 'WISEA J180159.88+723239.6: 11.4-Year Declination Proper-Motion Lock (NEOWISE-R + Euclid DR1)'
  x_label: Observation epoch (year)
  y_label: Delta Dec relative to Gaia DR4 2017.5 (mas)
  invert_y: false
  x_min: 2013.8
  x_max: 2026.2
  y_min: -420
  y_max: 320
  legend_pos: top-right
  series:
  - label: NEOWISE-R 3.4-4.6 um (21 visits, 1011 frames)
    color: '#d97706'
    style: points
    points:
    - - 2014.206
      - 106.2
      - 70.9
    - - 2014.732
      - 166.5
      - 101.3
    - - 2015.19
      - -145.6
      - 122.8
    - - 2015.722
      - -74.7
      - 100.5
    - - 2016.172
      - 201.6
      - 89.8
    - - 2016.722
      - -50.2
      - 76.5
    - - 2017.172
      - 135.2
      - 88.2
    - - 2017.723
      - 70.7
      - 95.4
    - - 2018.15
      - 230.2
      - 71.9
    - - 2018.72
      - 104.0
      - 115.8
    - - 2019.151
      - -18.2
      - 115.1
    - - 2019.72
      - -107.5
      - 80.2
    - - 2020.151
      - -47.0
      - 92.9
    - - 2020.723
      - -17.8
      - 135.7
    - - 2021.152
      - -106.8
      - 78.4
    - - 2021.72
      - -3.4
      - 91.5
    - - 2022.151
      - -317.2
      - 117.6
    - - 2022.723
      - -31.2
      - 62.6
    - - 2023.153
      - -216.6
      - 81.2
    - - 2023.722
      - -297.4
      - 109.5
    - - 2024.154
      - -214.8
      - 93.6
  - label: Euclid DR1 VIS 0.72 um (2025-08-09)
    color: '#2563eb'
    style: points
    points:
    - - 2025.605
      - -319.8
      - 10.0
  - label: Euclid DR1 NIR-H 1.77 um (+50% dust excess)
    color: '#dc2626'
    style: points
    points:
    - - 2025.605
      - -319.5
      - 15.0
  - label: Gaia DR4 WD motion (-40.63 mas/yr)
    color: '#111827'
    style: line
    points:
    - - 2014.0
      - 142.2
    - - 2014.5
      - 121.9
    - - 2015.0
      - 101.6
    - - 2015.5
      - 81.3
    - - 2016.0
      - 60.9
    - - 2016.5
      - 40.6
    - - 2017.0
      - 20.3
    - - 2017.5
      - -0.0
    - - 2018.0
      - -20.3
    - - 2018.5
      - -40.6
    - - 2019.0
      - -60.9
    - - 2019.5
      - -81.3
    - - 2020.0
      - -101.6
    - - 2020.5
      - -121.9
    - - 2021.0
      - -142.2
    - - 2021.5
      - -162.5
    - - 2022.0
      - -182.8
    - - 2022.5
      - -203.2
    - - 2023.0
      - -223.5
    - - 2023.5
      - -243.8
    - - 2024.0
      - -264.1
    - - 2024.5
      - -284.4
    - - 2025.0
      - -304.7
    - - 2025.5
      - -325.0
    - - 2026.0
      - -345.4
  - label: NEOWISE-R linear fit (-30.79 mas/yr)
    color: '#ea580c'
    style: line
    points:
    - - 2014.0
      - 113.6
    - - 2014.5
      - 98.2
    - - 2015.0
      - 82.8
    - - 2015.5
      - 67.4
    - - 2016.0
      - 52.0
    - - 2016.5
      - 36.6
    - - 2017.0
      - 21.3
    - - 2017.5
      - 5.9
    - - 2018.0
      - -9.5
    - - 2018.5
      - -24.9
    - - 2019.0
      - -40.3
    - - 2019.5
      - -55.7
    - - 2020.0
      - -71.1
    - - 2020.5
      - -86.5
    - - 2021.0
      - -101.9
    - - 2021.5
      - -117.3
    - - 2022.0
      - -132.7
    - - 2022.5
      - -148.1
    - - 2023.0
      - -163.5
    - - 2023.5
      - -178.9
    - - 2024.0
      - -194.3
    - - 2024.5
      - -209.6
    - - 2025.0
      - -225.0
    - - 2025.5
      - -240.4
    - - 2026.0
      - -255.8
  - label: Static background galaxy null (0 mas/yr)
    color: '#6b7280'
    style: line
    points:
    - - 2014.0
      - 0.0
    - - 2026.0
      - 0.0
images:
  figure: findings/followups/spherex-wd-j180159-draco-debris-disk/assets/euclid-dr1-and-neowise-pm-lock/euclid_neowise_triple_lock.webp
  figure_caption: 'Top: 8"×8" ESA Euclid DR1 0.1"/px cutouts (VIS, NIR-Y, NIR-J, NIR-H; 2025-08-09) showing a single isolated point source (point_like_prob=0.9957) after moving 0.320" South from Gaia DR4 2017.5 (+); dotted r=2.0" circle has 0 MER neighbors (only a faint H~25.0 AB uncatalogued speck at 1.60" W, 227× fainter than the WD). Bottom-left: 11.4-yr NEOWISE-R + Euclid ΔDec PM lock (Δχ²=+21.4, p_static=1.8e-06). Bottom-right: PS1 + Euclid + CatWISE SED showing the 1.77 µm NIR-H dust onset (1.50× above bare 16,235 K WD).'
evidence:
- label: Euclid DR1 0.1"/px
  value: 'Tile 102162571 (2025-08-09): single point source (plp=0.9957, ell=0.0742); nearest MER neighbor 2.26" (H=23.34 AB); faint 1.60" W speck H~25.0 (1/227× WD)'
- label: Euclid NIR-H onset
  value: 1.77 µm = 82.89±0.38 µJy (1.50× bare WD), aligned 9.0 mas to VIS after 320.8 mas S motion
- label: NEOWISE-R 10-yr PM
  value: '1011 frames (21 visits): (-6.10±5.52, -30.79±6.12) mas/yr; χ²_static=26.5 (p=1.76e-06), Δχ²=+21.36'
- label: Prior catalog
  value: 'Madurga Favieres+2024 (2024A&A...688A.168M, table 3 recno 7438): broadband CatWISE flag (SpType=No); first physical confirmation here'
---

## What this adds

This Stage-2 follow-up directly resolves **Open Question #3** (sub-arcsecond proper-motion tracking and background-galaxy veto) of [`spherex-wd-j180159-draco-debris-disk`](https://skydex.org/spherex-wd-j180159-draco-debris-disk) using two independent archival space missions — **ESA Euclid DR1** (`0.1"/px` space imaging on `2025-08-09`) and **`1011` clean single exposures from NASA NEOWISE-R** spanning `9.98` years — while also recording an honest **prior-catalog attribution** uncovered during our expanded Wave-4 literature audit.

1. **Prior-catalog attribution (`Madurga Favieres et al. 2024`, `2024A&A...688A.168M`):** During Wave-4 cross-checks against bulk VizieR tables not indexed per-object in SIMBAD or OpenAlex, we found that `Gaia DR3 2266816879074358272` was previously listed in `J/A+A/688/A168/table3` (`recno 7438`, offset `0.061"`) as an unconfirmed broadband `Gaia EDR3 × CatWISE2020` infrared-excess candidate (`FinalExcess = Color+Mag`, `chiW1 = 39.49`, `chiW2 = 50.41`, `sigmaW12 = 7.72`, `SpType = No`). Because that catalog lacked infrared spectroscopy, sub-arcsecond space imaging, and mid-IR proper-motion tracking, it could not distinguish circumstellar dust from a background dust-obscured galaxy or cool companion. Together with our parent `SPHEREx DR1` `0.75–5.0 µm` `T_dust = 975 K` spectrum, the Euclid DR1 and NEOWISE-R measurements below provide the **first physical triple-lock confirmation** of this source as a genuine comoving planetary debris disk.
2. **Lock 2 — ESA Euclid DR1 `0.1"/px` space imaging (`tile 102162571`, `2025-08-09`):** Euclid resolves `WISEA J180159.88+723239.6` (`object_id 2704996330725442153`) as an isolated diffraction-limited point source (`point_like_prob = 0.9957`, `ellipticity = 0.0742`) with **zero MER-catalogued neighbors inside `2.26"`** (nearest MER source: `object_id 2704978425725438896` at `2.26"` SW, `H = 23.34 AB`, `1.68 µJy`, `49×` fainter than the WD). Direct visual and pixel inspection of the `0.1"/px` mosaics also reveals one uncatalogued, ultra-faint, flat-spectrum speck in the WD's PSF wing at **`1.60"` West** (`VIS ≈ 0.26 µJy` [`25.4 AB`], `NIR-H ≈ 0.37 µJy` [`25.0 AB`] after mirror-PSF wing subtraction — **`227×` fainter than the WD in `H`** and `~380×` fainter than the `136–142 µJy` `W1/W2` excess, hence completely negligible). Crucially, Euclid detects the onset of the warm dust excess directly at `1.77 µm` (`NIR-H = 82.89 ± 0.38 µJy`, **`1.50×`** [`+50%`] above the `55.4 µJy` bare `16,235 K` WD photosphere!) while `NIR-Y` (`1.086 µm`) sits squarely on the bare white dwarf (`120.61 µJy` vs `123.7 µJy`; the `0.84×` ratio in the ultra-broad `0.55–0.90 µm` `VIS` band relative to a featureless Planck curve reflects broad `Hα`/`Hβ` Balmer absorption and passband color terms in a `16,235 K` DA photosphere). Measuring sub-pixel centroids directly on the `0.1"/px` S3 mosaics confirms that BOTH `VIS` (`0.72 µm`) and `NIR-H` (`1.77 µm`) moved **`0.320"` South** from the Gaia DR4 `2017.5` position (matching Gaia's `(+2.73, -40.63) mas/yr` motion over `8.105` yr to `(+2.8, +9.5) mas`!) and align with **each other within `9.0 mas` (`(-9.0, +0.3) mas`)** — ruling out any static `H`-band background galaxy blend at `>10σ`.
3. **Lock 3 — 10-year NASA NEOWISE-R single-exposure proper-motion lock:** Because the target sits near the North Ecliptic Pole (`Dec = +72.54°`), NEOWISE-R collected **`1011` clean (`qual_frame > 0`, `qi_fact >= 0.9`, `saa_sep >= 5`, `moon_masked = '00'`, `nb = 1`, `na = 0`) single exposures across `21` semi-annual visits** (`2014.18–2024.16`, baseline `9.98` yr). Weighted linear astrometric regression yields **`pm_NEOWISE = (-6.10 ± 5.52, -30.79 ± 6.12) mas/yr`** (`χ²_red = 1.00, 1.07`), rejecting a static background galaxy (`pm = 0`) at **`χ²_static = 26.5` (`p_static = 1.76e-06`, `4.8σ`!)** and locking onto Gaia DR4 (`+2.73, -40.63 mas/yr`) with **`Δχ²_comoving = +21.36`** (`χ²_WD = 5.15`). Meanwhile, the 10-year mid-IR brightness stayed steady (`W1_med = 15.784`, `W2_med = 14.976`).

## Measurements

### ESA Euclid DR1 `0.1"/px` Photometry & Sub-Pixel Astrometry (`tile 102162571`, `2025-08-09`)

| Euclid Band | λ_eff (µm) | Measured Flux (µJy) | AB Mag | Bare 16,235 K WD (µJy) | Ratio (Obs / WD) | Offset from Gaia DR4 2017.5 |
|---|---:|---:|---:|---:|---:|---|
| `VIS` (PSF) | 0.715 | 186.79 ± 0.22 | 18.222 | 222.8 | 0.84× | `(+0.0249", -0.3198")` |
| `NIR-Y` (templfit) | 1.086 | 120.61 ± 0.52 | 18.697 | 123.7 | 0.97× | `(+0.0331", -0.3187")` |
| `NIR-J` (templfit) | 1.375 | 89.14 ± 0.42 | 19.025 | 84.9 | 1.05× | `(+0.0202", -0.3162")` |
| `NIR-H` (templfit) | 1.772 | 82.89 ± 0.38 | 19.104 | 55.4 | **1.50×** | `(+0.0159", -0.3195")` |

- **Gaia DR4 predicted displacement (`2017.5 -> 2025.605`, `Δt = 8.105 yr`):** `(+0.0221", -0.3293")`.
- **Euclid `VIS` residual vs Gaia DR4 prediction:** `(+2.8, +9.5) mas`.
- **Sub-pixel `NIR-H` minus `VIS` centroid difference:** `(-9.0, +0.3) mas` (radial `9.0 mas`, `< 0.1` Euclid pixel).
- **Nearest Euclid DR1 MER neighbor (from 2025.605 WD):** `object_id 2704978425725438896` at `sep = 2.26"` SW (`H = 23.34 AB`, `1.68 µJy`, `49×` fainter than the white dwarf). Uncatalogued PSF-wing speck at `1.60"` W: `VIS ≈ 25.4 AB` (`0.26 µJy`), `H ≈ 25.0 AB` (`0.37 µJy`, `227×` fainter than the WD).

### NASA NEOWISE-R 10-Year Astrometric Proper-Motion Fit (`2014.18–2024.16`)

- **Clean sample:** `1011` single exposures across `21` semi-annual visits (`baseline = 9.98 yr`).
- **Fitted mid-IR proper motion:** `pmRA = -6.10 ± 5.52 mas/yr` (`χ²_red = 1.00`), `pmDec = -30.79 ± 6.12 mas/yr` (`χ²_red = 1.07`).
- **Hypothesis test:** Static background galaxy (`0, 0 mas/yr`): **`χ²_static = 26.5`** (`p_static = 1.76e-06`, `4.8σ` rejection); comoving white dwarf (`+2.73, -40.63 mas/yr`): **`χ²_WD = 5.15`** (**`Δχ²_comoving = +21.36`**).

## Impact on parent finding

- **Background-galaxy hypothesis eliminated:** The parent finding's remaining `0.98%` chance-alignment caveat (`Open Question #3`) is now retired by BOTH the `4.8σ` 10-year NEOWISE-R mid-IR comoving proper-motion lock (`p_static = 1.76e-06`) and the `0.1"/px` ESA Euclid DR1 space image showing no bright blends inside `2.26"` (only a negligible `H ≈ 25.0 AB` speck at `1.60"` W) plus a `9.0 mas`-aligned `1.77 µm` `H`-band dust onset.
- **Discovery scope clarified transparently:** The broadband CatWISE2020 excess flag originated in `Madurga Favieres et al. (2024, A&A 688, A168, table 3, recno 7438)`; our combined `SPHEREx DR1 + ESA Euclid DR1 + NEOWISE-R` analysis constitutes the **first multi-mission spectroscopic, sub-arcsecond spatial, and astrometric confirmation** of the planetary debris disk around `Gaia DR4 2266816879074358272`.
- **Remaining open science:** Optical/UV spectroscopy for photospheric metal pollution (`Ca II K`) and `JWST/MIRI` `10 µm` silicate spectroscopy remain the key next steps (parent Open Questions #1 and #2).

## Reproduce

Run the bundled stdlib-only Python 3 script from the repository root:

```bash
python3 findings/followups/spherex-wd-j180159-draco-debris-disk/code/euclid-dr1-and-neowise-pm-lock/reproduce.py
```

Exact archival fetch queries (ESA Euclid DR1 TAP `dr1.mer_catalogue_wide_survey`, IRSA S3 `dr1/MER/102162571/`, IRSA Gator `neowiser_p1bs_psd`, and VizieR `J/A+A/688/A168/table3`) are documented in `reproduce.data_inputs`.
