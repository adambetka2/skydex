---
id: 2015-kf172-precovery
name: "2015 KF172"
short_description: "8-opp DECam precovery of distant dwarf planet candidate 2015 KF172 (r = 60.3 AU), tightening σ_a 187.4×"
subtitle: "High-a Scattered / Outer-Belt Dwarf Planet Candidate · a = 68.91 AU · q = 38.07 AU · r = 60.3 AU · 8 oppositions (2015–2023)"
claim: "Archival CTIO 4 m / DECam (W84) single-exposure precovery and recovery of the high-semimajor-axis scattered / outer-belt dwarf planet candidate 2015 KF172 (K15KH2F; r = 60.3 AU, H_MPC = 5.56, H_V ≈ 5.78, D = 207–464 km for p_V = 0.20–0.04; not a Sednoid as q = 38.07 AU < 50 AU and a = 68.91 AU < 150 AU) across 10 Gaia-DR3-calibrated detections in 2016, 2017, 2019, 2021, 2022, and 2023 extends its 2-opposition (2015, 2018; U = 8; 8 obs) MPC arc to 8 oppositions over 7.91 years (18 observations; 8-planet N-body RMS_1D = 0.1895\", RMS_2D = 0.2679\", DECam-only RMS_2D = 0.1363\"), tightening σ_a by 187.4× (from ±3.5450 AU to ±0.0189 AU) to a = 68.9090 ± 0.0189 AU, e = 0.44748 ± 0.00022, q = 38.0738 ± 0.0070 AU, Q = 99.74 AU, and i = 12.0573 ± 0.0004°, verified by dual-engine parity (0.000777\"), true cold-start LOOO blind errors of 0.072\"–0.439\" across all six new oppositions, 10/10 empty Legacy Surveys DR10 static references (−2.22σ to +0.59σ), 4/529 (0.76%) equalized shifted-orbit nulls, and 10/10 clean 125\" SkyBoT checks."
claim_type: "precovery"
status: reported
kind: dwarf-planet-candidate
moving: true
discoverer: "Nikhil Vinay Sharma (@nnnvs)"
discovered_date: "2026-12-12"
viewer: data-plot
coords:
  ra_deg: 228.9712883
  dec_deg: -25.3857346
  epoch_mjd: 59375.156904
identifiers:
  - "2015 KF172"
  - "K15KH2F"
images:
  cutout: findings/assets/2015-kf172-precovery/discovery_figure.webp
  cutout_label: "North-up East-left 24″ × 24″ single-epoch DECam (W84) precovery blinker for 2015 KF172 across 10 epochs (2016–2023): DECam Sci | Legacy Surveys DR10 Static | Difference (Sci − Ref)"
  crosshair: false
  fov_arcsec: 24.0
  scale_label: '24" × 24" WCS-reprojected DECam single-epoch stamps (North up, East left) vs. Legacy Surveys DR10 & Difference'
summary_rows:
  - label: orbit
    value: "a 68.9090 ± 0.0189 AU · q 38.0738 AU"
    dim: "high-a scattered/outer-belt (not a Sednoid) · e 0.44748 · Q 99.74 AU · i 12.0573° · r 60.3 AU"
  - label: arc upgrade
    value: "2 opp (U=8) → 8 opp · 7.91 yr (2015–2023)"
    dim: "σ_a tightened 187.4× (±3.5450 → ±0.0189 AU) · 8 MPC + 10 Gaia-DR3 DECam (W84)"
  - label: astrometry
    value: "N-body RMS_1D 0.1895\" · DECam RMS_2D 0.1363\""
    dim: "18 obs (full RMS_2D 0.2679\", DECam max 0.2359\") · dual-engine 0.000777\" · LOOO 0.072\"–0.439\""
  - label: controls
    value: "10/10 DR10 empty · 4/529 nulls (0.76%) · 10/10 SkyBoT"
    dim: "DR10 −2.22σ..+0.59σ · PSF FWHM/★ 0.95–1.17× · |ΔZP| ≤ 0.454 mag · 0 unrelated < 90\""
  - label: size
    value: "H_MPC 5.56 · H_VR 5.68 · H_V ≈ 5.78"
    dim: "D = 207–464 km for p_V = 0.20–0.04 (dwarf planet candidate; q < 50 AU, a < 150 AU)"
viewer_data:
  export_pill: "2015 KF172 · a = 68.91 AU · q = 38.07 AU · 8 oppositions (2015–2023) · 187.4× tighter σ_a"
  plot:
    mode: timeseries
    title: "2015 KF172: 8-planet N-body O − C residuals across 8 oppositions (2015–2023, N = 18)"
    x_label: "Epoch (yr)"
    y_label: "8-planet N-body residual O − C (arcsec)"
    x_min: 2015.0
    x_max: 2023.7
    y_min: -0.35
    y_max: 0.95
    y_ref: 0
    legend_pos: top-right
    series:
      - label: "DECam Gaia-DR3 Δα cos δ (n=10)"
        color: "#2563eb"
        style: points
        points:
          - [2016.3311, -0.0386, 0.05]
          - [2016.3311, -0.0599, 0.05]
          - [2017.0722, 0.0414, 0.05]
          - [2017.0722, 0.0343, 0.05]
          - [2019.4384, 0.0143, 0.05]
          - [2019.6275, -0.0270, 0.06]
          - [2021.4383, -0.0380, 0.05]
          - [2021.4388, 0.0878, 0.05]
          - [2022.3566, 0.0472, 0.05]
          - [2023.2885, -0.1424, 0.08]
      - label: "DECam Gaia-DR3 Δδ (n=10)"
        color: "#ea580c"
        style: points
        points:
          - [2016.3311, -0.0046, 0.05]
          - [2016.3311, -0.0113, 0.05]
          - [2017.0722, -0.1317, 0.05]
          - [2017.0722, 0.0654, 0.05]
          - [2019.4384, -0.2355, 0.05]
          - [2019.6275, 0.1107, 0.06]
          - [2021.4383, -0.0809, 0.05]
          - [2021.4388, -0.1204, 0.05]
          - [2022.3566, -0.1860, 0.05]
          - [2023.2885, 0.0093, 0.08]
      - label: "Archival MPC Δα cos δ (n=8)"
        color: "#64748b"
        style: points
        points:
          - [2015.3809, 0.1333]
          - [2015.3837, -0.0775]
          - [2015.3891, -0.1040]
          - [2015.3919, -0.0754]
          - [2018.2771, 0.1646]
          - [2018.2799, 0.1731]
          - [2018.3708, -0.0372]
          - [2018.3735, -0.0997]
      - label: "Archival MPC Δδ (n=8)"
        color: "#dc2626"
        style: points
        points:
          - [2015.3809, -0.1052]
          - [2015.3837, -0.1221]
          - [2015.3891, -0.0863]
          - [2015.3919, -0.1759]
          - [2018.2771, 0.4567]
          - [2018.2799, 0.8374]
          - [2018.3708, -0.1196]
          - [2018.3735, -0.0968]
reproduce:
  command: "python3 -I findings/code/2015-kf172-precovery/verify.py"
  files:
    - path: findings/code/2015-kf172-precovery/verify.py
      label: "Stdlib-only verifier (python3 -I): hygiene, taxonomy, ADES/MPC-80/CSV parity, N-body RMS, 187.4x σ_a check, LOOO, forensic controls, and viewer_data.plot parity"
    - path: findings/code/2015-kf172-precovery/2015_KF172_precovery_ades2022.psv
      label: "Schema-strict ADES 2022 PSV astrometry (10 Gaia-DR3 DECam W84 detections across 6 oppositions, submitted to MPC)"
    - path: findings/code/2015-kf172-precovery/2015_KF172_precovery_mpc80.txt
      label: "80-column MPC astrometry (10 Gaia-DR3 DECam W84 detections, Col 72 = 'W')"
    - path: findings/code/2015-kf172-precovery/2015_KF172_nbody_residuals.csv
      label: "Chronological 8-planet DOP853 N-body astrometric residuals across all 18 observations (2015–2023)"
    - path: findings/code/2015-kf172-precovery/summary.json
      label: "Machine-readable orbital elements, 1σ uncertainties, Gaia-DR3 WCS/ZP/PSF/DR10 metrics, cold-start LOOO holdouts, SkyBoT & null receipts, and NOIRLab MD5/HDU provenance"
  repo: null
  data_inputs: "NOIRLab Astro Data Archive public DECam InstCal CCDs (W84; proposals 2013B-0536, 2016B-0301, 2019A-0305, 2019B-0323, 2020B-0300; exact expnum/CCD/HDU/MD5 in summary.json), live MPC observations of 2015 KF172 (W84, 807, 304), Gaia DR3 TAP, IMCCE SkyBoT, and Legacy Surveys DR10."
credit:
  observed_by: "CTIO Blanco 4 m / DECam (NOIRLab archival W84 programs 2013B-0536, 2016B-0301, 2019A-0305, 2019B-0323, and 2020B-0300, plus 2015 MPC W84 discovery), Cerro Tololo (807), and Las Campanas (304)"
  measured_by: "Original 2015 W84 and 2018 807/304 astrometry as archived at MPC; 2016–2023 Gaia-DR3-registered archival DECam precovery and recovery measurements by Nikhil Vinay Sharma"
  found_by: "Nikhil Vinay Sharma (@nnnvs, ORCID 0009-0007-9457-0096, Independent researcher, USA)"
data:
  survey: "NOIRLab DECam Public Archive (W84) + MPC (W84, 807, 304) + Gaia DR3 + Legacy Surveys DR10"
  release: "Public NOIRLab DECam InstCal archive, live MPC get-obs/Distant.txt, Gaia DR3, IMCCE SkyBoT, and Legacy Surveys DR10 as of 2026-12-12"
  usage_rules: "100% public archival data (NOIRLab DECam, MPC, Gaia DR3, Legacy Surveys DR10)."
known_check:
  date: "2026-12-12"
  sources:
    - "Live MPC get-obs & Distant.txt for 2015 KF172 (confirmed 2-opp 2015 & 2018 arc only: 4 W84 + 2 807 + 2 304 = 8 obs, U = 8; zero 2016, 2017, 2019, 2021, 2022, or 2023 observations)"
    - "Live MPC WAMO / ITF check and IMCCE SkyBoT 125\" conesearch across all 10 DECam epochs (10/10 OK; 0 unrelated Solar System objects within 90\"; nearest unrelated body is main-belt asteroid 2020 RE65 at 92.0\" on expnum 864373; self-matches 2015 KF172 itself on 2021–2023 epochs at 4.9\"–12.6\")"
    - "Gaia DR3 TAP across all 10 DECam epochs (35–65 WCS reference stars per CCD; nearest Gaia star 8.74\"–56.77\" from target)"
    - "Legacy Surveys DR10 four-band (g, r, i, z) static cutouts (10/10 empty sky; reference-band SNR −2.22σ to +0.59σ), live arXiv and Zenodo API searches, published outer-belt catalogs (Bernardinelli et al. 2022; OrbitSift 407-GCT nearest GCT0060 at pole 0.912°, a = 32.135 AU, q = 18.99 AU, H = 9.8 — unrelated), and full Skydex repository scan"
  result: "No 2016, 2017, 2019, 2021, 2022, or 2023 detections of 2015 KF172 existed in the MPC record, arXiv, Zenodo, OrbitSift, or Skydex prior to our MPC submission and preprint on 2026-12-12. All 10 DECam epochs are clean in 125\" SkyBoT (0 unrelated objects < 90\") and sit on empty four-band DR10 static sky."
reported_to: "IAU Minor Planet Center (2026-12-12, https://minorplanetcenter.net/submit_psv, obj_type=TNO, 10 ADES 2022 W84 obs, Submission ID 2026-12-12T04:20:52.077_0000COn5); Zenodo Preprint (Concept DOI https://doi.org/10.5281/zenodo.25112445 · Version 1 https://zenodo.org/record/25112447, doi:10.5281/zenodo.25112447)"
---

## Evidence

**8-opposition, 7.91-year DECam archival precovery and recovery of the distant outer-belt dwarf planet candidate `2015 KF172` (`K15KH2F`), tightening `σ_a` by `187.4×`.** Prior to this work, `2015 KF172` was held at the MPC from only 2 oppositions (`2015` and `2018`, `U = 8`, `8` observations: `4` DECam `W84` discovery rows in May 2015 plus `4` rows in April–May 2018 from Cerro Tololo `807` and Las Campanas `304`), leaving its semi-major axis poorly constrained at `a = 66.7267 ± 3.5450 AU`. Sweeping public NOIRLab CTIO 4 m / DECam (`W84`) single-CCD InstCal exposures along the barycentric eight-planet Line of Variations recovered **`2015 KF172` across 10 Gaia-DR3-calibrated detections spanning six previously unlinked oppositions (`2016, 2017, 2019, 2021, 2022, 2023`)** from five archival observing proposals (`2013B-0536`, `2016B-0301`, `2019A-0305`, `2019B-0323`, and `2020B-0300`).

Across all **18 observations over 8 oppositions (`2015–2019, 2021–2023`) and `7.908 yr` (`2888.28 d`)**, our Solar-System-Barycentric 8-planet `DOP853` N-body solution achieves **`RMS_1D = 0.1895"`** (`RMS_2D = 0.2679"`, `RA 0.0910"`, `Dec 0.2520"`), while the 10 new Gaia-DR3 DECam observations alone achieve **`RMS_2D = 0.1363"`** (`RMS_1D = 0.0964"`, max `0.2359"`). The two largest residuals in the combined dataset (`0.4855"` and `0.8551"`) belong to archival April 2018 MPC observations from observatory `807`. Cross-checking the converged 18-observation orbit against an independent second eight-planet `DOP853` integrator confirms dual-engine parity to **`0.000777"`** (`Δa = 1.3 × 10⁻⁵ AU`, `0.0000"` change in 2D RMS). Adding the six new oppositions collapses the `1σ` semi-major-axis uncertainty by **`187.4×`** (`±3.5450 AU → ±0.0189 AU`) and perihelion uncertainty by **`168.7×`** (`±1.1819 AU → ±0.0070 AU`).

| Osculating Heliocentric J2000 Ecliptic Orbit (`MJD_TDB 58225.218926` / `JD 2458225.718926`) | `a` (AU) | `e` | `i` (°) | `Ω` (°) | `ω` (°) | `M` (°) | `q` (AU) | `Q` (AU) | `RMS_1D` / `RMS_2D` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **New 8-opp Gaia-DR3 N-body fit (`±1σ`, 18 obs)** | `68.9090 ± 0.0189` | `0.44748 ± 0.00022` | `12.0573 ± 0.0004` | `19.0977 ± 0.0012` | `320.0069 ± 0.0134` | `305.5731` | `38.0738 ± 0.0070` | `99.74 ± 0.04` | `0.1895″` / `0.2679″` |
| *Prior 2-opp MPC N-body fit (`U = 8`, 8 obs)* | `66.7267 ± 3.5450` | `0.41883 ± 0.04737` | `12.0633 ± 0.0059` | `19.1160 ± 0.0181` | `321.4127 ± 2.6808` | `299.7533` | `38.7794 ± 1.1819` | `94.67 ± 8.25` | `0.2142″` / `0.3029″` |

*(Uncertainties are `1σ` spreads from 1,000 Monte Carlo covariance draws around the converged barycentric state vector; `r_epoch = 63.368 AU`, current `r = 60.3 AU`, heliocentric Keplerian period `P = 572.0 yr`.)*

**True cold-start leave-one-opposition-out (LOOO) blind validation.** Dropping every detection from each newly linked opposition in turn and refitting the eight-planet N-body orbit completely from scratch (`init_state = None`, zero warm-starting) predicts every held-out opposition blindly within **`0.072"–0.439"`**:

| Cold-Start Holdout Opposition (`init_state = None`) | Held-Out Obs | Individual Blind Offsets | Median Blind Offset | Max Blind Offset |
|---|---:|---|---:|---:|
| Drop **2016** (`W84` DECam `VR`, 2 obs) | 2 | `0.0502″`, `0.0723″` | **0.0612″** | **0.0723″** |
| Drop **2017** (`W84` DECam `VR`, 2 obs) | 2 | `0.1729″`, `0.1013″` | **0.1371″** | **0.1729″** |
| Drop **2019** (`W84` DECam `i, r`, 2 obs) | 2 | `0.2449″`, `0.1097″` | **0.1773″** | **0.2449″** |
| Drop **2021** (`W84` DECam `VR`, 2 obs) | 2 | `0.1263″`, `0.1964″` | **0.1613″** | **0.1964″** |
| Drop **2022** (`W84` DECam `i`, 1 obs) | 1 | `0.2486″` | **0.2486″** | **0.2486″** |
| Drop **2023** (`W84` DECam `r`, 1 obs) | 1 | `0.4385″` | **0.4385″** | **0.4385″** |

**Six-part quantitative forensic audit across all 10 DECam detections:**
1. **Gaia DR3 astrometric registration:** Each CCD exposure was independently registered to `35–65` isolated Gaia DR3 stars propagated via catalog proper motions from J2016.0 to the exact mid-exposure UTC epoch, removing per-axis CCD WCS offsets of `7.8–180.9 mas` (`26.1–236.7 mas` total vector) to `3.5–19.2 mas` per-axis registration precision (`min Gaia star separation = 8.74"–56.77"`).
2. **Unsaturated Gaia DR3 `MAGZERO` parity:** Header `MAGZERO` values (`PS1_DR1`) were cross-checked against `56–255` unsaturated Gaia DR3 field stars (`16.5 <= G <= 20.0`, `RUWE <= 1.3`, peak `< 38,000 ADU`) per CCD, verifying `|ΔZP| <= 0.454 mag` on all `10/10` epochs (`-0.101` to `-0.233 mag` in `r/i` and `-0.278` to `-0.454 mag` in wide `VR` relative to `G`).
3. **PSF width and concentration gating:** Every detection passes strict stellar-PSF thresholds (`FWHM/★ >= 0.70`, peak-pixel fraction `pk/★ <= 2.00`), measuring `FWHM/★ = 0.95–1.17×` and `pk/★ = 0.93–1.56×`, ruling out cosmic rays and resolved galaxies.
4. **Legacy Surveys DR10 four-band transience (`10/10 TRANSIENT_EMPTY`):** All 10 Gaia-calibrated coordinates are empty sky in `24" × 24"` DR10 `(g, r, i, z)` static stacks, with reference-band aperture significances spanning **`-2.22σ` to `+0.59σ`**.
5. **Equalized shifted-orbit null controls:** Injecting `529` shifted null trials strictly inside the DR10 static footprint across the 10 CCDs and applying the identical detection, PSF, and DR10-empty gates at an equalized threshold `SNR >= 4.8` (below our faintest detection at `SNR = 5.27` on `1195060`) yielded only **`4 / 529` (`0.76%`)** random passes — ruling out chance coincidence across six independent oppositions.
6. **Live `125"` IMCCE SkyBoT attribution:** Live `125"`-radius SkyBoT conesearches succeeded on `10/10` epochs with **`0` unrelated known Solar System bodies within `90"`** (nearest unrelated body across all epochs is main-belt asteroid `2020 RE65` at `92.0"` on exposure `864373`; SkyBoT self-matches `2015 KF172` itself on `2021–2023` epochs at `4.9"–12.6"`).

| # | UTC Mid-Exposure | ExpNum (CCD) | Band / Exp | Proposal | Gaia-DR3 RA, Dec (deg) | Gaia `N★` (`Δα, Δδ` mas) | Mag (`ΔZP`) | SNR | `FWHM/★` · `pk/★` | DR10 (`σ`) | N-Body `O − C` |
|---:|---|---|---|---|---|---:|---|---:|---|---|---:|
| 1 | `2016-05-01T04:42:11.62Z` | `538386` (`S4`) | `VR` / `100 s` | `2013B-0536` | `226.1560005, -24.0393412` | 64 (`-137.1, -100.3`) | `23.47` (`-0.280`) | **17.2** | `1.02×` · `0.99×` | `-2.15σ` (`r`) | **`0.0389″`** |
| 2 | `2016-05-01T04:44:20.04Z` | `538387` (`S4`) | `VR` / `100 s` | `2013B-0536` | `226.1559853, -24.0393347` | 65 (`-136.8, -98.1`) | `23.41` (`-0.278`) | **18.2** | `0.95×` · `1.33×` | `-2.22σ` (`r`) | **`0.0610″`** |
| 3 | `2017-01-27T08:29:59.74Z` | `613520` (`N11`) | `VR` / `150 s` | `2016B-0301` | `227.4196111, -24.3298178` | 54 (`-15.4, -21.1`) | `23.93` (`-0.336`) | **9.7** | `1.04×` · `1.02×` | `-0.15σ` (`r`) | **`0.1381″`** |
| 4 | `2017-01-27T08:32:59.01Z` | `613521` (`N11`) | `VR` / `150 s` | `2016B-0301` | `227.4196243, -24.3298799` | 63 (`-29.2, -7.8`) | `23.86` (`-0.324`) | **10.4** | `1.05×` · `1.10×` | `+0.19σ` (`r`) | **`0.0738″`** |
| 5 | `2019-06-10T00:48:15.10Z` | `864373` (`N15`) | `i` / `90 s` | `2019A-0305` | `227.6011709, -24.7903761` | 62 (`-28.9, -8.6`) | `22.80` (`-0.103`) | **9.2** | `1.10×` · `1.29×` | `-1.62σ` (`i`) | **`0.2359″`** |
| 6 | `2019-08-18T00:56:00.40Z` | `887782` (`N23`) | `r` / `95 s` | `2019B-0323` | `227.2223699, -24.6104021` | 64 (`-30.3, -9.4`) | `23.31` (`-0.151`) | **7.2** | `1.11×` · `1.29×` | `+0.59σ` (`r`) | **`0.1139″`** |
| 7 | `2021-06-09T23:45:52.45Z` | `1008831` (`N6`) | `VR` / `500 s` | `2020B-0300` | `228.9735509, -25.3863665` | 35 (`-152.7, -180.9`) | `23.61` (`-0.428`) | **22.5** | `1.02×` · `0.96×` | `-1.12σ` (`r`) | **`0.0894″`** |
| 8 | `2021-06-10T03:45:56.47Z` | `1008853` (`N6`) | `VR` / `650 s` | `2020B-0300` | `228.9712883, -25.3857346` | 47 (`-116.9, -135.0`) | `23.56` (`-0.454`) | **27.4** | `1.03×` · `0.93×` | `+0.07σ` (`r`) | **`0.1490″`** |
| 9 | `2022-05-11T03:35:32.27Z` | `1094232` (`N3`) | `i` / `90 s` | `2019A-0305` | `230.1189800, -25.7913228` | 65 (`-63.7, -31.6`) | `22.67` (`-0.101`) | **9.1** | `1.17×` · `1.00×` | `-0.20σ` (`i`) | **`0.1919″`** |
| 10 | `2023-04-16T07:41:07.69Z` | `1195060` (`N26`) | `r` / `90 s` | `2019A-0305` | `231.2059998, -26.1494622` | 58 (`-18.0, -27.5`) | `23.73` (`-0.233`) | **5.3** | `1.03×` · `1.56×` | `+0.22σ` (`r`) | **`0.1427″`** |

## Measured

All 10 archival DECam (`W84`) detections are packaged in schema-strict ADES 2022 PSV (`2015_KF172_precovery_ades2022.psv`, `astCat = Gaia3`, `photCat = PS1_DR1`, 7-decimal coordinates, UTC `obsTime` to `0.01 s`, quadrature `rmsRA`/`rmsDec = 0.05"–0.08"`, individual FITS `# observers` separated from `# measurers`, comment lines `<= 95` chars) and strict 80-column MPC-80 (`2015_KF172_precovery_mpc80.txt`, Col 72 = `W`). Complete chronological 18-observation eight-planet N-body residual table (`2015_KF172_nbody_residuals.csv`, `RMS_1D = 0.1895"`, `RMS_2D = 0.2679"`, DECam-only `RMS_2D = 0.1363"`):

| # | Source | Stn | UTC Timestamp | RA (deg) | Dec (deg) | `(O − C)_α cosδ` (″) | `(O − C)_δ` (″) | Total (″) | `r` (AU) | `Δ` (AU) | Mag (Band) |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | `MPC` | `W84` | `2015-05-20T00:51:52.99Z` | `225.2511250` | `-23.6819167` | `+0.1333` | `-0.1052` | `0.1698` | `64.420` | `63.427` | — |
| 2 | `MPC` | `W84` | `2015-05-21T01:02:53.09Z` | `225.2370000` | `-23.6781667` | `-0.0775` | `-0.1221` | `0.1446` | `64.419` | `63.428` | `23.1 (r)` |
| 3 | `MPC` | `W84` | `2015-05-23T00:53:03.84Z` | `225.2091250` | `-23.6707222` | `-0.1040` | `-0.0863` | `0.1351` | `64.417` | `63.432` | — |
| 4 | `MPC` | `W84` | `2015-05-24T00:50:36.96Z` | `225.1952500` | `-23.6669444` | `-0.0754` | `-0.1759` | `0.1914` | `64.416` | `63.435` | — |
| 5 | `DECam_exp538386` | `W84` | `2016-05-01T04:42:11.62Z` | `226.1560005` | `-24.0393412` | `-0.0386` | `-0.0046` | `0.0389` | `64.081` | `63.093` | `23.47 (VR)` |
| 6 | `DECam_exp538387` | `W84` | `2016-05-01T04:44:20.04Z` | `226.1559853` | `-24.0393347` | `-0.0599` | `-0.0113` | `0.0610` | `64.081` | `63.093` | `23.41 (VR)` |
| 7 | `DECam_exp613520` | `W84` | `2017-01-27T08:29:59.74Z` | `227.4196111` | `-24.3298178` | `+0.0414` | `-0.1317` | `0.1381` | `63.814` | `64.049` | `23.93 (VR)` |
| 8 | `DECam_exp613521` | `W84` | `2017-01-27T08:32:59.01Z` | `227.4196243` | `-24.3298799` | `+0.0343` | `+0.0654` | `0.0738` | `63.814` | `64.049` | `23.86 (VR)` |
| 9 | `MPC` | `807` | `2018-04-12T03:49:19.20Z` | `227.7504917` | `-24.6795444` | `+0.1646` | `+0.4567` | `0.4855` | `63.379` | `62.516` | `23.5 (r)` |
| 10 | `MPC` | `807` | `2018-04-13T03:43:38.78Z` | `227.7377542` | `-24.6777083` | `+0.1731` | `+0.8374` | `0.8551` | `63.378` | `62.506` | `23.7 (r)` |
| 11 | `MPC` | `304` | `2018-05-16T07:48:09.50Z` | `227.2665292` | `-24.5828639` | `-0.0372` | `-0.1196` | `0.1253` | `63.346` | `62.343` | `23.3 (r)` |
| 12 | `MPC` | `304` | `2018-05-17T08:12:09.79Z` | `227.2516500` | `-24.5792778` | `-0.0997` | `-0.0968` | `0.1390` | `63.344` | `62.343` | `23.6 (r)` |
| 13 | `DECam_exp864373` | `W84` | `2019-06-10T00:48:15.10Z` | `227.6011709` | `-24.7903761` | `+0.0143` | `-0.2355` | `0.2359` | `62.957` | `62.054` | `22.80 (i)` |
| 14 | `DECam_exp887782` | `W84` | `2019-08-18T00:56:00.40Z` | `227.2223699` | `-24.6104021` | `-0.0270` | `+0.1107` | `0.1139` | `62.888` | `62.932` | `23.31 (r)` |
| 15 | `DECam_exp1008831` | `W84` | `2021-06-09T23:45:52.45Z` | `228.9735509` | `-25.3863665` | `-0.0380` | `-0.0809` | `0.0894` | `62.221` | `61.311` | `23.61 (VR)` |
| 16 | `DECam_exp1008853` | `W84` | `2021-06-10T03:45:56.47Z` | `228.9712883` | `-25.3857346` | `+0.0878` | `-0.1204` | `0.1490` | `62.220` | `61.312` | `23.56 (VR)` |
| 17 | `DECam_exp1094232` | `W84` | `2022-05-11T03:35:32.27Z` | `230.1189800` | `-25.7913228` | `+0.0472` | `-0.1860` | `0.1919` | `61.881` | `60.882` | `22.67 (i)` |
| 18 | `DECam_exp1195060` | `W84` | `2023-04-16T07:41:07.69Z` | `231.2059998` | `-26.1494622` | `-0.1424` | `+0.0093` | `0.1427` | `61.536` | `60.669` | `23.73 (r)` |

## Inferred

- **Strict dynamical taxonomy (high-semimajor-axis scattered / outer-belt dwarf planet candidate — explicitly NOT a Sednoid):** Locking `2015 KF172` across 8 oppositions fixes its heliocentric osculating orbit at **`a = 68.9090 ± 0.0189 AU`**, **`e = 0.44748 ± 0.00022`**, **`q = 38.0738 ± 0.0070 AU`**, **`Q = 99.74 AU`**, and **`i = 12.0573 ± 0.0004°`** (`P = 572.0 yr`, currently inbound at `r = 60.3 AU`). Under standard outer Solar System taxonomy, a true Sednoid requires both `q > 50 AU` and `a > 150 AU`; `2015 KF172` satisfies neither criterion (`q = 38.07 AU < 50 AU` and `a = 68.91 AU < 150 AU`) and is definitively **not** a Sednoid. Its semi-major axis sits near Neptune's `7:2` mean-motion resonance (`a ≈ 69.3 AU`), making it a strong candidate for resonant or weakly scattered outer-belt dynamics.
- **Photometry & physical scale:** MPC lists `H_MPC = 5.56`. Across our six DECam `VR`-band detections (`2016, 2017, 2021`), the median reduced magnitude is `H_VR = 5.68`, implying **`H_V ≈ 5.78`** for typical red outer-belt TNO colors. Applying `D = 1329 p_V^(-1/2) 10^(-H_V / 5) km` over geometric albedos `p_V = 0.20–0.04` yields **`D = 207–464 km`**, placing `2015 KF172` in the distant outer-belt dwarf planet candidate size regime.

## Confidence

High. Ten independent Gaia-DR3-registered DECam (`W84`) detections spanning six new oppositions (`2016–2023`, `SNR = 5.3–27.4`) lock an 8-opposition, `7.91 yr` eight-planet N-body orbit (`full RMS_1D = 0.1895"`, `DECam-only RMS_2D = 0.1363"`, dual-engine parity `0.000777"`) verified by six cold-start LOOO blind predictions (`0.072"–0.439"`), unsaturated Gaia-DR3 `MAGZERO` parity (`|ΔZP| <= 0.454 mag`), stellar PSF checks (`FWHM/★ = 0.95–1.17×`, `pk/★ = 0.93–1.56×`), `10/10` empty four-band Legacy Surveys DR10 references (`-2.22σ` to `+0.59σ`), `4/529` (`0.76%`) equalized shifted-orbit nulls, and `10/10` live `125"` SkyBoT checks (`0` unrelated `< 90"`).

## Left out

- Four archival Subaru/HSC frames from 2022 indexed by CADC SSOIS were not downloaded because NAOJ SMOKA/HSCLA pixel retrieval requires registered user credentials; `2015 KF172` is already secured in 2022 by DECam exposure `1094232` (`i 90 s`, `SNR = 9.1`, `O − C = 0.192"`).
- Raw NOIRLab FITS CCD cutouts are excluded from git per repository size limits; exact `expnum`, CCD `extname`, HDU, proposal ID, and NOIRLab `md5` receipts for all 10 exposures are recorded in `summary.json`.

## Open questions

- MPC processing and MPEC / MPCORB publication of the submitted 10-observation ADES 2022 batch to update `2015 KF172` from 2 oppositions (`U = 8`) to 8 oppositions and enable permanent numbering.
- Multi-Myr numerical integration of clones drawn from the `±0.0189 AU` covariance matrix to test whether `2015 KF172` librates inside Neptune's `7:2` mean-motion resonance (`a ≈ 69.3 AU`) or diffuses within the scattered disk.
- Multi-band `(g - r, r - i, r - z)` color photometry and stellar-occultation follow-up enabled by the sub-`0.14"` DECam-anchored ephemeris to measure geometric albedo and physical diameter directly.

## Reproduce

- **MPC Submission:** Submitted to IAU Minor Planet Center (`https://minorplanetcenter.net/submit_psv`, `obj_type=TNO`, 10 ADES 2022 `W84` observations, Submission ID `2026-12-12T04:20:52.077_0000COn5`).
- **Zenodo Preprint:** Concept DOI https://doi.org/10.5281/zenodo.25112445 · Version 1 https://zenodo.org/record/25112447 (`doi:10.5281/zenodo.25112447`).

Run `python3 -I findings/code/2015-kf172-precovery/verify.py` (100% Python 3 standard library, zero network calls, `< 1 s`). The script verifies hygiene (zero personal emails, `# contacts` headers, or local paths; `reproduce.repo: null`; companion citations kept out of `identifiers:` and `## Corrections`), enforces strict non-Sednoid taxonomy (`q < 50 AU`, `a < 150 AU`), checks exact ADES 2022 PSV ↔ MPC-80 (Col 72 = `W`) ↔ residual CSV ↔ `summary.json` parity across all 10 DECam detections, recomputes full 18-obs `RMS_1D` (`0.1895"`), `RMS_2D` (`0.2679"`), DECam-only `RMS_2D` (`0.1363"`), `7.908 yr` arc, and `187.4×` `σ_a` tightening, validates all 6 cold-start LOOO holdouts, Gaia-DR3 WCS/ZP/PSF/DR10/null/SkyBoT gates, and `<= 150 KB` WebP discovery figure, and asserts exact parity with all 18 chronological residuals in `viewer_data.plot` of `findings/2015-kf172-precovery.md`.

## Corrections

- `2026-12-12`: Initial Skydex submission.
