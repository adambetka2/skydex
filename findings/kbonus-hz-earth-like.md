---
id: kbonus-hz-earth-like
name: KIC 10016864.01
batch_count: 6
short_description: Six Earth-sized transit signals in the habitable zones of Kepler background stars
claim: I report six periodic transit signals of Earth-sized bodies (0.56–1.51 R⊕) in the habitable zones of five K
  dwarfs and one M dwarf (G = 16.0–18.4), at P = 24.5–169.3 d, which I selected from the 48,048 Bonus Objects of
  Interest of a larger Kepler Bonus field study. Each comprises 6–54 transits and matches no catalogued Kepler
  ephemeris. At MES 5.8–8.4 I cannot validate them with Kepler Bonus photometry alone, and each shows at least one
  centroid, seasonal-depth or depth-scatter inconsistency.
claim_type: new discovery
kind: exoplanet-transit-signal
moving: false
discoverer: Adam Betka (@adambetka2)
discovered_date: '2026-12-07'
viewer: figure
images:
  cutout: findings/assets/kbonus-hz-earth-like/hosts.webp
  cutout_label: Pan-STARRS1 gri · six hosts · 60″ fields · N up, E left
  crosshair: false
  figure: findings/assets/kbonus-hz-earth-like/figure.webp
  figure_caption: KBonus v1.0 PSF photometry of the six signals. Left, phase-folded transits, each normalised to a
    linear out-of-transit fit; grey, single cadences; white, 20 bins over ±2.5 transit durations. Right, single-event
    S/N of each transit in time order, with 0 and 3σ dotted. Host tiles follow the same order.
coords:
  ra_deg: 294.019785
  dec_deg: 46.995143
identifiers:
- Gaia DR3 2076270655003194240
- Gaia DR3 2105266765182103168
- Gaia DR3 2051295759473814016
- Gaia DR3 2051086409880874112
- Gaia DR3 2128211309412286336
- Gaia DR3 2075374484307610496
- KIC 7939167
- KIC 2156099
- KIC 10016864
- KIC 6470373
- TIC 1880370199
- TIC 1876772137
summary_rows:
- label: signals
  value: 6 on 6 stars
  dim: P = 24.5–169.3 d · 5 K dwarfs, 1 M dwarf
- label: radius and insolation
  value: 0.56–1.51 R⊕
  dim: 0.70–1.01 S⊕ · 4 conservative HZ, 2 optimistic HZ
- label: transits
  value: 6–54 per signal
  dim: MES 5.8–8.4 · max single-event fraction 0.43
- label: aliases
  value: P/2 to P/5 excluded at 2.5–6.7σ
  dim: no ephemeris match to KOIs, TCEs, EBs or field-study signals
- label: vetting
  value: odd–even ≤ 2.6σ · secondary MES ≤ 4.1
  dim: field-study vetter, PSF · end-to-end completeness 50% at S/N 7.8
- label: caveats
  value: 6 of 6
  dim: 169 d centroid 11.5σ off host · 85 d centroid fit failed · seasonal depths fail in 3 · temporal χ²_red 4.9 at 75.8 d
reproduce:
  command: cd findings/code/kbonus-hz-earth-like && python3 alias.py cache && python3 ephemeris.py && python3
    localization.py && python3 known_check.py && python3 figure.py cache ../../assets/kbonus-hz-earth-like
  files:
  - path: findings/code/kbonus-hz-earth-like/catalog.csv
    label: The six signals with their designations and BOI IDs, ephemerides, depths and host parameters
  - path: findings/code/kbonus-hz-earth-like/selection.csv
    label: The 28 repeating Earth-sized habitable-zone signals with all selection quantities; the six flagged
  - path: findings/code/kbonus-hz-earth-like/vetting.csv
    label: Field-study vetting statistics of the six signals, PSF photometry
  - path: findings/code/kbonus-hz-earth-like/alias.py
    label: Single-event depths, P/n alias, odd–even and Kepler-orbit tests
  - path: findings/code/kbonus-hz-earth-like/alias.json
    label: Alias and harmonic test results
  - path: findings/code/kbonus-hz-earth-like/siblings.csv
    label: Other field-study signals on the six hosts
  - path: findings/code/kbonus-hz-earth-like/field-artifact-epochs.json
    label: Field-wide systematic-artifact windows
  - path: findings/code/kbonus-hz-earth-like/ephemeris.py
    label: Ephemeris match against KOIs, DR25 TCEs, Kepler eclipsing binaries and neighbouring signals
  - path: findings/code/kbonus-hz-earth-like/neighbours.csv
    label: Field-study signals on all stars within 300″ of the hosts
  - path: findings/code/kbonus-hz-earth-like/ephemeris.json
    label: Ephemeris match results
  - path: findings/code/kbonus-hz-earth-like/localization.csv
    label: PRF-fit centroids of the six signals
  - path: findings/code/kbonus-hz-earth-like/localization.py
    label: Centroid offsets from every Gaia DR3 source within 15″
  - path: findings/code/kbonus-hz-earth-like/localization.json
    label: Centroid offset results
  - path: findings/code/kbonus-hz-earth-like/holdout-acceptance.json
    label: Sealed-holdout completeness and retention of the field-study detector and vetting
  - path: findings/code/kbonus-hz-earth-like/known_check.py
    label: Known-object search with positive controls
  - path: findings/code/kbonus-hz-earth-like/known_check.json
    label: Known-object search results, 2026-12-11
  - path: findings/code/kbonus-hz-earth-like/figure.py
    label: Figure and host mosaic
  - path: findings/code/kbonus-hz-earth-like/sky.py
    label: Pan-STARRS1 cutout and drawing helpers
  repo: https://github.com/adambetka2/Kepler-Bonus-Survey/tree/f9fb924e0572e49466d40490447eb6adcb30670a
  data_inputs: MAST HLSP kbonus-bkg v1.0 (doi:10.17909/7jbr-w430), LIGHTCURVE_STITCHED of the six hosts; field-study
    tables included in findings/code/kbonus-hz-earth-like; Gaia DR3 and DR4; NASA Exoplanet Archive; ExoFOP; Kepler
    Eclipsing Binary Catalog; TIC 8.2; Pan-STARRS1 DR2
credit:
  observed_by: NASA Kepler (2009–2013); KBonus light curves by J. Martínez-Palomera, C. Hedges and J. Dotson
  measured_by: Adam Betka (@adambetka2)
  found_by: "Adam Betka (@lowgmath on X, @adambetka2 on GitHub)"
data:
  survey: Kepler Bonus background-source light curves (KBonus)
  release: MAST HLSP kbonus-bkg v1.0; Gaia DR3 and DR4
  usage_rules: KBonus CC BY 4.0; Gaia under ESA terms
known_check:
  date: '2026-12-11'
  sources:
  - NASA Exoplanet Archive (ps, cumulative and DR25 KOI, Q1–Q12 to DR25 TCE, toi, Kepler stellar)
  - ExoFOP TOI and CTOI; Kepler Eclipsing Binary Catalog; VSX; ZTF periodic variables; SIMBAD
  - Gaia DR3 variability and non-single-star tables; TIC 8.2; TESScut
  - Skydex checker (macrogrants/skydex 3f71197) at the first host, including NED and ALeRCE
  result: I find no known planet, KOI, TCE, Kepler eclipsing binary, TOI, CTOI, catalogued variable or Gaia DR3
    non-single-star solution on any host. Four hosts are KIC stars that Kepler never targeted; the other two are not
    in the KIC. The TIC 8.2 counterparts have Tmag = 14.8–17.9 and 7–9 TESS sectors each. The nearest catalogued
    signals (K00426.01 at 17.7″; DR25 TCEs at 8.4″ and 11.3″) share no ephemeris with the six. The NED source 1.8″
    from the first host, AllWISE J194049.40+393830.3, blends the host and its G = 15.19 neighbour. I
    recover Kepler-10, TOI-700 and KIC 10417986 as positive controls.
reported_to: not yet
---

## Evidence

I selected the six from the 48,048 Bonus Objects of Interest (BOIs) of a larger Kepler Bonus field study, in which I searched the KBonus light curves of 406,547 background sources, stars that fall in Kepler target apertures but that Kepler did not target (Martínez-Palomera et al. 2023), all of them in SAP photometry and 250,923 also in PSF photometry, and kept vetted periodic signals whose PRF-fit centroid falls on the target star. I required 0.5 ≤ Rp ≤ 1.6 R⊕ (Rogers 2015), an insolation inside the optimistic habitable zone of Kopparapu et al. (2014) for a 1 M⊕ planet and a host with 2600 ≤ Teff ≤ 7200 K, at least three good transits with no single event above half of the MES², and MES ≥ 7.1 in PSF photometry or MES ≥ 5.5 in both reductions with consistent seasonal depths. I computed S = L★/a² from Gaia DR4 FLAME radii and masses and DR3 GSP-Phot temperatures. I rejected signals that match a systematic ephemeris or a Kepler object within 120″, that a sinusoid fits as well as a transit model, or that show a secondary eclipse, an odd–even depth difference above 3σ, a duration above 1.5 times the central-transit value, or a stronger counterpart on a neighbouring star. These cuts reduce 49,199 BOI detections to 47,668 with valid Teff, 1,410 Earth-sized, 260 habitable-zone, 70 vetted and 28 repeating signals, and six that meet the MES criterion.

I remeasured every transit in the public KBonus v1.0 light curves (`alias.py`), and the six depths agree with the catalogued values within 1.0σ. At the epochs that P/2 to P/5 add, I measure depths consistent with zero (≤ 2.4σ) and 2.5–6.7σ below the depth at P. No period is commensurate with the 372.5 d Kepler orbit, and every signal has transits in at least three of the four seasons. I find no ephemeris match, at integer period ratios up to 20, to any KOI, DR25 TCE, Kepler eclipsing binary or field-study signal within 300″ (`ephemeris.py`); field-wide matches occur at the chance rate (p = 0.3–0.94). I recover Kepler-10 c and a Kepler eclipsing binary as positive controls. TESS cannot detect 180–580 ppm transits at Tmag = 14.8–17.9.

## Measured

I designate each signal by its host's KIC number, or by its TIC number for the two hosts that are not in the KIC, with the suffix .01. `catalog.csv` maps each designation to its field-study BOI.

| Signal | P (d) | T0 (BKJD) | Depth (ppm) | Good / observed transits | Max. single-event fraction | MES (PSF, SAP) | Seasonal-depth p (PSF, SAP) |
|---|---:|---:|---:|---:|---:|---|---|
| TIC 1880370199.01 | 159.2482 | 275.0752 | 469 ± 56 | 6 / 6 | 0.40 | 8.4, 7.6 | 0.026, 0.00064 |
| KIC 7939167.01 | 85.3094 | 122.8100 | 449 ± 56 | 11 / 15 | 0.23 | 8.1, 4.4 | 0.68, 0.0069 |
| TIC 1876772137.01 | 169.2894 | 195.1944 | 179 ± 23 | 7 / 8 | 0.43 | 7.8, 5.5 | 0.24, 0.077 |
| KIC 2156099.01 | 83.4965 | 226.8512 | 576 ± 80 | 8 / 10 | 0.43 | 7.2, 4.8 | 0.0004, 0.42 |
| KIC 10016864.01 | 75.7729 | 193.6739 | 422 ± 68 | 13 / 17 | 0.39 | 6.2, 6.3 | 1.0, 0.58 |
| KIC 6470373.01 | 24.4750 | 135.0631 | 358 ± 62 | 39 / 56 | 0.16 | 5.8, 5.7 | 0.36, 0.90 |

I measured depths and MES from single events in PSF photometry and SAP at the same transit times. The maximum single-event fraction is the largest contribution of one transit to the MES². I quote PSF depths; the KBonus SAP depths of these sources exceed them by factors of 1.4–28.

| Signal | Vetting score | Odd–even σ (vetter, v1.0) | Strongest dip outside transit, MES (phase) | Strongest brightening, MES | Temporal χ²_red |
|---|---:|---|---|---:|---:|
| TIC 1880370199.01 | −0.30 | 0.50, 0.36 | 3.15 (0.18) | 3.65 | 0.68 |
| KIC 7939167.01 | −1.40 | 1.70, 0.71 | 2.90 (0.11) | 4.24 | 2.47 |
| TIC 1876772137.01 | −1.42 | 0.74, 0.41 | 3.80 (0.47) | 5.02 | 0.89 |
| KIC 2156099.01 | −1.98 | 1.79, 2.57 | 3.58 (0.03) | 4.17 | 2.34 |
| KIC 10016864.01 | −2.00 | 0.25, 1.37 | 3.27 (0.25) | 5.01 | 4.91 |
| KIC 6470373.01 | −2.11 | 0.45, 0.77 | 4.12 (0.65) | 4.66 | 2.88 |

I list the field-study vetting statistics in PSF photometry; `vetting.csv` also holds the model comparisons and durations. The sealed policy retains signals with score ≥ −2.16, and three of the six lie within 0.2 of the cut. The odd–even column gives the vetter fit (its box-model value where the fit failed) and my remeasurement in KBonus v1.0. The strongest brightening exceeds the strongest dip outside transit in every light curve, so I detect no secondary eclipse, and a transit model fits better than a ramp or a sudden pixel-sensitivity dropout in all six. The temporal χ²_red measures how consistently the individual transits contribute to the MES (Seader et al. 2013).

## Inferred

| Signal | Rp (R⊕) | S (S⊕) | Habitable zone | Teff (K) | R★ (R☉) | M★ (M☉) | d (pc) | G |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| TIC 1880370199.01 | 1.38 ± 0.12 | 0.70 | conservative | 4922 | 0.585 | 0.691 | 1996 | 18.38 |
| KIC 7939167.01 | 1.45 ± 0.13 | 1.01 | optimistic | 4196 | 0.627 | 0.654 | 954 | 17.60 |
| TIC 1876772137.01 | 0.95 ± 0.07 | 0.75 | conservative | 4867 | 0.649 | 0.702 | 1540 | 17.49 |
| KIC 2156099.01 | 1.51 ± 0.13 | 0.78 | conservative | 4011 | 0.578 | 0.599 | 542 | 16.88 |
| KIC 10016864.01 | 1.39 ± 0.12 | 0.96 | optimistic | 4002 | 0.621 | 0.660 | 464 | 16.55 |
| KIC 6470373.01 | 0.56 ± 0.06 | 0.73 | conservative | 3301 | 0.273 | 0.252 | 90 | 16.02 |

I derived Rp from the PSF depth and the FLAME stellar radius, assuming an undiluted signal on the host and a circular orbit. All six hosts have Gaia DR4 RUWE = 0.94–1.06.

## Confidence

I cannot validate these signals with Kepler Bonus data alone. The hosts are G = 16.0–18.4 background stars, and Earth-sized planets produce transits of only 180–580 ppm on them, giving MES = 5.8–8.4, far below the S/N of 15 that my validation protocol requires. I list each caveat below and regard all six as transit-like signals of undetermined origin.

| Signal | Caveats |
|---|---|
| TIC 1880370199.01 | Host 2.0″ from the Kepler target KIC 4575220 (G = 15.19); centroid offset 2.4σ from the host and 4.4σ from the target. SAP seasonal depths inconsistent (p = 0.00064). |
| KIC 7939167.01 | Host 26.4″ from KIC 7939145 (Kp = 6.45); PRF centroid fit failed (χ²/dof = 675). Depth scatter χ² = 36.5 for 14 dof. SAP MES 4.4; SAP seasonal depths inconsistent (p = 0.0069). |
| TIC 1876772137.01 | Centroid 3.7″ north of the host, 11.5σ (9.7σ with χ²-scaled errors); 4.9σ from the Kepler target KIC 2708489 (G = 14.14, 4.1″) and 3.3σ from a G = 14.81 star (7.9″). |
| KIC 2156099.01 | PSF seasonal depths inconsistent (p = 0.0004); depth scatter χ² = 33.9 for 9 dof; odd–even difference 2.6σ; strongest transit coincident with a rejected 481 d SAP signal. |
| KIC 10016864.01 | Vetter temporal χ²_red = 4.9, although the KBonus v1.0 single-event depths scatter as expected (χ² = 18.1 for 16 dof). Centroid 0.5σ from the host and ≥ 5σ from every other source; P/2 and P/3 excluded at 2.5σ. |
| KIC 6470373.01 | Centroid constrains Dec only (σRA = 150″) and does not exclude the Kepler target KIC 6470362 (G = 15.28, 7.2″). P/2 excluded at 2.5σ. |

Where a Kepler target is the alternative source, I estimate a diluted depth of 8–180 ppm on it, below the sensitivity of the Kepler pipeline, so the absence of a TCE does not exclude it. PSF and SAP photometry share pixels, so their agreement rules out a PSF-fit artifact but does not constitute an independent detection.

I calibrated the field-study detector and vetting on a sealed holdout of 31,071 light-curve searches containing injected planets (including 0.5–2 R⊕ habitable-zone planets on K and M dwarfs), known Kepler planets, eclipsing binaries and null light curves; I tuned the vetting on a separate sample and applied it to the holdout once (`holdout-acceptance.json`). I define completeness as the fraction of injected planets that the search detects and the vetting retains (Christiansen et al. 2013; Thompson et al. 2018).

| Sealed holdout | PSF | SAP |
|---|---:|---:|
| Injected planets at S/N ≥ 7.1 detected | 90.1% of 1,919 | 86.7% of 2,433 |
| End-to-end completeness at S/N 8.5, 12 | 63%, 94% | 53%, 90% |
| S/N at 50%, 90% end-to-end completeness | 7.8, 10.9 | 8.3, 12.0 |
| Retained: known Kepler planets | 96.8% | 99.0% |
| Retained: injected eclipsing binaries, undiluted, blended | 44.3%, 72.9% | 46.3%, 48.8% |
| Retained: Kepler eclipsing binaries, KOI false positives on neighbouring stars | 22.5%, 49.8% | 26.8%, 47.5% |
| Null light curves retaining a false alarm | 6.7% | 10.8% |

The six lie at detection MES 7.1–8.0 in PSF photometry, near the 50% completeness point. The retention rates do not give the reliability of this selection, which depends on the frequency of each false-positive class among background K and M dwarfs.

## Left out

The other 22 repeating Earth-sized habitable-zone signals, below the MES criterion (`selection.csv`), and five in which a single transit contributes more than half of the MES².

## Open questions

- Pixel-level models of the 169 d and 85 d signals, including the wings of the Kp = 6.45 star.
- An independent transit search with different detrending, and TRICERATOPS false-positive probabilities.
- Photometry more precise than KBonus at G = 16–18.

## Reproduce

- Code in `findings/code/kbonus-hz-earth-like`; the KeplerX pipeline in the Kepler-Bonus-Survey repository at f9fb924. Inputs: the KBonus v1.0 light curves from MAST and the field-study tables included with the code.
- Python 3.11.15, numpy 2.4.6, pandas 3.1.2, scipy 1.17.1, astropy 8.0.3, pillow 13.0.0; rerun on 2026-12-11. The Skydex checker (3f71197) passes its duplicate, schema and code checks.

## Corrections

- 2026-12-12: I name the six signals by their hosts' KIC numbers (TIC for the two hosts that are not in the KIC) with the suffix .01, in place of their Gaia DR3-based BOI IDs, and list the page under Exoplanets. Measurements are unchanged; the figure changes only in its panel labels.
