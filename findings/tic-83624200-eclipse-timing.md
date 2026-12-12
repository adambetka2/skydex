---
id: tic-83624200-eclipse-timing
name: Two surveys link TIC 83624200’s eclipses to Gaia’s 1,326.68-day orbit
short_description: Both surveys saw the eclipses arrive late in 2021 and early in 2022.
claim: Gaia already published both periods. We find that the timing shifts of the 0.260389-day eclipses follow the 1,326.68-day orbit in two independent surveys, ASAS-SN and ZTF.
claim_type: link
kind: eclipsing binary timing
moving: false
discoverer: "Rob Sneiderman (@Robby955)"
discovered_date: "2026-12-12"
viewer: figure
coords: {ra_deg: 3.43663013, dec_deg: 61.02424906}
identifiers: ["TIC 83624200", "Gaia DR4 429610017964782976", "Gaia DR3 429610017964782976", "ASASSN-V J001344.78+610127.2", "ASASSN-V J001344.76+610127.2", "ZTF J001344.78+610127.3", "2MASS J00134478+6101270", "UCAC4 756-002722"]
images:
  fov_arcsec: 90
  survey: auto
  figure: findings/assets/tic-83624200-eclipse-timing/timing.webp
  figure_caption: "Dots show annual eclipse shifts relative to a constant period. Orange diamonds show the prediction from Gaia’s orbit at the observed times. Positive means late. Bars show 68% timing uncertainties."
summary_rows:
  - {label: "ASAS-SN timing fit", value: "χ² 145.49 → 26.59", dim: "12 years, 10 degrees of freedom"}
  - {label: "ZTF timing fit", value: "χ² 158.80 → 8.42", dim: "8 years, 6 degrees of freedom"}
  - {label: "Interpretation", value: "Candidate timing link", dim: "Gaia listed both periods"}
reproduce:
  command: python3 findings/code/tic-83624200-eclipse-timing/replay.py
  files:
    - {label: "Methods and Gaia queries", path: findings/code/tic-83624200-eclipse-timing/README.md}
    - {label: "Timing test and comparison orbits", path: findings/code/tic-83624200-eclipse-timing/replay.py}
    - {label: "Timing plot code", path: findings/code/tic-83624200-eclipse-timing/plot.py}
    - {label: "Gaia parameters", path: findings/code/tic-83624200-eclipse-timing/gaia.json}
    - {label: "20 annual eclipse timings", path: findings/code/tic-83624200-eclipse-timing/annual.csv}
    - {label: "Exposure times and sensitivities", path: findings/code/tic-83624200-eclipse-timing/weights.csv}
    - {label: "442 comparison orbits", path: findings/code/tic-83624200-eclipse-timing/controls.csv}
    - {label: "Separate minima and ZTF filters", path: findings/code/tic-83624200-eclipse-timing/splits.csv}
    - {label: "Archive reduction instructions", path: findings/code/tic-83624200-eclipse-timing/reduction/README.md}
    - {label: "Rebuild the annual timings", path: findings/code/tic-83624200-eclipse-timing/reduction/reduce_timings.py}
    - {label: "Eclipse fitting and night bootstrap", path: findings/code/tic-83624200-eclipse-timing/reduction/timing.py}
    - {label: "Gaia source check and archive links", path: findings/code/tic-83624200-eclipse-timing/source/README.md}
    - {label: "Source check and plot code", path: findings/code/tic-83624200-eclipse-timing/source/check.py}
    - {label: "Gaia field", path: findings/code/tic-83624200-eclipse-timing/source/field.csv}
    - {label: "Gaia visits", path: findings/code/tic-83624200-eclipse-timing/source/visits.csv}
  data_inputs: "Gaia DR4 NSS and epoch photometry, TESS QLP sector 57, ASAS-SN Sky Patrol V3 star 7146575 and ZTF DR24 at IRSA."
credit:
  observed_by: "ESA Gaia and DPAC, NASA TESS and MIT QLP, ASAS-SN, Zwicky Transient Facility and NASA/IPAC IRSA"
  measured_by: "Rob Sneiderman (@Robby955)"
  found_by: "Gaia published both periods. Rob Sneiderman measured their timing link in ASAS-SN and ZTF."
data:
  survey: "Gaia, TESS, ASAS-SN, ZTF"
  release: "Gaia DR4, MIT QLP at MAST, ASAS-SN Sky Patrol V3, ZTF DR24"
  usage_rules: "Derived measurements from public archives. Survey credits, links and release identifiers in the methods."
known_check:
  date: "2026-12-12"
  sources: ["Gaia DR4 NSS", "SIMBAD", "VSX 706659", "ASAS-SN", "Chen et al. 2020", "Chan et al. 2022", "Vaessen et al. 2024", "Russell AS-032", "Mahy et al. 2026", "Skydex"]
  result: "The variability and both periods were known. The searches found no earlier object-specific report of this timing link. Some candidate lists remain incomplete."
reported_to: "not yet"
---

## Evidence

[Gaia DR4](https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+source_id%2Csolution_type%2Cperiod%2Cperiod_error+FROM+gaiadr4.nss_two_body_orbit+WHERE+source_id%3D429610017964782976) already listed **0.260389-day eclipses** and a **1,326.68 ± 15.86 day orbit** for TIC 83624200. We tested whether the longer orbit predicts when those eclipses arrive.

**Two independent surveys saw the predicted switch from late to early.** In 2021 the eclipses arrived 13.9 minutes late in ASAS-SN and 12.6 minutes late in ZTF, relative to each survey’s constant-period fit. In 2022 they arrived 2.9 and 9.1 minutes early. The comparison uses every usable year, including the years with larger residuals.

![Annual ASAS-SN and ZTF timing shifts with the fixed Gaia prediction](assets/tic-83624200-eclipse-timing/timing.webp)

## Measured

We measured the two surveys separately using the same eclipse shape from TESS sector 57. We fixed the orbit, phase, sign and amplitude before measuring the ground timings. Each survey fits only its own epoch and mean period in each timing model. The [annual measurements](code/tic-83624200-eclipse-timing/annual.csv) include uncertainties from resampling whole nights.

- **ASAS-SN, 2015–2026.** Including the predicted delay reduces χ² from 145.49 to 26.59 for 10 degrees of freedom. Reversing the delay raises it to 495.38.
- **ZTF, 2018–2025.** The same prediction reduces χ² from 158.80 to 8.42 for 6 degrees of freedom. Reversing the delay raises it to 584.12.

Both eclipse minima favor the prediction when measured separately in each survey. So do the ZTF green and red observations. Dropping any single year still leaves a χ² improvement of at least 52.29 in ASAS-SN and 75.46 in ZTF.

**Which star fades?** Across 110 Gaia visits, the bright source loses a median 4.90% and 5.87% of its baseline G light in the two eclipse windows. The five cataloged neighbors within 15″ together supply only 1.93% of that baseline in mean G light. The nearest neighbor, 3.04″ away, shows no median dip in 16 simultaneous eclipse visits. We used the ZTF timing fit to place the windows, so this [source check](code/tic-83624200-eclipse-timing/source/README.md) does not provide a third timing test.

![Gaia light curve of the bright source and light available from neighbors](assets/tic-83624200-eclipse-timing/source.webp)

## Inferred

The timing link is consistent with an eclipsing pair orbiting a third star. When the pair is farther away its light takes longer to arrive. We assumed that Gaia measured the third star’s velocity and used the catalog mass ratio to predict the pair’s motion on the opposite side of the orbit. Gaia flags those masses with a [warning](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_masses.html). The physical configuration remains open.

## Confidence

Of 505 Gaia matches, 60 had been studied in earlier rounds. Of the remaining 445, 152 had usable timing tests and 35 passed the robustness checks. Fifteen of those had adequate independent data and ten replicated, including previously reported systems. We chose this target after reviewing replication, source location and prior work.

The target’s orbit outperformed all 442 other catalog curves tested on the same observations in each survey. Nearby phases can also fit well. ASAS-SN has excess scatter, with χ² of 26.59 for 10 degrees of freedom. The [comparisons](code/tic-83624200-eclipse-timing/README.md) give no calibrated discovery probability.

[VSX 706659](https://www.aavso.org/vsx/index.php?view=detail.top&oid=706659) lists an eclipsing binary. [Chen et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/249/18) classified the ZTF source as RS CVn at half the short period. We checked aliases, SIMBAD, [Chan et al.](https://arxiv.org/abs/2112.03306), [Vaessen et al.](https://arxiv.org/abs/2312.08529), Skydex and available material from [Russell AS-032](https://slopdealer.com/research/papers/as-032/) and [Mahy et al.](https://arxiv.org/html/2612.04293v1#S2). We found no earlier report connecting these timing shifts to this orbit. Incomplete candidate lists leave priority open.

## Left out

Quality, matching and group-size cuts left 5,423 of 6,216 ASAS-SN exposures and 1,743 of 2,209 ZTF rows in the annual fits. TESS supplied the template. ASAS-3 and KELT yielded no matched light curve for this target.

## Open questions

Do new eclipse timings continue to follow the prediction? Velocities of the eclipsing components could test the assumed geometry. Starspots, unresolved blends and dynamical timing changes remain possible.

## Reproduce

See the [offline replay and catalog queries](code/tic-83624200-eclipse-timing/README.md) and [light-curve reduction](code/tic-83624200-eclipse-timing/reduction/README.md). From the repository root, run both plots with the listed dependencies.

```sh
python3 findings/code/tic-83624200-eclipse-timing/replay.py --plot timing.webp
python3 findings/code/tic-83624200-eclipse-timing/source/check.py --plot source.webp
```

Data come from ESA Gaia and DPAC, [NASA TESS and MIT QLP at MAST](https://archive.stsci.edu/hlsp/qlp), [ZTF at NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html) and [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html) release `545c5a6c6a4598b7`, serve ID `323dcb2d955c0a18` (Shappee et al. in preparation, [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9), [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48)).

## Corrections

None.
