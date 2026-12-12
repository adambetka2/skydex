# Reproduce the TIC 83624200 timing test

Gaia DR4 listed both periods. The measurement here is the agreement of annual eclipse timing shifts in ASAS-SN and ZTF with a prediction from the long orbit. This directory reproduces the single target and comparisons on its sampling. The other targets’ photometry and the full search are outside this replay.

## Offline replay

Use Python 3.13 from this directory. The numerical replay requires NumPy and Astropy. The figures also use Matplotlib and Pillow with WebP support. These were the tested versions.

```sh
python3 -m pip install numpy==2.4.4 astropy==8.0.0 matplotlib==3.10.9 pillow==12.2.0
python3 replay.py --plot timing.webp
python3 source/check.py --plot source.webp
```

[Rebuild the timing measurements](reduction/README.md) from the original TESS, ASAS-SN and ZTF light curves, or [check the source](source/README.md) against the Gaia catalog and epoch photometry. Both procedures include checks against the attached files. The offline replay starts at the derived measurements.

## Catalog inputs

Use the [Gaia archive](https://gea.esac.esa.int/archive/) to check [gaia.json](gaia.json). Keep source IDs as strings or exact 64-bit integers.

```sql
SELECT source_id, solution_type, period, period_error, t_periastron,
       eccentricity, arg_periastron, semi_amplitude_primary
FROM gaiadr4.nss_two_body_orbit
WHERE source_id = 429610017964782976
```

```sql
SELECT source_id, m1, m2, fluxratio, combination_method, flag
FROM gaiadr4.nss_masses WHERE source_id = 429610017964782976
```

The short period is 0.2603892872 d. For the [AstroSpectroSB1 solution](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html) the period is 1326.684 ± 15.858 d, eccentricity 0.36560, argument of periastron 305.664°, velocity semi-amplitude 16.5406 km/s and periastron 192.1515 d after J2017.5 TCB. We convert that epoch to TDB, solve Kepler’s equation and divide the radial displacement by the speed of light. We assume the spectrum traces the star opposite the eclipsing pair. The pair's delay then equals the velocity source's delay times −m₁/m₂ = −0.70650. Gaia assigns the masses [warning M](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_masses.html). The test conditions on these catalog values and does not propagate their uncertainties.

## What the plot measures

- [annual.csv](annual.csv) contains one shift per calendar year from fits to both minima together. Times are BJD TDB. Shifts, predicted delays and errors are minutes. Positive means late. Each error is half the central 68% interval from 399 resamples of whole nights.
- [weights.csv](weights.csv) gives observation times and the sensitivity of each yearly timing estimator to a delay at each exposure. The coefficients sum to one within a survey-year. They can be negative after fitting group baselines and depths. We use the weighted delay at the observed times to avoid treating the entire year as one exposure.
- In each survey we fit a constant epoch and mean period to the measured shifts. We repeat the fit after subtracting the prediction. Both fits have two free parameters. The plot shows the measured and predicted series after removing their respective weighted straight lines. Error bars show the original annual uncertainties. The predictions use the catalog phase, sign and scale throughout.
- [splits.csv](splits.csv) contains the 53 usable annual measurements for the two minima separately and the ZTF g and r subsets. The gain over a linear clock is 22.08 and 90.32 for the ASAS-SN minima, 42.98 and 73.02 for the ZTF minima, and 60.79 and 110.22 for g and r. The i band supplied only one year. These are correlated checks.

## How specific is the match?

Adding two minutes of timing uncertainty in quadrature still gives χ² improvements of 63.24 for ASAS-SN and 53.52 for ZTF. Dropping the most influential year leaves gains of 52.29 and 75.46, respectively. Reversing the sign of the predicted delay makes both fits worse than a constant period.

[controls.csv](controls.csv) holds the other 442 catalog orbits with mass estimates in the new sample. The replay evaluates every one on this target's exposure times with its own catalog amplitude. Only one comparison orbit was assigned before screening, the next ID after sorting by SHA-256 of `survey505-v1/` plus the decimal Gaia ID. The full comparison is a diagnostic. The same other orbit ranks second in both surveys, gaining 108.39 and 114.13 against linear timing. The target gains 118.90 and 150.37.

Shifting the prediction by 1 through 4095 steps of 1/4096 cycle gives 205 better fits to ASAS-SN and 37 to ZTF. We kept the catalog phase. Nearby phases are correlated and the surveys share a template, a prediction and some observing years. Neither the ranks nor the χ² changes measure a survey-wide false alarm rate.

## Selection and data credit

The initial query returned 505 sources.

```sql
SELECT e.source_id, e.frequency, n.period, n.eccentricity
FROM gaiadr4.vari_eclipsing_binary AS e
JOIN gaiadr4.nss_two_body_orbit AS n ON e.source_id = n.source_id
WHERE n.solution_type = 'AstroSpectroSB1'
```

We set aside 60 previously studied objects. Of the remaining 445, two lacked catalog mass estimates, five lacked QLP data, 277 lacked a qualifying two-minimum template and nine had insufficient ground data. The main ASAS-SN test required at least five usable years and a χ² gain of at least nine against a linear clock and each of five alternatives (the velocity source, a preassigned orbit, annual and biennial curves, and alternating years). Of 152 scored targets, 61 passed and 35 survived further checks including direct photometry, separate minima, extra timing noise and year omissions.

We fixed the primary ordering before testing independent surveys. ZTF required at least five usable years and a gain of at least nine over both linear timing and the assigned orbit. Of the 35 robust targets, 15 had enough independent coverage and ten passed in at least one other survey, including previously reported systems. TIC 83624200 ranked 11th in the initial ordering. We chose it for this report after inspecting replication, source checks and prior work.

We used ESA Gaia data processed by DPAC, NASA TESS data from [MIT QLP at MAST](https://archive.stsci.edu/hlsp/qlp), [ZTF at NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html) and [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html). The primary ASAS-SN series is release `545c5a6c6a4598b7`, serve ID `323dcb2d955c0a18`. The direct-photometry screening check used release `85548276addd484b`, serve ID `db0f41e10a70de2f`. See Shappee et al. (in preparation), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48).
