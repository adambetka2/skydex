# Rebuild the 20 annual eclipse timings of TIC 83624200

Run from this directory with Python 3.13. [reduce_timings.py](reduce_timings.py) fetches about 2.4 MB from the three archives and checks each SHA-256 digest before fitting the light curves. No survey photometry is bundled.

```sh
python -m pip install numpy==2.4.4 scipy==1.17.1 pandas==3.0.3 astropy==8.0.0 astropy-iers-data==0.2026.6.22.1.23.34
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python reduce_timings.py --output reduced
```

Use `--qlp FILE`, `--asas FILE` and `--ztf FILE` for archived local copies. The exact URLs and hashes are at the top of the script. The IRSA query can change with data releases. If the archive returns different bytes the reduction stops. The parent directory includes the measured timings and exposure weights for an offline replay.

### Inputs and cuts

- [MIT TESS QLP at MAST](https://archive.stsci.edu/hlsp/qlp) sector 57 provided 10,250 clean `DET_FLUX` measurements. The 100-bin median eclipse profile at Gaia's short period has minima at phases 0.185 and 0.685 relative to BJD TDB 2458500.0. We use the same shape in both surveys.
- [ASAS-SN Sky Patrol V3 star 7146575](https://asassn-v3.ifa.hawaii.edu/v3/r/323dcb2d955c0a18/stars/7146575/lc?format=csv&product=sub_ref) supplied 6,216 difference-photometry measurements in V and g. Quality, group and outlier cuts retain 5,438. The yearly fits use 5,423. The `sub_ref` release is `545c5a6c6a4598b7`, serve ID `323dcb2d955c0a18`. [Sky Patrol credits](https://asassn-v3.ifa.hawaii.edu/docs/citation.html) include Shappee et al. (in preparation), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48).
- [ZTF DR24 at NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html) returned 2,209 rows in a 3″ cone. We require object centers within 1.5″ and clean flags, deduplicate by filter and exposure, and convert exposure midpoints at Palomar to BJD TDB. Group and quality cuts retain 1,745 rows, of which 1,743 enter annual fits.

### Checks

[timing.py](timing.py) fits one shift per year with a free baseline and nonnegative depth per eligible instrument group. Half-minute search steps span ±33.5 minutes for ASAS-SN and ±75 minutes for ZTF. The uncertainty is half the central 68% interval from 399 whole-night bootstrap resamples, seed 437393233 plus the year. For each annual prediction, we average the fixed Gaia delay using exposure sensitivities after fitting the group baselines and depths.

The reduction checks [annual.csv](../annual.csv) and all 7,166 rows of [weights.csv](../weights.csv). Year and frame counts must match exactly. Absolute tolerances are 0.00001 minute for shifts, errors and predictions, 0.000002 day for effective dates, 0.00000002 day for exposure dates and 0.0000001 for weights.

The script also checks all 53 yearly measurements in [splits.csv](../splits.csv) and reports the six corresponding χ² gains for the individual minima and separate ZTF g and r fits. These fits reuse observations from the two main measurements.
