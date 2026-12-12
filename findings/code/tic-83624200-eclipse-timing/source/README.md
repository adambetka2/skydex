# Which Gaia source dims?

Run from this directory with NumPy and Astropy. The optional figure needs Matplotlib and Pillow with WebP support.

```sh
python3 check.py --plot source.webp
```

The script fits an epoch and a linear drift to the eight annual ZTF timings in [annual.csv](../annual.csv) after subtracting the predicted delays. It applies that clock and the [Gaia orbit](../gaia.json) to Gaia G visits, with no phase adjustment from their brightness. The TESS sector 57 template sets the centers at phases 0.185 and 0.685. Each window extends 0.045 cycles on either side. Baseline visits are more than 0.15 cycles from both centers.

The 41 baseline visits and the two eclipse samples of 6 and 11 visits give median losses of 4.90% and 5.87%. The five neighbors' catalog mean fluxes sum to 1.93% of that same baseline. This comparison uses mean light and cannot exclude an unresolved source. The nearest neighbor has 29 baseline and 5 and 11 eclipse matches. Its medians rise slightly (+0.73% and +0.61%). The source check uses Gaia's own orbital solution and does not supply an independent timing detection.

## Check against the archive

Save the [Gaia DR4 15″ field query](https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+source_id%2Cra%2Cdec%2Cphot_g_mean_mag%2Cphot_g_mean_flux+FROM+gaiadr4.gaia_source+WHERE+1%3DCONTAINS%28POINT%28%27ICRS%27%2Cra%2Cdec%29%2CCIRCLE%28%27ICRS%27%2C3.436630132609917%2C61.02424906486929%2C0.004166666667%29%29) as `catalog.csv`. Download the [ESA Gaia DR4 epoch photometry partition](https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=02332/sector_001/EpochPhotometry_02332_001_019.parquet) as `epoch.parquet` (226 MB). Use PyArrow to extract only these two sources from row group 1 (zero-based).

```python
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as csv
import pyarrow.parquet as pq

table = pq.ParquetFile("epoch.parquet").read_row_group(
    1, columns=["source_id", "g_obs_time", "g_n_obs", "g_flux", "g_flux_error"]
)
ids = pa.array([429610017964782976, 429610017959617408])
csv.write_csv(table.filter(pc.is_in(table["source_id"], value_set=ids)), "epochs.csv")
```

```sh
python3 check.py --archive catalog.csv epochs.csv
```

This remeasures the separations and flux ratios in [field.csv](field.csv) and checks all rows of [visits.csv](visits.csv). Both tables express G flux relative to the target's catalog mean. The reduction retains finite times, positive flux and uncertainty, and at least five CCD measurements. It converts Gaia times from TCB to TDB, groups consecutive observations up to 60 seconds apart by their medians, and pairs each target visit to its nearest neighbor observation within 60 seconds. Missing matches use `nan`. The time offset is neighbor minus target. All Gaia data are from ESA and DPAC.
