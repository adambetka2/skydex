"""Timing check using only missing GSC rows. Run after sweep.py and sweep.py --events."""

from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import requests

cache = Path("cache")
reference = {"Cen_X-3": 5, "SMC_X-1": 4, "OAO_1657-415": 4, "Cyg_X-3": 0}
lags = pd.read_csv("lags.csv").set_index("source")
lags = lags[~lags.index.str.contains(":")]
assert len(lags) == 107
stable = lags[
    (lags.early_lag == lags.late_lag) & (lags.early_r > 0.25) & (lags.late_r > 0.25)
].early_lag
assert stable.loc[list(reference)].to_dict() == reference
gaps = {}
bat = {}
for name in lags.index:
    x = np.loadtxt(cache / f"{name}.txt")
    assert np.all(np.diff(x[:, 0]) == 1) and np.all(x[:, 0] % 1 == 0.5)
    assert np.all(np.isfinite(x[:, 4]))
    blank = x[:, 4] == 0
    assert np.all(x[blank, 1:7] == 0)
    gaps[name] = pd.Series(blank, index=x[:, 0].astype(int))
    bat[name] = pd.Series(~(x[:, 8] > 0), index=gaps[name].index)
    if name == "Cen_X-3":
        print(
            "MJD, GSC 4-10 and error",
            x[(x[:, 0] > 57036) & (x[:, 0] < 57047)][:, [0, 3, 4]],
        )

common = sorted(
    set.intersection(*(set(gaps[n].index[gaps[n]] - k) for n, k in reference.items()))
)
edges = sorted({d + delta for d in common for delta in (-1, 1)} - set(common))


def listing(d):
    path = f"/FTP/maxi/data/obs/MJD{d // 1000 * 1000}/MJD{d}/events"
    url = "https://heasarc.gsfc.nasa.gov" + path + "/"
    file = cache / f"events-{d}.html"
    if not file.exists():
        response = requests.get(url, timeout=30)
        response.raise_for_status()
        file.write_bytes(response.content)
    data = file.read_text()
    assert (
        f"<h1>Index of {path}</h1>" in data
        and "<hr></pre>" in data
        and "Parent Directory" in data
    )
    return dict(
        mjd=d,
        group="joint gap" if d in common else "adjacent",
        low='href="gsc_low/"' in data,
        med='href="gsc_med/"' in data,
        url=url,
        sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
    )


with ThreadPoolExecutor(3) as pool:
    checks = pd.DataFrame(pool.map(listing, sorted(common + edges)))
checks.to_csv("directories.csv", index=False)
print(checks.groupby(["group", "low", "med"]).size())
print("common", common)
print(
    "joint gaps with low-rate files",
    checks[checks.low & (checks.group == "joint gap")].mjd.tolist(),
)
confirmed = checks[(checks.group == "joint gap") & ~checks.low].mjd.to_numpy()
rows = []
for name, x in gaps.items():
    # Compare the same dates for every lag. No flux or hardness ratios enter this score.
    dates = np.array(
        [d for d in common if x.index.min() + 12 <= d <= x.index.max() - 12]
    )
    absent = np.intersect1d(dates, confirmed)
    k = np.arange(-12, 13)
    score = x.to_numpy()[dates[:, None] + k - x.index.min()].sum(axis=0)
    best = k[score == max(score)]
    pred = int(stable.get(name, 0))
    group = (
        "reference"
        if name in reference
        else ("flux prediction" if name in stable else "unselected")
    )
    rows.append(
        dict(
            source=name,
            group=group,
            days=len(dates),
            zero=score[12],
            best=max(score),
            best_shifts=";".join(map(str, best)),
            unique=len(best) == 1,
            flux_shift=pred if name in stable else "",
            at_prediction=score[pred + 12] if name in stable else "",
            empty_archive=len(absent),
            empty_zero=x.loc[absent].sum(),
            empty_pred=x.loc[absent + pred].sum() if name in stable else "",
        )
    )
result = pd.DataFrame(rows)
result.to_csv("gaps.csv", index=False)
held = result[result.group == "flux prediction"]
print(held.to_string(index=False))
print(
    held[
        ["days", "zero", "at_prediction", "empty_archive", "empty_zero", "empty_pred"]
    ].sum()
)
print(
    "unique matching predictions",
    sum(held.unique & (held.best_shifts == held.flux_shift.astype(str))),
)
print(
    "other targets, unique matching all gaps",
    result[
        (result.group == "unselected") & result.unique & (result.days == result.best)
    ].best_shifts.value_counts(),
)

# Keep each source's flux-derived shift fixed. Translate the entire 16-date
# pattern together over the common span so that nearby blank days stay grouped.
predictions = stable.drop(list(reference))
stop = min(gaps[n].index.max() - k for n, k in predictions.items()) + 1
start = max(gaps[n].index.min() for n in predictions.index)
assert confirmed.min() >= start and confirmed.max() < stop and predictions.min() > 0
offsets = np.arange(stop - start)
test_days = start + (confirmed[:, None] + offsets - start) % (stop - start)
counts = {}
for label, masks in [("gsc", gaps), ("bat", bat)]:
    for align in (False, True):
        byday = sum(
            masks[n]
            .loc[np.arange(start, stop) + (k if align else 0)]
            .to_numpy(dtype=int)
            for n, k in predictions.items()
        )
        counts[label + ("_shifted" if align else "_unshifted")] = byday[
            test_days - start
        ].sum(axis=0)
rot = pd.DataFrame(dict(offset=offsets, **counts))
rot.to_csv("rotations.csv", index=False)
print(
    "observed",
    rot.iloc[0].to_dict(),
    "largest other alignments",
    rot.iloc[1:].max().to_dict(),
)
print(
    "fresh Cen X-3 series",
    pd.read_csv("aperture_lag.csv")
    .query("source=='Cen_X-3' and sample=='fresh'")[["lag", "rho_lag"]]
    .to_numpy()
    .tolist(),
)
