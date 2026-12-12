"""Test the fixed Gaia prediction against two independent sets of annual timings."""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from astropy.time import Time

HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


def delay(time, model):
    """Eclipsing-pair delay in minutes for a vector of BJD TDB values."""
    period = float(model["period"])
    e = float(model["eccentricity"])
    omega = np.deg2rad(float(model["arg_periastron"]))
    epoch = Time(
        2457936.875 + float(model["t_periastron"]), format="jd", scale="tcb"
    ).tdb.jd
    mean = 2 * np.pi * ((np.asarray(time) - epoch) / period % 1)
    anomaly = np.full_like(mean, np.pi)
    for _ in range(20):
        step = (anomaly - e * np.sin(anomaly) - mean) / (1 - e * np.cos(anomaly))
        anomaly -= step
        if np.max(np.abs(step)) < 1e-12:
            break
    np.testing.assert_allclose(anomaly - e * np.sin(anomaly), mean, rtol=0, atol=1e-12)
    root = np.sqrt(1 - e**2)
    displacement = (np.cos(anomaly) - e) * np.sin(omega) + root * np.sin(
        anomaly
    ) * np.cos(omega)
    light_minutes = (
        float(model["semi_amplitude_primary"])
        * period
        * 1440
        * root
        / (2 * np.pi * 299792.458)
    )
    # The Gaia velocity source and eclipsing pair move on opposite sides.
    return -float(model["m1"]) / float(model["m2"]) * light_minutes * displacement


def timings(records):
    columns = ("bjd_effective", "shift_min", "error_min", "predicted_min")
    return np.array([[float(r[k]) for k in columns] for r in records])


def residuals(values, floor=0):
    """Fit a separate epoch and mean period to each input column."""
    t, y, err, p = values.T
    s = np.hypot(err, floor)
    x = np.column_stack((np.ones(len(t)), (t - t.mean()) / 365.25))
    data = np.column_stack((y, p))
    coeff = np.linalg.lstsq(x / s[:, None], data / s[:, None], rcond=None)[0]
    measured, predicted = (data - x @ coeff).T
    return measured, predicted, s


def scores(values, floor=0):
    y, p, s = residuals(values, floor)
    linear = np.sum((y / s) ** 2)
    orbit = np.sum(((y - p) / s) ** 2)
    return linear, orbit, linear - orbit


def check_survey(name, data, model, controls, exposures, expected):
    records = [r for r in data if r["survey"] == name]
    years = np.array([int(r["year"]) for r in records])
    np.testing.assert_array_equal(years, np.arange(*expected[0]))
    values = timings(records)
    blocks = [exposures[name, r["year"]] for r in records]
    sizes = [len(b) for b in blocks]
    np.testing.assert_array_equal(sizes, [int(r["frames"]) for r in records])
    t, w = np.concatenate(blocks).T
    starts = np.cumsum([0] + sizes[:-1])
    np.testing.assert_allclose(np.add.reduceat(w, starts), 1, atol=1e-10, rtol=0)

    def predict(orbit):
        return np.add.reduceat(delay(t, orbit) * w, starts)

    prediction = predict(model)
    np.testing.assert_allclose(prediction, values[:, 3], atol=1e-7, rtol=0)
    values[:, 3] = prediction
    linear, orbit, gain = scores(values)
    y, p, s = residuals(values)
    reverse = np.sum(((y + p) / s) ** 2)
    worst = min(scores(np.delete(values, j, axis=0))[2] for j in range(len(values)))
    floor = scores(values, 2)[2]
    other = values.copy()
    gains = {}
    for control in controls:
        other[:, 3] = predict(control)
        gains[control["source_id"]] = scores(other)[2]
    best = max(gains.values())
    assigned = gains[model["wrong_orbit_source_id"]]
    np.testing.assert_allclose(
        [linear, orbit, reverse, worst, floor, best], expected[1:], atol=0.005, rtol=0
    )
    if gain <= best or min(gain, gain - assigned, worst, floor) <= 9:
        raise ValueError(f"Unexpected control result for {name}")
    print(
        f"{name}  {len(t)} frames, {len(years)} years, {len(years) - 2} residual degrees of freedom"
    )
    print(
        f"  chi-square  linear {linear:.2f}  predicted {orbit:.2f}  reversed {reverse:.2f}"
    )
    print(f"  gain {gain:.2f}  worst omission {worst:.2f}  2 min floor {floor:.2f}")
    print(
        f"  assigned control gain {assigned:.2f}  best of {len(gains)} other orbits {best:.2f}"
    )
    for year, measured, predicted in zip(years, y, p):
        print(f"  {year}  measured {measured:+.2f} min  predicted {predicted:+.2f} min")
    # Shift the predicted curve without changing the sampling or amplitude.
    # This is a check on phase specificity, never used to pick a new phase.
    trial = values.copy()
    better = 0
    for batch in np.array_split(np.arange(1, 4096), 64):
        offsets = float(model["period"]) * batch / 4096
        shifted = delay(t[None, :] + offsets[:, None], model)
        for curve in np.add.reduceat(shifted * w, starts, axis=1):
            trial[:, 3] = curve
            better += int(scores(trial)[2] > gain)
    print(f"  {better} of 4095 phase shifts fit better than the fixed phase")
    return years, (y, p, s), (linear, orbit, gain)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--plot", type=Path, help="write the timing figure (.webp or .png)"
    )
    args = parser.parse_args()
    model = json.loads((HERE / "gaia.json").read_text())
    data = rows("annual.csv")
    controls = rows("controls.csv")
    ids = {r["source_id"] for r in controls}
    if len(controls) != 442 or len(ids) != 442 or model["source_id"] in ids:
        raise ValueError("Expected 442 distinct comparison orbits")
    exposures = defaultdict(list)
    for r in rows("weights.csv"):
        exposures[r["survey"], r["year"]].append(
            (float(r["bjd_tdb"]), float(r["weight"]))
        )
    if len(data) != 20 or set(exposures) != {(r["survey"], r["year"]) for r in data}:
        raise ValueError("Annual timing and exposure keys disagree")
    checks = {
        "ASAS-SN": ((2015, 2027), 145.49, 26.59, 495.38, 52.29, 63.24, 108.39),
        "ZTF": ((2018, 2026), 158.80, 8.42, 584.12, 75.46, 53.52, 114.13),
    }
    series = {
        k: check_survey(k, data, model, controls, exposures, v)
        for k, v in checks.items()
    }
    split = defaultdict(list)
    for r in rows("splits.csv"):
        split[r["survey"], r["sample"]].append(r)
    for (survey, sample), records in split.items():
        gain = scores(timings(records))[2]
        if gain <= 0:
            raise ValueError(f"{survey} {sample} failed the split test")
        print(f"{survey}  {sample}  {len(records)} years  gain {gain:.2f}")
    if args.plot:
        from plot import make

        make(series, model, args.plot)


if __name__ == "__main__":
    main()
