"""Rebuild TIC 83624200 ASAS-SN and ZTF timings and compare with the submitted table."""

import argparse
from dataclasses import replace
from hashlib import sha256
from io import BytesIO, StringIO
import json
from pathlib import Path
from types import SimpleNamespace
from urllib.request import urlopen

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from scipy.stats import binned_statistic

from timing import Clock, fit_ground, prepare_asas, prepare_ztf, timing_kernel

ROOT = Path(__file__).resolve().parent.parent
QLP = (
    "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/qlp/s0057/0000/0000/8362/4200/"
    "hlsp_qlp_tess_ffi_s0057-0000000083624200_tess_v01_llc.fits",
    "8efec750901665e074826e4a909ae37ce4dfa018764a6f43f3329fb4059fa0ab",
)
ASAS = (
    "https://asassn-v3.ifa.hawaii.edu/v3/r/323dcb2d955c0a18/stars/7146575/lc?format=csv&product=sub_ref",
    "bd5c69dc9c8d6b5c31866d4a22528aa9447533c3218d1ad9acccffabeaeba83e",
)
ZTF = (
    "https://irsaproxy1.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?"
    "POS=CIRCLE+3.436630132609917+61.02424906486929+0.0008333333333333334&FORMAT=csv",
    "0737334dccd000283884648a81e6452697362a57ef42013b0fabe06d36693e92",
)


def read_input(spec: tuple[str, str], path: Path | None) -> bytes:
    url, expected = spec
    if path is None:
        with urlopen(url, timeout=90) as response:
            data = response.read()
    else:
        data = path.read_bytes()
    digest = sha256(data).hexdigest()
    if digest != expected:
        raise ValueError(f"{path or url} returned different bytes (SHA-256 {digest})")
    return data


def template(body: bytes, config: dict) -> Clock:
    """Recreate the frozen 100-bin median sector 57 eclipse profile."""
    with fits.open(BytesIO(body)) as hdus:
        target, columns = hdus[0].header, hdus[1].header
        if target["TICID"] != 83624200 or target["SECTOR"] != 57:
            raise ValueError("Wrong QLP target or sector")
        if columns["TIMESYS"] != "TDB" or columns["BJDREFI"] != 2457000:
            raise ValueError("Unexpected TESS time convention")
        d = hdus[1].data
        time, flux = d["TIME"], d["DET_FLUX"]
        keep = (d["QUALITY"] == 0) & np.isfinite(time) & np.isfinite(flux)
        time, flux = time[keep].astype(float), flux[keep].astype(float)

    period = config["inner_days"]
    bins = np.arange(101) / 100
    phase = (time - (2458500.0 - 2457000)) / period % 1
    profile = binned_statistic(
        phase, flux / np.median(flux), "median", bins=bins
    ).statistic
    grid = (bins[1:] + bins[:-1]) / 2
    good = np.isfinite(profile)
    smoothed = gaussian_filter1d(
        np.interp(grid, grid[good], profile[good], period=1), 1, mode="wrap"
    )
    peaks = find_peaks(
        -np.tile(smoothed, 3), prominence=0.15 * np.ptp(smoothed), distance=15
    )[0]
    centers = grid[peaks[(peaks >= 100) & (peaks < 200)] - 100]
    np.testing.assert_allclose(centers, [0.185, 0.685], rtol=0, atol=1e-12)
    # Keep the original CSV round trip for the profile used to fit both surveys.
    frame = pd.DataFrame({"phase": grid, "flux": smoothed})
    parsed = pd.read_csv(StringIO(frame.to_csv(index=False)))
    return Clock(
        2458500.0,
        period,
        parsed.phase.to_numpy(),
        parsed.flux.to_numpy(),
        centers,
    )


def projected_delay(orbit: dict, dates: np.ndarray) -> np.ndarray:
    """Light time in minutes for the velocity source."""
    t0 = Time(2457936.875 + orbit["t_periastron"], format="jd", scale="tcb").tdb.jd
    ecc = orbit["eccentricity"]
    mean = 2 * np.pi * (dates - t0) / orbit["period"]
    anomaly = mean.copy()
    for _ in range(12):
        anomaly -= (anomaly - ecc * np.sin(anomaly) - mean) / (
            1 - ecc * np.cos(anomaly)
        )
    omega = np.deg2rad(orbit["arg_periastron"])
    axis = (
        orbit["semi_amplitude_primary"]
        * orbit["period"]
        * 1440
        * np.sqrt(1 - ecc**2)
        / (2 * np.pi * 299792.458)
    )
    return axis * (
        (np.cos(anomaly) - ecc) * np.sin(omega)
        + np.sqrt(1 - ecc**2) * np.sin(anomaly) * np.cos(omega)
    )


def measure(
    obs: pd.DataFrame, clock: Clock, orbit: dict, name: str, which: str = "both"
):
    scale = -orbit["m1"] / orbit["m2"]
    rows, kernels = [], []
    for year, group in obs.groupby("year"):
        fit = fit_ground(group, which, int(year), clock)
        if not fit or not fit["usable"] or fit["sigma68_min"] <= 0:
            continue
        dates, weights = timing_kernel(group, SimpleNamespace(**fit), clock)
        np.testing.assert_allclose(weights.sum(), 1, atol=1e-10, rtol=0)
        rows.append(
            dict(
                survey=name,
                year=year,
                bjd_effective=fit["bjd_effective"],
                frames=len(dates),
                shift_min=fit["shift_min"],
                error_min=fit["sigma68_min"],
                predicted_min=scale * (weights @ projected_delay(orbit, dates)),
            )
        )
        kernels.append(
            pd.DataFrame(dict(survey=name, year=year, bjd_tdb=dates, weight=weights))
        )
    return pd.DataFrame(rows), pd.concat(kernels, ignore_index=True)


def gain(data: pd.DataFrame) -> float:
    t, y, s, p = (
        data[["bjd_effective", "shift_min", "error_min", "predicted_min"]].to_numpy().T
    )
    x = np.c_[np.ones(len(t)), (t - t.mean()) / 365.25] / s[:, None]

    def chi(z):
        r = z / s
        return np.sum((r - x @ np.linalg.lstsq(x, r, rcond=None)[0]) ** 2)

    return chi(y) - chi(y - p)


def compare(result: pd.DataFrame, path: Path):
    expected = pd.read_csv(path)
    if "sample" in result:
        keys = ["survey", "sample", "year"]
        result = result.sort_values(keys)
        expected = expected.sort_values(keys)
    for col in result:
        if col in {"year", "frames", "survey", "sample"}:
            np.testing.assert_array_equal(result[col], expected[col])
        else:
            tol = {"bjd_effective": 2e-6, "bjd_tdb": 2e-8, "weight": 1e-7}.get(
                col, 1e-5
            )
            np.testing.assert_allclose(
                result[col], expected[col], rtol=0, atol=tol, err_msg=col
            )
    print(f"Matched {len(result)} rows of {path.name}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qlp", type=Path, help="Sector 57 QLP FITS")
    parser.add_argument("--asas", type=Path, help="Sky Patrol V3 sub_ref CSV")
    parser.add_argument("--ztf", type=Path, help="IRSA ZTF 3 arcsec cone CSV")
    parser.add_argument(
        "--tables", type=Path, default=ROOT, help="Reference table directory"
    )
    parser.add_argument(
        "--output", type=Path, help="Directory for reconstructed tables"
    )
    args = parser.parse_args()
    config = json.loads((args.tables / "gaia.json").read_text())
    orbit = {
        k: float(config[k])
        for k in (
            "inner_days",
            "period",
            "eccentricity",
            "semi_amplitude_primary",
            "arg_periastron",
            "t_periastron",
            "m1",
            "m2",
            "ra",
            "dec",
        )
    }
    clock = template(read_input(QLP, args.qlp), orbit)
    asas = prepare_asas(read_input(ASAS, args.asas), clock)
    zclock = replace(clock, ztf=True)
    ztf = prepare_ztf(read_input(ZTF, args.ztf), orbit, zclock)
    annual, kernels, tests = [], [], []
    for name, obs, profile in [("ASAS-SN", asas, clock), ("ZTF", ztf, zclock)]:
        data, w = measure(obs, profile, orbit, name)
        annual.append(data)
        kernels.append(w)
        print(
            f"{name}  {len(obs)} retained frames  {len(data)} years  gain {gain(data):.2f}"
        )
        for which in ["1", "2"]:
            piece, _ = measure(obs, profile, orbit, name, which)
            tests.append(piece.assign(sample=f"minimum {which}"))
    for band in ["zg", "zr"]:
        piece, _ = measure(ztf[ztf.filtercode == band], zclock, orbit, "ZTF")
        tests.append(piece.assign(sample=band))
    splits = pd.concat(tests)[
        [
            "survey",
            "sample",
            "year",
            "bjd_effective",
            "shift_min",
            "error_min",
            "predicted_min",
        ]
    ]
    tables = {
        "annual.csv": pd.concat(annual),
        "weights.csv": pd.concat(kernels),
        "splits.csv": splits,
    }
    for filename, data in tables.items():
        compare(data, args.tables / filename)
    for df in tests:
        print(
            f"{df.survey.iloc[0]}  {df['sample'].iloc[0]}  {len(df)} years  gain {gain(df):.2f}"
        )
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        if args.output.resolve() == args.tables.resolve():
            parser.error("Choose a separate output directory for reconstructed tables")
        for filename, data in tables.items():
            data.to_csv(args.output / filename, index=False)


if __name__ == "__main__":
    main()
