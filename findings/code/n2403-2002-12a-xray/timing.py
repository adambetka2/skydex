"""Pre-outburst pointings, local astrometry and Swift monitoring at a fixed optical position."""

from io import BytesIO
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.stats import binom

from archive import get, save_manifest
from recovery import coords, nova, sn

ftp = "https://heasarc.gsfc.nasa.gov/FTP/"


def prior():
    rows = []
    for inst, obs, radius, ann in [
        ("pspc", "rp600536n00", 25, (40, 75)),
        ("hri", "rh600767n00", 10, (20, 35)),
        ("HRC", "2937", 5, (10, 25)),
    ]:
        if inst == "HRC":
            p = get(
                "https://cxc.cfa.harvard.edu/cdaftp/byobsid/7/2937/primary/hrcf02937N006_evt2.fits.gz",
                "2937.gz",
            )
            d, h = fits.getdata(p, 1, header=True)
            a, b, scale = coords(h, [19, 20])
        else:
            z = get(
                ftp + f"rosat/data/{inst}/processed_data/600000/{obs}/{obs}_bas.fits.Z"
            )
            p = BytesIO(subprocess.check_output(["gzip", "-dc", z]))
            d, h = fits.getdata(p, "STDEVT", header=True)
            a, b, scale = coords(h, [1, 2])
        r = np.hypot(d["X"] - a, d["Y"] - b) * scale
        ok = (
            (d["PI"] >= 11) & (d["PI"] <= 41)
            if inst == "pspc"
            else np.ones(len(r), bool)
        )
        on = (ok & (r < radius)).sum()
        off = (ok & (r >= ann[0]) & (r < ann[1])).sum()
        alpha = radius**2 / (ann[1] ** 2 - ann[0] ** 2)
        rows.append(
            [
                inst,
                obs,
                h["DATE-OBS"],
                h.get("ONTIME", h.get("EXPOSURE")),
                radius,
                on,
                off,
                off * alpha,
            ]
        )
    return pd.DataFrame(
        rows,
        columns=["instrument", "obs", "date", "time_s", "radius", "on", "off", "bg"],
    )


def chandra():
    rows = []
    for obs in range(4627, 4631):
        url = f"https://cxc.cfa.harvard.edu/cdaftp/byobsid/{obs % 10}/{obs}/primary/acisf{obs:05d}N004_evt2.fits.gz"
        d, h = fits.getdata(get(url, f"{obs}.gz"), 1, header=True)
        for radius in [1.5, 2.0, 2.5]:
            shifts = []
            for pos, limit in [(nova, 1000), (sn, 7000)]:
                a, b, scale = coords(h, [11, 12], pos)
                x = (a - d["x"].astype(float)) * scale
                y = (d["y"].astype(float) - b) * scale
                mask = (
                    (d["energy"] >= 300)
                    & (d["energy"] < limit)
                    & (np.hypot(x, y) < radius)
                )
                shifts.append(np.array([x[mask].mean(), y[mask].mean(), mask.sum()]))
            raw, anchor = shifts
            corrected = raw[:2] - anchor[:2]
            rows.append(
                [obs, radius, *raw, *anchor, *corrected, np.linalg.norm(corrected)]
            )
    return pd.DataFrame(
        rows,
        columns=[
            "obs",
            "radius",
            "east",
            "north",
            "soft",
            "sn_east",
            "sn_north",
            "sn_counts",
            "aligned_east",
            "aligned_north",
            "separation",
        ],
    )


def swift():
    rows = []
    # HEASARC swiftmastr: 113.8<RA<115, 65.3<Dec<65.9, xrt_expo_pc>0. Frozen file list.
    files = Path(__file__).with_name("swift.txt").read_text().splitlines()
    assert len(set(files)) == 29
    for line in files:
        date, f = line.split()
        obs = f[2:13]
        root = ftp + f"swift/data/obs/{date}/{obs}/xrt/"
        d, h = fits.getdata(get(root + "event/" + f), 1, header=True)
        e, he = fits.getdata(get(root + f"products/sw{obs}xpc_ex.img.gz"), header=True)
        a, b, s = coords(h, [2, 3])
        r = np.hypot(d["X"] - a, d["Y"] - b) * s
        ok = (d["PI"] >= 30) & (d["PI"] < 100) & (d["GRADE"] <= 12)
        w = WCS(he)
        x, y = w.world_to_pixel(nova)
        iy, ix = np.indices(e.shape)
        re = np.hypot(ix - x, iy - y) * abs(w.wcs.cdelt[0]) * 3600
        inner = e[re < 15].astype(float)
        outer = e[(re >= 25) & (re < 40)].astype(float)
        on = (ok & (r < 15)).sum()
        off = (ok & (r >= 25) & (r < 40)).sum()
        assert outer.sum() > 0 and inner.sum() > 0
        alpha = inner.sum() / outer.sum()
        rows.append(
            [
                obs,
                h["DATE-OBS"],
                inner.mean(),
                on,
                off,
                alpha * off,
                binom.sf(on - 1, on + off, alpha / (1 + alpha)),
            ]
        )
    return pd.DataFrame(
        rows, columns=["obs", "date", "mean_exposure_s", "on", "off", "bg", "tail"]
    ).sort_values("date")


if __name__ == "__main__":
    for name, fn in [("before", prior), ("alignment", chandra), ("swift", swift)]:
        t = fn()
        t.to_csv(name + ".csv", index=False, float_format="%.9g")
        if name == "swift":
            print(t[["mean_exposure_s", "on", "off", "bg"]].sum())
            print(t.nsmallest(3, "tail"))
        else:
            print(t.round(3).to_string(index=False))
    save_manifest("timing")
