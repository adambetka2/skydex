"""2005 Poisson on/off counts from SAS sky events. No re-centering on the X-ray peak."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from scipy.stats import binom
from recovery import coords, origin, sn

folder = Path(sys.argv[1] if len(sys.argv) > 1 else "sas/work")
rows, controls, bins, pixels = [], [], [], []
for n in (1, 2):
    d, h = fits.getdata(
        folder / f"1069_0301860301_EMOS{n}_S00{n}_ImagingEvts.ds", "EVENTS", header=True
    )
    assert h["OBS_ID"] == "0301860301" and h["INSTRUME"] == f"EMOS{n}"
    a, b, scale = coords(h, [6, 7])
    xs, ys, _ = coords(h, [6, 7], sn)
    east, north = (a - d["X"]) * scale, (d["Y"] - b) * scale
    r = np.hypot(east, north)
    assert np.all(d["CCDNR"][r < 40] == 1)
    clean = (d["FLAG"] == 0) & (d["PATTERN"] <= 12)
    edges = np.arange(h["TSTART"], h["TSTOP"], 100.0)
    hard = clean & (d["PATTERN"] == 0) & (d["PI"] > 10000) & (d["PI"] <= 12000)
    high = np.histogram(d["TIME"][hard], edges)[0]
    ib = np.searchsorted(edges, d["TIME"], side="right") - 1
    for threshold in (None, 35, 20):
        good = clean.copy()
        quiet = high < threshold if threshold else np.ones(len(high), bool)
        if threshold:
            good &= (ib >= 0) & (ib < len(high)) & quiet[ib.clip(0, len(high) - 1)]
        # Split the accepted observing intervals, not the photons.
        mid = (
            edges[1:][quiet][quiet.sum() // 2]
            if threshold
            else (h["TSTOP"] + h["TSTART"]) / 2
        )
        first = d["TIME"] < mid
        for lo, hi in [(200, 500), (500, 1000), (1000, 2000)]:
            ok = good & (d["PI"] > lo) & (d["PI"] <= hi)
            off = ok & (r >= 25) & (r < 40)
            for radius in (8, 15):
                on = ok & (r < radius)
                alpha = radius**2 / (40**2 - 25**2)
                rows.append(
                    dict(
                        camera=n,
                        days=Time(h["DATE-OBS"]).mjd - origin,
                        screen=threshold or "full",
                        bins=quiet.sum(),
                        total=len(high),
                        low=lo,
                        high=hi,
                        radius=radius,
                        on=on.sum(),
                        off=off.sum(),
                        bg=alpha * off.sum(),
                        first=(on & first).sum(),
                        bg_first=alpha * (off & first).sum(),
                        second=(on & ~first).sum(),
                        bg_second=alpha * (off & ~first).sum(),
                        east=east[on].mean() if on.any() else None,
                        north=north[on].mean() if on.any() else None,
                        raw_pixels=len(set(zip(d["RAWX"][on], d["RAWY"][on]))),
                    )
                )
            if lo == 200:
                x, y = east[ok], north[ok]
                for dx in range(-155, 156, 31):
                    for dy in range(-155, 156, 31):
                        rr = np.hypot(x - dx, y - dy)
                        controls.append(
                            (
                                n,
                                threshold or "full",
                                dx,
                                dy,
                                (rr < 15).sum(),
                                ((rr >= 25) & (rr < 40)).sum(),
                            )
                        )
                if threshold == 35:
                    for u, v in zip(x, y):
                        if abs(u) < 60 and abs(v) < 60:
                            pixels.append((n, u, v))
        if threshold == 35:
            # The supernova has independent radio coordinates, and is not part of the target count.
            ds = np.hypot(d["X"] - xs, d["Y"] - ys) * scale
            k = good & (ds < 10) & (d["PI"] > 500) & (d["PI"] <= 4000)
            print(
                n,
                "SN 2004dj",
                k.sum(),
                "mean E,N offsets",
                (xs - d["X"][k].mean()) * scale,
                (d["Y"][k].mean() - ys) * scale,
            )
            for i in range(len(high)):
                bins.append((n, i, edges[i], high[i], int(quiet[i])))
tab = pd.DataFrame(rows)
tab.to_csv("calibrated.csv", index=False, float_format="%.8g")
ctr = pd.DataFrame(controls, columns=["camera", "screen", "east", "north", "on", "off"])
ctr.to_csv("mos_controls.csv", index=False)
pd.DataFrame(bins, columns=["camera", "i", "start", "hard_counts", "retained"]).to_csv(
    "mos_bins.csv", index=False
)
pd.DataFrame(pixels, columns=["camera", "east", "north"]).to_csv(
    "mos_sky.csv", index=False
)
for label, g in tab[tab.radius == 15].groupby("screen", sort=False):
    print(label, g[g.low == 200].to_string(index=False))
    print(g.groupby("low")[["on", "off", "bg"]].sum())
    xy = ctr[ctr.screen == label].groupby(["east", "north"]).on.sum()
    print("center", xy.loc[0, 0], "highest control", xy.drop((0, 0)).max())
    s = g[g.low == 200]
    alpha = 225 / 975
    print(
        "local conditional Poisson tail",
        binom.sf(s.on.sum() - 1, (s.on + s.off).sum(), alpha / (1 + alpha)),
    )
