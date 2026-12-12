"""Build the observing plate from PPS pixel centers and the locally calibrated MOS event list."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import AsinhNorm
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from astropy.io import fits
from scipy.ndimage import gaussian_filter
from PIL import Image

edges = np.arange(-56, 57, 1)


def stamp(east, north, weights=None):
    a = np.histogram2d(north, -east, bins=(edges, edges), weights=weights)[0]
    return gaussian_filter(a, 3.2)[12:-12, 12:-12]


def pps(files, pos):
    out = []
    for file in files:
        d, h = fits.getdata(file, header=True)
        w = WCS(h)
        a, b = w.world_to_pixel(pos)
        assert "200:500" in h["SLCTEXPR"] and np.allclose(
            w.pixel_scale_matrix * 3600, [[-4, 0], [0, 4]]
        )
        y, x = np.nonzero(d)
        out.append(stamp((a - x) * 4, (y - b) * 4, d[y, x]))
    return np.sum(out, axis=0)


def n2403():
    pos = SkyCoord("07h37m38.36s +65d36m29.8s")
    t = pd.read_csv("follow/all_xmm.csv", dtype={"obs": str})
    for obs, lab in [
        ("0150651201", "Sep 2003  ·  +255 d"),
        ("0164560901", "Sep 2004  ·  +623 d"),
        ("0301860301", "Oct 2005  ·  +1,016 d"),
        ("0870870801", "Apr 2021  ·  +6,689 d"),
    ]:
        if obs == "0301860301":
            k = pd.read_csv("follow/calibrated.csv")
            rows = k[(k.radius == 15) & (k.screen == "35") & (k.low == 200)]
            v = pd.read_csv("follow/mos_sky.csv")
            data = stamp(v.east, v.north)
            assert (np.hypot(v.east, v.north) < 15).sum() == rows.on.sum()
        else:
            rows = t[(t.obs == obs) & (t.radius == 15) & (t.camera != "PN")]
            data = pps(sorted(Path("follow/raw").glob(f"P{obs}M*IMAGE_1000.FTZ")), pos)
        assert len(rows) == 2
        yield lab, rows, data


def m81():
    pos = SkyCoord("09h56m10.48s +69d02m27.3s")
    t = pd.read_csv("galaxies/images.csv", dtype={"obsid": str})
    t = t[(t.target == "M81N 2020-03b") & (t.coverage != "none") & (t.band == 1)]
    for lab, rows in [
        ("Before  ·  15 visits", t[t.phase == "before"]),
        ("Oct 2020  ·  +209–221 d", t[(t.phase == "active") & (t.day < 225)]),
        ("Nov 2020  ·  +229–246 d", t[(t.phase == "active") & (t.day >= 225)]),
        ("Mar 2024  ·  +1,459 d", t[t.phase == "late"]),
    ]:
        print(lab, rows.day.min(), rows.day.max(), rows.obsid.nunique())
        files = [
            Path("galaxies/cache", f"P{row.obsid}{row.cam}IMAGE_1000.FTZ")
            for row in rows.itertuples()
        ]
        yield lab, rows, pps(files, pos)


def draw():
    fig = plt.figure(figsize=(12.2, 8.35), facecolor="#f9f8f4")
    ink = "#142d37"
    sub = "#42585e"
    fig.text(
        0.032,
        0.95,
        "Soft X-rays at two reported nova positions",
        fontsize=21,
        color=ink,
        weight="bold",
    )
    fig.text(
        0.033,
        0.906,
        "XMM-Newton  /  0.2–0.5 keV     •     Circles mark 15″ from the optical position. Counts are observed / expected background.",
        fontsize=10,
        color=sub,
    )
    for bottom, header, panels in [
        (0.55, "N2403 2002-12a    /    Two MOS cameras", list(n2403())),
        (0.125, "M81N 2020-03b    /    All exposed EPIC cameras", list(m81())),
    ]:
        fig.text(0.033, bottom + 0.29, header, weight="bold", fontsize=13, color=ink)
        for i, (lab, rows, data) in enumerate(panels):
            left = 0.032 + i * 0.237
            ax = fig.add_axes([left, bottom, 0.224, 0.262])
            ax.imshow(
                data,
                origin="lower",
                cmap="magma",
                extent=(-44, 44, -44, 44),
                norm=AsinhNorm(linear_width=0.022, vmin=0, vmax=1),
                interpolation="bilinear",
            )
            ax.add_patch(plt.Circle((0, 0), 15, color="#b6f8eb", fill=False, lw=1.1))
            ax.set_axis_off()
            ax.text(
                0.5,
                -0.115,
                lab,
                ha="center",
                fontsize=11,
                color=ink,
                transform=ax.transAxes,
                weight="bold",
            )
            ax.text(
                0.5,
                -0.214,
                f"{rows.on.sum():.0f}  /  {rows.bg.sum():.1f}",
                ha="center",
                fontsize=11,
                color=sub,
                transform=ax.transAxes,
            )
    fig.text(
        0.033,
        0.021,
        "88″ wide  ·  North up, east left  ·  Smoothed counts on one color scale. Exposure times differ, so color does not measure flux.",
        fontsize=9.6,
        color=sub,
    )
    fig.savefig("nova-fields.png", dpi=160)


if __name__ == "__main__":
    if "--m81-only" not in sys.argv:
        draw()
    panels = list(m81())
    a = panels[1][2] + panels[2][2]
    im = Image.fromarray(
        plt.get_cmap("magma")((a[::-1] / a.max()) ** 0.75, bytes=True)[:, :, :3]
    )
    im.resize((512, 512), Image.Resampling.BICUBIC).save(
        "m81.webp", quality=90, method=6
    )
