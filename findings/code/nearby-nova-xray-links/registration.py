"""Does a pn boresight correction favor the optical position or the neighbor 3 arcsec north?"""

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

from survey import pps, xray

cat = xray("M81", "csc")
sky = SkyCoord(cat.ra, cat.dec, unit="deg")
nova = SkyCoord("09h56m10.48s +69d02m27.3s")
neighbor = SkyCoord(149.04350316396, 69.04174847676, unit="deg")
ref = (
    (sky.match_to_catalog_sky(sky, nthneighbor=2)[1].arcsec > 20)
    & (nova.separation(sky).arcsec < 700)
    & (nova.separation(sky).arcsec > 45)
    & (cat.error_ellipse_r0 < 1.5).to_numpy()
)
offset = neighbor.transform_to(nova.skyoffset_frame())
other = np.array([offset.lon.arcsec, offset.lat.arcsec])
rows = []
anchors = []


def center(xy, width):
    # Iterative Gaussian-weighted centroid for noisy point sources, in projected arcsec.
    q = np.zeros(2)
    for _ in range(15):
        weight = np.exp(-np.sum((xy - q) ** 2, axis=1) / (2 * width**2))
        q = np.average(xy, axis=0, weights=weight)
    return q


for obs in ["0870900101", "0870900201", "0904390101"]:
    cam = "PNU002" if obs == "0904390101" else "PNS003"
    d, h = fits.getdata(pps(f"P{obs}{cam}PIEVLI0000.FTZ"), 1, header=True)
    w = WCS(h, keysel=["pixel"], colsel=[6, 7])
    assert np.allclose(w.wcs.cdelt * 3600, [-0.05, 0.05])

    def project(c, w=w):
        return w.all_world2pix(np.column_stack((c.ra.deg, c.dec.deg)), 1) * [
            -0.05,
            0.05,
        ]

    target = project(nova)[0]
    refs = project(sky)
    xy = np.column_stack((-d["X"] * 0.05, d["Y"] * 0.05))
    clean = (d["FLAG"] == 0) & (d["RAWY"] > 12)
    wide = xy[clean & (d["PATTERN"] <= 4) & (d["PI"] > 500) & (d["PI"] <= 4500)]
    tree = cKDTree(wide)
    residual = []
    for i in np.flatnonzero(ref):
        pts = wide[tree.query_ball_point(refs[i], 22)] - refs[i]
        r = np.linalg.norm(pts, axis=1)
        on = (r < 10).sum()
        off = (r > 14).sum()
        if on - 100 / (22**2 - 14**2) * off < 30:
            continue
        shift = center(pts, 5)
        if np.linalg.norm(shift) < 6:
            residual.append(shift)
            anchors.append((obs, cat.name[i], on, off, *shift))
    residual = np.array(residual)
    assert len(residual) >= 4
    med = np.median(residual, axis=0)
    print(
        obs,
        len(residual),
        "boresight",
        med,
        "median radial scatter",
        np.median(np.linalg.norm(residual - med, axis=1)),
    )
    single = clean & (d["PATTERN"] == 0)
    edges = np.arange(h["TSTART"], h["TSTOP"], 100.0)
    hard = single & (d["PI"] > 10000) & (d["PI"] <= 12000)
    quiet = np.histogram(d["TIME"][hard], edges)[0] < 40
    idx = np.searchsorted(edges, d["TIME"], side="right") - 1
    selected = (idx >= 0) & (idx < len(quiet)) & quiet[idx.clip(0, len(quiet) - 1)]
    soft = (
        single
        & (d["PI"] > 200)
        & (d["PI"] <= 500)
        & (np.linalg.norm(xy - target, axis=1) < 15)
    )
    counts = pd.read_csv("pn_events.csv", dtype={"obsid": str}).set_index("obsid")
    assert (soft & selected).sum() == counts.at[obs, "screen_on"]
    for screen in (True, False):
        pts = xy[soft & selected if screen else soft] - target
        for width in (4, 6, 10):
            ctr = center(pts, width) - med
            rows.append(
                (
                    obs,
                    len(residual),
                    *med,
                    screen,
                    width,
                    len(pts),
                    *ctr,
                    np.linalg.norm(ctr),
                    np.linalg.norm(ctr - other),
                )
            )
tab = pd.DataFrame(
    rows,
    columns=[
        "obsid",
        "refs",
        "bore_e",
        "bore_n",
        "screen",
        "kernel",
        "n",
        "east",
        "north",
        "nova_as",
        "neighbor_as",
    ],
)
print(tab.round(2).to_string(index=False))
tab.to_csv("positions.csv", index=False, float_format="%.8g")
pd.DataFrame(anchors, columns=["obsid", "csc", "on", "off", "east", "north"]).to_csv(
    "pn_anchors.csv", index=False, float_format="%.8g"
)
