"""Blind M31 search in modern Chandra data, split by visit before detecting peaks."""

from independent import get
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.stats import binom
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS

obs = pd.read_csv("observations.csv").sort_values("mjd")
obs["sample"] = obs.groupby(["camera", "year"]).cumcount() % 2
obs["key"] = obs.camera.str[0] + obs.year.astype(str)
plane = WCS(naxis=2)
plane.wcs.crval = [10.684708, 41.26875]
plane.wcs.crpix = [1.0, 1.0]
plane.wcs.cdelt = [-1 / 3600, 1 / 3600]
plane.wcs.ctype = ["RA---TAN", "DEC--TAN"]


def read(v):
    with fits.open(get(v)) as f:
        h, d = f[1].header, f[1].data
        assert (
            f[1].verify_checksum() == 1
            and int(h["OBS_ID"]) == v.obsid
            and len(d) == v.events
        )
        a = d.names.index("x") + 1
        ix = [str(a), str(a + 1)]
        w = WCS(naxis=2)
        for prefix, attr in [
            ("TCTYP", "ctype"),
            ("TCRVL", "crval"),
            ("TCRPX", "crpix"),
            ("TCDLT", "cdelt"),
        ]:
            setattr(w.wcs, attr, [h[prefix + i] for i in ix])
        scale = w.wcs.cdelt[1] * 3600
        assert 0.13 < scale < 0.5
        xy = (
            np.c_[d["x"], d["y"]].astype(float)
            - np.array([v.shift_x_as, v.shift_y_as]) / scale
        )
        use = (
            np.linalg.norm(xy - w.all_world2pix([plane.wcs.crval], 1)[0], axis=1)
            * scale
            < 510
        )
        if v.camera != "HRC-I":
            use &= (d["energy"] >= 300) & (d["energy"] < 7000)
        return plane.all_world2pix(w.all_pix2world(xy[use], 1), 0)


def stats(tree, q, r):
    def count(k):
        return tree.query_ball_point(q, k * r, return_length=True)

    on = count(1)
    off = count(4) - count(2)
    return on, off, binom.sf(on - 1, on + off, 1 / 13)


def aperture(xy):
    return np.select(
        [
            np.linalg.norm(xy, axis=1) < 150,
            np.linalg.norm(xy, axis=1) < 260,
            np.linalg.norm(xy, axis=1) < 360,
        ],
        [1.25, 2.0, 3.0],
        default=4.25,
    )


def peaks(xy):
    # No source list or prior positions. Use three smoothing scales and fixed radial zones.
    tree = cKDTree(xy)
    image = np.histogram2d(*xy.T, bins=1920, range=[(-480, 480)] * 2)[0]
    points = []
    for j, (s, lower, upper) in enumerate(
        [(0.45, 0, 200), (1.0, 200, 340), (1.6, 340, 450)]
    ):
        a = gaussian_filter(image, 2 * s)
        p = (
            np.argwhere((maximum_filter(a, size=5 + 4 * j) == a) & (a > 0.12 / (1 + j)))
            + 0.5
        ) * 0.5 - 480
        rad = np.linalg.norm(p, axis=1)
        p = p[(rad >= lower) & (rad < upper)]
        r = aperture(p)
        on, off, p0 = stats(tree, p, r)
        for q, width in zip(p[p0 < 1e-5], r[p0 < 1e-5]):
            for _ in range(3):
                q = xy[tree.query_ball_point(q, width)].mean(axis=0)
            points.append(q)
    if not points:
        return np.empty((0, 2))
    p = np.array(points)
    r = aperture(p)
    on, off, prob = stats(tree, p, r)
    take = (on - off / 12 >= 10) & (prob < 1e-7)
    selected = []
    for k in np.argsort(-on.astype(float)):
        if take[k] and all(np.linalg.norm(p[k] - v) > r[k] for v in selected):
            selected.append(p[k])
    return np.array(selected).reshape(-1, 2)


def catalog(rows):
    t = pd.read_csv("csc.csv")
    pos = SkyCoord(t.ra, t.dec, unit="deg")
    sky = SkyCoord(rows.ra, rows.dec, unit="deg")
    idx, d, _ = sky.match_to_catalog_sky(pos)
    rows["csc"] = t.name.to_numpy()[idx]
    rows["csc_d"] = d.arcsec
    matched = rows.csc_d < 2
    print("Peaks and repeats:", len(rows), rows.confirmed.sum())
    print("Within 2 arcsec of CSC:", matched.sum(), (matched & rows.confirmed).sum())


def main():
    rng = np.random.default_rng(321203)
    all_rows = []
    trials = []
    for key, group in obs.query("year>=2021").groupby("key"):
        discovery, held = [
            np.vstack([read(v) for v in group[group["sample"] == k].itertuples()])
            for k in (0, 1)
        ]
        p = peaks(discovery)
        r = aperture(p)
        t = cKDTree(held)
        a, b, c = stats(cKDTree(discovery), p, r)
        u, v, z = stats(t, p, r)
        confirmed = (u - v / 12 >= 8) & (z < 1e-5)
        rows = pd.DataFrame(
            dict(
                key=key,
                x=p[:, 0],
                y=p[:, 1],
                radius=r,
                on1=a,
                off1=b,
                p1=c,
                on2=u,
                off2=v,
                p2=z,
                confirmed=confirmed,
            )
        )
        rows[["ra", "dec"]] = plane.all_pix2world(p, 0)
        all_rows.append(rows)
        angle = rng.uniform(0, 2 * np.pi, 1000)
        offset = np.c_[np.cos(angle), np.sin(angle)] * np.sqrt(
            rng.uniform(20**2, 40**2, (1000, 1))
        )
        pts = (p[None, :, :] + offset[:, None, :]).reshape(-1, 2)
        rr = aperture(pts)
        on, off, pr = stats(t, pts, rr)
        fake = ((on - off / 12 >= 8) & (pr < 1e-5)).reshape(1000, -1)
        net = (on - off / 12).reshape(1000, -1)
        rows["shift_pass"] = fake.sum(axis=0)
        rows["shift_as_bright"] = (net >= u - v / 12).sum(axis=0)
        rows["best_shift_net"] = net.max(axis=0)
        trials.append(
            dict(
                key=key,
                peaks=len(p),
                confirmed=sum(confirmed),
                shifted=fake.sum(),
                lists=1000,
                max_one=fake.sum(axis=1).max(),
            )
        )
        print(trials[-1], flush=True)
    df = pd.concat(all_rows, ignore_index=True)
    catalog(df)
    df["id"] = df.key + "-" + df.index.astype(str)
    df.to_csv("peaks.csv", index=False)
    pd.DataFrame(trials).to_csv("controls.csv", index=False)
    return df


if __name__ == "__main__":
    main()
