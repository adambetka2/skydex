"""Optional: separate the two positions in older Chandra observations. Large download."""

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from independent import center, vulic, get

peaks = pd.read_csv("peaks.csv")
stars = peaks.query("csc_d<0.6 and radius<2.1 and on1>150").drop_duplicates("csc")
coords = np.vstack(([center, vulic], stars[["ra", "dec"]].values))


def measure(v):
    with fits.open(get(v)) as f:
        assert int(f[1].header["OBS_ID"]) == v.obsid and f[1].verify_checksum() == 1
        d = f[1].data
        assert len(d) == v.events
        w = WCS(f[1].header, keysel=["pixel"], colsel=[11, 12])
        scale = abs(w.wcs.cdelt[0]) * 3600
        target, south, *anchors = w.all_world2pix(coords, 1) * scale
        xy = np.c_[d["x"], d["y"]].astype(float) * scale
        xy = xy[(d["energy"] >= 300) & (d["energy"] < 7000)]
        shift = [v.shift_x_as, v.shift_y_as]
        if not np.isfinite(v.shift_x_as):
            tree = cKDTree(xy)
            nearby = tree.query_ball_point(anchors, 1.7)
            delta = [
                xy[idx].mean(axis=0) - a
                for a, idx in zip(anchors, nearby)
                if len(idx) >= 10
            ]
            shift = np.median(delta, axis=0) if len(delta) >= 4 else np.zeros(2)
        offsets = xy - target - shift
        offsets = offsets[np.abs(offsets).max(axis=1) < 45]
        a = np.linalg.norm(offsets, axis=1)
        b = np.linalg.norm(offsets - (south - target), axis=1)
        return dict(
            obsid=v.obsid,
            file=v.file,
            camera=v.camera,
            year=v.year,
            dx=shift[0],
            dy=shift[1],
            target3=(a <= 3).sum(),
            target2=(a <= 2).sum(),
            south2=(b <= 2).sum(),
            sky=((a > 12) & (a <= 20)).sum(),
            local=((a > 20) & (a <= 40)).sum(),
        )


if __name__ == "__main__":
    old = pd.read_csv("older.csv")
    now = pd.read_csv("observations.csv").query('camera=="ACIS-I"')
    data = pd.concat([old, now], ignore_index=True)
    z = pd.DataFrame(measure(v) for v in data.itertuples())
    pd.testing.assert_frame_equal(z, pd.read_csv("neighbor.csv"))
    z["epoch"] = np.where(z.year < 2021, "1999-2015", z.year.astype(str))
    groups = z.groupby(["camera", "epoch"])[
        ["target3", "target2", "south2", "sky"]
    ].sum()
    groups["sky_per_2as"] = groups.sky / 64
    print(groups.round(2).to_string())
