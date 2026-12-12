"""Run from a scratch copy of this directory. Downloads ~900 MiB unpacked."""

from astropy.coordinates import SkyCoord
from matplotlib.colors import LinearSegmentedColormap, LogNorm
import numpy as np
import pandas as pd
from PIL import Image
from scipy.ndimage import gaussian_filter

import blind
import detector
from independent import center, measure, vulic


def stamps(q):
    cmap = LinearSegmentedColormap.from_list(
        "photons",
        [
            "#050917",
            "#132347",
            "#245681",
            "#6eb9c4",
            "#e0f4db",
            "#fcda81",
            "#ffac56",
            "#fff9f6",
        ],
    )
    for name, ids in [
        ("early", [27363, 27422]),
        ("aug29", [27423]),
        ("aug31", [27421]),
    ]:
        visits = blind.obs[blind.obs.obsid.isin(ids)]
        sky = np.vstack([blind.read(v) for v in visits.itertuples()]) - [q.x, q.y]
        counts = np.histogram2d(*sky.T, bins=512, range=[(-64, 64)] * 2)[0].T[::-1]
        rate = gaussian_filter(counts, 4) * 1000 / visits.live.sum() / 0.25**2
        value = LogNorm(0.0015, 1.1, clip=True)(rate)
        Image.fromarray(cmap(value, bytes=True)[:, :, :3]).save(
            name + ".webp", quality=92, method=6
        )


peaks = blind.main()
sky = SkyCoord(*center, unit="deg")
dist = sky.separation(SkyCoord(peaks.ra, peaks.dec, unit="deg")).arcsec
q = peaks.iloc[dist.argmin()]
assert q.id == "A2024-33" and min(dist) < 1e-5
print(
    sky.to_string("hmsdms", precision=2),
    "neighbor separation:",
    sky.separation(SkyCoord(*vulic, unit="deg")).arcsec,
)
print(peaks.loc[dist < 2].assign(offset=dist[dist < 2]).to_string(index=False))
print("Held-out net counts:", q.on2 - q.off2 / 12)
print(
    peaks.loc[peaks.csc == "2CXO J004238.6+411603", ["id", "csc", "csc_d", "confirmed"]]
)
stamps(q)

visits = pd.read_csv("inputs.csv")
obs = blind.obs.set_index("obsid").loc[visits.obsid]
np.testing.assert_array_equal(obs.sha256, visits.sha256)
np.testing.assert_allclose(obs[["shift_x_as", "shift_y_as"]], visits[["dx", "dy"]])
counts = pd.DataFrame(measure(v) for v in visits.itertuples())
counts.to_csv("counts.csv", index=False)
print(counts.round(4).to_string(index=False))
for ids in [[27363, 27422], [27423, 27421], [23873, 29518]]:
    a = counts[counts.obsid.isin(ids)]
    print(
        ids,
        "on, background, net, approximate scatter:",
        a.on.sum(),
        a.off.sum() / 12,
        a.on.sum() - a.off.sum() / 12,
        np.sqrt(a.on.sum() + a.off.sum() / 144),
    )
late = counts[counts.obsid.isin([27423, 27421])]
print(
    "Aug 29 + 31 PI 275–480 on and expected background:",
    late.hard_on.sum(),
    late.hard_off.sum() / 12,
)
clear = pd.DataFrame(
    detector.audit(v) for v in visits.query('camera=="ACIS-I"').itertuples()
)
print(clear.round(3).to_string(index=False))
clear.to_csv("detector.csv", index=False)
near = pd.read_csv("nearest.csv").query("number==33")
np.testing.assert_allclose(
    sky.separation(SkyCoord(near.ra, near.dec, unit="deg")).arcsec, near.d, atol=1e-6
)
history = pd.read_csv("neighbor.csv")
print(history.groupby(history.year == 2024)[["target2", "south2", "sky"]].sum())
