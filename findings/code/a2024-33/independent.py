"""Local aperture check independent of the mosaic coordinate transform."""

import gzip
import hashlib
from pathlib import Path
import warnings

import numpy as np
import requests
import sep
from astropy.io import fits
from astropy.io.fits.verify import VerifyWarning
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning

warnings.filterwarnings("ignore", category=FITSFixedWarning)
warnings.filterwarnings(
    "ignore",
    category=VerifyWarning,
    message="Invalid keyword for column [78]: Column null option.*",
)
center = [10.793060268236816, 41.29050370917079]
vulic = [10.792406, 41.288825]


def get(v):
    # Keep archive filenames, but hash and cache the uncompressed FITS bytes.
    path = Path("raw") / v.file
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        r = requests.get(v.url, timeout=180)
        r.raise_for_status()
        data = r.content
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        assert (
            data.startswith(b"SIMPLE") and hashlib.sha256(data).hexdigest() == v.sha256
        )
        path.write_bytes(data)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == v.sha256, v.file
    return path


def measure(v):
    with fits.open(get(v)) as f:
        assert f[1].verify_checksum() == 1 and f[1].verify_datasum() == 1
        d, h = f[1].data, f[1].header
        assert int(h["OBS_ID"]) == v.obsid and np.isclose(h["EXPOSURE"], v.live)
        assert h["TIMESYS"] == "TT" and h["TIMEZERO"] == 0
        start = Time(h["MJDREF"] + h["TSTART"] / 86400, format="mjd", scale="tt").utc
        assert start.isot[:10] == v.date and abs(start.mjd - v.mjd) < 2e-5
        acis = v.camera == "ACIS-I"
        w = WCS(h, keysel=["pixel"], colsel=[11, 12] if acis else [19, 20])
        scale = abs(w.wcs.cdelt[0]) * 3600
        assert np.isclose(scale, 0.492 if acis else 0.1318, atol=0.001)
        ref = w.all_world2pix([center], 1)[0]
        raw = (np.c_[d["X"], d["Y"]].astype(float) - ref) * scale
        xy = raw - [v.dx, v.dy]
        r = np.linalg.norm(xy, axis=1)
        keep = np.ones(len(d), bool)
        hard_on = hard_off = None
        if acis:
            keep = (d["energy"] >= 300) & (d["energy"] < 7000)
            hard = (d["PI"] >= 275) & (d["PI"] <= 480)
            hard_on = (hard & (r <= 3)).sum()
            hard_off = (hard & (r > 6) & (r <= 12)).sum()
        on = keep & (r <= 3)
        off = keep & (r > 6) & (r <= 12)
        half = (h["TSTART"] + h["TSTOP"]) / 2
        early = (d["TIME"][on] < half).sum()
        chip = np.c_[d["chipx"], d["chipy"]][on]
        _, num = np.unique(chip, axis=0, return_counts=True)
        im = np.histogram2d(*xy[keep].T, bins=400, range=[(-100, 100)] * 2)[0].T.copy()
        objects = sep.extract(im, 0.18 if acis else 0.42, minarea=5)
        peaks = (np.c_[objects["x"], objects["y"]] + 0.5) * 0.5 - 100
        return dict(
            obsid=v.obsid,
            date=v.date,
            camera=v.camera,
            exposure=v.live,
            on=on.sum(),
            off=off.sum(),
            background=off.sum() / 12,
            half1=early,
            half2=on.sum() - early,
            raw_unregistered=(np.linalg.norm(raw[keep], axis=1) <= 3).sum(),
            n_chip=len(num),
            max_per_pixel=num.max(initial=0),
            sep_offset=np.linalg.norm(peaks, axis=1).min(),
            hard_on=hard_on,
            hard_off=hard_off,
            mjd=v.mjd,
            counts_per_ks=on.sum() * 1000 / v.live,
        )
