"""Can a standard source finder detect the transient? Run after run.py in CIAO."""

import hashlib
from pathlib import Path
import subprocess
import tempfile
import warnings

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=FITSFixedWarning)
target = SkyCoord(10.793060268236816, 41.29050370917079, unit="deg")
control = SkyCoord(10.660772326044707, 41.26769889814986, unit="deg")
rows = []
subprocess.run(["punlearn", "dmcopy", "mkpsfmap", "celldetect"], check=True)
for v in pd.read_csv("inputs.csv").itertuples():
    path = Path("raw") / v.file
    assert hashlib.sha256(path.read_bytes()).hexdigest() == v.sha256
    hrc = v.camera == "HRC-I"
    with fits.open(path) as f:
        assert f[1].verify_checksum() == 1 and int(f[1].header["OBS_ID"]) == v.obsid
        w = WCS(f[1].header, keysel=["pixel"], colsel=[19, 20] if hrc else [11, 12])
        scale = abs(w.wcs.cdelt[0]) * 3600
    limits = "13312.5:19456.5:1" if hrc else "3072.5:5120.5:1"
    filters = ["[pi=1:253]", ""] if hrc else ["[energy=500:7000]"]
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        img, psf, src = [f"{tmp}/sky.{ext}" for ext in ("img", "psf", "src")]
        for band in filters:
            selection = f"{path}[events]{band}[bin x={limits},y={limits}]"
            subprocess.run(["dmcopy", selection, img, "clobber=yes"], check=True)
            if not Path(psf).exists():
                subprocess.run(
                    ["mkpsfmap", img, psf, "energy=1.5", "ecf=0.8"], check=True
                )
            subprocess.run(
                ["celldetect", img, src, "psffile=" + psf, "thresh=3", "clobber=yes"],
                check=True,
            )
            t = fits.getdata(src, 1)
            sky = SkyCoord(t["RA"], t["DEC"], unit="deg")
            xy = np.c_[t["X"], t["Y"]] - np.array([v.dx, v.dy]) / scale
            coords = w.all_pix2world(xy, 1)
            aligned = SkyCoord(*coords.T, unit="deg")
            sep = aligned.separation(target).arcsec
            j = np.argmin(sep)
            known = aligned.separation(control).arcsec.min()
            assert known < 2, (v.obsid, known)
            rows.append(
                dict(
                    obsid=v.obsid,
                    date=v.date,
                    band=band or "all",
                    detections=len(t),
                    control_arcsec=known,
                    raw_arcsec=sky[j].separation(target).arcsec,
                    registered_arcsec=sep[j],
                    nearby=sep[j] < 2,
                    raw_ra=t["RA"][j],
                    raw_dec=t["DEC"][j],
                    nearest_snr=t["SNR"][j],
                    nearest_rank=1 + (t["SNR"] > t["SNR"][j]).sum(),
                )
            )
            print(
                v.obsid,
                band,
                len(t),
                round(known, 3),
                round(sep[j], 3),
                t["SNR"][j],
                flush=True,
            )
pd.DataFrame(rows).to_csv("cells.csv", index=False)
