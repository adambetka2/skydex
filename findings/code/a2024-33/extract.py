"""Run from this directory in CIAO 4.18 with CALDB, ciao-contrib and astropy."""

import gzip, hashlib, subprocess, warnings
from urllib.request import urlopen
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np

shifts = {
    27423: (-0.8361868899493174, -0.24107355380556328),
    27421: (-0.33564115935587324, -0.15892220398359314),
    27363: (-0.5395950460949734, -0.11933615672137421),
    27422: (-0.22008916791230604, -0.33151086813847996),
}
target = [10.793060268236816, 41.29050370917079]
warnings.simplefilter("ignore", FITSFixedWarning)
Path("input").mkdir(exist_ok=True)
for line in Path("inputs.sha256").read_text().splitlines():
    digest, name = line.split()
    file = Path(name)
    if not file.exists():
        oid = file.name[5:10]
        part = "secondary" if "msk1" in name else "primary"
        url = f"https://cxc.cfa.harvard.edu/cdaftp/byobsid/{oid[-1]}/{oid}/{part}/{file.name}.gz"
        with urlopen(url, timeout=120) as stream:
            file.write_bytes(gzip.decompress(stream.read()))
    assert hashlib.sha256(file.read_bytes()).hexdigest() == digest
    with fits.open(file) as hdul:
        assert hdul[1].verify_checksum() == hdul[1].verify_datasum() == 1

for r in [3, 4.5]:
    for obs, shift in shifts.items():
        if r != 3 and obs not in [27423, 27421]:
            continue
        evt = f"input/acisf{obs}N002_evt2.fits"
        h = fits.getheader(evt, 1)
        wcs = WCS(h, keysel=["pixel"], colsel=[11, 12])
        x, y = wcs.all_world2pix([target], 1)[0] + np.array(shift) / 0.492
        a, d = wcs.all_pix2world([[x, y]], 1)[0]
        label = f"o{obs}r{int(10 * r)}"
        print(label, x, y, a, d, flush=True)
        subprocess.run(["punlearn", "specextract", "ardlib"], check=True)
        subprocess.run(
            [
                "specextract",
                f"{evt}[sky=circle({x},{y},{r / 0.492})]",
                label,
                f"bkgfile={evt}[sky=annulus({x},{y},{6 / 0.492},{12 / 0.492})]",
                "asp=input/" + h["ASOLFILE"],
                "mskfile=input/" + h["MASKFILE"],
                "badpixfile=input/" + h["BPIXFILE"],
                f"refcoord={a} {d}",
                "weight=no",
                "correctpsf=yes",
                "binarfcorr=0.5",
                "bkgresp=no",
                "grouptype=NONE",
                "binspec=NONE",
                "parallel=no",
                "clobber=yes",
                "verbose=1",
            ],
            check=True,
        )
        counts = fits.getdata(label + ".pi", 1)["COUNTS"]
        data = fits.getdata(evt, 1)
        keep = (
            np.hypot(data["X"].astype(float) - x, data["Y"].astype(float) - y) * 0.492
            <= r
        )
        hist = np.bincount(data["PI"][keep].astype(int), minlength=1025)[1:1025]
        assert np.array_equal(counts, hist)
        print("PI channels verified", hist.sum(), flush=True)
