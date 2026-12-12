"""Export the two positional links and fetch the missing M31 alias check."""

import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from survey import M31, M81, fetch

x = pd.read_csv("xmm.csv")
c = pd.read_csv("csc.csv")
x = x[x.quiet_before & (x.arcsec < 1)]
c = c[
    (c.host == "M31")
    & (c.arcsec < 1)
    & (c.hardness_ratio_ms < -0.9)
    & (c.hardness_ratio_hs < -0.9)
]
assert list(x.name) == [M81] and list(c.name) == [M31]
keys = ["name", "mjd", "ra_deg", "dec_deg", "xray", "ra", "dec", "arcsec"]
pd.concat([x[keys], c[keys]]).to_csv("catalog.csv", index=False)

# ATel 4301 gives more precise coordinates than the decimal SDSU columns.
atel = SkyCoord("00h42m59.09s +41d16m11.8s")
chandra = SkyCoord(c.iloc[0].ra, c.iloc[0].dec, unit="deg")
print("M31 ATel to CSC (arcsec):", atel.separation(chandra).arcsec)
events, header = fits.getdata("cache/acisf14196N003_e2_evt2.fits.gz", 1, header=True)
wcs = WCS(header, keysel=["pixel"], colsel=[11, 12])
soft = events[(events["energy"] >= 300) & (events["energy"] < 1000)]
sx, sy = wcs.all_world2pix(atel.ra.deg, atel.dec.deg, 1)
radius = np.hypot(soft["x"] - sx, soft["y"] - sy) * abs(wcs.wcs.cdelt[0]) * 3600
print("M31 ATel source and annulus:", sum(radius < 2), sum((radius >= 3) & (radius < 7)))

ned = fetch(
    "m31_alias.xml",
    "https://ned.ipac.caltech.edu/cgi-bin/objsearch?objname=2CXO+J004259.0%2B411611&of=xml_names&extend=no",
)
names = [r.findtext("TD") for r in ET.fromstring(ned).findall(".//TR")]
assert c.iloc[0].xray in names and "MESSIER 031:[VGB2016] 564" in names
v = fetch(
    "vulic.tsv",
    "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/461/3443&-c=10.74621%20%2b41.26994&-c.rs=30&-out.all=1",
)
matches = [
    line.split("\t")
    for line in v.decode().splitlines()
    if "\t004259.08+411611.7\t" in line
]
assert len(matches) == 1 and int(matches[0][2]) == 564 and matches[0][-1].strip() == ""
print("NED names:", names)
Path("aliases.txt").write_text(
    "\n".join(names) + "\nVulic et al. 2016: Seq 564, Match column blank.\n"
)
rows = pd.read_csv("images.csv", dtype={"obsid": str})
good = rows[(rows.target == M81) & (rows.band == 1) & (rows.coverage != "none")]
print(good.groupby("phase")[["on", "bg"]].sum())
print(
    "counts/ks graph:",
    good[(good.day > 0) & good.cam.str.startswith("PN")][
        ["day", "rate_ks", "rate_error"]
    ]
    .to_numpy()
    .tolist(),
)
