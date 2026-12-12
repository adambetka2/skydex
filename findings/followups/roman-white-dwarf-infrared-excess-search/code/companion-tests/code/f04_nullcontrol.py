"""Null control for the spectrum test (amendment E1): a searched, unflagged white dwarf with a DESI DR1 main bright-program spectrum, nearest in G.
usage: f04_nullcontrol.py <target iwd>  -> work/wd/fu/nullcontrol_<iwd>.json"""
import sys; sys.path.insert(0, "code/wd/fu")
from fulib import *
from astropy.io import fits
exec(open("code/wd/fu/f02_desi.py").read().split("T = target_table()")[0].split("from astropy.io import fits")[1])   # spread, ang2pix_nest
it = int(sys.argv[1]); T = pd.read_csv("work/wd/wd_table.csv").set_index("iwd"); F = pd.read_csv("work/wd/wd_filter.csv"); G0 = float(T.loc[it].G)
amax = F[F.A.notna()].groupby("iwd").A.apply(lambda a: np.abs(a).max()); red = F[F.filt.isin(["f158", "f184", "f213"]) & F.A.notna()].groupby("iwd").size()
c = T[(T.status == "searched") & (T.tier_raw == 0) & (T["sample"] == "primary") & (T.mkind == "DA") & (T.dec > -15)].copy(); c["amax"] = amax; c["nred"] = red; c = c[(c.amax < 2) & (c.nred > 0) & (c.single != True)]
c["dG"] = (c.G - G0).abs(); c = c.sort_values("dG"); tried = []
for i, r in c.head(15).iterrows():
    hp = ang2pix_nest(64, r.ra, r.dec); url = "https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/main/bright/%d/%d/redrock-main-bright-%d.fits" % (hp // 100, hp, hp)
    b = get(url, tag="fu desi null-control search hp %d (iwd %d)" % (hp, i), raw=True, retries=0, timeout=300); row = dict(iwd=int(i), wd=r.wd, G=float(r.G), healpix=int(hp), found=False)
    if b is not None:
        h = fits.open(io.BytesIO(b)); fm = h["FIBERMAP"].data; d = np.hypot((fm["TARGET_RA"] - r.ra) * np.cos(np.radians(r.dec)), fm["TARGET_DEC"] - r.dec) * 3600; k = int(np.argmin(d)); row.update(nearest_arcsec=float(d[k]))
        if d[k] < 2: row.update(found=True, targetid=str(int(fm["TARGETID"][k])))
    tried.append(row); print(row)
    if row["found"]: break
json.dump(dict(target=it, tried=tried, chosen=tried[-1] if tried and tried[-1]["found"] else None), open(FU + "/nullcontrol_%d.json" % it, "w"), indent=1)
