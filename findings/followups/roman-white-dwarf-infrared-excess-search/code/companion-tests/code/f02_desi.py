"""Is there a DESI DR1 spectrum? Public tree data.desi.lbl.gov, per-HEALPix redrock files (nside 64, nested) of the main survey programs;
the pixel number is computed here and checked against the coordinates in the file. usage: f02_desi.py <iwd> ..."""
import sys; sys.path.insert(0, "code/wd/fu")
from fulib import *
from astropy.io import fits
def spread(v):
    r = 0
    for b in range(16): r |= ((v >> b) & 1) << (2 * b)
    return r
def ang2pix_nest(nside, ra, dec):
    z = np.sin(np.radians(dec)); za = abs(z); tt = (ra % 360.0) / 90.0
    if za <= 2.0 / 3.0:
        t1 = nside * (0.5 + tt); t2 = nside * z * 0.75; jp = int(t1 - t2); jm = int(t1 + t2); ifp = jp // nside; ifm = jm // nside
        face = (4 if ifp == 4 else ifp + 4) if ifp == ifm else (ifp if ifp < ifm else ifm + 8); ix = jm & (nside - 1); iy = nside - (jp & (nside - 1)) - 1
    else:
        ntt = min(int(tt), 3); tp = tt - ntt; tmp = nside * np.sqrt(3 * (1 - za)); jp = min(int(tp * tmp), nside - 1); jm = min(int((1 - tp) * tmp), nside - 1)
        face, ix, iy = (ntt, nside - jm - 1, nside - jp - 1) if z >= 0 else (ntt + 8, jp, jm)
    return face * nside * nside + (spread(ix) | (spread(iy) << 1))
T = target_table(); out = []
for i in [int(x) for x in sys.argv[1:]]:
    t = T.loc[i]; ra, dec = float(t.ra), float(t.dec); hp = ang2pix_nest(64, ra, dec); R = FU + "/raw/%d" % i; os.makedirs(R, exist_ok=True)
    for surv, prog in (("main", "bright"), ("main", "dark"), ("main", "backup"), ("sv3", "bright"), ("sv1", "bright"), ("special", "bright")):
        url = "https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/%s/%s/%d/%d/redrock-%s-%s-%d.fits" % (surv, prog, hp // 100, hp, surv, prog, hp)
        b = get(url, tag="fu desi dr1 redrock %s %s hp %d (%d)" % (surv, prog, hp, i), raw=True, retries=0, timeout=300)
        if b is None: out.append(dict(iwd=i, healpix=hp, survey=surv, program=prog, file="not present or not reachable")); continue
        h = fits.open(io.BytesIO(b)); fm = h["FIBERMAP"].data; d = np.hypot((fm["TARGET_RA"] - ra) * np.cos(np.radians(dec)), fm["TARGET_DEC"] - dec) * 3600; k = int(np.argmin(d))
        row = dict(iwd=i, healpix=hp, survey=surv, program=prog, file="read", n_targets=len(fm), ra_range="%.2f-%.2f" % (fm["TARGET_RA"].min(), fm["TARGET_RA"].max()), dec_range="%.2f-%.2f" % (fm["TARGET_DEC"].min(), fm["TARGET_DEC"].max()), nearest_arcsec=float(d[k]), targetid="T%d" % int(fm["TARGETID"][k]))
        if d[k] < 2.0:
            rr = h["REDSHIFTS"].data; j = int(np.where(rr["TARGETID"] == fm["TARGETID"][k])[0][0]); row.update(spectype=str(rr["SPECTYPE"][j]), subtype=str(rr["SUBTYPE"][j]), z=float(rr["Z"][j]), zwarn=int(rr["ZWARN"][j]))
        out.append(row)
    print(pd.DataFrame([o for o in out if o["iwd"] == i]).to_string())
pd.DataFrame(out).to_csv(FU + "/desi_dr1_search.csv", index=False)
