"""One target's spectrum out of a DESI DR1 per-pixel coadd file by HTTP range requests (the files are 0.6 GB; only headers and the target's
rows are read). usage: f03_desispec.py <iwd> <survey> <program> <healpix> <targetid>  -> work/wd/fu/raw/<iwd>/desi_coadd.npz, desi_exp_fibermap.csv"""
import sys; sys.path.insert(0, "code/wd/fu")
from fulib import *
import fulib
from astropy.io import fits
i = int(sys.argv[1]); surv, prog, hp, tid = sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); R = FU + "/raw/%d" % i
url = "https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/%s/%s/%d/%d/coadd-%s-%s-%d.fits" % (surv, prog, hp // 100, hp, surv, prog, hp); nreq = 0
def rng(a, b):
    global nreq
    for k in range(4):
        try:
            r = fulib._s.get(url, headers={"Range": "bytes=%d-%d" % (a, b - 1)}, timeout=300)
            if r.status_code in (200, 206) and len(r.content) == b - a: nreq += 1; return r.content
        except Exception as e: pass
        time.sleep(3)
    raise RuntimeError("range request failed %d-%d" % (a, b))
pos = 0; hdus = []
while True:
    try: blk = rng(pos, pos + 2880 * 12)
    except RuntimeError: break
    j = 0; cards = []; end = False
    while not end:
        if j + 2880 > len(blk): blk += rng(pos + len(blk), pos + len(blk) + 2880 * 12)
        for c in range(36):
            card = blk[j + 80 * c:j + 80 * (c + 1)].decode("ascii", "replace"); cards.append(card)
            if card.startswith("END "): end = True; break
        j += 2880
    h = fits.Header.fromstring("".join(cards)); nax = h.get("NAXIS", 0); n = 0
    if nax: n = abs(h["BITPIX"]) // 8 * h.get("GCOUNT", 1) * (h.get("PCOUNT", 0) + int(np.prod([h["NAXIS%d" % (k + 1)] for k in range(nax)])))
    hdus.append(dict(name=h.get("EXTNAME", "PRIMARY"), hdr=h, data=pos + j, size=n)); pos = pos + j + (n + 2879) // 2880 * 2880
    if hdus[-1]["name"] == "SCORES" or len(hdus) > 40: break
H = {x["name"]: x for x in hdus}; print("HDUs:", [x["name"] for x in hdus])
def table(name):
    """a binary table HDU read whole (header already known) and parsed by astropy from memory"""
    x = H[name]; hd = x["hdr"]; raw = rng(x["data"], x["data"] + x["size"]); hs = hd.tostring(); hs += " " * (-len(hs) % 2880)
    prim = fits.PrimaryHDU().header.tostring(); prim += " " * (-len(prim) % 2880)
    t = fits.open(io.BytesIO(prim.encode() + hs.encode() + raw + b"\0" * (-len(raw) % 2880)))[1].data; return None, t
_, fm = table("FIBERMAP"); row = int(np.where(fm["TARGETID"] == tid)[0][0]); print("row", row, "of", len(fm), "TARGET_RA/DEC", fm["TARGET_RA"][row], fm["TARGET_DEC"][row])
_, ef = table("EXP_FIBERMAP"); e = ef[ef["TARGETID"] == tid]; cols = [c for c in ("TARGETID", "NIGHT", "EXPID", "TILEID", "PETAL_LOC", "FIBER", "MJD", "EXPTIME", "FIBERSTATUS") if c in e.dtype.names]
pd.DataFrame({c: e[c].astype(e[c].dtype.newbyteorder("=")) for c in cols}).to_csv(R + "/desi_exp_fibermap.csv", index=False)
out = dict(fibermap_names=np.array(fm.dtype.names), targetid=tid)
for k in ("COADD_NUMEXP", "COADD_EXPTIME", "COADD_NUMNIGHT", "COADD_NUMTILE", "MEAN_MJD", "MIN_MJD", "MAX_MJD", "FLUX_G", "FLUX_R", "FLUX_Z", "MWS_TARGET", "DESI_TARGET", "COADD_FIBERSTATUS"):
    if k in fm.dtype.names: out["fm_" + k] = fm[k][row]
for arm in "BRZ":
    w = H[arm + "_WAVELENGTH"]; nw = w["hdr"]["NAXIS1"]; out[arm + "_wave"] = np.frombuffer(rng(w["data"], w["data"] + nw * abs(w["hdr"]["BITPIX"]) // 8), dtype=">f8" if w["hdr"]["BITPIX"] == -64 else ">f4").astype(float)
    for q, dt in (("FLUX", ">f4"), ("IVAR", ">f4"), ("MASK", ">i4")):
        x = H["%s_%s" % (arm, q)]; b = abs(x["hdr"]["BITPIX"]) // 8; assert x["hdr"]["NAXIS1"] == nw
        out["%s_%s" % (arm, q.lower())] = np.frombuffer(rng(x["data"] + row * nw * b, x["data"] + (row + 1) * nw * b), dtype=dt if b == 4 else dt.replace("4", "8")).astype(float)
np.savez(R + "/desi_coadd.npz", **out); open(LOG, "a").write("%s\tdata.desi.lbl.gov\tfu desi coadd rows %s target %d (%d range requests)\tOK\n" % (now(), url.split("/")[-1], tid, nreq))
print({k: (v if np.ndim(v) == 0 else v.shape) for k, v in out.items() if k != "fibermap_names"}); print(pd.read_csv(R + "/desi_exp_fibermap.csv").to_string())
