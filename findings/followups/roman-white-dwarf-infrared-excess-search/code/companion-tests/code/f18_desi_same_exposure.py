"""POST HOC (amendment E11): H-alpha window line flux in other fibres of the same DESI exposure and petal, against a sky-subtraction residual.
usage: f18_desi_same_exposure.py <iwd> <survey> <program> <healpix> <targetid>  -> work/wd/fu/desi_same_exposure_<iwd>.json"""
import sys; sys.path.insert(0, "code/wd/fu")
from fulib import *
import fulib
from astropy.io import fits
i = int(sys.argv[1]); surv, prog, hp, tid = sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
url = "https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/%s/%s/%d/%d/coadd-%s-%s-%d.fits" % (surv, prog, hp // 100, hp, surv, prog, hp); nreq = 0
def rng(a, b):
    global nreq
    for k in range(4):
        try:
            r = fulib._s.get(url, headers={"Range": "bytes=%d-%d" % (a, b - 1)}, timeout=300)
            if r.status_code in (200, 206) and len(r.content) == b - a: nreq += 1; return r.content
        except Exception: pass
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
H = {x["name"]: x for x in hdus}
def table(name):
    x = H[name]; hd = x["hdr"]; raw = rng(x["data"], x["data"] + x["size"]); hs = hd.tostring(); hs += " " * (-len(hs) % 2880); prim = fits.PrimaryHDU().header.tostring(); prim += " " * (-len(prim) % 2880)
    return fits.open(io.BytesIO(prim.encode() + hs.encode() + raw + b"\0" * (-len(raw) % 2880)))[1].data
fm = table("FIBERMAP"); ef = table("EXP_FIBERMAP"); E = pd.DataFrame({c: ef[c].astype(ef[c].dtype.newbyteorder("=")) for c in ("TARGETID", "EXPID", "PETAL_LOC", "FIBER")}); me = E[E.TARGETID == tid].iloc[0]; nexp = E.groupby("TARGETID").size()
same = E[(E.EXPID == me.EXPID) & (E.PETAL_LOC == me.PETAL_LOC) & (E.TARGETID != tid) & E.TARGETID.map(nexp).eq(1)].copy(); same["df"] = (same.FIBER - me.FIBER).abs(); same = same.sort_values("df").head(30)
rowof = {int(t): k for k, t in enumerate(fm["TARGETID"])}; w = H["R_WAVELENGTH"]; nw = w["hdr"]["NAXIS1"]; lam = np.frombuffer(rng(w["data"], w["data"] + nw * 8), dtype=">f8").astype(float); HA = 6564.61
CEN = json.load(open(FU + "/vel_t%d.json" % i))["emission"]["Halpha"]["centre_A"]
def line(t, c0=HA, half=6.0):
    r = rowof[int(t)]; fl = np.frombuffer(rng(H["R_FLUX"]["data"] + r * nw * 4, H["R_FLUX"]["data"] + (r + 1) * nw * 4), dtype=">f4").astype(float); iv = np.frombuffer(rng(H["R_IVAR"]["data"] + r * nw * 4, H["R_IVAR"]["data"] + (r + 1) * nw * 4), dtype=">f4").astype(float)
    s = (np.abs(lam - HA) <= 40) & (np.abs(lam - HA) > 9) & (iv > 0); c = (np.abs(lam - c0) <= half) & (iv > 0)
    if s.sum() < 30 or c.sum() < 4: return None
    p = np.polyfit(lam[s] - HA, fl[s], 1, w=np.sqrt(iv[s])); res = fl - np.polyval(p, lam - HA); dl = np.gradient(lam); esc = np.sqrt(np.mean(res[s] ** 2 * iv[s])); return float(np.sum(res[c] * dl[c])), float(np.sqrt(np.sum(dl[c] ** 2 / iv[c])) * esc), float(np.polyval(p, 0.0))
tg = line(tid); tgn = line(tid, CEN, 2.5); rows = []
for r_ in same.itertuples():
    x = line(r_.TARGETID); xn = line(r_.TARGETID, CEN, 2.5)
    if x and xn: rows.append(dict(narrow_flux=xn[0], e_narrow_flux=xn[1], targetid="T%d" % r_.TARGETID, fiber=int(r_.FIBER), objtype=str(fm["OBJTYPE"][rowof[int(r_.TARGETID)]]) if "OBJTYPE" in fm.dtype.names else "", line_flux=x[0], e_line_flux=x[1], continuum=x[2]))
T = pd.DataFrame(rows); T.to_csv(FU + "/desi_same_exposure_%d.csv" % i, index=False)
res = dict(iwd=i, post_hoc=True, expid=int(me.EXPID), petal=int(me.PETAL_LOC), fiber=int(me.FIBER), target_line_flux_1e17=tg[0], e_target_line_flux=tg[1], target_continuum=tg[2], n_other=len(T), other_median=float(T.line_flux.median()), other_rsd=float(1.4826 * np.median(np.abs(T.line_flux - T.line_flux.median()))), other_max=float(T.line_flux.max()), other_min=float(T.line_flux.min()), n_reaching_half_target=int((T.line_flux >= 0.5 * tg[0]).sum()), n_above_3sigma=int((T.line_flux / T.e_line_flux > 3).sum()), range_requests=nreq, narrow_centre_A=CEN, target_narrow_flux=tgn[0], e_target_narrow_flux=tgn[1], target_narrow_sigma=tgn[0] / tgn[1], other_narrow_median=float(T.narrow_flux.median()), other_narrow_rsd=float(1.4826 * np.median(np.abs(T.narrow_flux - T.narrow_flux.median()))), other_narrow_max=float(T.narrow_flux.max()), other_narrow_max_sigma=float((T.narrow_flux / T.e_narrow_flux).max()), n_narrow_reaching_half_target=int((T.narrow_flux >= 0.5 * tgn[0]).sum()), n_narrow_above_3sigma=int((T.narrow_flux / T.e_narrow_flux > 3).sum()))
json.dump(res, open(FU + "/desi_same_exposure_%d.json" % i, "w"), indent=1); open(LOG, "a").write("%s\tdata.desi.lbl.gov\tfu desi same-exposure fibres %s (%d range requests)\tOK\n" % (now(), url.split("/")[-1], nreq)); print(json.dumps(res))
