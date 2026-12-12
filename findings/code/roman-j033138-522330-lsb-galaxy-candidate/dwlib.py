"""Shared helpers for the dwarf-galaxy search: sky-cell inventory and WCS, coadd reading, binning, AB conversions."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import sys, re, json, subprocess, numpy as np, pandas as pd, requests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import l3io
from concurrent.futures import ThreadPoolExecutor
W = "work/dwarfgal"; B = "https://stpubdata.s3.amazonaws.com/"; UA = {"User-Agent": "python-requests"}
PIX = 0.055  # arcsec, sky-cell pixel
pat = re.compile(r"L3/r(\d{5})_p_v(\d+)_(\d{3}[mp]\d{2}x\d+y\d+)_(f\d{3})_asn.json")
def cells(prog):
    """inventory of L3 visit coadds of a program from the _asn.json files (cached)"""
    out = W + "/cells/cells_%s.csv" % prog; os.makedirs(W + "/cells", exist_ok=True)
    if os.path.exists(out): return pd.read_csv(out, dtype={"visit": str})
    S = requests.Session(); S.headers.update(UA)
    def get(k):
        for t in range(5):
            try: return S.get(B + k, timeout=60).json()
            except Exception:
                if t == 4: return None
    L = subprocess.run("grep -P '^roman/public/%s/L3/.*_(asn.json|coadd.asdf)' data/index/keys.tsv" % prog, shell=True, capture_output=True, text=True).stdout.splitlines()
    sizes = {l.split("\t")[0]: int(l.split("\t")[2]) for l in L if l.split("\t")[0].endswith("coadd.asdf")}; keys = [l.split("\t")[0] for l in L if l.split("\t")[0].endswith("asn.json")]
    with ThreadPoolExecutor(8) as ex: J = list(ex.map(get, keys))
    rows = []
    for k, j in zip(keys, J):
        m = pat.search(k)
        if not m or j is None: continue
        w = j["skycell_wcs_info"]; mem = [x["expname"] for x in j["products"][0]["members"]]; ck = k.replace("_asn.json", "_coadd.asdf")
        rows.append(dict(prog=prog, visit=m.group(2), cell=m.group(3), filt=m.group(4), nmem=len(mem), key=ck, size=sizes.get(ck, 0), ra_center=w["ra_center"], dec_center=w["dec_center"], ra_proj=w["ra_projection_center"], dec_proj=w["dec_projection_center"],
                         x0=w["x0_projection"], y0=w["y0_projection"], nx=w["nx"], ny=w["ny"], orientat=w["orientat"], pixel_scale=w["pixel_scale"], members=";".join(x.replace("_cal.asdf", "") for x in mem)))
    d = pd.DataFrame(rows); d.to_csv(out, index=False); return pd.read_csv(out, dtype={"visit": str})
def cellwcs(r, binf=1):
    """astropy WCS of a sky cell (TAN about the projection centre); binf>1 gives the WCS of the block-binned image"""
    from astropy.wcs import WCS
    w = WCS(naxis=2); w.wcs.ctype = ["RA---TAN", "DEC--TAN"]; w.wcs.crval = [r["ra_proj"], r["dec_proj"]]
    w.wcs.crpix = [(r["x0"] + 0.5) / binf + 0.5, (r["y0"] + 0.5) / binf + 0.5]; s = r["pixel_scale"] * binf; w.wcs.cd = [[-s, 0], [0, s]]; return w
def read_coadd(key, names=("data",)):
    hdr = l3io.header(key); out = {}
    for n in names: out[n] = l3io.read_array(key, n, hdr=hdr)
    return out, hdr[0]
def ab_sb(mjysr):
    """surface brightness in AB mag/arcsec^2 from MJy/sr"""
    return -2.5 * np.log10(np.maximum(mjysr, 1e-30) * 1e6 / 4.254517e10 / 3631.0)
MJYSR_TO_NJY_PER_PIX = 1e15 * (PIX / 206264.806) ** 2   # nJy per 0.055 arcsec pixel for 1 MJy/sr
def block(a, f, func=np.nanmean):
    ny, nx = a.shape[0] // f * f, a.shape[1] // f * f
    return func(a[:ny, :nx].reshape(ny // f, f, nx // f, f), axis=(1, 3))
def coadd_cutout(prog, visit, ra, dec, half_as, name="data"):
    """full-resolution (0.055 arcsec) cutout of a visit coadd around a position, from the cell whose centre is nearest.
    Only the needed rows are transferred when the array is stored uncompressed. Returns (array, cell name, (x, y) of the position in the cutout)."""
    import struct
    C = cells_new(prog); c = C[C.visit == visit].copy()
    c["d"] = np.hypot((c.ra_center - ra) * np.cos(np.radians(dec)), c.dec_center - dec); r = c.sort_values("d").iloc[0].to_dict()
    w = cellwcs(r); x, y = w.all_world2pix([[ra, dec]], 0)[0]; h = int(half_as / PIX); x1, x2 = max(0, int(x) - h), min(5000, int(x) + h + 1); y1, y2 = max(0, int(y) - h), min(5000, int(y) + h + 1)
    if x2 <= x1 or y2 <= y1: return None, r["cell"], (np.nan, np.nan)
    ytxt, offs, fb, size = l3io.header(r["key"]); src, shape, dt, bo = l3io.find_source(ytxt, name); off = offs[src]
    hd = l3io._rng(r["key"], off, off + 5); hs = struct.unpack(">H", hd[4:6])[0]; bh = l3io._rng(r["key"], off + 6, off + 6 + hs - 1); flags, comp, alloc, used, dsize = struct.unpack(">I4sQQQ", bh[:32])
    dtp = np.dtype(dt).newbyteorder("<" if bo == "little" else ">"); nx = shape[-1]
    if comp.rstrip(b"\0") == b"":
        a0 = off + 6 + hs + y1 * nx * dtp.itemsize; raw = l3io._par(r["key"], a0, a0 + (y2 - y1) * nx * dtp.itemsize - 1); a = np.frombuffer(raw, dtype=dtp).reshape(y2 - y1, nx)[:, x1:x2]
    else:
        a = l3io.read_array(r["key"], name, hdr=(ytxt, offs, fb, size)).reshape(shape[-2], shape[-1])[y1:y2, x1:x2]
    return np.array(a, dtype="f4"), r["cell"], (x - x1, y - y1)
def cells_new(prog):
    """Only the current-scheme sky cells. The release holds most visit coadds twice: once from pipeline 1.0.3 (old cell
    naming, x axis mirrored, no 'vparity' in the association) and once from 1.2.0 (vparity = -1). The two are told apart by
    the projection offsets: new scheme x0 = (50 - ix) * 4800 + 2499.5 and y0 = (50 - iy) * 4800 + 2499.5; the old scheme has
    the two indices swapped. Cells with ix == iy satisfy both and are resolved by reading the association file."""
    out = W + "/cells/cells_new_%s.csv" % prog
    if os.path.exists(out): return pd.read_csv(out, dtype={"visit": str})
    C = cells(prog).copy(); ij = C.cell.str.extract(r"x(\d+)y(\d+)").astype(int); C["ix"] = ij[0]; C["iy"] = ij[1]
    new = (np.abs(C.x0 - ((50 - C.ix) * 4800 + 2499.5)) < 1) & (np.abs(C.y0 - ((50 - C.iy) * 4800 + 2499.5)) < 1)
    old = (np.abs(C.y0 - ((50 - C.ix) * 4800 + 2499.5)) < 1) & (np.abs(C.x0 - ((50 - C.iy) * 4800 + 2499.5)) < 1)
    amb = C[new & old]; ok = {}
    S = requests.Session(); S.headers.update(UA)
    for cell in amb.cell.unique():
        k = amb[amb.cell == cell].key.iloc[0].replace("_coadd.asdf", "_asn.json")
        try: ok[cell] = "vparity" in S.get(B + k, timeout=60).json()["skycell_wcs_info"]
        except Exception: ok[cell] = False
    keep = new & (~old | C.cell.map(ok).fillna(False).astype(bool)); N = C[keep].reset_index(drop=True); N.to_csv(out, index=False)
    print("program %s: %d coadds, %d current-scheme, %d old-scheme dropped, %d diagonal cells checked (%d kept)" % (prog, len(C), len(N), len(C) - len(N), len(ok), sum(ok.values())))
    return pd.read_csv(out, dtype={"visit": str})
