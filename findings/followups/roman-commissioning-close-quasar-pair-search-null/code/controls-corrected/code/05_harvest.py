"""Harvest 97 x 97 px cutouts (data, err, bad-pixel mask) of parents and of Gaia control stars from remote L2 images.
For each detector-exposure in the job list: read the L4 per-exposure catalogue (sky-to-pixel polynomial; S/N pre-filter),
fetch only the 256-row chunks that hold a parent, cut parents and up to 4 control stars per chunk, save shards.
usage: 05_harvest.py <jobs.csv> <outdir> <worker k> <of n> [--nostars] [--noprefilter] [--threads 4]"""
import os, sys, io, json, time, zlib, warnings, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
import pandas as pd, pyarrow.parquet as pq
from scipy import ndimage
warnings.simplefilter("ignore")
os.chdir(ROOT)
jobs_csv, outdir, wk, wn = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
NOSTARS = "--nostars" in sys.argv; NOPRE = "--noprefilter" in sys.argv
H = 48; ROWS = 256
os.makedirs(outdir, exist_ok=True); os.makedirs(WORK + "/crds", exist_ok=True)
J = pd.read_csv(jobs_csv)
E = pd.read_csv(WORK + "/exposures.csv").set_index("exp")
groups = sorted(J.groupby(["prog", "exp", "det", "filt"]).groups.keys())
groups = [g for i, g in enumerate(groups) if (zlib.crc32(("%s%s" % (g[1], g[2])).encode()) % wn) == wk]
donelog = outdir + "/done_%d.txt" % wk
done = set(open(donelog).read().split()) if os.path.exists(donelog) else set()
print("worker %d/%d: %d detector-exposures, %d already done" % (wk, wn, len(groups), len(done)), flush=True)
L4COLS = ["x_psf", "y_psf", "ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "aper04_flux", "aper04_flux_err", "psf_flags", "is_extended", "sharpness", "fwhm"]
_gaia = {}


def gaia_stars(field):
    if field not in _gaia:
        fn = WORK + "/cat/%s_gaia.csv" % field
        if not os.path.exists(fn):
            _gaia[field] = None
        else:
            g = pd.read_csv(fn, low_memory=False)
            pmsn = np.hypot(g.pmRA / g.e_pmRA, g.pmDE / g.e_pmDE); plxsn = g.Plx / g.e_Plx
            g["pmsn"] = pmsn; g["plxsn"] = plxsn
            sel = (g.Gmag >= 16) & (g.Gmag <= 20.8) & ((pmsn >= 5) | (plxsn >= 5)) & (g.QSO == 0)
            _gaia[field] = g[sel].reset_index(drop=True)
    return _gaia[field]


def design(xi, eta, o):
    return np.stack([xi ** i * eta ** j for i in range(o + 1) for j in range(o + 1 - i)], 1)


class Mapper:
    """(ra, dec) -> detector (x, y) polynomial fitted to the L4 catalogue's own PSF positions."""

    def __init__(self, c):
        ok = np.isfinite(c.x_psf) & np.isfinite(c.ra_psf) & (c.psf_flux / c.psf_flux_err > 15)
        c = c[ok]
        self.n = len(c)
        self.ra0, self.dec0 = float(c.ra_psf.median()), float(c.dec_psf.median())
        self.o = 5 if self.n >= 150 else (3 if self.n >= 40 else (1 if self.n >= 8 else -1))
        if self.o < 0:
            return
        xi, eta = tan_offsets(c.ra_psf.values, c.dec_psf.values, self.ra0, self.dec0)
        A = design(xi / 250, eta / 250, self.o)
        self.cx = np.linalg.lstsq(A, c.x_psf.values, rcond=None)[0]; self.cy = np.linalg.lstsq(A, c.y_psf.values, rcond=None)[0]
        self.rms = float(np.hypot(np.std(A @ self.cx - c.x_psf.values), np.std(A @ self.cy - c.y_psf.values)))

    def xy(self, ra, dec):
        xi, eta = tan_offsets(np.atleast_1d(ra), np.atleast_1d(dec), self.ra0, self.dec0)
        A = design(xi / 250, eta / 250, self.o)
        return A @ self.cx, A @ self.cy

    def jac(self, ra, dec):
        """d(east, north arcsec)/d(x, y px) at a sky position: 2x2 matrix [[dE/dx, dE/dy], [dN/dx, dN/dy]]."""
        e = 0.2 / 3600.0
        x0, y0 = self.xy(ra, dec); xe, ye = self.xy(ra + e / np.cos(np.radians(dec)), dec); xn, yn = self.xy(ra, dec + e)
        M = np.array([[(xe - x0)[0] / 0.2, (xn - x0)[0] / 0.2], [(ye - y0)[0] / 0.2, (yn - y0)[0] / 0.2]])   # d(x,y)/d(E,N)
        return np.linalg.inv(M)


def ensure_psf(name):
    name = name.replace("crds://", "")
    out = WORK + "/crds/" + name.replace(".asdf", ".npz")
    if os.path.exists(out):
        return name
    import asdf, requests
    r = requests.get("https://roman-crds.stsci.edu/unchecked_get/references/roman/" + name, headers=UA, timeout=600)
    r.raise_for_status()
    with asdf.open(io.BytesIO(r.content)) as af:
        R = af["roman"]
        grid = np.asarray(R["psf"])[0, 0].astype("f4")
        px = np.array(R["meta"]["pixel_x"], float); py = np.array(R["meta"]["pixel_y"], float)
        det = str(R["meta"]["instrument"]["detector"]); el = str(R["meta"]["instrument"]["optical_element"])
    tmp = out + ".tmp%d.npz" % os.getpid()
    np.savez(tmp, grid=grid, px=px, py=py, det=det, filt=el)
    os.replace(tmp, out)
    return name


shard = dict(data=[], err=[], bad=[], meta=[]); nshard = len([f for f in os.listdir(outdir) if f.startswith("cut_%d_" % wk) and f.endswith(".npz")])


def flush(force=False):
    global shard, nshard
    if len(shard["meta"]) >= 400 or (force and shard["meta"]):
        base = outdir + "/cut_%d_%04d" % (wk, nshard)
        np.savez(base + ".tmp.npz", data=np.array(shard["data"], "f4"), err=np.array(shard["err"], "f2"), bad=np.array(shard["bad"], "u1"))
        os.replace(base + ".tmp.npz", base + ".npz")
        pd.DataFrame(shard["meta"]).to_parquet(base + ".parquet")
        with open(donelog, "a") as f:
            f.write("\n".join(sorted(set(m["exp"] + "_" + m["det"] for m in shard["meta"]) | pending_done)) + "\n")
        pending_done.clear()
        shard = dict(data=[], err=[], bad=[], meta=[]); nshard += 1


pending_done = set()
t00 = time.time(); nrow = 0
import threading
from concurrent.futures import ThreadPoolExecutor
_lock = threading.Lock()
NT = int(sys.argv[sys.argv.index("--threads") + 1]) if "--threads" in sys.argv else 4


def do_group(grp):
    prog, exp, det, filt = grp
    tag = exp + "_" + det
    out = dict(tag=tag, cut=[], skipped=[], err=None)
    try:
        jj = J[(J.exp == exp) & (J.det == det)]
        field = jj.field.iloc[0]
        raw = http_get("roman/public/%s/L4/%s_%s_%s_cat.parquet" % (prog, exp, det, filt.lower()))
        c = pq.read_table(io.BytesIO(raw), columns=L4COLS).to_pandas()
        mp = Mapper(c)
        if mp.o < 0:
            print("  no astrometric map for", tag, "n =", mp.n, flush=True); return out
        x, y = mp.xy(jj.ra.values, jj.dec.values)
        # catalogue S/N of the nearest catalogue source within rid + 0.3 arcsec (pre-filter)
        cu = unit(c.ra_psf.values, c.dec_psf.values); sn_cat = np.zeros(len(jj));
        csn = np.nanmax(np.stack([np.nan_to_num(c.psf_flux / c.psf_flux_err), np.nan_to_num(c.aper04_flux / c.aper04_flux_err)]), 0)
        for k, r in enumerate(jj.itertuples()):
            near = np.abs(c.y_psf.values - y[k]) < 40
            if near.any():
                s = sep_arcsec(c.ra_psf.values[near], c.dec_psf.values[near], r.ra, r.dec)
                m = s <= r.rid + 0.3
                if m.any():
                    sn_cat[k] = np.nanmax(csn[near][m])
        keep = (x >= 8) & (x <= NX - 9) & (y >= 8) & (y <= NX - 9) & ((sn_cat >= 10) | NOPRE)
        targets = [dict(kind="P", oid=r.pid, role=r.role, ra=r.ra, dec=r.dec, rid=r.rid, x=float(x[k]), y=float(y[k]), sn_cat=float(sn_cat[k]), G=np.nan)
                   for k, r in enumerate(jj.itertuples()) if keep[k]]
        skipped = [dict(oid=r.pid, exp=exp, det=det, filt=filt, role=r.role, sn_cat=float(sn_cat[k]), x=float(x[k]), y=float(y[k])) for k, r in enumerate(jj.itertuples()) if not keep[k]]
        out["skipped"] = skipped
        if not targets:
            return out
        need = set()
        for t in targets:
            yc = int(round(t["y"]))
            need |= set(range(max(0, yc - H - 3) // ROWS, min(NX - 1, yc + H + 3) // ROWS + 1))
        need = sorted(need)
        # control stars in the fetched chunks
        if not NOSTARS:
            with _lock:
                g = gaia_stars(field)
            if g is not None and len(g):
                ep = float(pd.Timestamp(E.loc[exp, "start"]).to_julian_date() - 2457389.0) / 365.25      # years since J2016.0
                gra = g.RA_ICRS.values + (g.pmRA.fillna(0).values * ep / 3.6e6) / np.cos(np.radians(g.DE_ICRS.values)); gde = g.DE_ICRS.values + g.pmDE.fillna(0).values * ep / 3.6e6
                near = sep_arcsec(gra, gde, mp.ra0, mp.dec0) < 400
                gx, gy = mp.xy(gra[near], gde[near]); gi_ = np.nonzero(near)[0]
                rng = np.random.default_rng(zlib.crc32(tag.encode()))
                pu = unit([t["ra"] for t in targets], [t["dec"] for t in targets])
                for kch in need:
                    r0, r1 = kch * ROWS, min(NX, (kch + 1) * ROWS) - 1
                    lo = r0 + H + 2 if (kch - 1) not in need else r0; hi = r1 - H - 2 if (kch + 1) not in need else r1
                    m = (gy >= lo) & (gy <= hi) & (gx >= H + 2) & (gx <= NX - H - 3)
                    idx = np.nonzero(m)[0]
                    if len(idx) > 4:      # the same stars in every exposure: lowest hash of the Gaia source id
                        pri = np.array([zlib.crc32(str(g.Source.values[gi_[i]]).encode()) for i in idx])
                        idx = idx[np.argsort(pri)[:4]]
                    for i in idx:
                        s = g.iloc[gi_[i]]
                        if (np.degrees(np.arccos(np.clip(pu @ unit(gra[gi_[i]], gde[gi_[i]]), -1, 1))) * 3600 < 6).any():
                            continue
                        targets.append(dict(kind="S", oid=str(s.Source), role="S", ra=float(gra[gi_[i]]), dec=float(gde[gi_[i]]), rid=0.5, x=float(gx[i]), y=float(gy[i]), sn_cat=np.nan, G=float(s.Gmag)))
        # faint control sources (amendment A3): unresolved L4 catalogue sources of S/N 15-120, up to 3 per chunk
        if not NOSTARS:
            fsn = (c.psf_flux / c.psf_flux_err).values
            fok = np.isfinite(fsn) & (fsn >= 15) & (fsn <= 120) & (c.is_extended.values == False) & (c.psf_flags.values == 0)
            fx, fy, fra, fde = c.x_psf.values, c.y_psf.values, c.ra_psf.values, c.dec_psf.values
            pu = unit([t["ra"] for t in targets if t["kind"] == "P"], [t["dec"] for t in targets if t["kind"] == "P"])
            for kch in need:
                r0, r1 = kch * ROWS, min(NX, (kch + 1) * ROWS) - 1
                lo = r0 + H + 2 if (kch - 1) not in need else r0; hi = r1 - H - 2 if (kch + 1) not in need else r1
                idx = np.nonzero(fok & (fy >= lo) & (fy <= hi) & (fx >= H + 2) & (fx <= NX - H - 3))[0]
                if len(idx) > 3:
                    pri = np.array([zlib.crc32(("%d_%d" % (round(fra[i] * 1800), round(fde[i] * 1800))).encode()) for i in idx])
                    idx = idx[np.argsort(pri)[:3]]
                for i in idx:
                    if (np.degrees(np.arccos(np.clip(pu @ unit(fra[i], fde[i]), -1, 1))) * 3600 < 6).any():
                        continue
                    targets.append(dict(kind="F", oid="F_%d_%d" % (round(fra[i] * 18000), round(fde[i] * 18000)), role="F", ra=float(fra[i]), dec=float(fde[i]), rid=0.3,
                                        x=float(fx[i]), y=float(fy[i]), sn_cat=float(fsn[i]), G=np.nan))
        cf = CalFile("roman/public/%s/L2/%s_%s_%s_cal.asdf" % (prog, exp, det, filt.lower()))
        with _lock:
            psfname = ensure_psf(cf.epsf)
        cf.chunks("data", need, threads=1); cf.chunks("err", sorted(set(k // 2 for k in need)), threads=1)
        # the whole dq array, one request at a time (rows() would open 4 at once: with several workers that exceeds the bucket limit)
        cf.chunks("dq", range((NX * NX * 4 - 1) // CHUNK + 1), threads=1)
        dq = cf.rows("dq", 0, NX - 1)
        runs = []
        for k in need:
            if runs and runs[-1][1] == k - 1: runs[-1][1] = k
            else: runs.append([k, k])
        strips = {}
        for a, b in runs:
            r0, r1 = a * ROWS, min(NX, (b + 1) * ROWS) - 1
            strips[(r0, r1)] = (cf.rows("data", r0, r1), cf.rows("err", r0, r1))
        for t in targets:
            xc, yc = int(round(t["x"])), int(round(t["y"]))
            run = next(((r0, r1) for (r0, r1) in strips if r0 <= yc <= r1), None)
            if run is None:
                continue
            r0, r1 = run; D, Er = strips[run]
            # recentre on the brightest 3x3-smoothed pixel within rid
            rp = int(np.ceil(t["rid"] / 0.11)) + 1
            ya, yb, xa, xb = max(r0, yc - rp), min(r1, yc + rp) + 1, max(0, xc - rp), min(NX, xc + rp + 1)
            sub = D[ya - r0:yb - r0, xa:xb].astype("f8")
            bad = (dq[ya:yb, xa:xb] & 3) > 0
            sub = np.where(bad | ~np.isfinite(sub), np.nanmedian(sub), sub)
            sm = ndimage.uniform_filter(sub, 3, mode="nearest")
            yy, xx = np.mgrid[ya:yb, xa:xb]
            sm = np.where(np.hypot(xx - t["x"], yy - t["y"]) <= t["rid"] / 0.11, sm, -np.inf)
            j = np.unravel_index(np.argmax(sm), sm.shape); yc2, xc2 = int(yy[j]), int(xx[j])
            cd = np.full((2 * H + 1, 2 * H + 1), np.nan, "f4"); ce = np.full((2 * H + 1, 2 * H + 1), np.nan, "f4"); cb = np.ones((2 * H + 1, 2 * H + 1), "u1")
            ya, yb, xa, xb = max(r0, yc2 - H), min(r1, yc2 + H) + 1, max(0, xc2 - H), min(NX, xc2 + H + 1)
            sl = (slice(ya - (yc2 - H), yb - (yc2 - H)), slice(xa - (xc2 - H), xb - (xc2 - H)))
            cd[sl] = D[ya - r0:yb - r0, xa:xb]; ce[sl] = Er[ya - r0:yb - r0, xa:xb]; cb[sl] = ((dq[ya:yb, xa:xb] & 3) > 0).astype("u1")
            Jm = mp.jac(t["ra"], t["dec"])
            out["cut"].append((cd, ce, cb, dict(kind=t["kind"], oid=t["oid"], role=t["role"], field=field, prog=int(prog), exp=exp, det=det, filt=filt, start=cf.start, exptime=cf.exptime,
                                      ra=t["ra"], dec=t["dec"], rid=t["rid"], xdet=xc2, ydet=yc2, xpred=t["x"], ypred=t["y"], sn_cat=t["sn_cat"], G=t["G"],
                                      njy_per_dn=cf.njy_per_dn, psf=psfname, j00=Jm[0, 0], j01=Jm[0, 1], j10=Jm[1, 0], j11=Jm[1, 1], map_n=mp.n, map_o=mp.o, map_rms=mp.rms,
                                      frac_in=float(np.isfinite(cd).mean()))))
        cf.drop_cache(); del strips, dq
    except Exception as e:
        out["err"] = repr(e)[:300]
    return out


todo = [g for g in groups if (g[1] + "_" + g[2]) not in done]
with ThreadPoolExecutor(NT) as ex:
    for gi, out in enumerate(ex.map(do_group, todo)):
        if out["err"]:
            print("  FAILED", out["tag"], out["err"], flush=True)
            with open(outdir + "/failed_%d.txt" % wk, "a") as f:
                f.write(out["tag"] + "\t" + out["err"] + "\n")
        else:
            for cd, ce, cb, meta in out["cut"]:
                shard["data"].append(cd); shard["err"].append(ce); shard["bad"].append(cb); shard["meta"].append(meta); nrow += 1
            if out["skipped"]:
                pd.DataFrame(out["skipped"]).to_csv(outdir + "/skipped_%d.csv" % wk, mode="a", header=not os.path.exists(outdir + "/skipped_%d.csv" % wk), index=False)
            pending_done.add(out["tag"])
        flush()
        if gi % 50 == 0:
            print("  %d/%d groups, %d cutouts, %.0f s" % (gi + 1, len(todo), nrow, time.time() - t00), flush=True)
flush(force=True)
if pending_done:
    with open(donelog, "a") as f:
        f.write("\n".join(sorted(pending_done)) + "\n")
print("done: %d cutouts in %.0f s" % (nrow, time.time() - t00), flush=True)
