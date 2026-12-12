"""Dossier of one object: every covering exposure of every filter and date is fetched, both components are fitted
(two PSFs, positions free around the given sky offset), and tables and figures are written.
usage: 10_dossier.py <tag> <pid> <ra> <dec> <rid> <dE arcsec> <dN arcsec> [--field Fxx] [--noharvest] [--maxexp 60] [--filters F062,F158] [--fromsel seldir]
Outputs in work/qsopair/cand/<tag>/: phot.csv (per exposure), sed.csv (per filter and date), panels.png, sed.png"""
import os, sys, glob, json, subprocess, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
from psfphot import *
import cover
import pandas as pd
from scipy import ndimage
warnings.simplefilter("ignore"); os.chdir(ROOT)
tag, pid, ra, dec, rid, dE, dN = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])
arg = lambda k, d: (sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d)
OUT = WORK + "/cand/" + tag; os.makedirs(OUT, exist_ok=True)
SYSF = json.load(open(WORK + "/sys.json")) if os.path.exists(WORK + "/sys.json") else {"default": 0.06}
MAXEXP = int(arg("--maxexp", 60))
FROMSEL = arg("--fromsel", None)      # use the cutouts already harvested for the search (ids from <seldir>/meas_all.parquet)
if "--noharvest" not in sys.argv and FROMSEL is None:
    fld = arg("--field", pid.split("_")[0])
    C = cover.coverage([pid], [ra], [dec], fields={fld})
    if "--filters" in sys.argv:            # follow-up rule F4: only the filters named (those with at least two dates)
        C = C[C.filt.isin(arg("--filters", "").split(","))]
    # at most MAXEXP exposures, spread over filters and dates (farthest from the edges first)
    C = C.sort_values("edge", ascending=False)
    C["rk"] = C.groupby(["filt", "date"]).cumcount()
    C = C.sort_values(["rk", "filt", "date"]).head(MAXEXP)
    C["role"] = "D"; C["ra"] = ra; C["dec"] = dec; C["rid"] = rid; C["tier"] = ""
    C.to_csv(OUT + "/jobs.csv", index=False)
    print("covering exposures used:", C.groupby(["filt", "date"]).size().to_dict(), flush=True)
    subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "05_harvest.py"), OUT + "/jobs.csv", OUT + "/cut", "0", "1", "--nostars", "--noprefilter", "--threads", "4"], check=True)
_psf = {}


def lin_cov(models, d, w):
    A = np.stack([m * w for m in models], 1)
    a, *_ = np.linalg.lstsq(A, d * w, rcond=None)
    cov = np.linalg.pinv(A.T @ A)
    r = d * w - A @ a
    return a, np.sqrt(np.diag(cov)), float(r @ r)


def cutouts():
    if FROMSEL is None:
        for s in sorted(glob.glob(OUT + "/cut/cut_*.npz")):
            M = pd.read_parquet(s.replace(".npz", ".parquet")); z = np.load(s)
            for i in range(len(M)):
                yield M.iloc[i], z, i
    else:
        MA = pd.read_parquet(FROMSEL + "/meas_all.parquet", columns=["cid", "oid", "kind"])
        for cid in MA.cid[(MA.oid == pid)]:
            base, i = cid.split(":"); i = int(i)
            yield pd.read_parquet(WORK + "/" + base + ".parquet").iloc[i], np.load(WORK + "/" + base + ".npz"), i


rows = []; best = {}
for m, z, i in cutouts():
    if True:
        if m.psf not in _psf:
            zz = np.load(WORK + "/crds/" + m.psf.replace(".asdf", ".npz")); _psf[m.psf] = (zz["grid"], zz["px"], zz["py"])
        psf = PSF(*_psf[m.psf], m.xdet, m.ydet)
        d = z["data"][i].astype(float); e = z["err"][i].astype(float); bad = z["bad"][i].astype(bool)
        sy = SYSF.get(m.filt, SYSF["default"])
        o = analyse(psf, d, e, bad, 48.0, 48.0, rid=2.0, sys=sy, do_close=False, wide_sn=1e9)
        row = dict(exp=m.exp, det=m.det, filt=m.filt, start=m.start, date=m.start[:10], exptime=m.exptime, ok=o["ok"], why=o.get("why", ""))
        if o["ok"]:
            J = np.array([[m.j00, m.j01], [m.j10, m.j11]]); dx, dy = np.linalg.solve(J, [dE, dN])
            mk = (~bad) & np.isfinite(d) & np.isfinite(e) & (e > 0)
            dd = np.where(mk, d - o["bkg"], 0.0); ee = np.where(mk, e, 1e30) * o["escale"]
            mod1 = o["f"] * psf(o["x"], o["y"], shape=d.shape)
            s2 = np.sqrt(ee ** 2 + (sy * mod1) ** 2)
            half = int(min(46, max(6, np.ceil(np.hypot(dx, dy)) + 5)))
            p2 = fit2(psf, dd, s2, mk, o["x"], o["y"], half=half, x2=o["x"] + dx, y2=o["y"] + dy)
            row.update(sn1=o["sn"], f1_single=o["f"] * m.njy_per_dn, nbad_core=o["nbad_core"])
            if p2 is not None:
                # which fitted component is the primary (nearer to the one-PSF position)?
                if np.hypot(p2["x1"] - o["x"], p2["y1"] - o["y"]) > np.hypot(p2["x2"] - o["x"], p2["y2"] - o["y"]):
                    p2.update(x1=p2["x2"], y1=p2["y2"], f1=p2["f2"], x2=p2["x1"], y2=p2["y1"], f2=p2["f1"])
                yy, xx = np.indices(d.shape)
                box = (np.abs(xx - round(o["x"])) <= half) & (np.abs(yy - round(o["y"])) <= half) & mk
                ma = psf(p2["x1"], p2["y1"], shape=d.shape); mb = psf(p2["x2"], p2["y2"], shape=d.shape)
                s3 = np.sqrt(ee ** 2 + (sy * (p2["f1"] * ma + p2["f2"] * mb)) ** 2)
                a, ea, c2 = lin_cov([ma[box], mb[box], np.ones(box.sum())], dd[box], 1.0 / s3[box])
                oE, oN = J @ np.array([p2["x2"] - p2["x1"], p2["y2"] - p2["y1"]])
                # point-likeness of the companion: chi2 of the pair model in a 5x5 box on the companion, against a broadened companion
                cb = (np.abs(xx - round(p2["x2"])) <= 2) & (np.abs(yy - round(p2["y2"])) <= 2) & mk
                bro = ndimage.gaussian_filter(mb, 0.9)
                r_psf = (dd - a[0] * ma - a[1] * mb - a[2])[cb] / s3[cb]
                ab, _, c2b = lin_cov([ma[box], bro[box], np.ones(box.sum())], dd[box], 1.0 / s3[box])
                r_bro = (dd - ab[0] * ma - ab[1] * bro - ab[2])[cb] / s3[cb]
                row.update(f1=a[0] * m.njy_per_dn, e1=ea[0] * m.njy_per_dn, f2=a[1] * m.njy_per_dn, e2=ea[1] * m.njy_per_dn, chi2=c2, n=int(box.sum()),
                           pE=float((J @ np.array([p2["x1"] - 48.0, p2["y1"] - 48.0]))[0]), pN=float((J @ np.array([p2["x1"] - 48.0, p2["y1"] - 48.0]))[1]),
                           oE=oE, oN=oN, sep=float(np.hypot(oE, oN)), pa=float(np.degrees(np.arctan2(oE, oN)) % 360),
                           chi2c_psf=float(r_psf @ r_psf), chi2c_broad=float(r_bro @ r_bro), ncomp=int(cb.sum()))
                key = (m.filt, m.start[:10])
                if o["nbad_core"] == 0 and (key not in best or o["sn"] > best[key][0]):
                    res1 = np.where(mk, dd - mod1, np.nan); res2 = np.where(mk, dd - a[0] * ma - a[1] * mb - a[2], np.nan)
                    best[key] = (o["sn"], np.where(mk, dd, np.nan), res1, res2, J, (o["x"], o["y"]), (p2["x2"], p2["y2"]), m.njy_per_dn, m.exp + " " + m.det)
        rows.append(row)
Ph = pd.DataFrame(rows); Ph.to_csv(OUT + "/phot.csv", index=False)
g = Ph[Ph.ok & Ph.f1.notna() & (Ph.nbad_core == 0)] if "f1" in Ph else Ph.iloc[:0]
if len(g):
    # Roman positions of both components: the cutout centre (48, 48) is the catalogue position mapped through the per-exposure
    # sky-to-pixel fit; pE, pN is the fitted primary relative to it. Scatter over exposures is the internal accuracy.
    cd = np.cos(np.radians(dec)); pE, pN, oE_, oN_ = g.pE.median(), g.pN.median(), g.oE.median(), g.oN.median()
    json.dump(dict(pid=pid, ra_cat=ra, dec_cat=dec, n=int(len(g)), pE=float(pE), pN=float(pN), pE_sd=float(g.pE.std()), pN_sd=float(g.pN.std()),
                   oE=float(oE_), oN=float(oN_), oE_sd=float(g.oE.std()), oN_sd=float(g.oN.std()),
                   ra1=float(ra + pE / 3600 / cd), dec1=float(dec + pN / 3600), ra2=float(ra + (pE + oE_) / 3600 / cd), dec2=float(dec + (pN + oN_) / 3600)),
              open(OUT + "/pos.json", "w"), indent=1)
sed = []
for (filt, date), q in g.groupby(["filt", "date"]):
    w1 = 1 / q.e1 ** 2; w2 = 1 / q.e2 ** 2
    f1 = (q.f1 * w1).sum() / w1.sum(); f2 = (q.f2 * w2).sum() / w2.sum()
    e1 = max(1 / np.sqrt(w1.sum()), q.f1.std() / np.sqrt(len(q)) if len(q) > 1 else 0); e2 = max(1 / np.sqrt(w2.sum()), q.f2.std() / np.sqrt(len(q)) if len(q) > 1 else 0)
    sed.append(dict(filt=filt, date=date, n=len(q), f1_njy=f1, e1_njy=e1, f2_njy=f2, e2_njy=e2, m1=31.4 - 2.5 * np.log10(max(f1, 1e-3)), m2=31.4 - 2.5 * np.log10(max(f2, 1e-3)),
                    q=f2 / f1, e_q=f2 / f1 * np.hypot(e1 / f1, e2 / max(f2, 1e-9)), sep=q.sep.median(), sep_sd=q.sep.std(), pa=q.pa.median(), pa_sd=q.pa.std(),
                    pointlike_frac=float((q.chi2c_psf <= q.chi2c_broad).mean())))
S = pd.DataFrame(sed); S.to_csv(OUT + "/sed.csv", index=False)
pd.set_option("display.width", 250)
print(S.round(4).to_string(index=False))

# ---------------------------------------------------------------- figures
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
keys = sorted(best, key=lambda k: (k[0], k[1]))
if keys:
    n = len(keys); fig, ax = plt.subplots(3, n, figsize=(2.3 * n, 7.2), squeeze=False); SAVE = {}
    for j, k in enumerate(keys):
        sn, im, r1, r2, J, p1, p2, scale, lab = best[k]
        # resample north up, east left, 0.0275 arcsec/px, 4.4 arcsec field (or larger for wide pairs)
        fov = max(3.0, 2.6 * np.hypot(dE, dN)); npx = 160; ps = fov / npx
        Jinv = np.linalg.inv(J)
        yy, xx = np.mgrid[0:npx, 0:npx]
        east = -(xx - npx / 2) * ps; north = (yy - npx / 2) * ps
        px = p1[0] + Jinv[0, 0] * east + Jinv[0, 1] * north; py = p1[1] + Jinv[1, 0] * east + Jinv[1, 1] * north
        vmax = np.nanpercentile(im, 99.9)
        for nm_, arr_ in (("img", im), ("res1", r1), ("res2", r2)):          # north-up resampled arrays, nJy per pixel, for the asset maker
            SAVE["%s_%s_%s" % (k[0], k[1], nm_)] = (ndimage.map_coordinates(np.nan_to_num(arr_), [py, px], order=1, mode="constant", cval=0.0) * scale).astype("f4")
        SAVE["%s_%s_fov" % (k[0], k[1])] = np.float32(fov)
        for i, (arr, ttl) in enumerate(((im, "image"), (r1, "minus primary PSF"), (r2, "minus both PSFs"))):
            a = ndimage.map_coordinates(np.nan_to_num(arr), [py, px], order=0, mode="constant", cval=0.0)
            lim = vmax if i == 0 else max(np.nanpercentile(np.abs(r1), 99.7), 1e-6)
            ax[i, j].imshow(np.arcsinh(a / (0.03 * lim)), origin="lower", cmap="gray", vmin=-1.5 if i else -0.5, vmax=np.arcsinh(1 / 0.03), interpolation="nearest")
            ax[i, j].set_xticks([]); ax[i, j].set_yticks([])
            if i == 0: ax[i, j].set_title("%s %s\n%s" % (k[0], k[1], lab[-14:]), fontsize=7, color="#191919")
            if j == 0: ax[i, j].set_ylabel(ttl, fontsize=8, color="#191919")
            if i == 1:
                ax[i, j].plot([npx / 2 - dE / ps], [npx / 2 + dN / ps], marker="o", ms=14, mfc="none", mec="#f47230", mew=0.8)
        ax[2, j].plot([8, 8 + 1.0 / ps], [8, 8], color="w", lw=1.5); ax[2, j].text(8, 12, '1"', color="w", fontsize=7)
    np.savez_compressed(OUT + "/panels.npz", **SAVE)
    fig.suptitle("%s  (N up, E left)" % tag, fontsize=9, color="#191919"); fig.tight_layout()
    fig.savefig(OUT + "/panels.png", dpi=110); plt.close(fig)
if len(S):
    WL = dict(F062=0.62, F087=0.87, F106=1.06, F129=1.29, F146=1.46, F158=1.58, F184=1.84, F213=2.13)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    S["wl"] = S.filt.map(WL)
    for comp, col, lab in (("1", "#257de0", "primary"), ("2", "#f47230", "companion")):
        ax[0].errorbar(S.wl, S["m" + comp], yerr=1.0857 * S["e%s_njy" % comp] / S["f%s_njy" % comp].clip(lower=1e-9), fmt="o", ms=5, color=col, label=lab, lw=1)
    ax[0].invert_yaxis(); ax[0].set_xlabel("wavelength (micron)"); ax[0].set_ylabel("AB magnitude"); ax[0].legend(frameon=False, fontsize=8)
    ax[0].set_title("Spectral energy distributions (all dates)", fontsize=9)
    for filt, q in S.groupby("filt"):
        ax[1].errorbar(pd.to_datetime(q.date), q.q, yerr=q.e_q, fmt="o-", ms=4, lw=1, label=filt)
    ax[1].set_ylabel("flux ratio companion / primary"); ax[1].set_xlabel("date"); ax[1].legend(frameon=False, fontsize=7, ncol=2); ax[1].tick_params(axis="x", labelrotation=30)
    ax[1].set_title("Flux ratio by filter and date", fontsize=9)
    for a in ax:
        a.grid(alpha=0.25, lw=0.5); a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(OUT + "/sed.png", dpi=110); plt.close(fig)
print("written", OUT)
