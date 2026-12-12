"""Bulge program-1054 night-2 dip search on work/bulge/lc/f*_n2_wfi*.npz
units (35 exposures, irregular cadence). Night 1 excluded (trailed first
exposures). Same box/metrics/cuts as the matrix search; baseline minimum 4
valid points per side (fewer exposures), window 30 exposures.
Usage: 02_bulge.py --unit f3_n2_wfi05 [--seed 20261212]
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse, json, time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dipbox

BAD_PFLAG = (1 << 1) | (1 << 12)


def prep(F, Fap):
    n, ne = F.shape
    med = np.nanmedian(F, axis=1)
    nval = np.isfinite(F).sum(1)
    usable = (nval >= 0.6 * ne) & np.isfinite(med) & (med > 0)
    r = (F / med[:, None] - 1).astype("f4")
    r[~usable] = np.nan
    cm = np.nanmedian(r, axis=0)  # per-exposure common mode over usable stars
    r = (r - cm[None, :]).astype("f4")
    r -= np.nanmedian(r, axis=1, keepdims=True)
    sig = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r, axis=1, keepdims=True)), axis=1)
    with np.errstate(all="ignore"):
        z = r / sig[:, None]
    # aperture: own median/common mode/sigma
    meda = np.nanmedian(Fap, axis=1)
    with np.errstate(all="ignore"):
        ra = (Fap / meda[:, None] - 1).astype("f4") - cm[None, :]
    ra[~usable] = np.nan
    ra -= np.nanmedian(np.where(np.isfinite(ra), ra, np.nan), axis=1, keepdims=True)
    siga = 1.4826 * np.nanmedian(np.abs(ra - np.nanmedian(ra, axis=1, keepdims=True)), axis=1)
    with np.errstate(all="ignore"):
        za = ra / siga[:, None]
    return dict(r=r, z=z.astype("f4"), rap=ra, zap=za.astype("f4"), med=med, meda=meda,
                sig=sig, siga=siga, usable=usable, cm=cm)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--unit", required=True)
    ap.add_argument("--seed", type=int, default=20261212)
    args = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.abspath(os.path.join(here, "..", ".."))
    path = os.path.join(root, "work", "bulge", "lc", args.unit + ".npz")
    t0 = time.time()
    d = np.load(path)
    F = np.array(d["psf_flux"], dtype="f4")
    bad = ~np.isfinite(F) | (F <= 0) | ((np.asarray(d["psf_flags"]) & BAD_PFLAG) != 0) | ((np.asarray(d["image_flags"]) & 1) != 0)
    F[bad] = np.nan
    Fap = np.array(d["aper02_flux"], dtype="f4")
    badap = ~np.isfinite(Fap) | (Fap <= 0) | ((np.asarray(d["image_flags"]) & 1) != 0)
    Fap[badap] = np.nan
    P = prep(F, Fap)
    z, r, zap, rap = P["z"], P["r"], P["zap"], P["rap"]
    mjd = np.asarray(d["mjd"], "f8"); t_h = (mjd - mjd.min()) * 24.0
    usable = P["usable"]
    mag = 31.4 - 2.5 * np.log10(np.where(P["med"] > 0, P["med"], np.nan))
    exps = [str(e) for e in d["exp"]]
    rows = []; counts = {}

    dxm = np.asarray(d["dx"], dtype="f4"); dym = np.asarray(d["dy"], dtype="f4")

    def run_mode(mode, zz, rr, zapp, rapp, sign, dxa=None, dya=None):
        Sb, Wb, Ib = dipbox.best_box(zz, t_h, sign=sign)
        trig = np.where(usable & (Sb >= 7.0))[0]
        counts[mode] = dict(n_stars=int(usable.sum()), n_trig=int(len(trig)))
        npass = 0
        for sidx in trig:
            i0 = int(Ib[sidx]); W = int(Wb[sidx])
            m = dipbox.metrics(zz[sidx], rr[sidx], zapp[sidx], rapp[sidx], t_h, i0, W, sign=sign,
                               dxrow=None if dxa is None else dxa[sidx], dyrow=None if dya is None else dya[sidx])
            m["S_second"] = dipbox.second_box_S(zz[sidx], t_h, sign, i0, W)
            ok, stage = dipbox.passes_cuts(m, float(Sb[sidx]), W, min_base=4)
            npass += int(ok)
            rows.append(dict(
                src="bulge1054", det=args.unit, date=2, mode=mode, sid=int(sidx),
                ref_sid=int(sidx),
                ra=float(d["ra"][sidx]), dec=float(d["dec"][sidx]),
                x=float(d["x"][sidx]), y=float(d["y"][sidx]),
                mag=float(mag[sidx]), sigma_frac=float(P["sig"][sidx]), med_flux=float(P["med"][sidx]),
                S_box=float(Sb[sidx]), W=W, istart=i0, t_start_h=float(t_h[i0]),
                mjd_start=float(mjd[i0]), exp_start=exps[i0],
                pass_all=int(ok), fail_stage=stage, **m))
        counts[mode]["n_pass"] = npass

    run_mode("real", z, r, zap, rap, sign=-1, dxa=dxm, dya=dym)
    run_mode("inverted", z, r, zap, rap, sign=+1, dxa=dxm, dya=dym)
    rng = np.random.default_rng(args.seed + abs(hash(args.unit)) % 100000)
    perm = np.argsort(rng.random(z.shape), axis=1)
    # NOTE: scrambled bulge rows lose the visit time structure by design (control).
    run_mode("scrambled",
             np.take_along_axis(z, perm, axis=1), np.take_along_axis(r, perm, axis=1),
             np.take_along_axis(zap, perm, axis=1), np.take_along_axis(rap, perm, axis=1), sign=-1,
             dxa=np.take_along_axis(dxm, perm, axis=1), dya=np.take_along_axis(dym, perm, axis=1))

    outdir = os.path.join(root, "work", "muse_occulters", "search")
    os.makedirs(outdir, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(outdir, args.unit + ".csv"), index=False)
    meta = dict(src="bulge1054", det=args.unit, date=2, n_stars=int(z.shape[0]), n_exp=int(z.shape[1]),
                n_usable=int(usable.sum()), span_h=float(t_h.max() - t_h.min()),
                median_cadence_min=float(np.median(np.diff(t_h)) * 60),
                counts=counts, seconds=float(time.time() - t0), seed=args.seed)
    with open(os.path.join(outdir, args.unit + ".json"), "w") as f:
        json.dump(meta, f, indent=1)
    print(args.unit, "usable", meta["n_usable"],
          {k: (v["n_trig"], v["n_pass"]) for k, v in counts.items()},
          f"{meta['seconds']:.0f}s", flush=True)


if __name__ == "__main__":
    main()
