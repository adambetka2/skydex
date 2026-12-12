"""Catalogue-level dip injections: box/trapezoid dips multiplied into real
raw fluxes of sampled stars, identical detrending (subset mode reusing the
real ensemble common mode) and identical cuts.
Usage: 03_inject.py --src lmc --det wfi01 --date 1 --nstar 800 [--seed 7]
       03_inject.py --src bulge1054 --unit f3_n2_wfi05 --nstar 800
Output per set: work/muse_occulters/results/inj_<set>.csv
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse, time
import numpy as np
import pandas as pd

SRC_DIRS = {"lmc": "work/lmc/lc", "m13": "work/m13/lc", "p1092": "work/exoplanet/lc1092"}
DEPTHS = [0.05, 0.10, 0.20, 0.40]


def profile(W, kind):
    if kind == "box" or W == 1:
        return np.ones(W)
    p = np.ones(W); p[0] = 0.5; p[-1] = 0.5
    if W == 2:
        p = np.array([0.75, 1.0])
    return p


def assess(z, r, zap, rap, t_h, usable_local, sign=-1, min_base=8, dxa=None, dya=None):
    Sb, Wb, Ib = dipbox.best_box(z, t_h, sign=sign)
    out = []
    for j in range(len(z)):
        i0 = int(Ib[j]); W = int(Wb[j])
        m = dipbox.metrics(z[j], r[j], zap[j], rap[j], t_h, i0, W, sign=sign,
                           dxrow=None if dxa is None else dxa[j], dyrow=None if dya is None else dya[j])
        m["S_second"] = dipbox.second_box_S(z[j], t_h, sign, i0, W)
        ok, stage = dipbox.passes_cuts(m, float(Sb[j]), W, min_base=min_base)
        out.append((float(Sb[j]), W, i0, int(ok), stage, m))
    return out


def main():
    global dipbox
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True, choices=list(SRC_DIRS) + ["bulge1054"])
    ap.add_argument("--det", default="wfi01")
    ap.add_argument("--date", type=int, default=1)
    ap.add_argument("--unit", default="")
    ap.add_argument("--nstar", type=int, default=800)
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.abspath(os.path.join(here, "..", ".."))
    sys.path.insert(0, here)
    import dipbox as _dipbox
    dipbox = _dipbox
    rng = np.random.default_rng(args.seed + hash((args.src, args.det, args.date, args.unit)) % 100000)
    t0 = time.time()
    rows = []

    if args.src == "bulge1054":
        import importlib.util
        spec = importlib.util.spec_from_file_location("bulge_mod", os.path.join(here, "02_bulge.py"))
        B = importlib.util.module_from_spec(spec); spec.loader.exec_module(B)
        d = np.load(os.path.join(root, "work", "bulge", "lc", args.unit + ".npz"))
        F = np.array(d["psf_flux"], dtype="f4")
        bad = ~np.isfinite(F) | (F <= 0) | ((np.asarray(d["psf_flags"]) & B.BAD_PFLAG) != 0) | ((np.asarray(d["image_flags"]) & 1) != 0)
        F[bad] = np.nan
        Fap = np.array(d["aper02_flux"], dtype="f4")
        Fap[(~np.isfinite(Fap)) | (Fap <= 0) | ((np.asarray(d["image_flags"]) & 1) != 0)] = np.nan
        P = B.prep(F, Fap)
        mjd = np.asarray(d["mjd"], "f8"); t_h = (mjd - mjd.min()) * 24.0
        usable = np.where(P["usable"])[0]
        ids = rng.choice(usable, size=min(args.nstar, len(usable)), replace=False)
        Finj = F[ids].copy(); Finjap = Fap[ids].copy()
        med = P["med"][ids]
        mags = 31.4 - 2.5 * np.log10(np.where(med > 0, med, np.nan))
        ne = F.shape[1]
        truth = []
        for j in range(len(ids)):
            W = int(rng.integers(1, 4)); depth = float(DEPTHS[rng.integers(0, 4)])
            kind = "box" if rng.random() < 0.5 else "trap"
            i0 = int(rng.integers(6, max(7, ne - W - 6)))
            prof = profile(W, kind)
            Finj[j, i0:i0 + W] *= (1 - depth * prof)
            Finjap[j, i0:i0 + W] *= (1 - depth * prof)
            truth.append((W, depth, kind, i0))
        # detrend injected subset with real common mode cm; own median/sigma
        def sub(Fx, cm):
            md = np.nanmedian(Fx, axis=1)
            rr = (Fx / md[:, None] - 1).astype("f4") - cm[None, :]
            rr -= np.nanmedian(rr, axis=1, keepdims=True)
            sg = 1.4826 * np.nanmedian(np.abs(rr - np.nanmedian(rr, axis=1, keepdims=True)), axis=1)
            with np.errstate(all="ignore"):
                zz = rr / sg[:, None]
            return rr, zz, md
        r_i, z_i, _ = sub(Finj, P["cm"])
        ra_i, za_i, _ = sub(Finjap, P["cm"])
        res = assess(z_i, r_i, za_i, ra_i, t_h, np.ones(len(ids), bool), min_base=4,
                     dxa=np.asarray(d["dx"], dtype="f4")[ids], dya=np.asarray(d["dy"], dtype="f4")[ids])
        for j, (W, depth, kind, i0t) in enumerate(truth):
            S, Wb, i0, ok, stage, m = res[j]
            rows.append(dict(src=args.src, setname=args.unit, sid=int(ids[j]), mag=float(mags[j]),
                             W_in=W, depth_in=depth, kind=kind, i0_in=i0t,
                             S_box=S, W_rec=Wb, i0_rec=i0, pass_all=ok, fail_stage=stage,
                             depth_meas=m["depth_frac"]))
    else:
        os.environ["MUSE_LCSRC"] = os.path.join(root, SRC_DIRS[args.src])
        import lcprep as L
        S = L.load_set(args.det, args.date, names=("psf", "ap02", "dx", "dy", "iflag", "pflag", "err"))
        ref, inf = S["ref"], S["inf"]; t_h = S["t"]
        F = L.valid_flux(S, "psf")
        # full-ensemble staging (common mode etc.), keep P and D
        P = L.prep(F, ref, keep_cm=True)
        D = L.finish(P["r"], ref, inf, good=P["good"], cm_med=P["cm_med"], decor=True)
        usable = np.where(P["usable"])[0]
        ids = rng.choice(usable, size=min(args.nstar, len(usable)), replace=False)
        Fap = L.valid_flux(S, "ap02")
        Finj = np.array(F[ids], dtype="f4"); Finjap = np.array(Fap[ids], dtype="f4")
        ne = F.shape[1]
        truth = []
        for j in range(len(ids)):
            W = int(rng.integers(1, 4)); depth = float(DEPTHS[rng.integers(0, 4)])
            kind = "box" if rng.random() < 0.5 else "trap"
            i0 = int(rng.integers(10, max(11, ne - W - 10)))
            prof = profile(W, kind)
            Finj[j, i0:i0 + W] *= (1 - depth * prof)
            Finjap[j, i0:i0 + W] *= (1 - depth * prof)
            truth.append((W, depth, kind, i0))
        Di = L.detrend_subset(Finj, ids, P, D, ref, inf, decor=True)
        # aperture subset with same common mode
        meda = np.nanmedian(Finjap, axis=1)
        rap = (Finjap / meda[:, None] - 1).astype("f4") - P["cm"][ids]
        rap -= np.nanmedian(rap, axis=1, keepdims=True)
        siga = L._mad(rap, axis=1)
        with np.errstate(all="ignore"):
            zap = rap / siga[:, None]
        zap[:, D["bad_exp"]] = np.nan; rap[:, D["bad_exp"]] = np.nan
        res = assess(Di["z"], Di["r"], zap, rap, t_h, np.ones(len(ids), bool), min_base=8,
                     dxa=np.array(S["dx"], dtype="f4")[ids], dya=np.array(S["dy"], dtype="f4")[ids])
        mags = Di["mag"]
        for j, (W, depth, kind, i0t) in enumerate(truth):
            S, Wb, i0, ok, stage, m = res[j]
            rows.append(dict(src=args.src, setname=f"{args.det}_d{args.date}", sid=int(ids[j]),
                             ref_sid=int(ref.sid.values[ids[j]]) if "sid" in ref else int(ids[j]),
                             mag=float(mags[j]),
                             W_in=W, depth_in=depth, kind=kind, i0_in=i0t,
                             S_box=S, W_rec=Wb, i0_rec=i0, pass_all=ok, fail_stage=stage,
                             depth_meas=m["depth_frac"]))
    outdir = os.path.join(root, "work", "muse_occulters", "results")
    os.makedirs(outdir, exist_ok=True)
    setname = args.unit if args.src == "bulge1054" else f"{args.det}_d{args.date}"
    out = os.path.join(outdir, f"inj_{args.src}_{setname}.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    df = pd.DataFrame(rows)
    print(out, "n", len(df), "pass", int(df.pass_all.sum()),
          f"{time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
