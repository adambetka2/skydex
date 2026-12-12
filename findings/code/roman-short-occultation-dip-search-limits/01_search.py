"""Catalogue-level dip search of one matrix light-curve set (dips, inverted
brightenings, and one time-scrambled control through identical code).
Detrending copied from code/lmcshort/lcsearch.py (lcprep.py here; the source
files were not edited).
Usage: 01_search.py --src lmc --det wfi01 --date 1 [--seed 12345]
Sources: lmc -> work/lmc/lc ; m13 -> work/m13/lc ; p1092 -> work/exoplanet/lc1092
Outputs: work/muse_occulters/search/<src>_<det>_d<date>.csv (triggered rows, all modes)
         and .json (counts). Pruned z/r rows for triggered stars are NOT saved;
         neighbour checks use metrics recomputed in the pixel-vet stage.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse, json, time
import numpy as np

SRC_DIRS = {
    "lmc": "work/lmc/lc",
    "m13": "work/m13/lc",
    "p1092": "work/exoplanet/lc1092",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True, choices=sorted(SRC_DIRS))
    ap.add_argument("--det", required=True)
    ap.add_argument("--date", type=int, default=0)
    ap.add_argument("--seed", type=int, default=20261212)
    args = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.abspath(os.path.join(here, "..", ".."))
    os.environ["MUSE_LCSRC"] = os.path.join(root, SRC_DIRS[args.src])
    sys.path.insert(0, here)
    import dipbox
    import lcprep as L

    t0 = time.time()
    S = L.load_set(args.det, args.date,
                   names=("psf", "ap02", "dx", "dy", "iflag", "pflag", "err"))
    ref, inf = S["ref"], S["inf"]
    t_h = S["t"]
    F = L.valid_flux(S, "psf")
    D = L.detrend(F, ref, inf, decor=True, keep_cm=True)
    z, r = D["z"], D["r"]
    dxm = np.array(S["dx"], dtype="f4"); dym = np.array(S["dy"], dtype="f4")
    usable = D["usable"]
    # aperture confirmation series: same common mode, own MAD sigma
    Fap = L.valid_flux(S, "ap02")
    medap = np.nanmedian(Fap, axis=1)
    rap = (Fap / medap[:, None] - 1).astype("f4") - D["cm"]
    rap[~usable] = np.nan
    sigap = L._mad(rap, axis=1)
    with np.errstate(all="ignore"):
        zap = rap / sigap[:, None]
    zap[:, D["bad_exp"]] = np.nan; rap[:, D["bad_exp"]] = np.nan
    mag = D["mag"]; sigma = D["sigma"]; med = D["med"]
    n, ne = z.shape
    rows = []
    counts = {}

    def run_mode(mode, zz, rr, zapp, rapp, sign, dxa=None, dya=None):
        Sb, Wb, Ib = dipbox.best_box(zz, t_h, sign=sign)
        # trigger for metric computation (loose, below final cuts)
        trig = np.where(usable & (Sb >= 7.0))[0]
        counts[mode] = dict(n_stars=int(usable.sum()), n_trig=int(len(trig)))
        for sidx in trig:
            i0 = int(Ib[sidx]); W = int(Wb[sidx])
            m = dipbox.metrics(zz[sidx], rr[sidx], zapp[sidx], rapp[sidx], t_h, i0, W, sign=sign,
                               dxrow=None if dxa is None else dxa[sidx], dyrow=None if dya is None else dya[sidx])
            m["S_second"] = dipbox.second_box_S(zz[sidx], t_h, sign, i0, W)
            ok, stage = dipbox.passes_cuts(m, float(Sb[sidx]), W, min_base=8)
            rows.append(dict(
                src=args.src, det=args.det, date=args.date, mode=mode, sid=int(sidx),
                ref_sid=int(ref.sid.values[sidx]) if "sid" in ref else int(sidx),
                ra=float(ref.ra.values[sidx]) if "ra" in ref else np.nan,
                dec=float(ref.dec.values[sidx]) if "dec" in ref else np.nan,
                x=float(ref.x_psf.values[sidx]), y=float(ref.y_psf.values[sidx]),
                mag=float(mag[sidx]), sigma_frac=float(sigma[sidx]), med_flux=float(med[sidx]),
                S_box=float(Sb[sidx]), W=W, istart=i0, t_start_h=float(t_h[i0]),
                mjd_start=float(inf.mjd_mid.values[i0]),
                exp_start=str(inf.exp.values[i0]),
                pass_all=int(ok), fail_stage=stage, **m))
        counts[mode]["n_pass"] = int(sum(1 for rr_ in rows if rr_["mode"] == mode and rr_["pass_all"]))

    run_mode("real", z, r, zap, rap, sign=-1, dxa=dxm, dya=dym)
    run_mode("inverted", z, r, zap, rap, sign=+1, dxa=dxm, dya=dym)
    # scrambled: permute epochs per star (same seed for every set size is fine)
    rng = np.random.default_rng(args.seed + hash((args.src, args.det, args.date)) % 100000)
    perm = np.argsort(rng.random(z.shape), axis=1)
    zs = np.take_along_axis(z, perm, axis=1)
    rs = np.take_along_axis(r, perm, axis=1)
    zaps = np.take_along_axis(zap, perm, axis=1)
    raps = np.take_along_axis(rap, perm, axis=1)
    dxs = np.take_along_axis(dxm, perm, axis=1)
    dys = np.take_along_axis(dym, perm, axis=1)
    run_mode("scrambled", zs, rs, zaps, raps, sign=-1, dxa=dxs, dya=dys)

    outdir = os.path.join(root, "work", "muse_occulters", "search")
    os.makedirs(outdir, exist_ok=True)
    base = f"{args.src}_{args.det}_d{args.date}"
    import pandas as pd
    pd.DataFrame(rows).to_csv(os.path.join(outdir, base + ".csv"), index=False)
    meta = dict(src=args.src, det=args.det, date=args.date, n_stars=int(n), n_exp=int(ne),
                n_usable=int(usable.sum()), span_h=float(t_h.max() - t_h.min()),
                median_cadence_min=float(np.median(np.diff(t_h)) * 60),
                counts=counts, seconds=float(time.time() - t0), seed=args.seed)
    with open(os.path.join(outdir, base + ".json"), "w") as f:
        json.dump(meta, f, indent=1)
    print(base, "usable", meta["n_usable"], "ne", ne,
          {k: (v["n_trig"], v["n_pass"]) for k, v in counts.items()},
          f"{meta['seconds']:.0f}s", flush=True)


if __name__ == "__main__":
    main()
