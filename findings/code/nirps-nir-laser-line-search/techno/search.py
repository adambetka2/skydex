"""Main search pass (PREREG-techno §3): channels S1a, S1b, S1c, E, K and the stack H for S2.

usage: search.py TARGETDIR OUTDIR [--planet P,TP,e,w,vmax] [--rows N]
Writes OUTDIR/main.npz (full-length S' arrays, stacks, scales) and OUTDIR/peaks_*.json.
"""
import sys, json, time, pathlib, argparse
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import *  # noqa
from scipy.ndimage import correlate1d

KP = np.arange(5, 51, 1.0)
DPHI = np.arange(0, 1, 0.02)
NB = 200
THR = dict(S1a=5.5, S1b=6.0, S1c=7.0, S2=6.0)


def phase_bins(bjd, P, Tc, nb=NB):
    ph = ((bjd - Tc) / P) % 1.0
    b = np.minimum((ph * nb).astype(int), nb - 1)
    return ph, b


def bin_rows(num, den, b, ph, nb=NB):
    used = np.unique(b)
    nB = np.zeros((len(used), num.shape[1]))
    dB = np.zeros_like(nB)
    phB = np.zeros(len(used))
    for j, u in enumerate(used):
        m = b == u
        nB[j] = num[m].sum(0)
        dB[j] = den[m].sum(0)
        z = np.exp(2j * np.pi * ph[m]).mean()
        phB[j] = (np.angle(z) / (2 * np.pi)) % 1.0
    return nB, dB, phB


def run(tdir, odir, planet=None, rows=None, raw=False):
    T = Target(tdir)
    odir = pathlib.Path(odir); odir.mkdir(parents=True, exist_ok=True)
    K = T.k
    R = {k: np.zeros(K, np.float32) for k in ("S1a", "E", "Kst", "S1b_max", "H", "W", "D", "S1a_sc", "E_sc", "K_sc")}
    R["S1b_arg"] = np.full(K, -1, np.int32)
    nblk = -(-K // RB)
    S1c_sc = np.full((T.n, nblk), np.nan, np.float32)
    S1b_sc = np.full((len(KP), len(DPHI), nblk), np.nan, np.float32)
    pk = {c: [] for c in ("S1a", "S1a_neg", "S1b", "S1b_neg", "S1c", "S1c_neg", "E", "Kst")}
    sE = vshift(T.berv)
    if planet:
        P_, TP, e_, w_ = planet
        Tc = tc_from_tp(P_, TP, e_, w_)
        ph, b = phase_bins(T.bjd, P_, Tc)
    t0 = time.time()
    for lo, hi in T.chunks():
        ch = T.load(lo, hi)
        a = ch["a"]
        P = prep(ch, raw=raw)
        num, den = P["w"] * P["d"], P["w"]
        cs = slice(lo - a, hi - a)
        # S1a stellar-frame residual stack
        n1, d1 = num.sum(0), den.sum(0)
        S = mf(n1, d1)
        sc = robust_scale(S, a, lo, hi, d1 > 0)
        Sp = S[cs] / sc
        R["S1a"][lo:hi], R["S1a_sc"][lo:hi], R["W"][lo:hi] = Sp, sc, d1[cs]
        with np.errstate(all="ignore"):
            R["D"][lo:hi] = (n1 / d1)[cs]
            R["H"][lo:hi] = (np.nansum(np.nan_to_num(P["h"]) * den, 0) / d1)[cs]
        for nm, sg in (("S1a", 1), ("S1a_neg", -1)):
            p, v = peaks(sg * Sp, THR["S1a"], lo, lo, hi)
            pk[nm] += [dict(k=int(x), S=float(sg * y)) for x, y in zip(p, v)]
        # E: Earth-frame residual stack; K: sky stack (Earth frame)
        en, ed = shift_stack(num, den, sE)
        S = mf(en, ed)
        sc = robust_scale(S, a, lo, hi, ed > 0)
        R["E"][lo:hi] = S[cs] / sc
        R["E_sc"][lo:hi] = sc
        p, v = peaks(R["E"][lo:hi], 4.0, lo, lo, hi)
        pk["E"] += [dict(k=int(x), S=float(y)) for x, y in zip(p, v)]
        # K: DRS sky (OH model) stack in Earth frame, as matched-filter amplitude in star-continuum units (Deviation D2)
        kn_, kd_ = shift_stack(P["w"] * P["kn"], den, sE)
        with np.errstate(all="ignore"):
            Ka = correlate1d(kn_, G, mode="constant") / correlate1d(kd_, G2, mode="constant")
        R["Kst"][lo:hi] = np.nan_to_num(Ka[cs])
        # S1c single epochs
        S = mf(num, den)
        sc = robust_scale(S, a, lo, hi, den > 0)
        Sp = S[:, cs] / sc
        for j in range(lo // RB, -(-hi // RB)):
            S1c_sc[:, j] = sc[:, max(lo, j * RB) - lo]
        for i in range(T.n):
            for nm, sg in (("S1c", 1), ("S1c_neg", -1)):
                p, v = peaks(sg * Sp[i], THR["S1c"], lo, lo, hi)
                pk[nm] += [dict(k=int(x), i=i, S=float(sg * y)) for x, y in zip(p, v)]
        del S, Sp, sc
        # S1b planet frame
        if planet:
            nB, dB, phB = bin_rows(num, den, b, ph)
            best = np.zeros(hi - lo)
            arg = np.full(hi - lo, -1)
            cand = {}
            for ik, kp in enumerate(KP):
                for jf, dphi in enumerate(DPHI):
                    s = vshift(kp * np.sin(2 * np.pi * (phB + dphi)))
                    pn, pd = shift_stack(nB, dB, s)
                    S = mf(pn, pd)
                    sc = robust_scale(S, a, lo, hi, pd > 0)
                    for j in range(lo // RB, -(-hi // RB)):
                        S1b_sc[ik, jf, j] = sc[max(lo, j * RB) - lo]
                    Sp = S[cs] / sc
                    m = Sp > best
                    best[m] = Sp[m]
                    arg[m] = ik * len(DPHI) + jf
                    for nm, sg in (("S1b", 1), ("S1b_neg", -1)):
                        p, v = peaks(sg * Sp, THR["S1b"], lo, lo, hi)
                        for x, y in zip(p, v):
                            key = (nm, int(x) // 5)
                            if key not in cand or abs(y) > abs(cand[key]["S"]):
                                cand[key] = dict(k=int(x), S=float(sg * y), Kp=float(kp), dphi=float(dphi))
            R["S1b_max"][lo:hi], R["S1b_arg"][lo:hi] = best, arg
            for (nm, _), v in cand.items():
                pk[nm].append(v)
        print(f"chunk {lo}-{hi} done {time.time() - t0:.0f}s", flush=True)
    np.savez(odir / "main.npz", S1c_sc=S1c_sc, S1b_sc=S1b_sc, wave=T.wave, berv=T.berv, bjd=T.bjd,
             vsys=T.vsys, **R)
    json.dump(pk, open(odir / "peaks.json", "w"))
    print("counts", {c: len(v) for c, v in pk.items()}, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("tdir"); ap.add_argument("odir")
    ap.add_argument("--planet", default=None)
    ap.add_argument("--raw", action="store_true")
    a = ap.parse_args()
    pl = tuple(float(x) for x in a.planet.split(",")) if a.planet else None
    run(a.tdir, a.odir, pl, raw=a.raw)
