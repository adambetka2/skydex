"""Injection-recovery (PREREG-techno §5 G1). One pass = up to 150 lines of one type, >= 60 A apart.

usage: inject.py TARGETDIR OUTDIR CHANNEL PASS [--planet P,TP,e,w] [--ref REF_OUT]
CHANNEL in S1a, S1b, S1c, S2. Appends results to OUTDIR/inj_<CHANNEL>.jsonl.
"""
import sys, json, pathlib, argparse
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import *  # noqa
from search import KP, DPHI, THR, phase_bins, bin_rows
from s2 import s2_stat, align_ref

LEVELS = [-2, -1, 0, 1, 2, 4]
S2AMP = [0.005, 0.01, 0.02, 0.04, 0.08, 0.16]
TOL = int(round(FWHM))


def choose_lines(valid, wave, rng, nmax=150, sep=60.0):
    cand = np.flatnonzero(valid)
    rng.shuffle(cand)
    chosen = []
    for k in cand:
        if all(abs(wave[k] - wave[j]) >= sep for j in chosen):
            chosen.append(int(k))
            if len(chosen) >= nmax:
                break
    return sorted(chosen)


def profile(x, x0):
    return np.exp(-4 * np.log(2) * (x - x0) ** 2 / FWHM ** 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tdir"); ap.add_argument("odir"); ap.add_argument("channel"); ap.add_argument("npass", type=int)
    ap.add_argument("--planet", default=None); ap.add_argument("--ref", default=None)
    ap.add_argument("--amps", default=None, help="S2 amplitudes (Deviation D6 extension)")
    A = ap.parse_args()
    ch_name = A.channel
    global S2AMP
    if A.amps:
        S2AMP = [float(x) for x in A.amps.split(",")]
    T = Target(A.tdir)
    od = pathlib.Path(A.odir)
    z = np.load(od / "main.npz")
    seed = {"S1a": 1, "S1b": 2, "S1c": 3, "S2": 4}[ch_name] * 1000 + A.npass
    rng = np.random.default_rng(seed)
    S1a = z["S1a"]
    ok = (S1a != 0) & np.isfinite(S1a)
    valid = ok & (np.convolve(~ok, np.ones(4 * TOL + 1), "same") == 0)
    lines = choose_lines(valid, T.wave, rng)
    thr = THR[ch_name]
    if A.planet:
        P_, TP, e_, w_ = (float(x) for x in A.planet.split(","))
        Tc = tc_from_tp(P_, TP, e_, w_)
        ph, b = phase_bins(T.bjd, P_, Tc)
    if ch_name == "S2":
        zr = np.load(pathlib.Path(A.ref) / "main.npz")
        Hr, _ = align_ref(np.where(zr["W"] > 0, zr["H"], np.nan).astype(float), float(z["vsys"]), float(zr["vsys"]))
    out = open(od / f"inj_{ch_name}.jsonl", "a")
    for lo, hi in T.chunks():
        L = [k for k in lines if lo + 50 <= k < hi - 50]
        if not L:
            continue
        ch = T.load(lo, hi)
        a = ch["a"]
        P0 = prep(ch)
        x = np.arange(ch["b"] - a)
        spec = []
        for n, k in enumerate(L):
            j = k - a
            u = rng.uniform(-0.5, 0.5)
            win = slice(j - HALF, j + HALF + 1)
            rec = dict(k=k, wave=float(T.wave[k]), u=u, pass_=A.npass)
            if ch_name == "S2":
                rec["A"] = S2AMP[n % len(S2AMP)]
                rec["rows"] = None
            else:
                lev = LEVELS[n % len(LEVELS)]
                rec["S_exp"] = thr + lev
                if ch_name == "S1a":
                    rows = rng.choice(T.n, size=max(1, int(round(0.3 * T.n))), replace=False)
                    W = P0["w"][:, win].sum(0)
                    pW = P0["w"][rows][:, win].sum(0)
                    sc = float(z["S1a_sc"][k])
                    rec["A"] = rec["S_exp"] * sc * np.sqrt((G2 * W).sum()) / (G2 * pW).sum()
                    rec["rows"] = rows.tolist()
                elif ch_name == "S1c":
                    i = int(rng.integers(T.n))
                    W = P0["w"][i, win]
                    sc = float(z["S1c_sc"][i, k // RB])
                    rec["A"] = rec["S_exp"] * sc / np.sqrt((G2 * W).sum())
                    rec["rows"] = [i]
                elif ch_name == "S1b":
                    kp = float(rng.choice([15, 25, 35, 45]))
                    dphi = float(rng.uniform(0, 1))
                    ik = int(np.argmin(abs(KP - kp)))
                    jf = int(np.rint(dphi / 0.02)) % len(DPHI)
                    _, dB, phB = bin_rows(P0["w"] * 0, P0["w"], b, ph)
                    s = vshift(KP[ik] * np.sin(2 * np.pi * (phB + DPHI[jf])))
                    _, pd = shift_stack(np.zeros_like(dB), dB, s)
                    sc = float(z["S1b_sc"][ik, jf, k // RB])
                    rec["A"] = rec["S_exp"] * sc / np.sqrt((G2 * pd[win]).sum())
                    rec.update(Kp=kp, dphi=dphi, rows=None)
            spec.append(rec)
        # inject (multiplicative, into f before prep)
        f = ch["f"].copy()
        for rec in spec:
            j = rec["k"] - a
            if ch_name == "S1b":
                v = rec["Kp"] * np.sin(2 * np.pi * (ph + rec["dphi"]))
                cen = j + rec["u"] + np.log1p(v / C) / DLN
                for i in range(T.n):
                    sl = slice(int(cen[i]) - HALF - 2, int(cen[i]) + HALF + 3)
                    f[i, sl] *= 1 + rec["A"] * profile(x[sl], cen[i])
            else:
                rows = range(T.n) if rec["rows"] is None else rec["rows"]
                sl = slice(j - HALF - 2, j + HALF + 3)
                pr = 1 + rec["A"] * profile(x[sl], j + rec["u"])
                for i in rows:
                    f[i, sl] *= pr
        ch2 = dict(ch); ch2["f"] = f
        P1 = prep(ch2)
        num, den = P1["w"] * P1["d"], P1["w"]
        cs = slice(lo - a, hi - a)
        if ch_name == "S1a":
            S = mf(num.sum(0), den.sum(0))
            Sp = S[cs] / robust_scale(S, a, lo, hi, den.sum(0) > 0)
            for rec in spec:
                q = rec["k"] - lo
                rec["S_rec"] = float(np.nanmax(Sp[q - TOL:q + TOL + 1]))
        elif ch_name == "S1c":
            for rec in spec:
                i = rec["rows"][0]
                S = mf(num[i], den[i])
                Sp = S[cs] / robust_scale(S, a, lo, hi, den[i] > 0)
                q = rec["k"] - lo
                rec["S_rec"] = float(np.nanmax(Sp[q - TOL:q + TOL + 1]))
        elif ch_name == "S1b":
            nB, dB, phB = bin_rows(num, den, b, ph)
            for rec in spec:
                ik0 = int(np.argmin(abs(KP - rec["Kp"])))
                best = -np.inf
                for ik in range(max(0, ik0 - 3), min(len(KP), ik0 + 4)):
                    for jf, dp in enumerate(DPHI):
                        dd = (dp - rec["dphi"] + 0.5) % 1 - 0.5
                        if abs(dd) > 0.04 + 1e-9:
                            continue
                        s = vshift(KP[ik] * np.sin(2 * np.pi * (phB + dp)))
                        j = rec["k"] - a
                        wide = slice(j - 130, j + 131)
                        pn, pd = shift_stack(nB[:, wide], dB[:, wide], s)
                        S = mf(pn, pd)
                        sc = float(z["S1b_sc"][ik, jf, rec["k"] // RB])
                        best = max(best, float(np.nanmax(S[130 - TOL:130 + TOL + 1] / sc)))
                rec["S_rec"] = best
        elif ch_name == "S2":
            with np.errstate(all="ignore"):
                H = np.nansum(np.nan_to_num(P1["h"]) * den, 0) / den.sum(0)
            H = np.where(den.sum(0) > 0, H, np.nan)
            Sp, _ = s2_stat(H, Hr[a:ch["b"]], a, lo, hi)
            for rec in spec:
                q = rec["k"] - lo
                rec["S_rec"] = float(np.nanmax(Sp[q - TOL:q + TOL + 1]))
        for rec in spec:
            rec["rec"] = bool(rec["S_rec"] >= thr)
            rec.pop("rows", None)
            out.write(json.dumps(rec) + "\n")
        out.flush()
        print(f"chunk {lo}: {len(spec)} lines, recovered {sum(r['rec'] for r in spec)}", flush=True)


if __name__ == "__main__":
    main()
