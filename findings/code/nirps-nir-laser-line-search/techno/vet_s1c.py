"""Diagnostics for S1c candidates that pass rules 1-6 (Deviation D7). Reported alongside rule 7; no rule is relaxed.

For each survivor (epoch i, stellar-frame pixel k):
  n_pos3 / n_neg3: other-night epochs with single-epoch S' >= +3 / <= -3 within +-1 FWHM of k (rule 7 and its
                   sign-flipped null; a real recurring line gives n_pos3 well above n_neg3);
  sig_redetect:    n_pos3 > Poisson 99.9% quantile of max(n_neg3, 1);
  n_topo:          other epochs with an S1c peak (>= 7, any fate) within +-1 FWHM of the same topocentric pixel and
                   |dBERV| > 2 LSF FWHM (so not the same stellar-frame pixel): recurrence fixed to Earth/instrument;
  atm:             ATM_TRANSM at the pixel in that epoch (telluric-correction-prone if < 0.9).
usage: vet_s1c.py TARGETDIR OUTDIR
"""
import sys, json, pathlib
import numpy as np
from scipy.stats import poisson
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import *  # noqa

FW = int(round(FWHM))


def main():
    T = Target(sys.argv[1]); od = pathlib.Path(sys.argv[2])
    V = json.load(open(od / "vet.json"))
    pk = json.load(open(od / "peaks.json"))
    sE = vshift(T.berv)
    surv = [c for c in V["cands"] if c["ch"] == "S1c" and c["fail"] == "pass16"]
    topo = {}
    for p in pk["S1c"]:
        topo.setdefault(p["k"] - sE[p["i"]], []).append(p["i"])
    tkeys = np.array(sorted(topo))
    for lo, hi in T.chunks():
        cc = [c for c in surv if lo <= c["k"] < hi]
        if not cc:
            continue
        ch = T.load(lo, hi); a = ch["a"]
        P = prep(ch)
        num, den = P["w"] * P["d"], P["w"]
        S = mf(num, den)
        Sp = S[:, lo - a:hi - a] / robust_scale(S, a, lo, hi, den > 0)
        for c in cc:
            i, k = c["i"], c["k"]
            other = np.abs(T.bjd - T.bjd[i]) > 0.5
            q = Sp[:, k - lo - FW:k - lo + FW + 1]
            c["n_pos3"] = int(((q.max(1) >= 3) & other).sum())
            c["n_neg3"] = int(((q.min(1) <= -3) & other).sum())
            c["sig_redetect"] = bool(c["n_pos3"] > poisson.ppf(0.999, max(c["n_neg3"], 1)))
            kt = k - sE[i]
            j0, j1 = np.searchsorted(tkeys, kt - FW), np.searchsorted(tkeys, kt + FW + 1)
            eps = set()
            for t in tkeys[j0:j1]:
                eps |= {e for e in topo[t] if e != i and abs(T.berv[e] - T.berv[i]) > 2 * FWHM_KMS}
            c["n_topo"] = len(eps)
            c["atm"] = float(ch["atm"][i, k - a])
        print(f"chunk {lo}: {len(cc)} done", flush=True)
    for c in surv:
        c["diag_class"] = ("topocentric-recurrent" if c["n_topo"] >= 2 else
                           "telluric-prone" if c["atm"] < 0.9 else
                           "isolated")
    json.dump(surv, open(od / "vet_s1c.json", "w"), indent=0, default=float)
    from collections import Counter
    print("classes", Counter(c["diag_class"] for c in surv))
    print("sig_redetect", Counter(c["sig_redetect"] for c in surv))
    print("isolated & sig_redetect", sum(c["diag_class"] == "isolated" and c["sig_redetect"] for c in surv))


if __name__ == "__main__":
    main()
