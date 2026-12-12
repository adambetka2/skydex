"""Candidate vetting (PREREG-techno §4 rules 1-6, plus D2/D3). Rules 7-8 are in vet2.py (survivors only).

usage: vet.py TARGETDIR OUTDIR HOTOUT [--planet P,TP,e,w]
Writes OUTDIR/vet.json: every positive peak in S1b, S1c, S2 with the first rule it fails (or 'pass16'),
plus null counts. HOTOUT is the HR1903 search output (main.npz, peaks.json) for the artefact catalogue.
"""
import os, sys, json, pathlib, argparse, functools
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import poisson
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import *  # noqa
from search import KP, DPHI, THR, phase_bins, bin_rows

LASER_W = (0.7 * FWHM_KMS, 1.6 * FWHM_KMS)
FW = int(round(FWHM))


def local_peaks(S, thr):
    from scipy.signal import find_peaks
    p, _ = find_peaks(np.nan_to_num(S), height=thr, distance=max(1, 2 * FW))
    return p


def hot_catalogue(hot_out, hot_tdir_meta=None):
    z = np.load(pathlib.Path(hot_out) / "main.npz")
    pk = json.load(open(pathlib.Path(hot_out) / "peaks.json"))
    bary = local_peaks(z["S1a"], 5.0)
    topo = list(local_peaks(z["E"], 5.0))
    sE = vshift(z["berv"])
    t = np.array(sorted(p["k"] - sE[p["i"]] for p in pk["S1c"]))
    ep = {}
    for p in pk["S1c"]:
        kt = p["k"] - sE[p["i"]]
        ep.setdefault(kt // FW, set()).add(p["i"])
    # cluster topo single-epoch detections within +-1 FWHM, count distinct epochs
    keys = sorted(ep)
    for kk in keys:
        es = set().union(*(ep.get(kk + d, set()) for d in (-1, 0, 1)))
        if len(es) >= 3:
            topo.append(kk * FW + FW // 2)
    return np.array(sorted(bary)), np.array(sorted(set(topo)))


def near(arr, lo, hi):
    if len(arr) == 0:
        return False
    i = np.searchsorted(arr, lo)
    return i < len(arr) and arr[i] <= hi


def gfit(y, wt):
    x = np.arange(len(y)) - len(y) // 2
    f = lambda x, a, mu, fw, c: a * np.exp(-4 * np.log(2) * (x - mu) ** 2 / fw ** 2) + c
    try:
        sig = np.where(wt > 0, 1 / np.sqrt(np.maximum(wt, 1e-30)), 1e6)
        p, _ = curve_fit(f, x, y, p0=[max(y.max(), 1e-6), 0, FWHM, 0], sigma=sig, maxfev=4000,
                         bounds=([0, -FW, 0.3, -1], [10, FW, 40, 1]))
        return float(p[0]), float(p[1]), float(p[2] * DV)
    except Exception:
        return float("nan"), float("nan"), float("nan")


H_LINES = []
for n1 in (3, 4):
    for n2 in range(n1 + 1, 40):
        lam = 1e10 / (10967758.34 * (1 / n1 ** 2 - 1 / n2 ** 2))
        if 9600 < lam < 19400:
            H_LINES.append(lam)
HE_LINES = [10832.057, 10833.217, 10833.306]
ELEMS = ["Fe I", "Mg I", "K I", "Na I", "Ca I", "Si I", "Al I"]


NIST_CACHE = pathlib.Path(os.environ.get("TECHNO_NIST", pathlib.Path(os.environ.get("TECHNO_DATA", "data")) / "nist_lines.json")).expanduser()


@functools.lru_cache(maxsize=1)
def _nist():
    L = [o for o in json.load(open(NIST_CACHE)) if o["loggf"] > -1]
    return np.array([o["lam"] for o in L]), [f"{o['el']} {o['lam']:.3f} loggf={o['loggf']:.2f}" for o in L]


def nist_lines(lam_r):
    """Strong neutral-metal lines (log gf > -1, NIST ASD cache) within +-30 km/s of lam_r (vacuum A)."""
    lam, lab = _nist()
    m = np.flatnonzero(np.abs(lam - lam_r) < lam_r * 30 / C)
    return tuple(lab[i] for i in m)


def natural(lam_rest):
    d = lam_rest * 30 / C
    for l in H_LINES:
        if abs(l - lam_rest) < d:
            return f"H I {l:.2f}"
    for l in HE_LINES:
        if abs(l - lam_rest) < d:
            return f"He I {l:.2f}"
    h = nist_lines(round(lam_rest, 2))
    return h[0] if h else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tdir"); ap.add_argument("odir"); ap.add_argument("hot")
    ap.add_argument("--planet", default=None)
    ap.add_argument("--skip", default="", help="channels that failed G1 (not examined), e.g. S1b")
    A = ap.parse_args()
    T = Target(A.tdir)
    od = pathlib.Path(A.odir)
    z = np.load(od / "main.npz")
    pk = json.load(open(od / "peaks.json"))
    s2p = json.load(open(od / "s2_peaks.json")) if (od / "s2_peaks.json").exists() else {"S2": [], "S2_neg": []}
    s2 = np.load(od / "s2.npz") if (od / "s2.npz").exists() else None
    hb, ht = hot_catalogue(A.hot)
    sE = vshift(T.berv)
    E, Ka = z["E"], z["Kst"]
    vs = T.vsys
    if A.planet:
        P_, TP, e_, w_ = (float(x) for x in A.planet.split(","))
        Tc = tc_from_tp(P_, TP, e_, w_)
        ph, b = phase_bins(T.bjd, P_, Tc)
    report = dict(null={}, cands=[], hot=dict(n_bary=len(hb), n_topo=len(ht)), berv_span_kms=float(np.ptp(T.berv)),
                  berv_span_ok=bool(np.ptp(T.berv) >= 3 * FWHM_KMS))
    for ch in ("S1a", "S1b", "S1c"):
        npos, nneg = len(pk.get(ch, [])), len(pk.get(ch + "_neg", []))
        report["null"][ch] = dict(n_pos=npos, n_neg=nneg, q999=int(poisson.ppf(0.999, max(nneg, 1e-9))),
                                  excess=bool(npos > poisson.ppf(0.999, max(nneg, 1e-9))))
    report["null"]["S2"] = dict(n_pos=len(s2p["S2"]), n_neg=len(s2p["S2_neg"]),
                                q999=int(poisson.ppf(0.999, max(len(s2p["S2_neg"]), 1e-9))))
    report["null"]["S2"]["excess"] = bool(report["null"]["S2"]["n_pos"] > report["null"]["S2"]["q999"])
    # candidate list (S1a excluded from examination: Deviation D3)
    cands = [dict(ch="S1c", **p) for p in pk.get("S1c", [])] + [dict(ch="S1b", **p) for p in pk.get("S1b", [])] + \
            [dict(ch="S2", **p) for p in s2p["S2"]]
    # S1b: cluster across cells (same planet-frame pixel within +-2 FWHM): keep strongest
    s1b = sorted([c for c in cands if c["ch"] == "S1b"], key=lambda c: -c["S"])
    keep = []
    for c in s1b:
        if all(abs(c["k"] - q["k"]) > 2 * FW for q in keep):
            keep.append(c)
    cands = [c for c in cands if c["ch"] != "S1b"] + keep
    skip = set(x for x in A.skip.split(",") if x)
    report["not_examined"] = sorted(skip)
    cands = [c for c in cands if c["ch"] not in skip]
    # rules 2-4 (array-only)
    for c in cands:
        k = c["k"]
        if c["ch"] == "S1c":
            kt = np.array([k - sE[c["i"]]])
            kb = np.array([k])
        elif c["ch"] == "S2":
            kt = k - sE
            kb = np.array([k])
        else:
            ik = int(np.argmin(abs(KP - c["Kp"])))
            sp = vshift(c["Kp"] * np.sin(2 * np.pi * (ph + c["dphi"])))
            kt = k + sp - sE
            kb = np.array([k])
        t0, t1 = int(kt.min() - FW), int(kt.max() + FW)
        c["topo"] = [t0, t1]
        c["lam_bary"] = float(T.wave[k]) if c["ch"] != "S1b" else None  # grid is not exactly log-uniform; use WAVE
        c["lam_frame"] = float(T.wave[k])
        c["lam_rest"] = float(T.wave[k] / (1 + vs / C))
        Emax = float(np.nanmax(E[max(0, t0):t1 + 1])) if t1 > t0 else 0.0
        c["E_max"] = Emax
        c["sky_amp"] = float(np.nanmax(np.abs(Ka[max(0, t0):t1 + 1])))
        c["flags"] = {}
        c["flags"]["2_earth"] = bool(Emax >= 4 and Emax >= 0.5 * c["S"])
        c["flags"]["4_instrument"] = bool(near(ht, t0, t1) or near(hb, kb.min() - FW, kb.max() + FW))
    # rules 3 & 5 need amplitude/width: computed per chunk for candidates not already failed by 2 or 4
    todo = [c for c in cands if not (c["flags"]["2_earth"] or c["flags"]["4_instrument"])]
    for lo, hi in T.chunks():
        cc = [c for c in todo if lo <= c["k"] < hi]
        if not cc:
            continue
        if any(c["ch"] in ("S1c", "S1b") for c in cc):
            ch = T.load(lo, hi)
            a = ch["a"]
            P = prep(ch)
            num, den = P["w"] * P["d"], P["w"]
            if A.planet and any(c["ch"] == "S1b" for c in cc):
                nB, dB, phB = bin_rows(num, den, b, ph)
        for c in cc:
            k = c["k"]
            if c["ch"] == "S1c":
                j = k - a
                y, wt = P["d"][c["i"], j - 15:j + 16], P["w"][c["i"], j - 15:j + 16]
            elif c["ch"] == "S1b":
                j = k - a
                s = vshift(c["Kp"] * np.sin(2 * np.pi * (phB + c["dphi"])))
                pn, pd = shift_stack(nB[:, j - 80:j + 81], dB[:, j - 80:j + 81], s)
                with np.errstate(all="ignore"):
                    y, wt = (pn / pd)[80 - 15:80 + 16], pd[80 - 15:80 + 16]
                y = np.nan_to_num(y)
            else:
                y = s2["R"][k - 15:k + 16].astype(float)
                wt = np.ones_like(y)
            amp, mu, fw = gfit(y, wt)
            c.update(amp=amp, fwhm_kms=fw)
            c["flags"]["3_sky"] = bool(c["sky_amp"] >= max(0.25 * (amp if np.isfinite(amp) else 0), 0.002))
            c["flags"]["5_width"] = bool(not (LASER_W[0] <= fw <= LASER_W[1]))
            c["width_class"] = "laser-like" if not c["flags"]["5_width"] else ("broad" if fw > LASER_W[1] else "sub_lsf_or_fit_fail")
    for c in cands:
        order = ["2_earth", "3_sky", "4_instrument", "5_width"]
        bad = [r for r in order if c["flags"].get(r)]
        if bad:
            c["fail"] = bad[0]
            continue
        nat = natural(c["lam_rest"])
        c["natural"] = nat
        c["fail"] = "6_natural" if nat else "pass16"
    report["cands"] = cands
    from collections import Counter
    for chn in ("S1b", "S1c", "S2"):
        report[f"tally_{chn}"] = dict(Counter(c["fail"] for c in cands if c["ch"] == chn))
    json.dump(report, open(od / "vet.json", "w"), indent=0, default=float)
    print(json.dumps({k: v for k, v in report.items() if k != "cands"}, indent=1, default=float))


if __name__ == "__main__":
    main()
