"""Known-answer controls G2.1 (airglow, Deviation D2) and G2.2 (flare lines) for one target.

usage: controls.py OUTDIR RAWOUTDIR   (OUTDIR: normal search output; RAWOUTDIR: search.py --raw output)
"""
import sys, json, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import FWHM, DV, C, vshift
from scipy.signal import find_peaks

FW = int(round(FWHM))


def main():
    od, rd = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    z, zr = np.load(od / "main.npz"), np.load(rd / "main.npz")
    w = z["wave"]; sE = vshift(z["berv"])
    K = np.abs(z["Kst"])
    valid = (zr["E"] != 0) & np.isfinite(zr["E"])
    p, _ = find_peaks(np.where(valid, K, 0), distance=2 * FW)
    top = p[np.argsort(-K[p])][:100]
    res = []
    for kt in top:
        e = float(np.nanmax(zr["E"][kt - FW:kt + FW + 1]))
        s = float(np.nanmax(zr["S1a"][kt + sE.min() - FW:kt + sE.max() + FW + 1]))
        res.append(dict(k=int(kt), lam_topo=float(w[kt]), sky_amp=float(K[kt]), E_raw=e, S1a_raw=s,
                        det=e >= 5, earth=e > s))
    det = np.mean([r["det"] for r in res]); earth = np.mean([r["earth"] for r in res if r["det"]] or [0])
    g21 = dict(n=len(res), frac_detected=float(det), frac_detected_classed_earth=float(earth),
               pass_=bool(det >= 0.9 and earth >= 0.9), median_sky_amp=float(np.median([r["sky_amp"] for r in res])),
               min_sky_amp=float(min(r["sky_amp"] for r in res)))
    # same OH lines in the normal (sky-subtracted) run: how many survive in E / S1a
    g21["after_drs_sub_frac_E_ge5"] = float(np.mean([np.nanmax(z["E"][r["k"] - FW:r["k"] + FW + 1]) >= 5 for r in res]))
    # G2.2 flare lines in single epochs
    pk = json.load(open(od / "peaks.json"))
    vs = float(z["vsys"])
    V = json.load(open(od / "vet.json")) if (od / "vet.json").exists() else None
    g22 = {}
    for nm, lr in (("HeI_10833", 10833.306), ("Pa_beta", 12821.59)):
        lb = lr * (1 + vs / C)
        kb = int(np.argmin(abs(w - lb)))
        tol = int(30 / DV)
        hits = [q for q in pk["S1c"] if abs(q["k"] - kb) <= tol]
        cls = []
        if V:
            cls = [c.get("fail") for c in V["cands"] if c["ch"] == "S1c" and abs(c["k"] - kb) <= tol]
        g22[nm] = dict(lam_bary=float(lb), n_epochs=len({q["i"] for q in hits}), max_S=max([q["S"] for q in hits], default=None),
                       vet_classes=dict(zip(*np.unique(cls, return_counts=True))) if cls else {},
                       S1a_at_line=float(np.nanmax(z["S1a"][kb - tol:kb + tol + 1])))
    out = dict(G2_1_airglow=g21, G2_2_flares=g22, oh_lines=res)
    json.dump(out, open(od / "controls.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(json.dumps(dict(G2_1=g21, G2_2=g22), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))


if __name__ == "__main__":
    main()
