"""Injection-recovery curves, sensitivity limits (PREREG-techno §5-§6) and figures for one target.

usage: report.py OUTDIR NAME J H PARALLAX_MAS FIGDIR
Writes OUTDIR/summary.json and FIGDIR/<name>_*.png.
"""
import sys, json, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = 299792.458
FWHM_KMS = 4.3
ZP = dict(J=3.129e-9, H=1.133e-9)      # W m^-2 um^-1 (2MASS)
THR = dict(S1a=5.5, S1b=6.0, S1c=7.0, S2=6.0)
BANDS = dict(Y=(9600, 11500), J=(11500, 14000), H=(14000, 19400))


def load(od, ch):
    p = od / f"inj_{ch}.jsonl"
    return [json.loads(l) for l in open(p)] if p.exists() else []


def curve(recs, key):
    x = np.array([r[key] for r in recs]); y = np.array([r["rec"] for r in recs])
    lv = np.array(sorted(set(x)))
    f = np.array([y[x == v].mean() for v in lv]); n = np.array([(x == v).sum() for v in lv])
    return lv, f, n


def crossing(lv, f, target):
    """Smallest level where recovery fraction first reaches target (linear interpolation)."""
    for i in range(1, len(lv)):
        if f[i - 1] < target <= f[i]:
            return float(lv[i - 1] + (target - f[i - 1]) * (lv[i] - lv[i - 1]) / (f[i] - f[i - 1]))
    return float(lv[0]) if f[0] >= target else float("nan")


def fstar(lam_A, J, H):
    """Stellar flux density (W m^-2 um^-1) at lam from 2MASS J (lam<14000 A) or H."""
    return np.where(lam_A < 14000, ZP["J"] * 10 ** (-0.4 * J), ZP["H"] * 10 ** (-0.4 * H))


def to_power(A, lam_A, J, H, d_pc, D=10.0):
    lam_um = lam_A / 1e4
    fw_um = lam_um * FWHM_KMS / C
    F = 1.064 * A * fw_um * fstar(lam_A, J, H)               # W m^-2
    d = d_pc * 3.0857e16
    P_touch = F * np.pi * (1.22 * lam_um * 1e-6 * d / D) ** 2  # Tellis & Marcy 2017 / Marcy 2021 convention
    eirp = 4 * np.pi * d ** 2 * F
    return F, P_touch, eirp


def main():
    od = pathlib.Path(sys.argv[1]); name = sys.argv[2]
    J, H, plx = float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    fig_d = pathlib.Path(sys.argv[6]); fig_d.mkdir(parents=True, exist_ok=True)
    d_pc = 1000 / plx
    out = dict(target=name, d_pc=d_pc, J=J, H=H, gate={}, limits={})
    fig, ax = plt.subplots(1, 4, figsize=(16, 3.6))
    for n, ch in enumerate(("S1a", "S1b", "S1c", "S2")):
        R = load(od, ch)
        if not R:
            continue
        key = "A" if ch == "S2" else "S_exp"
        lv, f, cnt = curve(R, key)
        ax[n].plot(lv, f, "o-", color="C0")
        for v, ff, c in zip(lv, f, cnt):
            ax[n].annotate(str(c), (v, ff), fontsize=7, xytext=(2, -9), textcoords="offset points")
        ax[n].set_title(f"{name} {ch} (n={len(R)})")
        ax[n].set_ylim(-0.03, 1.05)
        ax[n].axhline(0.9, ls=":", c="grey")
        if ch == "S2":
            ax[n].set_xscale("log"); ax[n].set_xlabel("injected amplitude (fraction of local flux)")
        else:
            ax[n].axvline(THR[ch] + 2, ls="--", c="r", lw=0.8)
            ax[n].set_xlabel("expected S' of injected line")
        ax[0].set_ylabel("recovered fraction")
        g = dict(levels=lv.tolist(), frac=f.round(3).tolist(), n=cnt.tolist())
        if ch != "S2":
            at = f[np.argmin(abs(lv - (THR[ch] + 2)))]
            g["rec_at_T+2"] = float(at); g["pass"] = bool(at >= 0.9)
            s50, s90 = crossing(lv, f, 0.5), crossing(lv, f, 0.9)
            g["S50"], g["S90"] = s50, s90
            # per-line amplitude that would give S50/S90 there
            lam = np.array([r["wave"] for r in R]); A = np.array([r["A"] for r in R]); se = np.array([r["S_exp"] for r in R])
            A50, A90 = A * s50 / se, A * s90 / se
        else:
            a50, a90 = crossing(lv, f, 0.5), crossing(lv, f, 0.9)
            g["A50"], g["A90"] = a50, a90
            lam = np.array([r["wave"] for r in R]); A50 = np.full(len(R), a50); A90 = np.full(len(R), a90)
        out["gate"][ch] = g
        lim = {}
        for bn, (l0, l1) in BANDS.items():
            m = (lam >= l0) & (lam < l1) & np.isfinite(A50)
            if m.sum() == 0:
                continue
            lc = np.median(lam[m]); a50 = np.median(A50[m]); a90 = np.median(A90[m])
            F50, P50, E50 = to_power(a50, lc, J, H, d_pc)
            F90, P90, E90 = to_power(a90, lc, J, H, d_pc)
            lim[bn] = dict(lam=float(lc), n=int(m.sum()), A50=float(a50), A90=float(a90), F50_Wm2=float(F50),
                           F90_Wm2=float(F90), P50_touch10m_W=float(P50), P90_touch10m_W=float(P90),
                           EIRP50_W=float(E50), EIRP90_W=float(E90))
        out["limits"][ch] = lim
    fig.tight_layout(); fig.savefig(fig_d / f"{name}_injection.png", dpi=110); plt.close(fig)
    # S' spectra
    z = np.load(od / "main.npz")
    w = z["wave"]
    fig, ax = plt.subplots(4, 1, figsize=(15, 10), sharex=True)
    for n, (key, lab) in enumerate((("S1b_max", "S1b planet frame (max over Kp, dphi)"), ("S1a", "S1a stellar-frame residual stack (diagnostic, D3)"),
                                    ("E", "E Earth-frame stack (veto)"), ("S2", "S2 persistent vs reference"))):
        if key == "S2":
            if not (od / "s2.npz").exists():
                continue
            S = np.load(od / "s2.npz")["S2"]
        elif key in z.files:
            S = z[key]
        else:
            ax[n].set_title(lab + " (not run for this target)", fontsize=9, loc="left"); continue
        ax[n].plot(w, np.clip(S, -20, 20), lw=0.3, c="k")
        ax[n].set_ylabel("S'"); ax[n].set_title(lab, fontsize=9, loc="left")
    ax[-1].set_xlabel("barycentric vacuum wavelength (A)")
    fig.tight_layout(); fig.savefig(fig_d / f"{name}_Sprime.png", dpi=100); plt.close(fig)
    if (od / "vet.json").exists():
        V = json.load(open(od / "vet.json"))
        out["null"] = V["null"]; out["berv_span_kms"] = V["berv_span_kms"]
        out["tally"] = {k: v for k, v in V.items() if k.startswith("tally")}
        out["hot"] = V["hot"]
    if (od / "vet2.json").exists():
        out["survivors"] = json.load(open(od / "vet2.json"))
    if (od / "final.json").exists():
        out["final"] = json.load(open(od / "final.json"))
    if (od / "controls.json").exists():
        out["controls"] = json.load(open(od / "controls.json"))
    json.dump(out, open(od / "summary.json", "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k not in ("survivors", "final", "controls")}, indent=1, default=float)[:6000])


if __name__ == "__main__":
    main()
