"""Diagnostics for S1c candidates that reached `vetted` (passed pre-registered rules 2-8). Not a rule; labels only.

usage: vetted_look.py TARGETDIR OUTDIR FIGDIR NAME  -> OUTDIR/vetted_look.json, FIGDIR/NAME_vetted_<lam>.png

For each vetted S1c candidate (vet2.json):
  depth      template depth at the peak: 1 - T(k) / local upper envelope of T (is the 'line' sitting in a stellar absorption line?)
  slope      |dT/dk| at the peak relative to T (a line wing: residuals there respond to RV/LSF changes)
  redetect   epochs on other nights with S' >= 3 at the same stellar-frame pixel, their BERV range (fixed in stellar frame
             if it recurs across BERV), and their dates
  rho_HeI    Spearman correlation, across all epochs, of S' at the candidate with the He I 10833 core residual
             (a flare / chromospheric activity indicator)
  rho_rv     Spearman correlation of S' at the candidate with the DRS CCF RV
  atm_redetect  median ATM_TRANSM at the pixel over the re-detecting epochs (vs atm_others): a telluric line that
                sits on the stellar pixel only in those epochs (D10)
"""
import sys, json, pathlib
import numpy as np
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import *  # noqa

FW = int(round(FWHM))
HEI = 10833.3  # vacuum, triplet blend


def sprime_at(T, k):
    lo = (k // RB) * RB; hi = min(T.k, lo + RB)
    ch = T.load(lo, hi); a = ch["a"]
    P = prep(ch); num, den = P["w"] * P["d"], P["w"]
    S = mf(num, den); Sp = S[:, lo - a:hi - a] / robust_scale(S, a, lo, hi, den > 0)
    return Sp[:, k - lo - FW:k - lo + FW + 1].max(1), P, ch, a


def main():
    T = Target(sys.argv[1]); od = pathlib.Path(sys.argv[2]); fd = pathlib.Path(sys.argv[3]); name = sys.argv[4]
    V = [v for v in json.load(open(od / "vet2.json")) if v["ch"] == "S1c" and v["stage"] == "vetted"]
    kh = int(np.argmin(abs(T.wave - HEI * (1 + T.vsys / C))))
    qh, *_ = sprime_at(T, kh)
    rv = np.array([m.get("ccf_rv") if m.get("ccf_rv") is not None else np.nan for m in T.meta], float)
    out = []
    for v in V:
        k, i = v["k"], v["i"]
        q, P, ch, a = sprime_at(T, k)
        j = k - a
        Tt = P["T"]
        env = np.nanpercentile(Tt[max(0, j - 300):j + 300], 95)
        depth = float(1 - Tt[j] / env)
        slope = float(abs(Tt[j + 1] - Tt[j - 1]) / 2 / Tt[j])
        other = np.abs(T.bjd - T.bjd[i]) > 0.5
        rd = np.flatnonzero(other & (q >= 3))
        ok = np.isfinite(q) & np.isfinite(qh)
        rh = spearmanr(q[ok], qh[ok]); okr = ok & np.isfinite(rv)
        rr = spearmanr(q[okr], rv[okr])
        r = dict(lam_frame=v["lam_frame"], lam_bary=float(T.wave[k]), epoch=int(i), dp_id=T.meta[i]["dp_id"], S=v["S"], S_alt=v["S_alt"],
                 depth=depth, slope=slope, n_redetect=int(len(rd)),
                 redetect_berv=[float(np.min(T.berv[rd])), float(np.max(T.berv[rd]))] if len(rd) else None,
                 redetect_nights=int(len(np.unique(np.floor(T.bjd[rd] - 0.5)))) if len(rd) else 0,
                 rho_HeI=float(rh.statistic), p_HeI=float(rh.pvalue), rho_rv=float(rr.statistic), p_rv=float(rr.pvalue),
                 S_epoch_on_HeI=float(qh[i]),
                 atm_redetect=float(np.nanmedian(np.asarray(ch["atm"][rd, j], float))) if len(rd) else None,
                 atm_others=float(np.nanmedian(np.asarray(ch["atm"][np.setdiff1d(np.arange(T.n), rd), j], float))))
        out.append(r)
        print(json.dumps(r))
        # figure: epoch vs template; mean residual of re-detecting epochs vs the rest
        x = T.wave[a + j - 60:a + j + 61]
        fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
        ax[0].plot(x, Tt[j - 60:j + 61], c="grey", lw=1, label="template T (continuum-normalised)")
        ax[0].plot(x, (P["d"][i] + 1)[j - 60:j + 61] * Tt[j - 60:j + 61], c="C3", lw=0.8, label=f"epoch {i}")
        ax[0].legend(fontsize=7); ax[0].set_title(f"{name} S1c {v['lam_frame']:.3f} A (vetted by rules 2-8)", fontsize=9)
        ax[1].plot(x, P["d"][i, j - 60:j + 61], c="C3", lw=0.8, label=f"d, epoch {i}")
        if len(rd):
            ax[1].plot(x, np.nanmean(P["d"][rd, j - 60:j + 61], 0), c="C0", lw=0.8, label=f"mean d, {len(rd)} re-detecting epochs")
        rest = np.flatnonzero(other & (q < 3))
        ax[1].plot(x, np.nanmean(P["d"][rest, j - 60:j + 61], 0), c="k", lw=0.6, label="mean d, other epochs")
        ax[1].axvline(T.wave[k], ls=":", c="grey"); ax[1].legend(fontsize=7); ax[1].set_xlabel("barycentric vacuum wavelength (A)")
        fig.tight_layout(); fig.savefig(fd / f"{name}_vetted_{v['lam_frame']:.0f}.png", dpi=110); plt.close(fig)
    json.dump(out, open(od / "vetted_look.json", "w"), indent=1)


if __name__ == "__main__":
    main()
