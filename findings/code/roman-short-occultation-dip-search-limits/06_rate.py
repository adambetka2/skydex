"""Efficiency tables and rate limits (RULES.md derivation).
Effective exposure uses per-set star magnitude distributions from the
reference catalogues scaled by the set usable fraction, times the set span,
times injection efficiency in (mag, W, depth) cells. Cells without
injections contribute zero efficiency (conservative, stated)."""
import os, sys, json, glob
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import pandas as pd
from scipy.stats import chi2

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
RES = os.path.join(ROOT, "work", "muse_occulters", "results")
SEARCH = os.path.join(ROOT, "work", "muse_occulters", "search")
MAG_EDGES = np.array([15.5, 18.0, 19.5, 20.5, 21.5, 23.0, 25.5])
SRC_DIRS = {"lmc": "work/lmc/lc", "m13": "work/m13/lc", "p1092": "work/exoplanet/lc1092"}


def garwood95(n):
    if n == 0:
        return 2.9957
    return 0.5 * chi2.ppf(0.95, 2 * (n + 1))


def main():
    lines = []
    inj_files = sorted(glob.glob(os.path.join(RES, "inj_*.csv")))
    inj = pd.concat([pd.read_csv(f) for f in inj_files], ignore_index=True) if inj_files else pd.DataFrame()
    if len(inj):
        inj["mag_bin"] = np.digitize(inj["mag"], MAG_EDGES) - 1
        eff = inj.groupby(["src", "W_in", "depth_in", "mag_bin"]).agg(
            n=("pass_all", "size"), k=("pass_all", "sum")).reset_index()
        eff["eff"] = eff["k"] / eff["n"]
        eff.to_csv(os.path.join(RES, "efficiency_cells.csv"), index=False)
        lines.append("injections total %d sets=%d" % (len(inj), len(inj_files)))
        for (src, W, dep), g in eff.groupby(["src", "W_in", "depth_in"]):
            lines.append(f"eff {src} W={W} depth={dep}: overall {g['k'].sum()}/{g['n'].sum()} = {g['k'].sum()/max(g['n'].sum(),1):.3f}")
    else:
        eff = pd.DataFrame()
        lines.append("no injections found")

    def eff_of(src, W, depth, mag):
        if len(eff) == 0:
            return 0.0
        b = int(np.clip(np.digitize(mag, MAG_EDGES) - 1, -1, len(MAG_EDGES) - 2))
        g = eff[(eff["src"] == src) & (eff["W_in"] == W) & (eff["depth_in"] == depth) & (eff["mag_bin"] == b)]
        return float(g["eff"].iloc[0]) if len(g) else 0.0

    # candidate count for the limit: pixel-pass survivors not matched to bycatch
    n_cand = 0
    n_pixpass = 0
    pv_path = os.path.join(RES, "pixel_vet.csv")
    if os.path.exists(pv_path):
        pv = pd.read_csv(pv_path)
        if "pix_pass" in pv:
            pp = pv[pv["pix_pass"] == 1]
            n_pixpass = len(pp)
            bm = os.path.join(RES, "bycatch_matches.csv")
            matched = set()
            if os.path.exists(bm):
                b = pd.read_csv(bm)
                matched = set(zip(b["src"], b["det"], b["date"], b["ref_sid"])) if len(b) else set()
            keep = [idx for idx, r in pp.iterrows() if (r["src"], r["det"], r["date"], r["ref_sid"]) not in matched]
            n_cand = len(keep)
    lines.append(f"pixel-pass survivors: {n_pixpass}; after bycatch exclusion: {n_cand} (Skydex matches handled in entry stage)")

    metas = []
    for jf in sorted(glob.glob(os.path.join(SEARCH, "*.json"))):
        with open(jf) as f:
            metas.append(json.load(f))
    rows = []
    for depth in (0.10, 0.20):
        for W in (1, 2, 3):
            E = 0.0; raw = 0.0
            for m in metas:
                src = m["src"]; span = m["span_h"]; nuse = m["n_usable"]
                frac_use = nuse / max(m["n_stars"], 1)
                if src == "bulge1054":
                    d = np.load(os.path.join(ROOT, "work", "bulge", "lc", m["det"] + ".npz"))
                    med = np.nanmedian(np.asarray(d["psf_flux"], "f4"), axis=1)
                    mags = 31.4 - 2.5 * np.log10(np.where(med > 0, med, np.nan))
                else:
                    ref = pd.read_parquet(os.path.join(ROOT, SRC_DIRS[src], f"{m['det']}_d{m['date']}_ref.parquet"))
                    mags = 31.4 - 2.5 * np.log10(np.where(ref.psf_flux.values > 0, ref.psf_flux.values, np.nan))
                mags = mags[np.isfinite(mags)]
                # efficiency per star, vectorised by mag bin
                bins = np.digitize(mags, MAG_EDGES) - 1
                eff_star = np.zeros(len(mags))
                for b in range(len(MAG_EDGES) - 1):
                    sel = bins == b
                    if sel.any():
                        eff_star[sel] = eff_of(src, W, depth, 0.5 * (MAG_EDGES[b] + MAG_EDGES[b + 1]))
                E += span * frac_use * eff_star.sum()
                raw += span * nuse
            mu = garwood95(n_cand)
            rows.append(dict(depth=depth, W=W, eff_star_hours=float(E), raw_star_hours=float(raw),
                             n_cand=int(n_cand), mu95=float(mu),
                             rate95_per_star_hour=float(mu / E) if E > 0 else np.nan,
                             rate95_per_star_year=float(mu / E * 8766) if E > 0 else np.nan))
            lines.append(f"depth>={depth} W={W}: eff exposure {E:.3e} star-h (raw {raw:.3e}); "
                         f"95% rate < {mu/E*8766 if E>0 else float('nan'):.3e} per star-year (N={n_cand})")
    rdf = pd.DataFrame(rows)
    rdf.to_csv(os.path.join(RES, "rate_limits.csv"), index=False)

    # figure: efficiency vs depth for each W (pooled over src/mag) + rate summary table image data saved as csv
    fig_path = os.path.join(RES, "efficiency.png")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4.2))
        if len(inj):
            g = inj.groupby(["W_in", "depth_in"])["pass_all"].agg(["mean", "count"])
            for W in (1, 2, 3):
                gg = g.xs(W, level=0)
                ax.plot([0.05, 0.1, 0.2, 0.4], [gg.loc[d, "mean"] for d in (0.05, 0.1, 0.2, 0.4)],
                        marker="o", label=f"W={W} exposures")
        ax.set_xlabel("injected fractional depth"); ax.set_ylabel("recovery efficiency (catalogue level)")
        ax.set_title("muse_occulters dip-injection efficiency (pooled)")
        ax.legend(); ax.set_ylim(0, 1.02); fig.tight_layout()
        fig.savefig(fig_path, dpi=110)
        plt.close(fig)
    except Exception as e:
        lines.append(f"figure failed: {e}")
    with open(os.path.join(RES, "rate.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
