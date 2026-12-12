import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Step 9: summary numbers + upper limit + figures. Reads outputs of steps 1-8.
import glob
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = []
def w(s=""):
    print(s); out.append(str(s))

sel = pd.read_csv("work/muse_binaries/exposures_selected.csv")
w(f"Exposures selected: {len(sel)} ({sel.groupby(['prog','filt']).size().to_dict()})")
w(f"Date range: {sel['start'].min()} .. {sel['start'].max()}")
prim = pd.read_parquet("work/muse_binaries/primary_with_excess.parquet")
w(f"Primary rows: {len(prim)}; mag range 17.5-21.0; dets {sorted(prim['det'].unique())}")
w(f"Programs/filters in primary: {prim.groupby(['prog','filt']).size().to_dict()}")
w(f"z_e percentiles: " + ", ".join(f"{p}={np.nanpercentile(prim['z_e'],p):.2f}" for p in [50, 90, 99, 99.9]))
w(f"frac z_e>6: {float(np.mean(prim['z_e']>6)):.5f}; frac de>0.12 & z_e>6: {float(np.mean((prim['z_e']>6)&(prim['de']>0.12))):.5f}")
loc = pd.read_csv("work/muse_binaries/locus_by_detector.csv")
w("\nLocus by detector (median |e_med|, 99th pct z_e, frac z_e>6):")
w(loc.to_string(index=False))
cf = pd.read_csv("work/muse_binaries/cutflow_real.csv")
w("\nCutflow (real):"); w(cf.to_string(index=False))
nulltxt = open("work/muse_binaries/null_report.txt").read()
for line in nulltxt.splitlines():
    if "scrambled control" in line or "detector-frame" in line or "OTHER_BAD" in line or "bits in" in line:
        w("NULL: " + line)
cand_path = "work/muse_binaries/candidates.csv"
ncand = 0
if os.path.exists(cand_path):
    cand = pd.read_csv(cand_path); ncand = len(cand)
    w(f"\nCatalogue candidates (frozen cuts): {ncand}")
    if ncand: w(cand.to_string(index=False))
if os.path.exists("work/muse_binaries/pixel_verdicts.csv"):
    v = pd.read_csv("work/muse_binaries/pixel_verdicts.csv")
    w("\nPixel verdicts:"); w(v.to_string(index=False))
    w(f"Pass pixel verification: {int((v.get('pass_pixel')==True).sum()) if len(v) else 0}")
# injections
inj_files = sorted(glob.glob("work/muse_binaries/injections_sep*.csv"))
if inj_files:
    inj = pd.concat([pd.read_csv(f) for f in inj_files], ignore_index=True)
    w(f"\nInjection trials: {len(inj)}")
    g = inj.groupby(["sep", "ratio"])["recovered"].agg(["mean", "size"]).reset_index()
    w(g.to_string(index=False))
    sub = inj[(inj["sep"] >= 0.08) & (inj["sep"] <= 0.35)]
    eps = float(sub["recovered"].mean()) if len(sub) else np.nan
    w(f"Mean recovery (sep 0.08-0.35, all ratios): {eps:.3f} over {len(sub)} trials")
    nmatched = int(cf["matched_ge3"].sum()) if "matched_ge3" in cf else 0
    w(f"Matched stars (>=3 obs) total: {nmatched}")
    if eps and eps > 0 and nmatched > 0:
        ul = 3.0 / (nmatched * eps)
        w(f"95% Poisson upper limit on close-binary fraction (pixel-measurement efficiency): {ul:.5f} ({ul*100:.3f}%)")
    inj.to_csv("work/muse_binaries/injections_all.csv", index=False)
# figures
try:
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
    ax[0].hist(np.clip(prim["z_e"], 0, 15), bins=60)
    ax[0].set_xlabel("z_e (per-detector ellipticity excess)"); ax[0].set_ylabel("rows")
    ax[0].axvline(6, color="r", lw=1)
    m = prim.groupby(["det"])["e_med_abs"].median()
    ax[1].bar([str(int(i)) for i in m.index], m.values)
    ax[1].set_xlabel("detector"); ax[1].set_ylabel("median |e_med|")
    fig.tight_layout(); fig.savefig("work/muse_binaries/null_locus.png", dpi=90)
    plt.close(fig)
except Exception as e:
    w("figure failed: " + repr(e))
open("work/muse_binaries/summary.txt", "w").write("\n".join(out) + "\n")
