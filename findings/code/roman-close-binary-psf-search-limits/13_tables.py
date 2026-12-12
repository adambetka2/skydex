import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Build tables.txt bundle for the Skydex entry from work/muse_binaries outputs.
import glob
import pandas as pd, numpy as np

W = "work/muse_binaries"
out = []
def sec(name):
    out.append(f"### {name}\n")
def txt(p):
    try:
        out.append(open(p).read().rstrip() + "\n")
    except FileNotFoundError:
        out.append(f"(missing: {p})\n")

sec("cutflow_v1.csv"); txt(f"{W}/cutflow_real_v1.csv")
sec("cutflow_v2.csv"); txt(f"{W}/cutflow_real.csv")
sec("null_report_v1.txt (flag costs + controls, first 40 lines)")
out.append("\n".join(open(f"{W}/null_report_v1.txt").read().splitlines()[:40]) + "\n")
sec("null_report.txt (v2, first 40 lines)")
out.append("\n".join(open(f"{W}/null_report.txt").read().splitlines()[:40]) + "\n")
sec("locus_by_detector.csv (v2)")
txt(f"{W}/locus_by_detector.csv")
sec("injection_recovery.csv (840 trials, empirical shifted-star sums)")
inj = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{W}/injections_sep[0-9].csv"))], ignore_index=True)
g = inj.groupby(["sep", "ratio"])["recovered"].agg(["mean", "size"]).reset_index()
out.append(g.round(3).to_csv(index=False) + "\n")
sec("pixel_verdicts.csv (ranked subset, 30)")
txt(f"{W}/pixel_verdicts.csv")
sec("pixel_fits.csv (subset fits, 90 rows)")
txt(f"{W}/pixel_fits.csv")
sec("pixel_control_verdicts_regrouped.csv (singles control)")
txt(f"{W}/pixel_control_verdicts_regrouped.csv")
sec("rollcheck_passers.csv")
txt(f"{W}/rollcheck_passers.csv")
sec("latent_check.csv")
txt(f"{W}/latent_check.csv")
sec("known_checks.csv (Skydex match.py 10 arcsec; Gaia/SIMBAD cones; 2026-12-12)")
k = pd.read_csv(f"{W}/known_checks.csv")
for _, r in k.iterrows():
    sk = str(r["skydex_match10"]).replace("\n", " | ")[:220]
    ga = str(r["gaia"]).replace("\n", " | ")[:220]
    si = str(r["simbad"]).replace("\n", " | ")[:220]
    out.append(f"RA {r['ra']:.5f} Dec {r['dec']:+.5f}\n  SKYDEX: {sk}\n  GAIA: {ga}\n  SIMBAD: {si}\n")
sec("exposures_selected.csv")
txt(f"{W}/exposures_selected.csv")
sec("summary.txt (key numbers only)")
keep = []
for line in open(f"{W}/summary.txt"):
    if any(s in line for s in ["Exposures selected", "Primary rows", "z_e percentiles", "frac z_e",
                               "scrambled", "detector-frame", "OTHER_BAD", "bits in", "Catalogue candidates",
                               "Pass pixel", "Injection trials", "Mean recovery", "Matched stars", "upper limit"]):
        keep.append(line.rstrip())
out.append("\n".join(keep) + "\n")
dest = "skydex/muse_binaries/roman-close-binary-psf-search-limits/tables.txt"
os.makedirs(os.path.dirname(dest), exist_ok=True)
open(dest, "w").write("\n".join(out))
print("wrote", dest, os.path.getsize(dest))
