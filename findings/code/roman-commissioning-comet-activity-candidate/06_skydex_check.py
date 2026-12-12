"""Skydex index novelty check (RULES R8) using the EXISTING index
(work/skydex_index/, built by code/skydex/build_index.py; not rebuilt here).
Cone-matches every exact-intersection position (and attempted measurement
position) at 30 arcsec, plus a control query that must hit (T03 position from
README: 58.66332,-49.38262) to prove the query path works.
Outputs: skydex_matches.csv, skydex_summary.txt. Exit/output always printed."""
import os, sys
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
import subprocess, numpy as np, pandas as pd

L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)
PY = ".venv/bin/python"
# control first
r = subprocess.run([PY, "code/skydex/match.py", "58.66332", "-49.38262", "15"], capture_output=True, text=True)
P("CONTROL query (T03 58.66332 -49.38262, 15 arcsec):"); P(r.stdout.strip()[:2000])
P("control stderr:", r.stderr.strip()[:500])
frames = []
hits_all = []
def run_match(qdf, tag):
    if not len(qdf): return
    q = qdf[["query_id","ra","dec"]].copy()
    q.to_csv(f"work/muse_comets/skydex_query_{tag}.csv", index=False)
    out = f"work/muse_comets/skydex_matches_{tag}.csv"
    r = subprocess.run([PY, "code/skydex/match.py", "--csv", f"work/muse_comets/skydex_query_{tag}.csv",
                        "--ra-col", "ra", "--dec-col", "dec", "--id-col", "query_id", "--radius", "30", "--out", out],
                       capture_output=True, text=True)
    P(f"--- {tag}:"); P(r.stdout.strip()[:4000]); P("stderr:", r.stderr.strip()[:500])
    if os.path.exists(out):
        m = pd.read_csv(out); hits_all.append(m.assign(tag=tag))
for path, cols, tag in [("work/muse_comets/exact_intersections.csv", ("ra","dec"), "exact"),
                        ("work/muse_comets/measurements.csv", ("ra_used","dec_used"), "meas")]:
    if os.path.exists(path):
        d = pd.read_csv(path, dtype={"prog": str})
        if tag == "meas" and "desig" in d: d = d[d.desig != "VALIDATION"]
        if len(d):
            q = pd.DataFrame(dict(query_id=[f"{i}" for i in range(len(d))], ra=d[cols[0]].values, dec=d[cols[1]].values))
            # prepend desig/exp into id for readability
            if "desig" in d:
                q["query_id"] = [f"{a}@{b}" for a, b in zip(d.desig.values, d.exp.values)] if "exp" in d else list(d.desig.values)
            run_match(q, tag)
H = pd.concat(hits_all, ignore_index=True) if hits_all else pd.DataFrame(columns=["query","sep_arcsec","finding_id"])
H.to_csv("work/muse_comets/skydex_matches.csv", index=False)
P(f"Skydex matches total (30 arcsec, exact+meas queries): {len(H)} rows, {H.finding_id.nunique() if len(H) else 0} findings")
if len(H): P(H.to_string(index=False))
open("work/muse_comets/skydex_summary.txt", "w").write("\n".join(L) + "\n")
print("wrote skydex_matches.csv / skydex_summary.txt")
