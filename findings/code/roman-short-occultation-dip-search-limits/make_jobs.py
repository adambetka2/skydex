"""Write gated-queue job lists (tab separated: command, done-marker file)."""
import os, glob
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PY = os.path.join(ROOT, ".venv/bin/python")
here = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(ROOT, "work", "muse_occulters")
lines = []
search_lines = []
for src, dates in [("lmc", (0, 1)), ("m13", (0, 1)), ("p1092", (0,))]:
    for date in dates:
        for i in range(1, 19):
            det = f"wfi{i:02d}"
            cmd = f"{PY} {here}/01_search.py --src {src} --det {det} --date {date}"
            marker = os.path.join(W, "search", f"{src}_{det}_d{date}.json")
            search_lines.append(f"{cmd}\t{marker}")
for p in sorted(glob.glob(os.path.join(ROOT, "work", "bulge", "lc", "f*_n2_wfi*.npz"))):
    unit = os.path.basename(p)[:-4]
    cmd = f"{PY} {here}/02_bulge.py --unit {unit}"
    marker = os.path.join(W, "search", unit + ".json")
    search_lines.append(f"{cmd}\t{marker}")
inj_lines = []
for src in ("lmc", "m13"):
    for date in (0, 1):
        for det in ("wfi01", "wfi05", "wfi09", "wfi13", "wfi17"):
            cmd = f"{PY} {here}/03_inject.py --src {src} --det {det} --date {date} --nstar 800"
            marker = os.path.join(W, "results", f"inj_{src}_{det}_d{date}.csv")
            inj_lines.append(f"{cmd}\t{marker}")
for det in ("wfi01", "wfi09", "wfi17"):
    cmd = f"{PY} {here}/03_inject.py --src p1092 --det {det} --date 0 --nstar 800"
    marker = os.path.join(W, "results", f"inj_p1092_{det}_d0.csv")
    inj_lines.append(f"{cmd}\t{marker}")
for fi in range(6):
    unit = f"f{fi}_n2_wfi05"
    cmd = f"{PY} {here}/03_inject.py --src bulge1054 --unit {unit} --nstar 800"
    marker = os.path.join(W, "results", f"inj_bulge1054_{unit}.csv")
    inj_lines.append(f"{cmd}\t{marker}")
os.makedirs(os.path.join(W, "queues"), exist_ok=True)
with open(os.path.join(W, "queues", "jobs_search.txt"), "w") as f:
    f.write("\n".join(search_lines) + "\n")
with open(os.path.join(W, "queues", "jobs_inject.txt"), "w") as f:
    f.write("\n".join(inj_lines) + "\n")
print("search jobs", len(search_lines), "inject jobs", len(inj_lines))
