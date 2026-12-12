import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("NUMEXPR_NUM_THREADS","1")
import pathlib, re, subprocess, sys
ROOT=pathlib.Path("the project root"); W=ROOT/"work/muse_runaway"
out=[]
ids=["roman-j100000-023101-fast-white-dwarf-candidate","roman-hst-cosmos-faint-proper-motion-candidates","roman-euclid-edfs-faint-proper-motion-candidates"]
for i in ids:
    p=ROOT/"skydex_repo/findings"/(i+".md")
    txt=p.read_text(errors="ignore") if p.exists() else ""
    hits=[m.start() for m in re.finditer(r"runaway|hypervelocity|bow[ -]shock|escape velocity",txt,re.I)]
    out.append(f"{i}: exists={p.exists()} runaway/HVS/bowshock_hits={len(hits)} chars={len(txt)}")
# skydex index match for top candidates if present
top=W/"tables/top_by_vtan.csv"
if top.exists():
    r=subprocess.run([str(ROOT/".venv/bin/python"),"code/skydex/match.py","--csv","work/muse_runaway/tables/top_by_vtan.csv","--ra-col","ra","--dec-col","dec","--id-col","name","--radius","10","--out","work/muse_runaway/tables/skydex_matches_top.csv"],cwd=ROOT,capture_output=True,text=True,timeout=300)
    out.append("match.py rc=%s"%r.returncode); out.append(r.stdout[-3000:]); out.append(r.stderr[-1000:])
(W/"tables/novelty.txt").write_text("\n".join(out)+"\n"); print("\n".join(out))
