import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import re, collections, csv
# own inventory from local keys.tsv index (no bucket re-listing)
pat=re.compile(r"^roman/public/(\d+)/(L[234])/(r\d{19}_\d{4})_wfi(\d\d)_(grism|prism)_([a-z]+)\.asdf$")
counts=collections.Counter(); sizes=collections.Counter(); exps={}
with open("data/index/keys.tsv") as f:
    for line in f:
        parts=line.rstrip("\n").split("\t")
        if len(parts)<3: continue
        m=pat.match(parts[0])
        if not m: continue
        prog,lev,exp,det,elem,kind=m.groups()
        counts[(prog,lev,elem,kind)]+=1
        try: sizes[(prog,lev,elem,kind)]+=int(parts[2])
        except: pass
        exps.setdefault((prog,elem),set()).add(exp+"_"+det)
os.makedirs("work/muse_grism",exist_ok=True)
with open("work/muse_grism/inventory_wfss.tsv","w",newline="") as out:
    w=csv.writer(out,delimiter="\t"); w.writerow(["program","level","element","kind","n_files","total_GB","n_detector_exposures"])
    for k in sorted(counts):
        w.writerow([*k,counts[k],round(sizes[k]/1e9,3),len(exps.get((k[0],k[2]),[]))])
# also any L3/L4 dispersed (expect none: product names differ)
print("programs grism:",sorted({k[0] for k in counts if k[2]=="grism"}))
print("programs prism:",sorted({k[0] for k in counts if k[2]=="prism"}))
for k in sorted(counts): print(k,counts[k],len(exps.get((k[0],k[2]),[])))
