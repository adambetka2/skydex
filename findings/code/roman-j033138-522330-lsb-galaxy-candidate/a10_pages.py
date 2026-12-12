"""Stack the vetting sheets of one field into pages (8 detections per page, in order of decreasing S/N) for the visual
classification A9.  usage: a10_pages.py <tag> [version=b16]     output: work/dwarfgal/<tag>/pages/page_<nn>.png, pages.csv"""
import os, sys, numpy as np, pandas as pd
from PIL import Image
tag = sys.argv[1]; SNMIN = float(sys.argv[3]) if len(sys.argv) > 3 else 7.0; ver = sys.argv[2] if len(sys.argv) > 2 else "b16"; W = "work/dwarfgal/" + tag; F = pd.read_csv("%s/fits_%s.csv" % (W, ver)); F = F[(F.A8 == True) & (F.snr >= SNMIN) & (F.re_as >= 3.0) & (F.mu_e_mean >= 24.0) & (F.n <= 2.5)].sort_values("snr", ascending=False).reset_index(drop=True); F.to_csv("%s/vet_list.csv" % W, index=False)      # amendment 9
os.makedirs(W + "/pages", exist_ok=True); rows = []
for k in range(0, len(F), 8):
    ims = [Image.open("%s/sheets/%s.png" % (W, i)).convert("RGB") for i in F.id[k:k + 8] if os.path.exists("%s/sheets/%s.png" % (W, i))]
    if not ims: continue
    w = max(i.width for i in ims); page = Image.new("RGB", (w, sum(i.height for i in ims)), "white"); y = 0
    for i in ims: page.paste(i, (0, y)); y += i.height
    page.save("%s/pages/page_%02d.png" % (W, k // 8)); rows += [dict(page=k // 8, row=j, id=i) for j, i in enumerate(F.id[k:k + 8])]
pd.DataFrame(rows).to_csv(W + "/pages.csv", index=False); print(len(F), "detections on", (len(F) + 7) // 8, "pages")
