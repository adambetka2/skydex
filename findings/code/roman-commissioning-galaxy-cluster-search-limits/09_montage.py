import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import glob, sys
from PIL import Image
# usage: 09_montage.py -> sheets of 9 batch cutouts in figs/sheets/sheetNN.png
files=sorted(glob.glob("work/muse_clusters/figs/batch/*.png"))
os.makedirs("work/muse_clusters/figs/sheets",exist_ok=True)
for s in range(0,len(files),9):
    chunk=files[s:s+9]
    ims=[]
    for f in chunk:
        im=Image.open(f); im.thumbnail((520,520)); ims.append((f,im))
    W=3*530; H=3*530
    sheet=Image.new("RGB",(W,H),"white")
    for i,(f,im) in enumerate(ims):
        x=(i%3)*530+5; y=(i//3)*530+5
        sheet.paste(im,(x,y))
    out=f"work/muse_clusters/figs/sheets/sheet{s//9:02d}.png"
    sheet.save(out,optimize=True)
    print(out,[f.split("/")[-1] for f in chunk],flush=True)
