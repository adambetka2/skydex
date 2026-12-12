"""Cutouts for the draft entry of candidate N1433_r_0392: 512x512 WebP, north up, east left, 51 arcsec on a side.
Roman panels: mean of the two epochs per filter at 0.11 arcsec (2x2 blocks of the coadd pixels), asinh stretch;
detection image: compact sources masked, 0.88 arcsec blocks, Gaussian sigma 1.5 arcsec; Legacy Surveys DR10 grz.
usage: a16_assets.py [<id> <detail dir> <out dir> <ra> <dec>]     output: skydex/dwarfgal/roman-j034248-473222-dwarf-candidate/*.webp, assets.txt"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import sys, io, glob, warnings, numpy as np, requests, importlib
from scipy import ndimage as ndi
from PIL import Image
warnings.simplefilter("ignore"); sys.path.insert(0, "code/dwarfgal"); import dwlib; a02 = importlib.import_module("a02_process_cells")
CID = "N1433_r_0392"; D = "work/dwarfgal/N1433/detail"; O = "skydex/dwarfgal/roman-j034248-473222-dwarf-candidate"; RA, DE = 55.70085, -47.53943; L = []
if len(sys.argv) > 5: CID, D, O, RA, DE = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]); os.makedirs(O, exist_ok=True)      # another object: a16_assets.py <id> <detail dir> <out dir> <ra> <dec>
def save(a8, name, note):
    im = Image.fromarray(a8).resize((512, 512), Image.LANCZOS); im = im.transpose(Image.FLIP_TOP_BOTTOM) if note != "legacy" else im
    for q in (82, 70, 60, 50):
        b = io.BytesIO(); im.save(b, "WEBP", quality=q); 
        if b.tell() <= 150000: break
    open("%s/%s.webp" % (O, name), "wb").write(b.getvalue()); L.append("%s.webp %d bytes quality %d" % (name, b.tell(), q))
def stretch8(a, lo=-2.0, hi=30.0):
    m = np.nanmedian(a); s = 1.4826 * np.nanmedian(np.abs(a - m)) + 1e-12; v = np.arcsinh(np.clip((a - m) / s, lo, hi) / 3); v = (v - np.arcsinh(lo / 3)) / (np.arcsinh(hi / 3) - np.arcsinh(lo / 3)); return (255 * np.clip(np.nan_to_num(v), 0, 1)).astype("u1")
stack = {}
for f in sorted(glob.glob("%s/%s_cut_f*.npy" % (D, CID))):
    filt = os.path.basename(f).split("_cut_")[1][:4]; a = np.load(f); a = a - np.nanmedian(a); stack.setdefault(filt, []).append(a)
for filt, lst in stack.items():
    n = min(x.shape[0] for x in lst); m = np.nanmean([x[:n, :n] for x in lst], axis=0); h = m.shape[0] // 2; k = min(int(25.6 / 0.055), h); c = m[h - k:h + k, h - k:h + k]; b = dwlib.block(c, 2)
    save(stretch8(b), "roman_%s" % filt, "roman"); L[-1] += " ; mean of %d visit coadds" % len(lst)
    if filt == "f158":
        mask, sig = a02.compact_mask(c.astype("f4")); v = np.where(mask, 0.0, c); g = (~mask).astype("f4"); s = c.shape[0] // 16 * 16; vb = v[:s, :s].reshape(s // 16, 16, s // 16, 16).sum((1, 3)); gb = g[:s, :s].reshape(s // 16, 16, s // 16, 16).sum((1, 3))
        sm = ndi.gaussian_filter(vb, 1.5 / 0.88) / np.maximum(ndi.gaussian_filter(gb, 1.5 / 0.88), 8.0); save(stretch8(ndi.zoom(sm, 8, order=1), -2, 12), "roman_f158_masked_smoothed", "roman"); L[-1] += " ; compact sources masked, 0.88 arcsec blocks, Gaussian sigma 1.5 arcsec"
r = requests.get("https://www.legacysurvey.org/viewer/cutout.jpg", params=dict(ra="%.6f" % RA, dec="%.6f" % DE, layer="ls-dr10", pixscale="0.1", size=int(round(2 * k * 0.055 / 0.1))), headers=dwlib.UA, timeout=120)
if r.status_code == 200: save(np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB")), "legacy_dr10_grz", "legacy"); L[-1] += " ; Legacy Surveys DR10 viewer cutout, grz, 0.1 arcsec per pixel"
else: L.append("legacy_dr10_grz: NOT FETCHED (HTTP %s)" % r.status_code)
open(O + "/assets.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
