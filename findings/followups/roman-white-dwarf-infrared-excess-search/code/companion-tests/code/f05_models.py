"""BT-Settl (CIFIST) model spectra at log g 5.0 for the M-dwarf template (SVO theory server) and the extra filter curves (SVO filter service).
-> work/wd/fu/btsettl/<teff>.npz (wavelength in Angstrom AS SERVED, which is air above 2000 A; fumodel.btsettl converts to vacuum; 1 A bins from 1000 to 60000 A, surface flux), work/wd/svo/filters/*.xml"""
import sys; sys.path.insert(0, "code/wd/fu")
from fulib import *
import re
os.makedirs(FU + "/btsettl", exist_ok=True)
for f in ("SLOAN/SDSS.u", "SLOAN/SDSS.g", "SLOAN/SDSS.r", "SLOAN/SDSS.i", "SLOAN/SDSS.z", "GALEX/GALEX.FUV", "GALEX/GALEX.NUV"):
    dest = "work/wd/svo/filters/" + f.replace("/", "_") + ".xml"
    if not os.path.exists(dest):
        x = get("https://svo2.cab.inta-csic.es/theory/fps/fps.php", params={"ID": f}, tag="fu svo filter " + f)
        if x: open(dest, "w").write(x)
idx = open("work/wd/svo/idx_bt-settl-cifist.xml").read()
rows = re.findall(r"<TR>\s*<TD>(\d+)</TD>\s*<TD>([\d.]+)</TD>\s*<TD>([-\d.]+)</TD>\s*<TD>([-\d.]+)</TD>.*?<!\[CDATA\[([^\]]+)\]\]>", idx, re.S)
grid = np.arange(1000.0, 60000.5, 1.0)
for t, g, m, a, url in rows:
    if float(g) != 5.0 or not (2600 <= int(t) <= 3700): continue
    dest = FU + "/btsettl/%d.npz" % int(t)
    if os.path.exists(dest): continue
    x = get(url + "&format=ascii", tag="fu svo bt-settl-cifist %s K logg 5.0" % t, timeout=900, raw=True)
    if x is None or len(x) < 100000: print("FAILED", t); continue
    d = np.loadtxt(io.BytesIO(x)); lam, fl = d[:, 0], d[:, 1]; k = np.argsort(lam); lam, fl = lam[k], fl[k]; s = (lam > 990) & (lam < 60010); lam, fl = lam[s], fl[s]
    cum = np.concatenate([[0], np.cumsum(0.5 * (fl[1:] + fl[:-1]) * np.diff(lam))]); e = np.concatenate([grid - 0.5, [grid[-1] + 0.5]]); binned = np.diff(np.interp(e, lam, cum))   # flux-conserving 1 A bins
    np.savez_compressed(dest, lam=grid, flam=binned.astype(np.float32)); print(t, len(lam), "points ->", dest, flush=True)
