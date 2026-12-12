"""Cache NIST ASD lines (vacuum) for the rule-6 natural-line veto over the NIRPS range. usage: nistcache.py OUT.json"""
import sys, json
import numpy as np
from astroquery.nist import Nist
import astropy.units as u

ELEMS = ["Fe I", "Mg I", "K I", "Na I", "Ca I", "Si I", "Al I"]
out = []
def q(el, lo, hi):
    try:
        return list(Nist.query(lo * u.AA, hi * u.AA, linename=el, wavelength_type="vacuum"))
    except Exception as ex:
        if "did not contain" in str(ex) and hi - lo > 30:
            m = (lo + hi) / 2
            return q(el, lo, m) + q(el, m, hi)
        return []


for el in ELEMS:
    for lo in range(9500, 19600, 100):
        t = q(el, lo, lo + 100)
        n = 0
        for r in t:
            try:
                lam = r["Ritz"]
                lam = float(lam) if lam is not None and str(lam).strip() not in ("", "--") else float(r["Observed"])
                gk = float(str(r["gi   gk"]).split("-")[1])
                aki = float(r["Aki"])
                lgf = float(np.log10(1.4992e-16 * lam ** 2 * gk * aki))
                out.append(dict(el=el, lam=lam, loggf=lgf)); n += 1
            except Exception:
                continue
json.dump(out, open(sys.argv[1], "w"))
print("total", len(out), "loggf>-1:", sum(o["loggf"] > -1 for o in out))
