"""POST HOC (amendment E8): Pan-STARRS DR2 detection scatter of 20 comparison stars, to calibrate rule T6.  usage: f16_ps1_cmp.py <iwd> -> work/wd/fu/ps1_cmp_<iwd>.json"""
import sys; sys.path.insert(0, "code/wd/fu")
from fulib import *
import fulib, io
from concurrent.futures import ThreadPoolExecutor
i = int(sys.argv[1]); R = FU + "/raw/%d" % i; g = pd.read_csv(R + "/gaia_row.csv").iloc[0]; c = pd.read_csv(R + "/gaia_cone.csv"); c = c[c.source_id != g.source_id].copy(); c["d"] = np.hypot((c.ra - g.ra) * np.cos(np.radians(g.dec)), c.dec - g.dec); c = c[c.d > 10 / 3600].sort_values("d").head(20); FN = {1: "g", 2: "r", 3: "i", 4: "z", 5: "y"}
def red(D):
    D = D[(D.psfFlux > 0) & (D.psfFluxErr > 0) & (D.psfQfPerfect > 0.95)].copy(); D["mag"] = -2.5 * np.log10(D.psfFlux / 3631.0); D["e"] = np.hypot(1.0857 * D.psfFluxErr / D.psfFlux, 0.02); out = {}
    for f, q in D.groupby("filterID"):
        if len(q) >= 3: w = 1 / q.e ** 2; m = (w * q.mag).sum() / w.sum(); out[FN[f]] = float((((q.mag - m) / q.e) ** 2).sum() / (len(q) - 1))
    return out
def one(r_):
    fn = R + "/ps1cmp_%s.csv" % r_.source_id
    if not os.path.exists(fn):
        t = get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv", params=dict(ra=r_.ra, dec=r_.dec, radius=1.5 / 3600, pagesize=5000), tag="fu ps1 dr2 detections comparison %d" % i, timeout=120)
        if not t or "objID" not in t: return None
        open(fn, "w").write(t)
    try: return red(pd.read_csv(fn))
    except Exception: return None
with ThreadPoolExecutor(3) as ex: outs = [o for o in ex.map(one, list(c.itertuples())) if o]
tg = red(pd.read_csv(R + "/ps1_detections.csv")); nvar = [sum(1 for v in o.values() if v > 3) for o in outs]
res = dict(iwd=i, post_hoc=True, target=tg, n_comparison=len(outs), comparison_called_variable=int(sum(n >= 2 for n in nvar)), per_band={b: dict(n=int(sum(b in o for o in outs)), median=float(np.median([o[b] for o in outs if b in o])) if any(b in o for o in outs) else None, max=float(max([o[b] for o in outs if b in o], default=np.nan)), n_above_target=int(sum(o[b] > tg[b] for o in outs if b in o)) if b in tg else None, n_above_3=int(sum(o[b] > 3 for o in outs if b in o))) for b in "grizy"})
json.dump(res, open(FU + "/ps1_cmp_%d.json" % i, "w"), indent=1); print(json.dumps(res))
