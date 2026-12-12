"""ZTF comparison stars (amendments E9, E10): selected from the object table (IRSA TAP), light curves by position, one band per request.
usage: f02_ztf_cmp.py <iwd> [n=10]  -> work/wd/fu/raw/<iwd>/ztf_objects.csv, ztf_target.csv (if missing), ztf_cmp_<oid>.csv, ztf_comparison.csv, ztf_ref.json"""
import sys; sys.path.insert(0, "code/wd/fu")
from fulib import *
import io
from concurrent.futures import ThreadPoolExecutor
i = int(sys.argv[1]); NC = int(([o.split("=")[1] for o in sys.argv[2:] if o.startswith("n=")] or [10])[0]); R = FU + "/raw/%d" % i; g = pd.read_csv(R + "/gaia_row.csv").iloc[0]; ra, dec = float(g.ra), float(g.dec); TAP = "https://irsa.ipac.caltech.edu/TAP/sync"; LC = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
def objs(r_deg, extra=""):
    q = "SELECT oid,ra,dec,field,ccdid,qid,filtercode,ngoodobsrel,medianmag,magrms FROM ztf_objects_dr24 WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.6f,%.6f,%.5f))=1 %s" % (ra, dec, r_deg, extra)
    t = get(TAP, params=dict(QUERY=q, FORMAT="CSV"), tag="fu ztf objects %d r=%.3f" % (i, r_deg), timeout=300, retries=1); return pd.read_csv(io.StringIO(t)) if t and t.startswith("oid") else None
def band(task):
    r_, d_, b, tag = task; fn = R + "/part_%s_%s.csv" % (tag, b)
    if os.path.exists(fn): return fn
    t = get(LC, params=dict(POS="CIRCLE %.6f %.6f %.6f" % (r_, d_, 2.0 / 3600), BANDNAME=b, FORMAT="csv"), tag="fu ztf %s band %s" % (tag, b), timeout=420, retries=1)
    if t is None: return None
    open(fn, "w").write(t if t.startswith("oid") else ""); return fn
def sep(o): return np.hypot((o.ra - ra) * np.cos(np.radians(dec)), o.dec - dec) * 3600
near = objs(2.5 / 3600)
if near is None or not len(near): print("ZTF: no object within 2.5 arcsec"); json.dump(dict(none=True), open(R + "/ztf_ref.json", "w")); sys.exit()
near = near[sep(near) <= 2.0]; ref = "zr" if near[near.filtercode == "zr"].ngoodobsrel.sum() >= 30 else "zg"; t0 = near[near.filtercode == ref].sort_values("ngoodobsrel").iloc[-1]
big = objs(0.5, "AND field=%d AND ccdid=%d AND qid=%d AND filtercode='%s' AND medianmag BETWEEN %.3f AND %.3f AND ngoodobsrel>=%d" % (t0.field, t0.ccdid, t0.qid, ref, t0.medianmag - 0.3, t0.medianmag + 0.3, int(np.ceil(0.7 * t0.ngoodobsrel))))
big["d"] = sep(big); big = big[big.d > 10].sort_values("d"); big.to_csv(R + "/ztf_objects.csv", index=False); sel = big.head(NC); tasks = []
have_target = os.path.exists(R + "/ztf_target_bypos.csv") or os.path.exists(R + "/ztf_target.csv")
if not have_target: tasks += [(ra, dec, b, "target") for b in ("g", "r", "i")]
tasks += [(c.ra, c.dec, b, "cmp%d" % c.oid) for c in sel.itertuples() for b in ("g", "r")]
with ThreadPoolExecutor(4) as ex: outs = list(ex.map(band, tasks))
def join(tag, bands):
    parts = [pd.read_csv(R + "/part_%s_%s.csv" % (tag, b)) for b in bands if os.path.exists(R + "/part_%s_%s.csv" % (tag, b)) and os.path.getsize(R + "/part_%s_%s.csv" % (tag, b)) > 10]; missing = [b for b in bands if not os.path.exists(R + "/part_%s_%s.csv" % (tag, b))]
    return (pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()), missing
if not have_target:
    z, miss = join("target", ("g", "r", "i")); z.to_csv(R + "/ztf_target.csv", index=False); print("target points", len(z), "bands missing", miss)
got = []
for c in sel.itertuples():
    z, miss = join("cmp%d" % c.oid, ("g", "r"))
    if miss: print("comparison star", c.oid, "bands not returned:", miss); continue
    z.to_csv(R + "/ztf_cmp_%d.csv" % c.oid, index=False); got.append(dict(source_id=str(c.oid), ra=c.ra, dec=c.dec, d_arcsec=c.d, n=int(c.ngoodobsrel), med=float(c.medianmag), points=len(z)))
pd.DataFrame(got).to_csv(R + "/ztf_comparison.csv", index=False); json.dump(dict(route="object table, light curves by position", ref_band=ref, field=int(t0.field), ccdid=int(t0.ccdid), qid=int(t0.qid), n_target=int(t0.ngoodobsrel), median_mag=float(t0.medianmag), candidates=int(len(big)), requested=int(len(sel)), kept=len(got), max_distance_arcsec=float(max([x["d_arcsec"] for x in got], default=np.nan))), open(R + "/ztf_ref.json", "w"))
print("comparison stars:", len(got), "of", len(sel), "requested,", len(big), "candidates")
