"""Apply the selection rules to the measurements of one or more cutout sets.
usage: 07_select.py <outdir> <measprefix> [<measprefix> ...] [--thresholds thresholds.json] [--extra objects.csv]
--thresholds: apply the thresholds of an earlier selection instead of deriving them from the controls given here (follow-up rule F1).
--extra: csv with pid, filtA, filtB for objects that are not in parents.csv (the galaxy control of follow-up rule F2).
Reads <measprefix>_*.parquet and *_wide.parquet; writes thresholds.json, objects.parquet, companions.parquet,
rates.csv, pairs_candidates.csv to <outdir>."""
import os, sys, glob, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
import sel
import pandas as pd
os.chdir(ROOT)
outdir = sys.argv[1]; os.makedirs(outdir, exist_ok=True)
_opt = {}
_args = sys.argv[2:]
for _k in ("--thresholds", "--extra"):
    if _k in _args:
        _i = _args.index(_k); _opt[_k] = _args[_i + 1]; del _args[_i:_i + 2]
Ms, Ws = [], []
for pre in _args:
    tag = "cut_" + os.path.basename(pre).split(".")[0] + "/"          # cutout ids are unique across cutout sets
    ext = [pd.read_parquet(f) for f in sorted(glob.glob(pre + "_ext*.parquet"))]
    ext = pd.concat(ext, ignore_index=True).drop_duplicates("cid").set_index("cid") if ext else None
    for f in sorted(glob.glob(pre + "_[0-9]*.parquet")):
        t = pd.read_parquet(f)
        if not f.endswith("_wide.parquet"):
            for c in ("c_chi2_ext", "c_ext_sa", "c_ext_sb"):
                if c not in t: t[c] = np.nan
                if ext is not None:
                    t[c] = t[c].where(t[c].notna(), t.cid.map(ext[c]))
        t["cid"] = [tag + c if c else c for c in t.cid]
        (Ws if f.endswith("_wide.parquet") else Ms).append(t)
M = sel.prep(pd.concat(Ms, ignore_index=True)); W = pd.concat(Ws, ignore_index=True); W = W[W.cid != ""]
M["oid"] = M.oid.astype(str)
# faint control sources: one id per sky position (friends-of-friends, 0.3 arcsec)
Fm = M.kind == "F"
if Fm.any():
    from scipy.spatial import cKDTree
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    u = unit(M.ra[Fm].values, M.dec[Fm].values); tr = cKDTree(u)
    pr = tr.query_pairs(2 * np.sin(np.radians(0.3 / 3600) / 2), output_type="ndarray")
    n = Fm.sum(); g = coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(n, n))
    lab = connected_components(g, directed=False)[1]
    M.loc[Fm, "oid"] = ["F%s_%06d" % (f, l) for f, l in zip(M.field[Fm].values, lab)]
print("cutouts measured:", M.groupby("kind").size().to_dict(), " usable:", M[M.usable].groupby("kind").size().to_dict())
print("reasons for failed fits:", M[~M.ok].groupby(["kind", "why"]).size().to_dict())
S = M[M.kind.isin(["S", "F"])]; P = M[M.kind == "P"]
T = json.load(open(_opt["--thresholds"])) if "--thresholds" in _opt else sel.thresholds(S)
json.dump(T, open(outdir + "/thresholds.json", "w"), indent=1)
print("close-channel thresholds by S/N bin:", json.dumps(T))
D = sel.detections(M, W, T)
obj, C = sel.confirm(M, D)
# star exposures giving any close detection (should be <= 0.5% by construction)
ds = D.merge(M[["cid", "kind", "bin"]], on="cid")
for k in ("S", "F", "P"):
    u = M[(M.kind == k) & M.usable]
    print("per-exposure detection fractions, kind %s: close %.4f, wide(q>=0.1) %.4f, wide(q>=0.03) %.4f of %d usable exposures" % (
        k, ds[(ds.kind == k) & (ds.ch == "C")].cid.nunique() / max(len(u), 1), ds[(ds.kind == k) & (ds.ch == "W") & (ds.q >= 0.1)].cid.nunique() / max(len(u), 1),
        ds[(ds.kind == k) & (ds.ch == "W")].cid.nunique() / max(len(u), 1), len(u)))
# two-filter test and colour
PA = pd.read_csv(WORK + "/parents.csv") if os.path.exists(WORK + "/parents.csv") else pd.read_csv(WORK + "/parents_F19.csv")
fa = PA.set_index("pid").filtA.to_dict(); fb = PA.set_index("pid").filtB.to_dict()
if "--extra" in _opt:
    _X = pd.read_csv(_opt["--extra"]).set_index("pid"); fa.update(_X.filtA.to_dict()); fb.update(_X.filtB.to_dict())
fieldA = PA.groupby("field").filtA.agg(lambda s: s.value_counts().index[0]).to_dict(); fieldB = PA.groupby("field").filtB.agg(lambda s: s.value_counts().index[0] if s.notna().any() else None).to_dict()
Dk = D.merge(M[["cid", "kind", "oid", "filt"]], on="cid")
ok_idx = obj.set_index(["kind", "oid", "filt"])
rows = []
for c in C.itertuples():
    if c.kind == "P":
        A, B = fa.get(c.oid), fb.get(c.oid)
    else:
        fld = ok_idx.loc[(c.kind, c.oid, c.filt)].field; A, B = fieldA.get(fld), fieldB.get(fld)
    other = B if c.filt == A else A
    r = dict(other=other, n_use_o=0, n_det_o=0, q_o=np.nan, dcol=np.nan, role="A" if c.filt == A else "B")
    if other is not None and isinstance(other, str) and (c.kind, c.oid, other) in ok_idx.index:
        r["n_use_o"] = int(ok_idx.loc[(c.kind, c.oid, other)].n_use)
        d = Dk[(Dk.kind == c.kind) & (Dk.oid == c.oid) & (Dk.filt == other)]
        d = d[np.hypot(d.dE - c.dE, d.dN - c.dN) <= 0.08]
        if len(d):
            d1 = d.sort_values("sn", ascending=False).drop_duplicates("cid")
            r["n_det_o"] = len(d1); r["q_o"] = float(d1.q.median())
            qa, qb = (c.q, r["q_o"]) if c.filt == A else (r["q_o"], c.q)
            r["dcol"] = 2.5 * np.log10(qa / qb)            # (m_B - m_A)_companion - (m_B - m_A)_primary; > 0: companion redder
    rows.append(r)
C = pd.concat([C.reset_index(drop=True), pd.DataFrame(rows)], axis=1) if len(C) else C
C["twofilter"] = C.confirmed & (C.n_det_o >= 1); C["singlefilter"] = C.confirmed & (C.n_use_o == 0)
obj.to_parquet(outdir + "/objects.parquet"); C.to_parquet(outdir + "/companions.parquet"); D.to_parquet(outdir + "/detections.parquet")
M.drop(columns=[]).to_parquet(outdir + "/meas_all.parquet")
# rates: filter A of each object (for stars: the field's filter A)
obj["isA"] = [(fa.get(o) == f) if k == "P" else (fieldA.get(fl) == f) for k, o, f, fl in zip(obj.kind, obj.oid, obj.filt, obj.field)]
out = []
for snmin in (60.0, 20.0):
    for qmin in (0.10, 0.03):
        for k in ("S", "F", "P"):
            n, h = sel.rates(obj[(obj.kind == k) & obj.isA], C[(C.kind == k)] if len(C) else C, snmin, qmin)
            out.append(dict(kind=k, snmin=snmin, qmin=qmin, n_obj=n, **{"%.2f-%.2f" % (a, b): int(v) for a, b, v in zip(sel.SEPBINS[:-1], sel.SEPBINS[1:], h)}))
R = pd.DataFrame(out); R.to_csv(outdir + "/rates.csv", index=False)
pd.set_option("display.width", 250)
print(R.to_string(index=False))
print("objects with usable exposures:", obj.groupby(["kind", "filt"]).size().to_dict())
cc = C[C.confirmed] if len(C) else C
print("confirmed companions:", cc.groupby("kind").size().to_dict() if len(cc) else 0, " two-filter:", cc[cc.twofilter].groupby("kind").size().to_dict() if len(cc) else 0)
