"""Step 1: which nearby galaxies fall in or near the Roman commissioning footprint.
Inputs: release-wide visit index (first/last exposure of each visit, wfi01 reference point and roll), the WFI detector
layout measured by code/dyson/a01_footprint_model.py, the 50 Mpc Galaxy Catalog (Ohlson+ 2024, VizieR J/AJ/167/31, fetched
from the CfA VizieR mirror) and the Updated Nearby Galaxy Catalog (Karachentsev+ 2013, VizieR J/AJ/145/101).
Outputs (work/dwarfgal/hosts/): detectors.parquet (every detector polygon centre of every indexed exposure),
gal_in_footprint.csv (catalogued galaxies inside a detector polygon), hosts_near.csv (galaxies whose projected distance to
the nearest detector centre is below 300 kpc at the catalogue distance)."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import json, io, numpy as np, pandas as pd
from matplotlib.path import Path
W = "work/dwarfgal"; O = W + "/hosts"; os.makedirs(O, exist_ok=True)
def tp(ra, dec, ra0, dec0):
    a, d, a0, d0 = map(np.radians, (ra, dec, ra0, dec0)); c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return np.degrees(np.cos(d) * np.sin(a - a0) / c), np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c)
def itp(xi, eta, ra0, dec0):
    xi, eta, a0, d0 = np.radians(xi), np.radians(eta), np.radians(ra0), np.radians(dec0)
    den = np.cos(d0) - eta * np.sin(d0); ra = a0 + np.arctan2(xi, den); dec = np.arctan2((np.sin(d0) + eta * np.cos(d0)) * np.cos(ra - a0), den)
    return np.degrees(ra) % 360, np.degrees(dec)
def sep(ra1, de1, ra2, de2):
    a1, d1, a2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    return np.degrees(2 * np.arcsin(np.sqrt(np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((a2 - a1) / 2) ** 2)))
def readviz(fn):
    L = [l for l in open(fn, encoding="latin1").read().splitlines() if l and not l.startswith("#")]
    hdr = L[0].split("\t"); rows = [l.split("\t") for l in L[3:]]
    return pd.DataFrame([r for r in rows if len(r) == len(hdr)], columns=hdr)
if __name__ == "__main__":
    lay = json.load(open("work/dyson/chanA/wfi_layout.json")); sense = lay["sense"]; L = {int(k): np.array(v) for k, v in lay["layout"].items()}
    V = pd.read_csv("work/transients/followup/CT1_third_roman_visits.csv"); V = V[V.exposure_type == "WFI_IMAGE"].drop_duplicates(["prog", "exp"]).reset_index(drop=True)
    rows = []
    for r in V.itertuples():
        t = np.radians(sense * r.roll_ref)
        for d, c in L.items():
            xi = c[:, 0] * np.cos(t) + c[:, 1] * np.sin(t); eta = -c[:, 0] * np.sin(t) + c[:, 1] * np.cos(t)
            ra, de = itp(xi, eta, r.ra_ref, r.dec_ref); rc, dc = itp(xi.mean(), eta.mean(), r.ra_ref, r.dec_ref)
            rows.append((r.prog, r.visit, r.exp, r.filt, d, r.exptime, r.start, float(rc), float(dc), *ra, *de))
    D = pd.DataFrame(rows, columns="prog visit exp filt det exptime start rac decc r1 r2 r3 r4 d1 d2 d3 d4".split()); D.to_parquet(O + "/detectors.parquet")
    print("detector polygons", len(D), "from", len(V), "indexed exposures")
    # sanity check of the separation function on a known pair: NGC 1433 (55.506, -47.222) and NGC 1448 (56.133, -44.645): about 2.6 deg
    print("unit check: NGC1433-NGC1448 separation %.3f deg (expect about 2.61)" % sep(55.506, -47.222, 56.133, -44.645))
    G = readviz(W + "/cat/mgc50.tsv")
    for c in ("RAJ2000", "DEJ2000", "bestDist", "e_bestDist", "logMass", "BMag", "Diam25", "HRV"): G[c] = pd.to_numeric(G[c].str.strip(), errors="coerce")
    G["Name"] = G.Name.str.strip(); G["src"] = "50MGC"
    K = readviz(W + "/cat/lvg.tsv")
    K = K.rename(columns={"_RAJ2000": "ra", "_DEJ2000": "de"}); K = K.loc[:, ~K.columns.duplicated()]
    for c in ("ra", "de", "Dist", "BMag", "a26", "KLum", "HRV"): K[c] = pd.to_numeric(K[c].astype(str).str.strip(), errors="coerce")
    A = pd.concat([pd.DataFrame(dict(name=G.Name, ra=G.RAJ2000, dec=G.DEJ2000, dist=G.bestDist, e_dist=G.e_bestDist, dmeth=G.f_bestDist.str.strip(), logM=G.logMass, MB=G.BMag, diam_arcmin=G.Diam25, hrv=G.HRV, type=G.BestType.str.strip(), cat="50MGC")),
                   pd.DataFrame(dict(name=K.Name.str.strip(), ra=K.ra, dec=K.de, dist=K.Dist, e_dist=np.nan, dmeth=K.f_Dist.str.strip(), logM=K.KLum, MB=K.BMag, diam_arcmin=K.a26, hrv=K.HRV, type=K.Mcl.str.strip(), cat="LVG2013"))], ignore_index=True)
    A = A[np.isfinite(A.ra) & np.isfinite(A.dec)].reset_index(drop=True); print("galaxies:", A.cat.value_counts().to_dict())
    rc, dc = D.rac.values, D.decc.values; out = []
    for g in A.itertuples():
        m = np.abs(dc - g.dec) < 4.0
        if not m.any(): continue
        s = sep(g.ra, g.dec, rc[m], dc[m]); j = np.argmin(s); smin = s[j]; rk = np.radians(smin) * g.dist * 1e3 if np.isfinite(g.dist) else np.nan
        if not (smin < 0.2 or rk < 300): continue
        Dm = D[m]; near = Dm[s < 0.12]; inside = []
        for q in near.itertuples():
            x, y = tp(np.array([q.r1, q.r2, q.r3, q.r4]), np.array([q.d1, q.d2, q.d3, q.d4]), g.ra, g.dec)
            if Path(np.c_[x, y]).contains_point((0, 0)): inside.append((q.prog, q.filt, q.exptime))
        progs = sorted(set(str(p) for p, f, t in inside)); filts = sorted(set(f for p, f, t in inside))
        # programs with a detector within 300 kpc
        Dk = Dm[np.radians(s) * (g.dist if np.isfinite(g.dist) else 0) * 1e3 < 300]
        out.append(dict(name=g.name, cat=g.cat, ra=g.ra, dec=g.dec, dist_mpc=g.dist, e_dist=g.e_dist, dist_method=g.dmeth, logM_or_logLK=g.logM, MB=g.MB, diam_arcmin=g.diam_arcmin, hrv=g.hrv, type=g.type,
                        sep_min_deg=round(float(smin), 4), rproj_min_kpc=round(float(rk), 1) if np.isfinite(rk) else np.nan, nearest_prog=int(Dm.prog.values[j]), n_inside=len(inside), inside_progs=";".join(progs), inside_filts=";".join(filts),
                        max_exptime_inside=max([t for p, f, t in inside], default=np.nan), progs_within_300kpc=";".join(sorted(set(Dk.prog.astype(str)))), n_det_within_300kpc=len(Dk)))
    R = pd.DataFrame(out); R.to_csv(O + "/gal_all_near.csv", index=False)
    I = R[R.n_inside > 0].sort_values("dist_mpc"); I.to_csv(O + "/gal_in_footprint.csv", index=False)
    H = R[(R.rproj_min_kpc < 300)].sort_values("dist_mpc"); H.to_csv(O + "/hosts_near.csv", index=False)
    pd.set_option("display.width", 300); pd.set_option("display.max_rows", 500); pd.set_option("display.max_columns", 30)
    print("inside a detector polygon of an indexed exposure:", len(I)); print(I[["name", "cat", "ra", "dec", "dist_mpc", "dist_method", "logM_or_logLK", "MB", "diam_arcmin", "inside_progs", "inside_filts", "max_exptime_inside", "n_inside"]].to_string(index=False))
    Hb = H[(H.logM_or_logLK > 9.0)]; print("\nmassive (logM or logLK > 9) galaxies with a detector within 300 kpc projected:", len(Hb))
    print(Hb[["name", "cat", "ra", "dec", "dist_mpc", "dist_method", "logM_or_logLK", "MB", "sep_min_deg", "rproj_min_kpc", "progs_within_300kpc", "n_det_within_300kpc"]].to_string(index=False))
