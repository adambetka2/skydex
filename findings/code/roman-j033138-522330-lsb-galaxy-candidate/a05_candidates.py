"""Channel A rules A4-A7 on the detection lists of one field, for the real image, the sign-inverted image and the two
injection versions; injection completeness table.
usage: a05_candidates.py <tag> <det_filt>:<det_visit> <conf_filt>:<conf_visit>:<role> [...]     role = filter | epoch
outputs in work/dwarfgal/<tag>/: cand_<version>.csv (every S/N >= 5 detection with flags), cutflow.csv, inj_recovery.csv,
completeness.csv"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import sys, re, glob, numpy as np, pandas as pd, importlib
from scipy import ndimage as ndi
sys.path.insert(0, "code/dwarfgal"); import dwlib
a02 = importlib.import_module("a02_process_cells"); a01 = importlib.import_module("a01_hosts")
PIX16 = 0.88; NB = 300; KERN = [1.5, 3.0, 6.0]
SB24 = 10 ** (-0.4 * 24.0) * 3631 * 4.254517e10 / 1e6; SB205 = 10 ** (-0.4 * 20.5) * 3631 * 4.254517e10 / 1e6
def star_radius(g): return np.select([g < 8, g < 10, g < 12, g < 14, g < 16], [150.0, 90.0, 45.0, 20.0, 10.0], 0.0)
def load_gaia(tag):
    L = [l.split("\t") for l in open("work/dwarfgal/gaia/%s.tsv" % tag) if l.strip() and not l.startswith("#")][3:]
    g = pd.DataFrame([r[:3] for r in L if len(r) >= 3], columns=["ra", "dec", "G"]).apply(pd.to_numeric, errors="coerce").dropna(); return g
def big_galaxies(ra0, de0):
    G = a01.readviz("work/dwarfgal/cat/mgc50.tsv")
    for c in ("RAJ2000", "DEJ2000", "Diam25", "bestDist"): G[c] = pd.to_numeric(G[c].str.strip(), errors="coerce")
    G = G[(G.Diam25 > 1.0) & (np.abs(G.DEJ2000 - de0) < 1.5)]; G = G[a01.sep(ra0, de0, G.RAJ2000.values, G.DEJ2000.values) < 1.5]
    return pd.DataFrame(dict(name=G.Name.str.strip(), ra=G.RAJ2000, dec=G.DEJ2000, d25=G.Diam25, dist=G.bestDist))
def sample_max(snr, k, x, y, r=4):
    ny, nx = snr.shape[1:]; out = np.full(len(x), np.nan)
    for i, (kk, xx, yy) in enumerate(zip(k, x, y)):
        xx, yy = int(round(xx)), int(round(yy))
        if xx < 0 or yy < 0 or xx >= nx or yy >= ny: continue
        s = snr[int(kk), max(0, yy - r):yy + r + 1, max(0, xx - r):xx + r + 1].astype("f4")
        if np.isfinite(s).any(): out[i] = np.nanmax(s)
    return out
if __name__ == "__main__":
    tag = sys.argv[1]; df, dv = sys.argv[2].split(":"); conf = [a.split(":") for a in sys.argv[3:]]
    W = dwlib.W + "/" + tag; DM = "%s/mos_%s_%s" % (W, df, dv); projs = sorted(os.path.basename(f)[:6] for f in glob.glob(DM + "/*_mosaic.npz"))
    gaia = load_gaia(tag); cut = []; allc = {}
    M = {p: dict(np.load("%s/%s_mosaic.npz" % (DM, p), allow_pickle=True)) for p in projs}; org = {p: M[p]["origin"] for p in projs}      # dict(): decompress each array once
    from astropy.wcs import WCS; from astropy.io import fits
    wcs = {p: WCS(fits.Header.fromstring(str(M[p]["wcs"][0]))) for p in projs}
    bright = {}; area = 0.0
    for p in projs:
        ures = M[p]["u16"] - M[p]["bg"]; lab, n = ndi.label(np.nan_to_num(ures, nan=0.0) > SB24)
        if n:
            mx = ndi.maximum(np.nan_to_num(ures, nan=0.0), lab, np.arange(1, n + 1)); good = np.concatenate([[False], mx > SB205]); bright[p] = ndi.binary_dilation(good[lab], iterations=4)
        else: bright[p] = np.zeros(ures.shape, bool)
        area += np.isfinite(M[p]["b16"]).sum() * PIX16 ** 2 / 3600.0 ** 2
    ra0 = float(np.mean([wcs[p].all_pix2world([[M[p]["b16"].shape[1] / 2, M[p]["b16"].shape[0] / 2]], 0)[0][0] for p in projs])); de0 = float(np.mean([wcs[p].all_pix2world([[M[p]["b16"].shape[1] / 2, M[p]["b16"].shape[0] / 2]], 0)[0][1] for p in projs]))
    BG = big_galaxies(ra0, de0); print("field centre %.3f %.3f; unmasked-block area %.4f deg2 (sum over projection regions, overlaps counted twice)" % (ra0, de0, area)); print(BG.to_string(index=False))
    for ver in ("b16", "neg", "inj16_0", "inj16_1"):
        fl = [f for f in glob.glob("%s/det_*_%s.csv" % (DM, ver))]
        if not fl: continue
        D = pd.concat([pd.read_csv(f, dtype={"proj": str}) for f in fl], ignore_index=True)
        if len(D) == 0: allc[ver] = D; continue
        # A4 confirmation
        for cf, cv, role in conf:
            CMd = "%s/mos_%s_%s" % (W, cf, cv); col = "c_%s_%s" % (cf, role if role == "epoch" else "f"); D[col] = np.nan
            for p in projs:
                f = "%s/%s_%s_snr.npy" % (CMd, p, ver)
                if not os.path.exists(f): continue
                s = np.load(f, mmap_mode="r"); o = np.load("%s/%s_mosaic.npz" % (CMd, p), allow_pickle=True)["origin"]; m = D.proj == p
                D.loc[m, col] = sample_max(s, D.kbest[m].values, D.xabs[m].values - o[0] * NB, D.yabs[m].values - o[1] * NB)
        fcols = [c for c in D.columns if c.startswith("c_") and c.endswith("_f")]; ecols = [c for c in D.columns if c.startswith("c_") and c.endswith("_epoch")]
        D["n_filt_conf"] = (D[fcols] >= 3).sum(1) if fcols else 0; D["n_filt_cov"] = D[fcols].notna().sum(1) if fcols else 0
        D["A4"] = (D.n_filt_conf >= 1) if fcols else (D[ecols] >= 3).any(axis=1)      # a field with no second filter processed (COSMOS) is confirmed by the second-epoch image alone
        for c in ecols: D["A4"] &= ~(D[c].notna() & (D[c] < 3))
        D["A5"] = (D["cov"] >= 0.4) & (D.edge_arcsec >= 15)
        # A6 bright stars
        nearstar = np.zeros(len(D), bool); starG = np.full(len(D), np.nan); stard = np.full(len(D), np.nan)
        gr = star_radius(gaia.G.values); gs = gaia[gr > 0]; grr = gr[gr > 0]
        for i, r in enumerate(D.itertuples()):
            m = np.abs(gs.dec.values - r.dec) < 0.05
            if not m.any(): continue
            s = a01.sep(r.ra, r.dec, gs.ra.values[m], gs.dec.values[m]) * 3600; inside = s < grr[m]
            if inside.any(): nearstar[i] = True; j = np.argmin(np.where(inside, s, 1e9)); starG[i] = gs.G.values[m][j]; stard[i] = s[j]
        D["A6"] = ~nearstar; D["star_G"] = starG; D["star_sep"] = stard
        # A7a big catalogued galaxies, A7b wing of bright compact object
        inbig = np.zeros(len(D), bool); bigname = np.array([""] * len(D), dtype=object)
        for g in BG.itertuples():
            s = a01.sep(g.ra, g.dec, D.ra.values, D.dec.values) * 60; m = s < 0.6 * g.d25; inbig |= m; bigname[m] = g.name
        D["A7a"] = ~inbig; D["in_galaxy"] = bigname
        D["A7b"] = [not bright[p][int(y), int(x)] for p, x, y in zip(D.proj, D.x, D.y)]
        # duplicates between projection regions: keep the higher S/N within 5 arcsec
        D = D.sort_values("snr", ascending=False).reset_index(drop=True); keep = np.ones(len(D), bool)
        for i in range(len(D)):
            if not keep[i]: continue
            m = (np.abs(D.dec.values - D.dec.values[i]) < 0.002) & (np.arange(len(D)) > i) & (D.proj.values != D.proj.values[i])
            if m.any():
                s = a01.sep(D.ra.values[i], D.dec.values[i], D.ra.values[m], D.dec.values[m]) * 3600; idx = np.where(m)[0][s < 5]; keep[idx] = False
        D = D[keep].reset_index(drop=True); D["pass_all"] = D.A4 & D.A5 & D.A6 & D.A7a & D.A7b
        D.insert(0, "id", ["%s_%s_%04d" % (tag, ver.replace("inj16_", "i").replace("b16", "r"), i) for i in range(len(D))]); D.to_csv("%s/cand_%s.csv" % (W, ver), index=False); allc[ver] = D
        c = dict(version=ver, n_det=len(D), A4=int(D.A4.sum()), A4_A5=int((D.A4 & D.A5).sum()), A4_A5_A6=int((D.A4 & D.A5 & D.A6).sum()), A4_A5_A6_A7a=int((D.A4 & D.A5 & D.A6 & D.A7a).sum()), all=int(D.pass_all.sum())); cut.append(c); print(c)
    pd.DataFrame(cut).to_csv(W + "/cutflow.csv", index=False)
    # injection recovery
    CT = dwlib.cells_new({"FornaxA": 1060, "N1433": 1089, "C1061": 1061, "COSMOS": 1049, "C1062": 1062, "N300d": 1089, "N7145": 1020, "P14125": 1062, "P54545": 1020, "N3213": 1020}[tag]); cells = sorted(os.path.basename(f)[:-4] for f in glob.glob("%s/cells_%s_%s/*.npz" % (W, df, dv))); rows = []
    R = allc.get("b16")
    for k in (0, 1):
        D = allc.get("inj16_%d" % k)
        if D is None: continue
        for c in cells:
            ix, iy = (int(v) for v in re.match(r".{6}x(\d+)y(\d+)", c).groups()); p = c[:6]
            for mdl in a02.inj_list(c, k):
                X = ix * NB + (mdl["x"] - 96) / 16.0 - 0.5; Y = iy * NB + (mdl["y"] - 96) / 16.0 - 0.5; rad = max(3.0, 0.5 * mdl["re"]) / PIX16
                x, y = int(round(X - org[p][0] * NB)), int(round(Y - org[p][1] * NB)); b = M[p]["b16"]
                covered = 0 <= x < b.shape[1] and 0 <= y < b.shape[0] and np.isfinite(M[p]["u16"][y, x])
                d = D[D.proj == p] if len(D) else D; s = np.hypot(d.xabs - X, d.yabs - Y) if len(d) else np.array([]); j = np.where(s < rad)[0] if len(d) else []
                real_near = bool(len(R) and (np.hypot(R[R.proj == p].xabs - X, R[R.proj == p].yabs - Y) < rad).any()) if R is not None else False
                rec = dict(cell=c, k=k, re=mdl["re"], mu=mdl["mu"], covered=bool(covered), real_near=real_near, det=len(j) > 0)
                if len(j):
                    q = d.iloc[j].sort_values("snr", ascending=False).iloc[0]; rec.update(snr=q.snr, A4=bool(q.A4), A5=bool(q.A5), A6=bool(q.A6), A7a=bool(q.A7a), A7b=bool(q.A7b), pass_all=bool(q.pass_all), id=q.id)
                else: rec.update(snr=np.nan, A4=False, A5=False, A6=False, A7a=False, A7b=False, pass_all=False, id="")
                ra, de = wcs[p].all_pix2world([[X - org[p][0] * NB, Y - org[p][1] * NB]], 0)[0]; rec.update(ra=ra, dec=de); rows.append(rec)
    if rows:
        I = pd.DataFrame(rows); I.to_csv(W + "/inj_recovery.csv", index=False); U = I[I.covered & ~I.real_near]
        g = U.groupby(["re", "mu"]).agg(n=("det", "size"), det=("det", "mean"), det_A4=("A4", "mean"), pass_all=("pass_all", "mean")).round(3).reset_index(); g.to_csv(W + "/completeness.csv", index=False)
        print("injections used:", len(U), "of", len(I)); print(g.pivot(index="mu", columns="re", values="det_A4").to_string()); print(g.pivot(index="mu", columns="re", values="pass_all").to_string())
