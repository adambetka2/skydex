"""Follow-up rule F2: choose the inactive-galaxy control. For every measured parent of a field, up to two extended L4
catalogue sources of the same PSF magnitude in the detector-exposure of the parent's first filter-A job row, in no AGN
catalogue, covered by exactly the parent's job exposures; in COSMOS also matched in COSMOS2015 photometric redshift.
usage: 21_galaxies.py <field> [<field> ...] [--threads 2]
Writes work/qsopair/gal/galaxies_<field>.csv, jobs_gal_<field>.csv, parents_l4_<field>.csv (L4 PSF magnitude and extended
flag of each matched parent); L4 catalogues are cached (needed columns only) in work/qsopair/gal/l4/."""
import os, sys, io, zlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
import catq, cover
import pandas as pd, pyarrow.parquet as pq
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
os.chdir(ROOT)
fields = [a for a in sys.argv[1:] if a.startswith("F")]
NT = int(sys.argv[sys.argv.index("--threads") + 1]) if "--threads" in sys.argv else 2
OUT = WORK + "/gal"; os.makedirs(OUT + "/l4", exist_ok=True)
COLS = ["x_psf", "y_psf", "ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "is_extended", "psf_flags", "kron_flux", "fwhm"]
DM, DMIN, DMAX, EXCL, NGAL, NTRY, DZ = 0.3, 15.0, 150.0, 6.0, 2, 8, 0.2
ch = lambda a: 2 * np.sin(np.radians(a / 3600) / 2)
PA = pd.read_csv(WORK + "/parents.csv", low_memory=False)
KN = pd.read_csv(WORK + "/known/known_in_footprint.csv")
obj = pd.read_parquet(WORK + "/sel/objects.parquet")
fa = PA.set_index("pid").filtA.to_dict()
meas = obj[(obj.kind == "P") & (obj.n_use >= 2) & np.array([fa.get(o) == f for o, f in zip(obj.oid, obj.filt)])]
mag = lambda f: 31.4 - 2.5 * np.log10(np.clip(f, 1e-6, None))


def l4(prog, exp, det, filt):
    fn = OUT + "/l4/%s_%s.parquet" % (exp, det)
    if not os.path.exists(fn):
        raw = http_get("roman/public/%s/L4/%s_%s_%s_cat.parquet" % (prog, exp, det, filt.lower()))
        t = pq.read_table(io.BytesIO(raw), columns=COLS).to_pandas()
        t.to_parquet(fn + ".tmp"); os.replace(fn + ".tmp", fn)
    return pd.read_parquet(fn)


def cosmos2015():
    fn = OUT + "/cosmos2015_gal.parquet"
    if not os.path.exists(fn):
        T = catq.vizier("J/ApJS/224/24/cosmos2015", cols="RAJ2000,DEJ2000,OType,zPDF,ipmag", extra="OType==0&zPDF=>0&ipmag=<26.5", maxrows=3000000, timeout=1800)
        for c in ("RAJ2000", "DEJ2000", "zPDF", "ipmag"): T[c] = pd.to_numeric(T[c], errors="coerce")
        T = T.dropna(subset=["RAJ2000", "DEJ2000", "zPDF"]); T.to_parquet(fn)
    return pd.read_parquet(fn)


for field in fields:
    J = pd.read_csv(WORK + ("/jobs_F19.csv" if field == "F19" else "/jobs_rest.csv"), low_memory=False); J = J[J.field == field]
    par = PA[(PA.field == field) & PA.searched & PA.tier.isin(["T1", "T2"]) & PA.filtB.notna() & PA.pid.isin(set(meas.oid))].set_index("pid")
    J = J[J.pid.isin(par.index)]
    home = J[J.role == "A"].drop_duplicates("pid").set_index("pid")           # first filter-A job row (priority order of 04_targets.py)
    groups = sorted(set(zip(home.prog, home.exp, home.det, home.filt)))
    print(field, "parents to match:", len(par), " home detector-exposures:", len(groups), flush=True)
    with ThreadPoolExecutor(NT) as ex:
        cats = dict(zip(groups, ex.map(lambda g: l4(*g), groups)))
    allp = PA[PA.field == field]; kn = KN[KN.field == field] if "field" in KN else KN
    xr = np.concatenate([allp.ra.values, kn.ra.values]); xd = np.concatenate([allp.dec.values, kn.dec.values])
    agn = cKDTree(unit(xr, xd))
    c15 = None
    if field == "F19":
        c15 = cosmos2015(); c15tree = cKDTree(unit(c15.RAJ2000.values, c15.DEJ2000.values)); print("COSMOS2015 galaxies with photometric redshift:", len(c15), flush=True)
    cand = []; prow = []
    for (prog, exp, det, filt), c in cats.items():
        c = c[np.isfinite(c.ra_psf) & np.isfinite(c.psf_flux) & (c.psf_flux > 0)].reset_index(drop=True)
        if not len(c): continue
        cu = unit(c.ra_psf.values, c.dec_psf.values); ct = cKDTree(cu); cm = mag(c.psf_flux.values); csn = (c.psf_flux / c.psf_flux_err).values
        okg = (c.is_extended.values == True) & (csn >= 10)
        d, _ = agn.query(cu); okg &= d > ch(EXCL)
        zg = np.full(len(c), np.nan)
        if c15 is not None:
            d, i = c15tree.query(cu); m = d <= ch(0.6); zg[m] = c15.zPDF.values[i[m]]; okg &= np.isfinite(zg)
        for pid in home.index[(home.exp == exp) & (home.det == det)]:
            p = par.loc[pid]; d, i = ct.query(unit(p.ra, p.dec)[0] if np.ndim(unit(p.ra, p.dec)) > 1 else unit(p.ra, p.dec))
            if d > ch(p.rid + 0.3):
                prow.append(dict(pid=pid, l4_found=False)); continue
            mp = cm[i]; prow.append(dict(pid=pid, l4_found=True, m_psf=mp, l4_extended=bool(c.is_extended.values[i]), l4_sn=csn[i], exp=exp, det=det))
            s = sep_arcsec(c.ra_psf.values, c.dec_psf.values, p.ra, p.dec)
            ok = okg & (np.abs(cm - mp) <= DM) & (s >= DMIN) & (s <= DMAX)
            if c15 is not None and p.z == p.z and p.z > 0:
                ok &= np.abs(zg - p.z) <= DZ * (1 + p.z)
            idx = np.nonzero(ok)[0]
            if not len(idx): continue
            hs = np.array([zlib.crc32(("%d_%d" % (round(c.ra_psf.values[k] * 36000), round(c.dec_psf.values[k] * 36000))).encode()) for k in idx])
            order = np.lexsort((hs, np.round(np.abs(cm[idx] - mp), 3)))[:NTRY]
            for rank, k in enumerate(idx[order]):
                cand.append(dict(parent=pid, rank=rank, ra=float(c.ra_psf.values[k]), dec=float(c.dec_psf.values[k]), m_psf=float(cm[k]), m_psf_parent=float(mp), m_kron=float(mag(c.kron_flux.values[k])) if c.kron_flux.values[k] > 0 else np.nan,
                                 l4_sn=float(csn[k]), dist_parent=float(s[k]), z_gal=float(zg[k]), z_parent=float(p.z) if p.z == p.z else np.nan, home_exp=exp, home_det=det))
    Cd = pd.DataFrame(cand); PR = pd.DataFrame(prow); PR.to_csv(OUT + "/parents_l4_%s.csv" % field, index=False)
    print(field, "parents found in their L4 catalogue:", int(PR.l4_found.sum()), "of", len(PR), " with at least one candidate:", Cd.parent.nunique() if len(Cd) else 0, " candidates:", len(Cd), flush=True)
    if not len(Cd): continue
    Cd["cid"] = np.arange(len(Cd))
    cov = cover.coverage(Cd.cid.values, Cd.ra.values, Cd.dec.values, fields=[field])       # exposures covering each candidate >= 55 px from the edge
    covd = {k: g for k, g in cov.groupby("pid")}
    jp = {k: g for k, g in J.groupby("pid")}
    chosen = []; cu_ = np.zeros((0, 3)); jobs = []
    for pid, g in Cd.sort_values(["parent", "rank"]).groupby("parent", sort=True):
        need = jp[pid]; n = 0
        for r in g.itertuples():
            if n >= NGAL: break
            cv = covd.get(r.cid)
            if cv is None: continue
            cv = cv.drop_duplicates("exp").set_index("exp")
            if not set(need.exp).issubset(cv.index): continue
            u = unit(r.ra, r.dec); u = u[0] if np.ndim(u) > 1 else u
            if len(cu_) and (np.linalg.norm(cu_ - u, axis=1) < ch(EXCL)).any(): continue
            gid = "G%s_%05d" % (field[1:], len(chosen)); cu_ = np.vstack([cu_, u]); n += 1
            chosen.append(dict(pid=gid, field=field, ra=r.ra, dec=r.dec, parent=pid, filtA=par.loc[pid].filtA, filtB=par.loc[pid].filtB, tier_parent=par.loc[pid].tier, m_psf=r.m_psf, m_psf_parent=r.m_psf_parent,
                               m_kron=r.m_kron, l4_sn=r.l4_sn, dist_parent=r.dist_parent, z_gal=r.z_gal, z_parent=r.z_parent, home_exp=r.home_exp, home_det=r.home_det, rank=r.rank))
            for q in need.itertuples():
                c_ = cv.loc[q.exp]
                jobs.append(dict(pid=gid, field=field, prog=q.prog, exp=q.exp, det=c_.det, filt=q.filt, start=q.start, exptime=q.exptime, edge=float(c_.edge), date=q.date, role=q.role, ra=r.ra, dec=r.dec, rid=0.5, tier="G"))
    G = pd.DataFrame(chosen); G.to_csv(OUT + "/galaxies_%s.csv" % field, index=False)
    Jg = pd.DataFrame(jobs); Jg.to_csv(OUT + "/jobs_gal_%s.csv" % field, index=False)
    print(field, "galaxies chosen:", len(G), " for", G.parent.nunique(), "parents;  job rows:", len(Jg), " detector-exposures:", Jg.drop_duplicates(["exp", "det"]).shape[0],
          " median |dm| %.3f, median distance %.0f arcsec" % ((G.m_psf - G.m_psf_parent).abs().median(), G.dist_parent.median()), flush=True)
