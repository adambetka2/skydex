"""Follow-up rule F4, catalogue part: for the companions of unknown nature (outcome "unclassified" in the published table),
any public redshift or spectrum at either component, and Gaia DR3 astrometry at the companion.
Sources: DESI DR1 (all spectral types, the footprint tables already downloaded: cat/<field>_desi.csv), SDSS DR16 spectra
(VizieR V/154; the rule named DR17, which VizieR does not hold as a table), 2dFGRS (VII/250), 6dFGS (VII/259), GAMA DR4 and DR3 (J/MNRAS/513/439, J/MNRAS/474/3875), and the SIMBAD and
NED cone answers cached by 16_checks.py. A redshift counts for a component if the catalogue position lies within 0.5 arcsec
of it and nearer to it than to the other component. Each VizieR table is also asked for everything within 3 arcmin of the
object, so that "no match" can be told from "no coverage".
usage: 22_open_cases.py <seldir>      -> <seldir>/open_cases/{redshifts.csv, coverage.csv, gaia.csv, summary.csv}"""
import os, sys, io
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
import catq
import pandas as pd
os.chdir(ROOT)
seldir = sys.argv[1]; OUT = seldir + "/open_cases"; os.makedirs(OUT, exist_ok=True)
V = pd.read_csv(seldir + "/checks/verdicts.csv"); U = V[V.outcome.str.contains("unclassified")].reset_index(drop=True)
TABLES = {"SDSS DR16 (V/154)": ("V/154/sdss16", "RA_ICRS,DE_ICRS,class,zsp,e_zsp,spCl,subCl", "zsp"),
          "2dFGRS (VII/250)": ("VII/250/2dfgrs", "RAJ2000,DEJ2000,z,q_z", "z"),
          "6dFGS (VII/259)": ("VII/259/6dfgs", "RAJ2000,DEJ2000,cz,q_cz", "cz"),
          "GAMA DR4 (J/MNRAS/513/439)": ("J/MNRAS/513/439", "*", None), "GAMA DR3 (J/MNRAS/474/3875)": ("J/MNRAS/474/3875", "*", None)}


def blocks(txt):
    """VizieR TSV answer -> list of (table name, DataFrame); an answer may hold several tables."""
    out = []; name = None; lines = []
    def close():
        if name is not None and len(lines) >= 3:
            hdr = lines[0].split("\t"); rows = [l.split("\t") for l in lines[3:] if l.strip()]
            out.append((name, pd.DataFrame([r for r in rows if len(r) == len(hdr)], columns=hdr)))
    for l in txt.split("\n"):
        if l.startswith("#Name:") or l.startswith("#Table"):
            close(); name = l.split(":", 1)[1].strip() if ":" in l else l; lines = []
        elif l.startswith("#") or (not l.strip() and not lines):
            continue
        elif not l.strip():
            close(); name_keep = name; lines = []; name = None if False else name_keep
        else:
            lines.append(l)
    close()
    return out


def ask(src, cols, ra, dec, rad_arcmin):
    q = "-source=%s&-out.max=20000&-out=%s&-out.add=_RAJ,_DEJ&-c=%.6f%+.6f&-c.rm=%.3f&-c.eq=J2000" % (src, cols, ra, dec, rad_arcmin)
    err = None
    for host in catq.VIZ:
        try:
            r = session().get(host + "?" + q, timeout=120)
            if r.status_code == 200 and r.text.lstrip().startswith("#") and "#INFO\tError=" not in r.text:
                catq.log(host.split("/")[2], src, "cone %.5f %.5f %.1f arcmin" % (ra, dec, rad_arcmin), 200, len(r.text))
                return blocks(r.text)
            err = "HTTP %d" % r.status_code
        except Exception as e:
            err = repr(e)[:100]
        catq.log(host.split("/")[2], src, "cone %.5f %.5f" % (ra, dec), err, -1)
    return None


def assign(ra, dec, r):
    d1 = float(sep_arcsec(ra, dec, r.ra1, r.dec1)); d2 = float(sep_arcsec(ra, dec, r.ra2, r.dec2))
    return ("primary" if d1 <= 0.5 and d1 < d2 else "companion" if d2 <= 0.5 and d2 < d1 else ""), d1, d2


red = []; cov = []; gaia = []
# control of the VizieR queries: objects with a known spectrum must come back (a DR16Q parent for SDSS; the nearest table row otherwise is shown by the coverage counts)
P = pd.read_csv(WORK + "/parents.csv", low_memory=False); ctl = P[P.cats.astype(str).str.contains("dr16q") & (P.z > 0)].iloc[0]
b = ask("V/154/sdss16", TABLES["SDSS DR16 (V/154)"][1], ctl.ra, ctl.dec, 0.05)
ok = False
if b:
    for nm, t in b:
        z = pd.to_numeric(t.get("zsp"), errors="coerce") if "zsp" in t else pd.Series(dtype=float)
        ok |= bool((np.abs(z - ctl.z) < 0.01 * (1 + ctl.z)).any())
print("control: SDSS DR16 spectrum of the DR16Q parent %s (z = %.3f) returned: %s" % (ctl.pid, ctl.z, ok), flush=True)
cov.append(dict(tag="CONTROL " + ctl.pid, table="SDSS DR16 (V/154)", answered=b is not None, rows_3arcmin=np.nan, rows_with_redshift=np.nan, note="known spectrum returned: %s" % ok))
# the other tables: a cone inside each survey's footprint must return rows, otherwise "no row" below would prove nothing
for name, ra0, de0, rad in (("2dFGRS (VII/250)", 180.0, -2.0, 10.0), ("6dFGS (VII/259)", 50.67, -37.21, 6.0), ("GAMA DR4 (J/MNRAS/513/439)", 180.0, 0.0, 5.0), ("GAMA DR3 (J/MNRAS/474/3875)", 180.0, 0.0, 5.0)):
    b = ask(TABLES[name][0], TABLES[name][1], ra0, de0, rad); nrow = sum(len(t) for nm, t in b) if b else 0
    print("control: %s, %.0f arcmin around %.2f %+.2f (inside the survey): %d rows" % (name, rad, ra0, de0, nrow), flush=True)
    cov.append(dict(tag="CONTROL %.2f %+.2f" % (ra0, de0), table=name, answered=b is not None, rows_3arcmin=np.nan, rows_with_redshift=np.nan, note="rows returned inside the survey footprint: %d" % nrow))
for r in U.itertuples():
    ram, dem = (r.ra1 + r.ra2) / 2, (r.dec1 + r.dec2) / 2
    # DESI DR1, local footprint table
    fn = WORK + "/cat/%s_desi.csv" % r.field
    if os.path.exists(fn) and os.path.getsize(fn) > 10:
        d = pd.read_csv(fn, low_memory=False); s = sep_arcsec(d.RAICRS.values, d.DEICRS.values, ram, dem)
        cov.append(dict(tag=r.tag, table="DESI DR1 (V/161)", answered=True, rows_3arcmin=int((s <= 180).sum()), rows_with_redshift=int(((s <= 180) & (d.ZWARN == 0)).sum()), note="footprint table"))
        for q in d[s <= 6].itertuples():
            who, d1, d2 = assign(q.RAICRS, q.DEICRS, r)
            red.append(dict(tag=r.tag, table="DESI DR1 (V/161)", ra=q.RAICRS, dec=q.DEICRS, d_primary=d1, d_companion=d2, component=who, z=q.z, cls="%s %s" % (q.OType, q.SubType if q.SubType == q.SubType else ""), flag="ZWARN=%s" % q.ZWARN))
    else:
        cov.append(dict(tag=r.tag, table="DESI DR1 (V/161)", answered=True, rows_3arcmin=0, rows_with_redshift=0, note="no DESI DR1 row in the field"))
    for name, (src, cols, zc) in TABLES.items():
        b = ask(src, cols, ram, dem, 3.0)
        if b is None:
            cov.append(dict(tag=r.tag, table=name, answered=False, rows_3arcmin=np.nan, rows_with_redshift=np.nan, note="NOT CHECKED: no answer")); continue
        n3 = 0; nz = 0
        for nm, t in b:
            if "_RAJ2000" not in t or not len(t): continue
            ra = pd.to_numeric(t["_RAJ2000"], errors="coerce").values; de = pd.to_numeric(t["_DEJ2000"], errors="coerce").values
            zcol = zc if zc in t else next((c for c in t.columns if c.lower() in ("z", "zsp", "zhelio", "z_helio", "zcmb", "cz", "znq", "z_tonry")), None)
            zz = pd.to_numeric(t[zcol], errors="coerce").values if zcol else np.full(len(t), np.nan)
            if zcol == "cz": zz = zz / 299792.458
            n3 += len(t); nz += int(np.isfinite(zz).sum())
            s = sep_arcsec(ra, de, ram, dem)
            for k in np.nonzero((s <= 6) & np.isfinite(zz))[0]:
                who, d1, d2 = assign(ra[k], de[k], r)
                red.append(dict(tag=r.tag, table=name + " " + nm, ra=ra[k], dec=de[k], d_primary=d1, d_companion=d2, component=who, z=float(zz[k]),
                                cls=" ".join(str(t[c].values[k]) for c in ("class", "spCl", "subCl") if c in t), flag=" ".join("%s=%s" % (c, t[c].values[k]) for c in ("q_z", "q_cz", "nQ") if c in t)))
        cov.append(dict(tag=r.tag, table=name, answered=True, rows_3arcmin=n3, rows_with_redshift=nz, note=""))
    # Gaia DR3 at the companion (positions moved to 2026.85)
    fn = WORK + "/cat/%s_gaia.csv" % r.field
    g = dict(tag=r.tag, gaia_at_companion=False)
    if os.path.exists(fn) and os.path.getsize(fn) > 10:
        ga = pd.read_csv(fn, low_memory=False); dt = 2026.85 - 2016.0
        gra = ga.RA_ICRS + (ga.pmRA.fillna(0) * dt / 3.6e6) / np.cos(np.radians(ga.DE_ICRS)); gde = ga.DE_ICRS + ga.pmDE.fillna(0) * dt / 3.6e6
        s2 = sep_arcsec(gra.values, gde.values, r.ra2, r.dec2); s1 = sep_arcsec(gra.values, gde.values, r.ra1, r.dec1)
        k = int(np.argmin(s2)); g["nearest_gaia_to_companion_arcsec"] = float(s2[k]); g["gaia_sources_within_6arcsec"] = int((s1 <= 6).sum())
        if s2[k] <= 0.25 and s2[k] < s1[k]:
            q = ga.iloc[k]; g.update(gaia_at_companion=True, source=str(q.Source), G=float(q.Gmag), pm_sigma=float(np.hypot(q.pmRA / q.e_pmRA, q.pmDE / q.e_pmDE)), plx_sigma=float(q.Plx / q.e_Plx))
    gaia.append(g)
    print(r.tag, "done", flush=True)
R = pd.DataFrame(red, columns=["tag", "table", "ra", "dec", "d_primary", "d_companion", "component", "z", "cls", "flag"]); R.to_csv(OUT + "/redshifts.csv", index=False)
CV = pd.DataFrame(cov); CV.to_csv(OUT + "/coverage.csv", index=False); G = pd.DataFrame(gaia); G.to_csv(OUT + "/gaia.csv", index=False)
# summary per companion, with the SIMBAD/NED answers already in the published table
rows = []
for r in U.itertuples():
    x = R[R.tag == r.tag]; g = G[G.tag == r.tag].iloc[0]
    rows.append(dict(tag=r.tag, field=r.field, sep=r.sep, z_parent=r.z_parent,
                     redshift_at_companion="; ".join("%s z=%.4f %s %s" % (q.table, q.z, q.cls, q.flag) for q in x[x.component == "companion"].itertuples()),
                     redshift_at_primary="; ".join("%s z=%.4f %s %s" % (q.table, q.z, q.cls, q.flag) for q in x[x.component == "primary"].itertuples()),
                     other_redshifts_within_6arcsec=int((x.component == "").sum()), simbad_at_companion=r.simbad_at2 if "simbad_at2" in U else "", ned_at_companion=r.ned_at2 if "ned_at2" in U else "",
                     z_lit_companion=r.z_lit2 if "z_lit2" in U else np.nan, gaia_at_companion=bool(g.gaia_at_companion), gaia_G=g.get("G", np.nan), gaia_pm_sigma=g.get("pm_sigma", np.nan), gaia_plx_sigma=g.get("plx_sigma", np.nan),
                     nearest_gaia_to_companion_arcsec=g.get("nearest_gaia_to_companion_arcsec", np.nan)))
S = pd.DataFrame(rows); S.to_csv(OUT + "/summary.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print(S.to_string(index=False))
print(CV.groupby("table").agg(asked=("tag", "size"), answered=("answered", "sum"), with_rows_in_3arcmin=("rows_3arcmin", lambda s: int((s > 0).sum())), with_redshifts_in_3arcmin=("rows_with_redshift", lambda s: int((s > 0).sum()))).to_string())
