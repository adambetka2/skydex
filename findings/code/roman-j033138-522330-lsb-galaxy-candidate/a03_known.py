"""Known-object lists for each search field: cone queries of published dwarf / LSB / nearby-galaxy catalogues on the CfA
VizieR mirror, SIMBAD (TAP) and NED (TAP). Each VizieR catalogue is first tested with a control (first rows read without
a position, then one of them re-found with a 5 arcsec cone); a failed control is written as NOT CHECKED.
Output: work/dwarfgal/known/<field>_known.csv, known_queries.log.   usage: a03_known.py [field ...]"""
import os, sys, io, re, time, datetime, requests, numpy as np, pandas as pd
UA = {"User-Agent": "python-requests"}; O = "work/dwarfgal/known"; os.makedirs(O, exist_ok=True)
FIELDS = {"FornaxA": (50.66, -37.26, 0.85), "N1433": (55.56, -47.36, 0.85), "N300": (13.70, -37.72, 0.85), "C1061": (52.66, -52.59, 0.85), "COSMOS": (150.22, 2.23, 0.75), "C1062": (58.83, -49.33, 0.9),
          "N300d": (13.70, -37.72, 0.85), "N7145": (328.68, -48.00, 0.85), "P14125": (59.13, -49.27, 0.85), "N3213": (155.43, 19.31, 0.85), "P54545": (228.70, 39.69, 0.85)}
CATS = {"J/AJ/167/31/tablea1": "50 Mpc Galaxy Catalog (Ohlson+ 2024)", "J/AJ/145/101/catalog": "Updated Nearby Galaxy Catalog (Karachentsev+ 2013)",
        "J/A+A/620/A165": "FDS dwarf galaxy catalogue (Venhola+ 2018)", "J/A+A/608/A142": "FDS LSB galaxies (Venhola+ 2017)", "J/A+A/662/A43": "FDS LSB extension (Venhola+ 2022)", "J/A+A/647/A100": "FDS dwarfs photometry (Su+ 2021)",
        "VII/180": "Fornax Cluster Catalog and groups (Ferguson 1989/1990)", "J/ApJ/855/142": "NGFS dwarfs (Eigenthaler+ 2018)", "J/ApJ/859/52": "NGFS outer dwarfs (Ordenes-Briceno+ 2018)",
        "J/ApJS/252/18": "DES Y3 LSB galaxies (Tanoglidis+ 2021)", "J/ApJS/267/27": "SMUDGes V (Zaritsky+ 2023)", "J/ApJS/257/60": "SMUDGes III (Zaritsky+ 2021)", "J/ApJS/261/11": "SMUDGes IV (Zaritsky+ 2022)",
        "J/ApJ/933/47": "ELVES (Carlsten+ 2022)", "J/MNRAS/506/5494": "MATLAS dwarfs (Poulain+ 2021)", "J/AJ/127/2031": "Catalog of Neighboring Galaxies (Karachentsev+ 2004)"}
BASE = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
def log(s): open(O + "/known_queries.log", "a").write(datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds") + " | " + s + "\n")
def viz(params):
    url = BASE + "?" + "&".join("%s=%s" % (k, str(v).replace("+", "%2B").replace(" ", "+")) for k, v in params.items()); t0 = time.time()
    try: r = requests.get(url, headers=UA, timeout=120); st = r.status_code; tx = r.text
    except Exception as e: st = "EXC " + type(e).__name__; tx = ""
    log("VizieR CfA | %s | %s | HTTP %s | %d bytes | %.1f s" % (params.get("-source"), params.get("-c", "first rows"), st, len(tx), time.time() - t0)); return st, tx
def tables(tx):
    """split an asu-tsv answer into tables -> list of (table name, DataFrame)"""
    out = []; name = None; block = []
    for l in tx.splitlines() + ["#END"]:
        if l.startswith("#Name:") or l == "#END":
            if block and name:
                b = [x for x in block if x and not x.startswith("#")]
                if len(b) > 3:
                    h = b[0].split("\t"); rows = [x.split("\t") for x in b[3:]]; rows = [x for x in rows if len(x) == len(h)]
                    if rows: out.append((name, pd.DataFrame(rows, columns=h)))
            name = l[6:].strip(); block = []
        else: block.append(l)
    return out
def tap(url, q):
    t0 = time.time()
    try: r = requests.post(url, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), headers=UA, timeout=180); st = r.status_code; tx = r.text
    except Exception as e: st = "EXC " + type(e).__name__; tx = ""
    log("TAP %s | %s | HTTP %s | %d bytes | %.1f s" % (url, q[:150].replace("\n", " "), st, len(tx), time.time() - t0))
    if st != 200 or tx.lstrip().startswith("<"): return None
    try: return pd.read_csv(io.StringIO(tx))
    except Exception: return None
if __name__ == "__main__":
    fields = sys.argv[1:] or list(FIELDS); ctrl = {}
    for cat, desc in CATS.items():
        st, tx = viz({"-source": cat, "-out.max": "3", "-out.add": "_RAJ,_DEJ"}); T = tables(tx); ok = False; note = "control failed (HTTP %s, no rows)" % st
        for nm, d in T:
            if "_RAJ2000" in d.columns:
                try: ra, de = float(d._RAJ2000.iloc[0]), float(d._DEJ2000.iloc[0])
                except Exception: continue
                st2, tx2 = viz({"-source": nm, "-c": "%.6f %+.6f" % (ra, de), "-c.rs": "5", "-out.max": "5", "-out.add": "_RAJ,_DEJ"}); ok = any(len(d2) > 0 for _, d2 in tables(tx2)); note = "control ok (%s row re-found in 5 arcsec cone)" % nm if ok else "control cone returned nothing"
                break
        ctrl[cat] = (ok, note); print(cat, "|", desc, "|", note, flush=True)
    # SIMBAD and NED controls: NGC 1316 must be returned
    SIMURL = None
    for u in ("https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.harvard.edu/simbad/sim-tap/sync"):
        s = tap(u, "SELECT main_id, ra, dec, otype FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 50.6738, -37.2082, 0.01)) = 1")
        if s is not None and s.main_id.astype(str).str.contains("NGC  1316|NGC 1316").any(): SIMURL = u; break
    sim_ok = SIMURL is not None; print("SIMBAD control (NGC 1316):", "ok" if sim_ok else "FAILED", flush=True)
    n = tap("https://ned.ipac.caltech.edu/tap/sync", "SELECT prefname, ra, dec, prefphytype, z FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000', ra, dec), CIRCLE('J2000', 50.6738, -37.2082, 0.01)) = 1")
    ned_ok = n is not None and n.prefname.astype(str).str.contains("NGC 1316").any(); print("NED control (NGC 1316):", "ok" if ned_ok else "FAILED", flush=True)
    summ = []
    for f in fields:
        ra0, de0, rad = FIELDS[f]; rows = []
        for cat, desc in CATS.items():
            ok, note = ctrl[cat]
            if not ok: summ.append(dict(field=f, source=desc, status="NOT CHECKED: " + note, n=np.nan)); continue
            st, tx = viz({"-source": cat, "-c": "%.5f %+.5f" % (ra0, de0), "-c.rd": "%.3f" % rad, "-out.max": "5000", "-out.all": "", "-out.add": "_RAJ,_DEJ"}); nrow = 0
            for nm, d in tables(tx):
                if "_RAJ2000" not in d.columns: continue
                d = d.loc[:, ~d.columns.duplicated()]
                for r in d.to_dict("records"):
                    try: ra, de = float(r["_RAJ2000"]), float(r["_DEJ2000"])
                    except Exception: continue
                    ident = next((str(r[k]).strip() for k in ("Name", "FDSDC", "ID", "SMDG", "Seq", "FCC", "Target", "Galaxy", "recno") if k in r and str(r[k]).strip()), "")
                    rows.append(dict(field=f, source=desc, table=nm, name=ident, ra=ra, dec=de, info="; ".join("%s=%s" % (k, str(v).strip()) for k, v in r.items() if k not in ("_RAJ2000", "_DEJ2000") and str(v).strip())[:600])); nrow += 1
            summ.append(dict(field=f, source=desc, status="checked (%s; HTTP %s)" % (note, st), n=nrow))
        if sim_ok:
            s = tap(SIMURL, "SELECT main_id, ra, dec, otype, galdim_majaxis FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', %.5f, %.5f, %.3f)) = 1 AND (otype = 'G..' OR otype IN ('G','LSB','GiG','GiC','GiP','BiC','IG','PaG','H2G','bCG','SBG','EmG','AGN','Sy1','Sy2','SyG','LIN','rG','PoG','GrG','ClG','CGG','HI','UDG','dG'))" % (ra0, de0, rad))
            if s is not None:
                for r in s.itertuples(): rows.append(dict(field=f, source="SIMBAD", table="basic", name=str(r.main_id), ra=r.ra, dec=r.dec, info="otype=%s; majaxis=%s" % (r.otype, r.galdim_majaxis)))
                summ.append(dict(field=f, source="SIMBAD (TAP, galaxy-type objects)", status="checked (control NGC 1316 ok)", n=len(s)))
            else: summ.append(dict(field=f, source="SIMBAD", status="NOT CHECKED: field query failed", n=np.nan))
        else: summ.append(dict(field=f, source="SIMBAD", status="NOT CHECKED: control failed", n=np.nan))
        if ned_ok:
            n = tap("https://ned.ipac.caltech.edu/tap/sync", "SELECT prefname, ra, dec, prefphytype, z FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000', ra, dec), CIRCLE('J2000', %.5f, %.5f, %.3f)) = 1 AND prefphytype IN ('G','GGroup','GPair','GTrpl','GClstr')" % (ra0, de0, rad))
            if n is not None:
                for r in n.itertuples(): rows.append(dict(field=f, source="NED", table="objdir", name=str(r.prefname), ra=r.ra, dec=r.dec, info="type=%s; z=%s" % (r.prefphytype, r.z)))
                summ.append(dict(field=f, source="NED (TAP objdir, galaxy types)", status="checked (control NGC 1316 ok)", n=len(n)))
            else: summ.append(dict(field=f, source="NED", status="NOT CHECKED: field query failed", n=np.nan))
        else: summ.append(dict(field=f, source="NED", status="NOT CHECKED: control failed", n=np.nan))
        K = pd.DataFrame(rows); K.to_csv(O + "/%s_known.csv" % f, index=False); print(f, "known rows", len(K), flush=True)
    S = pd.DataFrame(summ); S["date_utc"] = datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds")
    old = pd.read_csv(O + "/known_summary.csv") if os.path.exists(O + "/known_summary.csv") else None
    if old is not None: S = pd.concat([old[~old.field.isin(fields)], S])
    S.to_csv(O + "/known_summary.csv", index=False); print(S.to_string(index=False))
