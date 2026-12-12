#!/usr/bin/env python
"""Known-object checks for the flare candidates, each query path with a positive control.

Sources: SIMBAD (TAP cone), AAVSO VSX (VizieR B/vsx/vsx), Gaia DR3 main table and variability summary (VizieR
I/355), X-ray catalogues (VizieR: 4XMM, Chandra CSC 2, eROSITA eRASS1 main, 2RXS, Swift 2SXPS), the local copies of
OGLE / MACHO / EROS-2 / VSX / Gaia-variable lists assembled by the LMC variable-star search, the published Roman LMC
periodic-variable catalogue, the M13 variable lists, the Transient Name Server through the Fink mirror, and the
Skydex index.  A failed query is recorded as FAILED / NOT CHECKED, never as "no match".

Usage: 08_known.py <candidates.csv> <outdir>      (CSV needs name, ra, dec, ds)
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, io, json, subprocess, datetime, glob, time
import numpy as np, pandas as pd, requests
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
HDR = {"User-Agent": "python-requests"}
now = lambda: datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")
# CDS first; if it does not answer, its public mirror at CfA (same VizieR ASU protocol, same SIMBAD TAP service)
HOSTS = [("vizier.cds.unistra.fr", "simbad.cds.unistra.fr"), ("vizier.cfa.harvard.edu", "simbad.cfa.harvard.edu"), ("vizier.idia.ac.za", "simbad.cfa.harvard.edu")]
VHOST = SHOST = None


def pick_hosts():
    """Choose the first host pair that answers a trivial query; called once."""
    global VHOST, SHOST
    for v, s in HOSTS:
        try:
            r = requests.get(f"https://{v}/viz-bin/asu-tsv", params={"-source": "B/vsx/vsx", "-c": "79.3004608 -69.5743103", "-c.rs": "3", "-out.max": "2"}, headers=HDR, timeout=40)
            if r.status_code == 200 and "#Name: B/vsx" in r.text and VHOST is None: VHOST = v
        except Exception:      # noqa
            pass
        try:
            r = requests.post(f"https://{s}/simbad/sim-tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY="SELECT TOP 1 main_id FROM basic"), headers=HDR, timeout=40)
            if r.status_code == 200 and r.text.startswith("main_id") and SHOST is None: SHOST = s
        except Exception:      # noqa
            pass
    return VHOST, SHOST


def sep_as(ra1, dec1, ra2, dec2):
    a1, d1, a2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    return np.degrees(2 * np.arcsin(np.sqrt(np.sin((d1 - d2) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((a1 - a2) / 2) ** 2))) * 3600


def simbad_cone(ra, dec, rad_as):
    if SHOST is None: return None, "FAILED: no SIMBAD host reachable"
    q = (f"SELECT main_id, otype, ra, dec, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.7f}, {dec:.7f})) * 3600 AS sep "
         f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {rad_as / 3600:.7f})) = 1 ORDER BY sep")
    last = "FAILED"
    for a in range(3):
        try:
            r = requests.post(f"https://{SHOST}/simbad/sim-tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), headers=HDR, timeout=90)
            if r.status_code == 200 and r.text.startswith("main_id"):
                return pd.read_csv(io.StringIO(r.text)), "OK"
            last = f"FAILED: HTTP {r.status_code}"
        except Exception as e:      # noqa
            last = f"FAILED: {e!r}"[:150]
        time.sleep(2 * (a + 1))
    return None, last


def viz_cone(table, ra, dec, rad_as, nmax=50):
    """VizieR ASU cone search -> (DataFrame with _r in arcsec, status).  A response without the table's #Name line is a failure."""
    if VHOST is None: return None, "FAILED: no VizieR host reachable"
    last = "FAILED"
    for a in range(3):
        try:
            r = requests.get(f"https://{VHOST}/viz-bin/asu-tsv", params={"-source": table, "-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": f"{rad_as:g}", "-out.max": str(nmax),
                                                                       "-out.add": "_r", "-sort": "_r"}, headers=HDR, timeout=90)
            if r.status_code != 200: last = f"FAILED: HTTP {r.status_code}"
            elif f"#Name: {table}" not in r.text: last = "FAILED: table not in response"
            else:
                L_ = [x for x in r.text.split("\n") if x and not x.startswith("#")]
                if len(L_) < 3: return pd.DataFrame(), "OK"
                cols = L_[0].split("\t"); rows = [x.split("\t") for x in L_[3:]]
                rows = [x for x in rows if len(x) == len(cols)]
                df = pd.DataFrame(rows, columns=cols).apply(lambda c: c.str.strip())
                for c in df.columns:
                    v = pd.to_numeric(df[c], errors="coerce")
                    if c != "Source" and v.notna().sum() == (df[c] != "").sum() and (df[c] != "").any(): df[c] = v
                return df, "OK"
        except Exception as e:      # noqa
            last = f"FAILED: {e!r}"[:150]
        time.sleep(2 * (a + 1))
    return None, last


XRAY = [("IX/69/xmm4d13s", "4XMM-DR13"), ("IX/70/csc21mas", "Chandra CSC 2.1"), ("J/A+A/682/A34/erass1-m", "eROSITA eRASS1 main"),
        ("J/A+A/588/A103/cat2rxs", "ROSAT 2RXS"), ("IX/58/2sxps", "Swift 2SXPS")]
VIZ = [("B/vsx/vsx", "AAVSO VSX", 5.0), ("I/355/gaiadr3", "Gaia DR3", 1.5), ("I/358/vclassre", "Gaia DR3 variability classifier", 1.5),
       ("I/358/varisum", "Gaia DR3 variability summary", 1.5)]
# positive controls: an object each path must return.  The RR Lyrae star is taken from the local VSX extract of the LMC field
# (Gaia DR3 4658159042153924992, type RRAB); LMC X-1 for the X-ray catalogues; the M13 centre for SIMBAD.
RRL = (79.3004608, -69.5743103)
CONTROLS = {"SIMBAD": ("M13 centre, 30 arcsec", 250.4218, 36.4599, 30.0), "AAVSO VSX": ("RRAB Gaia DR3 4658159042153924992", RRL[0], RRL[1], 5.0),
            "Gaia DR3": ("RRAB Gaia DR3 4658159042153924992", RRL[0], RRL[1], 1.5), "Gaia DR3 variability classifier": ("RRAB Gaia DR3 4658159042153924992", RRL[0], RRL[1], 1.5),
            "Gaia DR3 variability summary": ("RRAB Gaia DR3 4658159042153924992", RRL[0], RRL[1], 1.5),
            "4XMM-DR13": ("LMC X-1", 84.911, -69.743, 60.0), "Chandra CSC 2.1": ("LMC X-1", 84.911, -69.743, 60.0),
            "eROSITA eRASS1 main": ("LMC X-1", 84.911, -69.743, 60.0), "ROSAT 2RXS": ("2RXS J163902.5+354142 (near M13; LMC X-1 is not returned by this table)", 249.76081, 35.69511, 30.0), "Swift 2SXPS": ("LMC X-1", 84.911, -69.743, 60.0)}


def main():
    cands = pd.read_csv(sys.argv[1]); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
    if "--local-only" in sys.argv:          # redo only the TNS-mirror and Skydex-index checks (after an index refresh)
        local_checks(cands, out); print("local checks done"); return
    log = []; rows = []
    def rec(source, target, status, n, detail=""):
        log.append(dict(utc=now(), source=source, target=target, status=status, n=n, detail=detail[:300]))
        print(log[-1], flush=True)
    # ---- hosts and controls for the remote paths
    v, sh = pick_hosts(); rec("hosts", "VizieR host / SIMBAD host", "OK" if v and sh else "PARTIAL", 0, f"{v} / {sh}")
    lab, ra, dec, rad = CONTROLS["SIMBAD"]
    df, stt = simbad_cone(ra, dec, rad); rec("SIMBAD", "CONTROL " + lab, stt, -1 if df is None else len(df), "" if df is None else "; ".join(df.main_id.astype(str).head(3)))
    for tab, name, r in VIZ:
        lab, ra, dec, rad = CONTROLS[name]
        df, stt = viz_cone(tab, ra, dec, rad)
        rec(name, "CONTROL " + lab, stt, -1 if df is None else len(df), "" if df is None or not len(df) else str(df.iloc[0].to_dict())[:200])
    for tab, name in XRAY:
        lab, ra, dec, rad = CONTROLS[name]
        df, stt = viz_cone(tab, ra, dec, rad, nmax=5)
        rec(name, "CONTROL " + lab, stt, -1 if df is None else len(df), "" if df is None or not len(df) else str(df.iloc[0].to_dict())[:120])
    pd.DataFrame(log).to_csv(os.path.join(out, "known_query_log.csv"), index=False)
    if len(sys.argv) > 3 and sys.argv[3] == "--controls-only": return
    # ---- per candidate
    ext = pd.read_parquet(os.path.join(ROOT, "work", "lmcvar", "ext", "ext_all.parquet"))
    rl = []
    for f in sorted(glob.glob(os.path.join(ROOT, "work", "lmcvar", "catalogue", "periodic_*.csv")) + glob.glob(os.path.join(ROOT, "work", "lmcvar", "catalogue", "eclipse_events.csv"))):
        t = pd.read_csv(f, low_memory=False)
        if "ra" in t and "dec" in t: rl.append(t[["ra", "dec"]].assign(src=os.path.basename(f)))
    rl = pd.concat(rl, ignore_index=True) if rl else pd.DataFrame(columns=["ra", "dec", "src"])
    m13k = pd.read_csv(os.path.join(ROOT, "work", "m13", "ext", "known_all.csv")) if os.path.exists(os.path.join(ROOT, "work", "m13", "ext", "known_all.csv")) else None
    for _, c in cands.iterrows():
        r = dict(name=c["name"], ra=c.ra, dec=c.dec)
        df, stt = simbad_cone(c.ra, c.dec, 30.0)
        rec("SIMBAD", c["name"], stt, -1 if df is None else len(df))
        if df is None: r["simbad"] = "NOT CHECKED: " + stt
        else:
            near = df[df.sep <= 5]
            r["simbad"] = "none within 5 arcsec" if not len(near) else "; ".join(f"{a} ({b}, {s:.1f} arcsec)" for a, b, s in zip(near.main_id, near.otype, near.sep))
            r["simbad_30"] = "; ".join(f"{a} ({b}, {s:.1f})" for a, b, s in zip(df.main_id, df.otype, df.sep)) if len(df) else "none"
        for tab, name, rad in VIZ:
            rc, dc = "RA_ICRS", "DE_ICRS"
            df, stt = viz_cone(tab, c.ra, c.dec, rad)
            rec(name, c["name"], stt, -1 if df is None else len(df))
            key = name.lower().replace(" ", "_")
            if df is None: r[key] = "NOT CHECKED: " + stt
            elif not len(df): r[key] = f"none within {rad:g} arcsec"
            else:
                d0 = df.iloc[0]
                if name == "Gaia DR3":
                    for k_ in ("Gmag", "BP-RP", "Plx", "e_Plx", "pmRA", "e_pmRA", "pmDE", "e_pmDE", "RUWE", rc, dc):
                        if k_ in df: df[k_] = pd.to_numeric(df[k_], errors="coerce")
                    s = sep_as(c.ra, c.dec, df[rc].values, df[dc].values); j = int(np.argmin(s)); d0 = df.iloc[j]
                    r[key] = f"{d0.get('Source', d0.get('DR3Name', ''))} sep {s[j]:.2f} G {d0.get('Gmag', np.nan):.2f} BP-RP {d0.get('BP-RP', np.nan):.2f} plx {d0.get('Plx', np.nan):.3f}+-{d0.get('e_Plx', np.nan):.3f} pm {d0.get('pmRA', np.nan):.2f},{d0.get('pmDE', np.nan):.2f} var {d0.get('VarFlag', '')}"
                    for k_, v_ in (("gaia_source", d0.get("Source", "")), ("gaia_G", d0.get("Gmag", np.nan)), ("gaia_bprp", d0.get("BP-RP", np.nan)), ("gaia_plx", d0.get("Plx", np.nan)), ("gaia_eplx", d0.get("e_Plx", np.nan)),
                                   ("gaia_pmra", d0.get("pmRA", np.nan)), ("gaia_epmra", d0.get("e_pmRA", np.nan)), ("gaia_pmdec", d0.get("pmDE", np.nan)), ("gaia_epmdec", d0.get("e_pmDE", np.nan)), ("gaia_ruwe", d0.get("RUWE", np.nan)), ("gaia_sep", s[j])):
                        r[k_] = v_
                else:
                    r[key] = str({k: d0[k] for k in list(df.columns)[:8]})[:250]
        xs = []
        for tab, name in XRAY:
            df, stt = viz_cone(tab, c.ra, c.dec, 15.0, nmax=5)
            rec(name, c["name"], stt, -1 if df is None else len(df))
            xs.append(f"{name}: " + ("NOT CHECKED (" + stt + ")" if df is None else ("none within 15 arcsec" if not len(df) else f"{len(df)} source(s) within 15 arcsec")))
        r["xray"] = "; ".join(xs)
        # local lists
        if c.ds == "lmc":
            s = sep_as(c.ra, c.dec, ext.ra.values, ext.dec.values); m = s <= 1.5
            r["local_variable_lists"] = "none within 1.5 arcsec (OGLE-III/IV, MACHO, EROS-2, VSX, Gaia DR3 variables, SIMBAD, VMC lists)" if not m.any() else "; ".join(f"{a}:{b} {v} P={p} ({q:.2f} arcsec)" for a, b, v, p, q in zip(ext.cat[m], ext.name[m] if "name" in ext else ext.index[m], ext.vtype[m], ext.period[m], s[m]))
            s = sep_as(c.ra, c.dec, rl.ra.values, rl.dec.values); m = s <= 1.0
            r["roman_lmc_variable_catalogue"] = "not in it (1 arcsec)" if not m.any() else "; ".join(f"{a} ({q:.2f} arcsec)" for a, q in zip(rl.src[m], s[m]))
        elif c.ds == "m13" and m13k is not None:
            rc_ = [k for k in m13k.columns if k.lower() in ("ra", "ra_deg")][0]; dc_ = [k for k in m13k.columns if k.lower() in ("dec", "dec_deg")][0]
            s = sep_as(c.ra, c.dec, m13k[rc_].values, m13k[dc_].values); m = s <= 1.5
            r["local_variable_lists"] = "none within 1.5 arcsec (M13 lists: Clement catalogue, Gaia DR3 variables)" if not m.any() else str(m13k[m].iloc[0].to_dict())[:250]
        rows.append(r)
        pd.DataFrame(rows).to_csv(os.path.join(out, "known_matches.csv"), index=False)
    pd.DataFrame(log).to_csv(os.path.join(out, "known_query_log.csv"), index=False)
    local_checks(cands, out)
    print("done")


def local_checks(cands, out):
    """TNS mirror and Skydex index (project tools, run from the project root); no outside service is contacted here
    beyond what tns_mirror.py itself does when its files are old."""
    tmp = os.path.join(out, "known_positions.csv"); cands[["name", "ra", "dec"]].to_csv(tmp, index=False)
    py = os.path.join(ROOT, ".venv", "bin", "python")
    with open(os.path.join(out, "tns_mirror_check.txt"), "w") as f:
        f.write(f"# run {now()}\n# control:\n")
        f.write(subprocess.run([py, "code/skydex/tns_mirror.py", "cone", "263.03981", "73.05540", "10"], cwd=ROOT, capture_output=True, text=True).stdout)
        f.write("# candidates (30 arcsec):\n")
        f.write(subprocess.run([py, "code/skydex/tns_mirror.py", "csv", tmp, "ra", "dec", "name", "30"], cwd=ROOT, capture_output=True, text=True).stdout)
    with open(os.path.join(out, "skydex_index_check.txt"), "w") as f:
        f.write(f"# run {now()}\n# control (a published entry of ours, wfi04 46793):\n")
        f.write(subprocess.run([py, "code/skydex/match.py", "80.61218", "-69.34243", "5"], cwd=ROOT, capture_output=True, text=True).stdout)
        f.write("# candidates (30 arcsec):\n")
        f.write(subprocess.run([py, "code/skydex/match.py", "--csv", tmp, "--id-col", "name", "--radius", "30"], cwd=ROOT, capture_output=True, text=True).stdout)


if __name__ == "__main__":
    main()
