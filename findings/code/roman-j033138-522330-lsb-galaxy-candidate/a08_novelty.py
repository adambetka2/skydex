"""Channel A rule A10: is a detection already catalogued? For every row of an input table (id, ra, dec, radius_arcsec):
  1. the field's known-object list (a03_known.py: VizieR catalogues and NED galaxies, queried earlier with controls);
  2. a fresh NED cone (all object types), with a control cone on a known galaxy of the field;
  3. a fresh SIMBAD cone (all object types), with the same control; both mirrors are tried;
  4. a fresh VizieR (CfA mirror) cone in the dwarf / low-surface-brightness catalogues of a03_known.CATS;
  5. HyperLEDA (one attempt; this service has refused scripted requests);
  6. the Skydex index (code/skydex/match.py), with a control on an indexed position.
Nothing is uploaded: every request is a read-only cone search by position.
usage: a08_novelty.py <tag> <table.csv> <control_name> <control_ra> <control_dec>
outputs: work/dwarfgal/<tag>/novelty.csv (one row per candidate and source), novelty_status.txt"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[v] = "1"
import sys, io, time, datetime, subprocess, warnings, numpy as np, pandas as pd, requests, importlib
warnings.simplefilter("ignore"); sys.path.insert(0, "code/dwarfgal"); import dwlib
a03 = importlib.import_module("a03_known"); a01 = importlib.import_module("a01_hosts")
NED = "https://ned.ipac.caltech.edu/tap/sync"; SIM = ["https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.harvard.edu/simbad/sim-tap/sync"]
def now(): return datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds")
def ned(ra, de, r): return a03.tap(NED, "SELECT prefname, ra, dec, prefphytype, z FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000', ra, dec), CIRCLE('J2000', %.6f, %.6f, %.6f)) = 1" % (ra, de, r / 3600))
def simbad(url, ra, de, r): return a03.tap(url, "SELECT main_id, ra, dec, otype FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', %.6f, %.6f, %.6f)) = 1" % (ra, de, r / 3600))
if __name__ == "__main__":
    tag, tab, cname, cra, cde = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]); SUF = sys.argv[6] if len(sys.argv) > 6 else ""; W = dwlib.W + "/" + tag; C = pd.read_csv(tab); rows = []; status = []
    K = pd.read_csv("work/dwarfgal/known/%s_known.csv" % tag); status.append("known-object list of the field (a03_known.py, %d rows; controls in work/dwarfgal/known/known_summary.csv): checked" % len(K))
    # controls
    n = ned(cra, cde, 10); ned_ok = n is not None and len(n) > 0; status.append("NED TAP cone: %s (control %s: %s) %s" % ("checked" if ned_ok else "NOT CHECKED", cname, ("%d objects, nearest %s" % (len(n), n.prefname.iloc[0])) if ned_ok else "no answer", now()))
    simurl = None
    for u in SIM:
        s = simbad(u, cra, cde, 10)
        if s is not None and len(s) > 0: simurl = u; break
    status.append("SIMBAD TAP cone: %s (control %s: %s) %s" % ("checked via " + simurl if simurl else "NOT CHECKED, neither mirror answered", cname, ("%d objects, first %s" % (len(s), s.main_id.iloc[0])) if simurl else "no answer", now()))
    st, tx = a03.viz({"-source": "J/AJ/167/31/tablea1", "-c": "%.5f %+.5f" % (cra, cde), "-c.rs": "20", "-out.max": "5"}); viz_ok = st == 200 and len(a03.tables(tx)) > 0
    status.append("VizieR (CfA mirror) cone in %d dwarf/LSB catalogues: %s (control %s in the 50 Mpc Galaxy Catalog: %s) %s" % (len(a03.CATS), "checked" if viz_ok else "NOT CHECKED", cname, "found" if viz_ok else "not found", now()))
    try: r = requests.get("http://atlas.obs-hp.fr/hyperleda/fG.cgi", params={"n": "a000", "c": "o", "of": "1,leda,simbad", "nra": "l", "nakd": "1", "d": "objname,al2000,de2000", "sql": "objname='NGC1316'", "ob": "", "a": "csv[,]"}, headers=dwlib.UA, timeout=60); leda_ok = r.status_code == 200 and "NGC1316" in r.text.upper().replace(" ", ""); lst = r.status_code
    except Exception as e: leda_ok = False; lst = type(e).__name__
    status.append("HyperLEDA: %s (control query for NGC 1316 returned HTTP %s) %s" % ("reachable, control ok, but cone queries not implemented" if leda_ok else "NOT CHECKED, the service refused the scripted request", lst, now()))
    for c in C.itertuples():
        rad = float(max(10.0, getattr(c, "radius_arcsec", 10.0))); base = dict(id=c.id, ra=c.ra, dec=c.dec, radius_arcsec=rad)
        s = a01.sep(c.ra, c.dec, K.ra.values, K.dec.values) * 3600; m = s < rad
        rows.append(dict(base, source="field known list", n=int(m.sum()), matches=" | ".join("%s [%s] %.1f\"" % (a, b, d) for a, b, d in zip(K.name[m].astype(str), K.source[m], s[m]))[:600]))
        if ned_ok:
            n = ned(c.ra, c.dec, rad); rows.append(dict(base, source="NED", n=-1 if n is None else len(n), matches="" if n is None or not len(n) else " | ".join("%s (%s) %.1f\"" % (a, b, a01.sep(c.ra, c.dec, x, y) * 3600) for a, b, x, y in zip(n.prefname, n.prefphytype, n.ra, n.dec))[:600])); time.sleep(0.5)
        if simurl:
            q = simbad(simurl, c.ra, c.dec, rad); rows.append(dict(base, source="SIMBAD", n=-1 if q is None else len(q), matches="" if q is None or not len(q) else " | ".join("%s (%s)" % (a, b) for a, b in zip(q.main_id, q.otype))[:600])); time.sleep(0.5)
        if viz_ok:
            st, tx = a03.viz({"-source": ",".join(a03.CATS), "-c": "%.5f %+.5f" % (c.ra, c.dec), "-c.rs": "%.1f" % rad, "-out.max": "20"}); T = a03.tables(tx) if st == 200 else None
            rows.append(dict(base, source="VizieR dwarf/LSB catalogues", n=-1 if T is None else sum(len(d) for _, d in T), matches="" if not T else " | ".join("%s: %d" % (nm, len(d)) for nm, d in T)[:600])); time.sleep(0.5)
    R = pd.DataFrame(rows); R.to_csv(W + "/novelty" + SUF + ".csv", index=False)
    # Skydex index
    try:
        subprocess.run([sys.executable, "code/skydex/build_index.py"], capture_output=True, timeout=900); C[["id", "ra", "dec"]].to_csv(W + "/novelty_positions" + SUF + ".csv", index=False)
        o = subprocess.run([sys.executable, "code/skydex/match.py", "--csv", W + "/novelty_positions" + SUF + ".csv", "--id-col", "id", "--radius", "30", "--out", W + "/novelty_skydex" + SUF + ".csv"], capture_output=True, text=True, timeout=300).stdout
        P = pd.read_csv("work/skydex_index/positions.csv"); rc, dc = [c for c in P.columns if c.lower().startswith("ra")][0], [c for c in P.columns if c.lower().startswith("dec")][0]; ctl = subprocess.run([sys.executable, "code/skydex/match.py", "%.6f" % P[rc].iloc[0], "%.6f" % P[dc].iloc[0], "5"], capture_output=True, text=True, timeout=120).stdout
        status.append("Skydex index (%d positions, rebuilt now): checked, 30 arcsec; control on the first indexed position returned %d line(s); candidate matches: %s  %s" % (len(P), len(ctl.strip().splitlines()) - 1, " / ".join(o.strip().splitlines()[1:])[:400] or "none", now()))
    except Exception as e: status.append("Skydex index: NOT CHECKED (%r)" % e)
    open(W + "/novelty_status" + SUF + ".txt", "w").write("\n".join(status) + "\n"); print("\n".join(status)); print(R.groupby("source").n.apply(lambda v: "%d candidates, %d with a match, %d failed" % (len(v), (v > 0).sum(), (v < 0).sum())).to_string())
