"""Known-object check for the 2012 Kepler outburst position. Usage: python3 known_check.py [OUT.json]"""
import csv
import datetime as dt
import http.client
import io
import json
import re
import sys
import urllib.parse
import urllib.request

RA, DEC = 286.6322727523794, 38.675473574591045
UA = {"User-Agent": "known-check/1.0"}


def get(url, data=None, tries=4):
    body = urllib.parse.urlencode(data).encode() if data else None
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, body, UA), timeout=180) as r:
                return r.read().decode()
        except http.client.IncompleteRead:
            if i == tries - 1:
                raise


def run(name, fn):
    try:
        return {"source": name, "status": "ok", **fn()}
    except Exception as e:
        return {"source": name, "status": f"failed: {type(e).__name__}"}


def simbad():
    q = (f"SELECT main_id, otype, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{RA},{DEC}))*3600 AS sep "
         f"FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},60/3600.))=1 ORDER BY sep")
    rows = list(csv.DictReader(io.StringIO(get("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}))))
    return {"radius_arcsec": 60, "rows": [[r["main_id"], r["otype"], round(float(r["sep"]), 2)] for r in rows]}


def vizier(source, radius, columns=None, center=f"{RA} {DEC}"):
    q = {"-source": source, "-c": center, "-c.rs": radius, "-c.u": "arcsec", "-out.add": "_r", "-sort": "_r", "-out.max": 200}
    if columns:
        q["-out"] = columns
    text = get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q))
    if "#Table" not in text:
        raise RuntimeError("no table in response")
    lines = [l for l in text.splitlines() if l and not l.startswith("#")]
    return [[c.strip() for c in l.split("\t")][:3] for l in lines[3:]]


def vsx():
    return {"radius_arcsec": 120, "rows": vizier("B/vsx/vsx", 120, "_r,Name,Type")}


CATALOGUES = {
    "B/cb/cbdata": "Ritter & Kolb CV catalogue",
    "V/123A/cv": "Downes et al. CV catalogue",
    "I/358/vclassre": "Gaia DR3 variability classification",
    "J/MNRAS/508/3877/maincat": "Gentile Fusillo et al. 2021 Gaia EDR3 white dwarfs",
    "V/162/dr11cvl": "LAMOST DR11 CV list",
    "I/355/gaiadr3": "Gaia DR3",
}


def catalogues():
    control = {k: len(vizier(k, 10, "_r", "V585 Lyr")) for k in ("B/cb/cbdata", "V/123A/cv", "B/vsx/vsx")}
    return {"radius_arcsec": 5, "rows": {k: vizier(k, 5, "_r") for k in CATALOGUES}, "names": CATALOGUES, "control_v585_lyr_rows": control}


def openalex():
    out = {}
    for q in ["KIC 3529597", "KIC 3529599", "TYC 3120-527-1", "KIC 8462852"]:
        d = json.loads(get("https://api.openalex.org/works?" + urllib.parse.urlencode({"search": f'"{q}"', "per-page": 1})))
        out[q] = d["meta"]["count"]
    return {"works": out, "control": "KIC 8462852"}


def arxiv():
    out = {}
    for q in ["KIC 3529597", "KIC 3529599", "TYC 3120-527-1", "KIC 8462852"]:
        x = get("https://export.arxiv.org/api/query?" + urllib.parse.urlencode({"search_query": " AND ".join(f"all:{w}" for w in q.split()), "max_results": 1}))
        out[q] = int(re.search(r"totalResults>(\d+)<", x).group(1))
    return {"papers": out, "control": "KIC 8462852"}


def main():
    result = {
        "date_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "position_icrs_deg": [RA, DEC],
        "checks": [run("SIMBAD", simbad), run("VSX (VizieR B/vsx)", vsx), run("VizieR catalogues", catalogues),
                   run("OpenAlex", openalex), run("arXiv", arxiv)],
    }
    text = json.dumps(result, indent=1)
    if len(sys.argv) > 1:
        open(sys.argv[1], "w").write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
