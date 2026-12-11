import csv
import datetime as dt
import io
import json
import math
import pathlib
import urllib.parse
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
UA = {"User-Agent": "kbonus-known-check/1.0"}
RADIUS = 30.0


def get(url, timeout=90):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")


def tap(base, adql):
    return list(csv.DictReader(io.StringIO(get(base + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql})))))


def nasa(adql):
    return list(csv.DictReader(io.StringIO(get("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode({"query": adql, "format": "csv"})))))


def box(ra, de, cols, table, ra_col="ra", dec_col="dec"):
    w = RADIUS / 3600
    wr = w / math.cos(math.radians(de))
    rows = nasa(f"select {cols},{ra_col},{dec_col} from {table} where {ra_col} between {ra - wr} and {ra + wr} and {dec_col} between {de - w} and {de + w}")
    return [r for r in rows if sep(ra, de, float(r[ra_col]), float(r[dec_col])) < RADIUS]


def sep(ra1, de1, ra2, de2):
    r = math.radians
    c = math.sin(r(de1)) * math.sin(r(de2)) + math.cos(r(de1)) * math.cos(r(de2)) * math.cos(r(ra1 - ra2))
    return math.degrees(math.acos(max(-1.0, min(1.0, c)))) * 3600


def main():
    planets = list(csv.DictReader(open(HERE / "catalog.csv")))
    hosts = {}
    for p in planets:
        hosts.setdefault(p["gaia_dr3"], p["kic"])
    ids = ",".join(hosts)
    gaia = tap("https://gea.esac.esa.int/tap-server/tap/sync?",
               f"SELECT source_id, ra, dec, phot_g_mean_mag, parallax, ruwe FROM gaiadr3.gaia_source WHERE source_id IN ({ids})")
    simbad = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?"
    toi = list(csv.DictReader(io.StringIO(get("https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"))))
    ctoi = list(csv.DictReader(io.StringIO(get("https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"))))
    out = {"date_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%MZ"), "radius_arcsec": RADIUS,
           "exofop_rows": {"toi": len(toi), "ctoi": len(ctoi)}, "hosts": []}
    def check(label, kic, ra, de):
        cone = f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{RADIUS / 3600}))=1"
        h = {"id": label, "kic": kic, "ra_deg": ra, "dec_deg": de}
        h["nasa_ps"] = sorted({r["pl_name"] for r in box(ra, de, "pl_name", "ps")})
        h["nasa_koi_cumulative"] = [r["kepoi_name"] + " " + r["koi_disposition"] for r in box(ra, de, "kepoi_name,koi_disposition", "cumulative")]
        h["nasa_koi_cumulative_kepid"] = [r["kepoi_name"] for r in nasa(f"select kepoi_name from cumulative where kepid = {kic}")] if kic else []
        h["nasa_dr25_tce_kepid"] = len(nasa(f"select kepid from q1_q17_dr25_tce where kepid = {kic}")) if kic else 0
        h["nasa_toi"] = [r["toi"] for r in box(ra, de, "toi", "toi")]
        h["exofop_toi"] = [r["TOI"] for r in toi if r.get("RA") and sep(ra, de, *radec(r["RA"], r["Dec"])) < RADIUS]
        h["exofop_ctoi"] = [r["CTOI"] for r in ctoi if r.get("RA") and sep(ra, de, float(r["RA"]), float(r["Dec"])) < RADIUS]
        sim = tap(simbad, f"SELECT main_id, otype, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{de}))*3600 AS d FROM basic WHERE {cone} ORDER BY d")
        h["simbad"] = [f'{r["main_id"]} ({r["otype"]}, {float(r["d"]):.1f}")' for r in sim]
        return h

    for g in sorted(gaia, key=lambda g: list(hosts).index(g["source_id"])):
        h = check("Gaia DR3 " + g["source_id"], int(hosts[g["source_id"]]), float(g["ra"]), float(g["dec"]))
        h.update({"g_mag": float(g["phot_g_mean_mag"]), "parallax_mas": float(g["parallax"]), "ruwe": float(g["ruwe"])})
        out["hosts"].append(h)
    out["positive_controls"] = [check("Kepler-10", 11904151, 285.679422, 50.241306), check("TOI-700", 0, 97.096787, -65.579336)]
    json.dump(out, open(HERE / "known_check.json", "w"), indent=1)
    for h in out["hosts"] + out["positive_controls"]:
        print(h["kic"], h["nasa_ps"], h["nasa_koi_cumulative"], h["nasa_koi_cumulative_kepid"], h["nasa_dr25_tce_kepid"],
              h["nasa_toi"], h["exofop_toi"], h["exofop_ctoi"], h["simbad"])


def radec(ra, dec):
    if ":" not in str(ra):
        return float(ra), float(dec)
    a = [float(x) for x in ra.split(":")]
    d = [float(x) for x in dec.replace("+", "").split(":")]
    sign = -1 if dec.strip().startswith("-") else 1
    return 15 * (a[0] + a[1] / 60 + a[2] / 3600), sign * (abs(d[0]) + d[1] / 60 + d[2] / 3600)


if __name__ == "__main__":
    main()
