"""Which star the dip sits on: the field-study pixel localization of each signal against every Gaia DR3 star nearby.

localization.csv holds each signal's PRF fit from the field study's localization stage (difference-image centre and its RA and Dec errors,
fitted jointly over the listed quarters). For every Gaia DR3 source within 15 arcsec of that centre this prints the
Mahalanobis distance sqrt((dRA cos Dec / sRA)^2 + (dDec / sDec)^2), the same statistic as the field study's "mahalanobis", and
the same distance with the errors scaled by sqrt(chi2 / dof) of the fit.

Usage: python3 localization.py
Needs only the standard library. Writes localization.json next to this file.
"""
import csv
import json
import math
import pathlib
import urllib.parse
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
UA = {"User-Agent": "kbonus-known-check/1.0"}


def gaia_near(ra, de, radius=15):
    q = {"-source": "I/355/gaiadr3", "-c": f"{ra} {de:+}", "-c.rs": radius, "-out": "Source,RA_ICRS,DE_ICRS,Gmag",
         "-out.max": 200}
    text = urllib.request.urlopen(urllib.request.Request(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q), headers=UA), timeout=180).read().decode()
    rows = [l.split("\t") for l in text.splitlines() if l and not l.startswith("#")][3:]
    return [(r[0].strip(), float(r[1]), float(r[2]), float(r[3]) if r[3].strip() else math.nan) for r in rows]


def main():
    hosts = {r["signal_id"]: r for r in csv.DictReader(open(HERE / "catalog.csv"))}
    out = []
    for f in csv.DictReader(open(HERE / "localization.csv")):
        ra, de = float(f["center_ra_deg"]), float(f["center_dec_deg"])
        c = math.cos(math.radians(de))
        s_ra, s_de = float(f["sigma_ra_deg"]) * c * 3600, float(f["sigma_dec_deg"]) * 3600
        scale = math.sqrt(max(1.0, float(f["chi_square"]) / float(f["dof"])))
        host = hosts[f["signal_id"]]["gaia_dr3"]
        stars = gaia_near(ra, de)
        g_host = next((g for s, _, _, g in stars if s == host), math.nan)
        rows = []
        for s, sra, sde, g in stars:
            dx, dy = (sra - ra) * c * 3600, (sde - de) * 3600
            m = math.hypot(dx / s_ra, dy / s_de)
            rows.append({"source": s, "host": s == host, "g": round(g, 2), "dg": round(g - g_host, 2),
                         "from_fit_arcsec": round(math.hypot(dx, dy), 2), "mahalanobis": round(m, 2),
                         "mahalanobis_scaled": round(m / scale, 2)})
        rows.sort(key=lambda r: r["mahalanobis"])
        out.append({"signal_id": f["signal_id"], "sigma_ra_arcsec": round(s_ra, 2), "sigma_dec_arcsec": round(s_de, 2),
                    "chi2_dof": round(float(f["chi_square"]) / float(f["dof"]), 2), "stars": rows[:6]})
        print(f["signal_id"], f"sRA {s_ra:.2f}\" sDec {s_de:.2f}\" chi2/dof {float(f['chi_square']) / float(f['dof']):.2f}")
        for r in rows[:4]:
            print(f'   {"HOST" if r["host"] else "    "} {r["source"]} G {r["g"]:5.2f} ({r["dg"]:+.2f})  '
                  f'{r["from_fit_arcsec"]:5.2f}" from fit  {r["mahalanobis"]:6.2f} sigma ({r["mahalanobis_scaled"]:.2f} scaled)')
    json.dump(out, open(HERE / "localization.json", "w"), indent=1)


if __name__ == "__main__":
    main()
