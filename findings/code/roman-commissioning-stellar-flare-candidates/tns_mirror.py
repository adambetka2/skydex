"""Cone search against the Transient Name Server catalogue as mirrored by the Fink broker's public name resolver
(https://api.ztf.fink-portal.org/api/v1/resolver, resolver "tns"; prefix match on the full name, e.g. "AT 2026").
The TNS itself refuses scripted requests without a registered key; this uses Fink's copy and says so in the output.
usage: tns_mirror.py fetch [years...]                 -> work/tns_mirror/tns_<year>.csv (default years: 2024 2025 2026)
       tns_mirror.py cone <ra> <dec> [radius_arcsec]   (default 10; uses the cached tables)
       tns_mirror.py csv <file> <ra-col> <dec-col> <id-col> [radius_arcsec]"""
import sys, os, json, time, string, numpy as np, pandas as pd, requests
U = "https://api.ztf.fink-portal.org/api/v1/resolver"; D = "work/tns_mirror"; H = {"User-Agent": "astro-coverage-check/1.0"}
def q(name, nmax=100000):
    for k in range(4):
        try:
            r = requests.post(U, json={"resolver": "tns", "name": name, "nmax": nmax}, headers=H, timeout=180)
            if r.status_code == 200: return r.json()
        except Exception as e: err = e
        time.sleep(5 * (k + 1))
    raise SystemExit("ERROR: Fink resolver failed for %r" % name)
def fetch(years):
    for y in years:
        rows = []
        for pre in ("AT", "SN"):
            for c in string.ascii_lowercase + string.ascii_uppercase:      # split by first letter so no single reply is truncated
                got = q("%s %s%s" % (pre, y, c)); rows += got
                if len(got) >= 100000: raise SystemExit("ERROR: reply truncated for %s %s%s" % (pre, y, c))
        t = pd.DataFrame(rows).rename(columns=lambda s: s.replace("d:", "")); t = t.drop_duplicates(["fullname"]) if len(t) else t
        t["ra"] = pd.to_numeric(t.ra, errors="coerce"); t["declination"] = pd.to_numeric(t.declination, errors="coerce")
        t.to_csv("%s/tns_%s.csv" % (D, y), index=False)
        print(y, len(t), "objects; latest discovery date", t.discoverydate.dropna().astype(str).max(), "; fetched", time.strftime("%Y-%m-%dT%H:%MZ", time.gmtime()))
def load():
    fs = sorted(f for f in os.listdir(D) if f.startswith("tns_") and f.endswith(".csv"))
    if not fs: raise SystemExit("ERROR: no cached table; run fetch first")
    t = pd.concat([pd.read_csv(os.path.join(D, f)) for f in fs]); t = t[np.isfinite(t.ra) & np.isfinite(t.declination)]
    print("# TNS mirror (Fink): %d objects from %s; latest discovery %s; files written %s" % (len(t), ",".join(fs), t.discoverydate.dropna().astype(str).max(), time.strftime("%Y-%m-%dT%H:%MZ", time.gmtime(max(os.path.getmtime(os.path.join(D, f)) for f in fs)))))
    return t
def sep(t, ra, dec):
    a1, d1, a2, d2 = map(np.radians, (t.ra.values, t.declination.values, ra, dec))
    return np.degrees(2 * np.arcsin(np.sqrt(np.sin((d1 - d2) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((a1 - a2) / 2) ** 2))) * 3600
def cone(t, ra, dec, rad, tag=""):
    s = sep(t, ra, dec); m = t[s <= rad].assign(sep_arcsec=s[s <= rad].round(2)).sort_values("sep_arcsec")
    print("%s%.6f %.6f: %d within %.0f arcsec; nearest %s at %.1f arcsec" % (tag + " " if tag else "", ra, dec, len(m), rad, t.fullname.values[np.argmin(s)], s.min()))
    if len(m): print(m[["fullname", "internalname", "type", "discoverydate", "ra", "declination", "sep_arcsec"]].to_string(index=False))
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "fetch": fetch(a[1:] or ["2024", "2025", "2026"])
    elif a[0] == "cone": cone(load(), float(a[1]), float(a[2]), float(a[3]) if len(a) > 3 else 10.0)
    elif a[0] == "csv":
        t = load(); c = pd.read_csv(a[1])
        for _, r in c.iterrows(): cone(t, float(r[a[2]]), float(r[a[3]]), float(a[5]) if len(a) > 5 else 10.0, str(r[a[4]]))
