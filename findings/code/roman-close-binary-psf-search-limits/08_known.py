import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Step 8: known-object checks per candidate: Skydex index (match.py), Gaia DR3 TAP cone,
# SIMBAD Harvard TAP cone. Each remote service gets a must-return control query first.
import subprocess, sys
import numpy as np, pandas as pd, requests

UA = {"User-Agent": "muse-binaries-search/1.0"}
DATE = "2026-12-12"

def tap(url, adql):
    r = requests.get(url, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                     headers=UA, timeout=120)
    r.raise_for_status()
    return r.text

def gaia_cone(ra, dec, rad_deg=10/3600):
    q = (f"SELECT TOP 5 source_id, ra, dec, phot_g_mean_mag FROM gaiadr3.gaia_source "
         f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {rad_deg})) = 1")
    return tap("https://gea.esac.esa.int/tap-server/tap/sync", q)

def simbad_cone(ra, dec, rad_deg=10/3600):
    q = (f"SELECT TOP 5 main_id, ra, dec, otype FROM basic "
         f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {rad_deg})) = 1")
    return tap("https://simbad.harvard.edu/simbad/sim-tap/sync", q)

def main():
    cand = pd.read_csv("work/muse_binaries/candidates.csv")
    v = pd.read_csv("work/muse_binaries/pixel_verdicts.csv") if os.path.exists("work/muse_binaries/pixel_verdicts.csv") else None
    if v is not None and "pass_pixel" in v:
        keep = v[v["pass_pixel"] == True]
        cand = cand.merge(keep[["ra", "dec"]], on=["ra", "dec"], how="inner")
    rows = []
    # controls: cone on a bright star position from the sample itself must return rows
    prim = pd.read_parquet("work/muse_binaries/primary_with_excess.parquet")
    b = prim[(prim["mag"] > 17.5) & (prim["mag"] < 18.0)].iloc[0]
    ctrl_ra, ctrl_dec = float(b["ra_use"]), float(b["dec_use"])
    ctrl = {}
    for name, fn in [("gaia", gaia_cone), ("simbad", simbad_cone)]:
        try:
            txt = fn(ctrl_ra, ctrl_dec)
            ctrl[name] = ("control_ok rows=" + str(max(txt.count("\n") - 1, 0)) +
                          (" text=" + txt[:200].replace("\n", " | ")))
        except Exception as e:
            ctrl[name] = "CONTROL FAILED " + repr(e)[:120]
    print("controls:", ctrl, flush=True)
    for _, cr in cand.iterrows():
        ra, dec = float(cr["ra"]), float(cr["dec"])
        row = dict(ra=ra, dec=dec, date=DATE, gaia_control=ctrl["gaia"], simbad_control=ctrl["simbad"])
        try:
            m = subprocess.run([".venv/bin/python", "code/skydex/match.py", str(ra), str(dec), "10"],
                               capture_output=True, text=True, timeout=300)
            row["skydex_match10"] = (m.stdout + m.stderr).strip()[:500] or "no match (empty output)"
        except Exception as e:
            row["skydex_match10"] = "not checked: " + repr(e)[:150]
        for name, fn in [("gaia", gaia_cone), ("simbad", simbad_cone)]:
            if ctrl[name].startswith("CONTROL FAILED"):
                row[name] = "not checked: control query failed (" + ctrl[name] + ")"
                continue
            try:
                row[name] = fn(ra, dec)[:800]
            except Exception as e:
                row[name] = "not checked: " + repr(e)[:150]
        rows.append(row); print(row, flush=True)
    pd.DataFrame(rows).to_csv("work/muse_binaries/known_checks.csv", index=False)

if __name__ == "__main__":
    main()
