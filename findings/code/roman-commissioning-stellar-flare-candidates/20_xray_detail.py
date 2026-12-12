#!/usr/bin/env python
"""Distance and identity of the X-ray source that 08_known.py counted within 15 arcsec of a catalogue row
(the known-object table keeps counts only).  One VizieR cone per catalogue named, with the same control cone as
08_known.py (LMC X-1).  Read-only public query; no identifying information is sent.
Usage: 20_xray_detail.py NAME [NAME ...]      Output: work/flare/known/extra/xray_detail_<NAME>.txt
"""
import os, sys, io, datetime
import numpy as np, pandas as pd, requests

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
HDR = {"User-Agent": "python-requests"}
HOST = "vizier.cfa.harvard.edu"
TABLES = [("IX/69/xmm4d13s", "4XMM-DR13")]
CONTROL = ("LMC X-1", 84.911, -69.743, 60.0)


def cone(table, ra, dec, rad):
    r = requests.get(f"https://{HOST}/viz-bin/asu-tsv", params={"-source": table, "-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": f"{rad:g}", "-out.max": "20", "-out.add": "_r", "-out.all": "1", "-sort": "_r"},
                     headers=HDR, timeout=60)
    r.raise_for_status()
    lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
    if len(lines) < 4: return pd.DataFrame()
    return pd.read_csv(io.StringIO("\n".join([lines[0]] + lines[3:])), sep="\t", dtype=str)


cat = pd.read_csv(os.path.join(ROOT, "work", "flare", "final", "catalogue.csv")).set_index("name")
for name in sys.argv[1:]:
    r = cat.loc[name]; out = [f"X-ray sources within 15 arcsec of {name} (RA {r.ra:.5f}, Dec {r.dec:+.5f}); queried {datetime.datetime.utcnow().strftime('%Y-%m-%dT%H:%MZ')} at {HOST}"]
    for table, label in TABLES:
        c = cone(table, CONTROL[1], CONTROL[2], CONTROL[3])
        out.append(f"{label} ({table}): control cone on {CONTROL[0]} ({CONTROL[3]:g} arcsec) returned {len(c)} rows")
        t = cone(table, r.ra, r.dec, 15.0)
        out.append(f"{label}: {len(t)} rows within 15 arcsec")
        if len(t):
            keep = [c_ for c_ in t.columns if c_ in ("_r", "4XMM", "Source", "RA_ICRS", "DE_ICRS", "srcML", "ePos", "Flux8", "e_Flux8", "Nd", "V", "HR1", "HR2", "ext", "extML")]
            out.append(t[keep].to_string(index=False))
    open(os.path.join(ROOT, "work", "flare", "known", "extra", f"xray_detail_{name}.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
