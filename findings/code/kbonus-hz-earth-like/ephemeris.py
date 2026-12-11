"""Field-wide ephemeris match for the six KBonus habitable-zone signals.

Compares each signal's transit times over the Kepler baseline (BKJD 120-1591) with every Kepler KOI (cumulative table),
every DR25 TCE, every eclipsing binary in the Kepler Eclipsing Binary Catalog (Kirk+ 2016; eclipses taken every half
period, so primaries and secondaries both count), and every field-study signal on another star within 300 arcsec
(neighbours.csv). Two
ephemerides match when their periods are in an integer ratio n <= 20, the drift |P_long - n P_short| summed over the
long-period events stays inside the timing tolerance (half the summed durations), and at least 80% of the long-period
events fall within that tolerance of a short-period event. The chance level comes from 200 copies of each signal with
the same period and a random epoch. Positive controls: Kepler-10 c (K00072.02) and one KEBC binary.

Usage: python3 ephemeris.py
Needs: numpy, pandas. Writes ephemeris.json next to this file.
"""
import csv
import io
import json
import math
import pathlib
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
UA = {"User-Agent": "kbonus-known-check/1.0"}
T_LO, T_HI = 120.0, 1591.0
NEIGHBOUR_ARCSEC = 300.0


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r:
        return r.read().decode("utf-8", "replace")


def nasa(table, cols):
    try:
        text = get("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" +
                   urllib.parse.urlencode({"query": f"select {cols} from {table}", "format": "csv"}))
    except OSError:
        text = get("https://exoplanetarchive.ipac.caltech.edu/cgi-bin/nstedAPI/nph-nstedAPI?" +
                   urllib.parse.urlencode({"table": table, "select": cols, "format": "csv"}))
        text = "\n".join(l for l in text.splitlines() if not l.rstrip().endswith("END"))
    return pd.read_csv(io.StringIO(text))


def kebc():
    q = {"-source": "J/AJ/151/68/catalog", "-out": "KIC,Per,BJD0,_RA,_DE", "-out.max": 10000}
    lines = [l for l in get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)).splitlines()
             if l and not l.startswith("#")]
    head = [h.strip() for h in lines[0].split("\t")]
    rows = [dict(zip(head, [v.strip() for v in l.split("\t")])) for l in lines[3:]]
    d = pd.DataFrame(rows)
    d = d[(d.Per != "") & (d.BJD0 != "")]
    per, t0 = d.Per.astype(float), d.BJD0.astype(float) + 2400000 - 2454833
    return pd.DataFrame({"name": "KEBC KIC " + d.KIC + " (P " + d.Per + ")", "period": per / 2, "t0": t0,
                         "dur": np.minimum(0.1 * per, 0.5), "ra": d._RA.astype(float), "dec": d._DE.astype(float)})


def kepler_tables():
    koi = nasa("cumulative", "kepoi_name,koi_disposition,koi_period,koi_time0bk,koi_duration,ra,dec")
    tce = nasa("q1_q17_dr25_tce", "kepid,tce_plnt_num,tce_period,tce_time0bk,tce_duration,ra,dec")
    koi = pd.DataFrame({"name": koi.kepoi_name + " " + koi.koi_disposition, "period": koi.koi_period,
                        "t0": koi.koi_time0bk, "dur": koi.koi_duration / 24, "ra": koi.ra, "dec": koi.dec})
    tce = pd.DataFrame({"name": "TCE KIC " + tce.kepid.astype(str) + "." + tce.tce_plnt_num.astype(str),
                        "period": tce.tce_period, "t0": tce.tce_time0bk, "dur": tce.tce_duration / 24,
                        "ra": tce.ra, "dec": tce.dec})
    return {"koi": koi.dropna(subset=["period", "t0"]), "tce": tce.dropna(subset=["period", "t0"]), "kebc": kebc()}


def times(p, t0):
    k = np.arange(math.ceil((T_LO - t0) / p), math.floor((T_HI - t0) / p) + 1)
    return t0 + k * p


def commensurate(a, table):
    p = table.period.to_numpy()
    longer = np.maximum(p, a["period"])
    shorter = np.minimum(p, a["period"])
    n = np.round(longer / shorter)
    tol = 0.5 * (a["dur"] + table.dur.to_numpy())
    n_long = np.floor((T_HI - T_LO) / longer) + 1
    ok = (n >= 1) & (n <= 20) & (np.abs(longer - n * shorter) * n_long < tol)
    return table[ok].assign(n=n[ok].astype(int), tol=tol[ok])


def coincide(a, t0, b):
    if a["period"] >= b["period"]:
        tl, ts = times(a["period"], t0), times(b["period"], b["t0"])
    else:
        tl, ts = times(b["period"], b["t0"]), times(a["period"], t0)
    if tl.size < 2 or ts.size < 1:
        return None
    hit = np.abs(ts[None, :] - tl[:, None]).min(axis=1) < b["tol"]
    return int(hit.sum()), int(tl.size)


def sep(ra, de, r2, d2):
    r = np.radians
    c = np.sin(r(de)) * np.sin(r(d2)) + np.cos(r(de)) * np.cos(r(d2)) * np.cos(r(ra - r2))
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


def scan(a, table, label, t0=None, trials=0, rng=None):
    c = commensurate(a, table)
    c = c.assign(sep=sep(a["ra"], a["dec"], c.ra.to_numpy(), c.dec.to_numpy()))
    rows = list(c.itertuples())
    out = []
    for b in rows:
        h = coincide(a, a["t0"], b._asdict())
        if h and h[0] >= 0.8 * h[1]:
            out.append({"catalogue": label, "object": b.name, "period_d": round(float(b.period), 5),
                        "sep_arcsec": round(float(b.sep), 1), "n": int(b.n), "coincident": f"{h[0]}/{h[1]}"})
    chance = []
    for _ in range(trials):
        t = a["t0"] + rng.uniform(0, a["period"])
        k = 0
        for b in rows:
            h = coincide(a, t, b._asdict())
            k += bool(h and h[0] >= 0.8 * h[1])
        chance.append(k)
    return out, chance


def field_neighbours(ra, dec):
    s = pd.read_csv(HERE / "neighbours.csv")
    s = s[sep(ra, dec, s.ra_deg.to_numpy(), s.dec_deg.to_numpy()) < NEIGHBOUR_ARCSEC]
    return pd.DataFrame({"name": s.lane + " " + s.signal_id + " " + s.state + " MES " + s.mes.round(2).astype(str),
                         "period": s.period_d, "t0": s.t0_bkjd, "dur": s.duration_d, "ra": s.ra_deg, "dec": s.dec_deg})


def main():
    tables = kepler_tables()
    rows = list(csv.DictReader(open(HERE / "catalog.csv")))
    rng = np.random.default_rng(20261211)
    out = {"baseline_bkjd": [T_LO, T_HI], "chance_trials": 200, "tables": {k: len(v) for k, v in tables.items()},
           "signals": [], "controls": []}
    for r in rows:
        a = {"period": float(r["period_d"]), "t0": float(r["t0_bkjd"]), "dur": float(r["duration_d"]),
             "ra": float(r["ra_deg"]), "dec": float(r["dec_deg"])}
        found, chance = [], np.zeros(200)
        for label, t in tables.items():
            f, c = scan(a, t, label, trials=200, rng=rng)
            found += f
            chance += np.array(c)
        nb = field_neighbours(a["ra"], a["dec"])
        f, _ = scan(a, nb, "field_study_300as")
        near = [m for m in found if m["sep_arcsec"] < NEIGHBOUR_ARCSEC] + f
        res = {"boi": r["boi"], "field_study_neighbour_signals": int(len(nb)), "matches_within_300as": near,
               "kepler_field_matches": len(found), "kepler_field_chance_mean": round(float(chance.mean()), 2),
               "kepler_field_chance_p_ge_observed": round(float((chance >= len(found)).mean()), 3),
               "kepler_field_matches_n_le_5": [m for m in found if m["n"] <= 5]}
        out["signals"].append(res)
        print(r["boi"], "neighbour signals", len(nb), "within 300 arcsec", near, "field", len(found), "chance",
              res["kepler_field_chance_mean"], res["kepler_field_chance_p_ge_observed"])
    koi = tables["koi"]
    k10c = koi[koi.name.str.startswith("K00072.02")].iloc[0].to_dict()
    eb = tables["kebc"][(tables["kebc"].period > 10) & (tables["kebc"].period < 30)].iloc[0].to_dict()
    for label, a in (("Kepler-10 c (K00072.02)", k10c), (eb["name"], eb)):
        found = []
        for name, t in tables.items():
            found += [m for m in scan(a, t, name)[0] if m["sep_arcsec"] < 10]
        out["controls"].append({"control": label, "period_d": round(float(a["period"]), 5), "matches_within_10as": found})
        print("control", label, found)
    json.dump(out, open(HERE / "ephemeris.json", "w"), indent=1)


if __name__ == "__main__":
    main()
