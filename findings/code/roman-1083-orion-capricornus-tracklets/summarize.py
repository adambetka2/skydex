"""Recalculate motion and repeat statistics from the distributed Roman measurements.

Python 3.11+ standard library. Fits here are independent straight lines, not
the curved descriptive trajectories underlying the reference coordinates.
"""
import csv
from datetime import datetime
from hashlib import sha256
from math import cos, hypot, radians, sqrt
from pathlib import Path
from statistics import mean, median

HERE = Path(__file__).resolve().parent


def table(filename):
    with (HERE / filename).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def summarize():
    catalog = table("catalog.csv")
    points = table("measurements.csv")
    predictions = table("orion_predictions.csv")
    controls = table("capricornus_controls.csv")
    print("ID | positions | arc h | east, north (arcsec/h) | linear RMS (arcsec) | check")
    for row in catalog:
        key = row["candidate"]
        data = sorted([r for r in points if r["candidate"] == key], key=lambda r: float(r["mjd_utc"]))
        ades = HERE / (key + ".psv")
        if sha256(ades.read_bytes()).hexdigest() != row["ades_sha256"]:
            raise ValueError("Changed ADES draft for " + key)
        records = list(csv.DictReader([s for s in ades.read_text().splitlines() if "|" in s], delimiter="|"))
        if len(records) != len(data) or len(data) != int(row["positions"]):
            raise ValueError("Position count mismatch for " + key)
        for p, a in zip(data, records):
            mjd = datetime.fromisoformat(a["obsTime"]).timestamp()/86400+40587
            if (a["trkSub"] != row["track_id"] or a["stn"] != "289"
                    or abs(mjd - float(p["mjd_utc"])) > 1e-8
                    or abs(float(a["ra"]) - float(p["ra_deg"])) > 1e-8
                    or abs(float(a["dec"]) - float(p["dec_deg"])) > 1e-8
                    or len(p["products"].split()) != int(p["n_frames"])):
                raise ValueError("Inconsistent observation for " + key)
        times = [float(p["mjd_utc"]) for p in data]
        dt = [24*(x-mean(times)) for x in times]
        dec = [float(p["dec_deg"]) for p in data]
        ra = [float(p["ra_deg"]) for p in data]
        x = [(a-mean(ra))*3600*cos(radians(mean(dec))) for a in ra]
        y = [(a-mean(dec))*3600 for a in dec]
        u,v = [sum(t*w for t,w in zip(dt,z))/sum(t*t for t in dt) for z in (x,y)]
        rms = sqrt(mean(hypot(xx-u*t, yy-v*t)**2 for xx,yy,t in zip(x,y,dt)))
        if row["field"] == "Orion":
            trial = [r for r in predictions if r["candidate"] == key and r["role"] == "reserved" and r["covered"] == "1"]
            hits = [r for r in trial if r["accepted"] == "1"]
            pixel = [float(r["forced_snr"]) for r in hits]
            note = f"{len(hits)}/{len(trial)} covered reserve, median forced S/N {median(pixel):.2f}"
        else:
            vals = [r for r in controls if r["candidate"] == key and r["fit"] == "initial"]
            note = " ".join(r["band"]+" "+format(float(r["signal_over_control_scatter"]),".2f") for r in vals)
        print(f"{key} | {len(data)} | {max(dt)-min(dt):.2f} | {u:+.3f}, {v:+.3f} | {rms:.4f} | {note}")
    print(len(catalog), "tracks,", len(points), "positions")
    for k in ["nearest_mpc_rms_arcsec","nearest_jpl_arcsec_at_field_time","nearest_comet_deg_at_field_time"]:
        print(k, "minimum", min(float(row[k]) for row in catalog))


if __name__ == "__main__":
    summarize()
