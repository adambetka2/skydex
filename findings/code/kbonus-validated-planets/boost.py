import csv
import pathlib

B = 5.5


def boosted(fpp):
    return fpp / (fpp + B * (1 - fpp))


for r in csv.DictReader(open(pathlib.Path(__file__).resolve().parent / "catalog.csv")):
    for key in ("fpp_pct", "dec_2026_fpp_pct"):
        if r[key] and (r["fpp_route"] == "multiplicity" or float(r[key]) >= 1.5):
            print(f'{r["candidate"]:22s} {key:22s} {float(r[key]):.3f}% -> {100 * boosted(float(r[key]) / 100):.2f}%')
