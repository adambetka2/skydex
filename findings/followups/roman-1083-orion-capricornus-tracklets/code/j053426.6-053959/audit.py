"""Replay the short-arc motion check on the adjacent positions. Python 3.11+."""
from csv import DictReader
from math import cos, radians, hypot, sqrt
from pathlib import Path
from statistics import mean

def measure(rows):
    t = [(float(r["mjd_utc"]) - float(rows[0]["mjd_utc"])) * 24 for r in rows]
    ra, dec = ([float(r[k]) for r in rows] for k in ("ra_deg", "dec_deg"))
    east = [(x - ra[0]) * 3600 * cos(radians(mean(dec))) for x in ra]
    north = [(y - dec[0]) * 3600 for y in dec]
    def line(series, skip=None):
        ids = [j for j in range(len(t)) if j != skip]
        t0, y0 = (mean(a[j] for j in ids) for a in (t, series))
        slope = sum((t[j]-t0)*(series[j]-y0) for j in ids) / sum((t[j]-t0)**2 for j in ids)
        return slope, y0-slope*t0
    def miss(j):
        def residual(series):
            rate, zero = line(series, j)
            return series[j] - (zero + rate*t[j])
        return hypot(residual(east), residual(north))
    errors = [miss(j) for j in range(len(t))]
    return t, east, north, line(east), line(north), errors

if __name__ == "__main__":
    with Path(__file__).with_name("positions.csv").open() as f:
        rows = list(DictReader(f))
    t, e, n, xfit, yfit, miss = measure(rows)
    print(rows[0]["candidate"], len(rows), "positions")
    print(f"Span {t[-1]:.3f} hours, endpoint separation {hypot(e[-1], n[-1]):.3f} arcsec")
    print(f"East {xfit[0]:+.4f}, north {yfit[0]:+.4f} arcsec/hour")
    print(f"Radial leave-one-out RMS {sqrt(mean(d*d for d in miss)):.4f} arcsec")
    for row, d in zip(rows, miss):
        print(row["mjd_utc"], row["band"], f"{d:.4f}")
