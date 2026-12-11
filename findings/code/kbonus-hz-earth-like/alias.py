"""Harmonic and alias tests for the six KBonus habitable-zone signals, from the public KBonus light curves.

For each signal in catalog.csv this fetches the KBonus v1.0 light curve from MAST and measures a box depth at every
predicted epoch against a local straight-line baseline fitted 0.75 to 2.5 durations from mid-transit. Cadences follow
the field-study photometry rules: PSF_FLAT_FLUX, quality and flatten bits other than 16, 128, 8192, 131072 and 262144
rejected, 5-sigma outliers among the flagged cadences rejected, the field-wide artifact windows of
field-artifact-epochs.json removed, each quarter divided by its median. Depth errors are scaled by the robust scatter
of depth/error at ten control phases (0.07 ... 0.93, clear of every j/n with n <= 5). From the single-epoch depths it
tests:

  P/n, n = 2..5   the depth at the epochs P/n adds (phases j/n, j = 1..n-1) against the depth at P;
  2P and 3P       odd against even epochs, and the three epoch classes k mod 3;
  phase 0.5       already part of P/2;
  Kepler orbit    the ratio of P to the 372.53 d Kepler orbital period, and how many of the four seasons hold events;
  same star       whether any other field-study signal on the same star (siblings.csv) shares the signal's epochs.

Usage: python3 alias.py CACHE_DIR
Needs: numpy, astropy. Writes alias.json next to this file.
"""
import csv
import json
import math
import pathlib
import sys
import urllib.request
from fractions import Fraction

import numpy as np
from astropy.io import fits

HERE = pathlib.Path(__file__).resolve().parent
MAST = "https://mast.stsci.edu/api/v0.1/Download/file?uri="
LC = 0.020434
KEPLER_YEAR = 372.53
RETAINED = 16 | 128 | 8192 | 131072 | 262144
CONTROL = (0.07, 0.13, 0.29, 0.37, 0.43, 0.57, 0.63, 0.71, 0.87, 0.93)


def product(gaia, kic):
    if int(kic) > 0:
        k = f"{int(kic):09d}"
        return f"mast:HLSP/kbonus-bkg/lcs/{k[:4]}/{k}/hlsp_kbonus-bkg_kepler_kepler_kic-{k}_kepler_v1.0_lc.fits"
    s = str(gaia)
    return f"mast:HLSP/kbonus-bkg/lcs/{s[:4]}/{s}/hlsp_kbonus-bkg_kepler_kepler_gaia-dr3-{s}_kepler_v1.0_lc.fits"


def fetch(gaia, kic, cache):
    uri = product(gaia, kic)
    path = cache / uri.rsplit("/", 1)[1]
    if not path.exists():
        urllib.request.urlretrieve(MAST + uri, path)
    return path


def windows():
    return np.array(json.load(open(HERE / "field-artifact-epochs.json"))["windows_bkjd"])


def outliers(flux, flagged, sigma=5.0):
    clean = flux[~flagged]
    d = np.diff(clean if clean.size >= 20 else flux)
    scale = 1.4826 * np.median(np.abs(d - np.median(d))) / math.sqrt(2)
    med = np.median(np.vstack([np.r_[flux[:1], flux[:-1]], flux, np.r_[flux[1:], flux[-1:]]]), axis=0)
    return flagged & (np.abs(flux - med) > sigma * scale)


def load(path):
    t = fits.open(path)["LIGHTCURVE_STITCHED"].data
    time = np.asarray(t["TIME"], float)
    q = np.asarray(t["QUARTER"], int)
    flux = np.asarray(t["PSF_FLAT_FLUX"], float)
    bits = np.asarray(t["SAP_QUALITY"], np.int64) | np.asarray(t["FLATTEN_MASK"], np.int64)
    m = ((bits & ~RETAINED) == 0) & np.isfinite(time) & np.isfinite(flux)
    for a, b in windows():
        m &= ~((time >= a) & (time <= b))
    time, q, flux, bits = time[m], q[m], flux[m], bits[m]
    keep = np.ones(time.size, bool)
    for k in np.unique(q):
        s = q == k
        flux[s] /= np.median(flux[s])
        keep[s] = ~outliers(flux[s], bits[s] != 0)
    return time[keep], q[keep], flux[keep]


def epoch_depth(time, flux, tc, dur):
    dt = np.abs(time - tc)
    win = dt < 2.5 * dur
    inn = dt < 0.35 * dur
    oot = win & (dt > 0.75 * dur)
    left = oot & (time < tc)
    right = oot & (time > tc)
    if inn.sum() < max(3, 0.35 * 0.7 * dur / LC) or left.sum() < 5 or right.sum() < 5:
        return None
    a, b = np.polyfit(time[oot] - tc, flux[oot], 1)
    res = flux - (a * (time - tc) + b)
    sd = 1.4826 * np.median(np.abs(res[oot] - np.median(res[oot])))
    return float(-res[inn].mean()), float(sd * math.sqrt(1 / inn.sum() + 1 / oot.sum()))


def epochs(time, p, t0, offset=0.0):
    k = np.arange(math.floor((time.min() - t0) / p) - 1, math.ceil((time.max() - t0) / p) + 2)
    return k, t0 + (k + offset) * p


def measure(time, flux, p, t0, dur, offset=0.0):
    out = []
    for k, tc in zip(*epochs(time, p, t0, offset)):
        d = epoch_depth(time, flux, tc, dur)
        if d:
            out.append((int(k), float(tc), d[0], d[1]))
    return out


def combine(rows):
    if not rows:
        return None
    d = np.array([r[2] for r in rows])
    e = np.array([r[3] for r in rows])
    w = 1 / e**2
    mean = float(np.sum(w * d) / np.sum(w))
    err = float(1 / math.sqrt(np.sum(w)))
    chi2 = float(np.sum(w * (d - mean) ** 2))
    return {"n": len(rows), "depth_ppm": round(mean * 1e6, 1), "err_ppm": round(err * 1e6, 1), "chi2": round(chi2, 2)}


def gap(a, b):
    return round((a["depth_ppm"] - b["depth_ppm"]) / math.hypot(a["err_ppm"], b["err_ppm"]), 2)


def orbit_ratio(p, events, time, q):
    r = KEPLER_YEAR / p if p < KEPLER_YEAR else p / KEPLER_YEAR
    n = max(1, round(r))
    seasons = sorted({int(q[np.argmin(np.abs(time - e["t_bkjd"]))]) % 4 for e in events})
    return {"ratio": round(r, 4), "nearest_integer": n, "offset_pct": round(100 * (r - n) / n, 2),
            "seasons_with_events": len(seasons)}


def shared(p, t0, dur, sib, t_lo, t_hi):
    mine = t0 + p * np.arange(math.ceil((t_lo - t0) / p), math.floor((t_hi - t0) / p) + 1)
    theirs = sib["t0"] + sib["p"] * np.arange(math.ceil((t_lo - sib["t0"]) / sib["p"]),
                                                 math.floor((t_hi - sib["t0"]) / sib["p"]) + 1)
    hits = [float(t) for t in mine if theirs.size and np.min(np.abs(theirs - t)) < 0.5 * (dur + sib["dur"])]
    return len(hits), len(mine), hits


def main(cache):
    cache.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(HERE / "catalog.csv")))
    siblings = list(csv.DictReader(open(HERE / "siblings.csv")))
    out = {"source": "MAST HLSP kbonus-bkg v1.0, LIGHTCURVE_STITCHED, PSF_FLAT_FLUX, field-study cadence rules",
           "method": "box depth over the central 70% of the duration against a line fitted 0.75-2.5 durations out",
           "signals": []}
    for r in rows:
        p, t0, dur = float(r["period_d"]), float(r["t0_bkjd"]), float(r["duration_d"])
        time, q, flux = load(fetch(r["gaia_dr3"], r["kic"], cache))
        control = []
        for c in CONTROL:
            control += measure(time, flux, p, t0, dur, c)
        z = np.array([d / e for _, _, d, e in control])
        scale = max(1.0, float(1.4826 * np.median(np.abs(z - np.median(z)))))
        def measure_s(off=0.0):
            return [(k, tc, d, e * scale) for k, tc, d, e in measure(time, flux, p, t0, dur, off)]
        main_ev = measure_s()
        base = combine(main_ev)
        res = {"boi": r["boi"], "period_d": p, "events": [
            {"epoch": k, "t_bkjd": round(tc, 4), "depth_ppm": round(d * 1e6, 1), "err_ppm": round(e * 1e6, 1)}
            for k, tc, d, e in main_ev], "error_scale": round(scale, 3), "control_epochs": len(control), "at_p": base, "p_over_n": {}}
        for n in range(2, 6):
            alt = []
            for j in range(1, n):
                alt += measure_s(j / n)
            a = combine(alt)
            if a:
                a["below_p_sigma"] = gap(base, a)
            res["p_over_n"][str(n)] = a
        odd = combine([e for e in main_ev if e[0] % 2])
        even = combine([e for e in main_ev if e[0] % 2 == 0])
        res["odd"], res["even"] = odd, even
        res["odd_even_sigma"] = abs(gap(odd, even)) if odd and even else None
        thirds = [combine([e for e in main_ev if e[0] % 3 == m]) for m in range(3)]
        res["mod3"] = thirds
        t3 = [t for t in thirds if t]
        if len(t3) == 3:
            d = np.array([t["depth_ppm"] for t in t3])
            e = np.array([t["err_ppm"] for t in t3])
            w = 1 / e**2
            chi2 = float(np.sum(w * (d - np.sum(w * d) / np.sum(w)) ** 2))
            res["mod3_chi2_2dof"] = round(chi2, 2)
            res["mod3_p"] = round(math.exp(-chi2 / 2), 4)
        res["kepler_orbit"] = orbit_ratio(p, res["events"], time, q)
        res["same_star_signals"] = []
        for s in siblings:
            if s["boi"] != r["boi"]:
                continue
            sib = {"p": float(s["period_d"]), "t0": float(s["t0_bkjd"]), "dur": float(s["duration_d"])}
            n_hit, n_all, hits = shared(p, t0, dur, sib, time.min(), time.max())
            ratio = sib["p"] / p
            f = Fraction(ratio).limit_denominator(6)
            res["same_star_signals"].append({
                "lane": s["lane"], "signal_id": s["signal_id"], "state": s["state"], "boi": s["is_boi"],
                "period_d": round(sib["p"], 4), "ratio": round(ratio, 4),
                "nearest_fraction": f"{f.numerator}/{f.denominator}",
                "shared_epochs": f"{n_hit}/{n_all}", "shared_at_bkjd": [round(h, 2) for h in hits]})
        out["signals"].append(res)
        alts = " ".join(f"P/{n}:{v['depth_ppm']:.0f}±{v['err_ppm']:.0f}({v['below_p_sigma']}σ,n{v['n']})"
                        for n, v in res["p_over_n"].items() if v)
        print(f"{r['boi']}  P {p:.3f}  scale {scale:.2f}  at P {base['depth_ppm']:.0f}±{base['err_ppm']:.0f} n{base['n']} chi2 {base['chi2']}"
              f"  odd/even {res['odd_even_sigma']}σ  mod3 p {res.get('mod3_p')}  {alts}  orbit {res['kepler_orbit']}")
        for s in res["same_star_signals"]:
            if s["shared_epochs"][0] != "0":
                print("   shares epochs with", s)
    json.dump(out, open(HERE / "alias.json", "w"), indent=1)


if __name__ == "__main__":
    main(pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "kbonus-data"))
