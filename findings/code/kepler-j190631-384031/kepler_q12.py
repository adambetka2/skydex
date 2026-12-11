"""Joint-PRF photometry of the 2012 Kepler outburst near KIC 3529597 (Quarter 12).

Usage: python3 kepler_q12.py [OUTDIR]
Writes q12_lightcurve.csv (outburst excess and the TYC 3120-527-1 flux per cadence) and metrics.json.
Needs: numpy, scipy, astropy, lkprf. Downloads the public Q12 target pixel file from MAST.
"""
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

import lkprf
import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle
from astropy.wcs import WCS
from scipy.ndimage import median_filter
from scipy.optimize import least_squares

URL = "https://archive.stsci.edu/missions/kepler/target_pixel_files/0035/003529597/kplr003529597-2012088054726_lpd-targ.fits.gz"
SHA256 = "c76e5439ff71a6c73147658ed7d584b4bd194c9f0605cfdab94939debb6b7aab"
RA, DEC = 286.6322727523794, 38.675473574591045
PEAK = 1142.2875762376545
GAIA_DR3 = [
    ("2099993271195523328", 286.6322955409427, 38.67820590329042),
    ("2099993266897444096", 286.63349493887966, 38.67479691781395),
    ("2099993271191001856", 286.6310652840046, 38.67828675722706),
    ("2099993266897444352", 286.6353339336227, 38.67382564047312),
]
TYC_KP = 11.705


def fetch(out, url=URL, sha=SHA256):
    path = out / url.rsplit("/", 1)[1]
    if not path.exists():
        urllib.request.urlretrieve(url, path)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha, path.name
    return path


def profile(prf, xy, origin, shape):
    return prf.evaluate(targets=[(origin[0] + xy[1], origin[1] + xy[0])], origin=origin, shape=shape)[0]


def extract(path, cache):
    with fits.open(path, memmap=False) as h:
        a = h[1].data
        time = np.asarray(a["TIME"], float)
        quality = np.asarray(a["QUALITY"])
        cube = np.asarray(a["FLUX"], float)
        errors = np.asarray(a["FLUX_ERR"], float)
        sky = [[RA, DEC]] + [[ra, dec] for _, ra, dec in GAIA_DR3]
        coords = WCS(h[2].header).all_world2pix(sky, 0)
        origin = (int(h[1].header["2CRV4P"]), int(h[1].header["1CRV4P"]))
        channel = int(h[0].header["CHANNEL"])
    prf = lkprf.KeplerPRF(channel=channel, cache_dir=str(cache) + "/")
    good = np.isfinite(time) & (quality == 0)
    quiet = good & ((time < PEAK - 2) | (time > PEAK + 40))
    mean = np.nanmedian(cube[quiet], axis=0)
    err = np.nanmedian(errors[quiet], axis=0)
    usable = np.isfinite(mean + err) & (err > 0)
    yy, xx = np.indices(mean.shape)
    floor = np.maximum(err, 0.01 * abs(mean))

    def registration(xy):
        p = profile(prf, xy, origin, mean.shape)
        d = np.column_stack([p[usable], np.ones(usable.sum()), xx[usable], yy[usable]]) / floor[usable, None]
        v = mean[usable] / floor[usable]
        return v - d @ np.linalg.lstsq(d, v, rcond=None)[0]

    fit = least_squares(registration, coords[1], bounds=([-2, -2], np.array(mean.shape)[::-1] + 1), diff_step=1e-3, max_nfev=100)
    coords += fit.x - coords[1]
    profiles = [profile(prf, xy, origin, mean.shape) for xy in coords]
    for axis in (0, 1):
        delta = np.eye(2)[axis] * 0.01
        profiles.append((profile(prf, coords[1] + delta, origin, mean.shape) - profile(prf, coords[1] - delta, origin, mean.shape)) / 0.02)
    profiles.extend([np.ones_like(xx), xx, yy])
    design = np.column_stack([p.ravel() for p in profiles])
    coef = np.full((len(time), len(profiles)), np.nan)
    sigma = np.full(len(time), np.nan)
    for i in np.flatnonzero(good):
        y, e = cube[i].ravel(), errors[i].ravel()
        m = usable.ravel() & np.isfinite(y + e) & (e > 0)
        if m.sum() < len(profiles) + 5:
            continue
        d, v = design[m] / e[m, None], y[m] / e[m]
        c, _, rank, _ = np.linalg.lstsq(d, v, rcond=None)
        if rank == len(profiles):
            coef[i] = c
            sigma[i] = np.sqrt(np.linalg.inv(d.T @ d)[0, 0])
    valid = good & np.all(np.isfinite(coef), axis=1)
    return time[valid], coef[valid, 0], sigma[valid], coef[valid, 1]


def metrics(t, y, tyc):
    baseline = np.median(y[(t > PEAK - 18) & (t < PEAK - 2)])
    peak = np.median(y[abs(t - PEAK) < 0.3]) - baseline
    kp = TYC_KP - 2.5 * np.log10(peak / np.median(tyc[abs(t - PEAK) < 0.3]))
    s = median_filter(y - baseline, size=11, mode="nearest")
    cross = {}
    for frac in (0.1, 0.9):
        for branch in ("rise", "decline"):
            sel = (t > PEAK - 4) & (t < PEAK) if branch == "rise" else (t > PEAK) & (t < PEAK + 40)
            tt, f = t[sel], s[sel] - frac * peak
            idx = np.flatnonzero((f[:-1] <= 0) & (f[1:] > 0))[-1] if branch == "rise" else np.flatnonzero((f[:-1] >= 0) & (f[1:] < 0))[0]
            cross[f"{branch}_{frac}"] = tt[idx] + (tt[idx + 1] - tt[idx]) * (-f[idx]) / (f[idx + 1] - f[idx])
    freq = np.linspace(5, 24.4, 40000)

    def periodogram(series, lo, hi):
        w = (t > lo) & (t < hi)
        r = (series - median_filter(series, size=49, mode="nearest"))[w]
        return LombScargle(t[w], r).power(freq)

    power = periodogram(y, PEAK + 1, PEAK + 12)
    best = freq[np.argmax(power)]
    near = abs(freq - best) < 0.3
    halves = [freq[np.argmax(periodogram(y, lo, hi))] for lo, hi in ((PEAK + 1, PEAK + 6.5), (PEAK + 6.5, PEAK + 12))]
    controls = {
        "transient_before_outburst_max_power": float(periodogram(y, PEAK - 13, PEAK - 2).max()),
        "transient_after_outburst_max_power": float(periodogram(y, PEAK + 30, PEAK + 39.9).max()),
        "tyc_3120_527_1_power_near_superhump": float(periodogram(tyc, PEAK + 1, PEAK + 12)[near].max()),
        "tyc_3120_527_1_max_power": float(periodogram(tyc, PEAK + 1, PEAK + 12).max()),
    }
    w = (t > PEAK + 2) & (t < PEAK + 25.5)
    fade = np.polyfit(t[w], -2.5 * np.log10(y[w] - baseline), 1)[0]

    def level(lo, hi):
        return np.median(y[(t > PEAK + lo) & (t < PEAK + hi)] - baseline)

    drop = 2.5 * np.log10(level(26, 26.5) / level(28.5, 29))
    return {
        "baseline_e_per_s": float(baseline),
        "peak_excess_e_per_s": float(peak),
        "peak_kp": float(kp),
        "rise_10_to_90_d": float(cross["rise_0.9"] - cross["rise_0.1"]),
        "decline_90_to_10_d": float(cross["decline_0.1"] - cross["decline_0.9"]),
        "plateau_fade_mag_per_d_days_2_to_25_5": float(fade),
        "final_drop_mag_day_26_to_28_5": float(drop),
        "superhump_window_bkjd": [float(PEAK + 1), float(PEAK + 12)],
        "superhump_frequency_per_d": float(best),
        "superhump_period_min": float(1440 / best),
        "superhump_power": float(power.max()),
        "superhump_aliases_min": [float(1440 / (48.9394 - best)), float(1440 / (48.9394 + best))],
        "superhump_period_min_days_1_to_6_5": float(1440 / halves[0]),
        "superhump_period_min_days_6_5_to_12": float(1440 / halves[1]),
        "controls": controls,
    }


def main():
    out = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
    out.mkdir(parents=True, exist_ok=True)
    t, y, e, tyc = extract(fetch(out), out)
    m = metrics(t, y, tyc)
    rows = np.column_stack([t, y - m["baseline_e_per_s"], e, tyc])
    np.savetxt(out / "q12_lightcurve.csv", rows, delimiter=",", fmt=["%.6f", "%.2f", "%.2f", "%.2f"],
               header="time_bkjd,excess_e_per_s,formal_error_e_per_s,tyc_3120_527_1_e_per_s", comments="")
    (out / "metrics.json").write_text(json.dumps(m, indent=1) + "\n")
    print(json.dumps(m, indent=1))


if __name__ == "__main__":
    main()
