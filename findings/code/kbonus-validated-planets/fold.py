import csv
import json
import pathlib
import sys
import urllib.request

import numpy as np
from astropy.io import fits

HERE = pathlib.Path(__file__).resolve().parent
MAST = "https://mast.stsci.edu/api/v0.1/Download/file?uri="


def product(kic):
    k = f"{int(kic):09d}"
    return f"mast:HLSP/kbonus-bkg/lcs/{k[:4]}/{k}/hlsp_kbonus-bkg_kepler_kepler_kic-{k}_kepler_v1.0_lc.fits"


def fetch(kic, data):
    path = data / product(kic).rsplit("/", 1)[1]
    if not path.exists():
        urllib.request.urlretrieve(MAST + product(kic), path)
    return path


def load(path):
    t = fits.open(path)["LIGHTCURVE_STITCHED"].data
    time = np.asarray(t["TIME"], float)
    q = np.asarray(t["QUARTER"], int)
    ok = np.asarray(t["SAP_QUALITY"]) == 0
    psf = np.asarray(t["PSF_FLAT_FLUX"], float)
    if np.isfinite(psf[ok]).mean() >= 0.5:
        flux, err, column = psf, np.asarray(t["PSF_FLAT_FLUX_ERR"], float), "PSF_FLAT_FLUX"
    else:
        flux, err, column = np.asarray(t["SAP_FLUX"], float), np.asarray(t["SAP_FLUX_ERR"], float), "SAP_FLUX"
    m = ok & np.isfinite(time) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
    time, q, flux, err = time[m], q[m], flux[m], err[m]
    for k in np.unique(q):
        s = q == k
        med = np.median(flux[s])
        flux[s] /= med
        err[s] /= med
    return time, q, flux, err, column


def flatten(time, flux, mask, window=1.0):
    out = np.empty_like(flux)
    for i, t in enumerate(time):
        s = (np.abs(time - t) < window / 2) & ~mask
        out[i] = flux[i] / np.median(flux[s]) if s.sum() > 10 else np.nan
    return out


def phase(time, p, t0):
    return ((time - t0 + 0.5 * p) % p) - 0.5 * p


def by_host(rows):
    hosts = {}
    for r in rows:
        hosts.setdefault(r["kic"], []).append(r)
    return hosts


def in_transit(time, r):
    return np.abs(phase(time, float(r["period_d"]), float(r["epoch_bkjd"]))) < 0.75 * float(r["duration_d"])


def host_series(kic, planets, data):
    time, q, flux, err, column = load(fetch(kic, data))
    intr = np.zeros(time.size, bool)
    for r in planets:
        intr |= in_transit(time, r)
    if column == "SAP_FLUX":
        flux = flatten(time, flux, intr)
        good = np.isfinite(flux)
        time, q, flux, err, intr = time[good], q[good], flux[good], err[good], intr[good]
    return time, q, flux, err, intr, column


def clear_of_others(time, planets, r):
    use = np.ones(time.size, bool)
    for o in planets:
        if o is not r:
            use &= ~in_transit(time, o)
    return use


def main(data):
    data.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(HERE / "catalog.csv")))
    out = {"source": "MAST HLSP kbonus-bkg v1.0, LIGHTCURVE_STITCHED, SAP_QUALITY == 0", "candidates": []}
    for kic, planets in by_host(rows).items():
        time, q, flux, err, intr, column = host_series(kic, planets, data)
        for r in planets:
            p, t0, d = float(r["period_d"]), float(r["epoch_bkjd"]), float(r["duration_d"])
            ph = phase(time, p, t0)
            use = clear_of_others(time, planets, r)
            inn = use & (np.abs(ph) < 0.25 * d)
            oot = use & (np.abs(ph) > 1.0 * d) & (np.abs(ph) < 3.0 * d)
            w = 1 / err**2
            f_in = np.sum(flux[inn] * w[inn]) / np.sum(w[inn])
            f_out = np.sum(flux[oot] * w[oot]) / np.sum(w[oot])
            sd_out = 1.4826 * np.median(np.abs(flux[oot] - np.median(flux[oot])))
            depth = f_out - f_in
            depth_err = sd_out / np.sqrt(inn.sum())

            def box(sel_in, sel_out):
                a = np.sum(flux[sel_out] * w[sel_out]) / np.sum(w[sel_out])
                b = np.sum(flux[sel_in] * w[sel_in]) / np.sum(w[sel_in])
                return round(float((a - b) * 1e6), 1), round(float(sd_out / np.sqrt(sel_in.sum()) * 1e6), 1)

            mid = np.median(time[inn])
            first = box(inn & (time < mid), oot & (time < mid))
            second = box(inn & (time >= mid), oot & (time >= mid))
            ph_c = phase(time, p, t0 + 0.37 * p)
            c_in = use & ~intr & (np.abs(ph_c) < 0.25 * d)
            c_out = use & ~intr & (np.abs(ph_c) > 1.0 * d) & (np.abs(ph_c) < 3.0 * d)
            control = box(c_in, c_out)
            split_sigma = abs(first[0] - second[0]) / np.hypot(first[1], second[1])
            years = {}
            for lo, hi in ((0, 4), (5, 8), (9, 12), (13, 17)):
                s = (q >= lo) & (q <= hi)
                if (inn & s).sum() > 0 and (oot & s).sum() > 0:
                    years[f"Q{lo}-{hi}"] = box(inn & s, oot & s)
            half = 3.0 * d
            edges = np.linspace(-half, half, 61)
            sel = use & (np.abs(ph) < half)
            idx = np.digitize(ph[sel], edges) - 1
            bx, by, be = [], [], []
            for b in range(60):
                s = idx == b
                if s.sum() < 5:
                    continue
                bx.append(round(float(0.5 * (edges[b] + edges[b + 1]) * 24), 4))
                by.append(round(float((np.median(flux[sel][s]) / f_out - 1) * 1e6), 1))
                be.append(round(float(1.2533 * sd_out / np.sqrt(s.sum()) * 1e6), 1))
            n_tr = len(np.unique(np.round((time[inn] - t0) / p)))
            out["candidates"].append({
                "candidate": r["candidate"],
                "flux_column": column,
                "quarters": int(np.unique(q).size),
                "transits_observed": int(n_tr),
                "depth_ppm": round(float(depth * 1e6), 1),
                "depth_err_ppm": round(float(depth_err * 1e6), 1),
                "depth_first_half_ppm": first,
                "depth_second_half_ppm": second,
                "split_half_sigma": round(float(split_sigma), 2),
                "depth_by_quarter_range_ppm": years,
                "control_depth_ppm_at_0p37_phase": control,
                "control_sigma": round(abs(control[0]) / control[1], 2),
                "fold_hours": bx,
                "fold_ppm": by,
                "fold_err_ppm": be,
                "bin_hours": round(float(2 * half / 60 * 24), 4),
            })
    json.dump(out, open(HERE / "folds.json", "w"), indent=1)
    for p in out["candidates"]:
        print(f'{p["candidate"]:22s} {p["flux_column"]:14s} Q{p["quarters"]:<3d} N{p["transits_observed"]:<4d} '
              f'{p["depth_ppm"]:8.1f} +/- {p["depth_err_ppm"]:.1f} ppm  halves {p["depth_first_half_ppm"]} '
              f'{p["depth_second_half_ppm"]} ({p["split_half_sigma"]} sigma)  control {p["control_sigma"]} sigma  '
              f'{p["depth_by_quarter_range_ppm"]}')


if __name__ == "__main__":
    main(pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "kbonus-data"))
