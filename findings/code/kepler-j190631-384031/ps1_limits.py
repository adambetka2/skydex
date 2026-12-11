"""Pan-STARRS1 DR2 stack limits at the outburst position, and the amplitude bound.

usage: python3 ps1_limits.py CACHE_DIR OUT_JSON METRICS_JSON   (needs numpy, scipy, astropy)

Downloads 512-pixel g, r, i, z and y stack and weight cutouts of skycell 2142.061, its raw masks (checked against their
SHA-256) and the PS1 DR2 stack catalogue within 65 arcsec. fitscut stamps each cutout with the download time, so the
output records the SHA-256 of the cutout pixel data instead. Per band, elliptical Moffat PSFs fitted to isolated field stars give
the PSF and the zero point. The signed flux at the position comes from a joint fit with the catalogued neighbours, the
wings of TYC 3120-527-1 and a quadratic sky, with the weight image as variance. 100 control positions 7.5-13.5 arcsec
from TYC 3120-527-1 give the empirical scatter; the other calibrator PSFs and a planar sky give the model systematic.
The limit is max(flux, 0) + 5 max(sigma, control scatter) + systematic + |control median|, minus the zero-point
scatter in magnitudes, taken at the worst position within 2 arcsec. Injections of 19-23 mag stars at 50 control
positions test recovery.

The amplitude bound converts the g and r limits to Kp with Brown et al. (2011, eq. 2; the brighter colour branch),
brightens that by 0.2 mag for the transformation and dims the peak (metrics.json) by 0.3 mag for its calibration.
"""
import csv
import hashlib
import json
import sys
import urllib.parse
import urllib.request
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.optimize import least_squares

RA, DEC = 286.6322727523794, 38.675473574591045
TYC = [286.6322955409427, 38.67820590329042]
SKYCELL = "/rings.v3.skycell/2142/061/rings.v3.skycell.2142.061.stk.{}.unconv{}.fits"
MASK_SHA256 = dict(g="4e265fafc18f3be0ca92e6e63906cddca3a9cced8ffc46b0a657a6add85bd920",
                   r="32e84b9088c892197e0dfba7144ff0c88d2a7acfd5d49aa5da8015602e2f4d29",
                   i="efe6095ba0c68196b28d5667c9d615ae46950ed448e2fd2a596ae6c7e061f63f",
                   z="cfbbe58d865135acaa1c7fa24eb0f92db932d80ca36d8b3b888cb18e54605e16",
                   y="2a8d46e73efcfcac8061a6db4fc498415100e15b2df5cf36c01e22304754c878")
COLUMNS = ["objID", "raStack", "decStack", "nDetections", "primaryDetection", "bestDetection", "qualityFlag"]
COLUMNS += [f"{b}{c}" for b in "grizy" for c in ("PSFMag", "PSFMagErr", "psfQfPerfect", "infoFlag2")]


def get(url, path, sha=None):
    if not path.exists():
        path.write_bytes(urllib.request.urlopen(url, timeout=300).read())
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert sha is None or digest == sha, (path.name, digest)
    return path, digest


def download(cache):
    query = urllib.parse.urlencode({"ra": RA, "dec": DEC, "radius": 65 / 3600, "columns": "[" + ",".join(COLUMNS) + "]",
                                    "pagesize": 1000})
    cal, digest = get(f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv?{query}", cache / "ps1-calibrators.csv")
    pixels = {}
    for b in "grizy":
        for kind, suffix in (("stack", ""), ("wt", ".wt")):
            cut = urllib.parse.urlencode({"red": SKYCELL.format(b, suffix), "ra": RA, "dec": DEC, "size": 512, "format": "fits"})
            path, _ = get(f"https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?{cut}", cache / f"ps1-{kind}-{b}.fits")
            with fits.open(path) as h:
                pixels[f"{kind}_{b}"] = hashlib.sha256(np.ascontiguousarray(h[0].data).tobytes()).hexdigest()
        get("https://ps1images.stsci.edu" + SKYCELL.format(b, ".mask"), cache / f"ps1-mask-{b}.fits", MASK_SHA256[b])
    return [r for r in csv.DictReader(cal.open()) if r["primaryDetection"] == "1"], digest, pixels


def wcs(header):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        return WCS(header)


def psf(xx, yy, xy, shape):
    ax, ay, beta, angle = shape
    c, s = np.cos(angle), np.sin(angle)
    out = np.zeros(xx.shape)
    for dx in (-1 / 3, 0, 1 / 3):
        for dy in (-1 / 3, 0, 1 / 3):
            x, y = xx + dx - xy[0], yy + dy - xy[1]
            radius = ((c * x + s * y) / ax) ** 2 + ((-s * x + c * y) / ay) ** 2
            out += (beta - 1) / (np.pi * ax * ay) * (1 + radius) ** (-beta) / 9
    return out


def read_band(cache, band):
    with fits.open(cache / f"ps1-stack-{band}.fits") as h:
        image, header = np.asarray(h[0].data, float), h[0].header.copy()
    world = wcs(header)
    with fits.open(cache / f"ps1-wt-{band}.fits") as h:
        variance = np.asarray(h[0].data, float)
    with fits.open(cache / f"ps1-mask-{band}.fits") as h:
        corner = wcs(h[1].header).all_world2pix(world.all_pix2world([[0, 0]], 0), 0)[0]
        assert np.max(abs(corner - np.round(corner))) < 1e-3
        x0, y0 = map(int, np.round(corner))
        flags = h[1].data[y0:y0 + image.shape[0], x0:x0 + image.shape[1]].copy()
    assert flags.shape == image.shape and flags.dtype == np.uint16
    valid = np.isfinite(image + variance) & (variance > 0) & ((flags & 0x6FFF) == 0)
    target, tyc = world.all_world2pix([[RA, DEC], TYC], 0)
    return image, variance, valid, header, world, target, tyc


def calibrate(image, variance, valid, world, tyc, rows, band, isolation=35, tyc_distance=65):
    coords = world.all_world2pix(np.array([[float(r["raStack"]), float(r["decStack"])] for r in rows]), 0)
    mags = np.array([float(r[f"{band}PSFMag"]) for r in rows])
    records = []
    for i, (row, xy, mag) in enumerate(zip(rows, coords, mags)):
        if row["primaryDetection"] != "1" or not 15.5 < mag < 19 or float(row[f"{band}psfQfPerfect"]) < .98:
            continue
        if not np.all((xy > 30) & (xy < image.shape[0] - 30)) or np.linalg.norm(xy - tyc) < tyc_distance:
            continue
        nearby = (np.arange(len(rows)) != i) & (mags > 0) & (mags < mag + 3)
        if nearby.any() and np.min(np.linalg.norm(coords - xy, axis=1)[nearby]) < isolation:
            continue
        x, y = map(round, xy)
        sx, sy = slice(x - 12, x + 13), slice(y - 12, y + 13)
        yy, xx = np.mgrid[y - 12:y + 13, x - 12:x + 13]
        z, v, good = image[sy, sx], variance[sy, sx], valid[sy, sx]
        if good.sum() < 550:
            continue
        bg = np.median(z[good & (np.hypot(xx - xy[0], yy - xy[1]) > 10)])
        flux = np.sum((z - bg)[good])
        if flux <= 0:
            continue

        def prediction(p):
            f, cx, cy, ax, ay, beta, angle, b, bx, by = p
            return f * psf(xx, yy, [cx, cy], [ax, ay, beta, angle]) + b + bx * (xx - x) / 12 + by * (yy - y) / 12

        lower = [0, xy[0] - 1, xy[1] - 1, .7, .7, 1.5, -np.pi, -np.inf, -np.inf, -np.inf]
        upper = [flux * 4, xy[0] + 1, xy[1] + 1, 6, 6, 8, np.pi, np.inf, np.inf, np.inf]
        fit = least_squares(lambda p: ((z - prediction(p)) / np.sqrt(v))[good], [flux, *xy, 2.2, 2.2, 2.8, 0, bg, 0, 0],
                            bounds=(lower, upper), max_nfev=160)
        if not fit.success:
            continue
        f, cx, cy, ax, ay, beta, angle, *_ = fit.x
        records.append({"zp": float(mag + 2.5 * np.log10(f)), "shape": [ax, ay, beta, angle], "shift": [cx - xy[0], cy - xy[1]],
                        "chi2": float(np.mean(fit.fun ** 2))})
    assert len(records) >= 3, (band, len(records))
    return records, coords, mags


def local_fit(image, variance, valid, xy, shape, coords, mags, tyc, degree=2, injected=0.0):
    x, y, r = round(xy[0]), round(xy[1]), 28
    sx, sy = slice(x - r, x + r + 1), slice(y - r, y + r + 1)
    yy, xx = np.mgrid[y - r:y + r + 1, x - r:x + r + 1]
    good, z, v = valid[sy, sx].copy(), image[sy, sx].copy(), variance[sy, sx]
    target = psf(xx, yy, xy, shape)
    z += injected * target
    nuisance = [psf(xx, yy, pos, shape) for pos, mag in zip(coords, mags)
                if mag > 0 and 5 < np.linalg.norm(pos - xy) < r + 16 and np.linalg.norm(pos - tyc) > 2]
    nuisance.append(psf(xx, yy, tyc, shape))
    u, w = (xx - x) / r, (yy - y) / r
    nuisance += [np.ones(xx.shape), u, w] + ([u * u, u * w, w * w] if degree == 2 else [])
    design = np.column_stack([target[good], *[p[good] for p in nuisance]]) / np.sqrt(v[good, None])
    c, _, rank, _ = np.linalg.lstsq(design, z[good] / np.sqrt(v[good]), rcond=None)
    if rank < len(nuisance) + 1:
        return None
    return float(c[0]), float(np.sqrt(np.linalg.inv(design.T @ design)[0, 0]))


def band_limit(cache, band, rows, rng):
    unique = {}
    for row in sorted(rows, key=lambda r: float(r[f"{band}psfQfPerfect"]), reverse=True):
        unique.setdefault(row["objID"], row)
    image, variance, valid, header, world, target, tyc = read_band(cache, band)
    cals, coords, mags = calibrate(image, variance, valid, world, tyc, list(unique.values()), band)
    shapes = np.array([c["shape"] for c in cals])
    shape = shapes[np.argmin([c["chi2"] for c in cals])]
    zps = np.array([c["zp"] for c in cals])
    zp = np.median(zps)
    zp_scatter = 1.4826 * np.median(abs(zps - zp))
    shift = np.median([c["shift"] for c in cals], axis=0)
    coords, target, tyc = coords + shift, target + shift, tyc + shift
    fit = lambda xy, s=shape, degree=2, injected=0.0: local_fit(image, variance, valid, xy, s, coords, mags, tyc, degree, injected)
    flux, error = fit(target)
    controls = []
    tried = 0
    while len(controls) < 100 and tried < 2000:
        angle, distance = rng.uniform(0, 2 * np.pi), rng.uniform(30, 54)
        pos = tyc + distance * np.array([np.cos(angle), np.sin(angle)])
        tried += 1
        if np.linalg.norm(pos - target) < 12 or np.min(np.linalg.norm(coords[(mags > 0) & (mags < 23)] - pos, axis=1)) < 12:
            continue
        result = fit(pos)
        if result is not None:
            controls.append((pos, result[0]))
    assert len(controls) >= 50
    cflux = np.array([c[1] for c in controls])
    centre = np.median(cflux)
    scatter = 1.4826 * np.median(abs(cflux - centre))
    variants = [fit(target, s, degree) for s in shapes for degree in (1, 2)]
    systematic = max(abs(v[0] - flux) for v in variants if v is not None)
    sigma = max(error, scatter)
    fixed = zp - 2.5 * np.log10(max(flux, 0) + 5 * sigma + systematic + abs(centre)) - max(zp_scatter, .03)
    worst = 0.0
    for dx in np.arange(-8, 8.1, 2):
        for dy in np.arange(-8, 8.1, 2):
            if np.hypot(dx, dy) <= 8:
                f = fit(target + [dx, dy])
                if f is not None:
                    worst = max(worst, max(f[0], 0) + 5 * max(f[1], scatter) + systematic + abs(centre))
    region = zp - 2.5 * np.log10(worst) - max(zp_scatter, .03)
    injections = {}
    for mag in (19, 20, 21, 22, 23):
        amount = 10 ** ((zp - mag) / 2.5)
        hits = 0
        for pos, _ in controls[:50]:
            got = fit(pos, injected=amount)[0] - centre
            hits += got > 5 * sigma and .5 * amount < got < 1.5 * amount
        injections[str(mag)] = f"{hits}/50"
    return {"exptime_s": header["EXPTIME"], "calibrators": len(cals), "zero_point": round(float(zp), 3),
            "zero_point_scatter_mag": round(float(zp_scatter), 3), "signed_flux_adu": round(flux, 1), "formal_sigma_adu": round(error, 1),
            "control_median_adu": round(float(centre), 1), "control_scatter_adu": round(float(scatter), 1),
            "model_systematic_adu": round(float(systematic), 1), "limit_fixed_position_ab": round(float(fixed), 2),
            "limit_2arcsec_region_ab": round(float(region), 2), "injections_recovered": injections}


def main():
    cache, out = Path(sys.argv[1]), Path(sys.argv[2])
    cache.mkdir(parents=True, exist_ok=True)
    rows, cal_sha, pixels = download(cache)
    rng = np.random.default_rng(8102026)
    bands = {}
    for band in "grizy":
        bands[band] = band_limit(cache, band, rows, rng)
        print(band, bands[band], flush=True)
    g, r = bands["g"]["limit_2arcsec_region_ab"], bands["r"]["limit_2arcsec_region_ab"]
    kp_q = min(0.25 * g + 0.75 * r, 0.3 * g + 0.7 * r) - 0.2
    peak = json.loads(Path(sys.argv[3]).read_text())["peak_kp"] + 0.3
    res = {"ra_deg": RA, "dec_deg": DEC, "calibrator_catalogue_sha256": cal_sha, "cutout_pixel_sha256": pixels,
           "limit": "max(flux, 0) + 5 max(sigma, control scatter) + model systematic + |control median|, AB", "bands": bands,
           "quiescent_kp_limit": round(kp_q, 2), "amplitude_mag_at_least": round(kp_q - peak, 2),
           "amplitude_factor_at_least": round(10 ** (0.4 * (kp_q - peak)), 1)}
    print({k: res[k] for k in ("quiescent_kp_limit", "amplitude_mag_at_least", "amplitude_factor_at_least")})
    out.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
