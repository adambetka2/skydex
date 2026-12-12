"""Seasonal eclipse timing with a TESS template and night-level bootstrap."""

from dataclasses import dataclass
from io import BytesIO
import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.utils import iers
import pandas as pd
from astropy.time import Time

iers.conf.auto_download = False
NBOOT = 399
RNG = 437393233


def nearest(phase, center):
    return (phase - center + 0.5) % 1 - 0.5


def conjunction_mask(phase, which, centers):
    j = int(which) - 1
    distance = abs(nearest(phase, centers[j]))
    return (distance < 0.175) & (distance <= abs(nearest(phase, centers[1 - j])))


@dataclass
class Clock:
    t0: float
    period: float
    phase: np.ndarray
    model: np.ndarray
    centers: np.ndarray
    ztf: bool = False

    @property
    def shifts(self):
        if self.ztf:
            return np.arange(-75, 75.01, 0.5)
        near = abs(nearest(self.centers[0], self.centers[1]))
        bound = (
            np.floor(
                min(75, 0.09 * self.period * 1440, 0.35 * near * self.period * 1440) * 2
            )
            / 2
        )
        if bound < 2:
            raise ValueError("timing search range is shorter than two minutes")
        return np.arange(-bound, bound + 0.25, 0.5)


def prepare_asas(body: bytes, clock: Clock) -> pd.DataFrame:
    """Screen and normalize the ASAS-SN sub_ref exposures by instrument group."""
    T0, PER, X, Y = clock.t0, clock.period, clock.phase, clock.model
    d = pd.read_csv(BytesIO(body), comment="#")
    d = d[(d.native_quality == 0) & (d.good_image == 1)].copy()
    d = d[
        np.isfinite(d.bjd)
        & np.isfinite(d.flux_mjy)
        & np.isfinite(d.flux_err_mjy)
        & (d.flux_err_mjy > 0)
    ].copy()
    d["year"] = (
        Time(d.bjd.to_numpy(), format="jd", scale="tdb")
        .to_datetime()
        .astype("datetime64[Y]")
        .astype(int)
        + 1970
    )
    d["phi"] = (d.bjd - T0) / PER % 1
    d["night"] = np.floor(d.bjd).astype(int)
    d["group"] = (
        d["band"] + "_" + d["camera"] + "_" + d["field"] + "_" + d["reference_id"]
    )
    groups = []
    for _, g in d.groupby("group"):
        if len(g) < 12:
            continue
        med = g.flux_mjy.median()
        if med <= 0:
            continue
        g = g.copy()
        g["rel"] = g.flux_mjy / med
        g["ferr"] = g.flux_err_mjy / med
        y = g.rel.to_numpy()
        x = np.interp(g.phi, X, Y, period=1)
        a = np.linalg.lstsq(
            np.column_stack([np.ones(len(x)), x - x.mean()]), y, rcond=None
        )[0]
        resid = y - a[0] - a[1] * (x - x.mean())
        mad = max(
            1.4826 * np.median(abs(resid - np.median(resid))), np.median(g.ferr), 0.003
        )
        g = g[abs(resid - np.median(resid)) < 6 * mad].copy()
        g["scatter"] = mad
        groups.append(g)
    if not groups:
        raise ValueError("No usable ASAS-SN instrument groups")
    return pd.concat(groups).sort_values("bjd").reset_index(drop=True)


def prepare_ztf(body: bytes, info: dict, c: Clock) -> pd.DataFrame:
    """Select, deduplicate and convert Palomar mid-exposures to BJD TDB."""
    d = pd.read_csv(BytesIO(body))
    star = SkyCoord(info["ra"], info["dec"], unit="deg")
    fields = (
        d.groupby("oid")
        .agg({"ra": "median", "dec": "median", "mjd": "count"})
        .rename(columns={"mjd": "n"})
    )
    fields["distance_arcsec"] = star.separation(
        SkyCoord(fields.ra, fields.dec, unit="deg")
    ).arcsec
    d = d[
        (d.oid.isin(fields.index[fields.distance_arcsec <= 1.5]))
        & (d.catflags == 0)
        & np.isfinite(d.mag)
        & np.isfinite(d.magerr)
        & (d.magerr > 0)
    ].copy()
    d["separation"] = d.oid.map(fields.distance_arcsec)
    d = (
        d.sort_values(["separation", "magerr"])
        .drop_duplicates(["filtercode", "expid"])
        .sort_values("mjd")
        .reset_index(drop=True)
    )
    if not len(d):
        raise ValueError("No usable ZTF observations")
    palomar = EarthLocation.from_geodetic(
        -116.8598 * u.deg, 33.3573 * u.deg, 1706 * u.m
    )
    t = (
        Time(d.mjd.to_numpy(), format="mjd", scale="utc", location=palomar)
        + d.exptime.to_numpy() / 2 * u.s
    )
    d["bjd"] = (t.tdb + t.light_travel_time(star)).jd
    d["year"] = t.utc.to_datetime().astype("datetime64[Y]").astype(int) + 1970
    d["night"] = np.floor(d.bjd).astype(int)
    d["phi"] = (d.bjd - c.t0) / c.period % 1
    d["group"] = d.oid.astype(str)
    pieces = []
    for _, g in d.groupby("group"):
        if len(g) < 12:
            continue
        g = g.copy()
        g["rel"] = 10 ** (-0.4 * (g.mag - g.mag.median()))
        g["ferr"] = g.rel * np.log(10) * 0.4 * g.magerr
        x = np.interp(g.phi, c.phase, c.model, period=1)
        y = g.rel.to_numpy()
        design = np.c_[np.ones(len(x)), x - x.mean()]
        resid = y - design @ np.linalg.lstsq(design, y, rcond=None)[0]
        mad = max(
            1.4826 * np.median(abs(resid - np.median(resid))), g.ferr.median(), 0.003
        )
        g = g[abs(resid - np.median(resid)) < 6 * mad].copy()
        g["scatter"] = mad
        if len(g):
            pieces.append(g)
    if not pieces:
        raise ValueError("No usable ZTF observations")
    return pd.concat(pieces).sort_values("bjd").reset_index(drop=True)


def peak_position(values, SHIFT):
    ix = np.argmax(values, axis=1)
    out = SHIFT[ix].copy()
    i = np.flatnonzero((ix > 0) & (ix < len(SHIFT) - 1))
    k = ix[i]
    v0, v1, v2 = values[i, k - 1], values[i, k], values[i, k + 1]
    denom = v0 - 2 * v1 + v2
    ok = denom < 0
    out[i[ok]] += np.clip(0.5 * (v0[ok] - v2[ok]) / denom[ok], -1, 1) * (
        SHIFT[1] - SHIFT[0]
    )
    return out


def fit_ground(g: pd.DataFrame, which: str, year: int, clock: Clock) -> dict | None:
    PER, X, Y, C, SHIFT = (
        clock.period,
        clock.phase,
        clock.model,
        clock.centers,
        clock.shifts,
    )
    if which != "both":
        g = g[conjunction_mask(g.phi, which, C)]
    g = g.groupby("group").filter(lambda x: len(x) >= 7).copy()
    n = len(g)
    nights, ni, nper = np.unique(
        g.night.to_numpy(), return_inverse=True, return_counts=True
    )
    if n < 22 or len(nights) < 14:
        return None
    unitfrac = 1 / nper[ni]
    w = unitfrac / (g.scatter.to_numpy() ** 2 + g.ferr.to_numpy() ** 2)
    phase = g.phi.to_numpy()
    mats = np.interp((phase[:, None] - SHIFT[None, :] / (PER * 1440)), X, Y, period=1)
    # Normalize template once only for conditioning; group-specific intercepts handle its offset.
    mats = (mats - np.mean(Y)) / np.ptp(Y)
    yy = g.rel.to_numpy()
    boot = np.random.default_rng(RNG + year).multinomial(
        len(nights), [1 / len(nights)] * len(nights), size=NBOOT
    )
    mult = np.vstack([np.ones(len(nights)), boot])
    curve = np.zeros((NBOOT + 1, len(SHIFT)))
    for grp in np.unique(g.group):
        sel = g.group.to_numpy() == grp
        z = mats[sel]
        wt = w[sel]
        b = ni[sel]
        y = yy[sel]
        y = y - np.average(y, weights=wt)

        def by_night(q):
            q = np.atleast_2d(q)
            if q.shape[0] != len(wt):
                q = q.T
            a = np.zeros((len(nights), q.shape[1]))
            np.add.at(a, b, q * wt[:, None])
            return mult @ a

        ww = np.maximum(by_night(np.ones(len(wt))), 1e-20)
        wy = by_night(y)
        wx = by_night(z)
        dxy = by_night(z * y[:, None]) - wx * wy / ww
        dxx = np.maximum(by_night(z * z) - wx**2 / ww, 1e-20)
        curve += np.maximum(dxy, 0) ** 2 / dxx
    shifts = peak_position(curve, SHIFT)
    q16, q50, q84 = np.percentile(shifts[1:], [16, 50, 84])
    # Effective time approximated by the slope-squared sensitivity in the template, including cadence weights.
    slope = np.interp(phase - shifts[0] / (PER * 1440), X, np.gradient(Y, X), period=1)
    teff = float(np.average(g.bjd, weights=w * slope * slope))
    edge_limit = max(0.5, float(SHIFT[-1]) - 2)
    edge = float(np.mean(abs(shifts[1:]) > edge_limit))
    return dict(
        year=year,
        conjunction=which,
        bjd_effective=teff,
        shift_min=shifts[0],
        bootstrap_sd_min=np.std(shifts[1:], ddof=1),
        q16_shift=q16,
        q50_shift=q50,
        q84_shift=q84,
        sigma68_min=(q84 - q16) / 2,
        bootstrap_edge_fraction=edge,
        n_frames=n,
        n_nights=len(nights),
        n_groups=g.group.nunique(),
        usable=(edge < 0.1 and 0.5 * (q84 - q16) < 30 and abs(shifts[0]) < edge_limit),
    )


def timing_kernel(d, row, clock):
    PER, X, Y, C = clock.period, clock.phase, clock.model, clock.centers
    g = d[d.year == row.year].copy()
    if row.conjunction != "both":
        g = g[conjunction_mask(g.phi, row.conjunction, C)]
    g = g.groupby("group").filter(lambda a: len(a) >= 7).reset_index(drop=True)
    cnt = g.groupby("night").night.transform("size").to_numpy()
    w = 1 / cnt / (g.scatter.to_numpy() ** 2 + g.ferr.to_numpy() ** 2)
    phase = g.phi.to_numpy() - row.shift_min / (PER * 1440)
    x = np.interp(phase, X, Y, period=1)
    dx = np.interp(phase, X, np.gradient(Y, X), period=1)
    tt = g.bjd.to_numpy()
    yy = g.rel.to_numpy()
    kernel = np.zeros(len(g))
    for grp in pd.unique(g.group):
        j = g.group.to_numpy() == grp
        mat = np.column_stack([np.ones(j.sum()), x[j] - np.average(x[j], weights=w[j])])
        wm = mat * np.sqrt(w[j, None])
        amp = max(0.0, np.linalg.lstsq(wm, yy[j] * np.sqrt(w[j]), rcond=None)[0][1])
        der = amp * dx[j]
        proj = np.linalg.lstsq(wm, der * np.sqrt(w[j]), rcond=None)[0]
        kernel[j] = w[j] * (der - mat @ proj) * der
    norm = kernel.sum()
    if not np.isfinite(norm) or norm <= 0:
        raise ValueError(
            f"No timing information for {row.year}, eclipse {row.conjunction}"
        )
    kernel = kernel / norm
    return tt, kernel
