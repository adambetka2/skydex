"""Offline sensitivity check for DESI 2305843022006328308. Requires NumPy, SciPy and Astropy."""

from pathlib import Path

import numpy as np
from astropy.constants import GM_sun, R_sun
from astropy.time import Time
from scipy.ndimage import gaussian_filter1d

HERE = Path(__file__).resolve().parent
DESI = 503.493369
MID = 2459711.688938866  # BJD_TDB, exposure 134274
PERIOD = 7.0
ECC = 0.5
PRIMARY, COMPANION, RADIUS = 1.25, 1.4, 1.51
SIN_I = np.sin(np.deg2rad(80))
C = 299792.458
A_RSUN = (
    GM_sun.value * (PRIMARY + COMPANION) * (PERIOD * 86400 / (2 * np.pi)) ** 2
) ** (1 / 3) / R_sun.value
K = (
    2
    * np.pi
    * A_RSUN
    * R_sun.value
    / (PERIOD * 86400 * 1000)
    * COMPANION
    / (PRIMARY + COMPANION)
    * SIN_I
    / np.sqrt(1 - ECC**2)
)


def table(name):
    return np.loadtxt(HERE / name, delimiter=",", skiprows=1, unpack=True)


def orbit(days):
    """Assume maximum recession at periastron at the DESI midpoint."""
    mean = 2 * np.pi * days / PERIOD
    E = mean
    for _ in range(12):
        E = E - (E - ECC * np.sin(E) - mean) / (1 - ECC * np.cos(E))
    np.testing.assert_allclose(E - ECC * np.sin(E), mean, atol=1e-10)
    cosnu = (np.cos(E) - ECC) / (1 - ECC * np.cos(E))
    return K * (cosnu + ECC), A_RSUN * (1 - ECC * np.cos(E)), cosnu


def days_from_desi(tcb):
    return Time(2455197.5, tcb, format="jd", scale="tcb").tdb.jd - MID


def check_rvs(systemic):
    wave, flux, ivar = table("desi.csv")
    nm, *visits = table("rvs.csv")
    assert len(wave) == 550 and np.all(ivar > 0) and len(nm) == 961
    continuum = np.polyval(np.polyfit(wave, flux, 1, w=np.sqrt(ivar)), wave)
    template = gaussian_filter1d(flux / continuum, 1.5)

    def shifted(rv):
        return np.interp(10 * nm * (1 + DESI / C) / (1 + rv / C), wave, template)

    steady = shifted(DESI)
    distance2 = delta = 0.0
    for i, t in enumerate([1916.5488725743255, 2608.7402179063242]):
        y, err = visits[2 * i : 2 * i + 2]
        assert np.all(err > 0)
        velocity = systemic + orbit(days_from_desi(t))[0]
        model = shifted(velocity)
        distance2 += np.sum(((model - steady) / err) ** 2)
        delta += np.sum(((y - model) / err) ** 2 - ((y - steady) / err) ** 2)
        print(
            "RVS predicted velocity and median error per flux bin",
            velocity,
            np.median(err),
        )
    print("Combined nominal separation and delta chi-square", np.sqrt(distance2), delta)
    np.testing.assert_allclose(
        [np.sqrt(distance2), delta], [0.12782, 0.00314], atol=0.0001
    )


def check_light():
    t, mag, snr = table("gaia_g.csv")
    velocity, r, cosnu = orbit(days_from_desi(t))
    tidal = (
        -2
        / 3
        * 1.30
        * (COMPANION / PRIMARY)
        * (RADIUS / r) ** 3
        * (1 - 3 * SIN_I**2 * (1 - cosnu**2))
    )
    dm = tidal + 2.5 / np.log(10) * 4 * velocity / C
    weights = (snr * np.log(10) / 2.5) ** 2

    def chi(y):
        return np.sum(weights * (y - np.average(y, weights=weights)) ** 2)

    delta = chi(mag - dm) - chi(mag)
    print(
        "Gaia transits, observed and modeled RMS (mmag), delta chi-square",
        len(t),
        1000 * mag.std(),
        1000 * dm.std(),
        delta,
    )
    assert len(t) == 86 and abs(delta - 1.752) < 0.005
    sector, count, *terms = table("tess.csv")
    scale = np.sum(terms[::2], axis=1) / np.sum(terms[1::2], axis=1)
    print(
        "TESS sectors, cadences and model scales with 0, 4, 10 components",
        len(sector),
        count.sum(),
        scale,
    )
    assert len(np.unique(sector)) == 12 and count.sum() == 53628
    np.testing.assert_allclose(scale, [3.2222, -0.8200, -2.0797], atol=0.0001)


if __name__ == "__main__":
    v = orbit(np.linspace(-255.8, 255.8, 1001) / 86400)[0]
    gamma = DESI - v.mean()
    print(
        "K, systemic RV and velocity span during exposure (km/s)", K, gamma, np.ptp(v)
    )
    # Upper systemic RV of a bound star in the preceding audit's heavy halo at 6.34 kpc.
    threshold = 380.244634
    nu = np.arccos((DESI - threshold) / K - ECC)
    E = 2 * np.arctan(np.sqrt((1 - ECC) / (1 + ECC)) * np.tan(nu / 2))
    print("Fraction of orbit above required offset", (E - ECC * np.sin(E)) / np.pi)
    print("Model RV at 6-hour intervals", gamma + orbit(np.arange(5) / 4)[0])
    check_rvs(gamma)
    check_light()
