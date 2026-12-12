#!/usr/bin/env python3
"""Standalone numpy-only verifier for TYC 7060-1284-1 (Gaia DR4 2900973541973793792).

Reads the 53 Gaia DR4 radial velocities from velocities.csv in the same folder
and recomputes the weighted Keplerian RV fit (K, gamma, chi2) and the winter
2026-2027 velocity forecast using the published Gaia DR4 orbital elements.
"""
from __future__ import annotations

import csv
import datetime as dt
from pathlib import Path
import numpy as np

P = 3012.7514913161517
E = 0.08099414514956167
W = np.radians(25.56320137109689)
TP = -966.2274898467558
D0 = dt.datetime(2017, 7, 2, 9)


def rv_model(t: np.ndarray, K: float, g: float) -> np.ndarray:
    m = np.mod(2.0 * np.pi * (t - TP) / P, 2.0 * np.pi)
    E_anom = m.copy()
    for _ in range(50):
        E_anom = E_anom - (E_anom - E * np.sin(E_anom) - m) / (1.0 - E * np.cos(E_anom))
    f = 2.0 * np.arctan2(np.sqrt(1.0 + E) * np.sin(E_anom / 2.0), np.sqrt(1.0 - E) * np.cos(E_anom / 2.0))
    return g + K * (np.cos(f + W) + E * np.cos(W))


def main() -> None:
    rows = list(csv.DictReader((Path(__file__).with_name('velocities.csv')).open()))
    t = np.array([float(r['days_since_J2017.5']) for r in rows])
    v = np.array([float(r['rv_kms']) for r in rows])
    s = np.array([float(r['rv_err_kms']) for r in rows])

    X = np.c_[rv_model(t, 1.0, 0.0), np.ones_like(t)]
    W_inv = 1.0 / (s ** 2)
    cov = np.linalg.inv(X.T @ (X * W_inv[:, None]))
    K, gamma = cov @ (X.T @ (W_inv * v))
    chi2 = float(np.sum(W_inv * (v - rv_model(t, K, gamma)) ** 2))

    print(f'N = {len(t)} Gaia velocities, span = {t.max() - t.min():.1f} d (P/span = {P / (t.max() - t.min()):.2f}x)')
    print(f'K = {K:.2f} +/- {cov[0, 0] ** 0.5:.2f} km/s, gamma = {gamma:.2f} km/s, chi2 = {chi2:.1f} for {len(t) - 2} dof')
    for iso in ('2026-12-15', '2027-03-15'):
        dt_days = (dt.datetime.fromisoformat(iso) - D0).days
        pred = float(rv_model(np.array([dt_days]), K, gamma)[0])
        print(f'Forecast {iso}: {pred:.1f} km/s')


if __name__ == '__main__':
    main()
