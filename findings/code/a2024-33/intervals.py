"""Cross-check the Sherpa power law, profile errors and fold predictions into the early exposures."""

from astropy.io import fits
import numpy as np
import pandas as pd
from scipy.optimize import minimize, brentq
from scipy.special import xlogy
from scipy.stats import chi2
from sherpa.astro import xspec as xs

xs.set_xsabund("wilm")
absorber = xs.XSTBabs()


def response(visit):
    name = f"o{visit}r30"
    a = fits.getdata(name + ".corr.arf", 1)
    r = fits.getdata(name + ".rmf", 1)
    assert np.all(a["ENERG_LO"] == r["ENERG_LO"]) and np.all(
        a["ENERG_HI"] == r["ENERG_HI"]
    )
    mat = np.zeros((1024, len(a)))
    for j, (start, size, vals) in enumerate(zip(r["F_CHAN"], r["N_CHAN"], r["MATRIX"])):
        tail = 0
        for first, n in zip(start, size):
            mat[first - 1 : first - 1 + n, j] = vals[tail : tail + n]
            tail += n
        assert tail == len(vals)
    exposure = fits.getheader(name + ".pi", 1)["EXPOSURE"]
    return (
        a["ENERG_LO"].astype(float),
        a["ENERG_HI"].astype(float),
        mat * a["SPECRESP"].astype(float) * exposure,
    )


visits = [27423, 27421, 27363, 27422]
resp = [response(i) for i in visits]
lo, hi = resp[0][:2]
assert all(np.array_equal(r[0], lo) and np.array_equal(r[1], hi) for r in resp)
center = (lo + hi) / 2
band = (center >= 0.5) & (center < 7)


def photons(gamma):
    p = 1 - gamma
    if abs(p) < 1.0e-8:
        return np.log(hi / lo)
    return lo**p * np.expm1(p * np.log(hi / lo)) / p


def transmission(nh):
    return absorber.calc([nh], lo, hi)


def flux(photons):
    return np.dot(photons[band], center[band]) * 1.602176634e-9 * 1e13


def dev(n, mu):
    return 2 * (mu - n + xlogy(n, n) - xlogy(n, mu)).sum(axis=-1)


def wstat(n, d, a, s):
    # Profile a separate Poisson background mean in the off region of each bin.
    q = (1 + a) * s - a * (n + d)
    b = (np.sqrt(q * q + 4 * (1 + a) * a * d * s) - q) / (2 * (1 + a) * a)
    return dev(n, s + a * b) + dev(d, b)


def bins(k, coarse=False):
    t = pd.read_csv(f"pi{visits[k]}.csv")
    use = t["mask"].to_numpy()
    assert np.array_equal(np.where(use)[0], np.arange(34, 480))
    idx = (
        np.flatnonzero(t.group[use] == 1) if not coarse else np.arange(0, use.sum(), 16)
    )

    def take(arr):
        return np.add.reduceat(arr[use], idx, axis=0)

    return take(t.on.to_numpy()), take(t.off.to_numpy()), t.alpha[0], take(resp[k][2])


data = [bins(k) for k in [0, 1]]
fit = (
    pd.read_csv("fits.csv")
    .query('tag=="standard" and model=="PL"')
    .reset_index(drop=True)
)
nh = fit.NH_1e22[0]
for k in (0, 1):
    ph = transmission(nh) * photons(fit["shape"][k]) * fit.norm[k]
    t = pd.read_csv(f"pi{visits[k]}.csv")
    pred = resp[k][2] @ ph
    print("Independent count check", visits[k], abs(pred - t.PL).max(), flux(ph))
    np.testing.assert_allclose(pred, t.PL, rtol=1e-4, atol=1.0e-6)
    np.testing.assert_allclose(flux(ph), fit.absorbed_05_7[k] * 1e13, rtol=0.003)

# Use a fine grid of XSPEC optical depths, interpolated in log T. Check the
# recovered optimum against the separate Sherpa/XSPEC fit below.
grid = np.linspace(0, 2, 201)
logs = np.log(np.maximum([transmission(n) for n in grid], 1.0e-120))


def absorb(nh):
    x = nh * 100
    i = min(int(x), 199)
    return np.exp(logs[i] * (1 - x + i) + logs[i + 1] * (x - i))


def model(p, k, intrinsic=False):
    tb = absorb(p[0])
    ph = photons(p[1 + k])
    return ph * tb * (p[3 + k] / flux(ph if intrinsic else ph * tb))


def statistic(p, source=data, intrinsic=False):
    return sum(
        wstat(n, d, a, respbin @ model(p, k, intrinsic))
        for k, (n, d, a, respbin) in enumerate(source)
    )


guess = np.r_[nh, fit["shape"], fit.absorbed_05_7 * 1e13]
bounds = [(0.067, 2), (0.5, 4), (0.5, 4), (0.3, 15), (0.3, 15)]
best = minimize(statistic, guess, method="L-BFGS-B", bounds=bounds, tol=1.0e-10)
print("Independent W, parameters", best.fun, best.x)
assert abs(best.fun - fit.W[0]) < 0.02 and abs(best.x - guess).max() < 0.01
base = best.x
intrinsic = base.copy()
intrinsic[3:] = [flux(model(base, k) / absorb(base[0])) for k in (0, 1)]
assert abs(statistic(intrinsic, intrinsic=True) - best.fun) < 1.0e-4
out = []
for j, key in enumerate(
    [
        "NH22",
        "gamma29",
        "gamma31",
        "F29",
        "F31",
        "I29",
        "I31",
        "gamma31_minus_gamma29",
        "F31_over_F29",
    ]
):
    unabsorbed = j in (5, 6)
    start = intrinsic if unabsorbed else base
    i = [0, 1, 2, 3, 4, 3, 4, 2, 4][j]

    def profile(value):
        def at(x):
            p = np.insert(x, i, value)
            if j == 7:
                p[2] += p[1]
            if j == 8:
                p[4] *= p[3]
            return statistic(p, intrinsic=unabsorbed)

        opt = minimize(
            at,
            np.delete(start, i),
            method="L-BFGS-B",
            bounds=bounds[:i] + bounds[i + 1 :],
            tol=1.0e-9,
        )
        assert opt.success or np.linalg.norm(opt.jac) < 0.005, opt
        return opt.fun - best.fun - chi2.ppf(0.90, 1)

    v = start[i] if j < 7 else base[2] - base[1] if j == 7 else base[4] / base[3]
    lower, upper = bounds[i] if j < 7 else (-0.5, 1.2) if j == 7 else (0.32, 1.4)
    low = lower if profile(lower) < 0 else brentq(profile, lower, v, xtol=1.0e-5)
    high = brentq(profile, v, upper, xtol=1.0e-5)
    print(key, v, low, high, flush=True)
    out.append([key, v, low, high])
pd.DataFrame(out, columns=["parameter", "best", "low90", "high90"]).to_csv(
    "profile.csv", index=False
)

# Diagnostic on fixed PI bins, not chosen to have equal counts. Simulate
# Poisson source and off counts at the fitted model; refit every simulation.
fixed = [bins(k, True) for k in (0, 1)]


def solve(d):
    opt = minimize(
        statistic, base, args=(d,), method="L-BFGS-B", bounds=bounds, tol=1.0e-7
    )
    assert opt.success, opt
    return opt


fixed_best = solve(fixed)
rng = np.random.default_rng(2742327421)


def fake():
    sim = []
    for k, (n, d, a, m) in enumerate(fixed):
        signal = m @ model(fixed_best.x, k)
        sim.append((rng.poisson(signal + a * d), rng.poisson(d), a, m))
    return solve(sim).fun


sim = np.array([fake() for _ in range(999)])
print(
    "Fixed bins",
    fixed_best.x,
    "W",
    fixed_best.fun,
    "dof",
    sum(len(d[0]) for d in fixed) - 5,
    "bootstrap tail",
    (1 + sum(sim >= fixed_best.fun)) / (len(sim) + 1),
)
for k in [0, 1]:
    early = sum((r[2][34:480] @ model(base, k)).sum() for r in resp[2:])
    print(
        "Assuming",
        visits[k],
        "shape and flux, early counts",
        early,
        "zero-count 95% upper flux",
        base[3 + k] * (-np.log(0.05)) / early,
        "in 1e-13 cgs",
    )
