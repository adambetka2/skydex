"""Check which Gaia source fades in the TESS eclipse windows fixed by ZTF."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from replay import delay  # noqa: E402

HOST = "429610017964782976"
REF = 2458500.0
CENTERS = np.array([0.185, 0.685])
INK = "#102C44"
TEAL = "#067B79"
WARM = "#BF4B17"
SLATE = "#465F74"
LINE = "#DEE7EC"


def read_csv(path):
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def visits(table, sid):
    t, flux = np.array(
        [
            [float(r["g_obs_time"]), float(r["g_flux"])]
            for r in table
            if r["source_id"] == sid
            and float(r["g_n_obs"]) >= 5
            and float(r["g_flux"]) > 0
            and float(r["g_flux_error"]) > 0
            and np.isfinite(float(r["g_obs_time"]))
        ]
    ).T
    bjd = Time(t + 2455197.5, format="jd", scale="tcb").tdb.jd
    data = np.c_[bjd, flux][np.argsort(bjd)]
    cut = np.flatnonzero(np.diff(data[:, 0]) > 60 / 86400) + 1
    return np.array([np.median(g, axis=0) for g in np.split(data, cut)]).T


def from_archive(catalog, epochs):
    cat = read_csv(catalog)
    coord = SkyCoord(
        [float(r["ra"]) for r in cat], [float(r["dec"]) for r in cat], unit="deg"
    )
    ids = [r["source_id"] for r in cat]
    sep = coord[ids.index(HOST)].separation(coord).arcsec
    order = np.argsort(sep)
    mean = np.array([float(r["phot_g_mean_flux"]) for r in cat])
    norm = mean[order[0]]
    field = [(ids[i], sep[i], mean[i] / norm) for i in order[1:]]
    data = read_csv(epochs)
    t, flux = visits(data, HOST)
    tn, fn = visits(data, field[0][0])
    dt = (tn[None, :] - t[:, None]) * 86400
    idx = np.argmin(abs(dt), axis=1)
    seconds = dt[np.arange(len(t)), idx]
    ok = abs(seconds) <= 60
    if len(set(idx[ok])) != ok.sum():
        raise ValueError("Repeated match to a neighbor transit")
    return field, np.c_[
        t - REF,
        flux / norm,
        np.where(ok, seconds, np.nan),
        np.where(ok, fn[idx] / norm, np.nan),
    ]


def phases(days):
    """Fit the residual linear ephemeris using only ZTF, then apply it to Gaia."""
    model = json.loads((ROOT.parent / "gaia.json").read_text())
    t, shift, err, pred = np.array(
        [
            [
                float(r[k])
                for k in ("bjd_effective", "shift_min", "error_min", "predicted_min")
            ]
            for r in read_csv(ROOT.parent / "annual.csv")
            if r["survey"] == "ZTF"
        ]
    ).T
    design = np.c_[np.ones(len(t)), (t - REF) / 365.25]
    offset, rate = np.linalg.lstsq(
        design / err[:, None], (shift - pred) / err, rcond=None
    )[0]
    minutes = offset + rate * days / 365.25 + delay(days + REF, model)
    return ((days - minutes / 1440) / float(model["inner_days"])) % 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, nargs=2, metavar=("CATALOG", "EPOCHS"))
    parser.add_argument("--plot", type=Path, help="Output .webp or .png")
    args = parser.parse_args()
    field = [
        (r["source_id"], float(r["sep_arcsec"]), float(r["relative_mean_g"]))
        for r in read_csv(ROOT / "field.csv")
    ]
    data = np.loadtxt(ROOT / "visits.csv", delimiter=",", skiprows=1)
    if args.archive:
        expected, actual = from_archive(*args.archive)
        if [r[0] for r in field] != [r[0] for r in expected]:
            raise ValueError("Different Gaia neighbors")
        np.testing.assert_allclose(
            [r[1:] for r in field], [r[1:] for r in expected], atol=1e-8
        )
        for j, tol in enumerate([1e-8, 2e-7, 0.001, 2e-8]):
            np.testing.assert_allclose(data[:, j], actual[:, j], atol=tol, rtol=0)
        print("Archive inputs reproduce the derived visits and field.")
    days, flux, dt, near = data.T
    phase = phases(days)
    dist = abs((phase[:, None] - CENTERS + 0.5) % 1 - 0.5)
    out = dist.min(axis=1) > 0.15
    first, second = (dist <= 0.045).T
    inc = first | second
    paired = np.isfinite(near) & (abs(dt) <= 60)
    windows = (out, first, second)
    counts = [int(mask.sum()) for mask in windows]
    matches = [int((mask & paired).sum()) for mask in windows]
    baseline = np.median(flux[out])
    loss = 100 * (
        1 - np.array([np.median(flux[mask]) for mask in windows[1:]]) / baseline
    )
    neighbor = np.array([np.median(near[mask & paired]) for mask in windows])
    near_change = 100 * (neighbor[1:] / neighbor[0] - 1)
    budget = 100 * sum(r[2] for r in field) / baseline
    np.testing.assert_equal(
        [len(field), len(data), *counts, *matches], [5, 110, 41, 6, 11, 29, 5, 11]
    )
    np.testing.assert_allclose(
        [*loss, budget, *near_change],
        [4.90348, 5.86713, 1.93009, 0.72638, 0.61067],
        atol=0.0001,
    )
    print(
        f"Gaia G, {len(data)} visits. Baseline and two eclipse windows {counts}, matched {matches}"
    )
    print(
        f"Median losses {loss[0]:.2f}% and {loss[1]:.2f}%. Five neighbors combined {budget:.2f}%."
    )
    print(
        f"Neighbor at {field[0][1]:.2f} arcsec, median shifts {near_change[0]:+.2f}% and {near_change[1]:+.2f}%."
    )
    if args.plot:
        plot(args.plot, phase, inc, flux / baseline, loss, budget)


def plot(path, phase, inc, flux, loss, budget):
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.ticker import PercentFormatter

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": INK,
            "axes.labelcolor": SLATE,
            "xtick.color": SLATE,
            "ytick.color": SLATE,
        }
    )
    fig = plt.figure(figsize=(11.8, 6.9), facecolor="white")

    def label(x, y, text, size=11, color=SLATE, weight="normal", **kw):
        fig.text(x, y, text, fontsize=size, color=color, weight=weight, **kw)

    label(0.059, 0.928, "TIC 83624200    /    SOURCE CHECK", 11.5, TEAL, "bold")
    label(0.058, 0.847, "Both eclipses trace the bright Gaia source", 23, INK, "bold")
    label(
        0.059,
        0.793,
        "The five neighbors within 15″ have less combined mean flux than the target loses in either eclipse.",
        12,
    )
    label(0.061, 0.675, "110 Gaia visits to the target", 14, INK, "bold")
    label(0.648, 0.675, "How much light disappears?", 14, INK, "bold")
    label(
        0.061, 0.629, "Eclipse windows predicted from ZTF timing and TESS phases", 10.4
    )
    label(0.648, 0.629, "Fraction of the target’s out-of-eclipse flux", 10.4)
    a = fig.add_axes([0.104, 0.285, 0.470, 0.288])
    b = fig.add_axes([0.65, 0.278, 0.279, 0.307])
    for ax in (a, b):
        for edge in ax.spines.values():
            edge.set_visible(False)
        ax.tick_params(length=0, pad=7, labelsize=10)
    a.set_xlim(0, 1)
    a.set_ylim(-7.05, 1.1)
    a.set_yticks([-6, -4, -2, 0])
    a.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    a.grid(axis="y", color=LINE, zorder=0)
    for center in CENTERS:
        a.axvspan(center - 0.045, center + 0.045, color="#D8F1ED", zorder=0)
    a.axhline(0, color="#A9BECB", lw=0.9)
    for sel, c in [
        (~inc, INK),
        (inc, TEAL),
    ]:
        a.scatter(
            phase[sel],
            100 * (flux[sel] - 1),
            s=24,
            c=c,
            edgecolor="white",
            linewidth=0.4,
            alpha=0.93,
            zorder=3,
        )
    a.set_xlabel("Phase of the 0.26039-day orbit", labelpad=9, fontsize=10.5)
    b.set_xlim(0, 6.8)
    b.set_ylim(-0.5, 2.72)
    b.set_xticks([])
    b.set_yticks([])
    for y, title, value, c in [
        (2, "First eclipse", loss[0], TEAL),
        (1, "Second eclipse", loss[1], TEAL),
        (0, "All five neighbors combined", budget, WARM),
    ]:
        b.text(0, y + 0.205, title, color=INK, fontsize=11, va="bottom")
        b.barh(y, value, height=0.24, color=c)
        b.text(
            value + 0.13,
            y,
            f"{value:.2f}%",
            weight="bold",
            color=c,
            fontsize=11.6,
            va="center",
        )
    fig.add_artist(
        plt.Line2D(
            [0.059, 0.940], [0.151, 0.151], transform=fig.transFigure, color=LINE
        )
    )
    label(
        0.059,
        0.104,
        "The closest neighbor (3.04″) showed no median dip during 16 matched visits across the two eclipses.",
        10.4,
        INK,
    )
    label(
        0.059,
        0.057,
        "Gaia DR4 G band   /   Median eclipse losses and catalog mean fluxes   /   Companions unresolved by Gaia remain possible.",
        9.6,
    )
    if path.suffix == ".webp":
        fig.savefig(path, dpi=180, pil_kwargs={"quality": 87, "method": 6})
    else:
        fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
