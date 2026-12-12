"""Render the checked annual measurements from replay.py."""

from types import SimpleNamespace

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

INK = "#102C44"
COOL = "#067B79"
ORANGE = "#C2531D"
SLATE = "#465F74"


def make(series, model, path):
    data = []
    for years, (obs, pre, err), (linear, pair, gain) in series.values():
        d = SimpleNamespace(
            year=years, observed_min=obs, predicted_min=pre, error_min=err
        )
        data.append((d, dict(n=len(years), linear=linear, pair=pair, gain=gain)))
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
            "xtick.color": SLATE,
            "ytick.color": SLATE,
            "axes.labelcolor": SLATE,
            "text.color": INK,
            "font.size": 11,
        }
    )
    fig = plt.figure(figsize=(11.2, 8.2), facecolor="white")
    fig.text(
        0.067,
        0.939,
        "TIC 83624200    /    ECLIPSE TIMING",
        color=COOL,
        size=12,
        weight="bold",
    )
    fig.text(
        0.066,
        0.878,
        f"Two surveys trace Gaia’s {float(model['period']):,.2f}-day orbit",
        weight="bold",
        size=22,
    )
    fig.text(
        0.067,
        0.832,
        f"Gaia listed both periods. We tested when the {float(model['inner_days']):.5f}-day eclipses arrive.",
        color=SLATE,
        size=12.5,
    )
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                ms=7,
                ls="none",
                color=INK,
                label="Eclipse shift with 68% uncertainty",
            ),
            Line2D(
                [],
                [],
                marker="D",
                ms=6,
                lw=1.7,
                color=ORANGE,
                label="Prediction from Gaia’s orbit",
            ),
        ],
        loc="center left",
        bbox_to_anchor=(0.056, 0.778),
        ncol=2,
        frameon=False,
        columnspacing=2.5,
    )
    bound = (
        max(
            np.max(np.maximum(abs(d.observed_min) + d.error_min, abs(d.predicted_min)))
            for d, _ in data
        )
        * 1.1
    )
    starts = [d.year.min() for d, _ in data]
    ends = [d.year.max() for d, _ in data]
    aligned = max(starts) <= min(ends)
    for i, ((d, s), survey_name) in enumerate(zip(data, series)):
        bottom = [0.467, 0.146][i]
        ax = fig.add_axes([0.117, bottom, 0.821, 0.192])
        fig.text(0.067, bottom + 0.222, survey_name, weight="bold", size=15)
        fig.text(
            0.938,
            bottom + 0.222,
            f"{s['n']} years     •     χ²  {s['linear']:.1f}  →  {s['pair']:.1f}     •     Δχ²  {s['gain']:+.1f}",
            ha="right",
            color=COOL,
            weight="bold",
            size=11,
        )
        ax.axhline(0, c="#91a6b9", lw=1)
        ax.grid(axis="y", lw=0.7, c="#e2e9ee")
        ax.set_axisbelow(True)
        ax.plot(d.year, d.predicted_min, "D-", ms=5.4, color=ORANGE, lw=1.7, zorder=2)
        ax.errorbar(
            d.year,
            d.observed_min,
            d.error_min,
            fmt="o",
            capsize=3,
            color=INK,
            mec="white",
            mew=0.85,
            ms=7.6,
            lw=1.55,
            zorder=3,
        )
        ax.set_ylabel("Shift (min)", labelpad=7)
        ax.set_ylim(-bound, bound)
        ax.yaxis.set_major_locator(MaxNLocator(5, symmetric=True))
        lo, hi = (min(starts), max(ends)) if aligned else (starts[i], ends[i])
        ax.set_xlim(lo - 0.4, hi + 0.4)
        ax.set_xticks(np.arange(lo, hi + 1, 1 if hi - lo <= 13 else 2))
        ax.xaxis.set_major_formatter("{x:.0f}")
        ax.tick_params(length=0, pad=7, labelsize=10)
    fig.text(
        0.067,
        0.068,
        "Positive shifts mean later eclipses. Each survey has its own fitted epoch and mean period.",
        size=10.5,
        color=SLATE,
    )
    fig.text(
        0.067,
        0.036,
        "The orange line joins yearly predictions. The orbit, phase and amplitude were fixed before either test.",
        size=10.5,
        color=SLATE,
    )
    kwargs = (
        {"pil_kwargs": {"lossless": True, "method": 6}}
        if path.suffix.lower() == ".webp"
        else {}
    )
    fig.savefig(path, dpi=165, **kwargs)
    plt.close(fig)
