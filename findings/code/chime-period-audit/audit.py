"""Recount CHIME Catalog 2 and audit three activity periods in arXiv:2611.25797v1.

Python 3.13; dependencies in requirements.txt. Run in any writable directory.
The cache holds public inputs only; do not add the cache to the submission.
"""

import hashlib
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pymupdf
import requests
from astropy.io import fits
from scipy.signal import lombscargle
from scipy.sparse import csr_matrix
from scipy.stats import binomtest

CAT = "https://assets.chime-frb.ca/catalogs/catalog2/releases/20251231/data/chimefrbcat2."
PAPER = "https://arxiv.org/pdf/2611.25797v1"
CLAIMS = {"20190208A": (28.46, "Z1"), "20200926A": (86.7, "H10"), "20220529A": (36.4, "LS")}
CONTROL = "20180916B"
SIDEREAL = 0.9972695663
TESTS = ["Z1", "H10", "LS"]


def fetch(name, url, sha256):
    path = Path("cache") / name
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        r = requests.get(url, timeout=90)
        r.raise_for_status()
        path.write_bytes(r.content)
    if hashlib.sha256(path.read_bytes()).hexdigest() != sha256:
        raise ValueError(f"Input changed: {url}")
    return path


def inputs():
    csv = fetch(
        "chime.csv", CAT + "csv", "5108ada779d279a2547d9f9e73ae25bfdd40d8496d6ba7255ec29c6629057a48"
    )
    binary = fetch(
        "chime.fits", CAT + "fits", "5a0d0839581aaea246c74bd178f1cf02eebd06ffb4e0218fda9fe25cdbd362ed"
    )
    pdf = fetch(
        "paper.pdf", PAPER, "d08d576753e179a0a99dae9e4742f6cdb47abde61c82e0efe59c7caa4303386a"
    )
    data = pd.read_csv(csv, dtype={"mjd_400": str, "mjd_400_err": str})
    data["time"] = data.mjd_400.astype(float)
    table = fits.getdata(binary, 1)
    assert len(data) == len(table) == 5045
    for col in ["event_id", "sub_num"]:
        np.testing.assert_array_equal(data[col], np.asarray(table[col]).astype(int))
    np.testing.assert_allclose(data.time, table["mjd_400"], atol=2e-11, rtol=0)
    assert data.event_id.nunique() == data.tns_name.nunique() == 4539
    assert not data.duplicated(["event_id", "sub_num"]).any()
    assert (data.groupby("event_id").tns_name.nunique() == 1).all()
    assert data.sub_num.eq(0).sum() == 4539 and data.groupby("event_id").sub_num.min().eq(0).all()
    r = data.dropna(subset="repeater_name").sort_values("time").copy()
    assert (len(r), r.event_id.nunique(), r.repeater_name.nunique()) == (1282, 981, 83)
    r["source"] = r.repeater_name.str.removeprefix("FRB")
    doc = pymupdf.open(pdf)
    text = " ".join(doc[25].get_text().split())
    reported = {
        s: int(n) for s, n in re.findall(r"FRB (\d{8}[A-Z]) (\d+) ", text) if s != "20240209A"
    }
    assert len(reported) == 19
    counts = r.groupby("source").agg(
        rows=("time", "size"),
        events=("event_id", "nunique"),
        span_d=("time", np.ptp),
        names=("tns_name", "nunique"),
    )
    counts["table2"] = pd.Series(reported, dtype="Int64")
    assert counts.query("rows >= 12 and span_d >= 30").rows.to_dict() == reported
    assert counts.events.equals(counts.names)
    counts.to_csv("counts.csv")
    print(
        "Table 2:",
        counts.dropna()[["rows", "events", "table2"]].sum().to_dict(),
        "eligible by event",
        sum((counts.events >= 12) & (counts.span_d >= 30)),
    )
    print(
        "Table 2 rows with more components than events:",
        sum(counts.dropna().rows > counts.dropna().events),
    )
    ledger = r[r.source.isin(CLAIMS)]
    print(
        "Largest quoted timing uncertainty (seconds):", ledger.mjd_400_err.astype(float).max() * 86400
    )
    ledger[
        ["source", "tns_name", "event_id", "sub_num", "mjd_400", "mjd_400_err", "excluded_flag"]
    ].to_csv("arrivals.csv", index=False)
    return r, doc, reported


def powers(fourier, n):
    # Uniform-weight Rayleigh, de Jager H capped at 10, and the no-mean
    # least-squares projection of a vector of ones onto sine and cosine.
    a = b = None
    for m, coeff in enumerate(fourier, 1):
        zm = (2 / n) * (coeff.real**2 + coeff.imag**2)
        if m == 1:
            z = h = total = zm
            a = coeff
        else:
            if m == 2:
                b = coeff
            total = total + zm - 4
            h = np.maximum(h, total)
    denom = n * n - abs(b) ** 2
    ls = (2 / n) * (n * abs(a) ** 2 - (a * a * b.conj()).real) / np.maximum(denom, 1e-12)
    ls = np.where(denom < 1e-10, abs(a / n) ** 2, ls)
    return np.stack([z, h, ls], axis=-1)


def scan(t, f):
    angle = 2j * np.pi * np.outer(f, t - t.min())
    scores = powers((np.exp(m * angle).sum(axis=1) for m in range(1, 11)), len(t))
    ls = lombscargle(t - t.min(), np.ones(len(t)), 2 * np.pi * f, normalize=True)
    np.testing.assert_allclose(scores[:, 2], ls, atol=1e-7, rtol=1e-7)
    # Independent pair-difference identity (no Fourier transform).
    a, b = np.triu_indices(len(t), 1)
    for j in np.unique(scores.argmax(axis=0)):
        step = 2 * np.pi * f[j] * (t[a] - t[b])
        zz = [2 + 4 / len(t) * np.cos(m * step).sum() for m in range(1, 11)]
        np.testing.assert_allclose(
            scores[j, :2], [zz[0], max(np.cumsum(zz) - 4 * np.arange(10))], atol=1e-7
        )
    return scores


def grid(t):
    # Equation 1, spacing 1/(5T). The 10-day end is the anchor in Figures 7-9.
    return np.arange(0.1, 3 / np.ptp(t), -0.2 / np.ptp(t))[::-1]


def trace(doc, i, f, row, event):
    # Compare computed spectra with the actual retained vertices of the three
    # plotted lines on each page. Calibration: tick positions in PDF points.
    ticks = [
        [(152.4001, 11.8722 / 0.2), (225.8792, 14.7768 / 10), (299.7533, 19.7496 / 50)],
        [(152.2149, 9.8625 / 0.2), (226.0944, 21.142 / 10), (302.3014, 30.7738 / 50)],
        [(152.1897, 11.8300 / 0.2), (226.0695, 17.4037 / 10), (300.2592, 29.7527 / 50)],
    ]
    paths = [
        x["items"] for x in doc[13 + i].get_drawings() if x["type"] == "s" and len(x["items"]) > 80
    ]
    assert len(paths) == 3
    for j, (path, col) in enumerate(zip(paths, [2, 0, 1])):
        x, y = np.array([list(k[1]) for k in path] + [list(path[-1][-1])]).T
        freq = f[-1] * np.exp((x - x[-1]) / (x[-1] - x[0]) * np.log(f[-1] / f[0]))
        idx = (freq - f[0]) / (f[1] - f[0])
        assert abs(idx - idx.round()).max() < 0.001
        idx = idx.round().astype(int)
        zero, scale = ticks[i][j]
        ref = (zero - y) / scale
        drow = abs(row[idx, col] - ref)
        devent = abs(event[idx, col] - ref)
        if col != 2:
            assert drow.max() < 0.003
        yield {
            "source": list(CLAIMS)[i],
            "stat": TESTS[col],
            "vertices": len(idx),
            "max_error_rows": drow.max(),
            "median_error_rows": np.median(drow),
            "median_error_events": np.median(devent),
            "max_error_events": devent.max(),
        }


def windows(doc):
    # Fig. 2a-c: one blue circle per UTC day. Relative heights from the
    # zero-exposure baseline, NOT raw transit intervals or telescope logs.
    pts = []
    for x in doc[5].get_drawings():
        r = x["rect"]
        if (
            x["type"] == "f"
            and len(x["items"]) == 8
            and abs(x["fill"][0] - 0.23137) < 0.001
            and r.y1 < 282
            and r.x0 < 500
        ):
            pts.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
    x, y = np.array(pts).reshape(3, 1845, 2).transpose(2, 0, 1)
    days = np.arange(58358, 60203)
    # x tick at MJD 58500 and tick spacing per day
    assert np.all(np.rint(58500 + (x - 358.574) / 0.05230644) == days)
    w = y.max(axis=1, keepdims=True) - y
    w[w < 0.001] = 0
    assert np.allclose(np.mean(w > 0, axis=1), [0.77, 0.77, 0.78], atol=0.005)
    return dict(zip(CLAIMS, w))


def simulate(times, prob, counts, f, n_sim, seed, fixed=None):
    # One draw per physical event, with the observed numbers of components
    # attached as weights for the bundled null. Offsets <0.06 s ignored there.
    rng = np.random.default_rng(seed)
    picks = rng.choice(len(times), size=(n_sim, len(counts)), p=prob / prob.sum())
    if fixed is not None:
        picks[:, [0, -1]] = fixed
    samples = csr_matrix(
        (
            np.tile(counts, n_sim).astype(float),
            picks.ravel(),
            np.arange(0, picks.size + 1, len(counts)),
        ),
        shape=(n_sim, len(times)),
    )
    phase = np.exp(2j * np.pi * np.outer(times - times.min(), f))
    lookup = [phase]
    for _ in range(9):
        lookup.append(lookup[-1] * phase)

    def batch(i):
        m = samples[i : i + 256]
        scores = powers((m @ v for v in lookup), sum(counts))
        return scores.max(axis=1)

    with ThreadPoolExecutor(6) as pool:
        return np.vstack(list(pool.map(batch, range(0, n_sim, 256))))


def experiment(source, s, weights, seed):
    rows = s.time.to_numpy()
    events = s[s.sub_num == 0]
    t = events.time.to_numpy()
    clean = events.loc[events.excluded_flag == 0, "time"].to_numpy()
    perday = events.drop_duplicates(subset="utc_day").time.to_numpy()
    multiplicity = s.groupby("event_id", sort=False).size().to_numpy()
    assert (events.event_id.to_numpy() == s.event_id.drop_duplicates().to_numpy()).all()
    print(
        source,
        "max ms",
        s.groupby("event_id").time.apply(np.ptp).max() * 86400000,
        "rows/events/days/unflagged",
        len(rows),
        len(t),
        len(perday),
        len(clean),
        flush=True,
    )
    f = grid(rows)
    reported = source != CONTROL
    if reported:
        j = np.argmin(abs(1 / f - CLAIMS[source][0]))
    else:
        j = scan(t, f)[:, 0].argmax()
    # For these periods, within-transit jitter is immaterial. Anchor the
    # track to the first real arrival and reconstruct one visit/sidereal day.
    track = t[0] + np.arange(-1900, 1901) * SIDEREAL
    track = track[(track >= 58358) & (track < 60203)]
    uniform = np.ones(len(track))
    cases = [
        ("events", t, uniform, 50000 if reported else 10000),
        ("one_per_day", perday, uniform, 10000),
    ]
    if reported:
        exposure = weights[track.astype(int) - 58358].copy()
        # A double-transit date already has twice the exposure in the plot.
        exposure /= np.bincount(track.astype(int) - 58358)[track.astype(int) - 58358]
        zero = weights[t.astype(int) - 58358] == 0
        print(
            source,
            "zero-mask events",
            list(events.event_id[zero]),
            "mask days",
            int(sum(weights > 0)),
        )
        assert np.array_equal(zero, events.excluded_flag.astype(bool))
        cases += [
            ("rows_iid", rows, uniform, 20000),
            ("rows_bundled", rows, uniform, 20000),
            ("clean_mask", clean, exposure, 20000),
            ("fixed_edges", t, uniform, 10000),
        ]
    for k, (case, obs, w, n_sim) in enumerate(cases):
        score = scan(obs, f)
        counts = multiplicity if case == "rows_bundled" else np.ones(len(obs), dtype=int)
        fixed = None
        if case == "fixed_edges":
            fixed = [abs(track - b).argmin() for b in (obs.min(), obs.max())]
            w = ((track > track[fixed[0]]) & (track < track[fixed[1]])).astype(float)
        null = simulate(track, w, counts, f, n_sim, seed + k, fixed)
        for c, stat in enumerate(TESTS):
            exceed = int(sum(null[:, c] >= score[j, c]))
            ci = binomtest(exceed, n_sim).proportion_ci()
            yield {
                "source": source,
                "case": case,
                "n": len(obs),
                "draws": len(counts),
                "stat": stat,
                "grid_size": len(f),
                "period": 1 / f[j],
                "value": score[j, c],
                "max_value": score[:, c].max(),
                "peak_period": 1 / f[score[:, c].argmax()],
                "sims": n_sim,
                "ge": exceed,
                "p_scan": (exceed + 1) / (n_sim + 1),
                "low95": ci.low,
                "high95": ci.high,
                "ge_any_peak": int(sum(null[:, c] >= score[:, c].max())),
                "seed": seed + k,
            }


def figure(results):
    import matplotlib.pyplot as plt

    frame = pd.DataFrame(results).set_index(["source", "stat", "case"])
    fig, ax = plt.subplots(figsize=(9.4, 4.5), dpi=145)
    fig.subplots_adjust(left=0.24, right=0.93, bottom=0.16, top=0.76)
    fig.text(
        0.055,
        0.895,
        "How often did random bursts match the reported peak?",
        weight="bold",
        fontsize=16,
    )
    fig.text(
        0.055,
        0.82,
        "Same observed component peak, two ways to randomize the arrival times",
        fontsize=12,
        color="#425369",
    )
    for i, (src, (days, stat)) in enumerate(CLAIMS.items()):
        y = 2 - i
        ax.text(-0.025, y, f"FRB {src}\n{days} days", ha="right", va="center", fontsize=11)
        for k, (case, color) in enumerate([("rows_bundled", "#087e7c"), ("rows_iid", "#ca642f")]):
            row = frame.loc[src, stat, case]
            pos = y + 0.15 - 0.30 * k
            q = row["ge"] / row.sims
            ax.barh(pos, q, height=0.19, color=color)
            ax.scatter(q, pos, s=34, c=color, zorder=3)
            ax.text(
                q + 0.014,
                pos,
                f"{int(row['ge']):,} / {int(row.sims):,}",
                va="center",
                color=color,
                fontsize=10,
                weight="bold",
            )
    ax.set(xlim=(0, 0.8), ylim=(-0.5, 2.5), yticks=[])
    ax.set_xticks(np.arange(5) * 0.2, [f"{i * 20}%" for i in range(5)])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, labelcolor="#49596b")
    ax.grid(axis="x", color="#e3e8ed")
    ax.set_axisbelow(True)
    fig.text(0.055, 0.035, "●  Keep each burst together", color="#087e7c", weight="bold", fontsize=11)
    fig.text(
        0.48,
        0.035,
        "●  Scatter its components independently",
        color="#ca642f",
        weight="bold",
        fontsize=11,
    )
    fig.savefig("grouping.png")


def main():
    data, doc, reported = inputs()
    data["utc_day"] = data.time.astype(int)
    peaks = []
    # Blind frequency sweep over every source in Table 2's catalog subset.
    for name in reported:
        s = data[data.source == name]
        for how, t in [("rows", s.time), ("events", s[s.sub_num == 0].time)]:
            t = t.to_numpy()
            f = grid(t)
            spectra = scan(t, f)
            for c, stat in enumerate(TESTS):
                peaks.append(
                    [name, how, stat, len(t), 1 / f[spectra[:, c].argmax()], spectra[:, c].max()]
                )
    pd.DataFrame(peaks, columns=["source", "unit", "stat", "n", "peak_period", "max"]).to_csv(
        "peaks.csv", index=False
    )
    windows_by_source = windows(doc)
    matches = []
    results = []
    for i, name in enumerate([*CLAIMS, CONTROL]):
        s = data[data.source == name]
        t = s[s.sub_num == 0].time.to_numpy()
        f = grid(s.time.to_numpy())
        if name in CLAIMS:
            matches.extend(trace(doc, i, f, scan(s.time.to_numpy(), f), scan(t, f)))
            pd.DataFrame(matches).to_csv("traces.csv", index=False)
        results.extend(experiment(name, s, windows_by_source.get(name), 261125970 + 100 * i))
        pd.DataFrame(results).to_csv("controls.csv", index=False)
    figure(results)
    for row in results:
        if row["stat"] == CLAIMS.get(row["source"], (0, "Z1"))[1]:
            print(
                row["source"],
                row["case"],
                row["stat"],
                row["value"],
                row["ge"],
                row["sims"],
                row["p_scan"],
            )


if __name__ == "__main__":
    main()
