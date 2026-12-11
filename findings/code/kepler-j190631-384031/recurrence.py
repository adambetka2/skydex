"""Outburst recurrence in all 18 Kepler quarters (Q0-Q17) of KIC 3529597.

usage: python3 recurrence.py CACHE_DIR OUT_JSON   (needs numpy, scipy, astropy, lkprf)

Downloads the 18 public long-cadence target pixel files (checked against their SHA-256) and fits each cadence with
kepler_q12.py's joint PRF model. Quarter-day medians (at least 4 cadences) feed a template search on a half-day grid:
1, 4 and 12 d exponential decays and the observed outburst profile (35 d), each fitted with a free level and slope per
quarter. A detection needs amplitude > 100 e-/s and > 8 times its local residual MAD error; detections closer than the
template's exclusion window merge. Detections overlapping the observed outburst, within 3 d of a quarter edge or across a
gap above 0.6 d are classed as such. Recovery: each template injected at 300 random times (offset up to 0.25 d from
the grid, more than 60 d from the outburst) at 1,000, 2,000 and 8,000 e-/s, found by any of the three nearest grid
fits with the same threshold.
"""
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
from kepler_q12 import PEAK, extract, fetch

BASE = "https://archive.stsci.edu/missions/kepler/target_pixel_files/0035/003529597/kplr003529597-{}_lpd-targ.fits.gz"
QUARTERS = {
    "2009131105131": "4a95af8c15bfc5c589afd6b78c50ac12960df68353cebde4162fa7d0858b50b2",
    "2009166043257": "a1c79183a6070e6639be6d6787010171190b0289035e08cca7ceb7ca3387df43",
    "2009259160929": "2484ede6099894cec6f8717e3e4b87d16962af187faf7c16b0c3b74309b44fd3",
    "2009350155506": "8359a8f84d3b3b064cb39a96604d66e2408595a4ae0161810a64f598b4b7745c",
    "2010078095331": "0eafe6b3fccbc95883a6d5f1a3610879812335374c0cf79b15908abe1eb35cbb",
    "2010174085026": "293157da3babc9a0dd87e9025c0f8be15cf9387b0c47138dd4f24c3e326a921b",
    "2010265121752": "a983c959ade3fcea4b5f9f230d2b8c2877ed3cc0e86a0a1dc655b6e2eca77b84",
    "2010355172524": "0c6689a89ced0d53790c782d0e4589e094ecab0ed41ed635d8ce8cdd37be1afe",
    "2011073133259": "029b559337072a803ab7a69fa44a1915c6e94e5a3ad14321507d83c689e6a1b5",
    "2011177032512": "a9d9e944bf27d7ad4ce357a66196470ba0d700a8a5794600da0052a48d3d8be0",
    "2011271113734": "ae2d86b2f405f946b7abf896653d048a4bd37f7352cca17fb7616669d10bf392",
    "2012004120508": "2b06ab34b486902b96c97579bcc6c02312d5b793254d2951a0d397064e91ed03",
    "2012088054726": "c76e5439ff71a6c73147658ed7d584b4bd194c9f0605cfdab94939debb6b7aab",
    "2012179063303": "1f1fe958eaf445613af433dea17c444fbc099cfa2021bb09159a2f7fe92c4289",
    "2012277125453": "e5332e6923d327530a055bf1c14569309c7fcbe6f097df3dabc0251de08f2729",
    "2013011073258": "82ec02f6533960e902a33eb7abb7ff3c1ac45aa89caf16183e539cf0d9b38410",
    "2013098041711": "687add1c7f6a2ce3dcbfe60f28e0d707a36dcef0753ad3e51c95662ab3a3bbfc",
    "2013131215648": "98605ade566c0cd486e6fbdc69ba77ae14eceabe723b56a3eb75735a5825fcc9",
}
DURATION = {"fast": 1, "short": 4, "medium": 12, "empirical": 35}
EXCLUSION = {"fast": 2, "short": 2, "medium": 6, "empirical": 20}


def quarters(cache):
    out = {}
    for stamp in QUARTERS:
        path = fetch(cache, BASE.format(stamp), QUARTERS[stamp])
        with fits.open(path) as h:
            q = int(h[0].header["QUARTER"])
        t, f, _, _ = extract(path, cache)
        out[q] = (t, f)
        print(f"Q{q}", len(t), flush=True)
    assert sorted(out) == list(range(18))
    return out


def bins(series):
    rows = []
    for q, (t, y) in series.items():
        index = np.floor(t * 4).astype(int)
        for group in np.unique(index):
            use = index == group
            if use.sum() >= 4:
                rows.append([np.median(t[use]), np.median(y[use]), q, use.sum()])
    rows = np.asarray(rows)
    return rows[np.argsort(rows[:, 0])]


def template(data):
    quiet = (data[:, 0] > PEAK - 18) & (data[:, 0] < PEAK - 2)
    baseline = np.median(data[quiet, 1])
    event = (data[:, 0] > PEAK - 1) & (data[:, 0] < PEAK + 35)
    t, y = data[event, 0] - PEAK, data[event, 1] - baseline
    amplitude = np.median(y[abs(t) < 0.3])
    return t, np.maximum(y / amplitude, 0), amplitude, baseline


def shape(dt, kind, tmpl):
    if kind == "empirical":
        return np.interp(dt, tmpl[0], tmpl[1], left=0, right=0)
    d = DURATION[kind]
    return np.where((dt >= 0) & (dt <= d), np.exp(-np.maximum(dt, 0) / (d / 4)), 0)


def window_fit(data, epoch, kind, tmpl):
    d = DURATION[kind]
    t = data[:, 0] - epoch
    chosen = (t > -10) & (t < d + 10)
    a, t = data[chosen], t[chosen]
    if ((t < -2) & (t > -10)).sum() < 6 or (t > d + 2).sum() < 6 or ((t > -.5) & (t < min(d, 1.5))).sum() < 3:
        return None
    s = shape(t, kind, tmpl)
    nuisance = []
    for q in np.unique(a[:, 2]):
        flag = a[:, 2] == q
        if flag.sum() < 4:
            return None
        nuisance.extend([flag.astype(float), flag * t / max(d, 1)])
    n = np.column_stack(nuisance)
    s_res = s - n @ np.linalg.lstsq(n, s, rcond=None)[0]
    denom = s_res @ s_res
    if denom < .1:
        return None
    amplitude = (s_res @ a[:, 1]) / denom
    fit = n @ np.linalg.lstsq(n, a[:, 1] - amplitude * s, rcond=None)[0] + amplitude * s
    noise = max(1.4826 * np.median(abs(a[:, 1] - fit - np.median(a[:, 1] - fit))), 1)
    return amplitude, noise / np.sqrt(denom)


def found(fit, amplitude=None):
    return fit is not None and fit[0] > max(100, 8 * fit[1]) and (amplitude is None or fit[0] > .5 * amplitude)


def classify(epoch, kind, series):
    q = min(series, key=lambda k: float(np.min(abs(series[k][0] - epoch))))
    t = series[q][0]
    before, after = t[t < epoch], t[t >= epoch]
    gap = float(after.min() - before.max()) if len(before) and len(after) else None
    if abs(epoch - PEAK) < 3:
        return "outburst"
    if not (epoch + DURATION[kind] + 10 < PEAK - 2 or epoch - 10 > PEAK + 45):
        return "outburst window or decline"
    if min(abs(epoch - t.min()), abs(epoch - t.max())) < 3 or (gap is not None and gap > .6):
        return "quarter edge or gap"
    return "baseline excursion"


def main():
    cache, out = Path(sys.argv[1]), Path(sys.argv[2])
    cache.mkdir(parents=True, exist_ok=True)
    series = quarters(cache)
    data = bins(series)
    tmpl = template(data)
    search = []
    for kind in DURATION:
        for epoch in np.arange(np.ceil(data[0, 0] * 2) / 2, data[-1, 0], .5):
            fit = window_fit(data, epoch, kind, tmpl)
            if fit is not None:
                search.append((float(epoch), kind, float(fit[0]), float(fit[1])))
    peaks = []
    for row in sorted((r for r in search if found(r[2:])), key=lambda r: r[2] / r[3], reverse=True):
        if all(abs(row[0] - p[0]) > max(2, EXCLUSION[row[1]]) for p in peaks):
            peaks.append(row)
    detections = [{"epoch_bkjd": e, "template": k, "amplitude_e_per_s": round(a, 1), "snr": round(a / s, 1),
                  "class": classify(e, k, series)} for e, k, a, s in peaks]
    rng = np.random.default_rng(8102027)
    injections = []
    for kind in DURATION:
        eligible = [r[0] for r in search if r[1] == kind and abs(r[0] - PEAK) > 60]
        epochs, jitter = rng.choice(eligible, 300, replace=False), rng.uniform(-.25, .25, 300)
        for amplitude in (1000, 2000, 8000):
            hits = 0
            for epoch, phase in zip(epochs, jitter):
                injected = data.copy()
                injected[:, 1] += amplitude * shape(data[:, 0] - (epoch + phase), kind, tmpl)
                hits += any(found(window_fit(injected, g, kind, tmpl), amplitude) for g in (epoch - .5, epoch, epoch + .5))
            injections.append({"template": kind, "duration_d": DURATION[kind], "peak_e_per_s": amplitude, "recovered": int(hits),
                               "trials": 300, "eligible_days": len(eligible) * .5})
            print(injections[-1], flush=True)
    others = [p for p in detections if p["class"] in ("quarter edge or gap", "baseline excursion")]
    res = {"quarters": {f"Q{q}": {"cadences": len(series[q][0]), "first_bkjd": round(float(series[q][0].min()), 3),
                                  "last_bkjd": round(float(series[q][0].max()), 3)} for q in sorted(series)},
           "cadences": int(sum(len(v[0]) for v in series.values())),
           "cadence_days": round(sum(len(v[0]) for v in series.values()) * 0.0204336, 1),
           "span_days": round(float(data[-1, 0] - data[0, 0]), 1), "quarter_day_bins": len(data),
           "outburst_template_peak_e_per_s": round(float(tmpl[2]), 1),
           "detections": detections,
           "class_counts": {c: sum(p["class"] == c for p in detections) for c in
                            ("outburst", "outburst window or decline", "quarter edge or gap", "baseline excursion")},
           "largest_other_amplitude_e_per_s": max(p["amplitude_e_per_s"] for p in others),
           "injections": injections}
    out.write_text(json.dumps(res, indent=1) + "\n")
    print({k: res[k] for k in ("cadences", "cadence_days", "span_days", "class_counts", "largest_other_amplitude_e_per_s")})


if __name__ == "__main__":
    main()
