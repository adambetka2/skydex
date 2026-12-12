#!/usr/bin/env python
"""Latent-image (persistence) and pointing-change test for every catalogue row (project rule of 2026-12-12 04:30 UTC).

A star that saturates a detector pixel leaves a latent image on that pixel in the next exposure, which decays from one
exposure to the next: a fast rise and a decay.  A flare in the middle of an undithered stare is safe from this; one at a
dither step, after a slew or at the start of a visit is not.  For each catalogue row this script reports

 (a) the pointing of the series (stare or dithered) and, in the exposures around the onset: change of visit
     (exposure-id prefix), idle time between consecutive exposures, step of the star's predicted detector position;
 (b) from the reference catalogue of the detector, for every exposure k of the event (rise to three t_half after the
     peak): the brightest other star within 6 and within 40 pixels of the detector pixel the star occupies in exposure k,
     as placed in exposures k-1 and k-2 (in a stare these are the star's permanent neighbours; in a dithered series
     they are whatever was on those pixels one and two exposures earlier);
 (c) for tier-A rows: the pixels themselves, read from exposures k-1 and k-2 at the detector position the star has in
     exposure k, for every k from two exposures before the rise to the peak: brightest pixel and number of saturated
     pixels within 3 and 6 pixels (cutouts by range requests, the same reader as the pixel test);
 (d) the brightness a saturating star would need for its latent to equal the event's peak excess, for a latent of
     LATENT_FRAC of the star's flux (the value measured by the project's transient search in program 1084);
 (e) a control on whole data sets that have visits: how often flare triggers of all stars peak in the first three
     exposures of a visit, in the real and in the flux-inverted search.

Outputs: work/flare/final/latent_check.csv, latent_pixels.csv, latent_check.txt
Usage: 19_latent.py [--nopix] [--reuse] [--only NAME ...]
  --reuse       rewrite the text and the control from the tables already made (no per-row work, no downloads)
  --only NAME   redo the per-row work for the named catalogue rows only and merge them into the tables already made
                (used when a row became a candidate after the first full run)
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, glob
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import pix as P
from flib import T

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FIN = os.path.join(ROOT, "work", "flare", "final")
LATENT_FRAC = 1.2e-4          # latent in the next exposure as a fraction of the saturating star's flux (project note of 04:30 UTC)
out = []


def say(*x):
    out.append(" ".join(str(i) for i in x)); print(out[-1])


def ab(f):
    return 31.4 - 2.5 * np.log10(np.maximum(f, 1e-3))


cat = pd.read_csv(os.path.join(FIN, "catalogue.csv"))
rows = []; pixrows = []; sets = {}
REUSE = "--reuse" in sys.argv          # rewrite the text and the control from the tables already made (no per-row work, no downloads)
ONLY = sys.argv[sys.argv.index("--only") + 1:] if "--only" in sys.argv else []
assert all(n in set(cat.name) for n in ONLY), "unknown catalogue row"
for r in (cat.iloc[:0] if REUSE else cat[cat.name.isin(ONLY)] if ONLY else cat.sort_values(["ds", "det", "date"])).itertuples():
    key = (r.ds, r.det, int(r.date))
    if key not in sets:
        S = T.load_set(r.ds, r.det, int(r.date), names=("dx", "dy"))
        sets = {key: (S["ref"], S["inf"])}                                         # one set in memory at a time
    ref, inf = sets[key]
    row = int(np.where(ref.sid.values == r.sid)[0][0])
    Xr, Yr = T.star_xy(ref, inf, [row])                                           # the star's predicted detector position in every exposure
    ne = len(inf); fl = ref.psf_flux.values.astype(float)
    visit = np.array([str(e).rsplit("_", 1)[0] for e in inf.exp.values])
    t0 = pd.to_datetime(inf.start.values); t1 = pd.to_datetime(inf.end.values)
    idle = np.r_[np.nan, (t0[1:] - t1[:-1]).total_seconds()]                      # idle time before each exposure
    step = np.r_[np.nan, np.hypot(np.diff(Xr[0]), np.diff(Yr[0]))]               # move of the star on the detector before each exposure
    newvis = np.r_[False, visit[1:] != visit[:-1]]
    cad = float(np.median(np.diff(inf.mjd_mid.values))) * 86400.0
    kp = int(np.argmin(np.abs(inf.mjd_mid.values - r.t_peak_mjd)))
    rise = int(r.rise_cad) if np.isfinite(r.rise_cad) else 1
    k_on = max(1, kp - rise)                                                       # first exposure of the rise
    lo = max(1, k_on - 2); hi = min(ne - 1, kp)                                   # onset window
    w = np.arange(lo, hi + 1)
    med_idle = float(np.nanmedian(idle)); med_step = float(np.nanmedian(step))
    dithered = med_step > 0.5
    kb = [int(k) for k in w if newvis[k]] if not dithered else []
    kgap = [int(k) for k in w if idle[k] > 1.5 * med_idle + 5]
    kstep = [int(k) for k in w if step[k] > 0.5]
    # (b) what the reference catalogue places on the star's pixels one and two exposures earlier, through the event
    k_end = min(ne - 1, kp + int(np.ceil(3 * r.t_half_min * 60.0 / cad)), k_on + 250)
    b6 = []; b40 = []; cache = {}
    for k in range(k_on, k_end + 1):
        for back in (1, 2):
            kk = k - back
            if kk < 0: continue
            if kk not in cache: cache[kk] = T.star_xy(ref, inf.iloc[[kk]])
            Xk, Yk = cache[kk]
            d = np.hypot(Xk[:, 0] - Xr[0, k], Yk[:, 0] - Yr[0, k]); d[row] = np.inf
            b6.append(np.nanmax(fl[d < 6]) if (d < 6).any() else np.nan); b40.append(np.nanmax(fl[d < 40]) if (d < 40).any() else np.nan)
    b6 = np.array(b6, float); b40 = np.array(b40, float)
    exc = r.peak_frac_obs * 10 ** ((31.4 - r.mag_AB) / 2.5)                        # peak excess in nJy
    pointing = (f"dithered at every exposure (median step {med_step:.1f} pix)" if dithered else "undithered stare")
    onset = ("every exposure is a dither step" if dithered else
             ("no pointing change, no visit start, no gap" if not (kb or kgap or kstep) else
              "; ".join(([f"exposure {kb[0]} is the first of a new visit"] if kb else []) + ([f"idle {np.nanmax(idle[w]):.0f} s before exposure {kgap[0]} (median {med_idle:.0f} s)"] if kgap else [])
                        + ([f"pointing step {np.nanmax(step[w]):.2f} pix"] if kstep else ["no pointing step (largest %.2f pix)" % np.nanmax(step[w])]))))
    rows.append(dict(name=r.name, tier=r.tier, ds=r.ds, det=r.det, date=int(r.date), sid=int(r.sid), n_exposures=ne, peak_exposure=kp, rise_start_exposure=k_on, onset_window=f"{lo}-{hi}",
                     pointing=pointing, onset=onset, visits_in_series=int(newvis.sum()) + 1, idle_s_median=round(med_idle, 1), idle_s_max_in_window=round(float(np.nanmax(idle[w])), 1),
                     step_pix_median=round(med_step, 3), step_pix_max_in_window=round(float(np.nanmax(step[w])), 3), step_pix_max_in_series=round(float(np.nanmax(step)), 3),
                     event_exposures_checked=int(k_end - k_on + 1), predecessor_pairs=len(b6),
                     brightest_other_AB_within6=round(float(ab(np.nanmax(b6))), 2) if np.isfinite(b6).any() else np.nan,
                     pairs_with_AB_lt18_within6=int(np.nansum(ab(b6[np.isfinite(b6)]) < 18.0)),
                     brightest_other_AB_within40=round(float(ab(np.nanmax(b40))), 2) if np.isfinite(b40).any() else np.nan,
                     peak_excess_nJy=round(float(exc), 1), AB_of_star_whose_latent_equals_the_excess=round(float(ab(exc / LATENT_FRAC)), 2)))
    # (c) the pixels themselves, read one and two exposures earlier at the position the star has in exposure k
    if "--nopix" not in sys.argv and r.tier == "A":
        yy, xx = np.mgrid[0:41, 0:41]
        for back in (0, 1, 2):
            ex = w - back; ex = ex[ex >= 0]
            Xs = np.roll(Xr, -back, axis=1); Ys = np.roll(Yr, -back, axis=1)     # Xs[:, k - back] = X[:, k]
            data, dq, px, py, errs = P.fetch(r.ds, r.det, inf, ex, Xs, Ys, half=20, nthreads=4)
            for j, kk in enumerate(ex):
                k = int(kk + back)
                if errs[j]:
                    pixrows.append(dict(name=r.name, exposure_k=k, back=back, status="FAILED " + errs[j][:60])); continue
                rr = np.hypot(xx - px[0, j], yy - py[0, j]); im = data[0, j]; q = dq[0, j]
                pixrows.append(dict(name=r.name, exposure_k=k, back=back, exposure_read=int(kk), exposure_id=str(inf.exp.values[kk]), new_visit_at_k=bool(newvis[k]),
                                    idle_s_before_k=round(float(idle[k]), 1), step_pix_before_k=round(float(step[k]), 3),
                                    max_pixel_r3_nJy=round(float(np.nanmax(im[rr <= 3])), 1), sum_r3_nJy=round(float(np.nansum(im[rr <= 3])), 1), max_pixel_r6_nJy=round(float(np.nanmax(im[rr <= 6])), 1),
                                    n_sat_r3=int(((q & P.DQ_SAT) > 0)[rr <= 3].sum()), n_sat_r6=int(((q & P.DQ_SAT) > 0)[rr <= 6].sum()), n_jump_r3=int(((q & P.DQ_JUMP) > 0)[rr <= 3].sum()), status="ok"))
pxo = pd.DataFrame(pixrows)
if REUSE or ONLY:
    o = pd.read_csv(os.path.join(FIN, "latent_check.csv")); old = pd.read_csv(os.path.join(FIN, "latent_pixels.csv"))
    if ONLY:
        o = pd.concat([o[~o.name.isin(ONLY)], pd.DataFrame(rows)]); pxo = pd.concat([old[~old.name.isin(ONLY)], pxo], ignore_index=True)
    else:
        pxo = old
    o = o.set_index("name").loc[cat.name].reset_index(); o["tier"] = cat.tier.values            # tiers as in the present catalogue
else:
    o = pd.DataFrame(rows).set_index("name").loc[cat.name].reset_index()
o.to_csv(os.path.join(FIN, "latent_check.csv"), index=False)
if len(pxo): pxo.to_csv(os.path.join(FIN, "latent_pixels.csv"), index=False)
elif os.path.exists(os.path.join(FIN, "latent_pixels.csv")): pxo = pd.read_csv(os.path.join(FIN, "latent_pixels.csv"))
pd.set_option("display.width", 330); pd.set_option("display.max_columns", 40); pd.set_option("display.max_colwidth", 90)
say("Latent-image and pointing-change test, per catalogue row.  Onset window: two exposures before the rise to the peak.")
say(f"A latent of {LATENT_FRAC:g} of a saturating star's flux is assumed for the last column (the star whose latent would equal the peak excess).")
say(o[["name", "tier", "pointing", "onset", "event_exposures_checked", "brightest_other_AB_within6", "pairs_with_AB_lt18_within6", "brightest_other_AB_within40", "peak_excess_nJy",
       "AB_of_star_whose_latent_equals_the_excess"]].to_string(index=False))
if len(pxo):
    say("\nPixels read one (back=1) and two (back=2) exposures earlier at the detector position the star has in exposure k; back=0 is exposure k itself (tier A).")
    ok = pxo[pxo.status == "ok"]
    g = ok.groupby(["name", "back"]).agg(exposures=("exposure_k", "count"), max_pixel_r3_nJy_max=("max_pixel_r3_nJy", "max"), max_pixel_r6_nJy_max=("max_pixel_r6_nJy", "max"),
                                         sum_r3_nJy_median=("sum_r3_nJy", "median"), sum_r3_nJy_max=("sum_r3_nJy", "max"), n_sat_r3_max=("n_sat_r3", "max"), n_sat_r6_max=("n_sat_r6", "max"), n_jump_r3_max=("n_jump_r3", "max"))
    say(g.to_string()); say(f"cutouts that could not be fetched: {int((pxo.status != 'ok').sum())}")
# (e) control: flare triggers at visit starts, all stars, real and flux-inverted search (final run)
say("\nControl: triggers of all stars whose fitted peak lies within the first three exposures of a visit (final run, all triggers before the cuts)")
for ds, date in (("lmc", 0), ("lmc", 1), ("m13", 0), ("m13", 1), ("s1092", 0)):
    fs = sorted(glob.glob(os.path.join(ROOT, "work", "flare", "search_v2", ds, f"wfi*_d{date}_real.parquet")))
    if not fs: continue
    inf = T.load_set(ds, os.path.basename(fs[0]).split("_")[0], date, names=("dx",))["inf"]
    visit = np.array([str(e).rsplit("_", 1)[0] for e in inf.exp.values]); nb = np.where(np.r_[False, visit[1:] != visit[:-1]])[0]
    if len(nb) == 0:
        say(f"{ds} date {date}: one visit ({len(inf)} exposures), no visit start inside the series"); continue
    if len(nb) > len(inf) / 4:
        say(f"{ds} date {date}: {len(nb) + 1} visits in {len(inf)} exposures, a pointing step at nearly every exposure: the control has no meaning here"); continue
    m = np.zeros(len(inf) + 4, bool)
    for b in nb: m[b:b + 3] = True
    tpr = np.concatenate([pd.read_parquet(f, columns=["tp_orig"]).tp_orig.values for f in fs])
    hist = np.bincount(np.clip(np.round(tpr).astype(int), 0, len(inf) - 1), minlength=len(inf))
    if len(nb) <= 20:
        say(f"{ds} date {date}: real-mode triggers of all stars and detectors per peak exposure: median {np.median(hist):.0f}, 90th percentile {np.percentile(hist, 90):.0f}; in the first four exposures of each visit: "
            + "; ".join(f"{b}: {'/'.join(map(str, hist[b:b + 4]))}" for b in nb))
    line = f"{ds} date {date}: {len(nb)} visit starts inside the series of {len(inf)} exposures (at {','.join(map(str, nb))}); fraction of exposures within the first three of a visit {m[:len(inf)].mean():.4f};"
    for mode in ("real", "inv"):
        tp = np.concatenate([pd.read_parquet(f.replace("_real.parquet", f"_{mode}.parquet"), columns=["tp_orig"]).tp_orig.values for f in fs])
        near = m[np.clip(np.round(tp).astype(int), 0, len(inf) - 1)]
        line += f" {mode}: {int(near.sum())} of {len(tp)} triggers ({near.mean():.4f});"
    say(line)
open(os.path.join(FIN, "latent_check.txt"), "w").write("\n".join(out) + "\n")
