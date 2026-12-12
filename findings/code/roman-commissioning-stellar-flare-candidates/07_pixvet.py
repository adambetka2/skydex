#!/usr/bin/env python
"""Pixel-level verification of flare candidates from calibrated-image cutouts (tests P1-P5 of the rules file).

For each candidate: cutouts (41x41 pix) of up to 10 pre-event, 12 event and 6 post-event exposures for the target
and up to 6 comparison stars on nearby detector rows; aperture light curves (r = 1.5, 3, 5 pix), centroid of the
excess light from first moments (no image registration needed), DQ flags in the core, an aligned difference image
with a search for displaced sources, per-exposure track of the excess centroid, and a JPL small-body
identification query with Roman as the observer.

Usage: 07_pixvet.py <candidates.csv> [--out work/flare/vet] [--only ds:det:date:sid,...] [--nosb]
The CSV needs: ds, det, date, sid, row, tp_orig, th  (tp_orig, th in exposure-index units).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, json, argparse, datetime
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import flib as L, pix as P
from flib import T

AU_KM = 149597870.7


def pick_exposures(ne, bad, tp, th, rev=False):
    if rev:
        # time-reversed controls: in the observed time order the event is the mirror image (slow rise, fast fall), so the
        # exposures are picked on the mirrored axis; the reference ("pre") exposures then follow the event in real time
        pre, ev, post, g = pick_exposures(ne, bad[::-1], ne - 1 - tp, th)
        m = lambda l: sorted(ne - 1 - j for j in l)
        return m(pre), m(ev), m(post), g[::-1]
    ok = ~bad
    onset = int(np.floor(tp - th)) - 1
    pre = [i for i in range(onset - 1, -1, -1) if ok[i]][:10][::-1]
    i = np.arange(ne, dtype="f8")
    g = L.tmpl(i - tp, th, 0.25)
    cand = [j for j in np.argsort(-g) if ok[j] and g[j] > 0.3 and j > onset][:12]
    if len(cand) < 2:      # amendment 8: very short events; up to four exposures above 10 % of the fitted peak
        cand = [j for j in np.argsort(-g) if ok[j] and g[j] > 0.1 and j > onset][:4]
    ev = sorted(cand)
    end = int(np.ceil(tp + 6 * th)) + 1
    post = [j for j in range(end, ne) if ok[j]][:6]
    return pre, ev, post, g


def comparison_rows(st, row, n=6):
    """Quality stars of similar brightness on nearby rows (same image chunks), not too close to the target."""
    x0, y0, m0 = st.x.values[row], st.y.values[row], st.mag.values[row]
    for nnmin, dm_lo, dm_hi, dxmax in ((0.9, 2.0, 0.5, 900), (0.6, 2.0, 0.5, 900), (0.6, 3.0, 1.0, 2000), (0.4, 3.5, 1.5, 4088)):
        # nearest-neighbour distance in arcsec (catalogue column); relaxed step by step in sparse or crowded fields
        d = st[(st.qual) & (np.abs(st.y - y0) < 110) & (np.abs(st.x - x0) < dxmax) & (st.mag > m0 - dm_lo) & (st.mag < m0 + dm_hi) & (st.nn > nnmin) & (st.sig_ratio < 1.5)]
        d = d[np.hypot(d.x - x0, d.y - y0) > 25]
        if len(d) >= n: break
    d = d.assign(dist=np.hypot(d.x - x0, d.y - y0)).sort_values("dist")
    return list(d.index[:n])


def sb_ident(ra, dec, t_iso, meta, hw=0.05):
    """JPL small-body identification for the Roman spacecraft position (heliocentric state from the image header and
    the Sun's barycentric state from astropy's built-in ephemeris)."""
    import requests
    from astropy.time import Time
    from astropy.coordinates import get_body_barycentric_posvel
    t = Time(t_iso, scale="utc")
    dt = (t.mjd - meta["eph_mjd"]) * 86400.0
    rb = np.array(meta["r_km"]) + np.array(meta["v_kms"]) * dt
    ps, vs = get_body_barycentric_posvel("sun", t)
    R = (rb - ps.xyz.to_value("km")) / AU_KM; V = (np.array(meta["v_kms"]) - vs.xyz.to_value("km/s")) * 86400.0 / AU_KM
    hms = lambda a: "%02d-%02d-%05.2f" % (int((a % 360) / 15), int((a % 360) / 15 * 60) % 60, ((a % 360) / 15 * 3600) % 60)
    def dms(d):
        s = "M" if d < 0 else ""; d = abs(d)
        return s + "%02d-%02d-%04.1f" % (int(d), int(d * 60) % 60, (d * 3600) % 60)
    p = {"obs-time": t.strftime("%Y-%m-%d_%H:%M:%S"), "fov-ra-center": hms(ra), "fov-dec-center": dms(dec), "fov-ra-hwidth": hw, "fov-dec-hwidth": hw,
         "two-pass": "true", "suppress-first-pass": "true", "mag-required": "false", "xobs-hel": ",".join("%.12E" % v for v in list(R) + list(V))}
    try:
        r = requests.get("https://ssd-api.jpl.nasa.gov/sb_ident.api", params=p, headers={"User-Agent": "python-requests"}, timeout=(30, 300)); r.raise_for_status()
        j = r.json()
        rows_ = j.get("data_second_pass") or []
        n = len(rows_)
        names = [o[0] for o in rows_][:5]
        flds = j.get("fields_second") or []
        kn = [i for i, f in enumerate(flds) if "Norm" in str(f)]
        dmin = np.nan
        if n and kn:
            try: dmin = float(min(abs(float(str(o[kn[0]]).replace("E", "e"))) for o in rows_))
            except Exception: dmin = np.nan      # noqa
        return dict(sb_status="ok", sb_n=n, sb_names=";".join(names), sb_min_dist_arcsec=dmin, sb_query_utc=datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%MZ"), sb_hw_deg=hw)
    except Exception as e:      # noqa
        return dict(sb_status="FAILED " + repr(e)[:120], sb_n=-1, sb_names="", sb_query_utc=datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%MZ"), sb_hw_deg=hw)


def boot_centroid(M_pre, M_ev, nboot=1000, seed=1):
    """Excess centroid (dMx/dM0, dMy/dM0) with bootstrap errors.  M_*: arrays (n, 3) of (m0, mx, my)."""
    rng = np.random.default_rng(seed)
    def c(a, b):
        d = b.mean(0) - a.mean(0)
        return d[1] / d[0], d[2] / d[0], d[0]
    cx, cy, d0 = c(M_pre, M_ev)
    bs = []
    for _ in range(nboot):
        a = M_pre[rng.integers(0, len(M_pre), len(M_pre))]; b = M_ev[rng.integers(0, len(M_ev), len(M_ev))]
        x, y, dd = c(a, b)
        if dd > 0: bs.append((x, y))
    bs = np.array(bs) if bs else np.full((1, 2), np.nan)
    return cx, cy, float(np.nanstd(bs[:, 0])), float(np.nanstd(bs[:, 1])), d0


def vet_one(c, out, do_sb=True):
    ds, det, date, sid, row = c["ds"], c["det"], int(c["date"]), int(c["sid"]), int(c["row"])
    tp, th = float(c["tp_orig"]), float(c["th"])
    mode = str(c.get("mode", "real"))
    sgn = -1.0 if mode in ("inv", "invrev") else 1.0          # inverted controls: the "event" is a dip; test the missing light
    name = f"{ds}_{det}_d{date}_{sid}" + ("" if mode in ("real", "null") else "_" + mode)
    st = pd.read_parquet(os.path.join(L.SEARCH_DIR, ds, f"{det}_d{date}_stars.parquet"))
    sysf = np.load(os.path.join(L.SEARCH_DIR, ds, f"{det}_d{date}_sys.npz"))
    bad = sysf["bad_psf"]; ne = len(bad)
    pre, ev, post, g = pick_exposures(ne, bad, tp, th, rev=mode in ("rev", "invrev"))
    res = dict(name=name, mode=mode, ds=ds, det=det, date=date, sid=sid, n_pre=len(pre), n_ev=len(ev), n_post=len(post))
    if len(pre) < 4 or len(ev) < 2:
        res["status"] = "too few exposures"; return res
    comps = comparison_rows(st, row)
    rows = [row] + comps
    X, Y, ref, inf = P.positions(ds, det, date, rows)
    exps = np.array(pre + ev + post)
    kind = np.array(["pre"] * len(pre) + ["ev"] * len(ev) + ["post"] * len(post))
    data, dq, px, py, errs = P.fetch(ds, det, inf, exps, X, Y, half=20, nthreads=5)
    okf = np.array([e == "" for e in errs])
    res["n_fetch_fail"] = int((~okf).sum())
    recs = []
    for s in range(len(rows)):
        for k in range(len(exps)):
            if not okf[k]: continue
            m = P.measure(data[s, k], dq[s, k], px[s, k], py[s, k])
            m.update(star=s, k=k, exp=int(exps[k]), kind=kind[k]); recs.append(m)
    M = pd.DataFrame(recs)
    if "f3" not in M or M[M.star == 0].f3.notna().sum() < 6:
        res["status"] = "photometry failed"; return res
    # per-exposure ensemble factor from comparison stars (r = 3 pix)
    fac = np.ones(len(exps))
    cs = M[M.star > 0]
    if len(comps) >= 2:
        norm = cs.groupby("star").f3.transform(lambda v: v / np.nanmedian(v))
        fac_s = norm.groupby(cs.k).median()
        for k in fac_s.index: fac[k] = fac_s[k] if np.isfinite(fac_s[k]) and fac_s[k] > 0 else 1.0
    M["fac"] = fac[M.k.values]
    for col in ("f1.5", "f3", "f5", "m0", "mx", "my"): M[col + "c"] = M[col] / M.fac
    tg = M[M.star == 0]
    a, b = tg[tg.kind == "pre"], tg[tg.kind == "ev"]
    nfin = 0
    for r in ("1.5", "3", "5"):
        fp, fe = a[f"f{r}c"].dropna(), b[f"f{r}c"].dropna()
        if len(fp) < 3 or len(fe) < 2: res[f"snr_ap{r}"] = np.nan; continue
        sp = 1.4826 * np.median(np.abs(fp - fp.median())) if len(fp) > 4 else fp.std()
        sp = max(sp, 1e-9)
        # template-weighted excess: each event frame's excess divided by the template value there
        gk = g[b.loc[fe.index, "exp"].values]
        exc = sgn * (fe.values - fp.median())
        res[f"frac_ap{r}"] = float(np.mean(exc) / fp.median())
        res[f"peakfrac_ap{r}"] = float((exc * gk).sum() / (gk * gk).sum() / fp.median())
        res[f"snr_ap{r}"] = float(np.mean(exc) / (sp * np.sqrt(1.0 / len(fe) + 1.0 / len(fp))))
        res[f"rms_pre_ap{r}"] = float(sp / fp.median())
        nfin += 1
    res["P2_n_ap_3sig"] = int(sum((res.get(f"snr_ap{r}", 0) or 0) >= 3 for r in ("1.5", "3", "5")))
    # comparison stars: the same excess statistic (must be consistent with zero)
    cz = []
    for s in range(1, len(rows)):
        q = M[M.star == s]; fp = q[q.kind == "pre"].f3c.dropna(); fe = q[q.kind == "ev"].f3c.dropna()
        if len(fp) >= 3 and len(fe) >= 2:
            sp = max(1.4826 * np.median(np.abs(fp - fp.median())), 1e-9)
            cz.append(((fe.mean() - fp.median()) / fp.median(), (fe.mean() - fp.median()) / (sp * np.sqrt(1.0 / len(fe) + 1.0 / len(fp)))))
    res["n_comp"] = len(cz)
    res["comp_frac_max"] = float(np.max(np.abs([v[0] for v in cz]))) if cz else np.nan
    res["comp_snr_max"] = float(np.max(np.abs([v[1] for v in cz]))) if cz else np.nan
    # P1 centroid of the excess from first moments (pixels, relative to the star's own pre-event centroid)
    Mp = a[["m0c", "mxc", "myc"]].dropna().values; Me = b[["m0c", "mxc", "myc"]].dropna().values
    if sgn < 0: Mp, Me = Me, Mp                                # centroid of the missing light for a dip
    if len(Mp) >= 3 and len(Me) >= 2 and Me[:, 0].mean() > Mp[:, 0].mean():
        cx, cy, ex, ey, d0 = boot_centroid(Mp, Me)
        sx0 = Mp[:, 1].mean() / Mp[:, 0].mean(); sy0 = Mp[:, 2].mean() / Mp[:, 0].mean()
        res.update(exc_dx=float(cx - sx0), exc_dy=float(cy - sy0), exc_edx=ex, exc_edy=ey)
        res["exc_off"] = float(np.hypot(cx - sx0, cy - sy0)); res["exc_off_err"] = float(np.hypot(ex, ey))
        # comparison-star calibration of the centroid error: frame-to-frame scatter of each comparison star's centroid, scaled to the flare flux
        sc = []
        for s in range(1, len(rows)):
            q = M[(M.star == s)].dropna(subset=["m0", "mx", "my"])
            if len(q) >= 6: sc.append(np.hypot(np.std(q.mx / q.m0), np.std(q.my / q.m0)))
        if sc:
            frac = d0 / Mp[:, 0].mean()
            res["exc_off_err_comp"] = float(np.median(sc) * np.sqrt(1.0 / len(Me) + 1.0 / len(Mp)) * (1 + 1 / max(frac, 1e-3)))
        # per-frame track of the excess centroid (frames with excess > 40 % of the largest)
        tr = []
        m0p = Mp.mean(0)
        for _, r_ in (b if sgn > 0 else b.iloc[0:0]).dropna(subset=["m0c"]).iterrows():
            d0k = r_.m0c - m0p[0]
            if d0k > 0.4 * (Me[:, 0].max() - m0p[0]): tr.append((r_.exp, (r_.mxc - m0p[1]) / d0k - sx0, (r_.myc - m0p[2]) / d0k - sy0))
        tr = np.array(tr)
        if len(tr) >= 3:
            res["track_slope_x"] = float(np.polyfit(tr[:, 0], tr[:, 1], 1)[0]); res["track_slope_y"] = float(np.polyfit(tr[:, 0], tr[:, 2], 1)[0])
            res["track_rms"] = float(np.hypot(np.std(tr[:, 1]), np.std(tr[:, 2]))); res["track_n"] = len(tr)
    # P3 flags in the core and peak-pixel share
    for kd, q in (("pre", a), ("ev", b)):
        res[f"dnu_core_{kd}"] = int(q.n_dnu_core.sum()); res[f"sat_core_{kd}"] = int(q.n_sat_core.sum())
        res[f"jump_frames_{kd}"] = int((q.n_jump_core > 0).sum()); res[f"frames_{kd}"] = int(len(q))
        res[f"peak_share_{kd}"] = float(q.peak_share.median())
    res["dq_or_ev"] = int(np.bitwise_or.reduce(b.dq_or_core.values.astype(np.int64))) if len(b) else 0
    # aligned images for the difference and the displaced-source search
    kp = [k for k in range(len(exps)) if kind[k] == "pre" and okf[k]]; ke = [k for k in range(len(exps)) if kind[k] == "ev" and okf[k]]
    A_pre = np.array([P.aligned(data[0, k] / fac[k], px[0, k], py[0, k]) for k in kp]); A_ev = np.array([P.aligned(data[0, k] / fac[k], px[0, k], py[0, k]) for k in ke])
    med_pre = np.median(A_pre, 0); med_ev = np.median(A_ev, 0); diff = sgn * (med_ev - med_pre)
    diff -= np.median(diff)
    S = diff.shape[0]; c0 = S // 2
    yy, xx = np.mgrid[0:S, 0:S]; rr = np.hypot(xx - c0, yy - c0)
    from scipy import ndimage
    sm = ndimage.uniform_filter(diff, 3) * 9
    noise = 1.4826 * np.median(np.abs(sm[(rr > 6) & (rr < 19)] - np.median(sm[(rr > 6) & (rr < 19)])))
    core = rr <= 3
    res["diff_core_sum"] = float(diff[core].sum()); res["diff_core_snr"] = float(sm[c0 - 1:c0 + 2, c0 - 1:c0 + 2].max() / max(noise, 1e-9))
    res["diff_peak_share"] = float(diff[core].max() / max(diff[core].sum(), 1e-9))
    pk = np.unravel_index(np.argmax(np.where(core, diff, -np.inf)), diff.shape)
    res["diff_peak_dx"] = int(pk[1] - c0); res["diff_peak_dy"] = int(pk[0] - c0)
    off = (rr > 5) & (rr < 18)
    j = np.unravel_index(np.argmax(np.where(off, sm, -np.inf)), sm.shape)
    res["off_max_snr"] = float(sm[j] / max(noise, 1e-9)); res["off_max_dx"] = int(j[1] - c0); res["off_max_dy"] = int(j[0] - c0)
    res["off_min_snr"] = float(np.min(np.where(off, sm, np.inf)) / max(noise, 1e-9))
    # small-body query at the event time
    if do_sb:
        try:
            meta = P.header_meta(P.cal_key(ds, inf.exp.values[int(round(tp))], det))
            res.update(sb_ident(float(st.ra.values[row]), float(st.dec.values[row]), meta["start"], meta))
            res["event_start_utc"] = meta["start"]
        except Exception as e:      # noqa
            res.update(sb_status="FAILED " + repr(e)[:100], sb_n=-1)
    res["status"] = "ok"
    os.makedirs(out, exist_ok=True)
    np.savez_compressed(os.path.join(out, f"pix_{name}.npz"), exps=exps, kind=kind, data=data[0], dq=dq[0], px=px[0], py=py[0], fac=fac, med_pre=med_pre, med_ev=med_ev, diff=diff,
                        comp_rows=np.array(comps), mjd=inf.mjd_mid.values[exps])
    M.to_csv(os.path.join(out, f"pix_{name}_phot.csv"), index=False)
    # figure
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, axs = plt.subplots(1, 5, figsize=(17, 3.6))
        v = np.nanpercentile(med_pre, [5, 99.5])
        axs[0].imshow(med_pre, origin="lower", vmin=v[0], vmax=v[1], cmap="gray"); axs[0].set_title(f"pre-event median ({len(kp)})", fontsize=8)
        axs[1].imshow(med_ev, origin="lower", vmin=v[0], vmax=v[1], cmap="gray"); axs[1].set_title(f"event median ({len(ke)})", fontsize=8)
        dv = np.nanpercentile(np.abs(diff), 99.7)
        axs[2].imshow(diff, origin="lower", vmin=-dv, vmax=dv, cmap="RdBu_r"); axs[2].set_title("event - pre (aligned)", fontsize=8)
        for ax in axs[:3]:
            ax.plot([c0 - 6, c0 - 3], [c0, c0], "y-", lw=0.8); ax.plot([c0, c0], [c0 - 6, c0 - 3], "y-", lw=0.8); ax.set_xticks([]); ax.set_yticks([])
        for r, col in (("1.5", "C0"), ("3", "C1"), ("5", "C2")):
            q = tg.dropna(subset=[f"f{r}c"]); base = q[q.kind == "pre"][f"f{r}c"].median()
            axs[3].plot(q.exp, q[f"f{r}c"] / base - 1, "o-", ms=3, lw=0.6, color=col, label=f"r={r} pix")
        for s in range(1, len(rows)):
            q = M[M.star == s].dropna(subset=["f3c"]); base = q[q.kind == "pre"].f3c.median()
            axs[3].plot(q.exp, q.f3c / base - 1, "-", lw=0.4, color="0.6")
        axs[3].axvline(tp, color="k", ls=":", lw=0.6); axs[3].legend(fontsize=6); axs[3].set_xlabel("exposure index"); axs[3].set_ylabel("pixel aperture flux / pre - 1")
        axs[3].set_title("grey: comparison stars", fontsize=8)
        axs[4].plot(tg.exp, tg.mxc / tg.m0c, "o", ms=3, label="x"); axs[4].plot(tg.exp, tg.myc / tg.m0c, "s", ms=3, label="y")
        axs[4].axvline(tp, color="k", ls=":", lw=0.6); axs[4].set_xlabel("exposure index"); axs[4].set_ylabel("centroid - predicted (pix)"); axs[4].legend(fontsize=6)
        fig.suptitle(f"{name}  excess centroid offset {res.get('exc_off', np.nan):.3f} +- {res.get('exc_off_err', np.nan):.3f} pix; ap S/N {res.get('snr_ap1.5', np.nan):.1f}/{res.get('snr_ap3', np.nan):.1f}/{res.get('snr_ap5', np.nan):.1f}", fontsize=9)
        fig.tight_layout(); fig.savefig(os.path.join(out, f"pix_{name}.png"), dpi=100); plt.close(fig)
    except Exception as e:      # noqa
        res["fig_error"] = repr(e)[:100]
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("csv"); ap.add_argument("--out", default=os.path.join(L.WORK, "vet")); ap.add_argument("--only", default=""); ap.add_argument("--nosb", action="store_true")
    ap.add_argument("--table", default="pixvet.csv"); ap.add_argument("--part", default="")
    a = ap.parse_args()
    cands = pd.read_csv(a.csv)
    only = set(a.only.split(",")) if a.only else None
    os.makedirs(a.out, exist_ok=True)
    tabf = os.path.join(a.out, a.table)
    done = pd.read_csv(tabf) if os.path.exists(tabf) else pd.DataFrame()
    rows = [] if not len(done) else done.to_dict("records")
    have = set(done.name) if len(done) else set()
    for _, c in cands.reset_index(drop=True).iterrows():
        md = str(c.get("mode", "real"))
        nm = f"{c.ds}_{c.det}_d{int(c.date)}_{int(c.sid)}" + ("" if md in ("real", "null") else "_" + md)
        if a.part and (_ % int(a.part.split("/")[1])) != int(a.part.split("/")[0]): continue
        if only and f"{c.ds}:{c.det}:{int(c.date)}:{int(c.sid)}" not in only: continue
        if nm in have: continue
        try:
            r = vet_one(c, a.out, do_sb=not a.nosb)
        except Exception as e:      # noqa
            import traceback; traceback.print_exc()
            r = dict(name=nm, status="ERROR " + repr(e)[:150])
        rows.append(r)
        pd.DataFrame(rows).to_csv(tabf, index=False)
        print(nm, r.get("status"), {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items() if k in ("exc_off", "exc_off_err", "snr_ap1.5", "snr_ap3", "snr_ap5", "frac_ap3", "comp_snr_max", "off_max_snr", "sb_n", "sb_status")}, flush=True)
