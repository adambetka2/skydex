"""Rules T1-T5: period search in the ZTF light curves with shuffle and comparison-star false-alarm calibration, injection limits, eclipse-like points.
usage: f15_ztf.py <iwd> shuffle <k> <n> | inject <k> <n> | final     (amendment E9: 300 shuffles, bisection in amplitude; workers k of n)
-> work/wd/fu/ztf_<iwd>.json, ztf_<iwd>.npz; intermediate files in work/wd/fu/ztfwork/"""
import sys; sys.path.insert(0, "code/wd/fu")
from fumodel import *
from astropy.timeseries import LombScargle
i = int(sys.argv[1]); MODE = sys.argv[2]; KW, NW = (int(sys.argv[3]), int(sys.argv[4])) if MODE != "final" else (0, 1); NSH = 300; WK = FU + "/ztfwork"; os.makedirs(WK, exist_ok=True); R = FU + "/raw/%d" % i; rng = np.random.default_rng(20261212 + i)
def load(path):
    z = pd.read_csv(path); 
    if not len(z): return {}
    z = z[(z.catflags == 0) & (z.magerr > 0)].copy(); z["y"] = z.mag - z.groupby("oid").mag.transform("median"); return {b: (q.hjd.values - 2400000.5, q.y.values, q.magerr.values) for b, q in z.groupby("filtercode")}
def merged(L): 
    use = [b for b in ("zg", "zr") if b in L and len(L[b][0]) >= 30]
    if not use: return None
    return use, np.concatenate([L[b][0] for b in use]), np.concatenate([L[b][1] for b in use]), np.concatenate([L[b][2] for b in use]), np.concatenate([np.full(len(L[b][0]), k) for k, b in enumerate(use)])
T = load(R + "/ztf_target_bypos.csv" if os.path.exists(R + "/ztf_target_bypos.csv") else R + "/ztf_target.csv");  M = merged(T); res = dict(iwd=i, n_points={b: len(v[0]) for b, v in T.items()}, nights={b: int(len(np.unique(np.floor(v[0])))) for b, v in T.items()})
if M is None: json.dump(dict(res, verdict="no usable light curve"), open(FU + "/ztf_%d.json" % i, "w"), indent=1); print(res); sys.exit()
use, t, y, dy, bi = M; span = t.max() - t.min(); df = 1 / (10 * span); f0 = 1 / 20.0; nf = int((1 / 0.03 - f0) / df) + 1; freq = f0 + df * np.arange(nf); res.update(bands_used=use, span_days=float(span), n_freq=nf, rsd_mag={b: float(1.4826 * np.median(np.abs(v[1] - np.median(v[1])))) for b, v in T.items()}, median_err={b: float(np.median(v[2])) for b, v in T.items()})
def pg(t_, y_, dy_): return LombScargle(t_, y_, dy_, fit_mean=True, center_data=True).power(freq, method="fast", assume_regular_frequency=True)
def sinfit(t_, y_, dy_, f):
    A = np.column_stack([np.ones(len(t_)), np.sin(2 * np.pi * f * t_), np.cos(2 * np.pi * f * t_)]) / dy_[:, None]; cov = np.linalg.inv(A.T @ A); p = cov @ A.T @ (y_ / dy_); r = y_ / dy_ - A @ p; sc = max(1.0, np.sum(r ** 2) / (len(t_) - 3)); amp = np.hypot(p[1], p[2]); J = np.array([0, p[1] / amp, p[2] / amp]); return float(amp), float(np.sqrt(J @ cov @ J * sc))
if MODE == "shuffle":
    rng = np.random.default_rng([20261212, i, 1, KW]); out = []
    for s in range(NSH):
        if s % NW != KW: continue
        ys = y.copy(); ds = dy.copy()
        for k in range(len(use)): m = np.where(bi == k)[0]; pm = rng.permutation(m); ys[m] = y[pm]; ds[m] = dy[pm]
        out.append(float(pg(t, ys, ds).max()))
    np.save(WK + "/sh_%d_%d_%d.npy" % (i, KW, NW), np.array(out)); print("shuffle worker", KW, len(out), max(out)); sys.exit()
import glob
sh = np.concatenate([np.load(f) for f in sorted(glob.glob(WK + "/sh_%d_*_*.npy" % i))]); assert len(sh) == NSH, "shuffles incomplete: %d" % len(sh)
thr = float(sh.max()); cmp_rows = []
try: C = pd.read_csv(R + "/ztf_comparison.csv", dtype={"source_id": str})
except Exception: C = pd.DataFrame()
def faint(L): return int(sum(((L[b][1] - np.median(L[b][1])) > 5 * 1.4826 * np.median(np.abs(L[b][1] - np.median(L[b][1])))).sum() for b in use if b in L))
cf = WK + "/cmp_%d.csv" % i
if os.path.exists(cf): CP = pd.read_csv(cf, dtype={"source_id": str})
else:
    for c in C.itertuples():
        L = load(R + "/ztf_cmp_%s.csv" % c.source_id); m = merged({b: v for b, v in L.items() if b in use})
        if m is None: continue
        _, tc, yc, dc, _ = m; Pc = pg(tc, yc, dc); kc = int(np.argmax(Pc)); cmp_rows.append(dict(source_id=c.source_id, n=len(tc), pmax=float(Pc[kc]), fpk=float(freq[kc]), n_faint=faint(L), rsd=float(1.4826 * np.median(np.abs(yc - np.median(yc))))))
    CP = pd.DataFrame(cmp_rows); CP.to_csv(cf, index=False)
cmax = float(CP.pmax.max()) if len(CP) else np.nan
def passes(P_, t_, y_, dy_):
    k = int(np.argmax(P_)); f = float(freq[k]); p = float(P_[k]); c1 = p > thr; c2 = bool(len(CP) and p > cmax); c3 = abs(f - round(f)) > 0.02; c4 = bool(len(CP) == 0 or (np.abs(CP.fpk - f) < 0.02).sum() < 3); amps = {use[kk]: sinfit(t_[bi == kk], y_[bi == kk], dy_[bi == kk], f) for kk in range(len(use))}; c5 = all(a / e > 3 for a, e in amps.values())
    return (c1 and c2 and c3 and c4 and c5), dict(f=f, period_d=1 / f, power=p, above_shuffle=c1, above_all_comparison=c2, not_alias=c3, not_shared_with_comparison=c4, amplitude_3sigma_each_band=c5, amplitude_mag={b: a for b, (a, e) in amps.items()}, amplitude_err={b: e for b, (a, e) in amps.items()})
AMPS = [0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.30]; PERIODS = np.exp(np.linspace(np.log(0.05), np.log(5.0), 25))
if MODE == "inject":
    rng = np.random.default_rng([20261212, i, 2]); phases = rng.uniform(0, 2 * np.pi, (len(PERIODS), 4)); out = []
    def rec(a, per, ph):
        yi = y + a * np.sin(2 * np.pi * t / per + ph); good, d_ = passes(pg(t, yi, dy), t, yi, dy); fi = 1 / per; return bool(good and min(abs(d_["f"] - g_) / g_ for g_ in (fi, fi + 1, abs(fi - 1) + 1e-9)) < 0.01)
    for jp, per in enumerate(PERIODS):
        for jq in range(4):
            if (jp * 4 + jq) % NW != KW: continue
            lo, hi = 0, len(AMPS)                       # smallest index recovered; len(AMPS) = none
            if not rec(AMPS[-1], per, phases[jp, jq]): first = len(AMPS)
            else:
                hi = len(AMPS) - 1
                while lo < hi:
                    mid = (lo + hi) // 2
                    if rec(AMPS[mid], per, phases[jp, jq]): hi = mid
                    else: lo = mid + 1
                first = lo
            out.append(dict(jp=jp, jq=jq, period=float(per), first_recovered_index=int(first)))
    json.dump(out, open(WK + "/inj_%d_%d_%d.json" % (i, KW, NW), "w")); print("inject worker", KW, len(out)); sys.exit()
P0 = pg(t, y, dy); k0 = int(np.argmax(P0)); fpk = float(freq[k0]); pmax = float(P0[k0])
ok, det = passes(P0, t, y, dy); res.update(peak=det, shuffle_threshold_max_of_300=thr, shuffle_median=float(np.median(sh)), n_shuffle=NSH, comparison_n=len(CP), comparison_pmax_max=cmax, comparison_pmax_median=float(CP.pmax.median()) if len(CP) else None, comparison_rank_of_target=int((CP.pmax > pmax).sum()) + 1 if len(CP) else None, comparison_rsd_median=float(CP.rsd.median()) if len(CP) else None,
           period_claimed=bool(ok and len(CP) >= 10), top_peaks=[dict(f=float(freq[j]), period_d=float(1 / freq[j]), power=float(P0[j])) for j in np.argsort(P0)[::-1][:400:80]])
res["per_band"] = {b: (lambda P_: dict(n=len(v[0]), period_d=float(1 / freq[int(np.argmax(P_))]), power=float(P_.max())))(pg(*v)) for b, v in T.items() if len(v[0]) >= 30}
inj = [x for f in sorted(glob.glob(WK + "/inj_%d_*_*.json" % i)) for x in json.load(open(f))]
if inj:
    fi_ = np.array([x["first_recovered_index"] for x in inj]); frac = [float((fi_ <= ja).mean()) for ja in range(len(AMPS))]; lim = [a for a, f_ in zip(AMPS, frac) if f_ >= 0.9]
    res["injection"] = dict(n_pairs=len(inj), amplitudes=AMPS, recovered_fraction=frac, limit_mag=lim[0] if lim else None, smallest_recovered_by_period={("%.3f" % p_): [AMPS[x["first_recovered_index"]] if x["first_recovered_index"] < len(AMPS) else None for x in inj if x["jp"] == jp] for jp, p_ in enumerate(PERIODS)})
nf_t = faint(T); res["eclipse_like"] = dict(target=nf_t, comparison=[int(x) for x in CP.n_faint] if len(CP) else [], verdict="box search needed" if nf_t >= 3 and len(CP) and (CP.n_faint < nf_t).sum() >= 19 else "no eclipse-like points")
res["verdict"] = ("PERIOD %.5f d" % det["period_d"]) if res["period_claimed"] else "no period"
nb = 4000; edges = np.linspace(0, nf, nb + 1).astype(int); pmaxbin = np.array([P0[a:b].max() for a, b in zip(edges[:-1], edges[1:])]); fbin = np.array([freq[a:b][np.argmax(P0[a:b])] for a, b in zip(edges[:-1], edges[1:])])
np.savez(FU + "/ztf_%d.npz" % i, f=fbin, p=pmaxbin, t=t, y=y, dy=dy, band=bi, shuffle=sh, cmp_pmax=CP.pmax.values if len(CP) else np.array([]), cmp_fpk=CP.fpk.values if len(CP) else np.array([]))
json.dump(res, open(FU + "/ztf_%d.json" % i, "w"), indent=1); print(json.dumps({k: v for k, v in res.items() if k not in ("top_peaks", "injection")}, default=str)[:2500]); print(res.get("injection", {}).get("recovered_fraction"), res.get("injection", {}).get("limit_mag"))
