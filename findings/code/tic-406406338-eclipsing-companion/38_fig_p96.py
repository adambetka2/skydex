"""Step 38: second figure for a candidate: (a) sky-frame centroid of the transit signal per sector (33_centroid_sky.py) with the
target, Gaia DR3 neighbours and, in grey, the same measurement for known TOIs in sector 96 (method control; p96 copy of 38_fig_p99.py, labels only); (b) depth by sector,
QLP light curve (25_deep.py) and own TESScut 3x3 aperture (33_centroid_sky.py); (c) fold at phase 0.5 (secondary) and (d) odd and even
transits, 20-minute bins, on the fitted ephemeris. Usage: 38_fig.py <tic> out.png"""
import sys, json, glob, csv, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": ["Helvetica Neue", "Helvetica", "DejaVu Sans"], "font.size": 8, "axes.facecolor": "#FAFAFA", "figure.facecolor": "#FAFAFA", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False})
tic = sys.argv[1]; C = json.load(open("cand/centroid_%s.json" % tic)); D = {r["tic"]: r for r in csv.DictReader(open("deep/deep.csv"))}[tic]
E = json.load(open("cand/timing_%s.json" % tic))["ephemeris"]; P, t0, T14 = E["P"], E["T0"], float(D["trap_T14_d"])
z = np.load("deep/lc_%s.npz" % tic); t, f = z["t"], z["f"].astype(float)
fig, ax = plt.subplots(1, 4, figsize=(12.5, 3.0))
a = ax[0]; tgt = C["positions"][0]
for g in glob.glob("cand/ctrl_centroid_*.json"):
    o = json.load(open(g)); s = o["sectors"][0]
    if "east_arcsec" in s and o["positions"]: a.errorbar(s["east_arcsec"] - o["positions"][0]["east"] + tgt["east"], s["north_arcsec"] - o["positions"][0]["north"] + tgt["north"], xerr=s["err_east"], yerr=s["err_north"], fmt="s", c="#C9C7BF", ms=3, lw=0.6)
for s in C["sectors"]:
    if "east_arcsec" in s: a.errorbar(s["east_arcsec"], s["north_arcsec"], xerr=s["err_east"], yerr=s["err_north"], fmt="o", c="#5B7B9A", ms=3, lw=0.7)
m = C["mean_offset"]; a.errorbar(m["east"], m["north"], xerr=m["err_east"], yerr=m["err_north"], fmt="D", c="#C2603F", ms=5, lw=1)
for p in C["positions"]:
    a.plot(p["east"], p["north"], "*" if p is tgt else "^", c="#2F2F2F" if p is tgt else "#8A6F9E", ms=9 if p is tgt else max(3, 12 - (p["G"] or 21) / 2))
    if p is not tgt and abs(p["east"]) < 40 and abs(p["north"]) < 40 and (p["G"] or 99) < 19: a.annotate("G %.1f" % p["G"] if p["G"] else "", (p["east"], p["north"]), fontsize=6, xytext=(3, 3), textcoords="offset points")
a.set_xlim(42, -42); a.set_ylim(-42, 42); a.set_aspect("equal"); a.set_xlabel("east (arcsec)"); a.set_ylabel("north (arcsec)")
a.set_title("dip centroid: sectors (blue), mean (red), star (*),\nGaia neighbours (purple), known TOIs S96 (grey)", fontsize=7)
a = ax[1]; ps = [x.split(":") for x in D["per_sector"].split()]; sec = [int(x[0]) for x in ps]; dd = [float(x[1].split("+-")[0]) for x in ps]; de = [float(x[1].split("+-")[1]) for x in ps]
a.errorbar(sec, dd, de, fmt="o", c="#5B7B9A", ms=3, lw=0.8, label="QLP light curve")
cs = [(s["sector"], s["depth_ppt_by_aperture"]["3x3"]) for s in C["sectors"] if "depth_ppt_by_aperture" in s]
a.plot([x[0] for x in cs], [x[1] for x in cs], "x", c="#C2603F", ms=5, label="TESScut 3x3 difference image")
a.axhline(1e3 * float(D["depth"]), c="#9A9A94", lw=0.6); a.set_ylim(0, 1.6 * max(dd + [x[1] for x in cs])); a.set_xlabel("TESS sector"); a.set_ylabel("depth (ppt)"); a.legend(fontsize=6, frameon=False); a.set_title("depth by sector and reduction", fontsize=8)
def binned(x, y, w):
    e = np.arange(x.min(), x.max() + w, w); c = 0.5 * (e[1:] + e[:-1]); mu = []; er = []
    for lo, hi in zip(e[:-1], e[1:]):
        k = (x >= lo) & (x < hi); mu.append(np.mean(y[k]) if k.sum() > 3 else np.nan); er.append(np.std(y[k]) / np.sqrt(k.sum()) if k.sum() > 3 else np.nan)
    return c, np.array(mu), np.array(er)
ph = ((t - t0) / P) % 1.0; d2 = (ph - 0.5) * P * 24; k = np.abs(d2) < 6; x, y, e_ = binned(d2[k], 1e3 * (f[k] - 1), 1 / 3)
a = ax[2]; a.errorbar(x, y, e_, fmt="o", c="#5B7B9A", ms=2.5, lw=0.7); a.axhline(0, c="#9A9A94", lw=0.6); a.axvspan(-12 * T14, 12 * T14, color="#E8E4DA", lw=0)
S2 = json.load(open("cand/secondary_%s.json" % tic)); a.set_title("phase 0.5: %.2f +- %.2f ppt" % (S2["secondary_phase05_ppt"], S2["secondary_phase05_err_ppt"]), fontsize=8); a.set_xlabel("hours from phase 0.5"); a.set_ylabel("flux (ppt)")
a.set_ylim(-3 * max(S2["secondary_phase05_err_ppt"] * 5, 1), 3 * max(S2["secondary_phase05_err_ppt"] * 5, 1))
a = ax[3]; ep = np.round((t - t0) / P).astype(int); dt = (t - t0 - ep * P) * 24
for par, col, lab in ((1, "#5B7B9A", "odd"), (0, "#C2603F", "even")):
    k = (np.abs(dt) < 6) & (ep % 2 == par); x, y, e_ = binned(dt[k], 1e3 * (f[k] - 1), 1 / 3); a.errorbar(x, y, e_, fmt="o", c=col, ms=2.5, lw=0.7, label=lab)
a.legend(fontsize=6, frameon=False); a.set_xlabel("hours from mid-transit"); a.set_title("odd vs even: %.1f sigma apart" % S2["odd_even_sigma"], fontsize=8)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=90)
