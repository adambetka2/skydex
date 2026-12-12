"""C2 of RULES_C, geometry: which public Roman exposures cover part of the orbit family of an object of roman-1020-kbo-candidates.
Step 1 (every row of the release-wide visit index = first and last exposure of every visit): cloud at the row's time seen from
        the Roman stand-in (Earth's centre + 0.01 au), weight within 1.2 deg of the row's reference position (generous: the field is
        0.8 x 0.4 deg and the stand-in can be 0.005 au off, 0.3 deg for an orbit sample at 1 au).
Step 2 (visits holding weight in step 1): every exposure and detector of the visit from its own wcs file (footprint s_region,
        Roman's state from the metadata): covered weight per exposure and per visit (union of its footprints).
usage: C2_roman_cover.py [object id] -> work/satellite/C/<id>_roman_step1.csv, <id>_roman_step2.csv, <id>_roman_cover.txt"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, "code")
import clib, s3util
from astropy.time import Time
OBJ = sys.argv[1] if len(sys.argv) > 1 else "SH-R1020-007"; W = "work/satellite/C"; MINW = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
CL = {t: dict(np.load("%s/%s_cloud_%s.npz" % (W, OBJ, t))) for t in "ATB"}
for c in CL.values(): c["w"] = c["w"] / c["w"].sum()
t0 = float(CL["A"]["t0"]); V = pd.read_csv("work/transients/followup/CT1_third_roman_visits.csv"); out = open("%s/%s_roman_cover.txt" % (W, OBJ), "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
say("%s: Roman coverage of the orbit family. Visit index: %d rows, %d visits, %d programs, %s to %s" % (OBJ, len(V), V.visit.nunique(), V.prog.nunique(), V.start.min()[:10], V.start.max()[:10]))
# step 1
V["tq"] = (V.mjd_mid * 4).round() / 4; res = {t: np.zeros(len(V)) for t in CL}; near = np.zeros(len(V), bool)
for tq, g in V.groupby("tq"):
    R, Vv = clib.l2_approx(np.array([tq]))
    for t, c in CL.items():
        ra, dec, pE, pN, *_ = clib.predict(c["r"], c["v"], c["temit"], tq, R[0], Vv[0]); rate = np.hypot(pE, pN) / 3600.0 * 24 * 0.13 + 0.05          # motion in the 0.125 d to the row's own time, deg
        for i, r in zip(g.index, g.itertuples()):
            d = clib.sep_deg(ra, dec, r.ra_ref, r.dec_ref); m = d < 1.2 + rate
            if m.any():
                if t == "A": near[i] = True
                Re, Ve = clib.l2_approx(np.array([r.mjd_mid])); ra2, dec2, *_ = clib.predict(c["r"][m], c["v"][m], c["temit"][m], r.mjd_mid, Re[0], Ve[0]); res[t][i] = c["w"][m][clib.sep_deg(ra2, dec2, r.ra_ref, r.dec_ref) < 1.2].sum()
for t in CL: V["w1_" + t] = res[t]
V["discovery"] = (np.abs(V.mjd_mid - t0) < 0.2) & (clib.sep_deg(V.ra_ref, V.dec_ref, float(CL["A"]["ra"]), float(CL["A"]["dec"])) < 1.0)
S1 = V[(V.w1_A > 0) | (V.w1_T > 0) | (V.w1_B > 0)].copy(); S1[["prog", "visit", "exp", "filt", "start", "exptime", "exposure_type", "ra_ref", "dec_ref", "w1_A", "w1_T", "w1_B", "discovery"]].to_csv("%s/%s_roman_step1.csv" % (W, OBJ), index=False)
o = S1[~S1.discovery]; vv = o.groupby(["prog", "visit"]).agg(start=("start", "min"), filt=("filt", "first"), typ=("exposure_type", "first"), exptime=("exptime", "max"), wA=("w1_A", "max"), wT=("w1_T", "max"), wB=("w1_B", "max")).reset_index().sort_values("wA", ascending=False)
say("step 1 (1.2 deg circle about each row's reference position): %d rows of %d visits hold any weight; %d of them rows of the discovery stare (weights A %.3f, T %.3f, B %.3f)" % (len(S1), S1.visit.nunique(), S1.discovery.sum(), S1[S1.discovery].w1_A.max() if S1.discovery.any() else 0, S1[S1.discovery].w1_T.max() if S1.discovery.any() else 0, S1[S1.discovery].w1_B.max() if S1.discovery.any() else 0))
say("  other visits with weight: %d; with T > 0: %d; with B > 0: %d; largest weight of A in one other visit %.5f; number with A >= 0.001: %d; by program: %s" % (len(vv), (vv.wT > 0).sum(), (vv.wB > 0).sum(), vv.wA.max() if len(vv) else 0, (vv.wA >= 0.001).sum(), vv.groupby("prog").size().to_dict()))
if len(vv): say(vv.head(25).round(5).to_string(index=False))
# step 2: exact footprints for the visits above the weight floor
todo = vv[(vv.wA >= MINW) | (vv.wT > 0) | (vv.wB > 0)]; say("\nstep 2 (footprints and Roman's own state) for %d visits (weight floor on A in step 1: %g)" % (len(todo), MINW))
if len(todo):
    want = set(todo.visit); keys = []
    for line in open("data/index/keys.tsv"):
        k = line.split("\t")[0]
        if k.endswith("_wcs.asdf") and k.split("/")[-1][:20] in want: keys.append(k)
    say("  %d wcs files" % len(keys)); rows = []; byexp = {}
    for k in keys: byexp.setdefault(k.split("/")[-1].split("_wfi")[0], []).append(k)
    for exp, kk in sorted(byexp.items()):
        metas = [clib.wcs_meta(s3util.get(k, "%s/wcs/%s" % (W, k.split("/")[-1]))) for k in kk]; m0 = metas[0]; R, Vv = clib.roman_helio(m0, m0["mid"]); row = dict(prog=kk[0].split("/")[2], visit=exp[:20], exp=exp, filt=m0["filt"], mjd=m0["mid"], exptime=m0["exptime"], ndet=len(kk))
        for t, c in CL.items():
            ra, dec, pE, pN, *_ = clib.predict(c["r"], c["v"], c["temit"], m0["mid"], R, Vv); ins = np.zeros(len(ra), bool)
            for m in metas: ins |= clib.inside(ra, dec, clib.polygon(m["s_region"]))
            row["w_" + t] = c["w"][ins].sum(); row["rate_" + t] = float(np.median(np.hypot(pE, pN)[ins])) if ins.any() else np.nan; row["_ins_" + t] = ins
        rows.append(row)
    S2 = pd.DataFrame(rows); S2.drop(columns=[c for c in S2 if c.startswith("_")]).round(6).to_csv("%s/%s_roman_step2.csv" % (W, OBJ), index=False)
    for (p, v), g in S2.groupby(["prog", "visit"]):
        u = {t: CL[t]["w"][np.any(np.stack(g["_ins_" + t].values), axis=0)].sum() for t in CL}
        if max(u.values()) > 0: say("  %s %s (%s, %s, %d exposures of %.0f s): covered weight of the visit A %.5f, T %.5f, B %.5f; median rate of the covered samples %.1f arcsec/h" % (p, v, Time(g.mjd.min(), format="mjd").isot[:16], g.filt.iloc[0], len(g), g.exptime.median(), u["A"], u["T"], u["B"], np.nanmedian(g.rate_A)))
    say("  visits with any covered weight after step 2: %d; total of A over them (an upper bound, visits overlap in samples): %.5f" % (S2.groupby("visit").w_A.max().gt(0).sum(), S2.groupby("visit").w_A.max().sum()))
out.close()
