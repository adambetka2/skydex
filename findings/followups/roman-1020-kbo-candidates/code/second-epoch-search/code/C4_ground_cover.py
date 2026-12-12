"""C3 of RULES_C, test of the frame lists against the orbit families of SH-R1020-007 (amendments C-3 and C-4 for the details).
For every listed frame (DECam from NOIRLab; MegaCam, HSC, Suprime-Cam from CADC): expected magnitude in its band, estimated
5-sigma limit (m0 + 1.25 log10 t), whether it is deep by the rule (limit >= expected + 0.3), covered weight of A, T and B at its
own time seen from the Earth's centre. T and B move under the N-body model of code/movers/orbfit.py (imported unchanged); A is
two-body. Groups by the rule: deep frames with centres within 0.3 deg and start times within 1.5 d, 3 or more; score = covered
weight of T (union over the group) x number of deep frames. Stack groups (C-4 c): 10 or more frames of one telescope and band
within 0.3 deg in one night with stack limit >= expected + 0.8.
usage: C4_ground_cover.py -> work/satellite/C/ground_frames.csv, ground_groups.csv, ground_stack_groups.csv, ground_cover.txt"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, "code/movers")
import clib, orbfit
from astropy.time import Time
W = "work/satellite/C"; OBJ = "SH-R1020-007"; out = open(W + "/ground_cover.txt", "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
R_ = 24.33; EXPM = dict(g=R_ + 0.7, r=R_, i=R_ - 0.3, z=R_ - 0.4, y=R_ - 0.4, VR=R_ + 0.2, gri=R_ + 0.2, B=R_ + 1.0, V=R_ + 0.4)
M0 = dict(DECam=dict(g=21.6, r=21.4, i=20.9, z=20.2, VR=21.8), MegaCam=dict(g=21.8, r=21.5, i=21.0, z=20.0, gri=21.9), HSC=dict(g=22.6, r=22.3, i=21.9, z=21.2, y=20.4), SuprimeCam=dict(B=22.6, V=22.6, g=22.6, r=22.3, i=21.9, z=21.2))
def band_decam(s):
    t = str(s).split()[0]; return t if t in ("g", "r", "i", "z", "VR") else ("y" if t == "Y" else None)
def band_cadc(inst, s):
    s = str(s)
    if inst == "MegaCam":
        t = s.split(".")[0].lower(); return {"g": "g", "r": "r", "i": "i", "z": "z", "gri": "gri"}.get(t)
    if inst == "HSC":
        u = s.upper().replace("HSC-", ""); return {"G": "g", "R": "r", "R2": "r", "I": "i", "I2": "i", "Z": "z", "Y": "y"}.get(u)
    if inst == "SuprimeCam":
        u = s.upper(); return {"SDSS_G": "g", "SDSS_R": "r", "SDSS_I": "i", "SDSS_Z": "z", "W-J-B": "B", "W-J-V": "V", "W-C-RC": "r", "W-S-R+": "r", "W-C-IC": "i", "W-S-I+": "i", "W-S-Z+": "z", "W-S-G+": "g", "W-S-ZR": "z", "W-S-ZB": "z"}.get(u)
    return None
F = []
if os.path.exists(W + "/frames_decam.csv"):
    d = pd.read_csv(W + "/frames_decam.csv", low_memory=False); n0 = len(d); d = d.sort_values("proc_type").drop_duplicates("dateobs_min")
    say("DECam: %d archive files, %d exposures (distinct start times), %s to %s" % (n0, len(d), d.caldat.min(), d.caldat.max()))
    F.append(pd.DataFrame(dict(tel="DECam", id=d.archive_filename.str.split("/").str[-1], mjd=d.mjd, exptime=d.exposure.astype(float), band=[band_decam(x) for x in d.ifilter], rawband=d.ifilter, ra=d.ra_center, dec=d.dec_center, prop=d.proposal, release=d.release_date)))
if os.path.exists(W + "/frames_cadc.csv"):
    d = pd.read_csv(W + "/frames_cadc.csv", low_memory=False); say("CADC: %d planes; by collection and instrument: %s" % (len(d), d.groupby(["collection", "instrument_name"]).size().to_dict()))
    nm = d.instrument_name.astype(str); inst = np.where(nm.str.contains("MegaPrime|MegaCam", case=False), "MegaCam", np.where(nm.str.contains("HSC|Hyper", case=False), "HSC", np.where(nm.str.contains("Suprime", case=False), "SuprimeCam", "other")))
    d["tel"] = inst; d = d[d.tel != "other"].copy(); d["exp_key"] = d.observationID.astype(str).str.replace(r"[a-zA-Z]$", "", regex=True)
    d = d.sort_values("calibrationLevel").drop_duplicates(["tel", "time_bounds_lower"]); say("  kept (MegaCam, HSC, Suprime-Cam; one plane per start time): %s" % d.groupby("tel").size().to_dict())
    F.append(pd.DataFrame(dict(tel=d.tel, id=d.observationID.astype(str), mjd=d.time_bounds_lower, exptime=d.time_exposure.astype(float), band=[band_cadc(a, b) for a, b in zip(d.tel, d.energy_bandpassName)], rawband=d.energy_bandpassName, ra=d.ra, dec=d.dec, prop=d.proposal_id, release=d.dataRelease)))
F = pd.concat(F, ignore_index=True); F = F[np.isfinite(F.mjd) & np.isfinite(F.exptime) & (F.exptime > 0)].reset_index(drop=True); F["mjd_mid"] = F.mjd + F.exptime / 2 / 86400.0
F["expected"] = [EXPM.get(b, np.nan) if b else np.nan for b in F.band]; F["limit"] = [M0[t].get(b, np.nan) + 1.25 * np.log10(x) if b else np.nan for t, b, x in zip(F.tel, F.band, F.exptime)]; F["deep"] = F.limit >= F.expected + 0.3
say("frames by telescope: %s; with a band that is assessed: %s; deep by the rule: %s" % (F.groupby("tel").size().to_dict(), F[F.band.notna()].groupby("tel").size().to_dict(), F[F.deep].groupby("tel").size().to_dict()))
say("bands not assessed (count): %s" % F[F.band.isna()].groupby(["tel", "rawband"]).size().sort_values(ascending=False).head(25).to_dict())
CL = {t: dict(np.load("%s/%s_cloud_%s.npz" % (W, OBJ, t))) for t in "ATB"}
for c in CL.values(): c["w"] = c["w"] / c["w"].sum()
MSEL = CL["T"]["e"] <= 0.6; WM = np.where(MSEL, CL["T"]["w"], 0.0); WM = WM / WM.sum()          # M: the part of T with e <= 0.6 (note C-6)
REUSE_A = "--reuse-A" in sys.argv and os.path.exists(W + "/ground_frames.csv")
def infield(tel, ra, dec, ra0, dec0):
    x, y = clib.tangent(ra, dec, ra0, dec0)
    if tel == "DECam": return np.hypot(x, y) < 1.05
    if tel == "HSC": return np.hypot(x, y) < 0.75
    if tel == "MegaCam": return (np.abs(x) < 0.5) & (np.abs(y) < 0.5)
    return (np.abs(x) < 0.28) & (np.abs(y) < 0.22)
RAD = dict(DECam=1.05, HSC=0.75, MegaCam=0.71, SuprimeCam=0.36); F["night"] = np.floor(F.mjd_mid * 2) / 2; ins = {t: [None] * len(F) for t in CL}; wcol = {t: np.zeros(len(F)) for t in CL}
nights = np.sort(F.night.unique()) + 0.25; tn_tdb = Time(nights, format="mjd", scale="utc").tdb.mjd; t0 = float(CL["T"]["t0"]); t0_tdb = Time(t0, format="mjd", scale="utc").tdb.mjd
tf = Time(F.mjd_mid.values, format="mjd", scale="utc"); F["tdb"] = tf.tdb.mjd; Eb, _ = orbfit.earth_bary(tf); eph = orbfit.Ephem(min(tn_tdb.min(), t0_tdb) - 2, max(tn_tdb.max(), t0_tdb) + 2); ps, vs = clib.sun_bary(np.array([t0]))
def radec(r):
    u = r / np.linalg.norm(r, axis=1)[:, None]; return np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360, np.degrees(np.arcsin(u[:, 2]))
for t in ("T", "B"):          # N-body: every sample brought to the common epoch t0 (two-body over its light time), then integrated to each night
    c = CL[t]; rh, vh = clib.kepler(c["r"], c["v"], t0 - c["temit"]); r0 = rh + ps; v0 = vh + vs; pos = {i: k for k, i in enumerate(F.index)}
    for k0 in range(0, len(nights), 150):
        sl = slice(k0, k0 + 150); Rn, Vn = orbfit.propagate(eph, r0, v0, t0_tdb, tn_tdb[sl], rtol=1e-10)
        for j, nt in enumerate(nights[sl]):
            g = F[F.night == nt - 0.25]
            for i, f in zip(g.index, g.itertuples()):
                E = Eb[pos[i]]; r = Rn[j] + Vn[j] * (f.tdb - tn_tdb[sl][j]); lt = np.linalg.norm(r - E, axis=1) / orbfit.CL; ra, dec = radec(r - Vn[j] * lt[:, None] - E)
                m = clib.sep_deg(ra, dec, f.ra, f.dec) < RAD[f.tel]
                if m.any():
                    k = np.where(m)[0]; k = k[infield(f.tel, ra[k], dec[k], f.ra, f.dec)]
                    if len(k): ins[t][i] = k; wcol[t][i] = c["w"][k].sum()
        print(t, "nights", k0, "to", min(k0 + 150, len(nights)), "of", len(nights), flush=True)
    del Rn, Vn
c = CL["A"]
if REUSE_A:
    old = pd.read_csv(W + "/ground_frames.csv", dtype={"id": str}).drop_duplicates(["tel", "id"]).set_index(["tel", "id"]).w_A; wcol["A"] = old.reindex(pd.MultiIndex.from_arrays([F.tel, F.id.astype(str)])).fillna(0).values
for night, g in (F.groupby("night") if not REUSE_A else []):          # A: two-body, heliocentric
    Rn, Vn = clib.earth_helio(np.array([night + 0.25])); ra, dec, *_ = clib.predict(c["r"], c["v"], c["temit"], night + 0.25, Rn[0], Vn[0])
    for i, f in zip(g.index, g.itertuples()):
        m = clib.sep_deg(ra, dec, f.ra, f.dec) < RAD[f.tel] + 0.3
        if not m.any(): continue
        Re, Ve = clib.earth_helio(np.array([f.mjd_mid])); ra2, dec2, *_ = clib.predict(c["r"][m], c["v"][m], c["temit"][m], f.mjd_mid, Re[0], Ve[0]); k = np.where(m)[0][infield(f.tel, ra2, dec2, f.ra, f.dec)]
        if len(k): ins["A"][i] = k; wcol["A"][i] = c["w"][k].sum()
for t in CL: F["w_" + t] = wcol[t]
F["w_M"] = [WM[k].sum() if k is not None else 0.0 for k in ins["T"]]
F.drop(columns=["night", "tdb"]).round(6).to_csv(W + "/ground_frames.csv", index=False)
say("\nframes covering any sample: A %d, T %d, M %d, B %d; of these deep by the rule: A %d, T %d, M %d, B %d" % ((F.w_A > 0).sum(), (F.w_T > 0).sum(), (F.w_M > 0).sum(), (F.w_B > 0).sum(), ((F.w_A > 0) & F.deep).sum(), ((F.w_T > 0) & F.deep).sum(), ((F.w_M > 0) & F.deep).sum(), ((F.w_B > 0) & F.deep).sum()))
say("family M (T with e <= 0.6): %.3f of T's weight; e of T: 16/50/84%% %.2f / %.2f / %.2f" % (CL["T"]["w"][MSEL].sum(), *np.percentile(CL["T"]["e"], [16, 50, 84])))
for tel, g in F[(F.w_T > 0) | (F.w_B > 0)].groupby("tel"):
    say("  %s: %d frames cover part of T or B; exposure time median %.0f s, max %.0f s; bands %s; deep %d; largest single-frame weight T %.3f, M %.3f, B %.3f; among deep frames T %.3f, M %.3f, B %.3f" % (tel, len(g), g.exptime.median(), g.exptime.max(), g.band.fillna("other").value_counts().to_dict(), g.deep.sum(), g.w_T.max(), g.w_M.max(), g.w_B.max(), g[g.deep].w_T.max() if g.deep.any() else 0, g[g.deep].w_M.max() if g.deep.any() else 0, g[g.deep].w_B.max() if g.deep.any() else 0))
def union(idx, t):
    if t == "A" and REUSE_A: return float("nan")          # memberships of A are not kept between runs; per-frame weights are
    kk = [ins["T" if t == "M" else t][i] for i in idx if ins["T" if t == "M" else t][i] is not None]; return (WM if t == "M" else CL[t]["w"])[np.unique(np.concatenate(kk))].sum() if kk else 0.0
# union of everything, deep or not, per year: how much of each family was ever inside a listed frame, and inside a deep one
say("\nshare of each family inside at least one listed frame, by year (all frames | deep frames only):")
F["year"] = np.floor(2000 + (F.mjd - 51544.5) / 365.25).astype(int)
for y, g in F.groupby("year"):
    gd = g[g.deep]; say("  %d: frames %5d (deep %4d)  T %.3f | %.3f   M %.3f | %.3f   B %.3f | %.3f   A %.4f | %.4f" % (y, len(g), len(gd), union(g.index, "T"), union(gd.index, "T"), union(g.index, "M"), union(gd.index, "M"), union(g.index, "B"), union(gd.index, "B"), union(g.index, "A"), union(gd.index, "A")))
# groups of deep frames
D = F[F.deep & ((F.w_T > 0) | (F.w_B > 0) | (F.w_A > 0))].sort_values("mjd").copy(); D["grp"] = -1; gid = 0
for i in D.index:
    if D.at[i, "grp"] >= 0: continue
    m = (D.grp < 0) & (np.abs(D.mjd - D.at[i, "mjd"]) < 1.5) & (clib.sep_deg(D.ra.values, D.dec.values, D.at[i, "ra"], D.at[i, "dec"]) < 0.3) & (D.tel == D.at[i, "tel"]); D.loc[m, "grp"] = gid; gid += 1
G = []
for gname, g in D.groupby("grp"):
    G.append(dict(grp=gname, tel=g.tel.iloc[0], date=str(pd.Timestamp("1858-11-17") + pd.Timedelta(days=float(g.mjd.min())))[:16], n_deep=len(g), bands="".join(sorted(set(g.band))), exptime_med=g.exptime.median(), limit_med=g.limit.median(), expected_med=g.expected.median(), span_h=(g.mjd.max() - g.mjd.min()) * 24,
                  ra=g.ra.mean(), dec=g.dec.mean(), prop=str(g["prop"].iloc[0]), w_T=union(g.index, "T"), w_M=union(g.index, "M"), w_B=union(g.index, "B"), w_A=union(g.index, "A"), ids=" ".join(g.id.astype(str).head(40))))
G = pd.DataFrame(G)
if len(G):
    G["counts"] = G.n_deep >= 3; G["score"] = G.w_T * G.n_deep * G.counts; G = G.sort_values(["score", "w_T"], ascending=False); G.round(5).to_csv(W + "/ground_groups.csv", index=False)
    say("\ngroups of deep frames covering part of a family: %d; with 3 or more frames: %d; of those with T > 0: %d, with B > 0: %d" % (len(G), G.counts.sum(), (G.counts & (G.w_T > 0)).sum(), (G.counts & (G.w_B > 0)).sum()))
    pd.set_option("display.width", 250); say(G.drop(columns=["ids", "grp"]).head(30).round(4).to_string(index=False))
    gc = G[G.counts]; idx = D[D.grp.isin(gc.grp)].index; say("\nshare of each family inside at least one counting group (any year): T %.3f, M %.3f, B %.3f, A %.4f" % (union(idx, "T"), union(idx, "M"), union(idx, "B"), union(idx, "A")))
else: say("\nno deep frame covers any sample")
# stack groups (amendment C-4 c)
S = F[F.band.notna() & ((F.w_T > 0) | (F.w_B > 0))].copy(); S["nt"] = np.floor(S.mjd - 0.5 + 10 / 24.0); SG = []
for (tel, band, nt), g in S.groupby(["tel", "band", "nt"]):
    left = g.copy()
    while len(left) >= 10:
        m = clib.sep_deg(left.ra.values, left.dec.values, left.ra.iloc[0], left.dec.iloc[0]) < 0.3; q = left[m]; left = left[~m]
        if len(q) < 10: continue
        lim = q.limit.median() + 1.25 * np.log10(len(q))
        SG.append(dict(tel=tel, band=band, date=str(pd.Timestamp("1858-11-17") + pd.Timedelta(days=float(q.mjd.min())))[:16], n=len(q), exptime_med=q.exptime.median(), span_h=(q.mjd.max() - q.mjd.min()) * 24, single_limit=q.limit.median(), stack_limit=lim, expected=q.expected.median(),
                       passes=bool(lim >= q.expected.median() + 0.8), ra=q.ra.mean(), dec=q.dec.mean(), prop=str(q["prop"].iloc[0]), w_T=union(q.index, "T"), w_M=union(q.index, "M"), w_B=union(q.index, "B"), ids=" ".join(q.id.astype(str).head(400))))
SG = pd.DataFrame(SG)
if len(SG):
    SG = SG.sort_values(["passes", "w_T"], ascending=False); SG.round(5).to_csv(W + "/ground_stack_groups.csv", index=False)
    say("\nstack groups (10 or more frames, one telescope, band, field and night) covering part of T or B: %d; passing the stack-depth test: %d" % (len(SG), SG.passes.sum())); say(SG.drop(columns=["ids"]).head(30).round(4).to_string(index=False))
    sp = SG[SG.passes]; ids = set(" ".join(sp.ids).split()); idx = F[F.id.astype(str).isin(ids)].index; say("share of each family inside at least one passing stack group: T %.3f, M %.3f, B %.3f" % (union(idx, "T"), union(idx, "M"), union(idx, "B")))
    for tel in sorted(set(F.tel)):
        i1 = D[D.grp.isin(G[G.counts].grp) & (D.tel == tel)].index if len(G) else []; i2 = F[F.id.astype(str).isin(set(" ".join(sp[sp.tel == tel].ids).split())) & (F.tel == tel)].index
        say("  %s: inside a counting group of the rule T %.3f, M %.3f, B %.3f; inside a passing stack group T %.3f, M %.3f, B %.3f; either T %.3f, M %.3f, B %.3f" % (tel, union(i1, "T"), union(i1, "M"), union(i1, "B"), union(i2, "T"), union(i2, "M"), union(i2, "B"), union(list(i1) + list(i2), "T"), union(list(i1) + list(i2), "M"), union(list(i1) + list(i2), "B")))
# deep pairs: two deep frames of one field on different nights within 4 days (fail the 3-frame rule; listed, note C-6)
P = []; Dp = F[F.deep & (F.w_T > 0)].sort_values("mjd")
for a_ in Dp.index:
    for b_ in Dp.index:
        if Dp.at[b_, "mjd"] - Dp.at[a_, "mjd"] > 0.3 and Dp.at[b_, "mjd"] - Dp.at[a_, "mjd"] < 4 and Dp.at[a_, "tel"] == Dp.at[b_, "tel"] and clib.sep_deg(Dp.at[a_, "ra"], Dp.at[a_, "dec"], Dp.at[b_, "ra"], Dp.at[b_, "dec"]) < 0.3:
            ka, kb = ins["T"][a_], ins["T"][b_]; both = np.intersect1d(ka, kb); kB = np.intersect1d(ins["B"][a_], ins["B"][b_]) if (ins["B"][a_] is not None and ins["B"][b_] is not None) else []
            P.append(dict(tel=Dp.at[a_, "tel"], id1=Dp.at[a_, "id"], id2=Dp.at[b_, "id"], mjd1=Dp.at[a_, "mjd"], dt_d=Dp.at[b_, "mjd"] - Dp.at[a_, "mjd"], band=Dp.at[a_, "band"], exptime=Dp.at[a_, "exptime"], limit=Dp.at[a_, "limit"], ra=Dp.at[a_, "ra"], dec=Dp.at[a_, "dec"],
                          w_T_both=CL["T"]["w"][both].sum(), w_M_both=WM[both].sum(), w_B_both=CL["B"]["w"][kB].sum() if len(kB) else 0.0, e_min=CL["T"]["e"][both].min() if len(both) else np.nan, e_med=np.median(CL["T"]["e"][both]) if len(both) else np.nan, q_med=np.median(CL["T"]["q"][both]) if len(both) else np.nan))
P = pd.DataFrame(P)
if len(P): P = P.sort_values("w_T_both", ascending=False); P.round(4).to_csv(W + "/ground_pairs.csv", index=False); say("\npairs of deep frames of one field on different nights (not counting groups; listed only): %d" % len(P)); say(P.head(15).round(3).to_string(index=False))
else: say("\nno stack group")
out.close()
